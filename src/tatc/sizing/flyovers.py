"""
Maneuvers of satellites to pass over a place on the ground sooner, such as that of
an event, by a drift along their orbit.

The plane of an orbit passes over a place about twice a day, whatever its satellites
do within it. A maneuver only brings a satellite to the right position along its
orbit at one of those times: the soonest flyovers need the most delta-v, and those
of later days less, until one that needs none.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from functools import lru_cache
from typing import NamedTuple

import numpy as np
import numpy.typing as npt

from .._core.time import check_time_window, get_elapsed_time, shift_time
from ..constants import EARTH_MEAN_RADIUS
from ..schemas import GroundStation, Point
from ..schemas.orbit import AllOrbits
from ._ground_passes import (
    Ground,
    SolarLimits,
    Window,
    get_node_rate,
    get_solar_elevation,
    get_solar_elevation_below,
    select_light,
)
from ._secular import get_active_elements, get_rates
from ._transfer_plans import Move, TransferPlan, TransferProblem, check_arguments
from .transfers import OrbitTransfer, build_transfer, get_mean_elements

_STEPS = 20
"""The steps of the orbit in each spiral (the default of `plan_transfer`)."""

_SLACK = 1e-3
"""The fraction of a limit of the delta-v left for the rounding of the plans."""

_REFINEMENTS = 3
"""The refinements of the altitude of a drift that takes a given time."""

_MOST_PHASE = 400.0
"""More than the change of the phase (degrees) of a flyover, of up to a revolution and
what its satellite moves as the node drifts."""

_BISECTIONS = 25
"""The bisections of the change of the phase for the soonest flyover within a limit."""

_ROUNDING_S = 1e-3
"""The time (seconds) by which the rounding of that of a flyover may shorten it."""

_CLIPS = 5
"""The most times that a window is clipped for its flyovers to be within a period."""

_SOONER = 1.0
"""The least time (seconds) by which a flyover of more delta-v is sooner."""


class _Drifts(NamedTuple):
    """
    The drifts of a satellite at altitudes on one side of its own, in order from its
    own: the change of its position along its orbit by each for the time it takes.
    """

    axes: npt.NDArray
    """The semimajor axis (meters) of each altitude."""
    delta_v: npt.NDArray
    """The delta-v (meters per second) to drift at each altitude and return."""
    durations: npt.NDArray
    """The time (seconds) that the maneuvers take."""
    gains: npt.NDArray
    """The change of the phase (degrees, without sign) by the maneuvers."""
    rates: npt.NDArray
    """The rate of the change of the phase (degrees per second) by the drift."""
    node_ratio: float
    """The change of the node for each degree of the change of the phase (nearly the
    same at all altitudes)."""

    def get_phases(self, seconds: float) -> npt.NDArray:
        """
        Gets the greatest change of the phase (degrees) at each altitude for which
        there is time, as far from its own as there is for all nearer.
        """
        # (the maneuvers to lower altitudes take less time, the lower they are)
        late = np.flatnonzero(self.durations > seconds)
        count = int(late[0]) if len(late) > 0 else len(self.durations)
        return self.gains[:count] + self.rates[:count] * (
            seconds - self.durations[:count]
        )

    def get_delta_v(self, phase: float, seconds: float) -> float:
        """
        Gets the least delta-v of a change of the phase (degrees) within a time
        (infinite if there is none).
        """
        phases = self.get_phases(seconds)
        if len(phases) == 0 or phases[-1] < phase:
            return math.inf
        return float(np.interp(phase, phases, self.delta_v[: len(phases)]))

    def plan(
        self, problem: TransferProblem, phase: float, seconds: float
    ) -> TransferPlan:
        """Plans the change of the phase (degrees) that takes a time (or all of it)."""
        phases = self.get_phases(seconds + _ROUNDING_S)
        axis = float(np.interp(phase, phases, self.axes[: len(phases)]))
        for _ in range(_REFINEMENTS):
            plan = self._plan_at(problem, phase, axis)
            if plan.semimajor_axis == problem.initial:
                break
            # (a drift of an altitude further from its own takes less time by as much)
            time = plan.duration
            axis += (axis - problem.initial) * (time / seconds - 1)
        return self._plan_at(problem, phase, axis)

    @staticmethod
    def _plan_at(problem: TransferProblem, phase: float, axis: float) -> TransferPlan:
        """Plans a change of the phase (degrees) by a drift at a semimajor axis."""
        departure = problem.move(problem.initial, axis, False)
        arrival = problem.move(axis, problem.final, True)
        if phase == 0:
            return TransferPlan(problem.initial, 0.0, Move([], 0.0), Move([], 0.0))
        rates = problem.relative_rates(axis, problem.inclination)
        _, gained = problem.gain(departure.segments + arrival.segments)
        coast = (phase - abs(gained)) / abs(rates.latitude)
        return TransferPlan(axis, max(coast, 0.0), departure, arrival)


@lru_cache(maxsize=256)
def _get_drifts(problem: TransferProblem, lowest: float) -> tuple[_Drifts, _Drifts]:
    """
    Gets the drifts of a satellite at lower altitudes, by which it moves ahead, and
    at higher ones, by which it falls behind.
    """
    axes = problem.candidates(lowest)
    sides = (
        [axis for axis in reversed(axes) if axis <= problem.initial],
        [axis for axis in axes if axis >= problem.initial],
    )
    drifts = []
    for side in sides:
        rows = []
        for axis in side:
            moves = problem.move(problem.initial, axis, False), problem.move(
                axis, problem.final, True
            )
            rates = problem.relative_rates(axis, problem.inclination)
            _, phase = problem.gain(moves[0].segments + moves[1].segments)
            rows.append(
                (
                    axis,
                    sum(move.delta_v for move in moves),
                    sum(move.duration for move in moves),
                    abs(phase),
                    abs(rates.latitude),
                )
            )
        # the ratio, of a small change of the altitude
        edge = problem.relative_rates(
            problem.initial + (-1e3 if side[-1] < problem.initial else 1e3),
            problem.inclination,
        )
        drifts.append(
            _Drifts(*np.array(rows, dtype=float).T, edge.node / edge.latitude)
        )
    return drifts[0], drifts[1]


@dataclass(frozen=True)
class Flyover:
    """
    A flyover of a place by a satellite, and the least delta-v with which it may be
    made (see `find_flyovers`).
    """

    time: datetime
    """datetime.datetime: The time at which the satellite passes the place."""
    delta_v: float
    """float: The delta-v (meters per second), zero if no maneuver is needed."""
    phase_change: float
    """float: The change of the position along the orbit (degrees) by the maneuver,
    relative to the satellite without it: positive ahead (an earlier pass), by a drift
    at a lower altitude, and negative behind."""
    ascending: bool
    """bool: Whether the satellite passes northward."""
    distance: float
    """float: The distance (meters) of the place from the ground track."""
    _orbit: AllOrbits = field(repr=False)
    _start: datetime = field(repr=False)
    _problem: TransferProblem = field(repr=False)
    _lowest: float = field(repr=False)

    def get_transfer(self) -> OrbitTransfer:
        """
        Gets the maneuver, whose `orbit` follows the satellite before, during, and
        after it, such as to analyze what it observes.

        Returns:
            OrbitTransfer: the transfer (without maneuvers, if none is needed)
        """
        seconds = get_elapsed_time(self._start, self.time).total_seconds()
        ahead, behind = _get_drifts(self._problem, self._lowest)
        return build_transfer(
            self._problem,
            (ahead if self.phase_change > 0 else behind).plan(
                self._problem, abs(self.phase_change), seconds
            ),
            *get_active_elements(self._orbit.to_gp_orbit(), self._start),
            self._start,
        )


class _Pass(NamedTuple):
    """A flyover, by its time (seconds) and its change of the phase (degrees)."""

    seconds: float
    phase: float
    latitude: float
    delta_v: float


def _find_passes(
    window: Window,
    latitude: float,
    rates: tuple[float, float],
    drifts: tuple[_Drifts, _Drifts],
    limit: float | None,
) -> list[_Pass]:
    """
    Finds the flyovers in a window of the plane over a place: that of the least
    delta-v and, if sooner, the soonest within a limit of the delta-v. The satellite
    is at an argument of latitude (degrees) at zero, which changes at the first of the
    rates (degrees per second), and the place passes at the second.
    """
    motion, turning = rates
    # the phase by which the satellite is behind at each time, which decreases
    behind = window.latitudes - latitude - motion * window.seconds
    first, last = float(behind[0]), float(behind[-1])

    def at(phase: float) -> tuple[float, float]:
        """Gets the time and argument of latitude at which it is behind by a phase."""
        seconds = float(np.interp(-phase, -behind, window.seconds))
        return seconds, float(np.interp(seconds, window.seconds, window.latitudes))

    turns = math.floor(first / 360)
    if 360 * turns >= last:
        seconds, where = at(360 * turns)
        passes = [_Pass(seconds, 0.0, where, 0.0)]
        needed = first - 360 * turns
    else:
        passes = []
        needed = first % 360
    options = []
    for drift, sign, edge in (
        # ahead, by the end of the window, or behind, from its start
        (drifts[0], 1, last),
        (drifts[1], -1, first),
    ):
        # the node also drifts, by which the plane passes later or sooner
        scale = 1 + motion * drift.node_ratio / turning
        shift = drift.node_ratio / turning
        if not passes:
            phase = (edge % 360 if sign > 0 else 360 - edge % 360) / scale
            seconds, where = at(edge)
            seconds += sign * phase * shift
            delta_v = drift.get_delta_v(phase, seconds)
            if math.isfinite(delta_v):
                options.append(_Pass(seconds, sign * phase, where, delta_v))
    if options:
        passes = [min(options, key=lambda item: item.delta_v)]
    if limit is None:
        return passes

    def is_within(delta_v: float) -> bool:
        """Gets whether a delta-v is possible, and within the limit."""
        return math.isfinite(delta_v) and delta_v <= limit

    passes = [item for item in passes if is_within(item.delta_v)]
    if not passes:
        return []
    # the soonest: from the start of the window, if the satellite may fall behind to
    # it, or else as far ahead of its own pass as the limit allows
    sooner = []
    drift = drifts[1]
    phase = (360 - first % 360) / (1 + motion * drift.node_ratio / turning)
    seconds = float(window.seconds[0]) - phase * drift.node_ratio / turning
    delta_v = drift.get_delta_v(phase, seconds)
    if is_within(delta_v):
        sooner.append(_Pass(seconds, -phase, float(window.latitudes[0]), delta_v))
    drift = drifts[0]
    scale = 1 + motion * drift.node_ratio / turning

    def move_ahead(phase: float) -> _Pass:
        """Gets the flyover of a change of the phase, sooner for a greater one."""
        seconds, where = at(first - needed + phase * scale)
        seconds += phase * drift.node_ratio / turning
        return _Pass(seconds, phase, where, drift.get_delta_v(phase, seconds))

    # (a greater change takes more delta-v, and leaves less time for it: the greatest
    # that is within both is found between one that is and one that is not)
    within = move_ahead(0.0 if passes[0].phase == 0 else last % 360 / scale)
    beyond = move_ahead(needed / scale)
    if is_within(beyond.delta_v):
        within = beyond
    elif is_within(within.delta_v):
        for _ in range(_BISECTIONS):
            middle = move_ahead((within.phase + beyond.phase) / 2)
            if is_within(middle.delta_v):
                within = middle
            else:
                beyond = middle
    if within.phase > 0 and is_within(within.delta_v):
        sooner.append(within)
    best = min(sooner, key=lambda item: item.seconds, default=None)
    if best is not None and best.seconds < passes[0].seconds - _SOONER:
        passes.insert(0, best)
    return passes


def _get_shift(item: _Pass, drifts: tuple[_Drifts, _Drifts], turning: float) -> float:
    """
    Gets the time (seconds) by which the drift of the node delays a flyover, for the rate
    at which the place passes (degrees per second).
    """
    return item.phase * drifts[0 if item.phase > 0 else 1].node_ratio / turning


def _find_passes_within(  # pylint: disable=too-many-arguments,too-many-positional-arguments
    window: Window,
    latitude: float,
    rates: tuple[float, float],
    drifts: tuple[_Drifts, _Drifts],
    limit: float | None,
    period: tuple[float, float],
) -> list[_Pass]:
    """
    Finds the flyovers of `_find_passes` within a period (seconds), from a window without
    the drift of the node, by which they are sooner or later: clipped by as much at the
    start or end of the period.
    """
    low, high = window.seconds[0], window.seconds[-1]
    for _ in range(_CLIPS):
        passes = _find_passes(window, latitude, rates, drifts, limit)
        outside = [
            item for item in passes if not period[0] <= item.seconds <= period[1]
        ]
        if not outside:
            return passes
        for item in outside:
            shift = _get_shift(item, drifts, rates[1])
            if item.seconds > period[1]:
                high = min(high, period[1] - shift - _ROUNDING_S)
            else:
                low = max(low, period[0] - shift + _ROUNDING_S)
        if low >= high:
            return []
        window = window.clip(low, high)
    return []


def find_flyovers(
    orbit: AllOrbits,
    place: Point | GroundStation,
    start: datetime,
    end: datetime,
    *,
    swath_width: float,
    delta_v: float | None = None,
    acceleration: float | None = None,
    min_altitude: float = 300e3,
    swath_offset: float = 0.0,
    sunlit: bool | None = None,
    min_solar_elevation: float | None = None,
    max_solar_elevation: float | None = None,
) -> list[Flyover]:
    """
    Finds the times at which a satellite may pass over a place, if it maneuvers along
    its orbit from a start, and the least delta-v that each needs.

    The plane of the satellite's orbit passes over the place about twice a day (once
    as it ascends, and once as it descends), for as long as the Earth takes to turn by
    the width of the swath. To pass over the place then, the satellite must be at the
    right position along its orbit. It moves to a lower altitude, where it drifts
    ahead, or to a higher one, where it falls behind, and returns to its own altitude
    by the flyover, as it must to observe with the same swath (the maneuver of McGrath
    and Macdonald, 2016, "Analytical Low-Thrust Satellite Maneuvers for Rapid Ground
    Target Revisit"). Such a maneuver cannot bring the plane over the place sooner,
    which would need the far costlier change of a plane (`plan_plane_change`).

    For each such time, the flyover of the least delta-v is given, which is zero if the
    satellite passes without a maneuver. With a limit (`delta_v`), only flyovers
    within it are, and also the soonest within it, if sooner than that of the least
    delta-v (by minutes, or up to an orbit for a wide swath). The first of the result
    is thus the soonest flyover within the limit.

    The flyovers follow from the mean motion of the orbit, and differ by some
    kilometers and seconds from those that it is propagated to. One of the least
    delta-v passes with the place at the edge of the swath: give a width somewhat less
    than that of the instrument (such as by 10 kilometers) to have it in view. As for
    `plan_transfer`, drag is not counted from the start.

    Args:
        orbit (AllOrbits): The orbit, near-circular.
        place (Point | GroundStation): The place.
        start (datetime.datetime): The time from which the satellite may maneuver.
        end (datetime.datetime): The latest time of the flyovers.
        swath_width (float): The width (meters) of the swath in which the place is to
            be, centered on the ground track (but for a `swath_offset`).
        delta_v (float | None): The most delta-v (meters per second) of a maneuver, or
            `None` for the least of each flyover, whatever it is.
        acceleration (float | None): The acceleration (meters per second squared) of
            continuous thrust, or `None` for impulses.
        min_altitude (float): The least altitude (meters) at which to drift.
        swath_offset (float): The distance (meters) of the center of the swath from the
            ground track, positive to the left of the direction of motion, such as of
            an instrument with a roll angle.
        sunlit (bool | None): Whether the place must be in sunlight (`True`), in
            darkness (`False`), or either (`None`).
        min_solar_elevation (float | None): The least elevation of the sun (degrees) at
            the place, or `None`.
        max_solar_elevation (float | None): The greatest elevation of the sun (degrees)
            at the place, or `None`.

    Returns:
        list[Flyover]: the flyovers, in order of their times

    Raises:
        OrbitError: If the orbit is not near-circular, has decayed by the start, or
            has a period of 225 minutes or longer (a `ValueError`).
        ValueError: If the swath width is not positive, or a limit or a time is
            invalid.

    Example:
        The flyovers of Los Angeles within a week for at most 20 meters per second::

            from datetime import datetime, timedelta, timezone

            from tatc.schemas import CircularOrbit, Point
            from tatc.sizing import find_flyovers

            start = datetime(2026, 1, 1, tzinfo=timezone.utc)
            flyovers = find_flyovers(
                CircularOrbit(mean_altitude=500e3, inclination=51.6, epoch=start),
                Point(latitude=34.05, longitude=-118.24),
                start,
                start + timedelta(days=7),
                swath_width=100e3,
                delta_v=20,
            )
            flyovers[0].time, flyovers[0].delta_v
    """
    return search_flyovers(
        orbit,
        place,
        start,
        end,
        swath_width=swath_width,
        swath_offset=swath_offset,
        delta_v=delta_v,
        acceleration=acceleration,
        min_altitude=min_altitude,
        light=SolarLimits.of(sunlit, min_solar_elevation, max_solar_elevation),
    )


def search_flyovers(
    orbit: AllOrbits,
    place: Point | GroundStation,
    start: datetime,
    end: datetime,
    *,
    swath_width: float,
    swath_offset: float,
    delta_v: float | None,
    acceleration: float | None,
    min_altitude: float,
    light: SolarLimits,
    below: SolarLimits = SolarLimits.of(None, None, None),
    lag: float = 0.0,
    earliest: datetime | None = None,
) -> list[Flyover]:
    """
    Finds the flyovers of `find_flyovers` from an earliest time, with limits of the
    elevation of the sun at the place and at the point below the satellite, when the
    instrument sees the place: a lag (seconds) before the satellite passes it.
    """
    check_time_window(start, end)
    period = (
        (
            0.0
            if earliest is None
            else max(get_elapsed_time(start, earliest).total_seconds(), 0.0)
        ),
        get_elapsed_time(start, end).total_seconds(),
    )
    element = get_mean_elements(orbit, start)
    axis = float(element.get_semimajor_axis())
    check_arguments(
        element.eccentricity,
        axis,
        axis,
        {"acceleration": acceleration},
        _STEPS,
        min_altitude,
    )
    if delta_v is not None and delta_v < 0:
        raise ValueError("delta_v must not be negative")
    problem = TransferProblem(
        initial=axis,
        final=axis,
        inclination=element.inclination,
        final_inclination=element.inclination,
        eccentricity=element.eccentricity,
        node=None,
        phase=None,
        acceleration=acceleration,
        steps=_STEPS,
    )
    drifts = _get_drifts(problem, EARTH_MEAN_RADIUS + min_altitude)
    motion = get_rates(axis, element.inclination, element.eccentricity)
    ground = Ground.at(place, axis - EARTH_MEAN_RADIUS, swath_width, swath_offset)
    turning = get_node_rate(motion.node)
    angle = ground.get_right_ascension(start) - element.ra_of_asc_node
    # (with more time than a drift by a revolution changes that of a flyover)
    margin = max(abs(_MOST_PHASE * drift.node_ratio / turning) for drift in drifts)
    windows = ground.get_windows(
        element.inclination,
        angle,
        turning,
        max(period[0] - margin, 0.0),
        period[1] + margin,
    )
    windows = select_light(
        windows,
        lambda item: get_solar_elevation(place, start, item.seconds - lag),
        light,
    )
    windows = select_light(
        windows,
        lambda item: get_solar_elevation_below(
            ground,
            element.inclination,
            angle + turning * (item.seconds - lag),
            item.latitudes - motion.latitude * lag,
            start,
            item.seconds - lag,
        ),
        below,
    )
    limit = None if delta_v is None else delta_v * (1 - _SLACK)
    flyovers = []
    for window in windows:
        for item in _find_passes_within(
            window,
            element.arg_of_pericenter + element.mean_anomaly,
            (motion.latitude, turning),
            drifts,
            limit,
            period,
        ):
            # (the time at which the plane passes, without the drift of the node)
            passed = item.seconds - _get_shift(item, drifts, turning)
            offset = float(
                ground.get_offset(element.inclination, angle + turning * passed)
            )
            flyovers.append(
                Flyover(
                    time=shift_time(start, timedelta(seconds=item.seconds)),
                    delta_v=item.delta_v,
                    phase_change=item.phase,
                    ascending=math.cos(math.radians(item.latitude)) > 0,
                    distance=math.radians(abs(offset)) * EARTH_MEAN_RADIUS,
                    _orbit=orbit,
                    _start=start,
                    _problem=problem,
                    _lowest=EARTH_MEAN_RADIUS + min_altitude,
                )
            )
    return sorted(flyovers, key=lambda item: item.time)
