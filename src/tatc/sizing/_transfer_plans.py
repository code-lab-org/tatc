"""
Plans of transfers between near-circular orbits (see `plan_transfer`): the maneuvers, the
altitude and time of the drift between them, and the search for those within limits. They
are of semimajor axes and seconds, without the orbit or the dates of a satellite.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from functools import lru_cache
from typing import NamedTuple

import numpy as np

from .._core.angles import wrap_half
from ..constants import EARTH_MEAN_RADIUS, EARTH_MU
from ..utils.orbital import (
    compute_hohmann_delta_v,
    mean_motion_to_semimajor_axis,
    semimajor_axis_to_orbit_period,
)
from ._secular import Rates, get_rates
from .orbits import DEEP_SPACE_PERIOD_S, MAX_ECCENTRICITY, OrbitError

TOLERANCE = 1e-9
"""The tolerance of angles (degrees) and coasts (seconds), for rounding."""

_PHASE_TOLERANCE = 1e-6
"""The difference of phases (degrees) within which a satellite is already at its
position (about 0.1 meters), for rounding."""

NODE_TOLERANCE = 1.0
"""The most by which a transfer to a phase may miss its node (degrees): more
than a drift between orbits of one inclination does in a revolution of phase,
near-equatorial ones aside."""

_ROUNDING = 1e-6, 1e-3
"""The delta-v (meters per second) and time (seconds) by which the limits of a transfer
may be exceeded for rounding, such as if they are those of another, if it would not be
possible otherwise."""

_ZOOMS = 8
"""The refinements of the search of drift altitudes, each of an eighth of the
last."""


class Segment(NamedTuple):
    """A time (seconds) in an orbit of a semimajor axis and inclination."""

    duration: float
    semimajor_axis: float
    inclination: float


class Move(NamedTuple):
    """The segments and delta-v of a maneuver."""

    segments: list[Segment]
    delta_v: float

    @property
    def duration(self) -> float:
        """float: The time (seconds) of the maneuver."""
        return sum(segment.duration for segment in self.segments)


class TransferPlan(NamedTuple):
    """A transfer by a drift at a semimajor axis for a time (seconds)."""

    semimajor_axis: float
    coast: float
    departure: Move
    arrival: Move

    @property
    def delta_v(self) -> float:
        """float: The delta-v (meters per second)."""
        return self.departure.delta_v + self.arrival.delta_v

    @property
    def duration(self) -> float:
        """float: The time (seconds) of the transfer."""
        return self.departure.duration + self.coast + self.arrival.duration


def split_hohmann(start: float, end: float) -> tuple[float, float]:
    """
    Splits the time of a Hohmann transfer between two semimajor axes into the
    times (seconds) in each circular orbit that together gain the phase of its
    ellipse, half a revolution.
    """
    middle = (start + end) / 2
    duration = float(semimajor_axis_to_orbit_period(middle)) / 2
    first, last, mean = (axis**-1.5 for axis in (start, end, middle))
    if first == last:
        return duration / 2, duration / 2
    fraction = min(max((mean - last) / (first - last), 0.0), 1.0)
    return fraction * duration, (1 - fraction) * duration


@lru_cache(maxsize=16_384)
def _get_move(
    start: float,
    end: float,
    first: float,
    last: float,
    acceleration: float | None,
    steps: int,
) -> Move:
    """
    Gets a maneuver between semimajor axes, and from the first inclination to the
    last (kept, as the satellites of a launch share them). The orbit steps from
    one to the other about midway through a Hohmann transfer, when it gains the
    phase of the transfer's ellipse (half a revolution, see `split_hohmann`), and
    in equal steps of delta-v through a spiral.
    """
    plane = 0.0
    if last != first:
        speed = math.sqrt(EARTH_MU / max(start, end))
        plane = 2 * speed * math.sin(math.radians(abs(last - first)) / 2)
    if start == end:
        return Move([], plane)
    if acceleration is None:
        before, after = split_hohmann(start, end)
        return Move(
            [Segment(before, start, first), Segment(after, end, last)],
            float(compute_hohmann_delta_v(start, end)) + plane,
        )
    speeds = math.sqrt(EARTH_MU / start), math.sqrt(EARTH_MU / end)
    delta_v = abs(speeds[1] - speeds[0])
    duration = delta_v / acceleration / steps
    return Move(
        [
            Segment(
                duration,
                EARTH_MU
                / (speeds[0] + (speeds[1] - speeds[0]) * (k + 0.5) / steps) ** 2,
                first,
            )
            for k in range(steps)
        ],
        delta_v,
    )


@dataclass(frozen=True)
class TransferProblem:
    """
    A transfer to plan (see `plan_transfer`): from a semimajor axis and
    inclination to another, with targets of the node and phase at the arrival
    relative to a satellite in the final orbit from the start (`None` for
    any).
    """

    # pylint: disable=too-many-instance-attributes

    initial: float
    final: float
    inclination: float
    final_inclination: float
    eccentricity: float
    node: float | None
    phase: float | None
    acceleration: float | None
    steps: int

    def move(self, start: float, end: float, arrives: bool) -> Move:
        """
        Gets a maneuver between semimajor axes, which also changes the
        inclination if it `arrives` in the final orbit.
        """
        last = self.final_inclination if arrives else self.inclination
        return _get_move(
            start, end, self.inclination, last, self.acceleration, self.steps
        )

    def relative_rates(self, semimajor_axis: float, inclination: float) -> Rates:
        """Gets the rates of an orbit relative to those of the final orbit."""
        rates = get_rates(semimajor_axis, inclination, self.eccentricity)
        final = get_rates(self.final, self.final_inclination, self.eccentricity)
        return Rates(*(rate - other for rate, other in zip(rates, final)))

    def gain(self, segments: Iterable[Segment]) -> tuple[float, float]:
        """Gets the node and phase (degrees) gained on the final orbit."""
        node = phase = 0.0
        for duration, semimajor_axis, inclination in segments:
            rates = self.relative_rates(semimajor_axis, inclination)
            node += rates.node * duration
            phase += rates.latitude * duration
        return node, phase

    def plan(self, semimajor_axis: float) -> TransferPlan | None:
        """
        Plans the transfer by a drift at a semimajor axis, for the time that
        reaches its targets, or `None` if none does.
        """
        departure = self.move(self.initial, semimajor_axis, False)
        arrival = self.move(semimajor_axis, self.final, True)
        coast: float | None = 0.0
        if self.node is not None or self.phase is not None:
            node, phase = self.gain(departure.segments + arrival.segments)
            rates = self.relative_rates(semimajor_axis, self.inclination)
            coast = self._get_coast(node, phase, rates)
        if coast is None:
            return None
        return TransferPlan(semimajor_axis, coast, departure, arrival)

    def _get_coast(self, node: float, phase: float, rates: Rates) -> float | None:
        """
        Gets the time to drift at rates relative to the final orbit for the
        targets, after the maneuvers' own gain of the node and phase, or
        `None` if none reaches them (the node within `NODE_TOLERANCE`, if
        there is a target of the phase, too).
        """
        coast = 0.0
        if self.node is not None:
            if abs(self.node - node) > TOLERANCE:
                if abs(rates.node) < 1e-15:
                    return None
                coast = (self.node - node) / rates.node
            if self.phase is None:
                return max(coast, 0.0) if coast > -TOLERANCE else None
        assert self.phase is not None
        needed = wrap_half(self.phase - phase - rates.latitude * coast)
        if abs(rates.latitude) < 1e-12:
            return coast if abs(needed) <= TOLERANCE and coast >= 0 else None
        # the nearest time of the phase, from which it recurs each revolution
        # gained or lost
        synodic = 360 / abs(rates.latitude)
        nearest = coast + needed / rates.latitude
        # (a phase that the maneuvers alone reach, but for rounding, which a slow
        # drift would take a revolution to correct)
        if nearest < 0 and -nearest * abs(rates.latitude) <= _PHASE_TOLERANCE:
            nearest = 0.0
        if nearest < -TOLERANCE and nearest + synodic >= 0:
            nearest += synodic
        if nearest < -TOLERANCE or abs(nearest - coast) > synodic:
            return None
        # with a change of inclination, the phase may recur so slowly that the
        # node drifts far from its target until then
        if (
            self.node is not None
            and abs(rates.node * (nearest - coast)) > NODE_TOLERANCE
        ):
            return None
        return max(nearest, 0.0)

    def candidates(self, lowest: float) -> list[float]:
        """
        Gets semimajor axes at which to drift, in order: from the lowest to
        the highest, closer near those of the initial and final orbits.
        """
        highest = float(mean_motion_to_semimajor_axis(360 / DEEP_SPACE_PERIOD_S))
        low, high = sorted((self.initial, self.final))
        axes = {self.initial, self.final}
        axes.update(np.linspace(low, high, 33).tolist())
        for edge, limit in ((low, min(lowest, low)), (high, max(highest, high))):
            if abs(limit - edge) > 1:
                offsets = np.geomspace(1, abs(limit - edge), 160)
                axes.update((edge + math.copysign(1, limit - edge) * offsets).tolist())
        return sorted(axes)

    def search(
        self,
        lowest: float,
        feasible: Callable[[TransferPlan], bool],
        order: Callable[[TransferPlan], tuple[float, float]],
        others: Iterable[float] = (),
    ) -> TransferPlan | None:
        """
        Searches the semimajor axes at which to drift for the first in an
        order of the plans that are feasible: those of `candidates` and others
        given, then successively finer ones between the neighbors of the best.
        """

        def best_of(axes: list[float]) -> tuple[int, TransferPlan] | None:
            plans = ((k, self.plan(axis)) for k, axis in enumerate(axes))
            kept = [(k, p) for k, p in plans if p is not None and feasible(p)]
            return min(kept, key=lambda item: order(item[1])) if kept else None

        axes = sorted({*self.candidates(lowest), *others})
        found = best_of(axes)
        if found is None:
            return None
        for _ in range(_ZOOMS):
            k, plan = found
            low, high = axes[max(k - 1, 0)], axes[min(k + 1, len(axes) - 1)]
            best = plan.semimajor_axis
            # leave out one that equals the best but for rounding, which would
            # end the search as its neighbor
            axes = [
                axis
                for axis in np.linspace(low, high, 17).tolist()
                if abs(axis - best) > 1e-3 * (high - low)
            ]
            axes = sorted([*axes, best])
            found = best_of(axes) or found
        return found[1]


@lru_cache(maxsize=16_384)
def find_plan(
    problem: TransferProblem,
    lowest: float,
    delta_v: float | None,
    seconds: float | None,
) -> TransferPlan | None:
    """
    Finds the plan of a transfer within limits (see `plan_transfer`), kept as many
    satellites, or one of them at many times, make the same transfer.
    """
    most = math.inf if delta_v is None else delta_v
    latest = math.inf if seconds is None else seconds

    def is_cheap(plan: TransferPlan, slack: float = TOLERANCE) -> bool:
        return plan.delta_v <= most + slack

    def is_timely(plan: TransferPlan, slack: float = TOLERANCE) -> bool:
        return plan.duration <= latest + slack

    def by_time(plan: TransferPlan) -> tuple[float, float]:
        return plan.duration, plan.delta_v

    def by_delta_v(plan: TransferPlan) -> tuple[float, float]:
        return round(plan.delta_v, 6), plan.duration

    if (problem.node is None and problem.phase is None) or (
        delta_v is None and seconds is None
    ):
        plan = problem.plan(problem.initial)
        if plan is None:
            raise ValueError(
                "a drift in the initial orbit does not reach the changes of the "
                "node and phase: give the most delta_v or duration of the transfer"
            )
        fits = is_cheap(plan, _ROUNDING[0]) and is_timely(plan, _ROUNDING[1])
        return plan if fits else None
    if seconds is None:
        plan = problem.search(lowest, is_cheap, by_time)
        if plan is None:
            plan = problem.search(lowest, lambda _: True, by_delta_v)
        return plan if plan is not None and is_cheap(plan, _ROUNDING[0]) else None
    # the least delta-v for the time, whatever its limit: as few drifts are within both
    # if it is close to the limit, a search of these alone may miss them
    plan = problem.search(lowest, is_timely, by_delta_v)
    if plan is None:
        # (nor are many, if the time is close to the least)
        soonest = problem.search(lowest, lambda _: True, by_time)
        if soonest is None or not is_timely(soonest, _ROUNDING[1]):
            return None
        axes = (soonest.semimajor_axis,)
        plan = problem.search(lowest, is_timely, by_delta_v, axes) or soonest
    return plan if is_cheap(plan, _ROUNDING[0]) else None


def check_arguments(  # pylint: disable=too-many-arguments,too-many-positional-arguments
    eccentricity: float,
    initial: float,
    final: float,
    limits: dict[str, float | None],
    steps: int,
    min_altitude: float = 0.0,
) -> None:
    """Checks the orbits and limits of a transfer (see `plan_transfer`)."""
    if eccentricity > MAX_ECCENTRICITY:
        raise OrbitError(
            f"transfers are between near-circular orbits, not of an eccentricity "
            f"of {eccentricity:.4g} (above {MAX_ECCENTRICITY})"
        )
    period = float(semimajor_axis_to_orbit_period(max(initial, final)))
    if period >= DEEP_SPACE_PERIOD_S:
        raise OrbitError(
            "transfers are between orbits of periods below 225 minutes, not "
            f"{period / 60:.4g} minutes"
        )
    if final <= EARTH_MEAN_RADIUS:
        raise ValueError("the altitude must be positive")
    if min_altitude < 0:
        raise ValueError("min_altitude must not be negative")
    for name, value in limits.items():
        if value is not None and value <= 0:
            raise ValueError(f"{name} must be positive")
    if steps < 1:
        raise ValueError("steps must be at least 1")
