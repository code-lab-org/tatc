"""
The timelines of agile satellites (see `tatc.analysis.tasking`): their images,
in order, and the times at which another image fits between them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterator
from dataclasses import dataclass
from datetime import timedelta
from typing import Any, NamedTuple

import numpy as np
import numpy.typing as npt
import pandas as pd

from ..schemas.agility import Agility
from ._pointing import NADIR_VIEW, get_slew_angle, Pointing, View

ANGLE_TOLERANCE = 0.01
"""The tolerance (degrees) of the off-nadir angle of an image beyond the
field of regard, for the interpolation of its pointing."""

_SEARCH_STEPS = (1_000_000, 1_000, 1)
"""The steps (microseconds) of the search for the time of an image, each
between the times of the last (see `_find_first`): the first is well below
the time over which the slews to a target change by much."""

_SEARCH_TIMES = 256
"""The number of times at the first step to search at once."""

_TIME_TOLERANCE = 1e-9
"""The tolerance (seconds) of the time for a slew, for rounding: well below
the microseconds to which images are timed."""


Room = tuple[npt.NDArray, npt.NDArray]
"""The first and last times (seconds from the start of the period) at which
an image may start in each gap of a timeline, for its data to be stored."""

Power = Callable[
    [npt.NDArray, float, npt.NDArray, "tuple[float, float, npt.NDArray] | None"],
    npt.NDArray,
]
"""Gets whether there is energy for an image at times (see
`EnergyLimit.can_power`)."""


@dataclass
class Image:
    """
    An image scheduled on a satellite's timeline: its request, period, the
    pointing of its view (at its start and end), its cost, by which to
    prefer other times for it (see `Candidate`), the volume of its data
    (bits, `NaN` if not known), the last previous image from which the time
    (seconds) of the slew to it was found (see `get_slew_times`), whether it is
    fixed, as of an earlier plan, so that a search does not remove it, and
    whether it failed (of a fixed one).
    """

    request: Any
    satellite: str
    opportunity: int
    start: pd.Timestamp
    end: pd.Timestamp
    first: View
    last: View
    cost: float = 0.0
    volume: float = np.nan
    slew: tuple[Image | None, float] | None = None
    fixed: bool = False
    failed: bool = False


Timelines = dict[str, list[Image]]
"""The images of each satellite (by name), in order."""


def get_slew_times(timeline: list[Image], agility: Agility) -> list[float]:
    """
    Gets the time (seconds) of the slew to each image of a timeline, from the
    one before (or from nadir). Images keep theirs, as timelines share most
    of their images with others.
    """
    times = []
    previous = None
    for image in timeline:
        if image.slew is None or image.slew[0] is not previous:
            view = NADIR_VIEW if previous is None else previous.last
            angle = get_slew_angle(agility, view, image.first)
            image.slew = (previous, float(agility.get_slew_time(angle)))
        times.append(image.slew[1])
        previous = image
    return times


@dataclass(frozen=True)
class OrbitLimit:
    """
    The limit of the images of a satellite in each of its orbits, counted from
    0 at the start of the period. They are counted in whole microseconds, so
    that a time at the start of an orbit is in it however it is computed.

    Attributes:
        period (float): The orbital period (seconds).
        most (int): The most images that start in an orbit.
        start (pandas.Timestamp): The start of the period.
    """

    period: float
    most: int
    start: pd.Timestamp

    def get_orbits(self, microseconds):
        """
        Gets the orbits of times (whole microseconds from the start of the
        period, a number or an array).
        """
        return microseconds // round(self.period * 1e6)

    def get_orbit(self, time: pd.Timestamp) -> int:
        """Gets the orbit of a time."""
        return self.get_orbits(_count_microseconds(time - self.start))

    def get_start(self, orbit: int) -> pd.Timestamp:
        """Gets the start of an orbit."""
        return self.start + pd.Timedelta(microseconds=orbit * round(self.period * 1e6))

    def get_full_orbits(self, timeline: list[Image]) -> npt.NDArray:
        """Gets the orbits that have the most images of a timeline."""
        orbits = [self.get_orbit(image.start) for image in timeline]
        numbers, counts = np.unique(orbits, return_counts=True)
        return numbers[counts >= self.most]


def _count_microseconds(time: timedelta) -> int:
    """
    Gets the whole microseconds of a time.
    """
    return int(pd.Timedelta(time) // pd.Timedelta(microseconds=1))


def _add_seconds(
    start: pd.Timestamp, seconds: float, latest: pd.Timestamp, after: bool = True
) -> pd.Timestamp:
    """
    Gets the time of a number of seconds from a start, to the microsecond
    after (or before) it, or a latest time for one beyond that.
    """
    if seconds >= (latest - start).total_seconds():
        return latest
    round_ = math.ceil if after else math.floor
    # (within the rounding of the seconds, well below a microsecond)
    whole = round_(seconds * 1e6 - 1e-3 if after else seconds * 1e6 + 1e-3)
    return start + pd.Timedelta(microseconds=whole)


def _refine(
    holds: Callable[[npt.NDArray], npt.NDArray], before: int, found: int
) -> int:
    """
    Finds the first time (whole microseconds) at which a condition holds,
    after one at which it does not and up to one at which it does.
    """
    for step in _SEARCH_STEPS[1:]:
        times = np.arange(found, before, -step)[::-1]
        found = int(times[np.argmax(holds(times))])
        before = max(before, found - step)
    return found


def _find_first(
    conditions: tuple[
        Callable[[npt.NDArray], npt.NDArray], Callable[[npt.NDArray], npt.NDArray]
    ],
    last: int,
) -> int | None:
    """
    Finds the first time (whole microseconds, from 0 to a last one) at which
    two conditions hold, or `None` if they hold together at none. Searches
    times a second apart (and the last), and between two of them if both
    conditions hold at the later, or if one begins to hold as the other ends:
    they may then hold together for less than a second, from the time at
    which the one begins. (A condition that both begins and ends to hold
    between two of the times may be missed.)
    """

    def both(times: npt.NDArray) -> npt.NDArray:
        return conditions[0](times) & conditions[1](times)

    span = _SEARCH_TIMES * _SEARCH_STEPS[0]
    for first in range(0, last + 1, span):
        end = min(first + span, last)
        times = np.append(np.arange(first, end, _SEARCH_STEPS[0]), end)
        after = conditions[0](times)
        if not after.any():
            continue
        until = conditions[1](times)
        held = after & until
        if held[0]:
            return first
        crossed = (after[1:] & until[:-1]) | (until[1:] & after[:-1])
        for i in np.flatnonzero(held[1:] | crossed):
            before, found = int(times[i]), int(times[i + 1])
            if held[i + 1]:
                return _refine(both, before, found)
            found = _refine(conditions[0 if after[i + 1] else 1], before, found)
            if both(np.array([found]))[0]:
                return found
    return None


def _find_least(
    get_costs: Callable[[npt.NDArray], npt.NDArray], last: int
) -> tuple[int, float] | None:
    """
    Finds the time (whole microseconds, from 0 to a last one) of least cost,
    and its cost, or `None` if none is finite: the best of those a second
    apart (and the last), and then of those about it.
    """
    times = np.append(np.arange(0, last, _SEARCH_STEPS[0]), last)
    costs = get_costs(times)
    if not np.isfinite(costs).any():
        return None
    found = int(times[np.argmin(costs)])
    for before, step in zip(_SEARCH_STEPS, _SEARCH_STEPS[1:]):
        first = found - min(before, found) // step * step
        times = np.arange(first, min(found + before, last) + 1, step)
        costs = get_costs(times)
        found = int(times[np.argmin(costs)])
    return found, float(costs.min())


class _Gap(NamedTuple):
    """
    A gap between the images of a timeline: its position, the images before
    and after it (`None` before the first and after the last), and the span
    of time in which an image may be there.
    """

    position: int
    previous: Image | None
    following: Image | None
    opens: pd.Timestamp
    closes: pd.Timestamp


_Condition = Callable[[npt.NDArray], npt.NDArray]
"""A function of times (whole microseconds from an origin): whether something
holds at each, or a cost."""


@dataclass(frozen=True)
class Candidate:
    """
    An image of a request in an opportunity, to fit to the timeline of a
    satellite: after the slew to it from the previous image (or from nadir,
    at the start of the period), within the opportunity, leaving time to slew
    to the next image, and within the limits given.

    Attributes:
        timeline (list[Image]): The images of the satellite, in order.
        opportunity (Any): The opportunity (its `start` and `end`).
        pointing (Pointing): The pointing at the image's target.
        agility (Agility): The agility of the satellite.
        dwell (datetime.timedelta): The dwell time of the image.
        start (pandas.Timestamp): The start of the period.
        reach (float | None): The reach of the body (degrees from nadir, the
            field of regard), or `None` for no limit.
        orbit_limit (OrbitLimit | None): The most images in each orbit, if
            limited.
        bounds (tuple[pandas.Timestamp, pandas.Timestamp] | None): The times
            from and by which the request may be imaged, if limited.
        room (Room | None): The times at which there is room to store the
            image in each gap of the timeline, if limited.
        power (Power | None): Whether the battery has energy for the image at
            times, if limited.
        released (pandas.Timestamp | None): The time at which the satellite is
            released from an earlier plan, before which it does not slew to
            the image, if any.
    """

    timeline: list[Image]
    opportunity: Any
    pointing: Pointing
    agility: Agility
    dwell: timedelta
    start: pd.Timestamp
    reach: float | None = None
    orbit_limit: OrbitLimit | None = None
    bounds: tuple[pd.Timestamp, pd.Timestamp] | None = None
    room: Room | None = None
    power: Power | None = None
    released: pd.Timestamp | None = None

    def find_earliest(self) -> tuple[int, pd.Timestamp] | None:
        """
        Finds the earliest time at which the image fits the timeline (with a
        limit of the images in each orbit, in the earliest orbit with fewer).

        Returns:
            tuple[int, pandas.Timestamp] | None: the position at which to
                insert it in the timeline and its start, or `None` if it does
                not fit
        """
        for gap in self._get_gaps():
            time = self._find_earliest_in(gap)
            if time is not None:
                return gap.position, time
        return None

    def find_least_off_nadir(self) -> tuple[int, pd.Timestamp, float] | None:
        """
        Finds the time at which the image fits the timeline and its view is
        closest to nadir (in the middle of the image).

        Returns:
            tuple[int, pandas.Timestamp, float] | None: the position at which
                to insert it in the timeline, its start, and its off-nadir
                angle (degrees), or `None` if it does not fit
        """
        full = None
        if self.orbit_limit is not None:
            full = self.orbit_limit.get_full_orbits(self.timeline)
        best: tuple[int, pd.Timestamp, float] | None = None
        least = np.inf
        for gap in self._get_gaps():
            time = gap.opens.ceil("us")
            last = self._count_starts(gap, time)
            if last < 0:
                continue
            found = _find_least(self._get_costs(gap, time, full), last)
            if found is not None:
                time, cost = time + pd.Timedelta(microseconds=found[0]), found[1]
            else:
                # it may yet fit for less than a second
                time = self._find_earliest_in(gap)
                if time is None:
                    continue
                cost = self.pointing.view(time + pd.Timedelta(self.dwell) / 2).off_nadir
            if cost < least:
                best, least = (gap.position, time, cost), cost
        return best

    def _count_starts(self, gap: _Gap, time: pd.Timestamp) -> int:
        """
        Counts the whole microseconds from a time to the last at which the
        image may start in a gap, to end within it (negative without any).
        """
        return (gap.closes - pd.Timedelta(self.dwell) - time) // pd.Timedelta(
            microseconds=1
        )

    def _get_gaps(self) -> Iterator[_Gap]:
        """
        Gets the gaps of the timeline during the opportunity and the bounds
        of the request, in order, and in which there is room to store the
        image, if limited: the span of each is of the times at which there is.
        """
        opens, closes = self.opportunity.start, self.opportunity.end
        if self.bounds is not None:
            opens, closes = max(opens, self.bounds[0]), min(closes, self.bounds[1])
        if opens >= closes:
            return
        timeline = self.timeline
        for position in range(len(timeline) + 1):
            previous = timeline[position - 1] if position > 0 else None
            following = timeline[position] if position < len(timeline) else None
            free = self.start if previous is None else previous.end
            if following is not None and following.start <= opens:
                continue
            if free >= closes:
                return
            first, last = max(opens, free), closes
            if self.room is not None:
                begins, ends = (times[position] for times in self.room)
                if begins > ends:
                    continue
                if begins > 0:
                    first = max(first, _add_seconds(self.start, begins, closes))
                if np.isfinite(ends):
                    last = min(
                        last,
                        _add_seconds(self.start, ends, closes, False) + self.dwell,
                    )
                if first >= last:
                    continue
            yield _Gap(position, previous, following, first, last)

    def _find_earliest_in(self, gap: _Gap) -> pd.Timestamp | None:
        """
        Finds the earliest time at which the image fits in a gap, or `None` if
        it does not fit there. When an orbit holds the most images, tries
        again from the start of the next.
        """
        earliest = gap.opens
        full = None
        while True:
            time = earliest.ceil("us")
            found = _find_first(
                self._get_conditions(gap, time), self._count_starts(gap, time)
            )
            if found is None:
                return None
            time += pd.Timedelta(microseconds=found)
            if self.orbit_limit is None:
                return time
            if full is None:
                full = self.orbit_limit.get_full_orbits(self.timeline)
            orbit = self.orbit_limit.get_orbit(time)
            if orbit not in full:
                return time
            earliest = self.orbit_limit.get_start(orbit + 1)

    def _get_conditions(
        self, gap: _Gap, origin: pd.Timestamp
    ) -> tuple[_Condition, _Condition]:
        """
        Gets the conditions of the times at which the image fits in a gap.
        With the first, there is time to slew to its view from the previous
        image (or from nadir), from the time at which the satellite is free,
        its target is within the reach of the body at its start (as it begins
        to be when the target approaches), and the battery has energy for it.
        With the second, there is time to slew from its view to the next
        image, and its target is within reach at its end (as it ceases to be
        when the target recedes).

        Args:
            gap (_Gap): The gap.
            origin (pandas.Timestamp): The origin of the times.

        Returns:
            tuple[_Condition, _Condition]: the conditions
        """
        agility, pointing, following = self.agility, self.pointing, gap.following
        free = self.start if gap.previous is None else gap.previous.end
        if self.released is not None:
            free = max(free, self.released)
        view = NADIR_VIEW if gap.previous is None else gap.previous.last
        waited = (origin - free).total_seconds()
        offset = (origin - pointing.start).total_seconds()
        held = pd.Timedelta(self.dwell).total_seconds()

        def is_within(seconds: npt.NDArray) -> npt.NDArray:
            if self.reach is None:
                return np.ones(len(seconds), dtype=bool)
            return pointing.is_within(self.reach, offset + seconds, ANGLE_TOLERANCE)

        def get_next_slew_times(seconds: npt.NDArray) -> npt.NDArray:
            return agility.get_slew_time(
                pointing.get_slew_angles(
                    agility, following.first, offset + held + seconds
                )
            )

        def after(microseconds: npt.NDArray) -> npt.NDArray:
            seconds = microseconds * 1e-6
            slew_times = agility.get_slew_time(
                pointing.get_slew_angles(agility, view, offset + seconds)
            )
            fits = waited + seconds + _TIME_TOLERANCE >= slew_times
            fits &= is_within(seconds)
            if self.power is not None and fits.any():
                fits[fits] = has_energy(seconds[fits], slew_times[fits])
            return fits

        def has_energy(seconds: npt.NDArray, slew_times: npt.NDArray) -> npt.NDArray:
            after_image = None
            if following is not None:
                former = get_slew_angle(agility, view, following.first)
                after_image = (
                    (following.start - self.start).total_seconds(),
                    agility.get_slew_time(former),
                    get_next_slew_times(seconds),
                )
            elapsed = (origin - self.start).total_seconds()
            return self.power(elapsed + seconds, held, slew_times, after_image)

        def until(microseconds: npt.NDArray) -> npt.NDArray:
            seconds = microseconds * 1e-6
            within = is_within(held + seconds)
            if following is None:
                return within
            left = (following.start - origin).total_seconds() - held - seconds
            return (left + _TIME_TOLERANCE >= get_next_slew_times(seconds)) & within

        return after, until

    def _get_costs(
        self, gap: _Gap, origin: pd.Timestamp, full: npt.NDArray | None
    ) -> _Condition:
        """
        Gets the costs of the times of the image in a gap: the angle (degrees)
        of its view from nadir in the middle of the image, or infinite if it
        does not fit (see `_get_conditions`) or is in a full orbit.
        """
        after, until = self._get_conditions(gap, origin)
        offset = (origin - self.pointing.start).total_seconds()
        elapsed = _count_microseconds(origin - self.start)
        held = pd.Timedelta(self.dwell).total_seconds()

        def get_costs(microseconds: npt.NDArray) -> npt.NDArray:
            fits = after(microseconds) & until(microseconds)
            if self.orbit_limit is not None:
                since = elapsed + microseconds.astype(np.int64)
                fits &= ~np.isin(self.orbit_limit.get_orbits(since), full)
            # (rounded, so that the earliest of equal ones is the best)
            angles = self.pointing.get_off_nadir(
                offset + microseconds * 1e-6 + held / 2
            )
            return np.where(fits, np.round(angles, 6), np.inf)

        return get_costs
