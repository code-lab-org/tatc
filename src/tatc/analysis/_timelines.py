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
from typing import Any

import numpy as np
import numpy.typing as npt
import pandas as pd

from ..schemas.agility import Agility
from ._pointing import NADIR_VIEW, _get_slew_angle, _Pointing, _View

_ANGLE_TOLERANCE = 0.01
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


_Room = tuple[npt.NDArray, npt.NDArray]
"""The first and last times (seconds from the start of the period) at which
an image may start in each gap of a timeline, for its data to be stored."""

_Power = Callable[
    [npt.NDArray, float, npt.NDArray, "tuple[float, float, npt.NDArray] | None"],
    npt.NDArray,
]
"""Gets whether there is energy for an image at times (see
`EnergyLimit.can_power`)."""


@dataclass
class _Image:
    """
    An image scheduled on a satellite's timeline: its request, period, the
    pointing of its view (at its start and end), its cost, by which to
    prefer other times for it (see `_fit_least`), the volume of its data
    (bits, `NaN` if not known), the last previous image from which the time
    (seconds) of the slew to it was found (see `get_slew_times`), and whether
    it is fixed, as of an earlier plan, so that a search does not remove it.
    """

    request: Any
    satellite: str
    opportunity: int
    start: pd.Timestamp
    end: pd.Timestamp
    first: _View
    last: _View
    cost: float = 0.0
    volume: float = np.nan
    slew: tuple[_Image | None, float] | None = None
    fixed: bool = False


def get_slew_times(timeline: list[_Image], agility: Agility) -> list[float]:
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
            angle = _get_slew_angle(agility, view, image.first)
            image.slew = (previous, float(agility.get_slew_time(angle)))
        times.append(image.slew[1])
        previous = image
    return times


def _get_free_time(
    previous: _Image | None, start: pd.Timestamp, released: pd.Timestamp | None
) -> pd.Timestamp:
    """
    Gets the time from which a satellite may slew to an image: from the end of
    the previous one (or from the start of the period), and not before it is
    released from an earlier plan, if given.
    """
    free = start if previous is None else previous.end
    return free if released is None else max(free, released)


def _count_microseconds(time: timedelta) -> int:
    """
    Gets the whole microseconds of a time.
    """
    return int(pd.Timedelta(time) // pd.Timedelta(microseconds=1))


def _get_orbits(microseconds, period: float):
    """
    Gets the orbits (counted from 0 at the start of the period) of times
    (whole microseconds from the start, a number or an array), for an orbital
    period (seconds, to the microsecond). They are counted in integers, so
    that a time at the start of an orbit is in it however it is computed.
    """
    return microseconds // round(period * 1e6)


def _get_orbit(time: pd.Timestamp, start: pd.Timestamp, period: float) -> int:
    """
    Gets the orbit of a time (see `_get_orbits`).
    """
    return _get_orbits(_count_microseconds(time - start), period)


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


def _get_gaps(
    timeline: list[_Image],
    opportunity: Any,
    start: pd.Timestamp,
    bounds: tuple[pd.Timestamp, pd.Timestamp] | None,
    room: tuple[_Room, timedelta] | None = None,
) -> Iterator[
    tuple[int, tuple[_Image | None, _Image | None], tuple[pd.Timestamp, pd.Timestamp]]
]:
    """
    Gets the gaps between the images of a timeline (and before the first and
    after the last) during an opportunity and its request's bounds, in order:
    the position of each, the images before and after it, and the span of
    time in it. With the first and last times at which there is room to store
    an image that starts in each gap (seconds from the start of the period),
    and its dwell time, the span is of those.
    """
    opens, closes = opportunity.start, opportunity.end
    if bounds is not None:
        opens, closes = max(opens, bounds[0]), min(closes, bounds[1])
    if opens >= closes:
        return
    for position in range(len(timeline) + 1):
        previous = timeline[position - 1] if position > 0 else None
        following = timeline[position] if position < len(timeline) else None
        free = start if previous is None else previous.end
        if following is not None and following.start <= opens:
            continue
        if free >= closes:
            return
        first, last = max(opens, free), closes
        if room is not None:
            (firsts, lasts), dwell = room
            if firsts[position] > lasts[position]:
                continue
            if firsts[position] > 0:
                first = max(first, _add_seconds(start, firsts[position], closes))
            if np.isfinite(lasts[position]):
                last = min(
                    last, _add_seconds(start, lasts[position], closes, False) + dwell
                )
            if first >= last:
                continue
        yield position, (previous, following), (first, last)


def _fit(
    timeline: list[_Image],
    opportunity: Any,
    pointing: _Pointing,
    agility: Agility,
    dwell: timedelta,
    start: pd.Timestamp,
    reach: float | None,
    *,
    limit: tuple[float, int] | None = None,
    bounds: tuple[pd.Timestamp, pd.Timestamp] | None = None,
    room: _Room | None = None,
    power: _Power | None = None,
    released: pd.Timestamp | None = None,
) -> tuple[int, pd.Timestamp] | None:
    """
    Finds the earliest time at which an image of an opportunity fits a
    satellite's timeline (its images, in order): after the slew to it from
    the previous image (or from nadir, at the start of the period), within
    the opportunity, its request's bounds (the times from and by which it
    may be imaged, if given), and the reach of the body (the field of
    regard, unless None), leaving time to slew to the next image, and, with
    a limit (an orbital period in seconds and a number of images), in an
    orbit with fewer images than the limit (the earliest such orbit), and,
    with the room for its data, while there is room to store it, and with the
    power for it, while its battery has the energy. The slew to it is not
    before the satellite is released from an earlier plan, if given. Returns the
    position at which to insert it in the timeline and its start, or `None`
    if it does not fit.
    """
    for position, neighbors, span in _get_gaps(
        timeline, opportunity, start, bounds, None if room is None else (room, dwell)
    ):
        fitted = _fit_between(
            neighbors,
            pointing,
            agility,
            dwell,
            span,
            start,
            reach,
            limit,
            timeline,
            power,
            released,
        )
        if fitted is not None:
            return position, fitted
    return None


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


def _get_conditions(
    neighbors: tuple[_Image | None, _Image | None],
    pointing: _Pointing,
    agility: Agility,
    dwell: timedelta,
    times: tuple[pd.Timestamp, pd.Timestamp],
    reach: float | None = None,
    energy: tuple[_Power, pd.Timestamp] | None = None,
) -> tuple[Callable[[npt.NDArray], npt.NDArray], Callable[[npt.NDArray], npt.NDArray]]:
    """
    Gets the conditions of the times at which an image fits between two images
    of a timeline (or the start of the period, or none after it): that there
    is time to slew to its view from the previous image (or from nadir), from
    the time at which the satellite is free, and from its view to the next
    image; and that its target is within the reach of the body at its start (with
    the first condition, as it begins to be when the target approaches) and at
    its end (with the second, as it ceases to be when the target recedes).
    They are functions of whole microseconds from an origin.

    Args:
        neighbors (tuple[_Image | None, _Image | None]): The images.
        pointing (_Pointing): The pointing at the image's target.
        agility (Agility): The agility of the satellite.
        dwell (datetime.timedelta): The dwell time of the image.
        times (tuple[pandas.Timestamp, pandas.Timestamp]): The time at which
            the satellite is free, and the origin.
        reach (float | None): The reach of the body (degrees from nadir), or
            `None` for no limit.
        energy (tuple[_Power, pandas.Timestamp] | None): Whether the battery
            has energy for an image at times (with the first condition), from
            the start of the period, or `None` for no limit.

    Returns:
        tuple[Callable[[numpy.typing.NDArray], numpy.typing.NDArray], ...]:
            the conditions of the slews from the previous image and to the next
    """
    previous, following = neighbors
    free, origin = times
    view = NADIR_VIEW if previous is None else previous.last
    waited = (origin - free).total_seconds()
    offset = (origin - pointing.start).total_seconds()
    held = pd.Timedelta(dwell).total_seconds()

    def is_within(seconds: npt.NDArray) -> npt.NDArray:
        if reach is None:
            return np.ones(len(seconds), dtype=bool)
        return pointing.is_within(reach, offset + seconds, _ANGLE_TOLERANCE)

    def after(microseconds: npt.NDArray) -> npt.NDArray:
        seconds = microseconds * 1e-6
        slews = pointing.get_slew_angles(agility, view, offset + seconds)
        slew_times = agility.get_slew_time(slews)
        fits = (waited + seconds + _TIME_TOLERANCE >= slew_times) & is_within(seconds)
        if energy is not None and fits.any():
            fits[fits] = has_energy(seconds[fits], slew_times[fits])
        return fits

    def has_energy(seconds: npt.NDArray, slew_times: npt.NDArray) -> npt.NDArray:
        power, start = energy
        after_image = None
        if following is not None:
            former = agility.get_slew_time(
                _get_slew_angle(agility, view, following.first)
            )
            latter = agility.get_slew_time(
                pointing.get_slew_angles(
                    agility, following.first, offset + held + seconds
                )
            )
            after_image = ((following.start - start).total_seconds(), former, latter)
        elapsed = (origin - start).total_seconds()
        return power(elapsed + seconds, held, slew_times, after_image)

    def until(microseconds: npt.NDArray) -> npt.NDArray:
        seconds = microseconds * 1e-6
        within = is_within(held + seconds)
        if following is None:
            return within
        left = (following.start - origin).total_seconds() - held - seconds
        slews = pointing.get_slew_angles(
            agility, following.first, offset + held + seconds
        )
        return (left + _TIME_TOLERANCE >= agility.get_slew_time(slews)) & within

    return after, until


def _fit_between(
    neighbors: tuple[_Image | None, _Image | None],
    pointing: _Pointing,
    agility: Agility,
    dwell: timedelta,
    span: tuple[pd.Timestamp, pd.Timestamp],
    start: pd.Timestamp,
    reach: float | None,
    limit: tuple[float, int] | None,
    timeline: list[_Image],
    power: _Power | None = None,
    released: pd.Timestamp | None = None,
) -> pd.Timestamp | None:
    """
    Finds the earliest time at which an image fits between two images of a
    timeline (or the start of the period, or none after it), within a span
    of time (see `_fit`), or `None` if it does not fit there. When an orbit
    holds as many images as a limit, tries again from the start of the next.
    """
    free = _get_free_time(neighbors[0], start, released)
    earliest, closes = span
    while True:
        time = earliest.ceil("us")
        room = _find_first(
            _get_conditions(
                neighbors,
                pointing,
                agility,
                dwell,
                (free, time),
                reach,
                None if power is None else (power, start),
            ),
            (closes - pd.Timedelta(dwell) - time) // pd.Timedelta(microseconds=1),
        )
        if room is None:
            return None
        time += pd.Timedelta(microseconds=room)
        if limit is not None:
            period, most = limit
            orbit = _get_orbit(time, start, period)
            if (
                sum(
                    _get_orbit(image.start, start, period) == orbit
                    for image in timeline
                )
                >= most
            ):
                # the orbit is full: try from the start of the next one
                earliest = start + pd.Timedelta(
                    microseconds=(orbit + 1) * round(period * 1e6)
                )
                continue
        return time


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


def _get_costs(
    neighbors: tuple[_Image | None, _Image | None],
    pointing: _Pointing,
    agility: Agility,
    dwell: timedelta,
    times: tuple[pd.Timestamp, pd.Timestamp],
    reach: float | None,
    full: tuple[float, npt.NDArray] | None,
    power: _Power | None = None,
    released: pd.Timestamp | None = None,
) -> Callable[[npt.NDArray], npt.NDArray]:
    """
    Gets the costs of the times of an image between two others: the angle
    (degrees) of its view from nadir in the middle of the image, or infinite
    if it does not fit within the reach of the body (see `_get_conditions`)
    or is in a full orbit (of an orbital period, in seconds, from the
    start of the period). They are a function of whole microseconds from an
    origin, given with the start of the period.
    """
    start, origin = times
    free = _get_free_time(neighbors[0], start, released)
    after, until = _get_conditions(
        neighbors,
        pointing,
        agility,
        dwell,
        (free, origin),
        reach,
        None if power is None else (power, start),
    )
    offset = (origin - pointing.start).total_seconds()
    elapsed = _count_microseconds(origin - start)
    held = pd.Timedelta(dwell).total_seconds()

    def get_costs(microseconds: npt.NDArray) -> npt.NDArray:
        seconds = microseconds * 1e-6
        fits = after(microseconds) & until(microseconds)
        if full is not None:
            since = elapsed + microseconds.astype(np.int64)
            fits &= ~np.isin(_get_orbits(since, full[0]), full[1])
        # (rounded, so that the earliest of equal ones is the best)
        angles = pointing.get_off_nadir(offset + seconds + held / 2)
        return np.where(fits, np.round(angles, 6), np.inf)

    return get_costs


def _fit_least(
    timeline: list[_Image],
    opportunity: Any,
    pointing: _Pointing,
    agility: Agility,
    dwell: timedelta,
    start: pd.Timestamp,
    reach: float | None,
    *,
    limit: tuple[float, int] | None = None,
    bounds: tuple[pd.Timestamp, pd.Timestamp] | None = None,
    room: _Room | None = None,
    power: _Power | None = None,
    released: pd.Timestamp | None = None,
) -> tuple[int, pd.Timestamp, float] | None:
    """
    Finds the time at which an image of an opportunity fits a satellite's
    timeline (as `_fit`) and its view is closest to nadir (in the middle of
    the image). Returns the position at which to insert it in the timeline,
    its start, and its off-nadir angle (degrees), or `None` if it does not
    fit.
    """
    full = None
    if limit is not None:
        orbits = [_get_orbit(image.start, start, limit[0]) for image in timeline]
        numbers, counts = np.unique(orbits, return_counts=True)
        full = (limit[0], numbers[counts >= limit[1]])
    best: tuple[int, pd.Timestamp, float] | None = None
    least = np.inf
    for position, neighbors, span in _get_gaps(
        timeline, opportunity, start, bounds, None if room is None else (room, dwell)
    ):
        time = span[0].ceil("us")
        last = (span[1] - pd.Timedelta(dwell) - time) // pd.Timedelta(microseconds=1)
        if last < 0:
            continue
        found = _find_least(
            _get_costs(
                neighbors,
                pointing,
                agility,
                dwell,
                (start, time),
                reach,
                full,
                power,
                released,
            ),
            last,
        )
        if found is not None:
            time, cost = time + pd.Timedelta(microseconds=found[0]), found[1]
        else:
            # it may yet fit for less than a second
            fitted = _fit_between(
                neighbors,
                pointing,
                agility,
                dwell,
                span,
                start,
                reach,
                limit,
                timeline,
                power,
                released,
            )
            if fitted is None:
                continue
            time, middle = fitted, fitted + pd.Timedelta(dwell) / 2
            cost = pointing.view(middle).off_nadir
        if cost < least:
            best, least = (position, time, cost), cost
    return best
