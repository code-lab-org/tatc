"""
The timelines of agile satellites (see `tatc.analysis.tasking`): their images,
in order, and the times at which another image fits between them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from datetime import timedelta
from typing import Any

import numpy as np
import numpy.typing as npt
import pandas as pd

from ..schemas.agility import Agility
from ._pointing import NADIR_VIEW, _Pointing, _View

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


@dataclass
class _Image:
    """
    An image scheduled on a satellite's timeline: its request, period, and
    the pointing of its view (at its start and end).
    """

    request: Any
    satellite: str
    opportunity: int
    start: pd.Timestamp
    end: pd.Timestamp
    first: _View
    last: _View


def _get_orbit(time: pd.Timestamp, start: pd.Timestamp, period: float) -> int:
    """
    Gets the orbit (counted from 0 at the start of the period) of a time, for
    an orbital period (seconds).
    """
    return int((time - start).total_seconds() // period)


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
) -> tuple[int, pd.Timestamp] | None:
    """
    Finds the earliest time at which an image of an opportunity fits a
    satellite's timeline (its images, in order): after the slew to it from
    the previous image (or from nadir, at the start of the period), within
    the opportunity, its request's bounds (the times from and by which it
    may be imaged, if given), and the reach of the body (the field of
    regard, unless None), leaving time to slew to the next image, and, with
    a limit (an orbital period in seconds and a number of images), in an
    orbit with fewer images than the limit (the earliest such orbit). Returns
    the position at which to insert it in the timeline and its start, or
    `None` if it does not fit.
    """
    opens, closes = opportunity.start, opportunity.end
    if bounds is not None:
        opens, closes = max(opens, bounds[0]), min(closes, bounds[1])
    if opens >= closes:
        return None
    for position in range(len(timeline) + 1):
        previous = timeline[position - 1] if position > 0 else None
        following = timeline[position] if position < len(timeline) else None
        free = start if previous is None else previous.end
        if following is not None and following.start <= opens:
            continue
        if free >= closes:
            break
        fitted = _fit_between(
            (previous, following),
            pointing,
            agility,
            dwell,
            (max(opens, free), closes),
            start,
            reach,
            limit,
            timeline,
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
) -> tuple[Callable[[npt.NDArray], npt.NDArray], Callable[[npt.NDArray], npt.NDArray]]:
    """
    Gets the conditions of the times at which an image fits between two images
    of a timeline (or the start of the period, or none after it): that there
    is time to slew to its view from the previous image (or from nadir), from
    the time at which the satellite is free, and from its view to the next
    image. They are functions of whole microseconds from an origin.

    Args:
        neighbors (tuple[_Image | None, _Image | None]): The images.
        pointing (_Pointing): The pointing at the image's target.
        agility (Agility): The agility of the satellite.
        dwell (datetime.timedelta): The dwell time of the image.
        times (tuple[pandas.Timestamp, pandas.Timestamp]): The time at which
            the satellite is free, and the origin.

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

    def after(microseconds: npt.NDArray) -> npt.NDArray:
        seconds = microseconds * 1e-6
        slews = pointing.get_slew_angles(agility, view, offset + seconds)
        return waited + seconds + _TIME_TOLERANCE >= agility.get_slew_time(slews)

    def until(microseconds: npt.NDArray) -> npt.NDArray:
        if following is None:
            return np.ones(len(microseconds), dtype=bool)
        seconds = microseconds * 1e-6
        left = (following.start - origin).total_seconds() - held - seconds
        slews = pointing.get_slew_angles(
            agility, following.first, offset + held + seconds
        )
        return left + _TIME_TOLERANCE >= agility.get_slew_time(slews)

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
) -> pd.Timestamp | None:
    """
    Finds the earliest time at which an image fits between two images of a
    timeline (or the start of the period, or none after it), within a span
    of time (see `_fit`), or `None` if it does not fit there. When an orbit
    holds as many images as a limit, tries again from the start of the next.
    """
    previous, _ = neighbors
    free = start if previous is None else previous.end
    earliest, closes = span
    while True:
        time = earliest.ceil("us")
        room = _find_first(
            _get_conditions(neighbors, pointing, agility, dwell, (free, time)),
            (closes - pd.Timedelta(dwell) - time) // pd.Timedelta(microseconds=1),
        )
        if room is None:
            return None
        time += pd.Timedelta(microseconds=room)
        finish = time + pd.Timedelta(dwell)
        if reach is not None and any(
            pointing.view(t).off_nadir > reach + _ANGLE_TOLERANCE
            for t in (time, finish)
        ):
            return None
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
                # the orbit is full: try from the start of the next one (the
                # first microsecond counted in it, whatever the rounding)
                earliest = (start + pd.Timedelta(seconds=(orbit + 1) * period)).ceil(
                    "us"
                )
                while _get_orbit(earliest, start, period) <= orbit:
                    earliest += pd.Timedelta(microseconds=1)
                continue
        return time
