"""
Methods to task agile satellites: to schedule images of requested targets
(each a place, with the time from which it may be imaged, an optional time by
which it must be, and a priority) by satellites that turn (slew) their bodies
to point a narrow instrument at each target in turn, within their fields of
regard, taking time to slew between targets (see `tatc.schemas.Agility`).

The opportunities of each request are the periods in which a satellite may
point at its target (`collect_imaging_opportunities`). A schedule assigns
requests to opportunities so that each satellite has time to slew between its
images (`schedule_tasks`), and gives the images as observations (with the
columns of `collect_observations`, so that latencies and responses follow, see
`compute_latencies` and `compute_event_responses`) and the attitude of each
satellite over time (a `tatc.schemas.AttitudeSchedule`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import pandas as pd
from skyfield.api import wgs84

from ..schemas.agility import Agility
from ..schemas.attitude import Attitude, AttitudeSchedule, TargetAttitude
from ..schemas.instrument import Instrument
from ..schemas.space import Satellite
from ..schemas.space.base_constellation import BaseConstellation
from ..schemas.surface.point import Point
from .._core.geometry import hash_geometries
from ._inputs import check_distinct_names, get_instrument_indices, to_geographic
from ._platforms import SATELLITE
from .._core.time import (
    check_time_window,
    to_time,
)
from .communications.commanding import compute_command_times
from .point_sampling import collect_observations
from ._frames import (
    DURATION,
    FLOAT,
    OBJECT,
    PLATFORM_ANGLES,
    STRING,
    TARGET,
    TIME,
    build_empty_frame,
    get_empty_observation_frame,
)
from ._tasking_inputs import _check_opportunities, _get_dwells
from ._pointing import NADIR_VIEW, _get_slew_angle, _Pointing, _View

_ENVELOPE_FIELDS = (
    "field_of_regard",
    "req_self_sunlit",
    "req_target_sunlit",
    "min_target_solar_elevation",
    "max_target_solar_elevation",
    "min_target_glint_angle",
    "max_target_glint_angle",
    "nadir_reference",
)
"""The fields of an instrument that bound the opportunities to point it at
a target: its field of regard (the cone about nadir within which the body may
point it) and the conditions of its observations."""

_OPPORTUNITY_TYPES = {
    "request": OBJECT,
    **TARGET,
    "satellite": STRING,
    "start": TIME,
    "end": TIME,
}
"""The type of each column of imaging opportunities."""

OPPORTUNITY_COLUMNS = tuple(_OPPORTUNITY_TYPES)
"""tuple[str, ...]: The columns of imaging opportunities (see
`collect_imaging_opportunities`)."""

_IMAGE_TYPES = {
    **PLATFORM_ANGLES,
    "request": OBJECT,
    "roll": FLOAT,
    "pitch": FLOAT,
    "off_nadir": FLOAT,
    "slew_angle": FLOAT,
    "slew_time": DURATION,
}
"""The type of each column of the images of a tasking plan after those of
observations (see `TaskingPlan.observations`)."""


def _get_members(satellites) -> list[Satellite]:
    """
    Gets the satellites of satellites and constellations (their members),
    which must have distinct names, as plans name them.
    """
    if isinstance(satellites, (Satellite, BaseConstellation)):
        satellites = [satellites]
    members = []
    for satellite in satellites:
        if isinstance(satellite, BaseConstellation):
            members.extend(satellite.generate_members())
        else:
            members.append(satellite)
    check_distinct_names(members, SATELLITE, SATELLITE.argument)
    return members


def _get_window(
    requests: gpd.GeoDataFrame, start: datetime, end: datetime
) -> tuple[pd.Series, pd.Series]:
    """
    Gets the time from which each request may be imaged (its `onset`, or the
    start) and by which it must be (its `expires` time, or the end), within
    the period (timezone-aware, UTC).
    """
    first = pd.Series(pd.Timestamp(start), index=requests.index).dt.tz_convert("UTC")
    last = pd.Series(pd.Timestamp(end), index=requests.index).dt.tz_convert("UTC")
    if "onset" in requests.columns:
        onset = pd.to_datetime(requests["onset"], utc=True)
        first = onset.where(onset > first, first).fillna(first)
    if "expires" in requests.columns:
        expires = pd.to_datetime(requests["expires"], utc=True)
        last = expires.where(expires < last, last).fillna(last)
    return first, last


def _get_envelope(instrument: Instrument) -> Instrument:
    """
    Gets an instrument that observes a target whenever the body may point the
    instrument at it: within its field of regard, with its conditions.
    """
    values = {field: getattr(instrument, field) for field in _ENVELOPE_FIELDS}
    return Instrument(name=instrument.name, **values)


def _get_imager_index(satellite: Satellite, instrument_index: int | None) -> int | None:
    """
    Gets the index of the instrument with which a satellite images targets:
    the given index (which must not be a sounder's), or, if None, that of its
    first instrument that is not a sounder (None if it has only sounders,
    which view no targets).
    """
    indices = get_instrument_indices(satellite, instrument_index)
    return indices[0] if indices else None


def collect_imaging_opportunities(
    satellites,
    requests: gpd.GeoDataFrame,
    start: datetime,
    end: datetime,
    *,
    instrument_index: int | None = 0,
    uplinks: pd.DataFrame | None = None,
    command_delay: timedelta = timedelta(0),
) -> gpd.GeoDataFrame:
    """
    Collects the opportunities to image requested targets: the periods in
    which a satellite may point its instrument at a request's target, within
    the instrument's field of regard (a cone about nadir, the reach of the
    body's slews) and its conditions (such as a sunlit target), from the time
    from which the request may be imaged (its `onset`) to the time by which
    it must be (its `expires` time), within the period. With `uplinks`, a
    satellite may image a request only once it receives its command, at its
    first uplink contact at or after the onset (plus a `command_delay`, see
    `compute_command_times`).

    Args:
        satellites (Satellite | BaseConstellation | list): The satellites (or
            constellations).
        requests (geopandas.GeoDataFrame): The requests: the target of each
            (a point), and optionally its `onset` and `expires` times (`NaT`
            for none; times without time zones are UTC).
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        instrument_index (int | None): The index of the instrument of each
            satellite that images the targets, which is not a sounder (see
            `tatc.schemas.LimbSounder`, `tatc.schemas.OccultationReceiver`, and
            `tatc.schemas.ReflectometryReceiver`),
            or None for each satellite's first instrument that is not a
            sounder (skipping satellites with only sounders).
        uplinks (pandas.DataFrame | None): The uplink contacts of the
            satellites (see `collect_downlinks` and `collect_relay_contacts`),
            by which they are commanded, or `None` for satellites commanded
            at the onsets.
        command_delay (datetime.timedelta): The time from a request's onset
            to when its command may be sent.

    Returns:
        geopandas.GeoDataFrame: A row for each opportunity, sorted by start
        time, with columns (`OPPORTUNITY_COLUMNS`):

        - `request`: the label of its request (from the index of the requests)
        - `target_hash` and `geometry`: the target
        - `satellite`: the name of the satellite
        - `start` and `end`: when the opportunity starts and ends (UTC)

    Raises:
        ValueError: If the times of the period are not timezone-aware, the
            labels of the requests are not unique, or satellites have the
            same name.
    """
    check_time_window(start, end)
    if not isinstance(requests, gpd.GeoDataFrame):
        raise TypeError(
            f"requests must be a GeoDataFrame, not a {type(requests).__name__}"
        )
    if not requests.index.is_unique:
        raise ValueError("the labels of the requests (their index) must be unique")
    first, last = _get_window(requests, start, end)
    targets = to_geographic(requests.geometry)
    hashes = pd.Series(hash_geometries(targets), index=requests.index)
    places = targets[~hashes.duplicated().to_numpy()]
    frames = []
    for satellite in _get_members(satellites):
        # a sounder (which views no targets) cannot be pointed at one
        index = _get_imager_index(satellite, instrument_index)
        if index is None or len(places) == 0:
            continue
        instrument = satellite.instruments[index]
        envelope = satellite.model_copy(
            update={"instruments": [_get_envelope(instrument)], "attitude": None}
        )
        access = collect_observations(places, envelope, start, end)
        if len(access) == 0:
            continue
        matched = (
            pd.DataFrame({"request": requests.index, "target_hash": hashes.to_numpy()})
            .merge(
                pd.DataFrame(
                    {
                        "target_hash": access["target_hash"].to_numpy(),
                        "window_start": pd.to_datetime(access["start"], utc=True).array,
                        "window_end": pd.to_datetime(access["end"], utc=True).array,
                    }
                ),
                on="target_hash",
            )
            .assign(satellite=satellite.name)
        )
        matched["start"] = np.maximum(
            matched["window_start"].array, first.loc[matched["request"]].array
        )
        matched["end"] = np.minimum(
            matched["window_end"].array, last.loc[matched["request"]].array
        )
        if uplinks is not None:
            # not before the satellite receives its command (never, if NaT)
            commanded = compute_command_times(
                matched["satellite"].to_numpy(),
                first.loc[matched["request"]].array,
                uplinks,
                delay=command_delay,
            )
            matched["start"] = matched["start"].where(
                matched["start"] >= commanded, commanded
            )
        frames.append(matched[matched["start"] < matched["end"]])
    if not frames:
        return build_empty_frame(_OPPORTUNITY_TYPES)
    found = pd.concat(frames, ignore_index=True)
    found["geometry"] = targets.loc[found["request"]].to_numpy()
    found = found.sort_values(["start", "satellite"], kind="stable").reset_index(
        drop=True
    )
    return gpd.GeoDataFrame(
        found[list(OPPORTUNITY_COLUMNS)], geometry="geometry", crs="EPSG:4326"
    )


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


@dataclass
class TaskingPlan:
    """
    A schedule of images of requested targets by agile satellites (see
    `schedule_tasks`).
    """

    observations: gpd.GeoDataFrame
    """geopandas.GeoDataFrame: The images, as observations (with the columns
    of `collect_observations`: `target_hash`, `geometry`, `satellite`,
    `instrument`, `start`, `epoch`, and `end` of each image, and the
    elevation and azimuth of the satellite seen from its target at its
    epoch, `platform_alt` and `platform_az`), with the label of each one's
    `request`, the `roll`, `pitch`, and `off_nadir` angles (degrees) of the
    body that point its view at its target at its epoch, and the angle
    (degrees) and time of the slew to it from the previous image (or from
    nadir), `slew_angle` and `slew_time`, in order of start."""
    unscheduled: gpd.GeoDataFrame
    """geopandas.GeoDataFrame: The requests without images."""
    attitudes: dict[str, AttitudeSchedule]
    """dict[str, AttitudeSchedule]: The attitude of each satellite over time
    (by name): pointing at the target of each image during it (see
    `tatc.schemas.TargetAttitude`), and at nadir, without observing, between
    images (as while slewing)."""
    members: list[Satellite] = field(repr=False, default_factory=list)
    """list[Satellite]: The satellites (members of constellations)."""

    def satellites(self) -> list[Satellite]:
        """
        Gets the satellites with the attitudes of the plan, from which to
        analyze what they observe (such as with `collect_observations`).

        Returns:
            list[Satellite]: the satellites
        """
        return [
            satellite.model_copy(update={"attitude": self.attitudes[satellite.name]})
            for satellite in self.members
        ]


def _get_agility(agility: Agility | Mapping[str, Agility], name: str) -> Agility:
    """
    Gets the agility of a satellite (by name), of one agility or a mapping of
    satellites to agilities.
    """
    if isinstance(agility, Agility):
        return agility
    if name not in agility:
        raise ValueError(f"no agility of satellite {name!r}")
    return agility[name]


ORDERS = ("priority", "profit", "flexibility")
"""tuple[str, ...]: The rules by which to order requests to schedule them
(see `schedule_tasks`)."""


def _get_values(requests: gpd.GeoDataFrame, column: str) -> npt.NDArray:
    """
    Gets the values of a column of requests, such as their priorities or
    profits: 1 where missing (or without the column).
    """
    if column not in requests.columns:
        return np.ones(len(requests))
    return pd.to_numeric(requests[column]).fillna(1).to_numpy(dtype=float)


def _get_order(
    requests: gpd.GeoDataFrame,
    order: str | Sequence = "priority",
    opportunities: pd.DataFrame | None = None,
    bounds: tuple[pd.Series, pd.Series] | None = None,
) -> list:
    """
    Gets the labels of requests in the order in which to schedule them (see
    `schedule_tasks`): by priority (highest first, 1 if missing), by profit
    (highest first, 1 if missing), or by flexibility (fewest opportunities
    first, then least time of opportunity, then by priority, of the
    opportunities within the bounds of their requests, the times from and by
    which each may be imaged, if given), then by expiry
    (earliest first, then those that do not expire), then by onset (earliest
    first, from those without one, which may be imaged from the start of the
    period); or the order of a sequence of all their labels.
    """
    if not isinstance(order, str):
        labels = list(order)
        if len(labels) != len(requests) or set(labels) != set(requests.index):
            raise ValueError(
                "an order of requests must list the label of each request once"
            )
        return labels
    if order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS} or a sequence of labels")
    never = pd.Timestamp.max.tz_localize("UTC")
    always = pd.Timestamp.min.tz_localize("UTC")
    count = np.zeros(len(requests))
    span = np.zeros(len(requests))
    if order == "flexibility" and opportunities is not None and len(opportunities):
        labels = opportunities["request"].to_numpy()
        opens, closes = opportunities["start"].array, opportunities["end"].array
        if bounds is not None:
            opens = np.maximum(opens, bounds[0].loc[labels].array)
            closes = np.minimum(closes, bounds[1].loc[labels].array)
        seconds = pd.Series((closes - opens) / pd.Timedelta(seconds=1))
        open_ = seconds.to_numpy() > 0
        grouped = seconds[open_].groupby(labels[open_])
        count = grouped.size().reindex(requests.index, fill_value=0).to_numpy()
        span = grouped.sum().reindex(requests.index, fill_value=0).to_numpy()
    keys = pd.DataFrame(
        {
            # requests without opportunities, which cannot be imaged, last
            "count": np.where(count > 0, count, np.inf),
            "span": span,
            "value": -_get_values(
                requests, "profit" if order == "profit" else "priority"
            ),
            "expires": (
                pd.to_datetime(requests["expires"], utc=True)
                .astype("datetime64[ns, UTC]")
                .fillna(never)
                .array
                if "expires" in requests.columns
                else [never] * len(requests)
            ),
            "onset": (
                pd.to_datetime(requests["onset"], utc=True)
                .astype("datetime64[ns, UTC]")
                .fillna(always)
                .array
                if "onset" in requests.columns
                else [always] * len(requests)
            ),
            "position": np.arange(len(requests)),
        },
        index=requests.index,
    )
    columns = ["value", "expires", "onset", "position"]
    if order == "flexibility":
        columns = ["count", "span", *columns]
    return list(keys.sort_values(columns).index)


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
    reach: float | None = None,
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
        return (
            waited + seconds + _TIME_TOLERANCE >= agility.get_slew_time(slews)
        ) & is_within(seconds)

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
            _get_conditions(neighbors, pointing, agility, dwell, (free, time), reach),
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
                # the orbit is full: try from the start of the next one (the
                # first microsecond counted in it, whatever the rounding)
                earliest = (start + pd.Timedelta(seconds=(orbit + 1) * period)).ceil(
                    "us"
                )
                while _get_orbit(earliest, start, period) <= orbit:
                    earliest += pd.Timedelta(microseconds=1)
                continue
        return time


def schedule_tasks(  # pylint: disable=too-many-arguments,too-many-locals,too-many-statements
    satellites,
    requests: gpd.GeoDataFrame,
    start: datetime,
    end: datetime,
    agility: Agility | Mapping[str, Agility],
    *,
    dwell: timedelta | None = None,
    order: str | Sequence = "priority",
    max_images_per_orbit: int | None = None,
    opportunities: gpd.GeoDataFrame | None = None,
    instrument_index: int | None = 0,
    pointing_step: timedelta = timedelta(seconds=1),
    uplinks: pd.DataFrame | None = None,
    command_delay: timedelta = timedelta(0),
) -> TaskingPlan:
    """
    Schedules images of requested targets by agile satellites, each of which
    slews its body to point its instrument at one target at a time, within
    the instrument's field of regard (a cone about nadir), and images it for
    a dwell time (see `collect_imaging_opportunities`). Requests are
    scheduled in an order, each at the earliest time of its opportunities
    (on any satellite) at which its image fits the satellite's timeline: after
    the slew from the previous image (from nadir, at the start of the
    period), and leaving time to slew to the next (see
    `tatc.schemas.Agility`). A request without such a time is not scheduled.
    This greedy insertion favors the requests first in order, and does not
    revisit earlier choices.

    The order is by priority (highest first), by profit (highest first), or
    by flexibility (the fewest opportunities first, then the least time of
    opportunity, then the highest priority, as for the most images), each
    then by expiry (earliest first) and onset; or the order of a sequence of
    the labels of all requests (such as for randomized passes).

    The angle of a slew is that between the views (from the satellite,
    relative to its nadir and direction of motion) at the end of one image
    and the start of the next, as the agility measures it: the turn of the
    body relative to the orbit's frame, which itself turns with the orbit.
    Each request is imaged once. The momentum, power, and data of the
    satellites do not limit their images, except for a limit to the images
    of each satellite in each orbit (counted from the start of the period
    by its orbital period), as of budgets of energy or data by orbit.

    Opportunities may be given, rather than collected from the satellites'
    tracks (such as those of other tools, for comparisons), taken as they
    are: the opportunities of the requests, on satellites among those given,
    each optionally with the `roll`, `pitch`, and `yaw` angles (degrees) of
    the body that point its view at its target, as sequences sampled at the
    pointing step from its start (held beyond the last). With angles, the
    opportunities are taken as within reach throughout, and the slews
    between them as the agility measures them by their angles.

    The plan's observations are its images. The attitudes of its satellites
    point their instruments at each target throughout its image, and do not
    observe between images (see `TaskingPlan.satellites`), for analyses of
    what they see. Analyses that time the observations of a pointed
    instrument by the sweep of its view over a target (such as
    `collect_observations`) may not recover every image from these
    attitudes, since a view that tracks a target does not sweep over it.

    Args:
        satellites (Satellite | BaseConstellation | list): The satellites (or
            constellations), each with its instrument.
        requests (geopandas.GeoDataFrame): The requests: the target of each
            (a point), and optionally its `onset` and `expires` times (`NaT`
            for none; times without time zones are UTC), `priority` and
            `profit` (higher first; by default, 1), and `dwell` time (a
            `timedelta` or seconds; by default, the dwell time).
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        agility (Agility | Mapping[str, Agility]): The agility of the
            satellites, or of each (by name).
        dwell (datetime.timedelta | None): The time to image a target
            (positive), for which the body holds its view on it, such as the
            exposure of a frame or the time to scan a scene, or `None` for
            the dwell times of the requests.
        order (str | Sequence): The order in which to schedule requests:
            `priority`, `profit`, or `flexibility`, or a sequence of the
            labels of all requests.
        max_images_per_orbit (int | None): The most images of each satellite
            in each orbit, or `None` for no limit.
        opportunities (geopandas.GeoDataFrame | None): The opportunities to
            image the requests (with the columns of
            `collect_imaging_opportunities`, and optionally `roll` and
            `pitch` angles, with or without `yaw` angles), or `None` to collect them. Requests
            are imaged within them only from their `onset` to their `expires`
            time, within the period, as within collected ones.
        instrument_index (int | None): The index of the instrument of each
            satellite that images the targets, which is not a sounder, or None
            for each satellite's first instrument that is not a sounder
            (satellites with only sounders image no targets).
        pointing_step (datetime.timedelta): The step at which to sample the
            pointing at each target over its opportunities (and at which given
            angles are sampled).
        uplinks (pandas.DataFrame | None): The uplink contacts of the
            satellites, by which they receive the requests (see
            `collect_imaging_opportunities`), or `None` for requests known
            to the satellites at their onsets.
        command_delay (datetime.timedelta): The time from a request's onset
            to when its command may be sent.

    Returns:
        TaskingPlan: the plan

    Raises:
        ValueError: If a dwell time is missing or not positive, the order is
            not a rule or does not list every request once, the limit of
            images by orbit is not positive, given opportunities lack
            columns, are of unknown requests or satellites, have angles
            other than both roll and pitch (and optionally yaw) or that are
            not finite or not of as many samples, or come with uplinks, the
            times of the period are not timezone-aware, the
            labels of the requests are not unique, satellites have the same
            name, or a satellite has no agility.

    Example:
        The images of two cities by an agile satellite, that of the first with
        priority (see the example of `collect_observations` for the other
        inputs)::

            import geopandas as gpd
            from tatc.analysis import schedule_tasks
            from tatc.schemas import Agility

            requests = gpd.GeoDataFrame(
                {"priority": [2, 1]}, geometry=points, crs="EPSG:4326"
            )
            plan = schedule_tasks(
                satellite,
                requests,
                start,
                end,
                Agility(max_rate=1),  # degrees per second
                dwell=timedelta(seconds=10),
            )
    """
    dwells = _get_dwells(requests, dwell)
    if max_images_per_orbit is not None and max_images_per_orbit < 1:
        raise ValueError(
            f"the limit of images by orbit must be positive, not {max_images_per_orbit}"
        )
    members = _get_members(satellites)
    by_name = {satellite.name: satellite for satellite in members}
    imagers = {
        satellite.name: _get_imager_index(satellite, instrument_index)
        for satellite in members
    }
    for name, index in imagers.items():
        if index is not None:
            # every satellite that images has an agility
            _get_agility(agility, name)
    if opportunities is None:
        opportunities = collect_imaging_opportunities(
            members,
            requests,
            start,
            end,
            instrument_index=instrument_index,
            uplinks=uplinks,
            command_delay=command_delay,
        )
    else:
        check_time_window(start, end)
        if not requests.index.is_unique:
            raise ValueError("the labels of the requests (their index) must be unique")
        opportunities = _check_opportunities(
            opportunities, requests, imagers, uplinks, OPPORTUNITY_COLUMNS
        )
    sampled = {"roll", "pitch"} <= set(opportunities.columns)
    period_start = pd.Timestamp(start).tz_convert("UTC")
    # the times from and by which each request may be imaged, which bound
    # given opportunities as they bound collected ones
    first, last = _get_window(requests, start, end)
    timelines: dict[str, list[_Image]] = {name: [] for name in by_name}
    pointings: dict[int, _Pointing] = {}
    # each opportunity's fields (by label), read as attributes of a record
    # rather than of a pandas row, which is far slower in the loops below
    records = dict(zip(opportunities.index, opportunities.itertuples(index=False)))

    def pointing_of(index: int) -> _Pointing:
        if index not in pointings:
            record = records[index]
            satellite = by_name[record.satellite]
            if sampled:
                pointings[index] = _Pointing.from_samples(
                    record.start,
                    pointing_step,
                    record.roll,
                    record.pitch,
                    getattr(record, "yaw", None),
                )
            else:
                pointings[index] = _Pointing(
                    satellite,
                    satellite.instruments[imagers[satellite.name]],
                    record.geometry,
                    record.start,
                    record.end,
                    pointing_step,
                )
        return pointings[index]

    def reach_of(name: str) -> float:
        # the off-nadir reach of the body, or none for given angles, which
        # are within reach throughout
        if imagers[name] is None:
            return 0.0
        return (
            90.0
            if sampled
            else by_name[name].instruments[imagers[name]].field_of_regard / 2
        )

    def limit_of(name: str) -> tuple[float, int] | None:
        if max_images_per_orbit is None:
            return None
        period = by_name[name].orbit.get_orbit_period().total_seconds()
        return period, max_images_per_orbit

    by_request = opportunities.groupby("request", sort=False).groups
    scheduled = []
    for request in _get_order(requests, order, opportunities, (first, last)):
        # the earliest time at which the request's image fits any satellite's
        # timeline, of its opportunities (in order of start, none of which
        # can image it before it starts)
        best: tuple[Any, int, pd.Timestamp] | None = None
        best_time: pd.Timestamp | None = None
        for index in by_request.get(request, []):
            opportunity = records[index]
            if best_time is not None and opportunity.start >= best_time:
                break
            name = opportunity.satellite
            fitted = _fit(
                timelines[name],
                opportunity,
                pointing_of(index),
                _get_agility(agility, name),
                dwells[request],
                period_start,
                None if sampled else reach_of(name),
                limit=limit_of(name),
                bounds=(first[request], last[request]),
            )
            if fitted is not None and (best_time is None or fitted[1] < best_time):
                best = (index, *fitted)
                best_time = fitted[1]
        if best is None:
            continue
        index, position, time = best
        name = records[index].satellite
        pointing = pointing_of(index)
        finish = time + dwells[request]
        timelines[name].insert(
            position,
            _Image(
                request,
                name,
                index,
                time,
                finish,
                pointing.view(time),
                pointing.view(finish),
            ),
        )
        scheduled.append(request)
    observations = _get_observations(
        timelines, opportunities, pointings, by_name, agility, imagers
    )
    attitudes = {
        name: _get_attitude_schedule(
            timelines[name], opportunities, period_start, reach_of(name)
        )
        for name in by_name
    }
    unscheduled = requests.loc[~requests.index.isin(scheduled)]
    return TaskingPlan(observations, unscheduled, attitudes, members)


def _get_observations(
    timelines: dict[str, list[_Image]],
    opportunities: gpd.GeoDataFrame,
    pointings: dict[int, _Pointing],
    by_name: dict[str, Satellite],
    agility: Agility | Mapping[str, Agility],
    imagers: dict[str, int | None],
) -> gpd.GeoDataFrame:
    """
    Gets the images of the timelines of satellites as observations (see
    `TaskingPlan.observations`).
    """
    rows = []
    for name, timeline in timelines.items():
        satellite = by_name[name]
        origin = NADIR_VIEW
        measure = _get_agility(agility, name) if timeline else None
        for image in timeline:
            opportunity = opportunities.loc[image.opportunity]
            epoch = (image.start + (image.end - image.start) / 2).floor("us")
            view = pointings[image.opportunity].view(epoch)
            angle = _get_slew_angle(measure, origin, image.first)
            target = opportunity["geometry"]
            track = satellite.get_track(to_time(epoch.to_pydatetime()))
            topos = wgs84.latlon(target.y, target.x, target.z if target.has_z else 0)
            altitude, azimuth, _ = (track - topos.at(track.t)).altaz()
            rows.append(
                {
                    "target_hash": opportunity["target_hash"],
                    "geometry": target,
                    "satellite": name,
                    "instrument": satellite.instruments[imagers[name]].name,
                    "start": image.start,
                    "epoch": epoch,
                    "end": image.end,
                    "platform_alt": float(altitude.degrees),
                    "platform_az": float(azimuth.degrees),
                    "request": image.request,
                    "roll": float(view.angles[0]),
                    "pitch": float(view.angles[1]),
                    "off_nadir": view.off_nadir,
                    "slew_angle": angle,
                    "slew_time": pd.Timedelta(seconds=measure.get_slew_time(angle)),
                }
            )
            origin = image.last
    empty = get_empty_observation_frame(extra=_IMAGE_TYPES)
    if not rows:
        return empty
    frame = pd.DataFrame(rows, columns=list(empty.columns)).sort_values(
        ["start", "satellite"], kind="stable"
    )
    return gpd.GeoDataFrame(
        frame.reset_index(drop=True), geometry="geometry", crs="EPSG:4326"
    )


def _get_attitude_schedule(
    timeline: list[_Image],
    opportunities: gpd.GeoDataFrame,
    start: pd.Timestamp,
    reach: float,
) -> AttitudeSchedule:
    """
    Gets the attitude of a satellite over time from its images: pointing at
    the target of each image during it, and at nadir, without observing,
    between them.
    """
    starts, attitudes, observing = [start.to_pydatetime()], [Attitude()], [False]
    for image in timeline:
        target = opportunities.loc[image.opportunity, "geometry"]
        point = Point(
            latitude=target.y,
            longitude=target.x,
            elevation=target.z if target.has_z else 0,
        )
        starts.append(image.start.floor("us").to_pydatetime())
        attitudes.append(
            TargetAttitude(
                targets=[point],
                max_off_nadir_angle=min(reach + _ANGLE_TOLERANCE, 89.99),
            )
        )
        observing.append(True)
        starts.append(image.end.floor("us").to_pydatetime())
        attitudes.append(Attitude())
        observing.append(False)
    return AttitudeSchedule.from_attitudes(starts, attitudes, observing)


TASKING_METRICS = ("images", "profit", "completion", "balance", "timeliness")
"""tuple[str, ...]: The metrics of a schedule (see `compute_tasking_metrics`)."""


def compute_tasking_metrics(
    plan: TaskingPlan | gpd.GeoDataFrame,
    requests: gpd.GeoDataFrame,
    start: datetime,
    end: datetime,
    *,
    satellites: Sequence[str] | None = None,
) -> pd.Series:
    """
    Computes metrics of a schedule of images of requests (see
    `schedule_tasks`), as of benchmarks of the scheduling of agile satellites
    (such as EOS-Bench, Yin et al., 2026, arXiv:2604.25782): the number of
    `images`; the total `profit` of the requests imaged (by default, 1 each);
    the `completion` rate, the share of requests imaged; the `balance` of
    images among the satellites, one less the coefficient of variation of the
    number of images by satellite, counting those without images (1 if even;
    `NaN` without images); and the `timeliness`, the mean time of the images
    of requests from the start of the period, as a share of the period, with
    1 for each request without an image (lower is earlier).

    Args:
        plan (TaskingPlan | geopandas.GeoDataFrame): The schedule, or its
            images (with the `request`, `satellite`, and `start` of each,
            such as of a schedule from another tool; times without time
            zones are UTC).
        requests (geopandas.GeoDataFrame): The requests it schedules,
            optionally with their `profit`.
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        satellites (Sequence[str] | None): The names of the satellites among
            which to balance the images, or `None` for those of the plan that
            image targets (those with an instrument that is not a sounder).
            Images alone need them.

    Returns:
        pandas.Series: the metrics (see `TASKING_METRICS`)

    Raises:
        ValueError: If the times of the period are not timezone-aware, the
            schedule images requests that are not among the requests or by
            satellites not among the satellites, or images are given without
            their satellites.
    """
    check_time_window(start, end)
    if isinstance(plan, TaskingPlan):
        images = plan.observations
        if satellites is None:
            satellites = [
                satellite.name
                for satellite in plan.members
                if _get_imager_index(satellite, None) is not None
            ]
    else:
        images = plan
        if satellites is None:
            raise ValueError(
                "give the satellites of a schedule's images, to balance them"
            )
    imaged = images["request"].to_numpy()
    if not np.isin(imaged, requests.index).all():
        raise ValueError("the schedule images requests that are not among the requests")
    satellites = list(dict.fromkeys(satellites))
    unknown = set(images["satellite"]) - set(satellites)
    if unknown:
        raise ValueError(
            f"images by satellites not among the satellites: {sorted(unknown)[:5]}"
        )
    profits = pd.Series(_get_values(requests, "profit"), index=requests.index)
    counts = images.groupby("satellite").size().reindex(satellites, fill_value=0)
    horizon = (pd.Timestamp(end) - pd.Timestamp(start)).total_seconds()
    starts = pd.to_datetime(images["start"], utc=True)
    delays = (starts - pd.Timestamp(start)).dt.total_seconds() / horizon
    missed = len(requests) - len(images)
    return pd.Series(
        {
            "images": len(images),
            "profit": float(profits.loc[imaged].sum()),
            "completion": len(images) / len(requests) if len(requests) else np.nan,
            "balance": (
                1 - counts.std(ddof=0) / counts.mean() if len(images) else np.nan
            ),
            "timeliness": (
                (float(delays.clip(lower=0).sum()) + missed) / len(requests)
                if len(requests)
                else np.nan
            ),
        }
    )[list(TASKING_METRICS)]
