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

from collections.abc import Mapping, Sequence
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
from ..schemas.pointing_limits import PointingLimits
from ..schemas.power import PowerLoads, PowerSupply
from ..schemas.space import Satellite
from ..schemas.space.base_constellation import BaseConstellation
from ..schemas.surface.point import Point
from .._core.geometry import hash_geometries
from ._inputs import check_distinct_names, get_instrument_indices, to_geographic
from ._platforms import SATELLITE
from .._core.time import (
    check_aware,
    check_time_window,
    to_time,
    to_utc_timestamp,
)
from .communications.commanding import compute_command_times
from .point_sampling import collect_observations
from ._frames import (
    BOOL,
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
from ._tasking_committed import (
    CommittedImages,
    build_committed,
    check_committed,
    check_resources,
    get_failed,
    get_releases,
    keep_slews,
)
from ._tasking_inputs import _check_opportunities, _get_dwells
from ._pointing import NADIR_VIEW, _get_slew_angle, _Pointing
from ._pointing_limits import get_limits, get_max_off_nadir, limit_opportunities
from ._scheduler import Scheduler, improve_schedule
from ._tasking_energy import get_energy_limits
from ._tasking_storage import get_storage_limits, get_volume_function
from ._timelines import _ANGLE_TOLERANCE, _Image, get_slew_times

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
    limits: PointingLimits | Mapping[str, PointingLimits | None] | None = None,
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

    With `limits` to the pointing of the satellites (such as the roll, pitch,
    and incidence angles of a side-looking radar, see
    `tatc.schemas.PointingLimits`), or requests with a `max_off_nadir` angle
    (such as for a resolution), the opportunities are the parts of these
    periods within them, of which a pass may have several (such as on either
    side of the angles beneath a radar) or none.

    Args:
        satellites (Satellite | BaseConstellation | list): The satellites (or
            constellations).
        requests (geopandas.GeoDataFrame): The requests: the target of each
            (a point), and optionally its `onset` and `expires` times (`NaT`
            for none; times without time zones are UTC) and its
            `max_off_nadir` angle (degrees; `NaN` for none).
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
        limits (PointingLimits | Mapping[str, PointingLimits | None] | None): The
            limits to the pointing of the satellites, or of some (by name), or
            `None` for the field of regard alone.

    Returns:
        geopandas.GeoDataFrame: A row for each opportunity, sorted by start
        time, with columns (`OPPORTUNITY_COLUMNS`):

        - `request`: the label of its request (from the index of the requests)
        - `target_hash` and `geometry`: the target
        - `satellite`: the name of the satellite
        - `start` and `end`: when the opportunity starts and ends (UTC)

    Raises:
        ValueError: If the times of the period are not timezone-aware, the
            labels of the requests are not unique, satellites have the same
            name, limits are of unknown satellites, or a maximum off-nadir
            angle is not positive.
    """
    check_time_window(start, end)
    if not isinstance(requests, gpd.GeoDataFrame):
        raise TypeError(
            f"requests must be a GeoDataFrame, not a {type(requests).__name__}"
        )
    if not requests.index.is_unique:
        raise ValueError("the labels of the requests (their index) must be unique")
    first, last = _get_window(requests, start, end)
    members = _get_members(satellites)
    bounded = get_limits(limits, {satellite.name for satellite in members})
    most = get_max_off_nadir(requests)
    imagers = {}
    targets = to_geographic(requests.geometry)
    hashes = pd.Series(hash_geometries(targets), index=requests.index)
    places = targets[~hashes.duplicated().to_numpy()]
    frames = []
    for satellite in members:
        # a sounder (which views no targets) cannot be pointed at one
        index = _get_imager_index(satellite, instrument_index)
        if index is None or len(places) == 0:
            continue
        instrument = satellite.instruments[index]
        imagers[satellite.name] = (satellite, instrument)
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
    found = limit_opportunities(found, imagers, bounded, most)
    if len(found) == 0:
        return build_empty_frame(_OPPORTUNITY_TYPES)
    found = found.sort_values(["start", "satellite"], kind="stable").reset_index(
        drop=True
    )
    return gpd.GeoDataFrame(
        found[list(OPPORTUNITY_COLUMNS)], geometry="geometry", crs="EPSG:4326"
    )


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
    nadir), `slew_angle` and `slew_time`, in order of start. With downlinks,
    or requests with a `volume`, each has the `volume` of its data (bits,
    `NaN` if not known), as `compute_data_flow` reads it. With committed images
    with a column `failed`, each has whether it did."""
    unscheduled: gpd.GeoDataFrame
    """geopandas.GeoDataFrame: The requests without images (or with only
    committed ones that failed)."""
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

PREFERENCES = ("earliest", "least_off_nadir")
"""tuple[str, ...]: The rules by which to prefer the time of an image, of
those at which it fits (see `schedule_tasks`)."""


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
    limits: PointingLimits | Mapping[str, PointingLimits | None] | None = None,
    downlinks: pd.DataFrame | None = None,
    supply: PowerSupply | Mapping[str, PowerSupply] | None = None,
    loads: PowerLoads | Mapping[str, PowerLoads] | None = None,
    committed: TaskingPlan | gpd.GeoDataFrame | None = None,
    replan_time: datetime | None = None,
    prefer: str = "earliest",
    search_iterations: int = 0,
    time_limit: float | None = None,
    seed: int = 0,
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
    revisit earlier choices, unless with a search (see below).

    The order is by priority (highest first), by profit (highest first), or
    by flexibility (the fewest opportunities first, then the least time of
    opportunity, then the highest priority, as for the most images), each
    then by expiry (earliest first) and onset; or the order of a sequence of
    the labels of all requests (such as for randomized passes).

    With `prefer="least_off_nadir"`, each image is instead at the time at
    which its view is closest to nadir (in the middle of the image), of those
    at which it fits, for the finest resolution and the least obliqueness: it
    may wait for a later pass, until its request expires. A request with a
    `max_off_nadir` angle is imaged only within it, and satellites with
    `limits` to their pointing only within those (see
    `collect_imaging_opportunities`).

    With `search_iterations`, a local search then improves the schedule.
    Each iteration removes a few images near each other in time on a
    satellite, and inserts them again, with requests without images there, in
    another order. It keeps changes that do not lower the total profit of the
    requests imaged (their `profit`, or else their `priority`, or else 1
    each), then the number of images, and then the preference for their times
    (the least total of their off-nadir angles, or of their times from the
    start). The schedule has at least the profit of that without a search,
    but is not proven to have the most, and may forgo a request of high
    priority for several of lower priority: give a `profit` to weigh them
    otherwise. The search is most useful where slews limit the images, as of
    many targets near each other. It is repeatable (by its `seed`), unless a
    `time_limit` stops it.

    The angle of a slew is that between the views (from the satellite,
    relative to its nadir and direction of motion) at the end of one image
    and the start of the next, as the agility measures it: the turn of the
    body relative to the orbit's frame, which itself turns with the orbit.
    Each request is imaged once. The momentum of the satellites does not
    limit their images, except for a limit to the images of each satellite
    in each orbit (counted from the start of the period by its orbital
    period).

    With `downlinks`, the images of each satellite with a `storage` (of its
    resources) also fit in it: an image is only at a time from which the
    storage has room for all of its data, and leaves room for that of the
    images scheduled after it. Its volume is that of its request, if given,
    or else follows from the rate of its instrument over its dwell time (see
    `compute_observation_volumes`). The storage is empty at the start, has
    room for the data of an image from its start, and is emptied by the
    downlinks, each of which sends its volume evenly from its start to its
    end. Those of `collect_downlinks` send at the highest rate of the
    satellite's transmitters, one at a time, as if no other satellite takes
    their antennas. The links that a data flow takes account for link budgets
    and antennas: give the `links` of `analyze_data_flow`, which are of each
    cell of its grid of time (rather than its `schedule`, whose longer links
    do not send evenly), held to the ends of contacts (`release="end"`),
    whatever the images::

        links = analyze_data_flow(
            contacts,
            satellites,
            stations,
            start=start,
            end=end,
            model=DataFlow(generation="observations", release="end"),
            observations=pd.DataFrame(),
        ).links

    The data flow of the plan (see `compute_data_flow`) then loses no image,
    if it is of the same contacts, period, and model: with `release="end"`,
    `streaming=True` (the default), and no `initial_backlog`. Other models may
    lose images of the plan. With `release="empty"` (the default), a satellite
    does not hold an antenna while it has no data to send, and may find it
    taken by another once it does. With `streaming=False`, the data of images
    during a contact stays in the storage until the end of the contact.

    With a `supply` and `loads`, the battery of each satellite also powers its
    images: an image is only at a time at which the battery has the energy
    for it, and for the slews to and from it, without its charge falling
    below that allowed then or in any later eclipse, with the images
    scheduled after it (see `compute_energy_balance`, whose balance of the
    plan is then sufficient). A satellite transmits throughout its downlinks,
    if given, whether or not it has data for them, so that a plan has the
    energy to send its images. Contacts at once of a transmitter count once
    (and each, in `compute_energy_balance`). During those that name no
    transmitter, such as those of `collect_downlinks`, it transmits by all of
    its transmitters for the link, as a data flow may: give the `links` of a
    data flow for only those that it takes.

    With `committed` images, the plan keeps those of an earlier one, as
    conditions change (such as new requests, or clouds): their times are fixed,
    and others fit around them, as do their slews, data, energy, and numbers
    by orbit. Give the start of the earlier plan, so that the state of each
    satellite follows from all of its images since. A request that they image
    is not imaged again, unless they have a column `failed`, `True` for the
    images that did not succeed (such as cloudy ones): these stay in the plan,
    but their requests are scheduled again. New images, and the slews to them,
    start no earlier than the `replan_time` or, with uplinks, than when each
    satellite then receives a command. The images to commit are those that
    satellites take before then, whatever the new plan (see
    `select_committed_images`); the others of the earlier plan are released, and
    their requests are scheduled with the new ones.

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
            `profit` (higher first; by default, 1), `dwell` time (a
            `timedelta` or seconds; by default, the dwell time), and
            `max_off_nadir` angle (degrees; `NaN` for none), and the `volume`
            of data of its image (bits; `NaN` for that of the instrument's
            rate).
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
        limits (PointingLimits | Mapping[str, PointingLimits | None] | None): The
            limits to the pointing of the satellites, or of some (by name), or
            `None` for the field of regard alone. Neither these nor a
            `max_off_nadir` apply to given opportunities with angles.
        downlinks (pandas.DataFrame | None): The downlinks that empty the
            storage of the satellites, each with its `satellite`, `start`, and
            `end`, and optionally its `transmitter` (and
            `transmitter_index`, of those that share a name) and `capacity`
            (the bits that it can send, by default at the highest rate of the
            satellite's transmitters), or `None` for no limit of storage.
            Satellites without a storage have no limit.
        supply (PowerSupply | Mapping[str, PowerSupply] | None): The solar
            arrays and battery of the satellites, or of each (by name), or
            `None` for no limit of energy. Give it with the loads.
        loads (PowerLoads | Mapping[str, PowerLoads] | None): The loads of the
            satellites, or of each (by name). Give them with the supply.
        committed (TaskingPlan | geopandas.GeoDataFrame | None): The images of
            an earlier plan to keep (or all of a plan), each with its `request`
            (which need not be among the requests), `geometry`, `satellite`,
            `start`, and `end`, and optionally whether it `failed`, its
            `slew_time`, and its `volume` (by default, that of its request,
            or of the instrument's rate over the image), or `None` for none.
            With given opportunities with angles, give those that the images
            are within as well, or the angles sampled over each image from
            its start, as sequences (those of a plan are only at its epoch).
        replan_time (datetime.datetime | None): The time from which images
            besides the committed ones may start, or `None` for the start of
            the period.
        prefer (str): The preferred time of each image, of those at which it
            fits: the `earliest`, or that of the `least_off_nadir` angle.
        search_iterations (int): The number of iterations of the search that
            improves the schedule, or 0 for none.
        time_limit (float | None): The time (seconds) after which the search
            stops, or `None` for no limit.
        seed (int): The seed of the search.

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
            name, a satellite has no agility, limits are of unknown
            satellites or (as a maximum off-nadir angle) given with
            opportunities with angles, the preference is not a rule, or the
            search has a negative number of iterations or time limit, or a
            time limit without iterations, or, with downlinks, no satellite
            has a storage (nor a supply), the volume of an image or downlink
            is not known, or downlinks lack columns or are of unknown
            satellites. Volumes must then be finite and not negative. A supply
            and loads must be given together, for each satellite that images
            and no unknown ones, with the loads of its instrument and
            downlinks, and must power each without images. Committed images
            must be by satellites (and the instruments) that image, in the
            period, and not overlap, and fit the storage and energy of each,
            with volumes that are finite and not negative, slew times that are
            spans of time, and sampled angles if opportunities have them,
            and the time to replan must be timezone-aware and in the period.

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
    if prefer not in PREFERENCES:
        raise ValueError(f"prefer must be one of {PREFERENCES}, not {prefer!r}")
    if search_iterations < 0:
        raise ValueError(
            f"the iterations of the search must not be negative: {search_iterations}"
        )
    if time_limit is not None and search_iterations == 0:
        raise ValueError(
            "the time limit is that of the search: give search_iterations as well"
        )
    if time_limit is not None and time_limit < 0:
        raise ValueError(f"the time limit must not be negative: {time_limit}")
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
    imaging = {
        name: (by_name[name], index)
        for name, index in imagers.items()
        if index is not None
    }
    begin = start
    if replan_time is not None:
        check_time_window(start, end)
        check_aware("replan_time", replan_time)
        if not start <= replan_time <= end:
            raise ValueError("the replan_time must be in the period")
        begin = replan_time
    kept = None
    if committed is not None:
        check_time_window(start, end)
        kept = check_committed(
            committed.observations if isinstance(committed, TaskingPlan) else committed,
            imaging,
            (to_utc_timestamp(start), to_utc_timestamp(end)),
        )
    # the requests to image: all but those of committed images that succeed
    is_open = ~requests.index.isin(
        [] if kept is None else kept["request"][~get_failed(kept)]
    )
    if opportunities is None:
        opportunities = collect_imaging_opportunities(
            members,
            requests.loc[is_open],
            begin,
            end,
            instrument_index=instrument_index,
            uplinks=uplinks,
            command_delay=command_delay,
            limits=limits,
        )
    else:
        check_time_window(start, end)
        if not requests.index.is_unique:
            raise ValueError("the labels of the requests (their index) must be unique")
        opportunities = _check_opportunities(
            opportunities, requests, imagers, uplinks, OPPORTUNITY_COLUMNS
        )
        bounded, most = get_limits(limits, set(by_name)), get_max_off_nadir(requests)
        if "roll" in opportunities.columns and (bounded or most is not None):
            raise ValueError(
                "pointing limits and max_off_nadir angles do not apply to given "
                + "opportunities with angles, which are taken as within reach"
            )
        opportunities = limit_opportunities(
            opportunities,
            {
                name: (satellite, satellite.instruments[index])
                for name, (satellite, index) in imaging.items()
            },
            bounded,
            most,
        )
    sampled = {"roll", "pitch"} <= set(opportunities.columns)
    period_start = pd.Timestamp(start).tz_convert("UTC")
    # the times from and by which each request may be imaged, which bound
    # given opportunities as they bound collected ones
    first, last = _get_window(requests, begin, end)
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

    if (supply is None) != (loads is None):
        raise ValueError("give both the supply and the loads of the satellites")
    storages = (
        {}
        if downlinks is None
        else get_storage_limits(
            [satellite for satellite, _ in imaging.values()],
            by_name.keys(),
            downlinks,
            (start, end),
        )
    )
    if downlinks is not None and not storages and supply is None:
        raise ValueError(
            "downlinks empty the storage of satellites, but none has a storage: "
            + "give the storage of their resources"
        )
    batteries = (
        {}
        if supply is None or loads is None
        else get_energy_limits(
            imaging,
            set(by_name),
            supply,
            loads,
            downlinks,
            (start, end),
        )
    )
    # images have volumes in the plan if they limit it, or if requests give them
    has_volumes = (
        downlinks is not None
        or "volume" in requests.columns
        or (kept is not None and "volume" in kept.columns)
    )
    volume_of = (
        get_volume_function(
            requests,
            dwells,
            {
                name: (satellite, satellite.instruments[index].name)
                for name, (satellite, index) in imaging.items()
            },
            None if downlinks is None else storages.keys(),
        )
        if has_volumes
        else lambda request, name, duration=None: np.nan
    )

    fixed = CommittedImages()
    if kept is not None:
        fixed = build_committed(
            kept,
            imaging,
            pointing_step,
            volume_of,
            (opportunities, pointing_of) if sampled else None,
        )
        records.update(fixed.records)
        pointings.update(fixed.pointings)
    scheduler = Scheduler(
        records=records,
        by_request=opportunities.groupby("request", sort=False).groups,
        pointing_of=pointing_of,
        agility_of=lambda name: _get_agility(agility, name),
        reach_of=lambda name: None if sampled else reach_of(name),
        limit_of=limit_of,
        dwells=dwells,
        bounds=dict(zip(requests.index, zip(first, last))),
        start=period_start,
        volume_of=volume_of,
        prefer=prefer,
        storages=storages,
        batteries=batteries,
        committed=fixed.timelines,
        released_of=get_releases(
            list(by_name), replan_time, uplinks, command_delay
        ).get,
    )
    if kept is not None:
        keep_slews(
            kept, fixed, scheduler, None if sampled else (imaging, pointing_step)
        )
        check_resources(fixed, scheduler)
    timelines = {name: list(fixed.timelines.get(name, [])) for name in by_name}
    awaited = set(requests.index[is_open])
    for request in _get_order(requests, order, opportunities, (first, last)):
        if request in awaited:
            scheduler.insert(timelines, request)
    if search_iterations > 0:
        column = "profit" if "profit" in requests.columns else "priority"
        timelines = improve_schedule(
            scheduler,
            timelines,
            dict(zip(requests.index[is_open], _get_values(requests, column)[is_open])),
            search_iterations,
            time_limit=time_limit,
            seed=seed,
        )
    imaged = {i.request for line in timelines.values() for i in line if not i.fixed}
    observations = _get_observations(
        timelines, records, pointings, by_name, agility, imagers, fixed.failed
    )
    if not has_volumes:
        observations = observations.drop(columns="volume")
    attitudes = {
        name: _get_attitude_schedule(
            timelines[name], records, period_start, reach_of(name)
        )
        for name in by_name
    }
    unscheduled = requests.loc[is_open & ~requests.index.isin(imaged)]
    return TaskingPlan(observations, unscheduled, attitudes, members)


def _get_observations(
    timelines: dict[str, list[_Image]],
    records: Mapping[int, Any],
    pointings: dict[int, _Pointing],
    by_name: dict[str, Satellite],
    agility: Agility | Mapping[str, Agility],
    imagers: dict[str, int | None],
    failed: Mapping[int, bool] | None = None,
) -> gpd.GeoDataFrame:
    """
    Gets the images of the timelines of satellites as observations (see
    `TaskingPlan.observations`), with whether each `failed`, if known of any.
    """
    rows = []
    for name, timeline in timelines.items():
        satellite = by_name[name]
        origin = NADIR_VIEW
        measure = _get_agility(agility, name) if timeline else None
        slews = get_slew_times(timeline, measure) if timeline else []
        for image, slew in zip(timeline, slews):
            opportunity = records[image.opportunity]
            epoch = (image.start + (image.end - image.start) / 2).floor("us")
            view = pointings[image.opportunity].view(epoch)
            angle = _get_slew_angle(measure, origin, image.first)
            target = opportunity.geometry
            track = satellite.get_track(to_time(epoch.to_pydatetime()))
            topos = wgs84.latlon(target.y, target.x, target.z if target.has_z else 0)
            altitude, azimuth, _ = (track - topos.at(track.t)).altaz()
            rows.append(
                {
                    "target_hash": opportunity.target_hash,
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
                    "slew_time": pd.Timedelta(seconds=slew),
                    "volume": image.volume,
                    "failed": (failed or {}).get(image.opportunity, False),
                }
            )
            origin = image.last
    extra = {**_IMAGE_TYPES, "volume": FLOAT}
    if failed is not None:
        extra["failed"] = BOOL
    empty = get_empty_observation_frame(extra=extra)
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
    records: Mapping[int, Any],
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
        target = records[image.opportunity].geometry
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
    1 for each request without an image (lower is earlier). An image that
    `failed` (of a plan with committed images, see `schedule_tasks`) is one of
    the images, but does not image its request.

    Args:
        plan (TaskingPlan | geopandas.GeoDataFrame): The schedule, or its
            images (with the `request`, `satellite`, and `start` of each, and
            optionally whether it `failed`,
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
    succeeded = ~get_failed(images)
    count = int(succeeded.sum())
    starts = pd.to_datetime(images["start"], utc=True)[succeeded]
    delays = (starts - pd.Timestamp(start)).dt.total_seconds() / horizon
    missed = len(requests) - count
    return pd.Series(
        {
            "images": len(images),
            "profit": float(profits.loc[imaged[succeeded]].sum()),
            "completion": count / len(requests) if len(requests) else np.nan,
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
