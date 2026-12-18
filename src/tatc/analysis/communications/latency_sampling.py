"""
Methods to perform latency analysis.

@author: Isaac Feldman
@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta
from collections.abc import Mapping, Sequence
from typing import Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely import geometry as geo

from ...schemas import GroundStation, Satellite
from ...schemas.architecture import Relay
from ..._core.computation import run_together
from .._frames import (
    OBJECT,
    STRING,
    WINDOW,
    build_empty_frame,
    get_empty_latency_frame,
    get_empty_relay_contacts_frame,
    get_platform_columns,
)
from .._inputs import check_satellites
from ..._core.time import as_aware, check_time_window
from ..._core.results import get_observation_times
from ..coverage_metrics import _grid_means, _reduce_by_target
from ..point_sampling import _compute_access_periods
from ..space_sampling import collect_space_observations
from .crosslinks import Windows, as_nanoseconds, get_crosslink_windows, route_data

DuringContact = Literal["next", "end", "immediate"]
DuringContactOptions = DuringContact | Mapping[str, DuringContact]
_DURING_CONTACT = ("next", "end", "immediate")


def _get_empty_downlinks_frame() -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for downlink results.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {"ground_station": STRING, "geometry": OBJECT, "satellite": STRING, **WINDOW}
    )


def collect_downlinks(
    stations: GroundStation | list[GroundStation],
    satellites: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
) -> gpd.GeoDataFrame:
    """
    Collect satellite downlink opportunities to ground station(s) of
    interest. The access periods of every station and satellite are
    computed together (see `tatc._core.computation.run_together`).

    Args:
        stations (GroundStation | list[GroundStation]): The ground stations.
        satellites (Satellite | list[Satellite]): The observing satellite(s).
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.

    Returns:
        geopandas.GeoDataFrame: The data frame of collected downlink results,
            each naming its ground station in a `ground_station` column,
            sorted by start time.
    """
    satellites = check_satellites(satellites)
    check_time_window(start, end)
    stations = [stations] if isinstance(stations, GroundStation) else stations
    pairs = [(station, satellite) for satellite in satellites for station in stations]
    access_periods = run_together(
        [
            _compute_access_periods(
                station, satellite, start, end, station.min_elevation_angle
            )
            for station, satellite in pairs
        ]
    )
    # collect the records of ground station overpasses
    records = [
        {
            "ground_station": station.name,
            "geometry": geo.Point(
                station.longitude, station.latitude, station.elevation
            ),
            "satellite": satellite.name,
            "start": period.left,
            "end": period.right,
            "epoch": period.mid,
        }
        for (station, satellite), periods in zip(pairs, access_periods)
        for period in periods
        if (station.min_access_time <= period.right - period.left)
    ]
    # build the dataframe
    if len(records) > 0:
        gdf = gpd.GeoDataFrame(records, crs="EPSG:4326")
        # times in nanoseconds (as in the empty frame and the observations)
        for column in ["start", "end", "epoch"]:
            gdf[column] = gdf[column].dt.as_unit("ns")
        gdf = gdf.sort_values("start").reset_index(drop=True)
    else:
        gdf = _get_empty_downlinks_frame()
    return gdf


_RELAY_SEARCH = timedelta(seconds=60)
"""The shortest contact with a relay that the search guarantees to detect,
if the relay's `min_access_time` is shorter (see `collect_relay_contacts`)."""


def collect_relay_contacts(
    relays: Relay | list[Relay],
    satellites: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
) -> gpd.GeoDataFrame:
    """
    Collect the contacts of satellites with data relays (see
    `tatc.schemas.Relay`), which act as downlinks (see `compute_latencies`):
    the periods when a satellite has a line of sight to a relay satellite
    that grazes the Earth no lower than the relay's `min_grazing_altitude`
    (and within its `max_range`, see
    `tatc.analysis.collect_space_observations`), and, if the relay has
    ground stations, when the relay satellite is also in view of one of
    them (its access periods, see `collect_downlinks`), lasting at least the
    relay's `min_access_time`. The search guarantees to detect a line of
    sight that lasts at least the relay's `min_access_time`, or 60 seconds
    if that is shorter.

    Args:
        relays (Relay | list[Relay]): The relays.
        satellites (Satellite | list[Satellite]): The satellites.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.

    Returns:
        geopandas.GeoDataFrame: The contacts, each naming its `relay`, the
            `relay_satellite`, and the `ground_station` that receives its
            data (missing for a relay without ground stations), with the
            geometry of the lines of sight at the start and end of the line
            of sight (see `collect_space_observations`), sorted by start time.
    """
    satellites = check_satellites(satellites)
    check_time_window(start, end)
    relays = [relays] if isinstance(relays, Relay) else list(relays)
    frames = []
    for relay in relays:
        sight = collect_space_observations(
            satellites,
            start,
            end,
            to_satellites=relay.satellites,
            min_range=None,
            max_range=relay.max_range,
            min_grazing_altitude=relay.min_grazing_altitude,
            min_duration=max(relay.min_access_time, _RELAY_SEARCH),
        )
        if sight.empty:
            continue
        sight = pd.DataFrame(
            {
                "relay_satellite": sight["to_satellite"].to_numpy(),
                "geometry": sight.geometry.to_numpy(),
                "satellite": sight["from_satellite"].to_numpy(),
                "start": sight["start"].dt.as_unit("ns"),
                "end": sight["end"].dt.as_unit("ns"),
            }
        )
        if relay.ground_stations:
            # the parts of each line of sight when the relay satellite is in
            # view of a ground station
            access = collect_downlinks(
                relay.ground_stations, relay.satellites, start, end
            )
            access = pd.DataFrame(
                {
                    "relay_satellite": access["satellite"].to_numpy(),
                    "ground_station": access["ground_station"].to_numpy(),
                    "access_start": access["start"].dt.as_unit("ns"),
                    "access_end": access["end"].dt.as_unit("ns"),
                }
            )
            sight = sight.merge(access, on="relay_satellite")
            sight["start"] = sight[["start", "access_start"]].max(axis=1)
            sight["end"] = sight[["end", "access_end"]].min(axis=1)
            sight = sight.drop(columns=["access_start", "access_end"])
        else:
            sight["ground_station"] = None
        sight = sight[
            sight["end"] - sight["start"] >= max(relay.min_access_time, timedelta(0))
        ]
        sight = sight[sight["end"] > sight["start"]]
        if sight.empty:
            continue
        sight["relay"] = relay.name
        frames.append(sight)
    if not frames:
        return get_empty_relay_contacts_frame()
    contacts = pd.concat(frames, ignore_index=True)
    contacts["epoch"] = contacts["start"] + (contacts["end"] - contacts["start"]) / 2
    contacts = gpd.GeoDataFrame(
        contacts[list(get_empty_relay_contacts_frame().columns)],
        geometry="geometry",
        crs="EPSG:4326",
    )
    for column in ["start", "epoch", "end"]:
        contacts[column] = contacts[column].dt.as_unit("ns")
    return contacts.sort_values("start", kind="stable").reset_index(drop=True)


def compute_latencies(
    observations: gpd.GeoDataFrame,
    downlinks: gpd.GeoDataFrame,
    during_contact: DuringContactOptions = "end",
    *,
    keep: bool | Sequence[str] = False,
    processing: timedelta = timedelta(0),
    processing_time: timedelta = timedelta(0),
    crosslinks: pd.DataFrame | None = None,
    crosslink_time: timedelta = timedelta(0),
    buffer_time: timedelta = timedelta(0),
) -> gpd.GeoDataFrame:
    """
    Collect latencies between an observation and the first downlink opportunity.

    An observation that ends before a downlink starts is downlinked at that
    downlink's epoch (midpoint). The `during_contact` option sets how an
    observation that ends while a downlink is in progress is downlinked:
    `"end"` (default) downlinks it at the end of the downlink in progress
    (stored data is played back after the data recorded before the contact);
    `"next"` waits for the next downlink to start (stored data is only
    played back from the start of a contact); `"immediate"` downlinks it as it is
    observed (real-time downlink), at the later of the observation epoch and
    the start of the downlink in progress. Each observation is assigned the
    earliest of these downlink times. Satellites that downlink differently
    (such as one that plays back its recorder once per contact among others
    that play back after they record) each take their own option, given by
    name: such as the option of each satellite's communications (see
    `tatc.schemas.SpacecraftCommunications.during_contact`, which
    `evaluate_architecture` applies).

    The latency ends when the data reaches the ground (as when a satellite's
    raw data is received), unless a `processing` time is given, which is
    added to every latency for the data to be available as a product (such
    as the few minutes in which NOAA's JPSS satellites' raw data become
    calibrated records and their BUFR messages).

    The observations are those of each satellite (not aggregated, see
    `aggregate_observations`, whose periods may merge several satellites'):
    of points (see `collect_observations` or `collect_footprint_observations`),
    of regions (see `collect_region_observations`), or of features (see
    `collect_feature_observations`), each at its time (its `epoch`, or else
    its `time`), ending at its `end` (or its time, if none). Only satellites
    downlink (see `collect_downlinks`): the observations of other platforms
    (aircraft, fixed surface platforms, and radar stations, named in the
    column of their kind) are kept without a downlink, as an observation
    without a matching downlink is (`NaT` latency).

    With a `processing_time`, the data of an observation is ready to send
    that long after the observation (its time and end), as when it is
    processed onboard. With `crosslinks` (see `collect_crosslinks`), the
    data is also routed through other satellites (store and forward, as by
    Kling et al., 2023): once ready, a satellite sends it to another while
    they have a crosslink for a whole `crosslink_time` (to establish the
    link and transfer the data), which can send it on after a further
    `buffer_time`, whenever their crosslinks allow. Each observation is
    downlinked at the earliest time that any satellite holding its data
    could downlink it (with the rule of `during_contact`, as of an
    observation of that satellite at the time its data is ready), which
    the latencies name (`downlink_satellite`) with the number of crosslinks
    (`hops`) that carried the data to it.

    Args:
        observations (geopandas.GeoDataFrame): The data frame of observations to downlink.
        downlinks (geopandas.GeoDataFrame): The data frame of downlink opportunities.
        during_contact (str | Mapping[str, str]): Downlink of observations
            that end during a downlink opportunity: `"end"` (default),
            `"next"`, or `"immediate"`, or a mapping of each satellite's name
            to its option, which must name every satellite of the
            observations (and, with crosslinks, every satellite that their
            data reaches, whose option downlinks it).
        keep (bool | Sequence[str]): Other columns of the observations to
            keep (after the columns below), or `True` for every one (such
            as the `start` and `end` of observations of regions, or columns
            of a study's own); the observations' time (`epoch`, or `time`)
            is the `observed` column.
        processing (datetime.timedelta): The time after each downlink until
            the data is available (such as to process it into a product),
            added to every latency (`downlinked` is the downlink's time).
        processing_time (datetime.timedelta): The time after an observation
            that its data is ready to send.
        crosslinks (pandas.DataFrame | None): The crosslinks of the
            satellites, each naming its two satellites (`satellite` and
            `crosslink_satellite`), with its `start` and `end` (see
            `collect_crosslinks`), or `None` to downlink each observation
            from its own satellite.
        crosslink_time (datetime.timedelta): The time to establish a
            crosslink and transfer data over it.
        buffer_time (datetime.timedelta): The time a satellite buffers data
            it receives over a crosslink before it can send it on.

    Returns:
        geopandas.GeoDataFrame: The data frame of collected latency results, sorted by the 'observed'
        column in ascending order. It includes the following columns, of
        those that the observations have (with every observation, `NaT`
        latency without a matching downlink, as without any downlinks), and
        the columns kept:

        - 'target_hash' (str): Hash of the observation point (see
          `tatc.utils.geometry.hash_geometry`).
        - 'geometry' (geometry): Geometry representing the observation point.
        - 'satellite' (object): Name or identifier of the satellite (and
          the other platform columns of the observations, if any).
        - 'instrument' (object): Name or identifier of the instrument.
        - 'platform_alt' (float64): Altitude of the satellite at the time of observation.
        - 'platform_az' (float64): Azimuth of the satellite at the time of observation.
        - 'ground_station' (object): Name or identifier of the ground station for downlink.
        - 'downlink_satellite' (object) and 'hops' (Int64): With
          crosslinks, the satellite that downlinks the data and the number
          of crosslinks that carry it there (missing without a downlink).
        - 'downlinked' (datetime64[ns, UTC]): Timestamp when the observation data was downlinked.
        - 'latency' (timedelta64[ns]): Latency between observation and
          downlink, plus the processing time.
        - 'observed' (datetime64[ns, UTC]): Timestamp when the observation was made.
    """
    _check_during_contact(during_contact)
    if pd.Timedelta(processing) < pd.Timedelta(0):
        raise ValueError(f"the processing time must not be negative, not {processing}")
    if "revisit" in observations.columns:
        raise ValueError(
            "observations must be those of each satellite, not aggregated "
            "(see aggregate_observations): compute their latencies before "
            "aggregating them"
        )
    # the columns of the result, of those the observations have
    empty = get_empty_latency_frame(
        get_platform_columns(observations),
        # (by default, those of satellites' observations of points)
        angles="platform_alt" in observations.columns or len(observations.columns) == 0,
    )
    for name, value in [
        ("processing_time", processing_time),
        ("crosslink_time", crosslink_time),
        ("buffer_time", buffer_time),
    ]:
        if value < timedelta(0):
            raise ValueError(f"{name} ({value}) must not be negative")
    if crosslinks is not None:
        # the satellite that downlinks each observation, and the crosslinks
        # that carry its data there
        position = empty.columns.get_loc("downlinked")
        empty.insert(position, "hops", pd.Series(dtype="Int64"))
        empty.insert(position, "downlink_satellite", pd.Series(dtype=STRING))
    extra = _get_kept_columns(observations, keep, empty.columns)
    if observations.empty:
        kept = observations[extra].iloc[:0].reset_index(drop=True)
        return gpd.GeoDataFrame(pd.concat([empty, kept], axis=1), crs=empty.crs)
    obs = observations.copy()
    # the time of each observation, and its end (or its time, if none)
    obs["epoch"] = get_observation_times(observations).dt.as_unit("ns").to_numpy()
    if "end" not in obs.columns:
        obs["end"] = obs["epoch"]
    # the times its data is ready to send
    ready = obs[[c for c in ["satellite", "epoch", "end"] if c in obs.columns]]
    if processing_time > timedelta(0):
        ready = ready.assign(
            epoch=ready["epoch"] + processing_time, end=ready["end"] + processing_time
        )
    if crosslinks is None:
        found = _find_downlinks(
            ready, downlinks, _get_during_contact(ready, during_contact)
        )
    else:
        found = _find_routed_downlinks(
            ready,
            downlinks,
            during_contact,
            get_crosslink_windows(crosslinks, crosslink_time),
            duration=pd.Timedelta(crosslink_time).value,
            buffer=pd.Timedelta(buffer_time).value,
        )
    obs = obs.assign(**{column: found[column] for column in found.columns})
    obs = obs.sort_values(by="end").reset_index(drop=True)

    # compute latency
    obs["latency"] = obs["downlinked"] - obs["epoch"] + pd.Timedelta(processing)
    obs = obs.rename(columns={"epoch": "observed"})

    # select relevant columns, of those the observations have (and the relay
    # of each downlink, if the downlinks name relays)
    columns = list(empty.columns)
    if "relay" in obs.columns:
        columns.insert(columns.index("ground_station") + 1, "relay")
    obs = obs[[column for column in columns if column in obs] + extra]

    # ensure the result is a GeoDataFrame with the observations' CRS
    obs = gpd.GeoDataFrame(
        obs,
        geometry="geometry",
        crs=(
            observations.crs
            if isinstance(observations, gpd.GeoDataFrame) and observations.crs
            else "EPSG:4326"
        ),
    )

    # sort observations by observed time
    obs = obs.sort_values(by="observed").reset_index(drop=True)
    return obs


def _utc(time: Any, name: str) -> pd.Timestamp:
    """Gets a time as a timestamp in UTC (see `as_aware` for a naive time)."""
    return pd.Timestamp(as_aware(pd.Timestamp(time), name)).tz_convert("UTC")


def _clip_contacts(
    contacts: pd.DataFrame, start: datetime, end: datetime, keys: list[str]
) -> tuple[pd.DataFrame, pd.Timestamp, pd.Timestamp]:
    """
    Gets the contacts within a period (see `summarize_contacts`): the columns
    of the groups, and the `start` and `end` of each contact clipped to the
    period (without those outside it), and the period's start and end (UTC).
    """
    begin, stop = _utc(start, "start"), _utc(end, "end")
    if stop <= begin:
        raise ValueError("the period must end after its start")
    missing = [c for c in ["start", "end", *keys] if c not in contacts.columns]
    if missing:
        raise ValueError(f"the contacts have no columns {missing}")
    frame = pd.DataFrame(
        {
            **{key: contacts[key].to_numpy() for key in keys},
            "start": pd.to_datetime(contacts["start"], utc=True).clip(lower=begin),
            "end": pd.to_datetime(contacts["end"], utc=True).clip(upper=stop),
        }
    )
    return frame[frame["end"] > frame["start"]], begin, stop


def _get_gaps(
    group: pd.DataFrame, begin: pd.Timestamp, stop: pd.Timestamp
) -> pd.DataFrame:
    """
    Gets the gaps of a group of contacts within a period (see
    `collect_contact_gaps`): their `start`, `end`, `duration`, and whether
    each is at an `edge` of the period, in order.
    """
    group = group.sort_values("start")

    def naive(times: Any) -> np.ndarray:
        """Times (UTC) as naive numpy datetimes (in nanoseconds)."""
        return pd.DatetimeIndex(times).tz_convert(None).as_unit("ns").to_numpy()

    contact_starts, contact_ends = naive(group["start"]), naive(group["end"])
    first, last = naive([begin, stop])
    # each gap is from the latest end of the contacts before a contact (or
    # the start of the period) to its start, or from the latest end to the
    # end of the period
    reached = np.maximum.accumulate(np.concatenate([[first], contact_ends]))
    starts = reached
    ends = np.concatenate([contact_starts, [last]])
    edge = np.zeros(len(starts), dtype=bool)
    edge[0] = edge[-1] = True
    keep = ends > starts
    gaps = pd.DataFrame(
        {
            "start": pd.DatetimeIndex(starts[keep]).tz_localize("UTC"),
            "end": pd.DatetimeIndex(ends[keep]).tz_localize("UTC"),
            "duration": pd.to_timedelta(ends[keep] - starts[keep]),
            "edge": edge[keep],
        }
    )
    return gaps


def _get_keys(by: str | Sequence[str] | None) -> list[str]:
    """Gets the columns of the groups of contacts (see `summarize_contacts`)."""
    return [] if by is None else [by] if isinstance(by, str) else list(by)


def _group_index(index: list, keys: list[str]) -> pd.Index:
    """Gets the index of the groups of contacts (see `summarize_contacts`)."""
    if len(keys) > 1:
        return pd.MultiIndex.from_tuples(index, names=keys)
    return pd.Index(index, name=keys[0])


def summarize_contacts(
    contacts: pd.DataFrame,
    start: datetime,
    end: datetime,
    by: str | Sequence[str] | None = "ground_station",
) -> pd.DataFrame:
    """
    Summarizes the contacts of satellites in a period (such as of
    `collect_downlinks` or `collect_relay_contacts`), by group (such as of
    each ground station, satellite, or pair of them), within the period:
    their number and minutes, a day, the mean minutes of a contact, and the
    gaps of the group (the times without a contact, see
    `collect_contact_gaps`): the longest (from the start of the period to
    the first contact, between contacts, and from the last to the end), and
    the mean of those between contacts (without the gaps at the edges of the
    period, which the period cuts short). Contacts of a group may overlap,
    such as those of a satellite with several stations. The minutes are
    those of every contact, as antennas are used (or leased, see
    `tatc.tradespace.lease_rate`), whether or not the contacts of a group
    overlap.

    Args:
        contacts (pandas.DataFrame): The contacts: the `start` and `end` of
            each, and the columns of the groups.
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        by (str | Sequence[str] | None): The column (or columns) of the
            groups, such as `"ground_station"`, `"satellite"`, or both, or
            `None` for every contact together.

    Returns:
        pandas.DataFrame: a row per group with contacts in the period
            (indexed by the groups, or one row without groups), and columns
            `contacts`, `minutes`, `contacts_per_day`, `minutes_per_day`,
            `mean_minutes`, `longest_gap`, and `mean_gap` (`timedelta`s,
            `NaT` for a mean without gaps between contacts)

    Raises:
        ValueError: if the period is empty, or the contacts lack a column.
    """
    keys = _get_keys(by)
    frame, begin, stop = _clip_contacts(contacts, start, end, keys)
    days = (stop - begin).total_seconds() / 86400
    columns = [
        "contacts",
        "minutes",
        "contacts_per_day",
        "minutes_per_day",
        "mean_minutes",
        "longest_gap",
        "mean_gap",
    ]

    def summary(group: pd.DataFrame) -> list[Any]:
        minutes = (group["end"] - group["start"]).dt.total_seconds().sum() / 60
        gaps = _get_gaps(group, begin, stop)
        longest = gaps["duration"].max() if len(gaps) else pd.Timedelta(0)
        between = gaps["duration"][~gaps["edge"]]
        mean = between.mean() if len(between) else pd.NaT
        count = len(group)
        return [
            count,
            minutes,
            count / days,
            minutes / days,
            minutes / count,
            longest,
            mean,
        ]

    if not keys:
        rows = [summary(frame)] if len(frame) else []
        return pd.DataFrame(rows, columns=columns)
    rows, index = [], []
    for key, group in frame.groupby(keys if len(keys) > 1 else keys[0], sort=True):
        index.append(key)
        rows.append(summary(group))
    return pd.DataFrame(
        rows, index=_group_index(index, keys) if rows else None, columns=columns
    )


def collect_contact_gaps(
    contacts: pd.DataFrame,
    start: datetime,
    end: datetime,
    by: str | Sequence[str] | None = "ground_station",
) -> pd.DataFrame:
    """
    Collects the gaps of the contacts of satellites in a period (such as of
    `collect_downlinks` or `collect_relay_contacts`), by group (such as of
    each ground station, satellite, or pair of them): the times within the
    period without a contact of the group (whose contacts may overlap), from
    the start of the period to the first contact, between contacts, and from
    the last contact to the end, whose distribution (such as its mean,
    quantiles, or the share of time in gaps longer than a limit) measures
    how often a group is in contact (see `summarize_contacts`). The gaps at
    the edges of the period (`edge`) are cut short by it, so that
    statistics of gaps between contacts omit them. Without groups and
    without contacts, the period is one gap.

    Args:
        contacts (pandas.DataFrame): The contacts: the `start` and `end` of
            each, and the columns of the groups.
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        by (str | Sequence[str] | None): The column (or columns) of the
            groups, such as `"ground_station"`, `"satellite"`, or both, or
            `None` for every contact together.

    Returns:
        pandas.DataFrame: a row per gap of each group with contacts in the
            period, in order (the columns of the groups, then `start`, `end`,
            `duration` (a `timedelta`), and `edge` (`True` for a gap from the
            start of the period, or to its end))

    Raises:
        ValueError: if the period is empty, or the contacts lack a column.
    """
    keys = _get_keys(by)
    frame, begin, stop = _clip_contacts(contacts, start, end, keys)
    if not keys:
        return _get_gaps(frame, begin, stop)
    columns = [*keys, "start", "end", "duration", "edge"]
    parts = [
        _get_gaps(group, begin, stop).assign(
            **dict(zip(keys, key if len(keys) > 1 else (key,)))
        )
        for key, group in frame.groupby(keys if len(keys) > 1 else keys[0], sort=True)
    ]
    if not parts:
        return _get_gaps(frame.iloc[:0], begin, begin).reindex(columns=columns)
    return pd.concat(parts, ignore_index=True)[columns]


def _check_option(option: Any, satellite: Any = None) -> None:
    """
    Checks a `during_contact` option (see `compute_latencies`), of a
    satellite, if named.
    """
    if not isinstance(option, str) or option not in _DURING_CONTACT:
        of = "" if satellite is None else f" of {satellite!r}"
        raise ValueError(
            f"during_contact{of} must be 'next', 'end', or 'immediate', "
            + f"not {option!r}"
        )


def _check_during_contact(during_contact: DuringContactOptions) -> None:
    """
    Checks a `during_contact` option (see `compute_latencies`), or each
    satellite's of a mapping of satellites' names to options.
    """
    if isinstance(during_contact, Mapping):
        for satellite, option in during_contact.items():
            _check_option(option, satellite)
    else:
        _check_option(during_contact)


def _get_satellite_options(
    during_contact: DuringContactOptions, satellites: Any
) -> dict[Any, DuringContact]:
    """
    Gets the `during_contact` option of each of the satellites named
    (missing names, of platforms other than satellites, are skipped): the
    option given, or that of a mapping (which must name each).
    """
    names = list(dict.fromkeys(s for s in satellites if not pd.isna(s)))
    if isinstance(during_contact, Mapping):
        missing = sorted(set(names) - set(during_contact), key=str)
        if missing:
            raise ValueError(
                f"during_contact gives no option for the satellites {missing}"
            )
        return {name: during_contact[name] for name in names}
    return {name: during_contact for name in names}


def _get_during_contact(
    observations: pd.DataFrame,
    during_contact: DuringContactOptions,
) -> DuringContact | np.ndarray:
    """
    Gets the `during_contact` option of each observation (see
    `compute_latencies`): the option given, or that of each observation's
    satellite, of a mapping of satellites' names (`"end"` for the
    observations of other platforms, which are not downlinked).
    """
    _check_during_contact(during_contact)
    if not isinstance(during_contact, Mapping):
        return during_contact
    if "satellite" not in observations.columns:
        return np.full(len(observations), "end", dtype=object)
    satellites = pd.Series(observations["satellite"].to_numpy(), dtype=object)
    named = satellites.notna().to_numpy()
    options = _get_satellite_options(during_contact, satellites[named])
    return np.array(
        [options[s] if n else "end" for s, n in zip(satellites, named)],
        dtype=object,
    )


def _get_kept_columns(
    observations: pd.DataFrame, keep: bool | Sequence[str], columns: Sequence[str]
) -> list[str]:
    """
    Gets the other columns of observations to keep in their latencies (see
    `compute_latencies`): those named, or every one if `keep` is `True`,
    except those of the latencies and the observations' time.
    """
    reserved = {*columns, "relay", "epoch", "observed", "downlinked", "latency"}
    if "epoch" not in observations.columns:
        reserved.add("time")  # (the observations' time)
    if keep is True:
        return [c for c in observations.columns if c not in reserved]
    if keep is False:
        return []
    if isinstance(keep, str):
        keep = [keep]
    missing = [c for c in keep if c not in observations.columns]
    if missing:
        raise ValueError(f"the observations have no columns {missing}")
    clash = [c for c in keep if c in reserved]
    if clash:
        raise ValueError(f"the columns {clash} are those of the latencies")
    return list(dict.fromkeys(keep))


def _find_endpoint_downlinks(
    obs: pd.DataFrame,
    contacts: pd.DataFrame,
    named: list[str],
) -> pd.DataFrame:
    """
    Finds the downlink of each observation (sorted by end) through the
    contacts of one endpoint (a ground station, or a relay satellite and its
    ground station), which do not overlap each other: at the epoch of the
    first contact that starts after the observation ends, or by a contact in
    progress (see `compute_latencies`), if earlier, by the observation's
    `during_contact` option (`_during`).
    """
    # pair each observation with the first contact that starts after it ends
    found = pd.merge_asof(
        obs[["_satellite", "epoch", "end"]],
        contacts.sort_values(by="downlink_start"),
        by="_satellite",
        left_on="end",
        right_on="downlink_start",
        direction="forward",
    )
    during = obs["_during"].to_numpy()
    if (during != "next").any():
        # the first contact that ends after the observation ends, which is in
        # progress if it started before the observation ends (as the contacts
        # of an endpoint do not overlap, no other one is)
        current = pd.merge_asof(
            obs[["_satellite", "end"]],
            contacts.sort_values(by="downlink_end"),
            by="_satellite",
            left_on="end",
            right_on="downlink_end",
            direction="forward",
        )
        in_progress = (current["downlink_start"] <= current["end"]) & (during != "next")
        immediate = current["downlink_start"].where(
            current["downlink_start"] > found["epoch"], found["epoch"]
        )
        downlinked = current["downlink_end"].where(during == "end", immediate)
        earlier = in_progress & (
            found["downlinked"].isna() | (downlinked < found["downlinked"])
        )
        for column in named:
            found.loc[earlier, column] = current.loc[earlier, column]
        found.loc[earlier, "downlinked"] = downlinked[earlier]
    return found[[*named, "downlinked"]]


def _find_downlinks(
    observations: pd.DataFrame,
    downlinks: pd.DataFrame,
    during_contact: DuringContact | np.ndarray = "end",
) -> pd.DataFrame:
    """
    Finds the downlink of each observation of satellites (see
    `compute_latencies`): its `ground_station` (and `relay`, if the downlinks
    name relays, see `collect_relay_contacts`) and the time it is
    `downlinked` (missing without one, as for the observations of other
    platforms): the earliest through any endpoint (a ground station, or a
    relay satellite and its ground station), whose contacts may overlap
    those of others.

    Args:
        observations (pandas.DataFrame): The observations, each with its
            time (`epoch`) and `end`.
        downlinks (pandas.DataFrame): The downlink opportunities.
        during_contact (str | numpy.ndarray): Downlink of observations that
            end during a downlink opportunity (see `compute_latencies`), or
            that of each observation.

    Returns:
        pandas.DataFrame: the downlink of each observation, with the
            observations' index
    """
    named = ["ground_station"] + (["relay"] if "relay" in downlinks.columns else [])
    endpoint = named + (
        ["relay_satellite"] if "relay_satellite" in downlinks.columns else []
    )
    obs = pd.DataFrame(
        {
            # the satellite of each observation (missing for other platforms),
            # as objects, so that it is compared with the downlinks' whatever
            # the dtypes
            "_satellite": pd.Series(
                (
                    observations["satellite"].to_numpy()
                    if "satellite" in observations.columns
                    else None
                ),
                index=range(len(observations)),
                dtype=object,
            ),
            "epoch": observations["epoch"].array,
            # merge keys must share a unit (frames may come from other
            # sources, such as files)
            "end": observations["end"].dt.as_unit("ns").array,
            "_during": (
                np.full(len(observations), during_contact, dtype=object)
                if isinstance(during_contact, str)
                else np.asarray(during_contact, dtype=object)
            ),
            "_row": np.arange(len(observations)),
        }
    )
    obs = obs.sort_values(by="end").reset_index(drop=True)
    found = pd.DataFrame(
        {
            **{
                column: pd.Series(None, index=obs.index, dtype=object)
                for column in named
            },
            "downlinked": pd.Series(
                pd.NaT, index=obs.index, dtype="datetime64[ns, UTC]"
            ),
        }
    )
    contacts = downlinks[["satellite", *endpoint, "start", "epoch", "end"]].rename(
        columns={
            "satellite": "_satellite",
            "start": "downlink_start",
            "epoch": "downlinked",
            "end": "downlink_end",
        }
    )
    for column in ["_satellite", *endpoint]:
        contacts[column] = contacts[column].astype(object)
    for column in ["downlink_start", "downlinked", "downlink_end"]:
        contacts[column] = contacts[column].dt.as_unit("ns")
    # the contacts of each endpoint, which do not overlap each other
    keys = np.array(
        [
            "\x00".join(map(str, row))
            for row in contacts[endpoint].itertuples(index=False)
        ],
        dtype=object,
    )
    for _, group in contacts.groupby(keys, sort=False):
        candidate = _find_endpoint_downlinks(obs, group, named)
        earlier = candidate["downlinked"].notna() & (
            found["downlinked"].isna() | (candidate["downlinked"] < found["downlinked"])
        )
        for column in named:
            found.loc[earlier, column] = candidate.loc[earlier, column]
        found.loc[earlier, "downlinked"] = candidate.loc[earlier, "downlinked"]
    found = found.iloc[np.argsort(obs["_row"].to_numpy(), kind="stable")]
    return pd.DataFrame(
        {column: found[column].array for column in [*named, "downlinked"]},
        index=observations.index,
    )


def _find_routed_downlinks(
    observations: pd.DataFrame,
    downlinks: pd.DataFrame,
    during_contact: DuringContactOptions,
    windows: Windows,
    *,
    duration: int,
    buffer: int,
) -> pd.DataFrame:
    """
    Finds the downlink of each observation (see `_find_downlinks`), with
    its data routed through crosslinks (see `compute_latencies`): the
    earliest of the downlinks of its own satellite and of each satellite
    its data reaches, as of an observation of that satellite when the data
    is ready there, naming that satellite (`downlink_satellite`) and the
    crosslinks that carried the data to it (`hops`).
    """
    satellites = (
        observations["satellite"].to_numpy(dtype=object)
        if "satellite" in observations.columns
        else np.full(len(observations), None, dtype=object)
    )
    epochs = as_nanoseconds(observations["epoch"])
    ends = as_nanoseconds(observations["end"])
    # an observation of each satellite that each observation's data reaches,
    # at each time it could be ready there (with fewer crosslinks if later)
    sources = np.array([windows.index.get(name, -1) for name in satellites])
    sources[pd.isna(observations["end"]).to_numpy()] = -1
    origin, holder, times, hops = route_data(
        windows,
        sources,
        ends,
        duration=duration,
        buffer=buffer,
    )
    names = np.array(list(windows.index), dtype=object)
    rows = pd.DataFrame(
        {
            "satellite": np.concatenate([satellites, names[holder]]),
            "epoch": pd.to_datetime(np.concatenate([epochs, times]), utc=True),
            "end": pd.to_datetime(np.concatenate([ends, times]), utc=True),
        }
    )
    # (each satellite's data downlinked with its own option)
    found = _find_downlinks(rows, downlinks, _get_during_contact(rows, during_contact))
    found["downlink_satellite"] = rows["satellite"].to_numpy()
    found["hops"] = np.concatenate([np.zeros(len(observations), dtype=np.int64), hops])
    found["_origin"] = np.concatenate([np.arange(len(observations)), origin])
    # the earliest downlink of each observation (with the fewest crosslinks)
    found = found.sort_values(
        ["_origin", "downlinked", "hops"], na_position="last", kind="stable"
    ).drop_duplicates("_origin")
    found = found.set_index("_origin").sort_index()
    missing = found["downlinked"].isna()
    found["downlink_satellite"] = found["downlink_satellite"].astype(object)
    found.loc[missing, "downlink_satellite"] = None
    found["hops"] = found["hops"].astype("Int64").mask(missing)
    found.index = observations.index
    return found


def reduce_latencies(
    latency_observations: gpd.GeoDataFrame,
    targets: gpd.GeoDataFrame | gpd.GeoSeries | None = None,
) -> gpd.GeoDataFrame:
    """
    Reduce observation latencies: for each unique target (`target_hash`,
    see `tatc.analysis.coverage_metrics._get_target_keys`) in
    `latency_observations`, computes the mean latency and the total number
    of samples (observation/downlink pairs). An observation with no
    matching downlink has an undefined (NaT) latency (see
    `compute_latencies`), which is excluded from the mean rather than
    counted as zero, while still counting toward `samples`. With `targets`,
    the result has a row for every target, in their order, as for
    `tatc.analysis.coverage_metrics.reduce_observations`: a target not
    observed has no samples (zero) and an undefined (NaT) latency.

    Args:
        latency_observations (geopandas.GeoDataFrame): The latency observations.
        targets (geopandas.GeoDataFrame | geopandas.GeoSeries | None): The
            targets, including those not observed, with the other columns of
            a data frame of targets, or `None` for those observed.

    Returns:
        geopandas.GeoDataFrame: The data frame with reduced latencies.
    """
    return _reduce_by_target(latency_observations, targets, ["latency"])


def grid_latencies(
    reduced_latencies: gpd.GeoDataFrame, cells: gpd.GeoDataFrame
) -> gpd.GeoDataFrame:
    """
    Grid reduced latencies to cells: for every cell, sums the number of
    samples across every point it contains, and combines those points'
    latency into a single sample-weighted arithmetic mean per cell. Every
    cell is gridded: a cell that contains no observed point has no samples
    (zero) and an undefined (NaT) latency.

    Args:
        reduced_latencies (geopandas.GeoDataFrame): The reduced latencies.
        cells (geopandas.GeoDataFrame): The cell specification, with a
            `cell_id` column.

    Returns:
        geopandas.GeoDataFrame: The cells, with the `samples` and `latency`
            of each.
    """
    return _grid_means(reduced_latencies, cells, ["latency"])
