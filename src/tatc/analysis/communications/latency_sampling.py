"""
Methods to perform latency analysis.

@author: Isaac Feldman
@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta
from collections.abc import Sequence
from typing import Any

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
from ..._core.results import get_observation_ends, get_observation_times
from .._targets import grid_means, reduce_by_target
from ..point_sampling import _compute_access_periods
from ..space_sampling import collect_space_observations
from ._downlinks import _check_durations, _downlink_data
from ._during_contact import (  # pylint: disable=unused-import
    DuringContact,  # (kept importable from here)
    DuringContactOptions,
    _check_during_contact,
)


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
    interest. The access periods of every station by each satellite are
    computed together, as the observations of points are (see
    `collect_observations`), sharing the costly Earth orientation quantities
    of the satellites' times (see `tatc._core.computation.run_together`).

    Args:
        stations (GroundStation | list[GroundStation]): The ground stations.
        satellites (Satellite | list[Satellite]): The observing satellite(s).
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.

    Returns:
        geopandas.GeoDataFrame: A row for each contact, sorted by start time,
        with columns:

        - `ground_station` and `satellite`: their names
        - `geometry`: the position of the station
        - `start` and `end`: when the contact starts and ends (UTC)
        - `epoch`: its midpoint

    Example:
        The contacts of a satellite with a ground station (see the example of
        `collect_observations` for the other inputs)::

            from tatc.analysis import collect_downlinks
            from tatc.schemas import GroundStation

            station = GroundStation(
                name="Svalbard", latitude=78.23, longitude=15.39, min_elevation_angle=5
            )
            downlinks = collect_downlinks(station, satellite, start, end)
    """
    satellites = check_satellites(satellites)
    check_time_window(start, end)
    stations = [stations] if isinstance(stations, GroundStation) else list(stations)
    if len(stations) == 0 or len(satellites) == 0:
        return _get_empty_downlinks_frame()
    access_periods = run_together(
        [
            _compute_access_periods(
                stations,
                satellite,
                start,
                end,
                [station.min_elevation_angle for station in stations],
            )
            for satellite in satellites
        ]
    )
    names = np.array([station.name for station in stations], dtype=object)
    places = np.array(
        [
            geo.Point(station.longitude, station.latitude, station.elevation)
            for station in stations
        ],
        dtype=object,
    )
    least = pd.TimedeltaIndex([station.min_access_time for station in stations])
    # the ground station overpasses of each satellite
    frames = []
    for satellite, (index, left, right) in zip(satellites, access_periods):
        kept = right - left >= least[index]
        index, left, right = index[kept], left[kept], right[kept]
        if len(index) > 0:
            frames.append(
                pd.DataFrame(
                    {
                        "ground_station": names[index],
                        "geometry": places[index],
                        "satellite": satellite.name,
                        "start": left,
                        "end": right,
                        "epoch": left + (right - left) / 2,
                    }
                )
            )
    if not frames:
        return _get_empty_downlinks_frame()
    gdf = gpd.GeoDataFrame(
        pd.concat(frames, ignore_index=True), geometry="geometry", crs="EPSG:4326"
    )
    return gdf.sort_values("start").reset_index(drop=True)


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
        geopandas.GeoDataFrame: A row for each contact, sorted by start time,
        with columns:

        - `relay`, `relay_satellite`, and `satellite`: the names of the relay,
          of its satellite, and of the satellite in contact with it
        - `ground_station`: the station that receives its data (missing for a
          relay without ground stations)
        - `geometry`: the lines of sight at the start and end of the line of
          sight (see `collect_space_observations`)
        - `start` and `end`: when the contact starts and ends (UTC)
        - `epoch`: its midpoint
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
    onboard_processing: timedelta = timedelta(0),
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

    With an `onboard_processing` time, the data of an observation is ready
    to send that long after the observation (its time and end), as when it
    is processed onboard (unlike `processing` on the ground, after the
    downlink). With `crosslinks` (see `collect_crosslinks`), the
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
            observations (with crosslinks, every satellite with downlinks
            that the data reaches, its own included, whose option downlinks
            it).
        keep (bool | Sequence[str]): Other columns of the observations to
            keep (after the columns below), or `True` for every one (such
            as the `start` and `end` of observations of regions, or columns
            of a study's own); the observations' time (`epoch`, or `time`)
            is the `observed` column.
        processing (datetime.timedelta): The time after each downlink until
            the data is available (such as to process it into a product on
            the ground), added to every latency (`downlinked` is the
            downlink's time).
        onboard_processing (datetime.timedelta): The time after an
            observation that its data is ready to send (such as to process
            it onboard), which delays its downlink.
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
        geopandas.GeoDataFrame: The data frame of collected latency results,
        sorted by the `observed` column in ascending order. It includes the following columns, of
        those that the observations have (with every observation, `NaT`
        latency without a matching downlink, as without any downlinks), and
        the columns kept:

        - `target_hash` (str): Hash of the observation point (see
          `tatc.utils.geometry.hash_geometry`).
        - `geometry` (geometry): Geometry representing the observation point.
        - `satellite` (object): Name or identifier of the satellite (and
          the other platform columns of the observations, if any).
        - `instrument` (object): Name or identifier of the instrument.
        - `platform_alt` (float64): Elevation angle (degrees) of the satellite at
          the time of observation.
        - `platform_az` (float64): Azimuth (degrees) of the satellite at the time
          of observation.
        - `ground_station` (object): Name or identifier of the ground station for downlink.
        - `downlink_satellite` (object) and `hops` (Int64): With
          crosslinks, the satellite that downlinks the data and the number
          of crosslinks that carry it there (missing without a downlink).
        - `downlinked` (datetime64[ns, UTC]): Timestamp when the observation data was downlinked.
        - `latency` (timedelta64[ns]): Latency between observation and
          downlink, plus the processing time.
        - `observed` (datetime64[ns, UTC]): Timestamp when the observation was made.

    Example:
        From the observations of `collect_observations` and the contacts of
        `collect_downlinks`::

            from tatc.analysis import compute_latencies

            latencies = compute_latencies(observations, downlinks)
            print(latencies[["observed", "downlinked", "latency"]])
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
    _check_durations(
        onboard_processing=onboard_processing,
        crosslink_time=crosslink_time,
        buffer_time=buffer_time,
    )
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
    ends = get_observation_ends(observations)
    # the times its data is ready to send
    ready = obs[[c for c in ["satellite", "epoch"] if c in obs.columns]].assign(
        end=ends.array
    )
    if onboard_processing > timedelta(0):
        ready = ready.assign(
            epoch=ready["epoch"] + onboard_processing,
            end=ready["end"] + onboard_processing,
        )
    found = _downlink_data(
        ready,
        downlinks,
        during_contact,
        crosslinks,
        crosslink_time=crosslink_time,
        buffer_time=buffer_time,
    )
    obs = obs.assign(**{column: found[column] for column in found.columns})
    obs = obs.iloc[ends.reset_index(drop=True).sort_values().index]
    obs = obs.reset_index(drop=True)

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
    overlap. Contacts without a value of a group's column (such as those
    through a relay, without a ground station) are in no group.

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
    # (the types of the columns, which pandas would otherwise infer from their
    # values: from none, or as times from mean gaps that are all missing)
    types = {
        "contacts": "int64",
        "minutes": "float64",
        "contacts_per_day": "float64",
        "minutes_per_day": "float64",
        "mean_minutes": "float64",
        "longest_gap": "timedelta64[ns]",
        "mean_gap": "timedelta64[ns]",
    }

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

    def build(rows: list[list[Any]], index: pd.Index | None = None) -> pd.DataFrame:
        return pd.DataFrame(
            {
                column: pd.Series([row[k] for row in rows], index=index, dtype=dtype)
                for k, (column, dtype) in enumerate(types.items())
            }
        )

    if not keys:
        return build([summary(frame)] if len(frame) else [])
    rows, index = [], []
    for key, group in frame.groupby(keys if len(keys) > 1 else keys[0], sort=True):
        index.append(key)
        rows.append(summary(group))
    return build(rows, _group_index(index, keys) if rows else None)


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
    statistics of gaps between contacts omit them. Contacts without a value
    of a group's column (such as those through a relay, without a ground
    station) are in no group. Without groups and without contacts, the
    period is one gap.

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
            period, in order (the columns of the groups, such as
            `ground_station` by default, then `start`, `end`,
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


def reduce_latencies(
    latency_observations: gpd.GeoDataFrame,
    targets: gpd.GeoDataFrame | gpd.GeoSeries | None = None,
) -> gpd.GeoDataFrame:
    """
    Computes the mean latency of each target, and its number of samples: for
    each unique target (`target_hash`,
    see `tatc.analysis._targets.get_target_keys`) in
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
        geopandas.GeoDataFrame: A row for each target, with columns
        `target_hash`, `geometry`, `latency` (the mean, a duration), and
        `samples` (and, with `targets`, their other columns).

    Example:
        From the observations of `collect_observations` and the contacts of
        `collect_downlinks`::

            from tatc.analysis import compute_latencies, reduce_latencies

            latencies = reduce_latencies(compute_latencies(observations, downlinks))
            print(latencies[["samples", "latency"]])
    """
    return reduce_by_target(latency_observations, targets, ["latency"])


def grid_latencies(
    reduced_latencies: gpd.GeoDataFrame, cells: gpd.GeoDataFrame
) -> gpd.GeoDataFrame:
    """
    Combines the latencies and samples of the points in each cell of a grid:
    for every cell, sums the number of
    samples across every point it contains, and combines those points'
    latency into a single sample-weighted arithmetic mean per cell. A point
    on the boundary of several cells (on an edge or a corner between them)
    is in one of them. Every cell is gridded: a cell that contains no
    observed point has no samples (zero) and an undefined (NaT) latency.

    Args:
        reduced_latencies (geopandas.GeoDataFrame): The reduced latencies.
        cells (geopandas.GeoDataFrame): The cell specification, with a
            `cell_id` column.

    Returns:
        geopandas.GeoDataFrame: The cells, with the `samples` and `latency`
            of each.
    """
    return grid_means(reduced_latencies, cells, ["latency"])
