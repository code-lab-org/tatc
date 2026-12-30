"""
Methods to analyze the flow of data from satellites to the ground: the data
each satellite generates and stores, the links scheduled through ground
stations and relays with a limited number of antennas, and the time each
observation's data reaches the ground (its latency) or whether storage
overflows and it is lost. A coarse model for concept studies, on a grid of
time whose step sets the accuracy of times.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
from skyfield.functions import angle_between

from ..._core.warnings import warn
from ...constants import de421
from ...schemas import GroundStation, Relay, Satellite
from ...schemas.communication import DataFlow
from ..._core.time import (
    check_aware,
    get_seconds,
    to_time_from_offsets,
    to_utc,
    to_utc_timestamp,
)
from .._frames import get_platform_columns
from ..._core.results import get_observation_ends, get_observation_times
from .._frames import get_empty_latency_frame
from .._inputs import check_distinct_names
from .._platforms import SATELLITE
from ._downlinks import find_downlinks
from ._flow_tables import (
    build_cell_links,
    build_runs,
    build_storage,
    build_summary,
    build_utilization,
    get_endpoint_by_cell,
)
from ._link_simulation import Endpoints, compute_indexed_rates, simulate
from ._observation_data import (
    GenerationProfile,
    compute_observation_volumes,
    get_column,
    get_generation_profile,
    get_period,
)
from ._storage import Storage, find_deliveries
from .link_sampling import _get_terminals, get_generation_rate, sample_link_geometry

# data flows pickled by earlier versions name the class of their storages here
_Storage = Storage


def _get_number_cells(start: datetime, end: datetime, step: timedelta) -> int:
    """Gets the number of cells of the grid of time from start to end."""
    return max(0, math.ceil((end - start) / step))


def _get_cell_lengths(start: datetime, end: datetime, step: timedelta) -> np.ndarray:
    """Gets the length (seconds) of each cell, the last one ending at the end."""
    # (the time between two in a time zone is otherwise that of its clocks,
    # which may change between them)
    start, end = to_utc(start), to_utc(end)
    lengths = np.full(_get_number_cells(start, end, step), step.total_seconds())
    if len(lengths):
        lengths[-1] = (end - start).total_seconds() - step.total_seconds() * (
            len(lengths) - 1
        )
    return lengths


def compute_generation(
    satellite: Satellite,
    start: datetime,
    end: datetime,
    step: timedelta = timedelta(seconds=30),
) -> np.ndarray:
    """
    Computes the volume of data a satellite generates in each cell of a grid
    of time from `start` to `end` with `step`: its rate of generation (see
    `link_sampling.get_generation_rate`) times its duty cycle over the length
    of the cell, while it is active (its activity sampled at the middle of
    each cell; see `schemas.DataGeneration`).

    Args:
        satellite (Satellite): The satellite.
        start (datetime.datetime): The start of the grid.
        end (datetime.datetime): The end of the grid.
        step (datetime.timedelta): The step of the grid.

    Returns:
        numpy.ndarray: The volume (bits) of each cell (zeros without a rate).
    """
    check_aware("start", start)
    check_aware("end", end)
    lengths = _get_cell_lengths(start, end, step)
    rate = get_generation_rate(satellite)
    if rate is None or len(lengths) == 0:
        return np.zeros_like(lengths)
    generation = (
        satellite.communications.generation
        if satellite.communications is not None
        else None
    )
    volume = rate * lengths * (generation.duty_cycle if generation else 1)
    if generation is not None and generation.activity != "always":
        middles = step.total_seconds() * np.arange(len(lengths)) + lengths / 2
        track = satellite.get_track(to_time_from_offsets(start, middles))
        if generation.activity == "sunlit":
            active = np.asarray(track.is_sunlit(de421), dtype=bool)
        else:
            # the point below is in daylight if the sun is within 90 degrees of
            # the satellite's direction from the Earth's center
            sun = de421["earth"].at(track.t).observe(de421["sun"]).position.m
            active = angle_between(track.position.m, sun) < np.pi / 2
        volume = np.where(active, volume, 0.0)
    return volume


@dataclass(frozen=True)
class DataFlowResult:
    """
    The result of a data flow analysis (see `compute_data_flow`).

    Attributes:
        schedule (pandas.DataFrame): The links taken, as runs of consecutive
            cells: `satellite`, `transmitter`, `transmitter_index` (within
            its satellite, as names may repeat), `ground_station`, `relay`,
            `relay_satellite`, `start`, `end`, the `volume` (bits) delivered,
            the `mean_rate` (bits per second) of the link, the
            `transmit_time` in which it sends the volume (less than from its
            start to its end, which are those of cells, if the contact or the
            data stored starts or ends within a cell, or the link is held),
            and the `capacity` (bits), the most that it could send.
        links (pandas.DataFrame): The links taken in each cell of the grid of
            time, such as for the `downlinks` of `schedule_tasks`: the
            columns that identify those of the `schedule`, the `start` and
            `end` of the contact within the cell, and the `capacity` (bits),
            the most that the link could send in it.
        storage (pandas.DataFrame): The storage of each satellite at the end
            of each cell of the grid of time: `satellite`, `time`, `backlog`
            (bits), and the cumulative volumes `generated`, `delivered`, and
            `lost` (bits).
        summary (pandas.DataFrame): For each satellite: the volumes
            `generated`, `delivered`, and `lost` (bits), the `loss_fraction`,
            the `peak_backlog` and `final_backlog` (bits), and the `storage`
            (bits, missing without a limit).
        utilization (pandas.DataFrame): For each ground station and relay
            satellite that links: its `antennas` (missing without a limit),
            the `busy_fraction` of the antennas' time taken, and the `volume`
            (bits) delivered through it.
    """

    schedule: pd.DataFrame
    links: pd.DataFrame
    storage: pd.DataFrame
    summary: pd.DataFrame
    utilization: pd.DataFrame
    start: datetime
    step: timedelta
    _storages: dict[str, Storage]
    _endpoints: dict[str, tuple[np.ndarray, np.ndarray]]

    @property
    def satellites(self) -> list[str]:
        """The names of the satellites whose data flow is analyzed."""
        return list(self._storages)

    def find(self, observations: pd.DataFrame) -> pd.DataFrame:
        """
        Finds the time each observation of an analyzed satellite reaches the
        ground (`downlinked`), through which `ground_station` (and `relay`),
        and whether it is `lost` (generated while the storage was full). Its
        data is the volume generated up to its `end`, delivered first in,
        first out. An observation made while its satellite generates no data
        (in a cell of the grid of time in which it is inactive, see
        `compute_generation`, or outside its period) has no data to deliver:
        it is neither downlinked nor lost. If its satellite generates data by
        its observations, an observation is lost if any of its data is.

        Args:
            observations (pandas.DataFrame): The observations, each naming its
                `satellite`, with its `end` (and `start`, if its satellite
                generates data by its observations).

        Returns:
            pandas.DataFrame: The `ground_station`, `relay`, `downlinked`, and
                `lost` of each observation, with the observations' index
                (missing for the observations of other satellites, and the
                downlink of those not delivered by the end of the analysis or
                made while their satellite generates no data).
        """
        n = len(observations)
        ground_station = np.full(n, None, dtype=object)
        relay = np.full(n, None, dtype=object)
        downlinked = np.full(n, np.nan)
        lost = np.zeros(n, dtype=bool)
        if n and "satellite" in observations.columns and self._storages:
            # the edges of the cells of the grid of time
            edges = np.r_[
                0.0,
                get_seconds(self.storage["time"].drop_duplicates(), self.start),
            ]
            if any(s.profile is not None for s in self._storages.values()):
                # as they generate their data
                period = get_period(observations)
            else:
                period = (pd.to_datetime(observations["end"], utc=True),) * 2
            starts, ends = (get_seconds(times, self.start) for times in period)
            names = get_column(observations, "satellite")
            for name, storage in self._storages.items():
                rows = np.flatnonzero(names == name)
                if len(rows) and len(storage.generated):
                    found = find_deliveries(storage, ends[rows], edges, starts[rows])
                    downlinked[rows], lost[rows], cell = found
                    endpoints = self._endpoints[name]
                    delivered = ~np.isnan(downlinked[rows])
                    ground_station[rows[delivered]] = endpoints[0][cell[delivered]]
                    relay[rows[delivered]] = endpoints[1][cell[delivered]]
        times = to_utc_timestamp(self.start) + pd.to_timedelta(downlinked, unit="s")
        return pd.DataFrame(
            {
                "ground_station": ground_station,
                "relay": relay,
                "downlinked": pd.Series(times, dtype="datetime64[ns, UTC]").array,
                "lost": lost,
            },
            index=observations.index,
        )


def get_storage_state(flow: DataFlowResult) -> dict[str, dict[str, Any]]:
    """
    Gets what a data flow holds besides its tables, from which it finds the
    delivery of observations (see `DataFlowResult.find`), as numbers, text,
    and arrays of them, such as to keep it (see `tatc.export.to_dict`).

    Args:
        flow (DataFlowResult): The data flow.

    Returns:
        dict[str, dict[str, Any]]: for each satellite, the volumes in each
            cell of the grid of time, the backlog at its start, the profile of
            generation by observations (if any), and the ground station and
            relay of each cell (if any)
    """
    # pylint: disable=protected-access
    states = {}
    for name, storage in flow._storages.items():
        state = storage.get_state()
        if name in flow._endpoints:
            state["ground_station"], state["relay"] = flow._endpoints[name]
        states[name] = state
    return states


def restore_data_flow(
    tables: Mapping[str, pd.DataFrame],
    start: datetime,
    step: timedelta,
    states: Mapping[str, Mapping[str, Any]],
) -> DataFlowResult:
    """
    Gets a data flow from its tables and what it holds besides them.

    Args:
        tables (Mapping[str, pandas.DataFrame]): Its tables, by name.
        start (datetime.datetime): The start of its grid of time.
        step (datetime.timedelta): The step of its grid of time.
        states (Mapping[str, Mapping[str, Any]]): The state of each satellite
            (see `get_storage_state`), whose arrays may be lists.

    Returns:
        DataFlowResult: the data flow
    """
    storages, endpoints = {}, {}
    for name, state in states.items():
        storages[name] = Storage.from_state(state)
        if "ground_station" in state:
            endpoints[name] = (
                np.array(state["ground_station"], dtype=object),
                np.array(state["relay"], dtype=object),
            )
    return DataFlowResult(
        **tables, start=start, step=step, _storages=storages, _endpoints=endpoints
    )


def is_data_flow_modeled(satellite: Satellite) -> bool:
    """
    Checks whether the data flow of a satellite can be modeled: whether it
    generates data at a known rate (see `link_sampling.get_generation_rate`)
    and has a transmitter (of its communications, or at its resources'
    `downlink_rate`).

    Args:
        satellite (Satellite): The satellite.

    Returns:
        bool: `True` if its data flow can be modeled
    """
    return get_generation_rate(satellite) is not None and bool(
        _get_terminals(satellite)
    )


def _get_profiles(
    satellites: Sequence[Satellite], observations: pd.DataFrame, start: datetime
) -> dict[str, GenerationProfile | None]:
    """
    Gets the profile of the data that each satellite (by name) generates by
    its observations, or `None` if the volume of one is not known.
    """
    names = get_column(observations, "satellite")
    return {
        satellite.name: get_generation_profile(
            satellite, observations[names == satellite.name], to_utc_timestamp(start)
        )
        for satellite in satellites
    }


def _get_modeled(
    satellites: Sequence[Satellite],
    model: DataFlow,
    observations: pd.DataFrame | None,
    start: datetime,
) -> tuple[list[Satellite], dict[str, GenerationProfile | None]]:
    """
    Gets the satellites whose data flow can be modeled, and the profile of the
    data that each satellite (by name) generates by its observations, if the
    model generates data by them (see `_get_profiles`). Warns of the other
    satellites, or raises a `ValueError` if the model is `strict`.
    """
    profiles: dict[str, GenerationProfile | None] = {}
    if model.generation == "observations":
        if observations is None:
            raise ValueError(
                'give the observations that generate data (generation="observations")'
            )
        profiles = _get_profiles(satellites, observations, start)
        modeled = [
            s
            for s in satellites
            if profiles[s.name] is not None and bool(_get_terminals(s))
        ]
        reason = "volumes or a data rate of its observations (with a start and end)"
    else:
        modeled = [s for s in satellites if is_data_flow_modeled(s)]
        reason = "a rate of generation"
    others = [s.name for s in satellites if all(s is not m for m in modeled)]
    if others:
        message = (
            f"the data flow of satellites {others} cannot be modeled (without "
            + f"{reason}, or a transmitter): their latencies are found "
            + "by timing alone, and they take no antennas"
        )
        if model.strict:
            raise ValueError(message)
        warn(message)
    names = {s.name for s in modeled}
    instants = [
        name
        for name, profile in profiles.items()
        if name in names and profile is not None and profile.instants
    ]
    if instants:
        warn(
            f"satellites {instants} have observations of no duration "
            + "(whose end is not after their start), which generate no data: "
            + "give the volume of each"
        )
    return modeled, profiles


def _clip_samples(
    samples: pd.DataFrame, start: datetime, end: datetime, step: timedelta
) -> pd.DataFrame:
    """
    Clips samples of the geometry of contacts (see `sample_link_geometry`) to
    the end of the analysis, with the start of the contact within the cell of
    each (`begins`, seconds from the start of the analysis).
    """
    # the contacts end with the period, within a shorter last cell
    times = pd.to_datetime(samples["time"], utc=True)
    after = times - to_utc_timestamp(end)
    excess = after / step + samples["fraction"] / 2
    samples = samples.assign(
        fraction=samples["fraction"] - excess.clip(0, samples["fraction"]),
        # the start of the contact within the cell (seconds)
        begins=get_seconds(times, start)
        - samples["fraction"] * step.total_seconds() / 2,
    )
    return samples[samples["fraction"] > 0]


def _compute_generations(
    satellites: Sequence[Satellite],
    profiles: Mapping[str, GenerationProfile | None],
    start: datetime,
    end: datetime,
    step: timedelta,
    periods: Mapping[str, tuple[datetime, datetime]] | None,
) -> np.ndarray:
    """
    Computes the volume of data that each satellite generates in each cell of
    the grid of time (shape: satellites by cells): that of its observations,
    if it has a profile of them, or else at its rate (see
    `compute_generation`), during its period, if given.
    """
    lengths = _get_cell_lengths(start, end, step)
    generation = np.zeros((len(satellites), len(lengths)))
    bounds = np.r_[0.0, np.cumsum(lengths)]
    for i, satellite in enumerate(satellites):
        profile = profiles.get(satellite.name)
        if profile is not None:
            generation[i] = np.diff(profile.get_volume(bounds))
            continue
        generation[i] = compute_generation(satellite, start, end, step)
        if periods is not None and satellite.name in periods:
            # generated only while active (in cells whose middles are in its period)
            first, last = (
                (to_utc_timestamp(time) - to_utc_timestamp(start)).total_seconds()
                for time in periods[satellite.name]
            )
            middles = step.total_seconds() * np.arange(len(lengths)) + lengths / 2
            generation[i, (middles < first) | (middles >= last)] = 0
    return generation


def analyze_data_flow(
    contacts: pd.DataFrame,
    satellites: Sequence[Satellite],
    ground_stations: Sequence[GroundStation] = (),
    relays: Sequence[Relay] = (),
    *,
    start: datetime,
    end: datetime,
    model: DataFlow = DataFlow(),
    samples: pd.DataFrame | None = None,
    periods: Mapping[str, tuple[datetime, datetime]] | None = None,
    observations: pd.DataFrame | None = None,
) -> DataFlowResult:
    """
    Analyzes the flow of data from satellites through their contacts with
    ground stations and relays (see `compute_data_flow`), without the
    latencies of observations.

    Args:
        contacts (pandas.DataFrame): The contacts with ground stations and
            relays (see `collect_downlinks` and `collect_relay_contacts`).
        satellites (Sequence[Satellite]): The satellites, in order of priority
            among contacts that start together.
        ground_stations (Sequence[GroundStation]): The ground stations.
        relays (Sequence[Relay]): The relays.
        start (datetime.datetime): The start of the analysis.
        end (datetime.datetime): The end of the analysis.
        model (DataFlow): The options of the analysis.
        samples (pandas.DataFrame | None): The samples of the contacts'
            geometry on the model's grid of time (see `sample_link_geometry`),
            if already computed.
        periods (Mapping[str, tuple[datetime, datetime]] | None): The period
            in which each satellite is active (and generates data), by name,
            if not the whole analysis.
        observations (pandas.DataFrame | None): The observations that
            generate data, with the model's `generation="observations"`.

    Returns:
        DataFlowResult: The result.

    Raises:
        ValueError: If the data flow of a satellite cannot be modeled and the
            model is `strict`, if satellites share a name, if `start` or `end`
            has no time zone, or if observations generate data and are not
            given, have volumes that are negative or infinite, or need the
            rate of one of several instruments of the same name.
    """
    check_aware("start", start)
    check_aware("end", end)
    check_distinct_names(list(satellites), SATELLITE, SATELLITE.argument)
    modeled, profiles = _get_modeled(satellites, model, observations, start)
    names = [satellite.name for satellite in modeled]
    step = model.step
    lengths = _get_cell_lengths(start, end, step)
    if samples is None:
        if len(contacts):
            contacts = contacts[contacts["satellite"].isin(names)]
        samples = sample_link_geometry(
            contacts, modeled, ground_stations, relays, start=start, step=step
        )
    elif len(samples):
        samples = samples[samples["satellite"].isin(names)]
    if len(samples):
        samples = _clip_samples(samples, start, end, step)
    schedule, storages = simulate(
        compute_indexed_rates(samples, modeled, ground_stations, relays),
        modeled,
        Endpoints.of(ground_stations, relays),
        _compute_generations(modeled, profiles, start, end, step, periods),
        model,
        [profiles.get(satellite.name) for satellite in modeled],
    )
    return DataFlowResult(
        schedule=build_runs(schedule, start, end, step),
        links=build_cell_links(schedule, start, step),
        storage=build_storage(storages, start, lengths),
        summary=build_summary(modeled, storages),
        utilization=build_utilization(
            schedule, ground_stations, relays, float(lengths.sum()), step
        ),
        start=start,
        step=step,
        _storages=storages,
        _endpoints={
            name: get_endpoint_by_cell(
                schedule[schedule["satellite"] == name], len(lengths)
            )
            for name in storages
        },
    )


def find_data_flow_downlinks(
    observations: pd.DataFrame, contacts: pd.DataFrame, result: DataFlowResult
) -> pd.DataFrame:
    """
    Finds the downlink of each observation: through the data flow of its
    satellite, if analyzed (see `DataFlowResult.find`), or else by timing
    alone (with `during_contact="end"`, see `compute_latencies`).

    Args:
        observations (pandas.DataFrame): The observations, each with its time
            (`epoch`) and `end`.
        contacts (pandas.DataFrame): The contacts with ground stations and
            relays.
        result (DataFlowResult): The data flow.

    Returns:
        pandas.DataFrame: The `ground_station`, `relay`, `downlinked`, and
            `lost` of each observation, with the observations' index.
    """
    found = result.find(observations)
    if "satellite" not in observations.columns or len(contacts) == 0:
        return found
    timed = ~observations["satellite"].isin(result.satellites).to_numpy()
    if np.any(timed):
        contacts = contacts.copy()
        for column in ["relay", "relay_satellite"]:
            if column not in contacts.columns:
                contacts[column] = None
        alone = find_downlinks(observations[timed], contacts, "end")
        for column in ["ground_station", "relay", "downlinked"]:
            # (an array of the same type, as pandas 2 makes the times objects
            # if none of those of an array of objects is downlinked)
            found.loc[timed, column] = alone[column].array
    return found


def compute_data_flow(
    observations: gpd.GeoDataFrame,
    contacts: pd.DataFrame,
    satellites: Sequence[Satellite],
    ground_stations: Sequence[GroundStation] = (),
    relays: Sequence[Relay] = (),
    *,
    start: datetime,
    end: datetime,
    model: DataFlow = DataFlow(),
) -> tuple[gpd.GeoDataFrame, DataFlowResult]:
    """
    Computes the latencies of observations through the flow of data from
    satellites to the ground, rather than by timing alone (see
    `compute_latencies`). Each satellite generates data (see
    `compute_generation`), stores it, and sends it first in, first out over
    links through its contacts with ground stations and relays (see
    `collect_downlinks` and `collect_relay_contacts`), at rates from link
    budgets (see `link_sampling.compute_link_rates`). Data generated while its
    storage (its resources' `storage`) is full is lost. An observation
    reaches the ground when the data generated up to its end is delivered;
    one made while its satellite generates no data (inactive, as sampled on
    the grid of time) has none to deliver, and is neither downlinked nor
    lost.

    With the model's `generation="observations"`, satellites generate data
    only as they observe, such as the images of a tasking plan (see
    `schedule_tasks`): the `volume` (bits) of each observation, if given, or
    else the rate of its instrument over its duration (see
    `compute_observation_volumes`), once for observations at the same time. The
    data flow of a satellite is not modeled if the volume of one of its
    observations is not known, such as one with a time alone. An observation
    is lost if the storage fills before all of its data is stored. One of no
    duration and without a volume generates no data, with a warning, nor does
    one without a time (missing), and neither is downlinked.

    Links are scheduled cell by cell of the grid of time. Each transmitter
    sends over one link at a time, and each ground station and relay
    satellite receives over at most its `antennas` at a time (any number
    without communications); a relay satellite forwards at most its
    `feeder_rate`, shared by its links, and stores nothing. A link continues
    while its contact lasts, until the satellite's storage empties (with the
    model's `release="empty"`, after which it requests a link again once more
    than `min_backlog` is stored) or to the end of the contact (with
    `release="end"`). Satellites that request links take free antennas in
    the order they began to wait (then in the order given), each its fastest
    link first, if its contact lasts at least the endpoint's
    `min_access_time`. Data generated during a link is sent as it is
    generated, or, with the model's `streaming=False`, recorded and played
    back at the end of the link's contact, after the data stored before:
    once the capacity left in the contact (at the link's current rate) no
    longer exceeds the data stored and still to generate in it, the link
    being held until then.

    The analysis is on a grid of time from `start` with the model's `step`,
    which sets the accuracy of times, starting with the model's
    `initial_backlog` stored on each satellite (an analysis of at least a day
    is less sensitive to it). The latencies of satellites whose data flow
    cannot be modeled (see `is_data_flow_modeled`) are found by timing alone,
    unless the model is `strict`.

    Args:
        observations (geopandas.GeoDataFrame): The observations of each
            satellite (see `compute_latencies`), and optionally the `volume`
            (bits) of each, if they generate data.
        contacts (pandas.DataFrame): The contacts with ground stations and
            relays.
        satellites (Sequence[Satellite]): The satellites, in order of priority
            among contacts that start together.
        ground_stations (Sequence[GroundStation]): The ground stations.
        relays (Sequence[Relay]): The relays.
        start (datetime.datetime): The start of the analysis.
        end (datetime.datetime): The end of the analysis.
        model (DataFlow): The options of the analysis.

    Returns:
        tuple[geopandas.GeoDataFrame, DataFlowResult]: The latencies (with the
            columns of `compute_latencies`, the `relay` of each downlink,
            whether each observation is `lost`, and, if observations generate
            data, the `volume` of each), and the data flow.
    """
    result = analyze_data_flow(
        contacts,
        satellites,
        ground_stations,
        relays,
        start=start,
        end=end,
        model=model,
        observations=observations if model.generation == "observations" else None,
    )
    empty = get_empty_latency_frame(
        get_platform_columns(observations),
        angles="platform_alt" in observations.columns or len(observations.columns) == 0,
    )
    columns = list(empty.columns)
    columns.insert(columns.index("ground_station") + 1, "relay")
    columns.append("lost")
    if model.generation == "observations":
        columns.append("volume")
        observations = observations.assign(
            volume=compute_observation_volumes(observations, satellites)
        )
    if observations.empty:
        empty = empty.assign(
            relay=pd.Series([], dtype=object),
            lost=pd.Series([], dtype=bool),
            volume=pd.Series([], dtype=float),
        )
        return empty[columns], result
    obs = observations.copy()
    obs["epoch"] = get_observation_times(observations).dt.as_unit("ns").to_numpy()
    obs["end"] = get_observation_ends(observations).array
    found = find_data_flow_downlinks(obs, contacts, result)
    obs = obs.assign(**{column: found[column] for column in found.columns})
    obs["latency"] = obs["downlinked"] - obs["epoch"]
    obs = obs.rename(columns={"epoch": "observed"})
    obs = gpd.GeoDataFrame(
        obs[[column for column in columns if column in obs]],
        geometry="geometry",
        crs=(
            observations.crs
            if isinstance(observations, gpd.GeoDataFrame) and observations.crs
            else "EPSG:4326"
        ),
    )
    return obs.sort_values(by="observed").reset_index(drop=True), result
