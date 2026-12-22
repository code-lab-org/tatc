"""
Evaluations of mission architectures (see `tatc.schemas.Architecture`): the
observations of targets by platforms of every kind, the contacts of
satellites with ground stations and relays, the latency of each observation,
and metrics of the observations, with the value of each member measured by
leaving it out or adding it.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
from collections.abc import Callable, Mapping
from datetime import datetime, timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely import geometry as geo

from ..schemas import (
    Aircraft,
    AllPlatforms,
    GroundStation,
    Point,
    RadarStation,
    Satellite,
)
from ..schemas.architecture import Architecture, Crosslinks, Relay
from ..schemas.communication import DataFlow
from ._evaluation import (
    ArchitectureEvaluation,
    ArchitectureParts,
    collect_contacts,
    collect_pair_crosslinks,
    concat_frames,
    evaluate_parts,
)
from ._inputs import list_targets
from ._platforms import PLATFORM_KINDS, get_platform_kind
from .communications._during_contact import DuringContact
from .._core.time import check_time_window
from .footprints import (
    collect_footprint_observations,
    collect_footprints,
)
from .point_sampling import collect_observations
from .region_sampling import collect_region_observations
from ._frames import get_empty_coverage_frame, get_empty_footprint_observations

DATA_PATH_COLUMNS = ("ground_station", "relay", "downlinked", "latency")
"""The columns of the downlink of each observation of an architecture with
ground stations or relays (see `evaluate_architecture`)."""

CROSSLINK_COLUMNS = ("downlink_satellite", "hops")
"""The columns of the downlink of each observation of an architecture with
crosslinks, besides its data path: the satellite that downlinks its data and
the number of crosslinks that carry it there (see `evaluate_architecture`)."""

DATA_FLOW_COLUMNS = ("lost",)
"""The columns of the data flow of each observation of an architecture
evaluated with a data flow model, besides its downlink (see
`evaluate_architecture`)."""


def _split_targets(targets: Any) -> tuple[list, list]:
    """
    Splits targets into points (TAT-C or shapely points) and regions
    (shapely polygons and multipolygons), as `collect_observations` and
    `collect_region_observations` take them.
    """
    targets = list_targets(targets)
    targets = list(targets) if isinstance(targets, (list, tuple)) else [targets]
    points, regions = [], []
    for target in targets:
        if isinstance(target, (Point, geo.Point)):
            points.append(target)
        elif isinstance(target, (geo.Polygon, geo.MultiPolygon)):
            regions.append(target)
        else:
            raise TypeError(
                "target must be a Point, shapely Point, Polygon, or MultiPolygon, "
                f"not a {type(target).__name__}"
            )
    return points, regions


def _sample_times(
    platform: AllPlatforms,
    start: datetime,
    end: datetime,
    time_step: timedelta | None,
) -> list[datetime] | None:
    """
    Gets the times at which to sample the footprints of a platform other
    than a satellite over a period (see `collect_platform_observations`), or
    `None` for all those of an aircraft's trajectory.
    """
    if time_step is None:
        if isinstance(platform, Aircraft):
            return None
        return [start, end]
    times = list(pd.date_range(start, end, freq=time_step).to_pydatetime())
    if isinstance(platform, Aircraft):
        contained = np.atleast_1d(platform.trajectory.contains(times))
        times = [time for time, inside in zip(times, contained) if inside]
    return times


def collect_platform_observations(
    targets: Any,
    platform: AllPlatforms,
    start: datetime,
    end: datetime,
    *,
    time_step: timedelta | None = None,
    instrument_index: int | None = 0,
    elevation: float | Mapping[str, float | None] | None = None,
) -> gpd.GeoDataFrame:
    """
    Collect the observations of points and regions by one observing platform
    of any kind over a period, with the columns of each kind's observations:
    of a satellite, from its orbit (see `collect_observations` for points and
    `collect_region_observations` for regions); of an aircraft, a fixed
    surface platform, or a radar station, from its footprints (see
    `collect_footprints` and `collect_footprint_observations`, with its
    angles seen from points): those at each `time_step` from the start of
    the period (within an aircraft's trajectory), or by default the times of
    an aircraft's trajectory within the period, or the start and end of the
    period for a fixed platform, whose footprint does not change, so that it
    observes a target in view throughout the period once.

    It is the analysis of each platform of an architecture (see
    `evaluate_architecture`) and of a trade study's observations (see
    `tatc.tradespace.Observations`).

    Args:
        targets (Any): The point(s) and region(s) of interest (see
            `collect_footprint_observations`).
        platform (AllPlatforms): The observing platform.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        time_step (datetime.timedelta | None): The time between the samples
            of the footprints of a platform other than a satellite, if any.
        instrument_index (int | None): The index of the observing instrument
            on the platform, or `None` for every instrument (a radar station
            has none) except sounders, whose soundings
            `collect_sounding_observations` collects as observations.
        elevation (float | Mapping[str, float | None] | None): The elevation
            (meters) above the WGS 84 ellipsoid of the footprints of
            platforms other than satellites, or that of each kind (see
            `collect_footprints`): required for a radar station.

    Returns:
        geopandas.GeoDataFrame: The observations, sorted by start time, with
        columns `target_hash`, `geometry`, the platform's name (in the column
        of its kind, such as `satellite`), `instrument`, `start`, `end`,
        `epoch`, and, of points, `platform_alt` and `platform_az` (see
        `collect_observations`).
    """
    kind = get_platform_kind(platform)
    if kind is None:
        names = ", ".join(kind.schema.__name__ for kind in PLATFORM_KINDS)
        raise TypeError(f"platform must be a {names}, not a {type(platform).__name__}")
    check_time_window(start, end)
    if isinstance(platform, Satellite):
        points, regions = _split_targets(targets)
        frames = []
        if points:
            frames.append(
                collect_observations(points, platform, start, end, instrument_index)
            )
        if regions:
            frames.append(
                collect_region_observations(
                    regions, platform, start, end, instrument_index
                )
            )
        return concat_frames(
            frames,
            lambda: get_empty_coverage_frame(True),
        )
    if isinstance(platform, RadarStation):
        instrument_index = 0
    times = _sample_times(platform, start, end, time_step)
    empty = get_empty_footprint_observations([kind.column], True)
    if times is not None and len(times) == 0:
        return empty
    footprints = collect_footprints(
        platform,
        times,
        instrument_index=instrument_index,
        elevation=elevation,
        time_step=time_step,
    )
    if times is None and not footprints.empty:
        # the times of an aircraft's trajectory within the period
        time = pd.to_datetime(footprints["time"], utc=True)
        footprints = footprints[
            (time >= pd.Timestamp(start)) & (time <= pd.Timestamp(end))
        ]
    if footprints.empty:
        return empty
    return collect_footprint_observations(targets, footprints, platforms=platform)


@dataclasses.dataclass(frozen=True)
class _Direct:
    """
    The analyses of the members of an architecture, without a cache (see
    `evaluate_architecture`).
    """

    targets: Any
    time_step: timedelta | None
    instrument_index: int | None
    elevation: float | Mapping[str, float | None] | None

    def observe(
        self, platform: AllPlatforms, start: datetime, end: datetime
    ) -> pd.DataFrame:
        """Gets the observations of the targets by a platform over a period."""
        return collect_platform_observations(
            self.targets,
            platform,
            start,
            end,
            time_step=self.time_step,
            instrument_index=self.instrument_index,
            elevation=self.elevation,
        )

    def contact(
        self,
        satellite: Satellite,
        ground_stations: list[GroundStation],
        relays: list[Relay],
        start: datetime,
        end: datetime,
    ) -> pd.DataFrame:
        """Gets the contacts of a satellite with ground stations and relays."""
        return collect_contacts(satellite, ground_stations, relays, start, end)

    def crosslink(
        self,
        satellites: list[Satellite],
        pairs: list[tuple[int, int]],
        crosslinks: Crosslinks,
        start: datetime,
        end: datetime,
    ) -> pd.DataFrame:
        """Gets the crosslinks of pairs of satellites (indices) over a period."""
        return collect_pair_crosslinks(satellites, pairs, crosslinks, start, end)


def evaluate_architecture(
    architecture: Architecture,
    targets: Any,
    start: datetime,
    end: datetime,
    metrics: Callable[[pd.DataFrame], Mapping[str, Any]] | None = None,
    *,
    time_step: timedelta | None = None,
    instrument_index: int | None = 0,
    elevation: float | Mapping[str, float | None] | None = None,
    during_contact: DuringContact | None = None,
    data_flow: DataFlow | None = None,
) -> ArchitectureEvaluation:
    """
    Evaluates an architecture over a period: the observations of targets by
    each of its platforms over the part of the period in which it is active
    (see `collect_platform_observations`), the contacts of its satellites
    with its ground stations and relays while both are active (see
    `collect_downlinks` and `collect_relay_contacts`), the downlink of each
    observation (see `compute_latencies`), routed through the crosslinks of
    the satellites while both are active, if the architecture has them (see
    `tatc.schemas.Crosslinks`, `collect_crosslinks`, and
    `CROSSLINK_COLUMNS`), and the metrics of the observations. The value
    of each member is then measured by leaving it out, and of candidates by
    adding each (see
    `ArchitectureEvaluation.leave_one_out` and
    `ArchitectureEvaluation.add_one`), without analyzing the architecture's
    members again.

    Args:
        architecture (Architecture): The architecture.
        targets (Any): The point(s) and region(s) of interest (see
            `collect_footprint_observations`).
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        metrics (Callable | None): A function of the observations (which may
            be empty) that gives their metrics (a mapping), if any.
        time_step (datetime.timedelta | None): The time between the samples
            of the footprints of platforms other than satellites, if any
            (see `collect_platform_observations`).
        instrument_index (int | None): The index of the observing instrument
            on each platform, or `None` for every instrument.
        elevation (float | Mapping[str, float | None] | None): The elevation
            (meters) above the WGS 84 ellipsoid of the footprints of
            platforms other than satellites, or that of each kind (see
            `collect_footprints`): required for radar stations.
        during_contact (str | None): Downlink of observations that end
            during a contact, by timing alone: `"end"`, `"next"`, or
            `"immediate"` (see `compute_latencies`) for every satellite, or
            `None` (default) for each satellite's own (its communications'
            `during_contact`, see `tatc.schemas.SpacecraftCommunications`,
            `"end"` without communications).
        data_flow (DataFlow | None): A model of the flow of data, through
            which to find the downlink of each observation of satellites
            (see `compute_data_flow`), or `None` to find it by timing alone.
            Satellites that generate data and ground stations and relays that
            receive it share links through their communications. Crosslinks
            are ignored with a data flow model.

    Returns:
        ArchitectureEvaluation: the evaluation

    Example:
        The mean latency of a satellite with a ground station (see the example
        of `collect_observations` for the other inputs)::

            from tatc.analysis import evaluate_architecture
            from tatc.schemas import Architecture, GroundStation

            station = GroundStation(name="Svalbard", latitude=78.23, longitude=15.39)
            evaluation = evaluate_architecture(
                Architecture(satellites=[satellite], ground_stations=[station]),
                points,
                start,
                end,
                metrics=lambda observations: {
                    "observations": len(observations),
                    "latency": observations["latency"].mean(),
                },
            )
            print(evaluation.metrics)
    """
    check_time_window(start, end)
    if not isinstance(architecture, Architecture):
        raise TypeError(
            f"architecture must be an Architecture, not a {type(architecture).__name__}"
        )
    analyses = _Direct(targets, time_step, instrument_index, elevation)
    return evaluate_parts(
        architecture,
        ArchitectureParts(analyses, start, end),
        metrics,
        during_contact,
        data_flow,
    )
