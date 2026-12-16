"""
Crosslinks (inter-satellite links) of satellites, and the routing of data
through them (see `tatc.analysis.compute_latencies`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import bisect
from datetime import datetime, timedelta
from typing import Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd

from ...schemas import Satellite
from ..._core.time import check_time_window, to_time_from_offsets
from .._frames import get_empty_crosslinks_frame
from .._inputs import check_satellites
from ..space_sampling import collect_space_observations


def _get_orbit_normals(satellites: list[Satellite], time: datetime) -> np.ndarray:
    """
    Gets the unit normal of each satellite's orbit plane (shape (N, 3)): the
    direction of its angular momentum in the GCRS at a time.
    """
    t = to_time_from_offsets(time, np.zeros(1))
    normals = []
    for satellite in satellites:
        track = satellite.get_track(t)
        normal = np.cross(
            np.reshape(track.position.m, 3), np.reshape(track.velocity.m_per_s, 3)
        )
        normals.append(normal / np.linalg.norm(normal))
    return np.array(normals)


def collect_crosslinks(
    satellites: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    *,
    links: Literal["all", "intra-plane", "inter-plane"] = "all",
    min_grazing_altitude: float | None = 0,
    max_range: float | None = None,
    min_duration: timedelta = timedelta(seconds=60),
    plane_tolerance: float = 1.0,
) -> gpd.GeoDataFrame:
    """
    Collect the crosslinks (inter-satellite links) of satellites, along
    which `compute_latencies` routes their data to a downlink: the periods
    when two satellites have a line of sight that grazes the Earth no lower
    than `min_grazing_altitude` (for example, above the atmosphere) and is
    within `max_range` (see `tatc.analysis.collect_space_observations`),
    each pair of satellites once (a crosslink carries data either way).

    Crosslinks may be limited to pairs of satellites in the same orbit plane
    (`"intra-plane"`, as of the neighbors in a ring of a plane) or in
    different planes (`"inter-plane"`): two satellites share a plane if
    their orbit normals (the directions of their angular momentum in an
    inertial frame) at `start` differ by at most `plane_tolerance`.

    Args:
        satellites (Satellite | list[Satellite]): The satellites, with
            distinct names.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        links (str): The pairs of satellites linked: `"all"` (default),
            `"intra-plane"`, or `"inter-plane"`.
        min_grazing_altitude (float | None): The minimum altitude (meters)
            of a line of sight above the WGS 84 ellipsoid, or None to ignore
            Earth occlusion.
        max_range (float | None): The maximum range (meters) of a
            crosslink, if any.
        min_duration (datetime.timedelta): The shortest crosslink guaranteed
            to be detected (see `collect_space_observations`).
        plane_tolerance (float): The largest angle (degrees) between the
            orbit normals of satellites of one plane.

    Returns:
        geopandas.GeoDataFrame: The crosslinks, each naming its two
            satellites (`satellite` and `crosslink_satellite`), with the
            geometry of the lines of sight at its start and end (see
            `collect_space_observations`), sorted by start time.

    Raises:
        ValueError: if `links` is not one of the above, the tolerance is
            negative, or satellites share a name.
    """
    satellites = check_satellites(satellites)
    check_time_window(start, end)
    if links not in ("all", "intra-plane", "inter-plane"):
        raise ValueError(
            f"links must be 'all', 'intra-plane', or 'inter-plane', not {links!r}"
        )
    if plane_tolerance < 0:
        raise ValueError(f"plane_tolerance ({plane_tolerance}) must not be negative")
    names = [satellite.name for satellite in satellites]
    if len(set(names)) < len(names):
        raise ValueError("the satellites must have distinct names")
    sight = collect_space_observations(
        satellites,
        start,
        end,
        min_range=None,
        max_range=max_range,
        min_grazing_altitude=min_grazing_altitude,
        min_duration=min_duration,
        directed=False,
    )
    if links != "all" and not sight.empty:
        normals = dict(zip(names, _get_orbit_normals(satellites, start)))
        cosine = np.einsum(
            "ij,ij->i",
            np.array([normals[name] for name in sight["from_satellite"]]),
            np.array([normals[name] for name in sight["to_satellite"]]),
        )
        same = cosine >= np.cos(np.radians(plane_tolerance))
        sight = sight[same if links == "intra-plane" else ~same]
    if sight.empty:
        return get_empty_crosslinks_frame()
    crosslinks = gpd.GeoDataFrame(
        {
            "satellite": sight["from_satellite"].to_numpy(),
            "crosslink_satellite": sight["to_satellite"].to_numpy(),
            "geometry": sight.geometry.to_numpy(),
            "start": sight["start"].dt.as_unit("ns").to_numpy(),
            "end": sight["end"].dt.as_unit("ns").to_numpy(),
        },
        geometry="geometry",
        crs="EPSG:4326",
    )
    crosslinks.insert(
        crosslinks.columns.get_loc("end"),
        "epoch",
        crosslinks["start"] + (crosslinks["end"] - crosslinks["start"]) / 2,
    )
    for column in ["start", "epoch", "end"]:
        crosslinks[column] = crosslinks[column].dt.as_unit("ns")
    return crosslinks.sort_values("start", kind="stable").reset_index(drop=True)


Windows = dict[Any, list[tuple[Any, list[int], list[int]]]]
"""The crosslink windows of each satellite: the other satellite, and the
starts and ends (nanoseconds) of their crosslinks, in order."""


def as_nanoseconds(values: pd.Series) -> np.ndarray:
    """Gets times as nanoseconds since the Unix epoch (naive times as UTC)."""
    return pd.DatetimeIndex(pd.to_datetime(values, utc=True)).as_unit("ns").asi8


def get_crosslink_windows(crosslinks: pd.DataFrame, duration: timedelta) -> Windows:
    """
    Gets the windows of crosslinks (see `collect_crosslinks`) long enough
    to establish a link and transfer data (`duration`), from each satellite
    to each other (as a crosslink carries data either way).
    """
    missing = [
        column
        for column in ["satellite", "crosslink_satellite", "start", "end"]
        if column not in crosslinks.columns
    ]
    if missing:
        raise ValueError(f"the crosslinks have no columns {missing}")
    starts = as_nanoseconds(crosslinks["start"])
    ends = as_nanoseconds(crosslinks["end"])
    pairs: dict[tuple, list[tuple[int, int]]] = {}
    for u, v, left, right in zip(
        crosslinks["satellite"], crosslinks["crosslink_satellite"], starts, ends
    ):
        if right - left >= pd.Timedelta(duration).value and u != v:
            pairs.setdefault((u, v), []).append((left, right))
            pairs.setdefault((v, u), []).append((left, right))
    windows: Windows = {}
    for (u, v), periods in pairs.items():
        # (overlapping windows of a pair merged, so that their ends are in order)
        merged: list[list[int]] = []
        for left, right in sorted(periods):
            if merged and left <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], right)
            else:
                merged.append([left, right])
        windows.setdefault(u, []).append(
            (v, [left for left, _ in merged], [right for _, right in merged])
        )
    return windows


def route_data(
    windows: Windows, source: Any, ready: int, *, duration: int, buffer: int
) -> dict[Any, list[tuple[int, int]]]:
    """
    Routes data through crosslinks from a satellite where it is ready
    (nanoseconds): the times that each satellite reached has the data ready
    to send, receiving it over a crosslink that lasts the whole `duration`
    and buffering it for `buffer` (see `compute_latencies`), with the
    crosslinks that carry it there. A satellite may hold data until a
    crosslink is available, so the earliest arrival at each satellite by at
    most each number of crosslinks is found in rounds of one more crosslink
    (on a time-dependent network whose links are first in, first out).

    Returns:
        dict: the routes to each satellite reached (and to the source, by no
            crosslinks): the time it has the data ready and the number of
            crosslinks that carry the data there, the earliest by at most
            each number of crosslinks, so each route is earlier than those
            of fewer crosslinks (any of which may still downlink the data as
            early, by fewer crosslinks).
    """
    best = {source: ready}
    routes = {source: [(ready, 0)]}
    # the satellites whose earliest arrival improved in the last round
    frontier = {source: ready}
    hops = 0
    while frontier:
        hops += 1
        improved: dict[Any, int] = {}
        for satellite, time in frontier.items():
            for other, starts, ends in windows.get(satellite, ()):
                # the first crosslink that lasts the whole duration from when
                # the data is ready (or from its start, if later)
                k = bisect.bisect_left(ends, time + duration)
                if k == len(ends):
                    continue
                arrival = max(time, starts[k]) + duration + buffer
                if other in best and arrival >= best[other]:
                    continue
                if other not in improved or arrival < improved[other]:
                    improved[other] = arrival
        for other, arrival in improved.items():
            best[other] = arrival
            routes.setdefault(other, []).append((arrival, hops))
        frontier = improved
    return routes
