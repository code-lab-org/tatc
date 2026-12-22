"""
Crosslinks (inter-satellite links) of satellites, through which data
may be routed (see `tatc.analysis.compute_latencies`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import itertools
from datetime import datetime, timedelta
from typing import Literal

import geopandas as gpd
import numpy as np
import numpy.typing as npt

from ...schemas import Satellite
from ..._core.time import check_time_window, to_time_from_offsets
from .._frames import get_empty_crosslinks_frame
from .._inputs import check_satellites
from ..space_sampling import _collect_pair_observations
from ._routes import check_links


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
    pairs: npt.ArrayLike | None = None,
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
    inertial frame) at `start` differ by at most `plane_tolerance`. They
    may also be limited to given `pairs` of satellites, such as the links of
    a Walker constellation's grid, each satellite to its neighbors in its
    plane and in the next one (see `tatc.analysis.get_grid_links`)::

        members = constellation.generate_members()
        crosslinks = collect_crosslinks(
            members, start, end, pairs=get_grid_links(constellation)
        )

    Args:
        satellites (Satellite | list[Satellite]): The satellites, with
            distinct names.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        links (str): The pairs of satellites linked: `"all"` (default),
            `"intra-plane"`, or `"inter-plane"`.
        pairs (numpy.typing.ArrayLike | None): The pairs of satellites that
            may link (indices of the satellites, each pair once in either
            order, of shape (pairs, 2)), or `None` for every pair.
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
        geopandas.GeoDataFrame: A row for each crosslink, sorted by start
        time, with columns:

        - `satellite` and `crosslink_satellite`: the names of its two
          satellites
        - `geometry`: the lines of sight at its start and end (see
          `collect_space_observations`)
        - `start` and `end`: when it starts and ends (UTC)
        - `epoch`: its midpoint

    Raises:
        ValueError: if `links` is not one of the above, the tolerance is
            negative, satellites share a name, or the pairs are not distinct
            pairs of distinct satellites.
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
    # each pair once (of the planes linked), from the satellite given first
    pairs = (
        list(itertools.combinations(range(len(satellites)), 2))
        if pairs is None
        else sorted(
            (int(u), int(v))
            for u, v in np.sort(check_links(pairs, len(satellites)), axis=1)
        )
    )
    if links != "all" and pairs:
        normals = _get_orbit_normals(satellites, start)
        same = np.array([normals[u] @ normals[v] for u, v in pairs]) >= np.cos(
            np.radians(plane_tolerance)
        )
        pairs = [
            pair
            for pair, shared in zip(pairs, same)
            if shared == (links == "intra-plane")
        ]
    sight = _collect_pair_observations(
        satellites,
        pairs,
        start,
        end,
        min_range=None,
        max_range=max_range,
        min_grazing_altitude=min_grazing_altitude,
        min_duration=min_duration,
        closest=False,
    )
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
