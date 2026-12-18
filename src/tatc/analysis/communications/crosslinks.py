"""
Crosslinks (inter-satellite links) of satellites, and the routing of data
through them (see `tatc.analysis.compute_latencies`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import itertools
from datetime import datetime, timedelta
from typing import Any, Literal, NamedTuple

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import pandas as pd

from ...schemas import Satellite
from ..._core.time import check_time_window, to_time_from_offsets
from .._frames import get_empty_crosslinks_frame
from .._inputs import check_satellites
from ..space_sampling import _collect_pair_observations
from .broadband import _check_links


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
        geopandas.GeoDataFrame: The crosslinks, each naming its two
            satellites (`satellite` and `crosslink_satellite`), with the
            geometry of the lines of sight at its start and end (see
            `collect_space_observations`), sorted by start time.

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
            for u, v in np.sort(_check_links(pairs, len(satellites)), axis=1)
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


_ROUTED_CELLS = 1 << 22
"""The most arrival times of data at satellites routed at once (see
`_route_data`), which bounds the memory of routing."""


class _Windows(NamedTuple):
    """
    The crosslink windows of satellites (see `_get_crosslink_windows`): the
    index of each satellite (by name), and the windows of each link from a
    satellite to another (by index): their starts and ends (nanoseconds),
    in order.
    """

    index: dict[Any, int]
    links: list[tuple[int, int, np.ndarray, np.ndarray]]


def _as_nanoseconds(values: pd.Series) -> np.ndarray:
    """Gets times as nanoseconds since the Unix epoch (naive times as UTC)."""
    return pd.DatetimeIndex(pd.to_datetime(values, utc=True)).as_unit("ns").asi8


def _merge_intervals(
    starts: np.ndarray, ends: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Merges overlapping intervals (in order of start) into intervals that do
    not overlap, whose ends are then in order too.
    """
    if len(starts) == 0:
        return starts, ends
    reached = np.maximum.accumulate(ends)
    new = np.concatenate([[True], starts[1:] > reached[:-1]])
    return starts[new], np.maximum.reduceat(ends, np.flatnonzero(new))


def _get_crosslink_windows(crosslinks: pd.DataFrame, duration: timedelta) -> _Windows:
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
    names = np.concatenate(
        [
            crosslinks["satellite"].to_numpy(dtype=object),
            crosslinks["crosslink_satellite"].to_numpy(dtype=object),
        ]
    )
    codes, unique = pd.factorize(names)
    index = {name: i for i, name in enumerate(unique)}
    count = len(crosslinks)
    starts = _as_nanoseconds(crosslinks["start"])
    ends = _as_nanoseconds(crosslinks["end"])
    keep = (codes[:count] != codes[count:]) & (codes[:count] >= 0)
    keep &= codes[count:] >= 0
    # each window in both directions, in order of link and start
    from_code = np.concatenate([codes[:count][keep], codes[count:][keep]])
    to_code = np.concatenate([codes[count:][keep], codes[:count][keep]])
    starts = np.tile(starts[keep], 2)
    ends = np.tile(ends[keep], 2)
    minimum = pd.Timedelta(duration).value
    order = np.lexsort((ends, starts, to_code, from_code))
    from_code, to_code = from_code[order], to_code[order]
    starts, ends = starts[order], ends[order]
    links = []
    breaks = np.flatnonzero((np.diff(from_code) != 0) | (np.diff(to_code) != 0)) + 1
    for first, last in zip(
        np.concatenate([[0], breaks]), np.concatenate([breaks, [len(order)]])
    ):
        if first == last:
            continue
        # overlapping windows of a link merged, then those too short dropped
        left, right = _merge_intervals(starts[first:last], ends[first:last])
        long = right - left >= minimum
        if long.any():
            links.append(
                (int(from_code[first]), int(to_code[first]), left[long], right[long])
            )
    return _Windows(index, links)


def _route_data(
    windows: _Windows,
    sources: np.ndarray,
    ready: np.ndarray,
    *,
    duration: int,
    buffer: int,
    deadline: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Routes data through crosslinks from the satellites where it is ready
    (indices of `windows`, or -1 for none, and nanoseconds): the times that
    each satellite reached has the data ready to send, receiving it over a
    crosslink that lasts the whole `duration` and buffering it for `buffer`
    (see `compute_latencies`), with the crosslinks that carry it there. A
    satellite may hold data until a crosslink is available, so the earliest
    arrival at each satellite by at most each number of crosslinks is found
    in rounds of one more crosslink (on a time-dependent network whose links
    are first in, first out), for the data together (in chunks, to bound
    the memory of large constellations). With a `deadline` of each data
    (nanoseconds), such as when its own satellite downlinks it, routes that
    reach a satellite no sooner are dropped (and not followed further), as
    they could not deliver the data sooner.

    Returns:
        tuple: the routes of the data over crosslinks (not those of no
            crosslinks, at its source): the data (its position), the
            satellite reached (index), the time it has the data ready, and
            the number of crosslinks that carry the data there. Each is the
            earliest by at most its number of crosslinks, so earlier than
            those to the satellite by fewer crosslinks (any of which may
            still downlink the data as early, by fewer crosslinks).
    """
    sources = np.asarray(sources, dtype=np.int64)
    ready = np.asarray(ready, dtype=np.int64)
    never = np.iinfo(np.int64).max
    deadline = (
        np.full(len(sources), never, dtype=np.int64)
        if deadline is None
        else np.asarray(deadline, dtype=np.int64)
    )
    data = np.flatnonzero(sources >= 0)
    # the data routed in chunks, each of at most _ROUTED_CELLS arrival times
    # (of the data and satellites), as the data is routed independently
    size = max(1, _ROUTED_CELLS // max(1, len(windows.index)))
    routes = [
        _route_chunk(
            windows,
            chunk,
            sources[chunk],
            ready[chunk],
            deadline[chunk],
            duration=duration,
            buffer=buffer,
        )
        for chunk in np.array_split(data, -(-len(data) // size) or 1)
        if len(chunk) > 0
    ]
    if not routes:
        return tuple(np.zeros(0, dtype=np.int64) for _ in range(4))
    return tuple(np.concatenate(parts) for parts in zip(*routes))


def _route_chunk(
    windows: _Windows,
    data: np.ndarray,
    sources: np.ndarray,
    ready: np.ndarray,
    deadline: np.ndarray,
    *,
    duration: int,
    buffer: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Routes data (its positions, the satellites where it is ready, the
    times, and the deadlines) through crosslinks (see `_route_data`).
    """
    never = np.iinfo(np.int64).max
    best = np.full((len(data), len(windows.index)), never, dtype=np.int64)
    best[np.arange(len(data)), sources] = ready
    # the data whose earliest arrival at each satellite improved last round
    improved = best < never
    routes: list[tuple[np.ndarray, ...]] = [
        tuple(np.zeros(0, dtype=np.int64) for _ in range(4))
    ]
    hops = 0
    while improved.any():
        hops += 1
        arrival = np.full_like(best, never)
        for u, v, starts, ends in windows.links:
            rows = np.flatnonzero(improved[:, u])
            if len(rows) == 0:
                continue
            time = best[rows, u]
            # the first crosslink that lasts the whole duration from when
            # the data is ready (or from its start, if later)
            k = np.searchsorted(ends, time + duration, side="left")
            sent = k < len(ends)
            rows, time, k = rows[sent], time[sent], k[sent]
            arrival[rows, v] = np.minimum(
                arrival[rows, v], np.maximum(time, starts[k]) + duration + buffer
            )
        # (no sooner than the deadline: dropped)
        arrival[arrival >= deadline[:, np.newaxis]] = never
        improved = arrival < best
        best = np.where(improved, arrival, best)
        row, satellite = np.nonzero(improved)
        routes.append(
            (data[row], satellite, best[row, satellite], np.full(len(row), hops))
        )
    return tuple(np.concatenate(parts) for parts in zip(*routes))
