"""
The links between satellites that carry data: checks of the pairs of
satellites linked, the windows of crosslinks (see `collect_crosslinks`), and
the routing of data through them (see `tatc.analysis.compute_latencies`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta
from typing import Any, NamedTuple

import numpy as np
import numpy.typing as npt
import pandas as pd


def check_links(links: npt.ArrayLike | None, count: int) -> npt.NDArray[np.int64]:
    """Links as distinct pairs of distinct satellites' indices, of shape (links, 2)."""
    if links is None:
        return np.zeros((0, 2), dtype=np.int64)
    links = np.asarray(links)
    if links.size == 0:
        return np.zeros((0, 2), dtype=np.int64)
    if links.ndim != 2 or links.shape[1] != 2:
        raise ValueError("links must have the shape (links, 2)")
    if not np.issubdtype(links.dtype, np.integer):
        raise ValueError("links must be indices of satellites")
    if links.min() < 0 or links.max() >= count:
        raise ValueError(f"links must be indices of the {count} satellites")
    if np.any(links[:, 0] == links[:, 1]):
        raise ValueError("a link must join two different satellites")
    if len(np.unique(np.sort(links, axis=1), axis=0)) < len(links):
        raise ValueError("each link must be given once (in either order)")
    return links.astype(np.int64)


_ROUTED_CELLS = 1 << 22
"""The most arrival times of data at satellites routed at once (see
`route_data`), which bounds the memory of routing."""


class Windows(NamedTuple):
    """
    The crosslink windows of satellites (see `get_crosslink_windows`): the
    index of each satellite (by name), and the windows of each link from a
    satellite to another (by index): their starts and ends (nanoseconds),
    in order.
    """

    index: dict[Any, int]
    links: list[tuple[int, int, np.ndarray, np.ndarray]]


def as_nanoseconds(values: pd.Series) -> np.ndarray:
    """Gets times as nanoseconds since the Unix epoch (naive times as UTC)."""
    return pd.DatetimeIndex(pd.to_datetime(values, utc=True)).as_unit("ns").asi8


def merge_intervals(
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
    names = np.concatenate(
        [
            crosslinks["satellite"].to_numpy(dtype=object),
            crosslinks["crosslink_satellite"].to_numpy(dtype=object),
        ]
    )
    codes, unique = pd.factorize(names)
    index = {name: i for i, name in enumerate(unique)}
    count = len(crosslinks)
    starts = as_nanoseconds(crosslinks["start"])
    ends = as_nanoseconds(crosslinks["end"])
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
        left, right = merge_intervals(starts[first:last], ends[first:last])
        long = right - left >= minimum
        if long.any():
            links.append(
                (int(from_code[first]), int(to_code[first]), left[long], right[long])
            )
    return Windows(index, links)


def route_data(
    windows: Windows,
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
    windows: Windows,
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
    times, and the deadlines) through crosslinks (see `route_data`).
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
