"""
The downlinks of the data of observations (see
`tatc.analysis.compute_latencies`): by each observation's own satellite,
through the contacts of its endpoints (ground stations and relays), or by
any satellite that crosslinks route its data to.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable
from datetime import timedelta

import numpy as np
import pandas as pd

from .._frames import OBJECT, WINDOW, build_empty_frame
from ._routes import (
    Windows,
    as_nanoseconds,
    get_crosslink_windows,
    merge_intervals,
    route_data,
)
from ._during_contact import (
    DuringContact,
    DuringContactOptions,
    _get_during_contact,
    _get_routed_options,
)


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
    platforms, or without an end): the earliest through any endpoint (a ground station, or a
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
    # (an observation without an end is not downlinked)
    obs = obs[obs["end"].notna()].sort_values(by="end").reset_index(drop=True)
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
    found = found.set_axis(obs["_row"]).reindex(range(len(observations)))
    return pd.DataFrame(
        {column: found[column].array for column in [*named, "downlinked"]},
        index=observations.index,
    )


def _check_durations(**durations: timedelta) -> None:
    """Checks that durations (by their arguments' names) are not negative."""
    for name, value in durations.items():
        if value < timedelta(0):
            raise ValueError(f"{name} ({value}) must not be negative")


def _downlink_data(
    observations: pd.DataFrame,
    downlinks: pd.DataFrame,
    during_contact: DuringContactOptions,
    crosslinks: pd.DataFrame | None = None,
    *,
    crosslink_time: timedelta = timedelta(0),
    buffer_time: timedelta = timedelta(0),
) -> pd.DataFrame:
    """
    Finds the downlink of the data of each observation (see
    `compute_latencies`), each with its time (`epoch`) and `end` when its
    data is ready: by its own satellite (see `_find_downlinks`), or with
    `crosslinks`, by any satellite they route the data to (see
    `_find_routed_downlinks`).
    """
    if len(downlinks) == 0 and "satellite" not in downlinks.columns:
        # (which may have no columns)
        downlinks = build_empty_frame(
            {
                "ground_station": OBJECT,
                "geometry": OBJECT,
                "satellite": OBJECT,
                **WINDOW,
            }
        )
    if crosslinks is None:
        return _find_downlinks(
            observations, downlinks, _get_during_contact(observations, during_contact)
        )
    return _find_routed_downlinks(
        observations,
        downlinks,
        during_contact,
        get_crosslink_windows(crosslinks, crosslink_time),
        duration=pd.Timedelta(crosslink_time).value,
        buffer=pd.Timedelta(buffer_time).value,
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
    crosslinks that carried the data to it (`hops`, the fewest of the
    earliest downlinks).
    """
    satellites = (
        observations["satellite"].to_numpy(dtype=object)
        if "satellite" in observations.columns
        else np.full(len(observations), None, dtype=object)
    )
    # each observation downlinked by its own satellite (whose option a
    # mapping need not give if it has no downlinks, and only routes its data)
    found = _find_downlinks(
        observations,
        downlinks,
        _get_routed_options(observations, during_contact, downlinks),
    ).reset_index(drop=True)
    found["downlink_satellite"] = pd.Series(satellites, dtype=object)
    found["hops"] = 0
    # the data of each satellite at each time it is ready, routed once for
    # the observations that share them (such as of several targets at once)
    sources = np.array([windows.index.get(name, -1) for name in satellites])
    sources[pd.isna(observations["end"]).to_numpy()] = -1
    position = np.flatnonzero(sources >= 0)
    if len(position) > 0:
        ends = as_nanoseconds(observations["end"])[position]
        keys, inverse = np.unique(
            np.column_stack([sources[position], ends]), axis=0, return_inverse=True
        )
        inverse = np.reshape(inverse, -1)
        # routes that reach a satellite no sooner than every observation of a
        # key is downlinked by its own cannot deliver its data sooner
        never = np.iinfo(np.int64).max
        own = as_nanoseconds(found["downlinked"].iloc[position])
        own[pd.isna(found["downlinked"].iloc[position]).to_numpy()] = never
        deadline = np.full(len(keys), np.iinfo(np.int64).min, dtype=np.int64)
        np.maximum.at(deadline, inverse, own)
        origin, holder, times, hops = route_data(
            windows,
            keys[:, 0],
            keys[:, 1],
            duration=duration,
            buffer=buffer,
            deadline=deadline,
        )
        routed = _find_hop_downlinks(
            windows, downlinks, during_contact, (origin, holder, times, hops), deadline
        )
        # the earliest downlink of the data of each key (with the fewest
        # crosslinks), and of each observation, if earlier than its own
        routed = (
            routed.dropna(subset=["downlinked"])
            .sort_values(["_key", "downlinked", "hops", "_route"])
            .drop_duplicates("_key")
            .set_index("_key")
            .reindex(inverse)
        )
        own = found["downlinked"].iloc[position].to_numpy()
        candidate = routed["downlinked"].to_numpy()
        earlier = pd.notna(candidate) & (pd.isna(own) | (candidate < own))
        rows_earlier = position[earlier]
        for column in found.columns:
            found.loc[rows_earlier, column] = routed[column].to_numpy()[earlier]
    missing = found["downlinked"].isna()
    found["downlink_satellite"] = found["downlink_satellite"].astype(object)
    found.loc[missing, "downlink_satellite"] = None
    found["hops"] = found["hops"].astype("Int64").mask(missing)
    found.index = observations.index
    return found


def _get_contact_bounds(
    names: np.ndarray, downlinks: pd.DataFrame
) -> Callable[[np.ndarray, np.ndarray], np.ndarray]:
    """
    Gets a function of satellites (indices of `names`) and times
    (nanoseconds) when they have data that bounds when they could downlink
    it: the time, if a downlink contact of the satellite is in progress, or
    else the start of its next one (the largest time if none), as no rule
    of `during_contact` downlinks data sooner.
    """
    never = np.iinfo(np.int64).max
    # the contacts of each satellite, in order of start
    codes = pd.Index(names).get_indexer(downlinks["satellite"].to_numpy(dtype=object))
    starts = as_nanoseconds(downlinks["start"])
    ends = as_nanoseconds(downlinks["end"])
    order = np.lexsort((starts, codes))
    order = order[codes[order] >= 0]
    bounds = np.searchsorted(codes[order], np.arange(len(names) + 1))
    intervals = [
        merge_intervals(starts[order[a:b]], ends[order[a:b]])
        for a, b in zip(bounds[:-1], bounds[1:])
    ]

    def soonest(holders: np.ndarray, times: np.ndarray) -> np.ndarray:
        bound = np.full(len(times), never, dtype=np.int64)
        for index in np.unique(holders):
            rows = np.flatnonzero(holders == index)
            left, right = intervals[index]
            k = np.searchsorted(right, times[rows], side="left")
            within = k < len(right)
            bound[rows[within]] = np.maximum(times[rows[within]], left[k[within]])
        return bound

    return soonest


def _find_hop_downlinks(
    windows: Windows,
    downlinks: pd.DataFrame,
    during_contact: DuringContactOptions,
    routes: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    deadline: np.ndarray,
) -> pd.DataFrame:
    """
    Finds the downlinks of the routes of the data of keys (see
    `route_data`) by the satellites they reach (see `_find_downlinks`),
    with the `downlink_satellite`, `hops`, `_key`, and `_route` (its
    position) of each, by their numbers of crosslinks in turn: a route is
    skipped if its satellite could not downlink the data before the
    earliest downlink of the data found (by its own satellite, the
    `deadline`, or by a route of fewer crosslinks), as a satellite
    downlinks data no sooner than it has it and a contact of the satellite
    is in progress or starts (see `_get_contact_bounds`).
    """
    origin, holder, times, hops = routes
    names = np.array(list(windows.index), dtype=object)
    soonest = _get_contact_bounds(names, downlinks)
    best = np.array(deadline, dtype=np.int64)
    pieces = []
    for count in np.unique(hops):
        chosen = np.flatnonzero(hops == count)
        chosen = chosen[soonest(holder[chosen], times[chosen]) < best[origin[chosen]]]
        found = _find_route_downlinks(names, downlinks, during_contact, routes, chosen)
        np.minimum.at(best, origin[chosen], _as_downlink_times(found))
        pieces.append(found)
    if not pieces:
        return _find_route_downlinks(
            names, downlinks, during_contact, routes, np.zeros(0, dtype=np.int64)
        )
    return pd.concat(pieces, ignore_index=True)


def _as_downlink_times(found: pd.DataFrame) -> np.ndarray:
    """Gets the times downlinked (nanoseconds, the largest time if none)."""
    times = as_nanoseconds(found["downlinked"])
    times[pd.isna(found["downlinked"]).to_numpy()] = np.iinfo(np.int64).max
    return times


def _find_route_downlinks(
    names: np.ndarray,
    downlinks: pd.DataFrame,
    during_contact: DuringContactOptions,
    routes: tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray],
    chosen: np.ndarray,
) -> pd.DataFrame:
    """
    Finds the downlinks of routes (by position) by the satellites they reach
    (see `_find_hop_downlinks`).
    """
    origin, holder, times, hops = routes
    arrival = pd.to_datetime(times[chosen], utc=True)
    rows = pd.DataFrame(
        {"satellite": names[holder[chosen]], "epoch": arrival, "end": arrival}
    )
    found = _find_downlinks(
        rows, downlinks, _get_routed_options(rows, during_contact, downlinks)
    )
    return found.assign(
        downlink_satellite=rows["satellite"].to_numpy(),
        hops=hops[chosen],
        _key=origin[chosen],
        _route=chosen,
    )
