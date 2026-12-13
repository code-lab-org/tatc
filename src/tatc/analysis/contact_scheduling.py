"""
Methods to schedule the contacts of satellites with ground stations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from datetime import timedelta
from typing import Any
import warnings

import numpy as np
import pandas as pd


def _get_times(contacts: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Gets the start and end of each contact (nanoseconds, UTC)."""
    starts = pd.to_datetime(contacts["start"], utc=True).dt.as_unit("ns")
    ends = pd.to_datetime(contacts["end"], utc=True).dt.as_unit("ns")
    return starts.to_numpy(dtype="int64"), ends.to_numpy(dtype="int64")


def _get_values(contacts: pd.DataFrame, value: str | None) -> np.ndarray:
    """Gets the value of each contact (its minutes, or a column)."""
    if value is None:
        starts, ends = _get_times(contacts)
        return (ends - starts) / 60e9
    if value not in contacts.columns:
        raise ValueError(f"the contacts have no column {value!r}")
    values = contacts[value].to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError(f"the values of {value!r} must be finite")
    return values


def _get_antennas(
    contacts: pd.DataFrame, antennas: int | Mapping[str, int] | None, station: str
) -> dict[Any, int]:
    """Gets the antennas of each station with contacts (without those of
    stations with antennas for any number of contacts)."""
    if antennas is None:
        return {}
    if station not in contacts.columns:
        raise ValueError(f"the contacts have no column {station!r}")
    names = contacts[station].unique()
    if isinstance(antennas, Mapping):
        limits = {name: antennas[name] for name in names if name in antennas}
    else:
        limits = {name: antennas for name in names}
    if any(int(count) != count or count < 0 for count in limits.values()):
        raise ValueError("the antennas of a station must be a non-negative integer")
    return {name: int(count) for name, count in limits.items()}


def _get_cliques(
    starts: np.ndarray, ends: np.ndarray, members: np.ndarray
) -> list[np.ndarray]:
    """
    Gets the maximal cliques of the intervals `[start, end)` of the members
    (indices of contacts) of a group: the intervals in progress at a start,
    before the earliest of their ends, so that a group may have at most its
    capacity of these at once. An interval without duration is in progress
    at its start (with those that began before it and have not ended): it
    precedes intervals of the same start (by end), whatever the order of
    the members.
    """
    order = np.lexsort((ends[members], starts[members]))
    members = members[order]
    group_starts, group_ends = starts[members], ends[members]
    cliques = []
    for index, time in enumerate(group_starts):
        progressing = group_ends[: index + 1] > time
        progressing[index] = True  # (also without duration)
        active = members[: index + 1][progressing]
        following = group_starts[index + 1] if index + 1 < len(members) else None
        # (maximal, if a member ends before the next starts)
        if len(active) and (following is None or following >= ends[active].min()):
            cliques.append(active)
    return cliques


def _schedule_satellite(
    starts: np.ndarray, ends: np.ndarray, values: np.ndarray
) -> np.ndarray:
    """
    Gets the contacts of a satellite of the most value that do not overlap
    (weighted interval scheduling, by dynamic programming): the indices of
    the contacts chosen, of those given (without those of no value).
    """
    order = np.argsort(ends, kind="stable")
    starts, ends, values = starts[order], ends[order], values[order]
    # the contacts (in order) that end before each starts
    before = np.minimum(
        np.searchsorted(ends, starts, side="right"), np.arange(len(order))
    )
    best = np.zeros(len(order) + 1)
    for index in range(len(order)):
        best[index + 1] = max(best[index], best[before[index]] + values[index])
    chosen = []
    index = len(order)
    while index > 0:
        if best[index] > best[index - 1]:
            chosen.append(order[index - 1])
            index = before[index - 1]
        else:
            index -= 1
    return np.array(chosen[::-1], dtype=int)


def _schedule_program(  # pylint: disable=too-many-locals
    rows: list[tuple[np.ndarray, int]],
    values: np.ndarray,
    time_limit: float | None,
) -> np.ndarray:
    """
    Gets the contacts of the most value with at most a capacity of each
    clique of contacts (an integer program, solved with HiGHS through
    `scipy.optimize.milp`): whether each contact is chosen.
    """
    # pylint: disable-next=import-outside-toplevel
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csr_array  # pylint: disable=import-outside-toplevel

    columns = np.concatenate([members for members, _ in rows])
    pointers = np.cumsum([0] + [len(members) for members, _ in rows])
    matrix = csr_array(
        (np.ones(len(columns)), columns, pointers), shape=(len(rows), len(values))
    )
    capacities = np.array([capacity for _, capacity in rows], dtype=float)
    scale = np.abs(values).max() or 1.0
    options = {} if time_limit is None else {"time_limit": time_limit}
    result = milp(
        -values / scale,
        constraints=LinearConstraint(matrix, -np.inf, capacities),
        integrality=np.ones(len(values)),
        bounds=Bounds(0, 1),
        options=options,
    )
    if result.x is None:
        raise RuntimeError(f"no schedule was found: {result.message}")
    if result.status != 0:
        warnings.warn(
            f"the schedule may not be optimal: {result.message}", stacklevel=3
        )
    return result.x > 0.5


def schedule_contacts(  # pylint: disable=too-many-arguments,too-many-locals
    contacts: pd.DataFrame,
    antennas: int | Mapping[str, int] | None = None,
    *,
    value: str | None = None,
    turnaround: timedelta = timedelta(0),
    satellite: str = "satellite",
    station: str = "ground_station",
    time_limit: float | None = None,
) -> pd.DataFrame:
    """
    Schedules the contacts of satellites with stations (such as of
    `collect_downlinks`, or of `collect_relay_contacts` with
    `station="relay"`) for the most minutes of contact, or the most value
    (such as data): a satellite is in contact with one station at a time,
    and a station with as many satellites at a time as it has antennas, if
    limited. A contact that is scheduled is used for its whole duration.
    The schedule's data and gaps are those of the contacts a network can
    use, unlike those of every contact (see `summarize_contacts` and
    `collect_contact_gaps`, which summarize a schedule as well).

    Without limits of antennas, each satellite's schedule is found exactly by
    dynamic programming (weighted interval scheduling). With limits, the
    schedule of every satellite is an integer program solved exactly (to
    HiGHS's tolerances) with `scipy.optimize.milp`, unless the antennas of
    each station are enough for its contacts at every time, in which case
    they do not limit the schedule.

    Args:
        contacts (pandas.DataFrame): The contacts: the `start` and `end` of
            each, its satellite, and (with antennas) its station.
        antennas (int | Mapping[str, int] | None): The antennas of every
            station, or of each station by name (others without limits), or
            `None` for stations without limits.
        value (str | None): The column of the value of each contact (such as
            its data), or `None` for its minutes. Contacts without value
            (zero or negative) are not scheduled.
        turnaround (datetime.timedelta): The least time between the
            contacts of a satellite, and between those of an antenna (such
            as to slew it).
        satellite (str): The column of the satellite of each contact.
        station (str): The column of the station of each contact.
        time_limit (float | None): The limit of the time to solve the
            integer program (seconds), or `None` without limit. A schedule
            found by the limit is returned with a warning.

    Returns:
        pandas.DataFrame: the contacts scheduled (rows of `contacts`, with
            their index), sorted by start

    Raises:
        ValueError: if the contacts lack a column, a contact ends before it
            starts, or a station's antennas or the turnaround are negative.
        RuntimeError: if the integer program finds no schedule (such as by
            its time limit).
    """
    if satellite not in contacts.columns:
        raise ValueError(f"the contacts have no column {satellite!r}")
    if turnaround < timedelta(0):
        raise ValueError("the turnaround must not be negative")
    starts, ends = _get_times(contacts)
    if (ends < starts).any():
        raise ValueError("a contact ends before it starts")
    values = _get_values(contacts, value)
    limits = _get_antennas(contacts, antennas, station)
    # (the contacts block a satellite or an antenna until their turnaround)
    ends = ends + pd.Timedelta(turnaround).value
    useful = np.flatnonzero(values > 0)
    satellites = contacts[satellite].to_numpy()[useful]
    groups = [useful[satellites == name] for name in pd.unique(satellites)]
    rows = []
    if limits:
        names = contacts[station].to_numpy()[useful]
        for name, capacity in limits.items():
            for clique in _get_cliques(starts, ends, useful[names == name]):
                if len(clique) > capacity:
                    rows.append((clique, capacity))
    if rows:
        for members in groups:
            rows.extend(
                (clique, 1)
                for clique in _get_cliques(starts, ends, members)
                if len(clique) > 1
            )
        chosen = np.zeros(len(contacts), dtype=bool)
        chosen[useful] = _schedule_program(
            [(np.searchsorted(useful, members), cap) for members, cap in rows],
            values[useful],
            time_limit,
        )
        selected = np.flatnonzero(chosen)
    else:
        selected = np.concatenate(
            [np.array([], dtype=int)]
            + [
                members[
                    _schedule_satellite(starts[members], ends[members], values[members])
                ]
                for members in groups
            ]
        )
    selected = np.sort(selected)
    return contacts.iloc[selected[np.argsort(starts[selected], kind="stable")]]
