"""
Internal helpers of tables of contacts: their times and values, and the
cliques of contacts in progress together, shared by the scheduling of contacts
and the selection of ground stations (see
`tatc.tradespace.select_ground_stations`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def get_contact_times(contacts: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Gets the start and end of each contact (nanoseconds, UTC)."""
    starts = pd.to_datetime(contacts["start"], utc=True).dt.as_unit("ns")
    ends = pd.to_datetime(contacts["end"], utc=True).dt.as_unit("ns")
    return starts.to_numpy(dtype="int64"), ends.to_numpy(dtype="int64")


def get_contact_values(contacts: pd.DataFrame, value: str | None) -> np.ndarray:
    """Gets the value of each contact (its minutes, or a column)."""
    if value is None:
        starts, ends = get_contact_times(contacts)
        return (ends - starts) / 60e9
    if value not in contacts.columns:
        raise ValueError(f"the contacts have no column {value!r}")
    values = contacts[value].to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError(f"the values of {value!r} must be finite")
    return values


def get_cliques(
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
