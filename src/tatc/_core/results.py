"""
Conventions of the results of analyses: the columns that give the times of
observations, and their local (mean solar) times of day.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

TIME_COLUMNS = ("epoch", "time", "closest_time")
"""
Columns that give the time of an observation, in order of preference: the
`epoch` of observations of points, footprints, and regions, the `time` of
observations of features and of limb and radio occultation profiles, and the
`closest_time` of observations in space.
"""


def get_observation_times(
    observations: pd.DataFrame, time_column: str | None = None
) -> pd.Series:
    """
    Gets the time of each observation: that of a given column or, by default,
    of the first of its `epoch`, `time`, or `closest_time` columns (see
    `TIME_COLUMNS`) that gives one, or else the midpoint of its `start` and
    `end`, for each observation (so that observations of different kinds,
    concatenated, each have their own).

    Args:
        observations (pandas.DataFrame): The observations.
        time_column (str | None): The column of the times, or `None` to
            find it.

    Returns:
        pandas.Series: the time of each observation (UTC)
    """
    if time_column is not None:
        if time_column not in observations.columns:
            raise ValueError(f"observations have no {time_column!r} column")
        return pd.to_datetime(observations[time_column], utc=True)
    columns = [column for column in TIME_COLUMNS if column in observations.columns]
    periods = "start" in observations.columns and "end" in observations.columns
    if columns:
        first = pd.to_datetime(observations[columns[0]], utc=True)
        if not first.isna().any():
            return first
    if columns or periods:
        times = pd.Series(pd.NaT, index=observations.index, dtype="datetime64[ns, UTC]")
        for column in columns:
            times = times.fillna(
                pd.to_datetime(observations[column], utc=True).dt.as_unit("ns")
            )
        if periods:
            start = pd.to_datetime(observations["start"], utc=True).dt.as_unit("ns")
            end = pd.to_datetime(observations["end"], utc=True).dt.as_unit("ns")
            times = times.fillna(start + (end - start) / 2)
        return times
    raise ValueError(
        "observations must have a time: an "
        + ", ".join(repr(column) for column in TIME_COLUMNS)
        + ", or 'start' and 'end' column"
    )


def get_local_hours(times: Any, longitude: Any) -> np.ndarray:
    """
    Gets the local (mean solar) times of day (hours, from 0 to 24) of times
    at longitudes: the universal time of day plus the longitude (15 degrees
    per hour).

    Args:
        times (Any): The times (naive times are taken as UTC).
        longitude (Any): The longitudes (degrees).

    Returns:
        numpy.ndarray: the local times of day (hours)
    """
    times = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    hours = (times - times.normalize()).total_seconds().to_numpy() / 3600
    return np.mod(hours + np.asarray(longitude, dtype=float) / 15, 24)
