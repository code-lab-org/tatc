"""
Conventions of the results of analyses: the columns that give the times of
observations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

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


def get_observation_ends(observations: pd.DataFrame) -> pd.Series:
    """
    Gets the end of each observation (UTC): its `end`, or its time (see
    `get_observation_times`) without one, whether or not others have them (as
    in observations of different kinds, concatenated). It is missing for one
    without either.
    """
    if "end" not in observations.columns:
        return get_observation_times(observations).dt.as_unit("ns")
    ends = pd.to_datetime(observations["end"], utc=True).dt.as_unit("ns")
    if ends.isna().any() and any(c in observations.columns for c in TIME_COLUMNS):
        times = get_observation_times(observations).dt.as_unit("ns")
        ends = ends.where(ends.notna(), times)
    return ends


def get_spans(frame: pd.DataFrame, column: str) -> pd.Series:
    """
    Gets a column of spans of time (`NaT` where missing), raising a
    `ValueError` for numbers, whose unit is not known.
    """
    given = frame[column].dropna()
    if len(given) == 0:
        return pd.Series(pd.NaT, index=frame.index, dtype="timedelta64[ns]")
    if (
        given.dtype.kind != "m"
        and pd.to_numeric(given.astype(str), errors="coerce").notna().any()
    ):
        raise ValueError(
            f"the {column} must be spans of time, not numbers: give "
            f"pandas.to_timedelta({column}, unit='s') for seconds"
        )
    return pd.to_timedelta(frame[column])


def get_span_seconds(frame: pd.DataFrame, column: str) -> pd.Series:
    """
    Gets a column of spans of time in seconds (`NaN` where missing), raising a
    `ValueError` for numbers (see `get_spans`).
    """
    return get_spans(frame, column).dt.total_seconds()
