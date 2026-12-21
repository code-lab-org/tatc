"""
Time conversion utility functions (the conversion and indexing of Skyfield
times that TAT-C shares are in `tatc._core.time`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterator
from datetime import datetime
from typing import overload

import numpy as np
import numpy.typing as npt
import pandas as pd
from skyfield.timelib import Time

from .._core.time import check_times


@overload
def to_datetime64_ns(value: datetime) -> np.datetime64: ...


@overload
def to_datetime64_ns(
    value: list[datetime] | npt.NDArray[np.datetime64],
) -> npt.NDArray[np.datetime64]: ...


@overload
def to_datetime64_ns(value: Time) -> np.datetime64 | npt.NDArray[np.datetime64]: ...


def to_datetime64_ns(
    value: datetime | list[datetime] | npt.NDArray[np.datetime64] | Time,
) -> np.datetime64 | npt.NDArray[np.datetime64]:
    """
    Converts a datetime (or a list, an array of any shape, or an iterator of
    datetimes, or a Skyfield time) to numpy datetime64[ns], in UTC. Raises a `ValueError` for a datetime
    without a time zone, which would otherwise be taken as local time.

    A Skyfield `Time` is converted from its UTC calendar fields in
    vectorized form, which is much faster for large arrays than converting
    each time to a Python `datetime` (e.g. via `Time.utc_datetime`). Times
    within a leap second carry over into the following minute.

    Args:
        value (datetime | list[datetime] | npt.NDArray[np.datetime64] | Time): the time(s) to convert

    Returns:
        np.datetime64 | npt.NDArray[np.datetime64]: the converted datetime64 value(s)
    """
    if isinstance(value, Time):
        year, month, day, hour, minute, second = value.utc
        months = (np.asarray(year) - 1970).astype("datetime64[Y]") + (
            np.asarray(month) - 1
        ).astype("timedelta64[M]")
        result = (
            months.astype("datetime64[D]").astype("datetime64[ns]")
            + ((np.asarray(day) - 1) * 86400 + np.asarray(hour) * 3600).astype(
                "timedelta64[s]"
            )
            + np.asarray(minute).astype("timedelta64[m]")
            + np.round(np.asarray(second) * 1e9).astype("timedelta64[ns]")
        )
        return result[()] if result.ndim == 0 else result
    if isinstance(value, np.ndarray) and np.issubdtype(value.dtype, np.datetime64):
        return value.astype("datetime64[ns]")
    if isinstance(value, Iterator):
        value = list(value)
    check_times(value)
    if isinstance(value, datetime):
        return (
            pd.Timestamp(value)
            .tz_convert("UTC")
            .tz_localize(None)
            .as_unit("ns")
            .to_datetime64()
        )
    values = np.asarray(value, dtype=object)
    times = pd.to_datetime(values.ravel(), utc=True)
    return (
        times.tz_localize(None)
        .to_numpy()
        .astype("datetime64[ns]")
        .reshape(values.shape)
    )
