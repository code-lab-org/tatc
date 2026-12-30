"""
Skyfield times: conversions of datetimes and of offsets from a reference time,
and indexing that carries over the Earth's orientation cached on times (see
`earth_orientation`); checks of datetimes; and local solar times of day.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from datetime import datetime, timedelta, timezone
from typing import Any

import numpy as np
import numpy.typing as npt
import pandas as pd
from skyfield.positionlib import Geocentric
from skyfield.timelib import Time

from .. import constants
from .deprecation import deprecate
from .earth_orientation import interpolate_earth_orientation


def check_aware(name: str, value: datetime) -> None:
    """
    Checks that a datetime is timezone-aware, raising a `ValueError` otherwise
    (a naive datetime would otherwise fail deep within Skyfield).

    Args:
        name (str): the name of the datetime, for the error message.
        value (datetime): the datetime.
    """
    if isinstance(value, datetime) and value.utcoffset() is None:
        raise ValueError(
            f"{name} must be a timezone-aware datetime, "
            "e.g. datetime(2025, 1, 1, tzinfo=timezone.utc)"
        )


def check_times(times: datetime | Iterable[datetime] | None) -> None:
    """
    Checks that the times of an analysis are timezone-aware datetimes,
    raising a `ValueError` naming the first that is not: datetimes, iterables
    of them (lists, object arrays, pandas series), and pandas times, which
    must have a time zone; numpy `datetime64` values have none (they are taken
    as UTC), and other values are not checked. An iterator (such as a
    generator), which checking would exhaust, raises a `TypeError`.

    Args:
        times (datetime | Iterable[datetime] | None): the time(s), or `None`.
    """
    if times is None:
        return
    dtype = getattr(times, "dtype", None)
    if dtype is not None and dtype.kind == "M":
        # pandas times without a time zone have a numpy dtype
        if not isinstance(times, (np.ndarray, np.generic)) and isinstance(
            dtype, np.dtype
        ):
            raise ValueError(
                "the times must be timezone-aware, "
                "e.g. pandas.to_datetime(times, utc=True)"
            )
        return
    if isinstance(times, Iterator):
        raise TypeError(
            "the times must be a list (or an array or series) of datetimes, "
            f"not a {type(times).__name__}, which can be read only once"
        )
    if isinstance(times, datetime):
        times = [times]
    elif isinstance(times, np.ndarray):
        times = times.ravel()
    elif not isinstance(times, Iterable):
        return
    for value in times:
        # (the message is formatted only for a naive datetime)
        if isinstance(value, datetime) and value.utcoffset() is None:
            check_aware(f"time {value.isoformat()}", value)


def to_utc(time: datetime) -> datetime:
    """
    Gets a datetime in UTC (a naive datetime is unchanged), between which
    differences are of elapsed time. Those of datetimes that share another
    time zone are of its clocks, which may change between them (as for
    daylight saving time).
    """
    return time if time.tzinfo is None else time.astimezone(timezone.utc)


def get_elapsed_time(start: datetime, end: datetime) -> timedelta:
    """Gets the time that elapses from a start to an end (see `to_utc`)."""
    return to_utc(end) - to_utc(start)


def shift_time(time: datetime, duration: timedelta) -> datetime:
    """
    Gets the time, in the same time zone, once a duration elapses after
    another (or, if negative, before it; see `to_utc`).
    """
    if time.tzinfo is None or time.tzinfo is timezone.utc:
        return time + duration
    return (to_utc(time) + duration).astimezone(time.tzinfo)


def check_time_window(start: datetime, end: datetime) -> None:
    """
    Checks that an analysis time window has timezone-aware `start` and `end`
    datetimes, with `end` no earlier than `start`, raising a `ValueError`
    otherwise. A naive datetime would otherwise fail deep within Skyfield,
    and a reversed window would silently give an empty result.

    Args:
        start (datetime): the start of the time window.
        end (datetime): the end of the time window.
    """
    check_aware("start", start)
    check_aware("end", end)
    if to_utc(end) < to_utc(start):
        raise ValueError(
            f"end ({end.isoformat()}) is before start ({start.isoformat()})"
        )


def get_local_solar_hours(times: Any, longitudes: npt.ArrayLike) -> np.ndarray:
    """
    Gets the local (mean) solar times of day of universal times at
    longitudes: the universal time of day plus 15 degrees of longitude per
    hour, from 0 to 24 hours. Times and longitudes broadcast against each
    other, as numpy arrays do.

    Args:
        times (Any): the times: pandas times or series of times, datetimes,
            or numpy `datetime64` values (of any shape), taken as universal
            times if without a time zone. Missing times give `NaN`.
        longitudes (numpy.typing.ArrayLike): the longitudes (degrees).

    Returns:
        numpy.ndarray: the local solar times of day (hours)
    """
    if isinstance(times, (pd.Series, pd.Index)):
        shape: tuple[int, ...] = (len(times),)
        flat = times
    else:
        values = np.asarray(times)
        shape, flat = values.shape, values.ravel()
    stamps = pd.DatetimeIndex(pd.to_datetime(flat, utc=True))
    seconds = stamps.second + stamps.microsecond / 1e6
    hours = stamps.hour + stamps.minute / 60 + seconds / 3600
    universal = np.reshape(np.asarray(hours, dtype=float), shape)
    return np.mod(universal + np.asarray(longitudes, dtype=float) / 15, 24)


def as_aware(value: datetime, name: str = "time") -> datetime:
    """
    Gets a datetime with a time zone, for the few functions that have taken
    a naive datetime as UTC: they still do, with a `DeprecationWarning`,
    until TAT-C 4.0 rejects naive datetimes there too (as every analysis
    already does, see `check_aware`).

    Args:
        value (datetime): The datetime.
        name (str): The name of the datetime, for the warning.

    Returns:
        datetime: The datetime, or a naive datetime in UTC.
    """
    if value.utcoffset() is not None:
        return value
    deprecate(
        f"a naive datetime as the {name}",
        "give a timezone-aware datetime, e.g. datetime(2025, 1, 1, "
        "tzinfo=timezone.utc) (until then, it is taken as UTC)",
        change="raise a ValueError",
    )
    return value.replace(tzinfo=timezone.utc)


def to_utc_timestamp(time: datetime | str | np.datetime64) -> pd.Timestamp:
    """Gets a time as a timestamp in UTC (a time without a time zone is in
    UTC; see `as_aware` to warn of a naive datetime that a user gives)."""
    stamp = pd.Timestamp(time)
    return stamp.tz_localize("UTC") if stamp.tz is None else stamp.tz_convert("UTC")


def get_seconds(
    times: pd.Series | pd.Index, origin: datetime | pd.Timestamp
) -> npt.NDArray:
    """
    Gets times as seconds after an origin, `NaN` for those that are missing
    (times without a time zone are in UTC, but the origin must have one).

    Args:
        times (pandas.Series | pandas.Index): The times.
        origin (datetime.datetime | pandas.Timestamp): The origin.

    Returns:
        numpy.typing.NDArray: the seconds
    """
    elapsed = pd.DatetimeIndex(pd.to_datetime(times, utc=True)) - pd.Timestamp(origin)
    return elapsed.total_seconds().to_numpy(dtype=float)


_EPOCH = datetime(1970, 1, 1, tzinfo=timezone.utc)
"""The epoch of numpy `datetime64` values."""


def to_time(times: datetime | Iterable[datetime] | npt.NDArray | Time) -> Time:
    """
    Converts time(s) to a Skyfield `Time` (a `Time` is returned unchanged),
    raising a `ValueError` for a naive datetime (see `check_times`).

    Args:
        times (datetime | Iterable[datetime] | numpy.typing.NDArray | skyfield.timelib.Time):
            The time(s): a datetime, any number of them (a list, an array, a
            pandas series, or an iterator), or numpy `datetime64` values, taken
            as UTC.

    Returns:
        skyfield.timelib.Time: the Skyfield time(s)
    """
    if isinstance(times, Time):
        return times
    if isinstance(times, Iterator):
        times = list(times)
    check_times(times)
    if isinstance(times, datetime):
        return constants.timescale.from_datetime(times)
    if isinstance(times, (np.ndarray, np.datetime64)) and times.dtype.kind == "M":
        values = times.astype("datetime64[us]")
        if np.any(np.isnat(values)):
            raise ValueError("the times must not be missing (NaT)")
        days, microseconds = np.divmod(values.astype(np.int64), 86400 * 10**6)
        second = microseconds / 1e6
    else:
        # (much faster than Skyfield's calendar date of each datetime)
        offsets = [value - _EPOCH for value in times]
        days, seconds, microseconds = (
            np.fromiter(values, np.int64, len(offsets))
            for values in (
                (offset.days for offset in offsets),
                (offset.seconds for offset in offsets),
                (offset.microseconds for offset in offsets),
            )
        )
        second = seconds + microseconds / 1e6
    # (Skyfield's UTC calendar dates allow days beyond the end of the month)
    return constants.timescale.utc(
        _EPOCH.year, _EPOCH.month, _EPOCH.day + days, 0, 0, second
    )


def to_time_from_offsets(reference: datetime, seconds: npt.ArrayLike) -> Time:
    """
    Converts offsets from a reference time to a Skyfield `Time`, without
    building a `datetime` for each offset: equivalent to `to_time` of
    `reference + timedelta(seconds=x)` for each offset `x` (as UTC calendar
    arithmetic, so each time's leap second offset is that of its UTC day).
    Raises a `ValueError` for a naive reference time, which would otherwise be
    taken as local time.

    Args:
        reference (datetime): The (timezone-aware) reference time.
        seconds (numpy.typing.ArrayLike): The offsets (seconds).

    Returns:
        skyfield.timelib.Time: the Skyfield time(s)
    """
    check_aware("the reference time", reference)
    utc = reference.astimezone(timezone.utc)
    # split each time into whole days after the reference's UTC day and
    # seconds of its UTC day (Skyfield's UTC calendar dates allow days
    # beyond the end of the month)
    days, second = np.divmod(
        utc.hour * 3600
        + utc.minute * 60
        + utc.second
        + utc.microsecond / 1e6
        + np.asarray(seconds, dtype=float),
        86400,
    )
    return constants.timescale.utc(
        utc.year, utc.month, utc.day + days.astype(int), 0, 0, second
    )


def index_time(t: Time, index: npt.ArrayLike) -> Time:
    """
    Indexes a Skyfield `Time`, carrying over its sidereal time and
    precession-nutation matrix: Skyfield caches these costly per-instant
    quantities (used to convert between the inertial and Earth-fixed
    frames) on a `Time`, but indexing a `Time` does not carry them over.
    Computes them for all of `t` if not already cached (interpolated, see
    `interpolate_earth_orientation`).

    Args:
        t (skyfield.timelib.Time): The time(s).
        index (numpy.typing.ArrayLike): The index (an integer array or a
            boolean mask).

    Returns:
        skyfield.timelib.Time: the indexed time(s)
    """
    interpolate_earth_orientation(t)
    gast, precession_nutation = t.gast, t.M
    indexed = t[index]
    indexed.gast = gast[index]
    indexed.M = precession_nutation[:, :, index]
    if "_nutation_angles_radians" in vars(t):
        # and the nutation angles, if set or computed (see
        # interpolate_earth_orientation)
        indexed._nutation_angles_radians = tuple(  # pylint: disable=protected-access
            np.asarray(angle)[index]
            for angle in t._nutation_angles_radians  # pylint: disable=protected-access
        )
    return indexed


def index_orbit_track(orbit_track: Geocentric, index: npt.ArrayLike) -> Geocentric:
    """
    Indexes an orbit track, carrying over the per-instant quantities cached
    on its times (see `index_time`), its center and target, and SGP4's error
    messages.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): The orbit track.
        index (numpy.typing.ArrayLike): The index (an integer, an integer
            array, or a boolean mask).

    Returns:
        skyfield.positionlib.Geocentric: the indexed orbit track
    """
    indexed = Geocentric(
        orbit_track.position.au[:, index],
        orbit_track.velocity.au_per_d[:, index],
        index_time(orbit_track.t, index),
        center=orbit_track.center,
        target=orbit_track.target,
    )
    message = getattr(orbit_track, "message", None)
    if message is not None:
        # (a list for many times, or one message or None for one time)
        selected = np.asarray(message, dtype=object)[index]
        indexed.message = (
            selected.tolist() if isinstance(selected, np.ndarray) else selected
        )
    return indexed
