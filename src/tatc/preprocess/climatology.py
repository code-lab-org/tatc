"""
Builds climatologies of fields over time (such as the cloud fraction of a
satellite record or a reanalysis): their means and the frequency of their
values below thresholds, by month of the year and, optionally, by local solar
time of day, as `tatc.analysis.sample_climatology` samples them at the times
and places of observations.

Requires xarray: `pip install "tatc[osse]"`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
import pandas as pd

from .._core.time import get_local_solar_hours
from ..utils._grids import FieldGrid

MONTH_DIMENSION = "month"
"""str: The dimension of the months (1 to 12) of a climatology."""

LOCAL_HOUR_DIMENSION = "local_hour"
"""str: The dimension of the local solar times (hours, the center of each
interval of the day) of a climatology."""


def _get_longitudes(grid: FieldGrid) -> np.ndarray:
    """
    Gets the longitudes (degrees) of the cells of a grid, over the last of its
    dimensions along which they vary: that of the longitudes of a regular
    grid, or every one of others.
    """
    if grid.kind == "regular":
        return np.asarray(grid.longitude, dtype=float)
    return np.reshape(np.asarray(grid.longitude, dtype=float), grid.shape)


def _name_threshold(threshold: float) -> str:
    """Names the fraction of values at most a threshold, exactly."""
    short = f"{threshold:g}"
    return f"at_most_{short if float(short) == threshold else repr(threshold)}"


def _sum_intervals(
    values: np.ndarray,
    hours: np.ndarray,
    longitude: np.ndarray | None,
    slots: int,
    thresholds: Sequence[float],
) -> list[np.ndarray]:
    """
    Sums values over the times in each interval of the local solar time of day
    of each cell.

    Args:
        values (numpy.ndarray): The values, by time and then cell.
        hours (numpy.ndarray): The universal times of day (hours).
        longitude (numpy.ndarray | None): The longitudes (degrees) of the
            cells, over the last dimensions of the values, or `None` for one
            interval of the whole day.
        slots (int): The number of intervals of the day.
        thresholds (Sequence[float]): The thresholds.

    Returns:
        list[numpy.ndarray]: The number of values (without those missing),
            their sum, and the number at most each threshold, by interval and
            then cell.
    """
    shape = (slots, *values.shape[1:])
    results = [np.zeros(shape, dtype=np.int64), np.zeros(shape)]
    results += [np.zeros(shape, dtype=np.int64) for _ in thresholds]
    if longitude is None:
        universal, group = np.zeros(1), np.zeros(len(hours), dtype=int)
    else:
        universal, group = np.unique(hours, return_inverse=True)
    for index, hour in enumerate(universal):
        # the values at a universal time of day are in one interval of each cell
        block = values if len(universal) == 1 else values[group == index]
        valid = ~pd.isnull(block)
        sums = [
            valid.sum(axis=0),
            np.where(valid, block, 0).sum(axis=0, dtype=float),
            *((block <= threshold).sum(axis=0) for threshold in thresholds),
        ]
        if longitude is None:
            return [part[np.newaxis] for part in sums]
        # (cells without a longitude are in no interval)
        known = np.isfinite(longitude)
        local = np.mod(hour + np.where(known, longitude, 0) / 15, 24)
        interval = np.floor(local / (24 / slots)).astype(int) % slots
        for slot in np.unique(interval[known]):
            cells = known & (interval == slot)
            for result, part in zip(results, sums):
                result[slot][..., cells] += part[..., cells]
    return results


def build_climatology(
    field: Any,
    *,
    at_most: float | Sequence[float] | None = None,
    local_hours: int | None = None,
    dimensions: Mapping[str, str] | None = None,
) -> Any:
    """
    Builds a climatology of a field over time (such as the cloud fraction of
    each cell of a satellite record or a reanalysis, over several years): for
    each month of the year (and, with `local_hours`, each interval of the
    local solar time of day), the mean of each cell's values (`mean`), the
    number of its values (`count`), and, for each threshold of `at_most`,
    the fraction of its values at most the threshold (`at_most_{threshold}`,
    such as `at_most_0.1`). Values without data (`NaN`) are left out.

    The mean cloud fraction of a cell is the chance that a point drawn at
    random within it is cloudy, so that the climatology of a cloud fraction
    gives the chance that the sky over a point (or a small footprint) is
    cloudy at each time of year (see `tatc.analysis.sample_climatology`).
    The chance that a larger area (such as an image) is nearly clear is
    instead the fraction of the values of a cloud fraction over that area
    at most a threshold (`at_most`).

    The values of the field are read one month of the year at a time.

    The local solar time of a value is the universal time plus the cell's
    longitude (15 degrees per hour), and the intervals of `local_hours`
    divide the day equally, each labeled by its center (`local_hour`): the
    field's times must sample them all, as hourly fields do.

    Args:
        field (xarray.DataArray): The field, with a dimension of time and
            the latitudes and longitudes of its grid (see
            `tatc.analysis.sample_field`).
        at_most (float | Sequence[float] | None): The thresholds of the
            fractions of values at most each, or `None` for none.
        local_hours (int | None): The number of intervals of the local solar
            time of day, or `None` (default) for climatologies by month
            alone.
        dimensions (Mapping[str, str] | None): The names of the field's
            `time` dimension and of its latitudes (`lat`) and longitudes
            (`lon`), if not the defaults.

    Returns:
        xarray.Dataset: the climatology, with a dimension `month` (1 to 12),
            optionally `local_hour`, and those of the field's grid

    Raises:
        ValueError: If the field has no time dimension, a month (or
            interval of the day) has no times, or `local_hours` is not
            positive.
    """
    # pylint: disable-next=import-outside-toplevel
    import xarray as xr

    dimensions = dict(dimensions or {})
    time_dim = dimensions.get("time", "time")
    if time_dim not in field.dims:
        raise ValueError(f"the field has no time dimension {time_dim!r}")
    if local_hours is not None and local_hours < 1:
        raise ValueError(f"local_hours must be positive, not {local_hours}")
    thresholds = [] if at_most is None else [float(x) for x in np.atleast_1d(at_most)]
    times = pd.DatetimeIndex(pd.to_datetime(field[time_dim].values, utc=True))
    # the values by time, with the horizontal dimensions of the grid last
    grid_dims: tuple[str, ...] = ()
    longitude = None
    if local_hours is not None:
        grid = FieldGrid.from_field(
            field, dimensions.get("lat"), dimensions.get("lon"), time_dim
        )
        grid_dims, longitude = grid.dims, _get_longitudes(grid)
    ordered = field.transpose(time_dim, ..., *grid_dims)
    slots = local_hours or 1
    width = 24 / slots
    # by month: the number of values, their sum, and the numbers at most each
    # threshold, of each interval of the day
    sums = []
    for month in range(1, 13):
        in_month = np.flatnonzero(times.month == month)
        if len(in_month) == 0:
            raise ValueError(f"the field has no times in month {month}")
        sums.append(
            _sum_intervals(
                np.asarray(ordered.isel({time_dim: in_month}).to_numpy()),
                get_local_solar_hours(times[in_month], 0.0),
                longitude,
                slots,
                thresholds,
            )
        )
        for slot in range(slots) if local_hours is not None else ():
            if not np.any(sums[-1][0][slot]):
                raise ValueError(
                    f"the field has no times in month {month} and the interval "
                    + f"of the day centered at {(slot + 0.5) * width:g} h"
                )
    count, total, *below = (np.stack(parts) for parts in zip(*sums))
    with np.errstate(invalid="ignore", divide="ignore"):
        mean, fractions = total / count, [part / count for part in below]
    if np.issubdtype(field.dtype, np.floating):
        mean = mean.astype(field.dtype)
    dims = (MONTH_DIMENSION, LOCAL_HOUR_DIMENSION, *ordered.dims[1:])
    variables = {
        "mean": (dims, mean, field.attrs),
        "count": (dims, count),
        **{
            _name_threshold(threshold): (dims, fraction)
            for threshold, fraction in zip(thresholds, fractions)
        },
    }
    # the coordinates of the field's grid (those that vary in time, as of a
    # WRF run, at its first), and none of its times
    coordinates = {
        name: (
            coordinate.isel({time_dim: 0}, drop=True)
            if time_dim in coordinate.dims
            else coordinate
        )
        for name, coordinate in field.coords.items()
        if coordinate.dims != (time_dim,)
    }
    climatology = xr.Dataset(variables, coords=coordinates).assign_coords(
        {
            MONTH_DIMENSION: np.arange(1, 13),
            LOCAL_HOUR_DIMENSION: (np.arange(slots) + 0.5) * width,
        }
    )
    if local_hours is None:
        climatology = climatology.isel({LOCAL_HOUR_DIMENSION: 0}, drop=True)
    climatology = climatology.transpose(
        MONTH_DIMENSION,
        *([] if local_hours is None else [LOCAL_HOUR_DIMENSION]),
        *(dim for dim in field.dims if dim != time_dim),
    )
    climatology.attrs["source_times"] = f"{times.min()} to {times.max()}"
    return climatology
