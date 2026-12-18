"""
Builds climatologies of fields over time (such as the cloud fraction of a
satellite record or a reanalysis): their means and the frequency of their
values below thresholds, by month of the year and, optionally, by local solar
time of day, as `tatc.analysis.sample_climatology` samples them at the times
and places of observations.

Requires xarray: `pip install tatc[osse]`.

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


def _get_local_hours(
    field: Any, time_dim: str, times: pd.DatetimeIndex, dimensions: Mapping[str, str]
) -> Any:
    """
    Gets the local solar time (hours, from 0 to 24) of each time and cell of
    a field (see `get_local_solar_hours`).
    """
    # pylint: disable-next=import-outside-toplevel
    import xarray as xr

    grid = FieldGrid.from_field(
        field, dimensions.get("lat"), dimensions.get("lon"), time_dim
    )
    if grid.kind == "regular":
        dims = (grid.dims[1],)
        longitude = np.asarray(grid.longitude, dtype=float)
    else:
        dims = grid.dims
        shape = tuple(field.sizes[d] for d in grid.dims)
        longitude = np.reshape(grid.longitude, shape)
    # universal times, one per row, against the longitudes of the cells
    universal = times.tz_convert(None).to_numpy()
    universal = np.reshape(universal, (-1,) + (1,) * longitude.ndim)
    return xr.DataArray(
        get_local_solar_hours(universal, longitude[np.newaxis]),
        dims=(time_dim, *dims),
    )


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
    months = xr.DataArray(np.asarray(times.month), dims=(time_dim,))
    if local_hours is None:
        groups = months
        labels = [(m,) for m in range(1, 13)]
    else:
        width = 24 / local_hours
        local = _get_local_hours(field, time_dim, times, dimensions)
        bins = np.floor(local / width).astype(int) % local_hours
        groups = months * local_hours + bins
        labels = [(m, b) for m in range(1, 13) for b in range(local_hours)]
    slices = []
    for label in labels:
        key = label[0] if local_hours is None else label[0] * local_hours + label[1]
        in_month = np.asarray(months == label[0])
        if not np.any(in_month):
            raise ValueError(f"the field has no times in month {label[0]}")
        values = field.isel({time_dim: in_month})
        values = values.where(groups.isel({time_dim: in_month}) == key)
        valid = values.notnull()
        count = valid.sum(time_dim)
        if local_hours is not None and not bool(np.any(count > 0)):
            raise ValueError(
                f"the field has no times in month {label[0]} and the interval "
                + f"of the day centered at {(label[1] + 0.5) * width:g} h"
            )
        variables = {"mean": values.mean(time_dim, skipna=True), "count": count}
        for threshold in thresholds:
            below = (values <= threshold).where(valid).sum(time_dim)
            variables[f"at_most_{threshold:g}"] = below / count.where(count > 0)
        slices.append(xr.Dataset(variables))
    if local_hours is None:
        climatology = xr.concat(slices, dim=MONTH_DIMENSION)
        climatology[MONTH_DIMENSION] = np.arange(1, 13)
    else:
        climatology = xr.concat(slices, dim="slot")
        index = pd.MultiIndex.from_tuples(
            [(m, (b + 0.5) * width) for m, b in labels],
            names=[MONTH_DIMENSION, LOCAL_HOUR_DIMENSION],
        )
        climatology = climatology.assign_coords(
            xr.Coordinates.from_pandas_multiindex(index, "slot")
        ).unstack("slot")
    climatology = climatology.transpose(
        MONTH_DIMENSION, *([] if local_hours is None else [LOCAL_HOUR_DIMENSION]), ...
    )
    climatology.attrs["source_times"] = f"{times.min()} to {times.max()}"
    return climatology
