"""
Access to the values of fields (see `sample_field`): their dimensions, grids,
extents, and time steps, and their values at times and places.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from ..utils._grids import (
    LATITUDE_NAMES,
    LONGITUDE_NAMES,
    FieldGrid,
    continuous_longitudes,
    longitudes_go_around,
    wrap_longitudes,
)


def get_points(geometries: gpd.GeoSeries) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the longitudes and latitudes (degrees) of geometries: points, or the
    representative points of other geometries.
    """
    points = geometries.representative_point()
    return points.x.to_numpy(), points.y.to_numpy()


def get_dimension(field: Any, names: Sequence[str], given: str | None) -> str:
    """
    Gets the name of a dimension of a field: that given, or else the first of
    the names that it has. Raises a `ValueError` if the field does not have it.
    """
    if given is not None:
        if given not in field.dims:
            raise ValueError(
                f"the field has no dimension named {given!r}, only {list(field.dims)}"
            )
        return given
    for name in names:
        if name in field.dims:
            return name
    raise ValueError(f"the field has no dimension named any of {list(names)}")


def field_times(field: Any, dimension: str, times: pd.Series) -> np.ndarray:
    """
    Converts times to those of the time coordinate of a field: naive (UTC) if
    the field's are.
    """
    times = pd.to_datetime(times, utc=True)
    if getattr(field[dimension].dtype, "tz", None) is None:
        times = times.dt.tz_convert("UTC").dt.tz_localize(None)
    return times.to_numpy()


def _field_longitudes(field: Any, dimension: str, longitude: np.ndarray) -> np.ndarray:
    """
    Converts longitudes to the convention of a field (see
    `tatc.utils._grids.wrap_longitudes`).
    """
    return wrap_longitudes(longitude, field[dimension].to_numpy())


def coordinate_extent(values: np.ndarray) -> tuple[float, float]:
    """
    Gets the extent of a coordinate: half a spacing beyond its outer values
    (the cells of which they are the centers), or unbounded for one value.
    """
    values = np.unique(np.asarray(values, dtype=float))
    if len(values) < 2:
        return -np.inf, np.inf
    return (
        values[0] - (values[1] - values[0]) / 2,
        values[-1] + (values[-1] - values[-2]) / 2,
    )


def _outside_field(
    field: Any,
    lat_dim: str,
    lon_dim: str,
    latitude: np.ndarray,
    longitude: np.ndarray,
) -> np.ndarray:
    """
    Finds the places outside the extent of a field (see `coordinate_extent`),
    as of a regional nature run, in latitude and, unless the field's
    longitudes go around the globe, in longitude (in the field's convention,
    see `_field_longitudes`, of the arc they span, see
    `tatc.utils._grids.continuous_longitudes`).
    """
    low, high = coordinate_extent(field[lat_dim].to_numpy())
    outside = (latitude < low) | (latitude > high)
    low, high = coordinate_extent(continuous_longitudes(field[lon_dim].to_numpy()))
    if high - low < 360 - 1e-9:
        outside |= (longitude < low) | (longitude > high)
    return outside


def _around_globe(field: Any, dimension: str) -> tuple[int, int] | None:
    """
    Gets the indices of the lowest and highest longitudes of a regular grid
    whose longitudes go around the globe (as many as fit in 360 degrees at
    their median spacing), or `None` if they do not.
    """
    values = np.asarray(field[dimension].to_numpy(), dtype=float)
    if not longitudes_go_around(values):
        return None
    order = np.argsort(values, kind="stable")
    return int(order[0]), int(order[-1])


def _regular_indexers(
    field: Any,
    lat_dim: str,
    lon_dim: str,
    longitude: np.ndarray,
    latitude: np.ndarray,
    method: str,
    dim: str,
) -> tuple[Any, dict[str, Any]]:
    """
    Gets the indexers of places on a regular grid, along a dimension, by which
    to select a field (`sel` by the nearest values, or `interp` by linear
    interpolation), and the field to index: of the longitudes in the field's
    convention (see `_field_longitudes`; of a regional grid across the ends
    of its convention, the field with its longitudes on one arc, see
    `tatc.utils._grids.continuous_longitudes`), and, of a grid whose longitudes go
    around the globe (see `_around_globe`), across the gap between its last
    and first longitudes (as `tatc.utils._grids.FieldGrid.nearest` finds the
    nearest cells): the longitudes in the gap shifted by 360 degrees toward
    the nearer of them (`nearest`), or the field padded with its last and
    first longitudes 360 degrees beyond its first and last (`linear`).
    """
    # pylint: disable=import-outside-toplevel
    import xarray as xr

    longitude = _field_longitudes(field, lon_dim, longitude)
    values = field[lon_dim].to_numpy().astype(float)
    continuous = continuous_longitudes(values)
    if not np.array_equal(continuous, values, equal_nan=True):
        # (in order, with a meridian at both ends of the convention, as -180
        # and 180 degrees, once)
        unique, first = np.unique(continuous, return_index=True)
        field = field.isel({lon_dim: first}).assign_coords({lon_dim: unique})
    around = _around_globe(field, lon_dim)
    if around is not None:
        values = field[lon_dim].to_numpy().astype(float)
        low, high = values[around[0]], values[around[1]]
        gap = (longitude < low) | (longitude > high)
        if method == "nearest":
            # the middle of the gap between the highest and the lowest (beyond 360)
            middle = (high + low + 360) / 2
            longitude = np.where(longitude > middle, longitude - 360, longitude)
            longitude = np.where(longitude < middle - 360, longitude + 360, longitude)
        elif np.any(gap):
            field = xr.concat(
                [
                    field.isel({lon_dim: [around[1]]}).assign_coords(
                        {lon_dim: [high - 360]}
                    ),
                    field,
                    field.isel({lon_dim: [around[0]]}).assign_coords(
                        {lon_dim: [low + 360]}
                    ),
                ],
                dim=lon_dim,
                coords="minimal",
                compat="override",
            )
            if not field.indexes[lon_dim].is_monotonic_increasing:
                field = field.sortby(lon_dim)
    return field, {
        lat_dim: xr.DataArray(latitude, dims=dim),
        lon_dim: xr.DataArray(longitude, dims=dim),
    }


def get_grid(field: Any, dimensions: Mapping[str, str], time_dim: str) -> FieldGrid:
    """
    Gets the horizontal grid of a field (see `tatc.utils._grids.FieldGrid`),
    by the names of its latitudes and longitudes (`lat` and `lon` of the
    dimensions, if given).
    """
    return FieldGrid.from_field(
        field, dimensions.get("lat"), dimensions.get("lon"), time_dim
    )


def fix_coordinates(field: Any, dimensions: Mapping[str, str], time_dim: str) -> Any:
    """
    Fixes the latitudes and longitudes of the grid of a field (or of the grids
    of a dataset) that vary in time (as of a WRF run) at those of its first
    time (see `tatc.utils._grids.FieldGrid.from_field`), so that they do not
    depend on the times selected from it, and are also those of the variables
    of a dataset without a time.
    """
    fixed = {}
    for key, names in (("lat", LATITUDE_NAMES), ("lon", LONGITUDE_NAMES)):
        for name in (dimensions[key],) if dimensions.get(key) else names:
            if name in field.coords:
                coordinate = field.coords[name]
                if time_dim in coordinate.dims and coordinate.ndim > 1:
                    fixed[name] = coordinate.isel({time_dim: 0}, drop=True)
    return field.assign_coords(fixed) if fixed else field


def _check_method(grid: FieldGrid, method: str) -> None:
    """
    Checks a method of sampling a field on a grid: linear interpolation
    requires a regular grid.
    """
    if method == "linear" and grid.kind != "regular":
        raise ValueError(
            "linear interpolation requires a field on a regular grid (with "
            + f"latitude and longitude dimensions), not a {grid.kind} grid of "
            + f"dimensions {grid.dims}: use method 'nearest'"
        )


def _to_nanoseconds(times: Any) -> np.ndarray:
    """Converts times (naive, UTC) to nanoseconds since 1970."""
    return np.asarray(times).astype("datetime64[ns]").astype(np.int64)


def _outside_period(field: Any, time_dim: str, times: np.ndarray) -> np.ndarray:
    """
    Finds the times outside the period of a field: by more than half a time
    step before its first time or after its last (see `coordinate_extent`,
    as for the extent of its grid), or none for a field of one time.
    """
    low, high = coordinate_extent(_to_nanoseconds(field[time_dim].to_numpy()))
    times = _to_nanoseconds(times)
    return (times < low) | (times > high)


def _nearest_times(field: Any, time_dim: str, times: np.ndarray) -> np.ndarray:
    """
    Gets the index of the nearest time of a field to each time (the later of
    two as near, as `xarray.DataArray.sel` does).
    """
    coordinate = _to_nanoseconds(field[time_dim].to_numpy())
    order = np.argsort(coordinate, kind="stable")
    ordered = coordinate[order]
    if len(ordered) == 1:
        return np.zeros(len(times), dtype=np.intp)
    times = _to_nanoseconds(times)
    after = np.clip(np.searchsorted(ordered, times), 1, len(ordered) - 1)
    nearest = np.where(
        times - ordered[after - 1] < ordered[after] - times, after - 1, after
    )
    return order[nearest]


def get_time_steps(
    field: Any, time_dim: str, times: np.ndarray, time_method: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the time steps of a field at which to sample each time: the nearest
    step (`time_method="nearest"`), or the steps before and after it and the
    fraction of the interval between them (`"linear"`), and whether each time
    is outside the period of the field (by more than half a time step for
    the nearest step; at all for linear interpolation).

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray, numpy.ndarray]:
            the first step and the next step in time (by index, whatever the
            order of the field's times), the fraction toward the next step
            (zero for the nearest step), and whether each time is outside
    """
    if time_method == "nearest":
        nearest = _nearest_times(field, time_dim, times)
        return (
            nearest,
            nearest,
            np.zeros(len(times)),
            _outside_period(field, time_dim, times),
        )
    coordinate = _to_nanoseconds(field[time_dim].to_numpy())
    order = np.argsort(coordinate, kind="stable")
    ordered = coordinate[order]
    times = _to_nanoseconds(times)
    outside = (times < ordered[0]) | (times > ordered[-1])
    if len(ordered) == 1:
        only = np.zeros(len(times), dtype=np.intp)
        return only, only, np.zeros(len(times)), outside
    before = np.clip(
        np.searchsorted(ordered, times, side="right") - 1, 0, len(ordered) - 2
    )
    fraction = (times - ordered[before]) / (ordered[before + 1] - ordered[before])
    fraction = np.clip(fraction, 0, 1)
    return order[before], order[before + 1], fraction, outside


def get_slice(field: Any, grid: FieldGrid, time_dim: str, index: int) -> np.ndarray:
    """
    Gets the values of a field at a time (by index), flattened in the order of
    the horizontal dimensions of its grid.
    """
    values = field.isel({time_dim: int(index)}).transpose(*grid.dims)
    return np.ravel(values.to_numpy()).astype(float)


def check_dimensions(field: Any, grid: FieldGrid, time_dim: str) -> None:
    """
    Checks that a field has no dimensions besides time and those of its
    grid, as needed to weight its cells.
    """
    other = [dim for dim in field.dims if dim != time_dim and dim not in grid.dims]
    if other:
        raise ValueError(
            "the field must have no dimensions besides time and those of its "
            + f"grid {grid.dims} to weight its cells, not {other}: select them first"
        )


def select_places(
    field: Any,
    longitude: np.ndarray,
    latitude: np.ndarray,
    method: str,
    dimensions: Mapping[str, str],
    time_dim: str,
    dim: str,
) -> tuple[Any, np.ndarray]:
    """
    Selects a field at places, along a new dimension, keeping its other
    dimensions (such as time): at the nearest cell of its grid, or (of a
    regular grid) by linear interpolation; and whether each place is outside
    the extent of the field (for the nearest cells, see `_outside_field` and
    `tatc.utils._grids.FieldGrid.nearest`).

    Args:
        field (xarray.DataArray): The field.
        longitude (numpy.ndarray): The longitudes (degrees) of the places.
        latitude (numpy.ndarray): The latitudes (degrees) of the places.
        method (str): `"nearest"` or `"linear"`.
        dimensions (Mapping[str, str]): The names of the field's dimensions.
        time_dim (str): The name of the field's time dimension.
        dim (str): The name of the dimension of the places.

    Returns:
        tuple[xarray.DataArray, numpy.ndarray]: the field at the places, and
            whether each is outside its extent
    """
    # pylint: disable=import-outside-toplevel
    import xarray as xr

    grid = get_grid(field, dimensions, time_dim)
    _check_method(grid, method)
    if grid.kind == "regular":
        lat_dim, lon_dim = grid.dims
        indexed, where = _regular_indexers(
            field, lat_dim, lon_dim, longitude, latitude, method, dim
        )
        if method == "linear":
            return indexed.interp(where), np.zeros(len(latitude), dtype=bool)
        outside = _outside_field(
            field,
            lat_dim,
            lon_dim,
            latitude,
            _field_longitudes(field, lon_dim, longitude),
        )
        return indexed.sel(where, method="nearest"), outside
    index, outside = grid.nearest(longitude, latitude)
    return (
        field.isel(
            {
                name: xr.DataArray(position, dims=dim)
                for name, position in zip(grid.dims, grid.unravel(index))
            }
        ),
        outside,
    )


def get_nearest_cells(
    field: Any,
    longitude: np.ndarray,
    latitude: np.ndarray,
    dimensions: Mapping[str, str],
    time_dim: str,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the nearest cell (its flat index) of a field's grid to each place,
    and whether each place is outside its extent, as `sample_values` finds
    them (also of places as near to two cells).
    """
    # pylint: disable=import-outside-toplevel
    import xarray as xr

    grid = get_grid(field, dimensions, time_dim)
    if grid.kind != "regular":
        return grid.nearest(longitude, latitude)
    index = xr.DataArray(
        np.arange(int(np.prod(grid.shape))).reshape(grid.shape),
        dims=grid.dims,
        coords={dim: field[dim] for dim in grid.dims},
    )
    nearest, outside = select_places(
        index, longitude, latitude, "nearest", dimensions, time_dim, "sample"
    )
    return nearest.to_numpy(), outside


def select_period(field: Any, time_dim: str, times: pd.Series) -> Any:
    """
    Selects the time steps of a field around times, with those before and
    after them, so that the others are not read, or the whole field if its
    times are not in order. The selection has the same nearest steps, steps
    before and after, and extent for the times as the field.
    """
    steps = _to_nanoseconds(field[time_dim].to_numpy())
    times = _to_nanoseconds(field_times(field, time_dim, times.dropna()))
    if len(steps) < 3 or np.any(np.diff(steps) <= 0) or len(times) == 0:
        return field
    first = int(np.searchsorted(steps, times.min(), side="right")) - 1
    last = int(np.searchsorted(steps, times.max(), side="left"))
    first = min(max(first - 1, 0), len(steps) - 2)
    last = max(min(last + 1, len(steps) - 1), first + 1)
    return field.isel({time_dim: slice(first, last + 1)})


def sample_values(
    field: Any,
    times: pd.Series,
    longitude: np.ndarray,
    latitude: np.ndarray,
    method: str,
    dimensions: Mapping[str, str] | None,
    time_method: str = "nearest",
) -> np.ndarray:
    """
    Samples a field at times and places (see `sample_field`): its nearest
    value (`NaN` outside the period or extent of the field, and optionally
    interpolated in time) or (on a regular grid) its linear interpolation in
    time and space.

    Args:
        field (xarray.DataArray): The field.
        times (pandas.Series): The times of the samples.
        longitude (numpy.ndarray): The longitudes (degrees) of the samples.
        latitude (numpy.ndarray): The latitudes (degrees) of the samples.
        method (str): `"nearest"` or `"linear"`.
        dimensions (Mapping[str, str] | None): The names of the field's
            dimensions of `time`, `lat`, and `lon`, if not the defaults.
        time_method (str): The times of the nearest values: `"nearest"` or
            `"linear"`.

    Returns:
        numpy.ndarray: the values
    """
    # pylint: disable=import-outside-toplevel
    import xarray as xr

    if method not in ("nearest", "linear"):
        raise ValueError(f"method must be 'nearest' or 'linear', not {method!r}")
    dimensions = dict(dimensions or {})
    time_dim = get_dimension(field, ["time"], dimensions.get("time"))
    grid = get_grid(field, dimensions, time_dim)
    _check_method(grid, method)
    sample_times = field_times(field, time_dim, pd.Series(times))
    if method == "nearest" and time_method == "linear":
        # the nearest values at the steps before and after each time
        step, following, fraction, outside = get_time_steps(
            field, time_dim, sample_times, time_method
        )
        steps = pd.to_datetime(field[time_dim].to_numpy(), utc=True)
        before, after = (
            sample_values(
                field, pd.Series(steps[i]), longitude, latitude, method, dimensions
            )
            for i in (step, following)
        )
        fraction = fraction.reshape(-1, *[1] * (before.ndim - 1))
        values = np.where(fraction == 0, before, before + fraction * (after - before))
        values[outside] = np.nan
        return values
    if grid.kind == "regular":
        lat_dim, lon_dim = grid.dims
        steps = pd.Index(field[time_dim].to_numpy())
        if not (steps.is_monotonic_increasing or steps.is_monotonic_decreasing):
            field = field.sortby(time_dim)
        indexed, where = _regular_indexers(
            field, lat_dim, lon_dim, longitude, latitude, method, "sample"
        )
        if method == "linear":
            if indexed.dtype.kind == "b":
                # (nor are booleans, such as those of a mask)
                indexed = indexed.astype(float)
            # (times of different resolutions are not interpolated)
            sample_times = sample_times.astype("datetime64[ns]")
            indexed = indexed.assign_coords(
                {time_dim: indexed[time_dim].to_numpy().astype("datetime64[ns]")}
            )
        where[time_dim] = xr.DataArray(sample_times, dims="sample")
        if method == "linear":
            return (
                indexed.interp(where).transpose("sample", ...).to_numpy().astype(float)
            )
        values = (
            indexed.sel(where, method="nearest")
            .transpose("sample", ...)
            .to_numpy()
            .astype(float)
        )
        outside = _outside_field(
            field,
            lat_dim,
            lon_dim,
            latitude,
            _field_longitudes(field, lon_dim, longitude),
        )
    else:
        index, outside = grid.nearest(longitude, latitude)
        indexers = {
            time_dim: xr.DataArray(
                _nearest_times(field, time_dim, sample_times), dims="sample"
            )
        }
        for name, position in zip(grid.dims, grid.unravel(index)):
            indexers[name] = xr.DataArray(position, dims="sample")
        values = field.isel(indexers).transpose("sample", ...).to_numpy().astype(float)
    values[outside | _outside_period(field, time_dim, sample_times)] = np.nan
    return values
