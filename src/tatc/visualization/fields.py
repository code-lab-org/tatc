"""
Gridded layers of maps of TAT-C results (with matplotlib and cartopy,
optional dependencies imported when a map is drawn): fields (such as a
variable of a nature run, within the footprints that observe it) and the
density of samples (such as of radio occultations), in cells of longitude
and latitude, drawn on map axes (see `tatc.visualization.maps.create_map`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry.base import BaseGeometry

from ._common import get_positions, import_cartopy_crs, to_geographic
from ._layers import add_colorbar, get_norm
from .maps import create_map

_LONGITUDES = ("lon", "longitude")
"""The names of the longitude coordinates of fields (degrees)."""

_LATITUDES = ("lat", "latitude")
"""The names of the latitude coordinates of fields (degrees)."""


def _numbers(values: Any) -> np.ndarray:
    """
    Gets numbers of an array, without those masked (as of a variable of a
    netCDF file, whose masked values are a large number).
    """
    values = np.ma.asarray(values)
    if values.dtype.kind in "mM":
        raise ValueError("a field of durations or times needs numbers of a unit")
    return values.astype(float).filled(np.nan)


def _fill_coordinates(
    longitudes: np.ndarray, latitudes: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Fills the missing coordinates of a curvilinear grid (as beyond the disk of
    the Earth that a geostationary satellite views) with those of the last
    cell along its row, or else its column, that has them.
    """
    missing = ~(np.isfinite(longitudes) & np.isfinite(latitudes))
    if missing.all():
        raise ValueError("the field has no longitudes and latitudes")
    filled = (
        pd.DataFrame(np.where(missing, np.nan, coordinates))
        .ffill(axis=1)
        .bfill(axis=1)
        .ffill()
        .bfill()
        .to_numpy()
        for coordinates in (longitudes, latitudes)
    )
    return tuple(filled)


def _coordinate(field: Any, names: Sequence[str]) -> str:
    """Gets the name of a coordinate of a data array (such as a longitude)."""
    for name in names:
        # (a dimension without coordinates has none, of which xarray counts)
        if name in field.coords:
            return name
    raise ValueError(
        f"the field has no coordinate named any of {list(names)} (in degrees; "
        "give the longitudes and latitudes of other coordinates)"
    )


def _is_within(
    region: BaseGeometry, longitudes: np.ndarray, latitudes: np.ndarray
) -> np.ndarray:
    """
    Finds the places (longitudes and latitudes, degrees) in a region or on its
    boundary (such as at a pole, or the antimeridian where it is split),
    whatever the turn of the longitudes of either.
    """
    longitudes = (longitudes + 180) % 360 - 180
    within = np.zeros(longitudes.shape, dtype=bool)
    if region.is_empty:
        return within
    shapely.prepare(region)
    west, _, east, _ = region.bounds
    for turn in range(
        int(np.floor((west - 180) / 360)) + 1, int(np.floor((east + 180) / 360)) + 1
    ):
        within |= shapely.intersects_xy(region, longitudes + 360 * turn, latitudes)
    return within


def _field_grid(
    field: Any,
    longitudes: Any,
    latitudes: Any,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the values of a field (latitude by longitude) and its coordinates:
    of a data array (such as of xarray, with its coordinates) or of values
    with given coordinates.
    """
    if hasattr(field, "dims") and longitudes is None and latitudes is None:
        lon = _coordinate(field, _LONGITUDES)
        lat = _coordinate(field, _LATITUDES)
        if field[lon].ndim == 2:
            # a curvilinear grid: coordinates of the dimensions of the field
            if field.ndim != 2 or set(field[lon].dims) != set(field.dims):
                raise ValueError(
                    f"the field has dimensions {list(field.dims)} besides those "
                    "of its longitudes and latitudes (select one value of each)"
                )
            return (
                _numbers(field.values),
                _numbers(field[lon].transpose(*field.dims).values),
                _numbers(field[lat].transpose(*field.dims).values),
            )
        extra = [dim for dim in field.dims if dim not in (lon, lat)]
        if extra:
            raise ValueError(
                f"the field has dimensions {extra} besides longitude and "
                "latitude (select one value of each)"
            )
        field = field.transpose(lat, lon)
        return (
            _numbers(field.values),
            _numbers(field[lon].values),
            _numbers(field[lat].values),
        )
    if longitudes is None or latitudes is None:
        raise ValueError("a field of values needs its longitudes and latitudes")
    values, lon, lat = _numbers(field), _numbers(longitudes), _numbers(latitudes)
    if lon.ndim == 1 and lat.ndim == 1:
        shape = (len(lat), len(lon))
    else:  # of a curvilinear grid
        shape = lon.shape if lon.shape == lat.shape else None
    if values.ndim != 2 or values.shape != shape:
        raise ValueError(
            "a field needs a value of each latitude (rows) and longitude (columns), "
            "or two-dimensional longitudes and latitudes of its shape"
        )
    return values, lon, lat


def plot_field(
    field: Any,
    longitudes: Sequence[float] | np.ndarray | None = None,
    latitudes: Sequence[float] | np.ndarray | None = None,
    *,
    within: BaseGeometry | Sequence | gpd.GeoDataFrame | gpd.GeoSeries | None = None,
    cmap: Any = "viridis",
    vmin: float | None = None,
    vmax: float | None = None,
    norm: Any = None,
    label: str | None = None,
    colorbar: bool = True,
    ax: Any = None,
    **kwargs,
) -> Any:
    """
    Plots a gridded field on a map (such as a variable of a nature run at a
    time), optionally only within geometries (such as the footprints of the
    observations of a period, to show what they observe).

    Args:
        field (xarray.DataArray | numpy.ndarray): The field (its missing or
            masked values are not shown): a data array
            with coordinates of longitude and latitude in degrees (named
            `lon` or `longitude`, and `lat` or `latitude`; of its two
            dimensions, or two-dimensional, of a curvilinear grid) and no
            other dimensions, or values by latitude (rows) and longitude
            (columns), with given coordinates (of other names or units, as
            given in degrees).
        longitudes (Sequence[float] | numpy.ndarray | None): The longitudes
            (degrees) of the columns of values, or `None` for those of a
            data array.
        latitudes (Sequence[float] | numpy.ndarray | None): The latitudes
            (degrees) of the rows of values, or `None` for those of a data
            array.
        within (shapely.Geometry | Sequence | geopandas.GeoDataFrame | None):
            The geometries within which (by the centers of its cells, also
            on their boundaries) the field is shown (in longitude and
            latitude, or a projected coordinate system of a data frame), or
            `None` for all of it.
        cmap (str | matplotlib.colors.Colormap): The colors of values.
        vmin (float | None): The value of the first color, or `None` for the
            least value.
        vmax (float | None): The value of the last color, or `None` for the
            greatest value.
        norm (matplotlib.colors.Normalize | None): The normalization of
            values to colors, instead of `vmin` and `vmax`.
        label (str | None): The label of the colorbar, or `None` for the
            name of a data array.
        colorbar (bool): `True` to add a colorbar.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            a new map of the globe (see `create_map`).
        **kwargs: The styles of the mesh (such as `alpha`), as of
            `matplotlib.axes.Axes.pcolormesh`.

    Returns:
        cartopy.mpl.geoaxes.GeoAxes: the map axes
    """
    if label is None and getattr(field, "name", None) is not None:
        label = str(field.name)
    values, lon, lat = _field_grid(field, longitudes, latitudes)
    if lon.ndim == 2:
        located = np.isfinite(lon) & np.isfinite(lat)
        if not located.all():
            values = np.where(located, values, np.nan)
            lon, lat = _fill_coordinates(lon, lat)
    if within is not None:
        if isinstance(within, (gpd.GeoDataFrame, gpd.GeoSeries)):
            within = to_geographic(within).geometry.to_numpy()
        elif isinstance(within, BaseGeometry):
            within = [within]
        within = shapely.force_2d(np.asarray(within, dtype=object))
        invalid = ~shapely.is_valid(within) & ~shapely.is_missing(within)
        within[invalid] = shapely.make_valid(within[invalid])
        region = shapely.union_all(within)
        grid_lon, grid_lat = (lon, lat) if lon.ndim == 2 else np.meshgrid(lon, lat)
        values = np.where(_is_within(region, grid_lon, grid_lat), values, np.nan)
    ax = create_map() if ax is None else ax
    # longitudes are drawn as given (cartopy draws those beyond 180 degrees,
    # such as of [0, 360), in place)
    values = np.ma.masked_invalid(values)
    if norm is None:
        norm = get_norm(values.filled(np.nan), vmin, vmax, None)
    ax.pcolormesh(
        lon,
        lat,
        values,
        cmap=cmap,
        norm=norm,
        shading="auto",
        transform=import_cartopy_crs().PlateCarree(),
        **kwargs,
    )
    if colorbar:
        add_colorbar(ax, cmap, norm, label)
    return ax


def _edges(low: float, high: float, size: float) -> np.ndarray:
    """
    Gets the edges of cells of a size from a bound to another, the last of
    which ends at the bound (and may be smaller, if the size does not divide
    the span).
    """
    count = max(int(np.ceil((high - low) / size - 1e-9)), 1)
    return np.minimum(low + size * np.arange(count + 1), high)


def plot_density(
    observations: gpd.GeoDataFrame,
    *,
    cell_size: float = 5.0,
    latitudes: tuple[float, float] = (-90.0, 90.0),
    duration: timedelta | None = None,
    cmap: Any = "viridis",
    vmax: float | None = None,
    label: str | None = None,
    colorbar: bool = True,
    ax: Any = None,
    **kwargs,
) -> Any:
    """
    Plots the density of observations on a map: the number of observations
    (such as radio occultations or limb soundings, at their `position`, or
    else at their points) in cells of equal longitude and latitude, or their
    number per day over a duration.

    Args:
        observations (geopandas.GeoDataFrame): The observations.
        cell_size (float): The size (degrees of longitude and latitude) of
            the cells (the last of which, at 180 degrees of longitude or the
            greatest latitude, is smaller if it does not divide the span).
        latitudes (tuple[float, float]): The least and greatest latitudes
            (degrees) of the cells.
        duration (datetime.timedelta | None): The duration of the
            observations, to show their number per day, or `None` to show
            their number.
        cmap (str | matplotlib.colors.Colormap): The colors of the density.
        vmax (float | None): The density of the last color, or `None` for
            the greatest.
        label (str | None): The label of the colorbar, or `None` for the
            number of samples (per day).
        colorbar (bool): `True` to add a colorbar.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            a new map of the globe (see `create_map`).
        **kwargs: The styles of the mesh (such as `alpha`), as of
            `matplotlib.axes.Axes.pcolormesh`.

    Returns:
        cartopy.mpl.geoaxes.GeoAxes: the map axes
    """
    if cell_size <= 0:
        raise ValueError(f"cell_size must be positive, not {cell_size}")
    if duration is not None and duration <= timedelta(0):
        raise ValueError(f"duration must be positive, not {duration}")
    south, north = latitudes
    if not -90 <= south < north <= 90:
        raise ValueError(f"latitudes must increase within [-90, 90], not {latitudes}")
    longitudes, lats = get_positions(observations)
    ax = create_map() if ax is None else ax
    lon_edges = _edges(-180.0, 180.0, cell_size)
    lat_edges = _edges(south, north, cell_size)
    counts, _, _ = np.histogram2d(
        (longitudes + 180) % 360 - 180, lats, bins=(lon_edges, lat_edges)
    )
    density = counts.T
    if duration is not None:
        density = density / (duration / timedelta(days=1))
    if label is None:
        label = "Samples per day" if duration is not None else "Samples"
    norm = get_norm(density, 0.0, vmax, None)
    ax.pcolormesh(
        lon_edges,
        lat_edges,
        density,
        cmap=cmap,
        norm=norm,
        transform=import_cartopy_crs().PlateCarree(),
        **kwargs,
    )
    if colorbar:
        add_colorbar(ax, cmap, norm, label)
    return ax
