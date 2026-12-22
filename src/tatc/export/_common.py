"""
Helpers shared by the exporters: the places and the values of observations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely


def check_columns(observations: pd.DataFrame, columns: Iterable[str]) -> None:
    """Checks that observations have columns, and raises a `ValueError` if not."""
    missing = [column for column in columns if column not in observations.columns]
    if missing:
        raise ValueError(f"the observations have no columns {missing}")


def get_places(
    observations: gpd.GeoDataFrame,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the longitude and latitude (degrees) of each observation (of its
    point, or a point on the surface of its region), and its height (meters,
    the z-coordinate of a point, or `NaN`). Each is `NaN` for a missing or
    empty geometry. Geometries of other coordinate reference systems are
    converted to longitudes and latitudes.
    """
    series = gpd.GeoSeries(observations.geometry)
    if series.crs is not None:
        series = series.to_crs("EPSG:4326")
    geometry = np.array(series, dtype=object)
    is_region = shapely.get_type_id(geometry) != shapely.GeometryType.POINT
    if np.any(is_region):
        geometry[is_region] = shapely.point_on_surface(geometry[is_region])
    places = np.full((len(geometry), 3), np.nan)
    known = ~(shapely.is_missing(geometry) | shapely.is_empty(geometry))
    places[known] = shapely.get_coordinates(geometry[known], include_z=True)
    places[is_region, 2] = np.nan
    return places[:, 0], places[:, 1], places[:, 2]


def is_duration(observations: pd.DataFrame, column: str) -> bool:
    """Gets whether a column holds durations (exported in seconds)."""
    return pd.api.types.is_timedelta64_dtype(observations[column])


def get_values(observations: pd.DataFrame, column: str) -> np.ndarray:
    """
    Gets the values of a column as floats, `NaN` where missing, with
    durations in seconds. Raises a `ValueError` if they are not numbers.
    """
    values = observations[column]
    if is_duration(observations, column):
        return values.dt.total_seconds().to_numpy(dtype=float)
    if not pd.api.types.is_datetime64_any_dtype(values):
        try:
            return values.to_numpy(dtype=float, na_value=np.nan)
        except (TypeError, ValueError):
            pass
    raise ValueError(
        f"column {column!r} ({values.dtype}) must have numbers or durations"
    )
