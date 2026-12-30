"""
Methods to sample fields as wide-field radiometers measure them (see
`tatc.analysis.sample_field`, `method="radiometer"`): the mean of the
field's cells seen from each satellite, weighted as by a radiometer with a
cosine response viewing a Lambertian surface.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from .. import constants
from .._core.ellipsoid import geodetic_to_rectangular
from ..utils._grids import FieldGrid, unit_vectors
from ._fields import (
    check_dimensions,
    coordinate_extent,
    field_times,
    get_dimension,
    get_grid,
    get_slice,
    get_time_steps,
)

_LATITUDE_MARGIN = 1.0
"""The latitudes (degrees) beyond the reach of a view (a central angle on a
sphere) at which to look for its cells, as their latitudes are geodetic."""

_GLOBAL_AREA = 0.99
"""The least share of the Earth's surface that the cells of a grid (other
than a regular one) cover to be taken as global."""


def _get_satellites(
    observations: gpd.GeoDataFrame,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the longitudes, latitudes (degrees, geodetic), and altitudes
    (meters, above the WGS 84 ellipsoid) of the satellites of observations,
    as the points of their geometries (see `collect_orbit_track`).
    """
    if observations.crs is not None and not observations.crs.is_geographic:
        raise ValueError(
            "a radiometer needs the satellites' geodetic positions (in "
            + f"EPSG:4326, see collect_orbit_track), not {observations.crs}"
        )
    geometry = observations.geometry.to_numpy()
    if not np.all(shapely.get_type_id(geometry) == 0) or not np.all(
        shapely.has_z(geometry)
    ):
        raise ValueError(
            "a radiometer needs the satellites' positions as points with "
            + "altitudes (meters, as z), as collect_orbit_track gives"
        )
    longitude = shapely.get_x(geometry).astype(float)
    latitude = shapely.get_y(geometry).astype(float)
    altitude = shapely.get_z(geometry).astype(float)
    if not np.all(np.isfinite(altitude) & (altitude > 0)):
        raise ValueError("a radiometer needs satellites above the ellipsoid")
    return longitude, latitude, altitude


def _get_reach(distance: np.ndarray, field_of_view: float | None) -> np.ndarray:
    """
    Gets the reach of each satellite's view (degrees of latitude) at its
    distance (meters) from the Earth's center: the central angle to its
    horizon (or to the edge of its field of view) on a sphere of the Earth's
    polar radius, which reaches farthest, and a margin.
    """
    ratio = distance / constants.EARTH_POLAR_RADIUS
    reach = np.arccos(np.clip(1 / ratio, -1, 1))
    if field_of_view is not None:
        half = np.radians(field_of_view / 2)
        sine = ratio * np.sin(half)
        reach = np.where(sine < 1, np.arcsin(np.minimum(sine, 1)) - half, reach)
    return np.degrees(reach) + _LATITUDE_MARGIN


def _is_global(grid: FieldGrid, areas: np.ndarray) -> bool:
    """
    Gets whether a grid covers the globe: a regular grid whose latitudes
    reach the poles and whose longitudes go around (within half a spacing),
    or another whose cells cover nearly all the Earth's surface.
    """
    if grid.kind == "regular":
        low, high = coordinate_extent(grid.latitude)
        west, east = coordinate_extent(grid.longitude)
        return low <= -90 + 1e-9 and high >= 90 - 1e-9 and east - west >= 360 - 1e-9
    return float(np.nansum(areas)) >= _GLOBAL_AREA * constants.EARTH_SURFACE_AREA


class _View:  # pylint: disable=too-many-instance-attributes,too-few-public-methods
    """
    The cells of a grid in the order in which the views of radiometers sum
    them, with their positions, normals, and areas (zero without an area):
    of a regular grid, by rows of latitude and then by longitude, so that a
    view sums the cells of the rows that it reaches within the longitudes of
    its cap; of others, by latitude, so that a view sums the cells of the
    band of latitudes that it reaches.

    Args:
        grid (FieldGrid): The grid of the field.
        areas (numpy.ndarray): The areas of its cells (square meters).
        longitude (numpy.ndarray): The longitudes (degrees) of the satellites.
        latitude (numpy.ndarray): The latitudes (degrees) of the satellites.
        reach (numpy.ndarray): The reach of their views (degrees).
    """

    def __init__(
        self,
        grid: FieldGrid,
        areas: np.ndarray,
        longitude: np.ndarray,
        latitude: np.ndarray,
        reach: np.ndarray,
    ):
        self.regular = grid.kind == "regular"
        self.reach = reach
        cell_latitude, cell_longitude = grid.cells()
        areas = np.where(np.isfinite(areas) & (areas > 0), areas, 0.0)
        if self.regular:
            rows = np.argsort(grid.latitude, kind="stable")
            columns = np.argsort(grid.longitude, kind="stable")
            self.order = (rows[:, None] * len(columns) + columns[None, :]).ravel()
            self.row_latitude = grid.latitude[rows].astype(float)
            self.row_start = np.arange(len(rows) + 1, dtype=np.int64) * len(columns)
            self.cell_longitude = np.tile(
                grid.longitude[columns].astype(float), len(rows)
            )
            self.position = np.column_stack(
                [grid.to_field_longitudes(longitude), latitude]
            )
            self.bounds = np.vstack(
                [
                    np.searchsorted(self.row_latitude, latitude - reach, side="left"),
                    np.searchsorted(self.row_latitude, latitude + reach, side="right"),
                ]
            ).astype(np.int64)
        else:
            usable = np.flatnonzero(
                np.isfinite(cell_latitude) & np.isfinite(cell_longitude) & (areas > 0)
            )
            self.order = usable[np.argsort(cell_latitude[usable], kind="stable")]
            sorted_latitude = cell_latitude[self.order]
            self.bounds = np.vstack(
                [
                    np.searchsorted(sorted_latitude, latitude - reach, side="left"),
                    np.searchsorted(sorted_latitude, latitude + reach, side="right"),
                ]
            ).astype(np.int64)
        self.cells = np.ascontiguousarray(
            geodetic_to_rectangular(
                cell_longitude[self.order], cell_latitude[self.order]
            ).T
        )
        self.normals = unit_vectors(
            cell_longitude[self.order], cell_latitude[self.order]
        )
        self.areas = areas[self.order]

    def sums(  # pylint: disable=too-many-positional-arguments
        self,
        group: np.ndarray,
        satellite: np.ndarray,
        up: np.ndarray,
        values: np.ndarray,
        shares: np.ndarray,
        cos_limit: float,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Sums the cells seen by a group of the satellites (by position), see
        `compute_radiometer_band_sums`.
        """
        # pylint: disable=import-outside-toplevel
        from ._radiometer_kernel import (
            compute_radiometer_band_sums,
            compute_radiometer_row_sums,
        )

        bounds = np.ascontiguousarray(self.bounds[:, group])
        if self.regular:
            return compute_radiometer_row_sums(
                satellite,
                up,
                np.ascontiguousarray(self.position[group]),
                self.reach[group],
                bounds,
                self.row_latitude,
                self.row_start,
                self.cell_longitude,
                self.cells,
                self.normals,
                self.areas,
                values,
                shares,
                cos_limit,
            )
        return compute_radiometer_band_sums(
            satellite,
            up,
            bounds[0],
            bounds[1],
            self.cells,
            self.normals,
            self.areas,
            values,
            shares,
            cos_limit,
        )


def sample_radiometer(  # pylint: disable=too-many-locals,too-many-positional-arguments
    observations: gpd.GeoDataFrame,
    field: Any,
    times: pd.Series,
    time_method: str,
    min_valid_fraction: float,
    dimensions: Mapping[str, str],
    field_of_view: float | None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Samples a field as wide-field radiometers measure it (see
    `sample_field`): at each satellite's position, the mean of the cells
    that it sees, weighted by the cosines of their emission and viewing
    angles over the square of their distance and by their areas, and the
    share of that weight on cells with values (times the share of the view
    within the extent of the field, see below; `NaN` below
    `min_valid_fraction`).

    The cells (at their geodetic latitudes and longitudes on the WGS 84
    ellipsoid) are seen if the satellite is above their horizontal planes
    and within half the field of view of its nadir (along its geodetic
    normal). The share of a view within the extent of a field that does not
    cover the globe is the sum of the weights of the field's cells that it
    sees relative to the integral of the weights over the view (pi times the
    square of the sine of the half angle that it subtends, on a sphere of the
    distance to the ellipsoid below the satellite), at most 1.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the values, and the share of
            each sample's weight on cells with values
    """
    time_dim = get_dimension(field, ["time"], dimensions.get("time"))
    grid = get_grid(field, dimensions, time_dim)
    check_dimensions(field, grid, time_dim)
    longitude, latitude, altitude = _get_satellites(observations)
    satellite = np.ascontiguousarray(
        geodetic_to_rectangular(longitude, latitude, altitude).T
    )
    up = unit_vectors(longitude, latitude)
    distance = np.linalg.norm(satellite, axis=1)
    reach = _get_reach(distance, field_of_view)
    areas = grid.cell_areas(field)
    cos_limit = 0.0 if field_of_view is None else np.cos(np.radians(field_of_view / 2))
    view = _View(grid, areas, longitude, latitude, reach)
    step, following, fraction, outside = get_time_steps(
        field, time_dim, field_times(field, time_dim, times), time_method
    )
    count = len(observations)
    total, weight_sum, cell_sum = np.zeros(count), np.zeros(count), np.zeros(count)
    for first_step in np.unique(step[~outside]):
        group = np.flatnonzero((step == first_step) & ~outside)
        slices = [get_slice(field, grid, time_dim, first_step)[view.order]]
        shares = [1 - fraction[group]]
        if np.any(fraction[group] > 0):
            slices.append(
                get_slice(field, grid, time_dim, following[group[0]])[view.order]
            )
            shares.append(fraction[group])
        total[group], weight_sum[group], cell_sum[group] = view.sums(
            group,
            satellite[group],
            up[group],
            np.ascontiguousarray(np.stack(slices)),
            np.ascontiguousarray(np.column_stack(shares)),
            cos_limit,
        )
    inside = np.ones(count)
    if not _is_global(grid, areas):
        # the integral of the weights over the view, on a sphere below
        below = np.linalg.norm(geodetic_to_rectangular(longitude, latitude), axis=0)
        half = np.arcsin(np.clip(below / distance, 0, 1))
        if field_of_view is not None:
            half = np.minimum(half, np.radians(field_of_view / 2))
        inside = np.minimum(1.0, cell_sum / (np.pi * np.sin(half) ** 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        value = np.where(weight_sum > 0, total / weight_sum, np.nan)
        share = inside * np.where(cell_sum > 0, weight_sum / cell_sum, 0.0)
    value[outside] = np.nan
    share[outside] = 0.0
    with np.errstate(invalid="ignore"):
        value[(share < min_valid_fraction) | ~np.isfinite(value)] = np.nan
    return value, share
