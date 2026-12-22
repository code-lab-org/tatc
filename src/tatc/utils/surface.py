"""
Surface utility functions.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import numpy as np
import numpy.typing as npt

from .. import constants
from ._grids import continuous_longitudes


def compute_number_samples(distance: float) -> int:
    """
    Compute the number of global samples required to achieve a typical
    sample distance (meters) assuming equal spacing, by dividing the
    Earth's surface area (assuming a mean sphere) by the area of a
    spherical cap whose angular radius corresponds to half the sample
    distance. The result is truncated (not rounded), so the achieved
    average sample spacing is always at least the requested distance,
    never less. Requires distance > 0.

    Args:
        distance (float): The typical distance between samples (meters).

    Returns:
        int: The number of global samples.
    """
    if distance <= 0:
        raise ValueError("distance must be positive, got " + str(distance))
    # compute the angular distance of each sample (assuming mean sphere)
    theta = distance / constants.EARTH_MEAN_RADIUS
    # compute the distance from the center of earth to conic plane (assuming sphere)
    radius = constants.EARTH_MEAN_RADIUS * np.cos(theta / 2)
    # compute the distance from the conic plane to the surface (assuming sphere)
    height = constants.EARTH_MEAN_RADIUS - radius
    # compute the sperical cap area covered by the sample (assuming sphere)
    # https://en.wikipedia.org/wiki/Spherical_cap
    sample_area = 2 * np.pi * constants.EARTH_MEAN_RADIUS * height
    # return the fraction of earth-to-sample area
    return int(constants.EARTH_SURFACE_AREA / sample_area)


def _coordinate_edges(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the lower and upper edges of cells centered at coordinate values (in
    any order): the midpoints to their neighbors (in sorted order), and half a
    spacing beyond the outer values (half a degree for a single value).
    """
    values = np.asarray(values, dtype=float)
    if len(values) < 2:
        return values - 0.5, values + 0.5
    order = np.argsort(values, kind="stable")
    ordered = values[order]
    middle = (ordered[1:] + ordered[:-1]) / 2
    edges = np.concatenate(
        [
            [ordered[0] - (ordered[1] - ordered[0]) / 2],
            middle,
            [ordered[-1] + (ordered[-1] - ordered[-2]) / 2],
        ]
    )
    lower, upper = np.empty(len(values)), np.empty(len(values))
    lower[order], upper[order] = edges[:-1], edges[1:]
    return lower, upper


def compute_cell_areas(latitude: npt.ArrayLike, longitude: npt.ArrayLike) -> np.ndarray:
    """
    Compute the areas (square meters) of the cells of a regular grid on
    Earth's mean sphere, each bounded by the midpoints to its neighboring
    latitudes and longitudes (and half a spacing beyond the outer ones, with
    latitudes within the poles, and longitudes contiguous across the
    antimeridian, as of a regional grid of longitudes from -180 to 180 that
    crosses it): exactly, the area of a cell between
    latitudes `lat0` and `lat1` and longitudes a step `dlon` apart is
    `R**2 * dlon * (sin(lat1) - sin(lat0))`, of mean radius `R`.

    Args:
        latitude (numpy.typing.ArrayLike): The latitudes (degrees) of the
            cells' centers, in any order.
        longitude (numpy.typing.ArrayLike): The longitudes (degrees) of the
            cells' centers, in any order.

    Returns:
        numpy.ndarray: the area of each cell, by latitude (rows) and
            longitude (columns)
    """
    lat_lower, lat_upper = (
        np.radians(np.clip(edge, -90, 90))
        for edge in _coordinate_edges(np.ravel(latitude))
    )
    lon_lower, lon_upper = _coordinate_edges(continuous_longitudes(np.ravel(longitude)))
    band = np.abs(np.sin(lat_upper) - np.sin(lat_lower))
    width = np.radians(np.abs(lon_upper - lon_lower))
    return constants.EARTH_MEAN_RADIUS**2 * band[:, None] * width[None, :]
