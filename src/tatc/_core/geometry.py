"""
Geometry shared by TAT-C's subpackages: the WGS 84 geodesic calculator, compact
hashes of geometries, and the coordinates of points.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import hashlib
from typing import Any

import numpy as np
import shapely
from pyproj import Geod
from shapely.geometry import Point

WGS84_GEOD = Geod(ellps="WGS84")


def hash_geometries(geometries: Any) -> np.ndarray:
    """
    Computes the compact hash of each of many geometries (see
    `tatc.utils.hash_geometry`), with the geometry operations vectorized.
    Negative zero coordinates have the same hash as (equal) positive ones.

    Args:
        geometries (Any): The geometries (an array-like of shapely geometries,
            such as a `geopandas.GeoSeries`).

    Returns:
        numpy.ndarray: The hashes, each as 16 hexadecimal digits (objects,
            as pandas would read a list of none as numbers).
    """
    values = shapely.force_3d(np.asarray(geometries))
    coordinates = shapely.get_coordinates(values, include_z=True)
    if np.any(np.signbit(coordinates) & (coordinates == 0)):
        # adding zero makes negative zeros positive
        values = shapely.set_coordinates(values, coordinates + 0.0)
    wkb = shapely.to_wkb(shapely.normalize(values), byte_order=1)
    return np.array(
        [hashlib.blake2b(b, digest_size=8).hexdigest() for b in wkb], dtype=object
    )


def get_point_coordinates(point: Any) -> tuple[float, float, float]:
    """
    Gets the geodetic coordinates of a point: either a TAT-C `Point` (or a
    subclass, such as `GroundStation`) or a shapely `Point`, whose x, y, and
    (optional) z coordinates are its longitude (degrees), latitude
    (degrees), and elevation (meters) in the WGS 84 coordinate system.

    Args:
        point (tatc.schemas.Point | shapely.geometry.Point): The point.

    Returns:
        tuple[float, float, float]: the longitude (degrees), latitude
            (degrees), and elevation (meters)
    """
    if isinstance(point, Point):
        if point.is_empty:
            raise ValueError("Point is empty.")
        longitude, latitude = point.x, point.y
        elevation = point.z if point.has_z else 0.0
        if not -90 <= latitude <= 90:
            raise ValueError(f"Point latitude {latitude} is not within [-90, 90].")
        return float(longitude), float(latitude), float(elevation)
    return float(point.longitude), float(point.latitude), float(point.elevation)
