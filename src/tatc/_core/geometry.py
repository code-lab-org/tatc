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


def hash_geometries(geometries: Any) -> list[str]:
    """
    Computes the compact hash of each of many geometries, equal to
    `hash_geometry` of each but with the geometry operations vectorized.

    Args:
        geometries (Any): The geometries (an array-like of shapely geometries,
            such as a `geopandas.GeoSeries`).

    Returns:
        list[str]: The hashes, each as 16 hexadecimal digits.
    """
    wkb = shapely.to_wkb(
        shapely.normalize(shapely.force_3d(np.asarray(geometries))), byte_order=1
    )
    return [hashlib.blake2b(b, digest_size=8).hexdigest() for b in wkb]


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
