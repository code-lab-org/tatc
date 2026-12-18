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


def unwrap_longitudes(longitude: Any) -> np.ndarray:
    """
    Gets longitudes (degrees, in any order) made contiguous across the
    antimeridian (or the prime meridian): if the widest gap between them, in
    sorted order, is wider than the gap around the globe from the last to the
    first (which is positive, so not of longitudes that go around the globe),
    those west of it move 360 degrees east, as of a regional grid of
    longitudes from -180 to 180 (or 0 to 360) that crosses it.

    Args:
        longitude (numpy.typing.ArrayLike): The longitudes (degrees).

    Returns:
        numpy.ndarray: the longitudes, contiguous, in the same order
    """
    values = np.array(longitude, dtype=float).ravel()
    if len(values) < 2:
        return values
    order = np.argsort(values, kind="stable")
    gaps = np.diff(values[order])
    widest = int(np.argmax(gaps))
    around = values[order[0]] + 360 - values[order[-1]]
    if gaps[widest] > around > 0:
        values[order[: widest + 1]] += 360
    return values
