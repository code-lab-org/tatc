"""
Geometry utility functions.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import hashlib
from typing import overload

import geopandas as gpd
import shapely
from shapely.geometry import MultiPolygon, Polygon
from shapely.geometry.base import BaseGeometry

from .._core.geometry import WGS84_GEOD
from ._polygons import split_polygon


# WGS 84 ellipsoid geodesic solver, shared across calls
def geodesic_distance(
    longitude_1: float, latitude_1: float, longitude_2: float, latitude_2: float
) -> float:
    """
    Computes the geodesic surface distance between two longitude/latitude
    points on the WGS 84 ellipsoid: the length of the shortest path
    between them that stays on the ellipsoid surface. Unlike a
    longitude/latitude-based (planar) distance, this accounts for the
    Earth's oblateness and the convergence of meridians toward the poles,
    so it remains accurate at any latitude or longitude separation
    (including antipodal-ish or antimeridian-spanning point pairs).

    Args:
        longitude_1 (float): Longitude (degrees) of the first point.
        latitude_1 (float): Latitude (degrees) of the first point.
        longitude_2 (float): Longitude (degrees) of the second point.
        latitude_2 (float): Latitude (degrees) of the second point.

    Returns:
        float: The geodesic distance (meters) between the two points.
    """
    _, _, distance = WGS84_GEOD.inv(longitude_1, latitude_1, longitude_2, latitude_2)
    return distance


def geodesic_destination(
    longitude: float, latitude: float, azimuth: float, distance: float
) -> tuple[float, float]:
    """
    Computes the longitude/latitude reached by traveling a specified
    geodesic distance from a starting point at a specified initial
    azimuth, on the WGS 84 ellipsoid.

    Args:
        longitude (float): Longitude (degrees) of the starting point.
        latitude (float): Latitude (degrees) of the starting point.
        azimuth (float): Initial azimuth (degrees, clockwise from north)
            of travel.
        distance (float): Geodesic distance (meters) to travel.

    Returns:
        tuple[float, float]: The destination (longitude, latitude), in degrees.
    """
    destination_longitude, destination_latitude, _ = WGS84_GEOD.fwd(
        longitude, latitude, azimuth, distance
    )
    return destination_longitude, destination_latitude


@overload
def project_polygon_to_elevation(polygon: Polygon, elevation: float) -> Polygon: ...


@overload
def project_polygon_to_elevation(
    polygon: MultiPolygon, elevation: float
) -> MultiPolygon: ...


def project_polygon_to_elevation(
    polygon: Polygon | MultiPolygon, elevation: float
) -> Polygon | MultiPolygon:
    """
    Assigns a fixed z-coordinate (elevation) to every coordinate of a
    polygon or multipolygon, including exterior and interior (hole) rings.
    Any existing z-coordinate is overwritten, not offset.

    Args:
        polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon to project.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid to
            assign to every coordinate.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The projected
        polygon, matching the input type.
    """
    return shapely.force_3d(shapely.force_2d(polygon), elevation)


@overload
def wrap_polygon_over_antimeridian(polygon: Polygon) -> Polygon: ...


@overload
def wrap_polygon_over_antimeridian(polygon: MultiPolygon) -> MultiPolygon: ...


def get_planar_bounds(
    mask: Polygon | MultiPolygon | None,
) -> tuple[float, float, float, float]:
    """
    Generates a tuple of bounds for a polygon mask.

    Known limitation: this method assumes `mask` lies on the planar
    (non-antimeridian-crossing) longitude domain. A mask crossing the
    antimeridian with longitude below -180 (e.g. bounds spanning
    -190 to -180, representing the same region as 170 to 180) only has
    its max_longitude corrected to 180; min_longitude is left unadjusted,
    so the resulting bounds do not coherently describe such a mask.
    Fully supporting antimeridian-crossing masks can be achieved by
    pre-processing the geometry (e.g. via `split_polygon`).

    Args:
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon | None):
            Geometric shape using WGS84 (EPSG:4326)
            geodetic coordinates in a Polygon or MultiPolygon.

    Returns:
        tuple[float, float, float, float]: min longitude (degrees),
            min latitude (degrees), max longitude (degrees), max latitude (degrees)
    """
    if isinstance(mask, (Polygon, MultiPolygon)):
        if not mask.is_valid:
            raise ValueError("Mask is not a valid Polygon or MultiPolygon.")
        total_bounds = mask.bounds
    else:
        total_bounds = [-180, -90, 180, 90]
    min_longitude = total_bounds[0]
    min_latitude = total_bounds[1]
    max_longitude = 180 if total_bounds[2] == -180 else total_bounds[2]
    max_latitude = total_bounds[3]
    return (min_longitude, min_latitude, max_longitude, max_latitude)


def normalize_geometry(
    geometry: Polygon | MultiPolygon | gpd.GeoDataFrame,
) -> gpd.GeoDataFrame:
    """
    Normalize geometry to a GeoDataFrame with antimeridian wrapping.

    Args:
        geometry (shapely.geometry.Polygon | shapely.geometry.MultiPolygon |
            geopandas.GeoDataFrame): The geometry to normalize.

    Returns:
        geopandas.GeoDataFrame: The normalized geometry.
    """
    if isinstance(geometry, (Polygon, MultiPolygon)):
        if not geometry.is_valid:
            raise ValueError("Geometry is not a valid Polygon or MultiPolygon.")
        geometry = gpd.GeoDataFrame(geometry=gpd.GeoSeries([geometry]), crs="EPSG:4326")
    elif isinstance(geometry, gpd.GeoSeries):
        geometry = gpd.GeoDataFrame(geometry=geometry, crs="EPSG:4326")
    if isinstance(geometry, gpd.GeoDataFrame):
        geometry["geometry"] = geometry.apply(
            lambda r: split_polygon(r.geometry),
            axis=1,
        )
    return geometry


def hash_geometry(geometry: BaseGeometry) -> str:
    """
    Computes a compact hash of a geometry, to identify it (for example, the
    region of interest of an observation) without storing it: the first 16
    hexadecimal digits (64 bits) of the BLAKE2b digest of its normalized
    well-known binary (little-endian, with z coordinates, which are zero if
    missing). Geometries with the same normalized coordinates have the same
    hash, regardless of the order of their vertices, rings, or parts, and a
    geometry without z coordinates has the same hash as at zero elevation.

    Args:
        geometry (shapely.geometry.base.BaseGeometry): The geometry.

    Returns:
        str: The hash, as 16 hexadecimal digits.
    """
    return hashlib.blake2b(
        shapely.to_wkb(shapely.normalize(shapely.force_3d(geometry)), byte_order=1),
        digest_size=8,
    ).hexdigest()
