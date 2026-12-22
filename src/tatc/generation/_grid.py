"""
Internal helpers shared by the points and cells generation modules: masks,
regular grids of longitude and latitude, and data frames of points and cells.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import shapely
from shapely.geometry import MultiPolygon, Polygon, box

from ..constants import EARTH_MEAN_RADIUS
from .._core.geometry import hash_geometries
from ..utils._polygons import convert_collection_to_polygon, split_polygon

Mask = Polygon | MultiPolygon | gpd.GeoSeries | gpd.GeoDataFrame
"""The types of masks that generators take."""

Bounds = tuple[float, float, float, float]
"""Bounds (min longitude, min latitude, max longitude, max latitude) in degrees."""

GLOBAL_BOUNDS: Bounds = (-180.0, -90.0, 180.0, 90.0)

# share of a cell (or of the spacing of a grid) that is only rounding error
_TOLERANCE = 1e-9


def _unproject(geometry: gpd.GeoSeries) -> npt.NDArray[np.object_]:
    """
    Converts polygons to WGS84 (EPSG:4326) coordinates. Those of a projection
    are straight in it, so their edges are divided into short segments, and
    are split where they cross the antimeridian or encircle a pole.
    """
    if geometry.crs is None:
        return geometry.to_numpy()
    if geometry.crs.is_geographic:
        return geometry.to_crs("EPSG:4326").to_numpy()
    bounds = geometry.bounds
    extent = np.maximum(bounds.maxx - bounds.minx, bounds.maxy - bounds.miny)
    # (empty polygons have no extent)
    segments = np.where(extent > 0, extent / 64, 1.0)
    geometry = gpd.GeoSeries(
        shapely.segmentize(shapely.force_2d(geometry.to_numpy()), segments),
        crs=geometry.crs,
    ).to_crs("EPSG:4326")
    return np.array([split_polygon(polygon) for polygon in geometry], dtype=object)


def resolve_mask(
    mask: Mask | None, clip_poles: bool = True
) -> Polygon | MultiPolygon | None:
    """
    Gets a mask as one polygon of longitudes and latitudes (degrees), without
    elevations, prepared for repeated predicates.

    Args:
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon |
            geopandas.GeoSeries | geopandas.GeoDataFrame | None): The mask.
            The polygons of a series or data frame are combined, after
            conversion to WGS84 (EPSG:4326) coordinates.
        clip_poles (bool): Whether to leave out the parts of the mask beyond
            90 degrees latitude, where there are no points or cells.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon | None: the mask

    Raises:
        TypeError: if the mask is not of polygons.
        ValueError: if the mask is not valid.
    """
    if mask is None:
        return None
    if isinstance(mask, (gpd.GeoSeries, gpd.GeoDataFrame)):
        geometry = mask.geometry.dropna()
        parts = geometry.to_numpy()
    else:
        geometry = None
        parts = np.array([mask], dtype=object)
    for part in parts:
        if not isinstance(part, (Polygon, MultiPolygon)):
            raise TypeError(
                "Mask must be a Polygon or MultiPolygon, or a GeoSeries or "
                + f"GeoDataFrame of them, got {type(part).__name__}"
                + ("." if geometry is None else f" in a {type(mask).__name__}.")
            )
    if geometry is not None and shapely.is_valid(parts).all():
        parts = _unproject(geometry)
    if not shapely.is_valid(parts).all():
        raise ValueError("Mask is not a valid Polygon or MultiPolygon.")
    parts = shapely.force_2d(parts)
    if len(parts) == 1:
        resolved = parts[0]
    else:
        resolved = convert_collection_to_polygon(shapely.union_all(parts))
    west, south, east, north = resolved.bounds
    if clip_poles and (south < -90 or north > 90):
        resolved = convert_collection_to_polygon(
            shapely.intersection(resolved, box(west, -90, east, 90))
        )
    shapely.prepare(resolved)
    return resolved


def get_angular_spacing(distance: float) -> float:
    """
    Gets the angle (degrees) of a surface distance (meters) on a sphere of
    Earth's mean radius.
    """
    if not distance > 0:
        raise ValueError(f"Distance must be positive, got {distance}.")
    return np.degrees(distance / EARTH_MEAN_RADIUS)


def get_uniform_edges(
    theta_longitude: float, theta_latitude: float
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Gets the edges (degrees) of the columns and rows of a regular grid of the
    Earth, from -180 degrees longitude and -90 degrees latitude: the whole
    number of each nearest the spacing, of which the last ends at 180 degrees
    longitude (or 90 degrees latitude), so that it is up to half a spacing
    narrower or wider than the others if the spacing does not divide the
    Earth evenly.
    """
    edges = []
    for name, theta, start, span in (
        ("longitude", theta_longitude, -180, 360),
        ("latitude", theta_latitude, -90, 180),
    ):
        if not 0 < theta <= span:
            raise ValueError(
                f"The spacing in {name} must be positive and at most {span} "
                + f"degrees, got {theta}."
            )
        count = max(1, int(np.round(span / theta)))
        edges.append(start + np.arange(count + 1) * theta)
        edges[-1][-1] = start + span
    return edges[0], edges[1]


def find_columns(
    west: npt.NDArray[np.float64],
    east: npt.NDArray[np.float64],
    bounds: Bounds,
) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.int64]]:
    """
    Finds the columns of a grid that overlap bounds, whose longitudes may
    extend beyond 180 degrees (east or west): a column is found once for each
    whole turn of the Earth at which it overlaps them.

    Args:
        west (numpy.ndarray): The western edges (degrees) of the columns.
        east (numpy.ndarray): The eastern edges (degrees) of the columns.
        bounds (tuple[float, float, float, float]): The bounds.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the index of each column found,
            and the longitude (degrees) of its turn, to add to its edges
    """
    turns = np.array([-360, 0, 360])
    tolerance = _TOLERANCE * (east - west)[:, np.newaxis]
    column, turn = np.nonzero(
        (east[:, np.newaxis] + turns > bounds[0] + tolerance)
        & (west[:, np.newaxis] + turns < bounds[2] - tolerance)
    )
    return column, turns[turn]


def find_longitudes(
    longitudes: npt.NDArray[np.float64], bounds: Bounds
) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.float64]]:
    """
    Finds the longitudes (degrees, from -180 to 180) that are in bounds, which
    may extend beyond 180 degrees (east or west): a longitude is found once
    for each whole turn of the Earth at which it is in them.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the index of each longitude
            found, and its value (degrees) at its turn
    """
    turned = longitudes[:, np.newaxis] + np.array([-360, 0, 360])
    found = (turned >= bounds[0]) & (turned <= bounds[2])
    return np.nonzero(found)[0], turned[found]


def clip_to_mask(
    cells: npt.NDArray[np.object_],
    mask: Polygon | MultiPolygon,
    convex: bool = False,
) -> npt.NDArray[np.object_]:
    """
    Clips cells to a mask (to the `convex` hulls of their parts in it,
    optionally), keeping only polygons (not the lines or points where cells
    touch its edge): cells outside it are left empty.
    """
    cells = cells.copy()
    # cells inside the mask are unchanged by clipping
    partial = np.flatnonzero(~shapely.contains_properly(mask, cells))
    cells[partial] = shapely.intersection(cells[partial], mask)
    for i in partial[~np.isin(shapely.get_type_id(cells[partial]), (3, 6))]:
        cells[i] = convert_collection_to_polygon(cells[i])
    if convex:
        cells[partial] = shapely.convex_hull(cells[partial])
    return cells


def build_points(
    longitudes: npt.NDArray[np.float64],
    latitudes: npt.NDArray[np.float64],
    elevation: float,
    mask: Polygon | MultiPolygon | None = None,
) -> gpd.GeoDataFrame:
    """
    Builds the data frame of points (those in a mask or on its boundary),
    each identified by the hash of its geometry.
    """
    if mask is not None:
        inside = shapely.intersects_xy(mask, longitudes, latitudes)
        longitudes, latitudes = longitudes[inside], latitudes[inside]
    geometry = shapely.points(
        longitudes, latitudes, np.full_like(longitudes, elevation)
    )
    return gpd.GeoDataFrame(
        {"point_id": hash_geometries(geometry)}, geometry=geometry, crs="EPSG:4326"
    )


def build_cells(
    west: npt.NDArray[np.float64],
    south: npt.NDArray[np.float64],
    east: npt.NDArray[np.float64],
    north: npt.NDArray[np.float64],
    elevation: float,
    mask: Polygon | MultiPolygon | None = None,
    convex: bool = False,
) -> gpd.GeoDataFrame:
    """
    Builds the data frame of cells between longitudes and latitudes, each
    identified by the hash of its geometry. Cells are clipped to a mask (to
    the `convex` hulls of their parts in it, optionally), without those that
    are outside it or only touch it.
    """
    # trace each cell clockwise from its south-east corner
    longitudes = np.column_stack((east, east, west, west, east))
    latitudes = np.column_stack((south, north, north, south, south))
    cells = shapely.polygons(
        np.stack((longitudes, latitudes, np.full_like(longitudes, elevation)), axis=-1)
    )
    if mask is not None:
        areas = shapely.area(cells)
        cells = clip_to_mask(cells, mask, convex)
        # (relative to the mask, if it is smaller than the cells)
        least = _TOLERANCE * np.minimum(areas, shapely.area(mask))
        cells = cells[shapely.area(cells) > least]
    return gpd.GeoDataFrame(
        {"cell_id": hash_geometries(cells)}, geometry=cells, crs="EPSG:4326"
    )
