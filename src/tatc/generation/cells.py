"""
Methods to generate geospatial cells to aggregate data.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import shapely
from shapely.geometry import MultiPolygon, Polygon

from ..constants import EARTH_MEAN_RADIUS
from ..utils._polygons import (
    convert_collection_to_polygon,
    is_within_planar_domain,
    split_polygon,
)
from ..utils.geometry import get_planar_bounds
from .._core.geometry import hash_geometries
from ._grid import clip_to_mask, generate_indices_uniform_spacing


def generate_cells_uniform_spacing(
    distance: float,
    elevation: float = 0,
    mask: Polygon | MultiPolygon | None = None,
    strips: str | None = None,
) -> gpd.GeoDataFrame:
    """
    Generates geodetic polygons over a regular equally spaced grid.

    See: Putman and Lin (2007). "Finite-volume transport on various
    cubed-sphere grids", Journal of Computational Physics, 227(1).
    doi: 10.1016/j.jcp.2007.07.022

    Args:
        distance (float):  The typical surface distance (meters) between points.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon | None):  An optional mask to constrain cells
            using WGS84 (EPSG:4326) geodetic coordinates in a Polygon or MultiPolygon.
        strips (str | None): Option to generate strip-cells along latitude (`"lat"`),
            longitude (`"lon"`), or none (`None`).

    Returns:
        geopandas.GeoDataFrame: the data frame of generated cells, each
            identified by the hash of its geometry (`cell_id`, see
            `tatc.utils.geometry.hash_geometry`)
    """
    # compute the angular disance of each sample (assuming sphere)
    theta_longitude = np.degrees(distance / EARTH_MEAN_RADIUS)
    theta_latitude = np.degrees(distance / EARTH_MEAN_RADIUS)
    return generate_cells_uniform_angular_spacing(
        theta_longitude, theta_latitude, elevation, mask, strips
    )


def _get_equal_area_bands(
    distance: float, standard_parallel: float | None
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the latitude edges (degrees, from the south pole) of the bands (or
    rows) of the cells of `generate_cells_equal_area` and the number of
    cells of each, after checking the arguments.
    """
    if not distance > 0:
        raise ValueError(f"Distance must be positive, got {distance}.")
    # (the rows multiply as the secant of the standard parallel, and the columns
    # fall to one cell around the Earth, toward the poles)
    if standard_parallel is not None and not -85 <= standard_parallel <= 85:
        raise ValueError(
            "Standard parallel must be between -85 and 85 degrees, "
            + f"got {standard_parallel}."
        )
    if standard_parallel is None:
        # bands of latitude about `distance` high
        bands = max(1, int(np.round(np.pi * EARTH_MEAN_RADIUS / distance)))
        edges = np.linspace(-90, 90, bands + 1)
        # the number of cells of each band whose area is nearest distance squared
        areas = 2 * np.pi * EARTH_MEAN_RADIUS**2 * np.diff(np.sin(np.radians(edges)))
        return edges, np.maximum(1, np.round(areas / distance**2)).astype(int)
    # rows of equal height in the projection (whose height is that of the sphere
    # divided by the cosine of the standard parallel), the whole even number
    # nearest `distance` high, and columns about `distance` wide at the standard
    # parallel, so that every cell has the same area
    scale = np.cos(np.radians(standard_parallel))
    rows = max(2, 2 * int(np.round(EARTH_MEAN_RADIUS / (distance * scale))))
    edges = np.degrees(np.arcsin(np.linspace(-1, 1, rows + 1)))
    columns = max(1, int(np.round(2 * np.pi * EARTH_MEAN_RADIUS * scale / distance)))
    return edges, np.full(rows, columns)


def index_cells_equal_area(
    latitude: npt.ArrayLike,
    longitude: npt.ArrayLike,
    distance: float,
    standard_parallel: float | None = None,
) -> npt.NDArray[np.int_]:
    """
    Gets the cells of `generate_cells_equal_area` (without a mask) that
    contain points: their positions (row numbers) in its data frame, ordered
    by band (or row) from the south and then by longitude from -180 degrees,
    so that points can be binned into the cells without intersecting their
    polygons::

        cells = generate_cells_equal_area(25e3)
        counts = np.bincount(
            index_cells_equal_area(latitude, longitude, 25e3), minlength=len(cells)
        )

    A point on an edge is in the cell to its north or east (the poles in
    the cells beside them).

    Args:
        latitude (numpy.typing.ArrayLike): The latitudes (degrees) of the points.
        longitude (numpy.typing.ArrayLike): The longitudes (degrees) of the
            points.
        distance (float): The typical length (meters) of the sides of cells
            (see `generate_cells_equal_area`).
        standard_parallel (float | None): The standard parallel (degrees) of a
            cylindrical equal-area grid, or None for bands of latitude (see
            `generate_cells_equal_area`).

    Returns:
        numpy.typing.NDArray: The positions of the cells, with the shape of the
            points.

    Raises:
        ValueError: if `distance` is not positive, `standard_parallel` is
            beyond 85 degrees north or south, or a latitude is beyond 90
            degrees north or south or a coordinate is not finite.
    """
    edges, counts = _get_equal_area_bands(distance, standard_parallel)
    latitude = np.asarray(latitude, dtype=float)
    longitude = np.asarray(longitude, dtype=float)
    if not (np.all(np.abs(latitude) <= 90) and np.all(np.isfinite(longitude))):
        raise ValueError(
            "Latitudes must be within 90 degrees north or south, and longitudes "
            "finite."
        )
    offsets = np.concatenate([[0], np.cumsum(counts)])
    band = np.clip(
        np.searchsorted(edges, latitude, side="right") - 1, 0, len(counts) - 1
    )
    column = np.floor(np.mod(longitude + 180, 360) / 360 * counts[band]).astype(int)
    return offsets[band] + np.minimum(column, counts[band] - 1)


def generate_cells_equal_area(
    distance: float,
    elevation: float = 0,
    mask: Polygon | MultiPolygon | None = None,
    standard_parallel: float | None = None,
) -> gpd.GeoDataFrame:
    """
    Generates geodetic polygons of about equal area, each about `distance`
    on a side: bands of latitude about `distance` high, each divided into
    the whole number of cells of equal longitude whose area is nearest the
    square of `distance` (on a sphere of Earth's mean radius). Unlike the
    cells of `generate_cells_uniform_spacing`, whose areas shrink with the
    cosine of latitude, the cells of a band have equal areas, and those of
    different bands differ only by rounding of their numbers of cells,
    most near the poles (where bands have the fewest), so that the share of
    cells (such as those that are observed) is a share of area, except for
    cells clipped by a mask (see `mask`)::

        cells = generate_cells_equal_area(500e3, mask=box(-180, -85, 180, 85))

    The bands span latitudes from the south pole in equal steps (180 degrees
    divided by the whole number of bands nearest the angle of `distance`),
    and the cells of each band span longitudes from -180 degrees.

    With a `standard_parallel`, the cells are instead those of a cylindrical
    equal-area projection true to scale at that latitude, the form of
    EASE-Grid 2.0 (whose standard parallel is 30 degrees): rows of equal
    height in the projection, each divided into the same number of cells of
    equal longitude, about `distance` wide at the standard parallel. The
    whole numbers of rows (an even number, so that the equator is an edge)
    and columns nearest `distance` fit the sphere, so that every cell has
    the same area. Its cells are wider than high toward the equator, and
    higher than wide toward the poles::

        cells = generate_cells_equal_area(
            500e3, mask=box(-180, -85, 180, 85), standard_parallel=30
        )

    Args:
        distance (float): The typical length (meters) of the sides of cells,
            so that their area is about its square.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon | None):
            An optional mask to constrain cells using WGS84 (EPSG:4326)
            geodetic coordinates in a Polygon or MultiPolygon: cells are
            clipped to it, and those outside it are left out. A clipped
            cell keeps only its part within the mask, so it is smaller than
            the others, and a share of cells is then a share of area only
            if the cells are weighted by their areas. A mask across the
            antimeridian (with longitudes beyond 180 degrees, or a jump
            from 180 to -180 degrees) is split at it, so that its parts on
            either side are clipped from the same cells.
        standard_parallel (float | None): The latitude (degrees) at which the
            cells of a cylindrical equal-area grid are `distance` wide, at
            most 85 degrees north or south, or None for bands of latitude.

    Returns:
        geopandas.GeoDataFrame: the data frame of generated cells, ordered
            by band (or row) from the south and then by longitude, each
            identified by the hash of its geometry (`cell_id`, see
            `tatc.utils.geometry.hash_geometry`)

    Raises:
        ValueError: if `distance` is not positive, `standard_parallel` is
            beyond 85 degrees north or south, or the mask is not valid.
    """
    edges, counts = _get_equal_area_bands(distance, standard_parallel)
    if (
        isinstance(mask, (Polygon, MultiPolygon))
        and mask.is_valid
        and not is_within_planar_domain(mask)
    ):
        # split a mask across the antimeridian at it, so that its bounds are those
        # of the longitudes of cells
        mask = split_polygon(mask)
    min_longitude, min_latitude, max_longitude, max_latitude = get_planar_bounds(mask)
    west, south, east, north = [], [], [], []
    for band, count in enumerate(counts):
        if edges[band + 1] <= min_latitude or edges[band] >= max_latitude:
            continue
        longitudes = np.linspace(-180, 180, count + 1)
        overlap = (longitudes[1:] > min_longitude) & (longitudes[:-1] < max_longitude)
        west.append(longitudes[:-1][overlap])
        east.append(longitudes[1:][overlap])
        south.append(np.full(overlap.sum(), edges[band]))
        north.append(np.full(overlap.sum(), edges[band + 1]))
    west, south, east, north = (
        np.concatenate(bounds) if bounds else np.empty(0)
        for bounds in (west, south, east, north)
    )
    # trace each cell clockwise from its south-east corner
    longitudes = np.column_stack((east, east, west, west, east))
    latitudes = np.column_stack((south, north, north, south, south))
    elevations = np.full_like(longitudes, elevation)
    gdf = gpd.GeoDataFrame(
        geometry=shapely.polygons(
            np.stack((longitudes, latitudes, elevations), axis=-1)
        ),
        crs="EPSG:4326",
    )
    # clip the cells to the supplied mask (keeping their areas within it)
    if mask is not None:
        gdf = clip_to_mask(gdf, mask)
        # keep only the polygons of cells clipped to collections (with the lines
        # or points where the cell touches the mask's edge)
        collections = gdf.geometry.geom_type == "GeometryCollection"
        gdf.loc[collections, "geometry"] = gdf.geometry[collections].apply(
            convert_collection_to_polygon
        )
        gdf = gdf[shapely.area(gdf.geometry.values) > 0].reset_index(drop=True)
    # identify each cell by the hash of its geometry
    gdf.insert(0, "cell_id", hash_geometries(gdf.geometry))
    return gdf


def generate_cells_uniform_angular_spacing(
    theta_longitude: float,
    theta_latitude: float,
    elevation: float = 0,
    mask: Polygon | MultiPolygon | None = None,
    strips: str | None = None,
) -> gpd.GeoDataFrame:
    """
    Generates geodetic polygons over a regular equally spaced grid.

    See: Putman and Lin (2007). "Finite-volume transport on various
    cubed-sphere grids", Journal of Computational Physics, 227(1).
    doi: 10.1016/j.jcp.2007.07.022

    Args:
        theta_longitude (float): The angular difference in longitude (degrees)
            between cell centroids.
        theta_latitude (float): The angular difference in latitude (degrees)
            between cell centroids.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon | None):  An optional mask to constrain cells
            using WGS84 (EPSG:4326) geodetic coordinates in a Polygon or MultiPolygon.
        strips (str | None): Option to generate strip-cells along latitude (`"lat"`),
            longitude (`"lon"`), or none (`None`).

    Returns:
        geopandas.GeoDataFrame: the data frame of generated cells, each
            identified by the hash of its geometry (`cell_id`, see
            `tatc.utils.geometry.hash_geometry`)
    """

    # generate indices of grid cells over the filtered region
    indices = generate_indices_uniform_spacing(
        theta_longitude,
        theta_latitude,
        mask,
        strips,
    )
    i = indices[:, 0]
    j = indices[:, 1]
    # get the bounds of the mask
    min_longitude, min_latitude, max_longitude, max_latitude = get_planar_bounds(mask)
    # compute the bounds of each cell, spanning the mask for strips
    west = (
        np.full(len(i), min_longitude)
        if strips == "lat"
        else -180 + i * theta_longitude
    )
    east = (
        np.full(len(i), max_longitude)
        if strips == "lat"
        else -180 + (i + 1) * theta_longitude
    )
    south = (
        np.full(len(j), min_latitude) if strips == "lon" else -90 + j * theta_latitude
    )
    north = (
        np.full(len(j), max_latitude)
        if strips == "lon"
        else -90 + (j + 1) * theta_latitude
    )
    # trace each cell clockwise from its south-east corner
    longitudes = np.column_stack((east, east, west, west, east))
    latitudes = np.column_stack((south, north, north, south, south))
    elevations = np.full_like(longitudes, elevation)
    # create a geodataframe in the WGS84 reference frame
    gdf = gpd.GeoDataFrame(
        geometry=shapely.polygons(
            np.stack((longitudes, latitudes, elevations), axis=-1)
        ),
        crs="EPSG:4326",
    )
    # clip the geodataframe to the supplied mask, if required
    if mask is not None:
        gdf = clip_to_mask(gdf, mask)
        # convert each cell to a convex hull to simplify presentation
        gdf.geometry = gdf.geometry.convex_hull
    # identify each cell by the hash of its geometry
    gdf.insert(0, "cell_id", hash_geometries(gdf.geometry))
    # return the final geodataframe
    return gdf
