"""
Methods to generate geospatial points to sample data.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import shapely
from shapely.geometry import MultiPolygon, Polygon

from ..utils._polygons import project_equal_area
from ..utils.surface import compute_number_samples
from ._grid import (
    GLOBAL_BOUNDS,
    Bounds,
    Mask,
    build_points,
    clip_to_mask,
    find_columns,
    find_longitudes,
    get_angular_spacing,
    get_uniform_edges,
    resolve_mask,
)

# limits on the rounds and size of random draws to sample points in a mask
_MAX_SAMPLE_ROUNDS = 100
_MAX_SAMPLE_SIZE = 10_000_000

# the inverse of the golden ratio, in units of the last place of 64-bit integers
_INVERSE_GOLDEN_RATIO = 0x9E3779B97F4A7C16
# the most points of a lattice whose longitudes are precise in floating point
_MAX_FLOAT_SAMPLES = 100_000_000


def generate_points_fibonacci_lattice(
    distance: float | None = None,
    elevation: float = 0,
    mask: Mask | None = None,
    *,
    count: int | None = None,
    rotate: bool = False,
    seed: int | np.random.Generator | None = None,
) -> gpd.GeoDataFrame:
    """
    Generates geodetic points following a Fibonacci lattice, of points about
    a `distance` apart, or of a `count` of points.

    See: Gonzalez (2010). "Measurement of areas on a sphere using Fibonacci
    and latitude-longitude lattices", Mathematical Geosciences 42(49).
    doi: 10.1007/s11004-009-9257-x

    Note: Gonzalez requires an odd number of points. This implementation
    allows any number of points. In agreement with Gonzalez, points are
    evenly spaced in the sine of latitude, from half a step from the south
    pole to half a step from the north pole, so that none are at the poles
    and each represents an equal area.

    A lattice in a random orientation (`rotate`, drawn from `seed`) is a
    stratified sample of the sphere (randomized quasi-Monte Carlo). Each
    point is distributed uniformly by surface area, as are those of
    `generate_points_random`, but the points cover the sphere evenly rather
    than clustering by chance, so that statistics of samples of points (such
    as the share of points sampled sufficiently, over the replicates of a
    trade study) vary less between samples of the same size (with about 1.5
    to 4 times less variance for the shares of points that constellations
    sample)::

        points = generate_points_fibonacci_lattice(count=100, rotate=True, seed=7)

    With a mask, a lattice of a `count` of points covers the sphere with
    about `count` points inside the mask (from the mask's share of the
    sphere's area), and the number of points inside varies slightly with the
    orientation of a rotated lattice.

    Args:
        distance (float | None): The typical surface distance (meters) between
            points, or `None` for a `count` of points.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon |
            geopandas.GeoSeries | geopandas.GeoDataFrame | None): An optional
            mask to constrain points, in WGS84 (EPSG:4326) geodetic
            coordinates (or those of the series or data frame). A mask across
            the antimeridian has longitudes beyond 180 degrees (such as from
            170 to 190 degrees), as do its points.
        count (int | None): The number of points (about, with a mask), in
            place of a `distance`.
        rotate (bool): Whether to rotate the lattice into a random
            orientation, uniform over the rotations of the sphere.
        seed (int | numpy.random.Generator | None): An optional seed (or
            generator) of the random orientation.

    Returns:
        geopandas.GeoDataFrame: the data frame of generated points, each
            identified by the hash of its geometry (`point_id`, see
            `tatc.utils.geometry.hash_geometry`)

    Raises:
        ValueError: if neither or both of `distance` and `count` are given,
            `count` is negative, a `seed` is given without `rotate`, or the
            mask is not valid.
    """
    if (distance is None) == (count is None):
        raise ValueError("Give either a distance or a count of points.")
    if seed is not None and not rotate:
        raise ValueError("A seed draws a random orientation (rotate=True).")
    if count is not None and count < 0:
        raise ValueError(f"Count must not be negative, got {count}.")
    mask = resolve_mask(mask)
    if count is None:
        # determine the number of global samples to achieve average sample distance
        samples = compute_number_samples(distance)
    else:
        samples = count if mask is None else int(round(count / _share_of(mask)))
    rotation = _random_rotation(np.random.default_rng(seed)) if rotate else np.eye(3)
    if mask is None:
        index = np.arange(samples, dtype=np.int64)
    else:
        # the lattice is ordered by latitude about its axis, so only a range of
        # it can be in the mask
        index = _get_lattice_range(samples, mask, rotation[:, 2])
    # compute the sines of latitudes, starting from the southern hemisphere and
    # placing the first and last points half a step from the poles
    sin_latitude = (2 * index + 1) / samples - 1
    phi = (1 + np.sqrt(5)) / 2  # golden ratio
    if samples > _MAX_FLOAT_SAMPLES:
        # leave out the whole turns of the longitudes of a fine lattice, which would
        # take the precision of their fractions (integers overflow by whole turns)
        turns = index.astype(np.uint64) * np.uint64(_INVERSE_GOLDEN_RATIO)
        index = turns / 2.0**64 * phi
    if rotate:
        longitude = 2 * np.pi * index / phi
        cos_latitude = np.sqrt(1 - sin_latitude**2)
        vectors = np.column_stack(
            [
                cos_latitude * np.cos(longitude),
                cos_latitude * np.sin(longitude),
                sin_latitude,
            ]
        )
        vectors = vectors @ rotation.T
        latitudes = np.degrees(np.arcsin(np.clip(vectors[:, 2], -1, 1)))
        longitudes = np.degrees(np.arctan2(vectors[:, 1], vectors[:, 0]))
    else:
        latitudes = np.degrees(np.arcsin(sin_latitude))
        # compute longitudes on the interval [-180, 180]
        longitudes = np.mod(360 * index / phi, 360)
        longitudes = np.where(longitudes > 180, longitudes - 360, longitudes)
    if mask is not None:
        # (at each whole turn of the Earth, for masks beyond 180 degrees)
        found, longitudes = find_longitudes(longitudes, mask.bounds)
        latitudes = latitudes[found]
    return build_points(longitudes, latitudes, elevation, mask)


def _get_lattice_range(
    samples: int, mask: Polygon | MultiPolygon, axis: np.ndarray
) -> np.ndarray:
    """
    Gets the range of indices of the points of a Fibonacci lattice, whose
    axis is a unit vector, that includes all those in a mask: the sine of
    latitude about the axis is greatest and least on the mask's boundary, or
    at the axis's own poles if they are in the mask.
    """
    if mask.is_empty:
        return np.arange(0, dtype=np.int64)
    west, south, east, north = mask.bounds
    # divide the boundary into short segments, whose points are within half a
    # segment of a vertex
    segment = max(east - west, north - south) / 64
    longitude, latitude = np.radians(
        shapely.get_coordinates(shapely.segmentize(mask, segment))
    ).T
    sines = np.sin(latitude) * axis[2] + np.cos(latitude) * (
        np.cos(longitude) * axis[0] + np.sin(longitude) * axis[1]
    )
    margin = np.radians(segment / 2) + 1e-9
    limits = [sines.min() - margin, sines.max() + margin]
    for i, pole in enumerate((-axis, axis)):
        pole_longitude = np.degrees(np.arctan2(pole[1], pole[0]))
        pole_latitude = np.degrees(np.arcsin(np.clip(pole[2], -1, 1)))
        if shapely.intersects_xy(
            mask, pole_longitude + np.array([-360, 0, 360]), pole_latitude
        ).any():
            limits[i] = 2 * i - 1
    # invert the sine of latitude of each index, (2 * index + 1) / samples - 1
    first, last = ((np.array(limits) + 1) * samples - 1) / 2
    return np.arange(
        max(0, int(np.floor(first))),
        min(samples, int(np.ceil(last)) + 1),
        dtype=np.int64,
    )


def _random_rotation(rng: np.random.Generator) -> np.ndarray:
    """
    Draws a rotation matrix uniformly over the rotations of a sphere (from a
    uniform random unit quaternion, after Shoemake, 1992).
    """
    u1, u2, u3 = rng.random(3)
    x, y = np.sqrt(1 - u1) * np.sin(2 * np.pi * u2), np.sqrt(1 - u1) * np.cos(
        2 * np.pi * u2
    )
    z, w = np.sqrt(u1) * np.sin(2 * np.pi * u3), np.sqrt(u1) * np.cos(2 * np.pi * u3)
    return np.array(
        [
            [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
            [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
            [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)],
        ]
    )


def _share_of(mask: Polygon | MultiPolygon) -> float:
    """
    Gets a mask's share of the sphere, with its edges straight in longitude
    and latitude (as clipped): its area in a cylindrical equal-area
    projection (longitude and the sine of latitude, in radians) of the mask
    with edges divided into short segments.
    """
    share = project_equal_area(mask).area / (4 * np.pi)
    if share <= 0:
        raise ValueError("Mask has no area.")
    return min(share, 1.0)


def generate_points_uniform_spacing(
    distance: float,
    elevation: float = 0,
    mask: Mask | None = None,
) -> gpd.GeoDataFrame:
    """
    Generates geodetic points at the centroid of regular equally spaced grid
    cells.

    See: Putman and Lin (2007). "Finite-volume transport on various
    cubed-sphere grids", Journal of Computational Physics, 227(1).
    doi: 10.1016/j.jcp.2007.07.022

    Args:
        distance (float): The typical surface distance (meters) between points.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon |
            geopandas.GeoSeries | geopandas.GeoDataFrame | None): An optional
            mask to constrain points, in WGS84 (EPSG:4326) geodetic
            coordinates (or those of the series or data frame).

    Returns:
        geopandas.GeoDataFrame: the data frame of generated points, each
            identified by the hash of its geometry (`point_id`, see
            `tatc.utils.geometry.hash_geometry`)

    Raises:
        ValueError: if `distance` is not positive or spans more than the Earth
            from pole to pole, or the mask is not valid.
    """
    theta = get_angular_spacing(distance)
    return generate_points_uniform_angular_distance(theta, theta, elevation, mask)


def generate_points_uniform_angular_distance(
    theta_longitude: float,
    theta_latitude: float,
    elevation: float = 0,
    mask: Mask | None = None,
) -> gpd.GeoDataFrame:
    """
    Generates geodetic points at the centers of the cells of
    `generate_cells_uniform_angular_spacing` (without a mask), those in a
    mask being the points of the global grid that are in it. A mask
    across the antimeridian has longitudes beyond 180 degrees (such as from
    170 to 190 degrees), as do its points.

    See: Putman and Lin (2007). "Finite-volume transport on various
    cubed-sphere grids", Journal of Computational Physics, 227(1).
    doi: 10.1016/j.jcp.2007.07.022

    Args:
        theta_longitude (float): The angular difference in longitude (degrees)
            between points.
        theta_latitude (float): The angular difference in latitude (degrees)
            between points.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon |
            geopandas.GeoSeries | geopandas.GeoDataFrame | None): An optional
            mask to constrain points, in WGS84 (EPSG:4326) geodetic
            coordinates (or those of the series or data frame).

    Returns:
        geopandas.GeoDataFrame: the data frame of generated points, each
            identified by the hash of its geometry (`point_id`, see
            `tatc.utils.geometry.hash_geometry`)

    Raises:
        ValueError: if a spacing is not positive or spans more than the Earth, or
            the mask is not valid.
    """
    mask = resolve_mask(mask)
    bounds = GLOBAL_BOUNDS if mask is None else mask.bounds
    # place points at the centers of columns and rows: half a spacing from their
    # edges, except in the last, which may be narrower or wider
    west, south = get_uniform_edges(theta_longitude, theta_latitude)
    longitudes = -180 + (np.arange(len(west) - 1) + 0.5) * theta_longitude
    latitudes = -90 + (np.arange(len(south) - 1) + 0.5) * theta_latitude
    longitudes[-1] = (west[-2] + west[-1]) / 2
    latitudes[-1] = (south[-2] + south[-1]) / 2
    # (at each whole turn of the Earth, for masks beyond 180 degrees)
    longitudes = np.concatenate([longitudes + turn for turn in (-360, 0, 360)])
    longitudes = longitudes[(longitudes >= bounds[0]) & (longitudes <= bounds[2])]
    latitudes = latitudes[(latitudes >= bounds[1]) & (latitudes <= bounds[3])]
    # combine the columns and rows, in order of latitude and then longitude
    return build_points(
        np.tile(longitudes, len(latitudes)),
        np.repeat(latitudes, len(longitudes)),
        elevation,
        mask,
    )


def _get_areas(
    west: npt.NDArray[np.float64],
    south: npt.NDArray[np.float64],
    east: npt.NDArray[np.float64],
    north: npt.NDArray[np.float64],
) -> npt.NDArray[np.float64]:
    """
    Gets the areas on a unit sphere of cells between longitudes and latitudes
    (degrees).
    """
    return np.radians(east - west) * (
        np.sin(np.radians(north)) - np.sin(np.radians(south))
    )


def _clip_weighted_cells(
    cells: tuple[npt.NDArray[np.float64], ...], mask: Polygon | MultiPolygon
) -> tuple[npt.NDArray[np.float64], ...]:
    """
    Shrinks weighted cells (see `_get_weighted_cells`) to the bounds of their
    parts in a mask, with their probabilities in proportion to area, so that
    few points drawn in them are outside a mask much smaller than they are.
    """
    clipped = clip_to_mask(shapely.box(*cells[:4]), mask)
    inside = ~shapely.is_empty(clipped)
    areas = _get_areas(*cells[:4])[inside]
    bounds = shapely.bounds(clipped[inside]).T
    return *bounds, cells[4][inside] * _get_areas(*bounds) / areas


def _get_weighted_cells(
    weights: npt.ArrayLike,
    weights_bounds: tuple[float, float, float, float],
    density: bool,
    bounds: Bounds | None,
) -> tuple[npt.NDArray[np.float64], ...]:
    """
    Gets the cells of a weights raster with positive weight that overlap a
    bounding box, and the (unnormalized) probability of sampling each.

    Args:
        weights (numpy.typing.ArrayLike): The two-dimensional weights raster,
            with rows from north to south and columns from west to east.
        weights_bounds (tuple[float, float, float, float]): The bounds (west,
            south, east, north) of the raster in degrees.
        density (bool): True, if weights are per unit area.
        bounds (tuple[float, float, float, float] | None): The bounding box
            (min longitude, min latitude, max longitude, max latitude) in
            degrees, or None for the Earth. A cell is repeated for each whole
            turn of the Earth at which it overlaps the bounding box (such as at
            both of its ends, for a cell across the antimeridian).

    Returns:
        tuple[numpy.ndarray, ...]: The west, south, east, and north bounds
            (degrees) and the probability of each cell.
    """
    # (cells without data in a masked array have no weight)
    values = np.ma.filled(np.ma.asarray(weights, dtype=np.float64), np.nan)
    if values.ndim != 2:
        raise ValueError("Weights must be a two-dimensional array.")
    if np.isinf(values).any():
        raise ValueError("Weights must be finite.")
    values = np.nan_to_num(values, nan=0.0)
    if (values < 0).any():
        raise ValueError("Weights must not be negative.")
    west, south, east, north = weights_bounds
    if not (west < east and -90 <= south < north <= 90):
        raise ValueError(f"Invalid weights bounds: {weights_bounds}.")
    longitudes = np.linspace(west, east, values.shape[1] + 1)
    latitudes = np.linspace(north, south, values.shape[0] + 1)
    if bounds is None:
        # shift columns that are beyond the antimeridian
        columns = np.arange(values.shape[1])
        rows = np.arange(values.shape[0])
        turn = np.where(
            longitudes[:-1] >= 180, -360, np.where(longitudes[1:] <= -180, 360, 0)
        )
    else:
        columns, turn = find_columns(longitudes[:-1], longitudes[1:], bounds)
        rows = np.flatnonzero(
            (latitudes[1:] < bounds[3]) & (latitudes[:-1] > bounds[1])
        )
    values = values[np.ix_(rows, columns)]
    # identify cells with positive weight
    row, column = np.nonzero(values)
    cell_west = longitudes[columns[column]] + turn[column]
    cell_east = longitudes[columns[column] + 1] + turn[column]
    cell_south = latitudes[rows[row] + 1]
    cell_north = latitudes[rows[row]]
    probability = values[row, column]
    if density:
        # scale by the cell area (on a unit sphere)
        probability = probability * _get_areas(
            cell_west, cell_south, cell_east, cell_north
        )
    return cell_west, cell_south, cell_east, cell_north, probability


def generate_points_random(
    count: int,
    elevation: float = 0,
    mask: Mask | None = None,
    weights: npt.ArrayLike | None = None,
    weights_bounds: tuple[float, float, float, float] = (-180, -90, 180, 90),
    density: bool = False,
    seed: int | np.random.Generator | None = None,
) -> gpd.GeoDataFrame:
    """
    Generates geodetic points at random, optionally weighted by a raster
    (for example, of population). Without weights, points are distributed
    uniformly by surface area (assuming a sphere). With weights, a raster
    cell is chosen with probability proportional to its weight (or, for
    `density`, its weight times its area) and a point is placed uniformly by
    area within it. Points outside the mask are discarded and redrawn, so
    the distribution within the mask is unchanged.

    Weights can be read from a GeoTIFF with
    `tatc.preprocess.read_raster_weights`.

    Args:
        count (int): The number of points to generate.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        mask (shapely.geometry.Polygon | shapely.geometry.MultiPolygon |
            geopandas.GeoSeries | geopandas.GeoDataFrame | None): An optional
            mask to constrain points, in WGS84 (EPSG:4326) geodetic
            coordinates (or those of the series or data frame).
        weights (numpy.typing.ArrayLike | None): An optional two-dimensional
            raster of non-negative weights in WGS84 (EPSG:4326) geodetic
            coordinates, with rows from north to south and columns from west
            to east (as in a GeoTIFF). Not-a-number values, and those masked
            in a masked array, have zero weight.
        weights_bounds (tuple[float, float, float, float]): The bounds (west,
            south, east, north) of the weights raster in degrees.
        density (bool): True, if weights are per unit area (for example,
            people per square kilometer) rather than totals per cell (for
            example, people).
        seed (int | numpy.random.Generator | None): An optional seed (or
            generator) for reproducible random numbers.

    Returns:
        geopandas.GeoDataFrame: the data frame of generated points, each
            identified by the hash of its geometry (`point_id`, see
            `tatc.utils.geometry.hash_geometry`)

    Raises:
        ValueError: if `count` is negative, the weights or their bounds are not
            valid, no weight is within the mask, or the mask is empty or not
            valid.
    """
    if count < 0:
        raise ValueError(f"Count must not be negative, got {count}.")
    rng = np.random.default_rng(seed)
    mask = resolve_mask(mask)
    # the polygons that points of each cell are in, if any
    regions = None
    if weights is not None:
        cells = _get_weighted_cells(
            weights, weights_bounds, density, None if mask is None else mask.bounds
        )
        if mask is not None:
            cells = _clip_weighted_cells(cells, mask)
            regions = np.full(len(cells[0]), mask)
        cell_west, cell_south, cell_east, cell_north, probability = cells
    else:
        # sample the bounding box of each polygon of the mask as a cell, by area
        if mask is not None:
            regions = shapely.get_parts(mask)
            shapely.prepare(regions)
        cell_west, cell_south, cell_east, cell_north = (
            np.array([GLOBAL_BOUNDS]) if regions is None else shapely.bounds(regions)
        ).T
        probability = _get_areas(cell_west, cell_south, cell_east, cell_north)
    cumulative = np.cumsum(probability)
    if len(cumulative) == 0 or not cumulative[-1] > 0:
        raise ValueError(
            "Mask is empty."
            if weights is None
            else "Weights must be positive somewhere within the mask."
        )
    sin_south = np.sin(np.radians(cell_south))
    sin_north = np.sin(np.radians(cell_north))
    longitudes = []
    latitudes = []
    remaining = count
    drawn = accepted = 0
    for _ in range(_MAX_SAMPLE_ROUNDS):
        if remaining == 0:
            break
        # draw enough points to replace those expected outside the mask
        size = min(
            int(np.ceil(1.1 * remaining * (drawn + 1) / (accepted + 1))) + 16,
            _MAX_SAMPLE_SIZE,
        )
        cell = np.minimum(
            np.searchsorted(cumulative, rng.random(size) * cumulative[-1], "right"),
            len(cumulative) - 1,
        )
        longitude = cell_west[cell] + rng.random(size) * (
            cell_east[cell] - cell_west[cell]
        )
        # distribute latitudes uniformly by area
        latitude = np.degrees(
            np.arcsin(
                sin_south[cell] + rng.random(size) * (sin_north[cell] - sin_south[cell])
            )
        )
        if regions is not None:
            keep = shapely.intersects_xy(regions[cell], longitude, latitude)
            longitude = longitude[keep]
            latitude = latitude[keep]
        drawn += size
        accepted += len(longitude)
        longitudes.append(longitude[:remaining])
        latitudes.append(latitude[:remaining])
        remaining -= len(longitudes[-1])
    if remaining > 0:
        raise ValueError("Could not sample points within the mask.")
    longitudes = np.concatenate(longitudes) if longitudes else np.empty(0)
    latitudes = np.concatenate(latitudes) if latitudes else np.empty(0)
    if mask is None:
        # wrap longitudes of cells beyond 180 degrees to the interval [-180, 180]
        longitudes = np.where(longitudes > 180, longitudes - 360, longitudes)
        longitudes = np.where(longitudes < -180, longitudes + 360, longitudes)
    return build_points(longitudes, latitudes, elevation)
