"""
Means of fields over the footprints of samples or inside regions (see
`tatc.analysis.sample_field` and `tatc.analysis.sample_dataset`): the weights
of the cells of a field's grid, and their application to the variables and
levels of a field at each time step.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from itertools import product
from typing import Any

import geopandas as gpd
import numpy as np
import shapely

from .. import constants
from ..utils._grids import FieldGrid
from ..utils._polygons import get_centers, project_equal_area
from ._fields import coordinate_extent

_GAUSSIAN_REACH = 1.5
"""The distance (in the larger of a Gaussian footprint's full widths at half
maximum) within which cells are weighted: beyond it, weights are below about
0.2% of the center's."""

_SIZE_COLUMNS = ("sample_along", "sample_cross", "sample_azimuth")
"""The columns of the sizes and orientation of samples (see
`compute_sample_sizes`) by which footprints are weighted."""

_CHUNK = 4_000_000
"""The most cells near samples to weight at once, about."""

_CELLS = 8_000_000
"""The cells with weight (over samples) for which to read the values of a field
at once, about."""

_TOLERANCE = 1e-9
"""The tolerance of the least share of a sample on cells with values, for
rounding (as of one of two equal cells)."""

_BLOCK = 20_000_000
"""The most values of a field to read at once (over the levels of a block)."""


def _get_footprints(
    observations: gpd.GeoDataFrame, footprint: str
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the footprint of each observation's sample (see
    `compute_sample_sizes`): its along-track and cross-track sizes (meters,
    full widths at half maximum of a Gaussian footprint, or the sides of a
    uniform one), the azimuth of its along-track axis, the distance (meters)
    within which cells are weighted, and its area (square meters, the
    integral of its weights).
    """
    missing = [column for column in _SIZE_COLUMNS if column not in observations]
    if missing:
        raise ValueError(
            f"observations need the columns {missing} to weight a field over "
            + "their footprints: see tatc.analysis.compute_sample_sizes"
        )
    along = observations["sample_along"].to_numpy(dtype=float)
    cross = observations["sample_cross"].to_numpy(dtype=float)
    azimuth = observations["sample_azimuth"].to_numpy(dtype=float)
    if footprint == "gaussian":
        reach = _GAUSSIAN_REACH * np.fmax(along, cross)
        area = np.pi * along * cross / (4 * np.log(2))
    else:
        reach = np.hypot(along, cross) / 2
        area = along * cross
    # footprints without an azimuth are not known (as without sizes)
    reach = np.where(np.isfinite(azimuth), reach, np.nan)
    return along, cross, azimuth, reach, area


def _local_offsets(
    longitude: np.ndarray,
    latitude: np.ndarray,
    cell_longitude: np.ndarray,
    cell_latitude: np.ndarray,
    owner: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the offsets (meters) east and north of cells from places (each from
    that of its owner, by position), in the plane tangent to a sphere at
    each place (from Earth-centered unit vectors, so that they are continuous
    across the antimeridian).
    """
    lon, lat = np.radians(longitude), np.radians(latitude)
    sin_lon, cos_lon = np.sin(lon)[owner], np.cos(lon)[owner]
    sin_lat, cos_lat = np.sin(lat)[owner], np.cos(lat)[owner]
    cell_lon, cell_lat = np.radians(cell_longitude), np.radians(cell_latitude)
    x = np.cos(cell_lat) * np.cos(cell_lon)
    y = np.cos(cell_lat) * np.sin(cell_lon)
    z = np.sin(cell_lat)
    east = -sin_lon * x + cos_lon * y
    north = -sin_lat * cos_lon * x - sin_lat * sin_lon * y + cos_lat * z
    facing = cos_lat * cos_lon * x + cos_lat * sin_lon * y + sin_lat * z
    radius = constants.EARTH_MEAN_RADIUS
    # cells on the far side of the sphere are not near
    east = np.where(facing > 0, east * radius, np.nan)
    north = np.where(facing > 0, north * radius, np.nan)
    return east, north


_EDGE_POINTS = 10
"""The points along each axis of a footprint (or of the bounds of each part
of a region) at which to find the share of it within the extent of a grid."""


def _destinations(
    longitude: np.ndarray, latitude: np.ndarray, east: np.ndarray, north: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the longitudes and latitudes (degrees) of offsets (meters) east and
    north of places (with shape (places, ...)), at their distances and
    bearings on a sphere.
    """
    shape = (-1,) + (1,) * (np.ndim(east) - 1)
    lon = np.radians(longitude).reshape(shape)
    lat = np.radians(latitude).reshape(shape)
    angle = np.hypot(east, north) / constants.EARTH_MEAN_RADIUS
    bearing = np.arctan2(east, north)
    sin_lat = np.sin(lat) * np.cos(angle) + np.cos(lat) * np.sin(angle) * np.cos(
        bearing
    )
    destination_lat = np.arcsin(np.clip(sin_lat, -1, 1))
    destination_lon = lon + np.arctan2(
        np.sin(bearing) * np.sin(angle) * np.cos(lat),
        np.cos(angle) - np.sin(lat) * sin_lat,
    )
    return (
        (np.degrees(destination_lon) + 180) % 360 - 180,
        np.degrees(destination_lat),
    )


class SampleWeights:
    """
    The weights of the cells of a grid near samples: over the footprint of
    each sample (`method="footprint"`), or inside the region of each
    observation (`method="area"`), with the area of each sample (the integral
    of its weights), and the share of each sample within the extent of the
    grid (see `inside`). Samples that are not weighted over cells take the
    value of their nearest cell, as do those whose footprints or regions have
    no cells (see `get_matrix`).
    """

    def __init__(
        self,
        observations: gpd.GeoDataFrame,
        grid: FieldGrid,
        areas: np.ndarray,
        method: str,
        footprint: str = "gaussian",
        nearest: tuple[np.ndarray, np.ndarray] | None = None,
    ):
        self.grid = grid
        self.areas = areas
        self.method = method
        self.footprint = footprint
        geometry = observations.geometry.to_numpy()
        self.longitude, self.latitude = get_centers(geometry)
        if method == "footprint":
            (
                self.along,
                self.cross,
                self.azimuth,
                self.reach,
                self.area,
            ) = _get_footprints(observations, footprint)
        elif method == "area":
            self.geometry = geometry
            self.reach, self.area = _get_regions(
                geometry, self.longitude, self.latitude
            )
        else:
            self.reach = self.area = np.zeros(len(observations))
        self.nearest, self.outside = (
            grid.nearest(self.longitude, self.latitude) if nearest is None else nearest
        )

    def is_weighted(self) -> np.ndarray:
        """
        Gets whether each sample is weighted over cells: whether its
        footprint (or region) is known, and larger than its nearest cell
        (else it takes the value of its nearest cell).
        """
        with np.errstate(invalid="ignore"):
            return (
                np.isfinite(self.reach)
                & (self.reach > 0)
                & np.isfinite(self.area)
                & (self.area > self.areas[self.nearest])
            )

    def _get_reach(self, rows: np.ndarray) -> np.ndarray:
        """
        Gets the distance (meters, on a sphere) within which to find the cells
        of samples (by position).
        """
        # (regions reach a distance on the ellipsoid, up to 1% more on a sphere)
        return self.reach[rows] * (1.0 if self.method == "footprint" else 1.01)

    def _get(self, rows: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the cells near samples (by position): the sample (in order) of
        each, its flat index, and its weight (with its area), of those with
        weight.
        """
        owner, index = self.grid.cells_within(
            self.longitude[rows], self.latitude[rows], self._get_reach(rows)
        )
        cell_longitude, cell_latitude = self.grid.positions(index)
        if self.method == "footprint":
            east, north = _local_offsets(
                self.longitude[rows],
                self.latitude[rows],
                cell_longitude,
                cell_latitude,
                owner,
            )
            azimuth = np.radians(self.azimuth[rows])
            sine, cosine = np.sin(azimuth)[owner], np.cos(azimuth)[owner]
            along = east * sine + north * cosine
            cross = east * cosine - north * sine
            weight = self._footprint_weights(rows[owner], along, cross)
        else:
            weight = self._is_inside(rows[owner], cell_longitude, cell_latitude)
        weight = np.nan_to_num(weight) * self.areas[index]
        found = weight > 0
        return owner[found], index[found], weight[found]

    def _is_inside(
        self, rows: np.ndarray, longitude: np.ndarray, latitude: np.ndarray
    ) -> np.ndarray:
        """
        Gets whether cells are inside regions (by position), as weights of 1
        or 0.
        """
        geometry = self.geometry[rows]
        longitude = (longitude + 180) % 360 - 180
        inside = shapely.contains_xy(geometry, longitude, latitude)
        # (of regions drawn beyond 180 degrees)
        west = np.flatnonzero((longitude <= 0) & ~inside)
        inside[west] = shapely.contains_xy(
            geometry[west], longitude[west] + 360, latitude[west]
        )
        # cells on the antimeridian, the edge of both parts of a split region
        seam = np.flatnonzero((longitude == -180) & ~inside)
        inside[seam] = shapely.intersects_xy(
            geometry[seam], -180.0, latitude[seam]
        ) & shapely.intersects_xy(geometry[seam], 180.0, latitude[seam])
        return inside.astype(float)

    def _get_parts(
        self, rows: np.ndarray
    ) -> Iterator[tuple[slice, np.ndarray, np.ndarray, np.ndarray]]:
        """
        Gets the cells of samples (by position) and their weights in parts, of
        about `_CHUNK` cells near them at once at most: the samples of each
        part (a slice of the rows), and the sample (in order, of all the
        rows), flat index, and weight of each cell.
        """
        weighted = self.is_weighted()[rows]
        size = np.ones(len(rows))
        size[weighted] += self.grid.estimate_cells(
            self.longitude[rows[weighted]],
            self.latitude[rows[weighted]],
            self._get_reach(rows[weighted]),
        )
        for part in _split(size, _CHUNK):
            among = part.start + np.flatnonzero(weighted[part])
            if len(among) == 0:
                yield part, np.zeros(0, int), np.zeros(0, int), np.zeros(0)
                continue
            owner, index, weight = self._get(rows[among])
            yield part, among[owner], index, weight

    def get_matrices(
        self, rows: np.ndarray
    ) -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray, Any]]:
        """
        Gets the weights of samples (by position), of about `_CELLS` cells
        at once: the samples of each chunk, whether each is not weighted over
        cells (or has none) and so has a weight of 1 for its nearest cell, the
        cells with any weight (flat indices), and the sparse matrix of the
        weights of the samples (rows) over those cells (columns).
        """
        parts, first, count = [], 0, 0
        for part, *cells in self._get_parts(rows):
            parts.append(cells)
            count += len(cells[0])
            if count >= _CELLS or part.stop == len(rows):
                owner, index, weight = (np.concatenate(x) for x in zip(*parts))
                yield self._get_matrix(
                    rows[first : part.stop], owner - first, index, weight
                )
                parts, first, count = [], part.stop, 0

    def _get_matrix(
        self,
        samples: np.ndarray,
        owner: np.ndarray,
        index: np.ndarray,
        weight: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, Any]:
        """
        Gets the sparse matrix of the weights of the cells of samples (see
        `get_matrices`).
        """
        from scipy.sparse import csr_array  # pylint: disable=import-outside-toplevel

        alone = np.bincount(owner, minlength=len(samples)) == 0
        owner = np.concatenate([owner, np.flatnonzero(alone)])
        index = np.concatenate([index, self.nearest[samples[alone]]])
        weight = np.concatenate([weight, np.ones(np.sum(alone))])
        cells, column = np.unique(index, return_inverse=True)
        matrix = csr_array((weight, (owner, column)), shape=(len(samples), len(cells)))
        return samples, alone, cells, matrix

    def _footprint_weights(
        self, rows: np.ndarray, along: np.ndarray, cross: np.ndarray
    ) -> np.ndarray:
        """
        Gets the weights of footprints (by position) at offsets (meters)
        along and across their tracks, with shape (samples, ...).
        """
        shape = (-1,) + (1,) * (np.ndim(along) - 1)
        size_along = self.along[rows].reshape(shape)
        size_cross = self.cross[rows].reshape(shape)
        if self.footprint == "gaussian":
            weight = np.exp(
                -4 * np.log(2) * ((along / size_along) ** 2 + (cross / size_cross) ** 2)
            )
            return np.where(
                np.hypot(along, cross) <= self.reach[rows].reshape(shape), weight, 0
            )
        return (
            (np.abs(along) <= size_along / 2) & (np.abs(cross) <= size_cross / 2)
        ).astype(float)

    def inside(self, rows: np.ndarray) -> np.ndarray:
        """
        Gets the share of the weight of samples (by position) within the
        extent of the grid (see `tatc.utils._grids.FieldGrid.nearest`): of
        the weights of points over each footprint (`_EDGE_POINTS` along each
        axis), or of points inside each region (over the bounds of each of
        its parts); or 1 for samples within the extent of a regular grid by
        more than their reach.
        """
        share = np.ones(len(rows))
        near = np.flatnonzero(~self._within_extent(rows))
        for start in range(0, len(near), 1024):
            chunk = near[start : start + 1024]
            if self.method == "footprint":
                longitude, latitude, weight, owner = self._footprint_points(rows[chunk])
            else:
                longitude, latitude, weight, owner = self._region_points(rows[chunk])
            _, outside = self.grid.nearest(longitude, latitude)
            total = np.bincount(owner, weights=weight, minlength=len(chunk))
            within = np.bincount(
                owner, weights=np.where(outside, 0, weight), minlength=len(chunk)
            )
            with np.errstate(invalid="ignore", divide="ignore"):
                share[chunk] = np.where(total > 0, within / total, 1.0)
        return share

    def _within_extent(self, rows: np.ndarray) -> np.ndarray:
        """
        Finds the samples (by position) within the extent of a regular grid
        (see `coordinate_extent`) by more than their reach (none, of other
        grids).
        """
        if self.grid.kind != "regular":
            return np.zeros(len(rows), dtype=bool)
        latitude = self.latitude[rows]
        angle = np.degrees(self.reach[rows] / constants.EARTH_MEAN_RADIUS)
        low, high = coordinate_extent(self.grid.latitude)
        within = ((latitude - angle >= low) | (low <= -90)) & (
            (latitude + angle <= high) | (high >= 90)
        )
        low, high = coordinate_extent(self.grid.longitude)
        if high - low < 360 - 1e-9:
            longitude = self.grid.to_field_longitudes(self.longitude[rows])
            farthest = np.minimum(np.abs(latitude) + angle, 89.9)
            width = angle / np.cos(np.radians(farthest))
            within &= (longitude - width >= low) & (longitude + width <= high)
        return within

    def _footprint_points(
        self, rows: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets points over footprints (by position): the longitudes, latitudes,
        and weights of a lattice over each footprint's sides (uniform) or the
        square of its reach (Gaussian), and the sample (in order) of each.
        """
        step = (np.arange(_EDGE_POINTS) + 0.5) / _EDGE_POINTS - 0.5
        if self.footprint == "gaussian":
            sides = np.column_stack([2 * self.reach[rows], 2 * self.reach[rows]])
        else:
            sides = np.column_stack([self.along[rows], self.cross[rows]])
        along = np.broadcast_to(
            (sides[:, 0, None] * step)[:, :, None],
            (len(rows), _EDGE_POINTS, _EDGE_POINTS),
        )
        cross = np.broadcast_to(
            (sides[:, 1, None] * step)[:, None, :],
            (len(rows), _EDGE_POINTS, _EDGE_POINTS),
        )
        weight = self._footprint_weights(rows, along, cross)
        azimuth = np.radians(self.azimuth[rows])[:, None, None]
        east = along * np.sin(azimuth) + cross * np.cos(azimuth)
        north = along * np.cos(azimuth) - cross * np.sin(azimuth)
        longitude, latitude = _destinations(
            self.longitude[rows], self.latitude[rows], east, north
        )
        owner = np.repeat(np.arange(len(rows)), _EDGE_POINTS**2)
        return longitude.ravel(), latitude.ravel(), weight.ravel(), owner

    def _region_points(
        self, rows: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets points inside regions (by position): the longitudes, latitudes,
        and weights of a lattice over the bounds of each part of each region
        (those inside it, weighted by the cosines of their latitudes to sum
        to the part's area, or else its representative point), and the
        sample (in order) of each.
        """
        parts, owner = shapely.get_parts(self.geometry[rows], return_index=True)
        count = len(parts)
        bounds = shapely.bounds(parts)
        step = (np.arange(_EDGE_POINTS) + 0.5) / _EDGE_POINTS
        shape = (count, _EDGE_POINTS, _EDGE_POINTS)
        longitude = np.broadcast_to(
            (bounds[:, 0, None] + (bounds[:, 2] - bounds[:, 0])[:, None] * step)[
                :, None, :
            ],
            shape,
        ).reshape(count, -1)
        latitude = np.broadcast_to(
            (bounds[:, 1, None] + (bounds[:, 3] - bounds[:, 1])[:, None] * step)[
                :, :, None
            ],
            shape,
        ).reshape(count, -1)
        weight = shapely.contains_xy(parts[:, None], longitude, latitude) * np.cos(
            np.radians(latitude)
        )
        total = weight.sum(axis=1)
        part_area = shapely.area(parts) * np.cos(
            np.radians(shapely.get_y(shapely.centroid(parts)))
        )
        with np.errstate(invalid="ignore", divide="ignore"):
            weight = np.where(total[:, None] > 0, weight / total[:, None], 0)
        # parts without points of the lattice inside: their representative points
        point = shapely.point_on_surface(parts)
        return (
            np.concatenate([longitude.ravel(), shapely.get_x(point)]),
            np.concatenate([latitude.ravel(), shapely.get_y(point)]),
            np.concatenate(
                [
                    (weight * part_area[:, None]).ravel(),
                    np.where(total > 0, 0.0, part_area),
                ]
            ),
            np.concatenate([np.repeat(owner, _EDGE_POINTS**2), owner]),
        )


def _get_regions(
    geometry: np.ndarray, longitude: np.ndarray, latitude: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the distance (meters) from the center of each region (see
    `get_centers`) within which to find its cells (to the farthest point of
    the bounds of any of its parts), and its area (square meters, zero for
    points and lines), with its edges straight in longitude and latitude, as
    its cells are found inside it (an edge along a parallel around the globe
    is a point, along geodesics).

    The farthest point of bounds is on their meridian farthest from that of
    the center (as distances grow with the difference of longitude at any
    latitude): at one of their corners, or, more than 90 degrees from the
    center's meridian, between them, at the latitude nearest that of the
    farthest point of the meridian.
    """
    # pylint: disable=import-outside-toplevel
    from pyproj import Geod

    geod = Geod(ellps="WGS84")
    parts, owner = shapely.get_parts(geometry, return_index=True)
    bounds = shapely.bounds(parts)
    reach = np.zeros(len(geometry))
    west, south, east, north = bounds.T
    # the greatest difference of longitude, of 180 degrees if within the bounds
    middle = (west + east) / 2 - longitude[owner]
    middle = np.abs((middle + 180) % 360 - 180)
    difference = np.radians(np.minimum(middle + (east - west) / 2, 180))
    center = np.radians(latitude[owner])
    farthest = np.degrees(
        np.arctan2(-np.sin(center), -np.cos(center) * np.cos(difference))
    )
    for parallel in (south, north, np.clip(farthest, south, north)):
        _, _, distance = geod.inv(
            longitude[owner],
            latitude[owner],
            longitude[owner] + np.degrees(difference),
            parallel,
        )
        np.fmax.at(reach, owner, np.asarray(distance, dtype=float))
    area = shapely.area(project_equal_area(geometry)) * constants.EARTH_MEAN_RADIUS**2
    return reach, area


def _split(sizes: np.ndarray, most: float) -> Iterator[slice]:
    """
    Splits items in order, by their sizes, into slices whose sizes add up to at
    most a total (or of one item).
    """
    ends = np.cumsum(sizes)
    first = 0
    while first < len(sizes):
        before = ends[first - 1] if first else 0.0
        last = max(int(np.searchsorted(ends, before + most, side="right")), first + 1)
        yield slice(first, last)
        first = last


@dataclass(frozen=True)
class TimeSteps:
    """
    The time steps of a field at which to sample each observation (see
    `tatc.analysis._fields.get_time_steps`).

    Attributes:
        first (numpy.ndarray): The first step of each.
        following (numpy.ndarray): The next step of each.
        fraction (numpy.ndarray): The fraction toward the next step.
        outside (numpy.ndarray): Whether each is outside the field's period.
    """

    first: np.ndarray
    following: np.ndarray
    fraction: np.ndarray
    outside: np.ndarray


class FieldSlices:
    """
    The values of a field at its time steps, in blocks of its other dimensions
    (such as its levels) besides those of its grid, read as needed.

    Args:
        field (xarray.DataArray): The field.
        grid (FieldGrid): Its grid.
        time_dim (str): Its time dimension, if it has it (else its values are
            of any time).
    """

    def __init__(self, field: Any, grid: FieldGrid, time_dim: str):
        self.time_dim = time_dim
        self.has_time = time_dim in field.dims
        self.dims = tuple(
            dim for dim in field.dims if dim != time_dim and dim not in grid.dims
        )
        self.shape = tuple(field.sizes[dim] for dim in self.dims)
        times = (time_dim,) if self.has_time else ()
        self.field = field.transpose(*times, *self.dims, *grid.dims)
        self.cells = int(np.prod(grid.shape))

    def get_blocks(self) -> Iterator[tuple]:
        """
        Gets the blocks: the index of each along the other dimensions.
        """
        if not self.dims:
            yield ()
            return
        size = max(1, _BLOCK // max(self.cells, 1))
        for index in product(*(range(count) for count in self.shape[:-1])):
            for first in range(0, self.shape[-1], size):
                yield (*index, slice(first, first + size))

    def read(self, step: int, block: tuple, cells: np.ndarray) -> np.ndarray:
        """
        Reads the values of a block at a time step, with shape (cells, levels).
        """
        time = (int(step),) if self.has_time else ()
        values = self.field[(*time, *block)].to_numpy()
        return values.reshape(-1, self.cells)[:, cells].T.astype(float, order="C")


def _weigh_block(
    matrix: Any, fraction: np.ndarray, values: Sequence[np.ndarray]
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the sums, with shape (samples, levels), of the values of cells
    weighted by a matrix (samples, cells), and of the weights of the cells
    with values, at one time step or interpolated by a fraction between two.
    A cell needs a value at each step that a sample takes.
    """
    known = [np.isfinite(value) for value in values]
    shape = (matrix.shape[0], values[0].shape[1])
    total, weight = np.zeros(shape), np.zeros(shape)
    for rows, among in (
        (fraction == 0, (0,)),
        ((fraction > 0) & (fraction < 1), (0, 1)),
        (fraction == 1, (1,)),
    ):
        if not rows.any():
            continue
        part = matrix if rows.all() else matrix[np.flatnonzero(rows)]
        valid = np.logical_and.reduce([known[k] for k in among])
        whole = valid.all()
        weight[rows] = (
            part.sum(axis=1)[:, None] if whole else part @ valid.astype(float)
        )
        for k in among:
            share = fraction[rows] if k else 1 - fraction[rows]
            value = values[k] if whole else np.where(valid, values[k], 0.0)
            total[rows] += share[:, None] * (part @ value)
    return total, weight


def compute_weighted_means(
    weights: SampleWeights,
    fields: Sequence[FieldSlices],
    steps: TimeSteps,
    min_valid_fraction: float,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """
    Computes the mean of each field over the footprint or region of each
    sample (see `tatc.analysis.sample_field`), at each of the field's levels:
    of its cells, weighted by the footprint (or inside the region) and by
    their areas, at the nearest time step or interpolated linearly between
    two (or the value of its nearest cell, if no cell has weight). The weights
    of a sample are computed once, for all fields and levels, and the values
    of one time step (or two) are read at once.

    Args:
        weights (SampleWeights): The weights of the cells of the samples.
        fields (Sequence[FieldSlices]): The fields, on the same grid.
        steps (TimeSteps): The time steps of the samples.
        min_valid_fraction (float): The least share for a sample to have a
            value.

    Returns:
        list[tuple[numpy.ndarray, numpy.ndarray]]: the means of each field,
            and the share of each sample's weight on cells with values (the
            share of the weight of its cells on those with values, times the
            share of the sample within the extent of the grid, see
            `SampleWeights.inside`), with shape (samples, levels, ...)
    """
    count = len(weights.nearest)
    results = [
        (np.full((count, *f.shape), np.nan), np.zeros((count, *f.shape)))
        for f in fields
    ]
    # (fields without a time have values for samples outside the period)
    sampled = ~steps.outside | (not all(field.has_time for field in fields))
    inside = np.ones(count)
    rows = np.flatnonzero(weights.is_weighted() & sampled)
    inside[rows] = weights.inside(rows)
    unsized = (weights.method == "footprint") & ~np.isfinite(weights.reach)
    for first in np.unique(steps.first[sampled]):
        group = np.flatnonzero((steps.first == first) & sampled)
        for chunk, alone, cells, matrix in weights.get_matrices(group):
            taken = steps.first[chunk[0]], steps.following[chunk[0]]
            # the nearest cell, of a sample without others, may be outside
            beyond = alone & weights.outside[chunk]
            for field, (means, shares) in zip(fields, results):
                fraction = steps.fraction[chunk] * field.has_time
                known = ~beyond & ~(steps.outside[chunk] & field.has_time)
                for block in field.get_blocks():
                    values = [field.read(taken[0], block, cells)]
                    if np.any(fraction > 0):
                        values.append(field.read(taken[1], block, cells))
                    total, weight = _weigh_block(matrix, fraction, values)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        mean = total / weight
                        share = weight / matrix.sum(axis=1)[:, None]
                        share *= inside[chunk][:, None]
                    mean[~known] = np.nan
                    share[~known] = 0.0
                    # footprints without sizes: of an unknown share
                    share[known & unsized[chunk]] = np.nan
                    with np.errstate(invalid="ignore"):
                        mean[share < min_valid_fraction - _TOLERANCE] = np.nan
                    shape = means[(chunk, *block)].shape
                    means[(chunk, *block)] = mean.reshape(shape)
                    shares[(chunk, *block)] = share.reshape(shape)
    return results
