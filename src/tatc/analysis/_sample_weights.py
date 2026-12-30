"""
The weights of the cells of a field's grid in samples: over their footprints,
inside their regions, or of the nearest cell of each (see
`tatc.analysis._weighted_means`, which applies them to fields).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterator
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

_EDGE_POINTS = 10
"""The points along each axis of a footprint (or of the bounds of each part
of a region) at which to find the share of it within the extent of a grid."""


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


class SampleWeights:
    """
    The weights of the cells of a grid for samples that take the value of their
    nearest cell. Its subclasses weight cells near each sample: those over its
    footprint (`FootprintWeights`), or inside its region (`RegionWeights`).
    Their samples whose footprints or regions have no cells take the value of
    their nearest cell, too (see `get_matrices`).

    Attributes:
        grid (FieldGrid): The grid.
        areas (numpy.ndarray): The areas (square meters) of its cells.
        longitude (numpy.ndarray): The longitude (degrees) of the center of
            each sample.
        latitude (numpy.ndarray): The latitude (degrees) of each.
        nearest (numpy.ndarray): The nearest cell (flat index) of each.
        outside (numpy.ndarray): Whether each is outside the extent of the
            grid.
        reach (numpy.ndarray): The distance (meters) from the center of each
            within which cells have weight.
        area (numpy.ndarray): The area (square meters) of each: the integral of
            its weights.
    """

    _REACH_MARGIN = 1.0
    """The ratio of the distance on a sphere within which to find the cells of
    samples to their reach."""

    def __init__(
        self,
        observations: gpd.GeoDataFrame,
        grid: FieldGrid,
        areas: np.ndarray | None = None,
        nearest: tuple[np.ndarray, np.ndarray] | None = None,
    ):
        """
        Args:
            observations (geopandas.GeoDataFrame): The observations sampled.
            grid (FieldGrid): The grid.
            areas (numpy.ndarray | None): The areas of its cells, by which they
                are weighted, or `None` for samples of their nearest cells.
            nearest (tuple[numpy.ndarray, numpy.ndarray] | None): The nearest
                cell of each sample and whether each is outside the extent of
                the grid, or `None` to find them.
        """
        self.grid = grid
        self.areas = (
            np.broadcast_to(1.0, int(np.prod(grid.shape))) if areas is None else areas
        )
        self.longitude, self.latitude = get_centers(observations.geometry.to_numpy())
        self.nearest, self.outside = (
            grid.nearest(self.longitude, self.latitude) if nearest is None else nearest
        )
        self.reach = self.area = np.zeros(len(observations))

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

    def is_unsized(self) -> np.ndarray:
        """
        Gets whether the size of each sample is not known, so that neither is
        the share of its weight on cells with values.
        """
        return np.zeros(len(self.nearest), dtype=bool)

    def _weigh_cells(
        self,
        rows: np.ndarray,
        owner: np.ndarray,
        longitude: np.ndarray,
        latitude: np.ndarray,
    ) -> np.ndarray:
        """
        Gets the weights, besides their areas, of cells at places, each near
        one (its owner, in order) of samples (by position): none, as samples
        take their nearest cell.
        """
        # pylint: disable=unused-argument
        return np.zeros(len(owner))

    def _get_points(
        self, rows: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets points over samples (by position) by which to find the share of
        each within the extent of the grid: their longitudes, latitudes, and
        weights, and the sample (in order) of each. They are the centers of the
        samples, whose value is that of one cell.
        """
        count = len(rows)
        return (
            self.longitude[rows],
            self.latitude[rows],
            np.ones(count),
            np.arange(count),
        )

    def _get_cells(self, rows: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the cells near samples (by position): the sample (in order) of
        each, its flat index, and its weight (with its area), of those with
        weight.
        """
        owner, index = self.grid.cells_within(
            self.longitude[rows],
            self.latitude[rows],
            self.reach[rows] * self._REACH_MARGIN,
        )
        weight = self._weigh_cells(rows, owner, *self.grid.positions(index))
        weight = np.nan_to_num(weight) * self.areas[index]
        found = weight > 0
        return owner[found], index[found], weight[found]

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
            self.reach[rows[weighted]] * self._REACH_MARGIN,
        )
        for part in _split(size, _CHUNK):
            among = part.start + np.flatnonzero(weighted[part])
            if len(among) == 0:
                yield part, np.zeros(0, int), np.zeros(0, int), np.zeros(0)
                continue
            owner, index, weight = self._get_cells(rows[among])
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

    def get_share_inside(self, rows: np.ndarray) -> np.ndarray:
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
            longitude, latitude, weight, owner = self._get_points(rows[chunk])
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


class FootprintWeights(SampleWeights):
    """
    The weights of the cells of a grid over the footprint of each sample: those
    of its beam (a Gaussian) or of its extent (uniform), and of their areas.

    Args:
        observations (geopandas.GeoDataFrame): The observations sampled, with
            the sizes and azimuths of their samples (see
            `tatc.analysis.compute_sample_sizes`).
        grid (FieldGrid): The grid.
        areas (numpy.ndarray): The areas (square meters) of its cells.
        shape (str): The shape of footprints: `"gaussian"` or `"uniform"`.
    """

    def __init__(
        self,
        observations: gpd.GeoDataFrame,
        grid: FieldGrid,
        areas: np.ndarray,
        shape: str,
    ):
        super().__init__(observations, grid, areas)
        self.shape = shape
        self.along, self.cross, self.azimuth, self.reach, self.area = _get_footprints(
            observations, shape
        )

    def is_unsized(self) -> np.ndarray:
        """
        Gets whether the size or azimuth of each footprint is not known.
        """
        return ~np.isfinite(self.reach)

    def _weigh_cells(
        self,
        rows: np.ndarray,
        owner: np.ndarray,
        longitude: np.ndarray,
        latitude: np.ndarray,
    ) -> np.ndarray:
        """
        Gets the weights of footprints (by position) at the places of cells,
        each near one of them (its owner, in order).
        """
        east, north = _local_offsets(
            self.longitude[rows], self.latitude[rows], longitude, latitude, owner
        )
        azimuth = np.radians(self.azimuth[rows])
        sine, cosine = np.sin(azimuth)[owner], np.cos(azimuth)[owner]
        along = east * sine + north * cosine
        cross = east * cosine - north * sine
        return self._weigh_offsets(rows[owner], along, cross)

    def _weigh_offsets(
        self, rows: np.ndarray, along: np.ndarray, cross: np.ndarray
    ) -> np.ndarray:
        """
        Gets the weights of footprints (by position) at offsets (meters)
        along and across their tracks, with shape (samples, ...).
        """
        shape = (-1,) + (1,) * (np.ndim(along) - 1)
        size_along = self.along[rows].reshape(shape)
        size_cross = self.cross[rows].reshape(shape)
        if self.shape == "gaussian":
            weight = np.exp(
                -4 * np.log(2) * ((along / size_along) ** 2 + (cross / size_cross) ** 2)
            )
            return np.where(
                np.hypot(along, cross) <= self.reach[rows].reshape(shape), weight, 0
            )
        return (
            (np.abs(along) <= size_along / 2) & (np.abs(cross) <= size_cross / 2)
        ).astype(float)

    def _get_points(
        self, rows: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets points over footprints (by position): the longitudes, latitudes,
        and weights of a lattice over each footprint's sides (uniform) or the
        square of its reach (Gaussian), and the sample (in order) of each.
        """
        step = (np.arange(_EDGE_POINTS) + 0.5) / _EDGE_POINTS - 0.5
        if self.shape == "gaussian":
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
        weight = self._weigh_offsets(rows, along, cross)
        azimuth = np.radians(self.azimuth[rows])[:, None, None]
        east = along * np.sin(azimuth) + cross * np.cos(azimuth)
        north = along * np.cos(azimuth) - cross * np.sin(azimuth)
        longitude, latitude = _destinations(
            self.longitude[rows], self.latitude[rows], east, north
        )
        owner = np.repeat(np.arange(len(rows)), _EDGE_POINTS**2)
        return longitude.ravel(), latitude.ravel(), weight.ravel(), owner


class RegionWeights(SampleWeights):
    """
    The weights of the cells of a grid inside the region of each observation:
    their areas.

    Args:
        observations (geopandas.GeoDataFrame): The observations sampled.
        grid (FieldGrid): The grid.
        areas (numpy.ndarray): The areas (square meters) of its cells.
    """

    _REACH_MARGIN = 1.01
    """Regions reach a distance on the ellipsoid, up to 1% more on a sphere."""

    def __init__(
        self, observations: gpd.GeoDataFrame, grid: FieldGrid, areas: np.ndarray
    ):
        super().__init__(observations, grid, areas)
        self.geometry = observations.geometry.to_numpy()
        self.reach, self.area = _get_regions(
            self.geometry, self.longitude, self.latitude
        )

    def _weigh_cells(
        self,
        rows: np.ndarray,
        owner: np.ndarray,
        longitude: np.ndarray,
        latitude: np.ndarray,
    ) -> np.ndarray:
        """
        Gets whether cells are inside regions (by position), each near one of
        them (its owner, in order), as weights of 1 or 0.
        """
        geometry = self.geometry[rows[owner]]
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

    def _get_points(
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
