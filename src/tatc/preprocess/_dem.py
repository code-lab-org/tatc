"""
Internal helpers to read digital elevation models (DEMs) around points and to
sample them, for `tatc.preprocess.terrain`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import os
from collections.abc import Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import NamedTuple

import numpy as np
from pyproj import Transformer

from .._core.warnings import warn
from ._rasters import is_remote, open_raster

# (after the module that explains how to install rasterio, if it is missing)
import rasterio  # pylint: disable=wrong-import-order,wrong-import-position
from rasterio.errors import RasterioIOError  # pylint: disable=wrong-import-order
from rasterio.windows import Window  # pylint: disable=wrong-import-order

DemPaths = str | os.PathLike | Sequence[str | os.PathLike]
"""One or more DEM raster sources."""

_MAX_READERS = 8
"""The most remote DEM sources read at once."""

_MISSING = ("response code: 404", "does not exist")
"""The errors of GDAL for a remote source that does not exist."""

_EDGE_TOLERANCE = 1e-6
"""The share of a cell of a DEM by which a point on its edge may be beyond it
by rounding."""

_PADDING = 2
"""The cells of a DEM read beyond those that contain the points sampled, for
interpolation between the cells around them."""


class Tile(NamedTuple):
    """
    A window of a DEM: its elevations (meters, `NaN` without data), the affine
    transform of its columns and rows to coordinates, and the projection from
    longitudes and latitudes (degrees) to them, or `None` if they are
    longitudes and latitudes.
    """

    elevations: np.ndarray
    transform: rasterio.Affine
    projection: Transformer | None = None

    def to_pixels(
        self, longitudes: np.ndarray, latitudes: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Converts longitudes and latitudes to fractional columns and rows,
        whatever the convention of the longitudes (-180 to 180 or 0 to 360
        degrees) or that of the DEM.
        """
        transform = self.transform
        if self.projection is not None:
            return _to_pixel_coordinates(
                transform, *self.projection.transform(longitudes, latitudes)
            )
        rows, columns = self.elevations.shape
        west = transform.c + min(transform.a * columns, 0) + min(transform.b * rows, 0)
        # (by more than rounding west of the window)
        turns = np.floor((longitudes - west) / 360 + 1e-12)
        return _to_pixel_coordinates(transform, longitudes - 360 * turns, latitudes)

    def to_coordinates(
        self, columns: np.ndarray, rows: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """Converts fractional columns and rows to longitudes and latitudes."""
        t = self.transform
        x = t.a * columns + t.b * rows + t.c
        y = t.d * columns + t.e * rows + t.f
        if self.projection is None:
            return x, y
        return self.projection.transform(x, y, direction="INVERSE")


def _to_pixel_coordinates(
    transform: rasterio.Affine, longitudes: np.ndarray, latitudes: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Converts longitudes/latitudes to fractional (column, row) pixel
    coordinates of a raster with an affine transform, applying the inverse
    transform's coefficients directly (rather than its operators, which
    differ between versions of `affine`).

    Args:
        transform (rasterio.Affine): The raster's affine transform.
        longitudes (numpy.ndarray): Longitudes (decimal degrees), or the
            eastings of a projection.
        latitudes (numpy.ndarray): Latitudes (decimal degrees), or the
            northings of a projection.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: The column and row coordinates.
    """
    inverse = ~transform
    return (
        inverse.a * longitudes + inverse.b * latitudes + inverse.c,
        inverse.d * longitudes + inverse.e * latitudes + inverse.f,
    )


def _get_projection(dataset: rasterio.DatasetReader) -> Transformer | None:
    """
    Gets the projection of a DEM from longitudes and latitudes, or `None` if it
    is in them (as one without a coordinate reference system is taken to be).
    """
    if dataset.crs is None or not dataset.crs.is_projected:
        return None
    return Transformer.from_crs("EPSG:4326", dataset.crs.to_wkt(), always_xy=True)


def _to_arc(longitudes: np.ndarray) -> np.ndarray:
    """
    Shifts longitudes (degrees) by whole turns to the shortest arc that spans
    them, so that those on both sides of the antimeridian are together.
    """
    ordered = np.unique(np.mod(longitudes, 360))
    gaps = np.diff(ordered, append=ordered[0] + 360)
    west = ordered[(np.argmax(gaps) + 1) % len(ordered)] - 1e-9
    return longitudes - 360 * np.floor((longitudes - west) / 360)


def _get_span(index: np.ndarray, size: int) -> tuple[int, int]:
    """
    Gets the first and number of the columns (or rows) that contain points at
    fractional columns, and those around them, within a DEM of a size.
    """
    start = max(math.floor(np.min(index)) - _PADDING, 0)
    stop = min(math.floor(np.max(index)) + 1 + _PADDING, size)
    return start, stop - start


def read_source(
    path: str | os.PathLike, longitudes: np.ndarray, latitudes: np.ndarray
) -> list[Tile] | None:
    """
    Reads the windows of a DEM source around points: only those needed (in a
    single request for a remote Cloud-Optimized GeoTIFF), rather than the
    entire source or each point.

    Args:
        path (str | os.PathLike): A local file path or HTTP(S) URL.
        longitudes (numpy.ndarray): The longitudes (degrees) of the points,
            of one arc (see `_to_arc`).
        latitudes (numpy.ndarray): The latitudes (degrees) of the points.

    Returns:
        list[Tile] | None: The windows: one, none if the points are outside
            the source, or one on each side of the ends of the longitudes of a
            source around the globe; or `None` if a remote source does not
            exist.
    """
    tiles = []
    try:
        with open_raster(path) as dataset:
            projection = _get_projection(dataset)
            turns = range(1)
            if projection is None:
                left, _, right, _ = dataset.bounds
                turns = range(
                    math.floor((left - np.max(longitudes)) / 360),
                    math.ceil((right - np.min(longitudes)) / 360) + 1,
                )
            else:
                # (infinite where the projection has no coordinates)
                longitudes, latitudes = projection.transform(longitudes, latitudes)
            scale, offset = dataset.scales[0], dataset.offsets[0]
            for turn in turns:
                columns, rows = _to_pixel_coordinates(
                    dataset.transform, longitudes + 360 * turn, latitudes
                )
                near = (
                    (columns >= -_PADDING)
                    & (columns <= dataset.width + _PADDING)
                    & (rows >= -_PADDING)
                    & (rows <= dataset.height + _PADDING)
                )
                if not np.any(near):
                    continue
                column, width = _get_span(columns[near], dataset.width)
                row, height = _get_span(rows[near], dataset.height)
                window = Window(column, row, width, height)
                data = dataset.read(1, window=window, masked=True)
                # (single precision, unless the DEM has more)
                values = data.astype(np.result_type(data.dtype, np.float32))
                values = values.filled(np.nan)
                if (scale, offset) != (1, 0):
                    values = values * scale + offset
                tiles.append(Tile(values, dataset.window_transform(window), projection))
    except RasterioIOError as error:
        if is_remote(path) and any(text in str(error) for text in _MISSING):
            return None
        raise
    return tiles


def get_paths(dem_paths: DemPaths) -> list[str | os.PathLike]:
    """Gets a list of DEM sources."""
    if isinstance(dem_paths, (str, os.PathLike)):
        return [dem_paths]
    return list(dem_paths)


def read_tiles(
    dem_paths: DemPaths, longitudes: np.ndarray, latitudes: np.ndarray
) -> list[Tile]:
    """
    Reads the windows of DEM sources around points (see `read_source`),
    several remote sources at once. Warns of remote sources that do not exist
    (such as of tiles of the open sea), which are left out.

    Args:
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]): The
            sources.
        longitudes (numpy.ndarray): The longitudes (degrees) of the points
            (`NaN` for none).
        latitudes (numpy.ndarray): The latitudes (degrees) of the points.

    Returns:
        list[Tile]: The windows, in the order of the sources.

    Raises:
        ValueError: If no source overlaps the points.
    """
    paths = get_paths(dem_paths)
    known = np.isfinite(longitudes) & np.isfinite(latitudes)
    if not np.any(known):
        return []
    longitudes, latitudes = _to_arc(longitudes[known]), latitudes[known]
    if len(paths) > 1 and all(is_remote(path) for path in paths):
        # (the options of a `rasterio.Env` are those of its thread alone)
        options = rasterio.env.getenv() if rasterio.env.hasenv() else {}

        def read(path: str | os.PathLike) -> list[Tile] | None:
            with rasterio.Env(**options):
                return read_source(path, longitudes, latitudes)

        with ThreadPoolExecutor(min(_MAX_READERS, len(paths))) as executor:
            sources = list(executor.map(read, paths))
    else:
        sources = [read_source(path, longitudes, latitudes) for path in paths]
    missing = [
        os.path.basename(path) for path, tiles in zip(paths, sources) if tiles is None
    ]
    tiles = [tile for source in sources for tile in source or []]
    if not tiles:
        raise ValueError(
            "None of the provided DEM sources overlap the points"
            + (f" ({len(missing)} do not exist)." if missing else ".")
        )
    if missing:
        warn(
            f"{len(missing)} of {len(paths)} DEM sources do not exist (as for tiles "
            f"of the open sea), so their terrain is unknown: {', '.join(missing)}"
        )
    return tiles


def lookup_elevations(
    tiles: Sequence[Tile], longitudes: np.ndarray, latitudes: np.ndarray
) -> np.ndarray:
    """
    Looks up terrain elevations at specified longitudes/latitudes, each
    from the first tile whose extent contains it with valid data.

    Args:
        tiles (Sequence[Tile]): Windows of DEMs (see `read_tiles`).
        longitudes (numpy.ndarray): Longitudes (decimal degrees) of the
            sample points.
        latitudes (numpy.ndarray): Latitudes (decimal degrees) of the
            sample points, with the same shape as `longitudes`.

    Returns:
        numpy.ndarray: The sampled elevations (meters), with the same
        shape as `longitudes`; `numpy.nan` where no tile covers a point
        with valid data.
    """
    shape = np.shape(longitudes)
    longitudes, latitudes = np.ravel(longitudes), np.ravel(latitudes)
    elevations = np.full(longitudes.shape, np.nan)
    pending = np.flatnonzero(np.isfinite(longitudes) & np.isfinite(latitudes))
    for tile in tiles:
        if len(pending) == 0:
            break
        height, width = tile.elevations.shape
        columns, rows = tile.to_pixels(longitudes[pending], latitudes[pending])
        inside = (
            (columns >= -_EDGE_TOLERANCE)
            & (columns <= width + _EDGE_TOLERANCE)
            & (rows >= -_EDGE_TOLERANCE)
            & (rows <= height + _EDGE_TOLERANCE)
        )
        # (a point on the last edge is in the last cell)
        elevations[pending[inside]] = tile.elevations[
            np.clip(rows[inside].astype(int), 0, height - 1),
            np.clip(columns[inside].astype(int), 0, width - 1),
        ]
        pending = pending[np.isnan(elevations[pending])]
    return elevations.reshape(shape)


def interpolate_elevations(
    tiles: Sequence[Tile], longitudes: np.ndarray, latitudes: np.ndarray
) -> np.ndarray:
    """
    Interpolates terrain elevations bilinearly between the centers of DEM
    cells at specified longitudes/latitudes, each on the grid of the first
    tile within a cell of it whose surrounding cell centers have valid data,
    in that tile or any other (so that points between the cells of adjacent,
    aligned tiles, as of the Copernicus DEM, are interpolated across the
    seam). Unlike the nearest-cell lookup of `lookup_elevations`, elevations
    vary continuously, so finite differences over distances near the cell
    size give smooth slopes.

    Args:
        tiles (Sequence[Tile]): Windows of DEMs (see `read_tiles`).
        longitudes (numpy.ndarray): Longitudes (decimal degrees) of the
            sample points.
        latitudes (numpy.ndarray): Latitudes (decimal degrees) of the
            sample points, with the same shape as `longitudes`.

    Returns:
        numpy.ndarray: The interpolated elevations (meters), with the same
        shape as `longitudes`; `numpy.nan` where no tile surrounds a point
        with valid data.
    """
    shape = np.shape(longitudes)
    longitudes, latitudes = np.ravel(longitudes), np.ravel(latitudes)
    elevations = np.full(longitudes.shape, np.nan)
    pending = np.flatnonzero(np.isfinite(longitudes) & np.isfinite(latitudes))
    for index, tile in enumerate(tiles):
        if len(pending) == 0:
            break
        height, width = tile.elevations.shape
        columns, rows = tile.to_pixels(longitudes[pending], latitudes[pending])
        inside = (
            (columns >= -0.5)
            & (columns < width + 0.5)
            & (rows >= -0.5)
            & (rows < height + 0.5)
        )
        # the cell center before each point, and the fraction to the next
        column, row = np.floor(columns[inside] - 0.5), np.floor(rows[inside] - 0.5)
        u, v = columns[inside] - 0.5 - column, rows[inside] - 0.5 - row
        others = [*tiles[:index], *tiles[index + 1 :]]
        interpolated = np.zeros(len(column))
        for i, j, weight in (
            (0, 0, (1 - u) * (1 - v)),
            (1, 0, u * (1 - v)),
            (0, 1, (1 - u) * v),
            (1, 1, u * v),
        ):
            interpolated += weight * lookup_elevations(
                [tile, *others], *tile.to_coordinates(column + i + 0.5, row + j + 0.5)
            )
        elevations[pending[inside]] = interpolated
        pending = pending[np.isnan(elevations[pending])]
    return elevations.reshape(shape)
