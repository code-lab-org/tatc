"""
Internal helper to open the rasters of `tatc.preprocess.raster` and
`tatc.preprocess.terrain`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import os
from collections.abc import Iterator
from contextlib import contextmanager

try:
    import rasterio
except ImportError as error:
    raise ImportError(
        "tatc.preprocess requires the optional 'rasterio' dependency to read "
        'rasters; install it via `pip install "tatc[preprocess]"`.'
    ) from error

_LISTING_OPTION = "GDAL_DISABLE_READDIR_ON_OPEN"


def is_remote(path: str | os.PathLike) -> bool:
    """Whether a raster is read over HTTP(S)."""
    return os.fspath(path).startswith(("http://", "https://", "/vsicurl/"))


@contextmanager
def open_raster(path: str | os.PathLike) -> Iterator[rasterio.DatasetReader]:
    """
    Opens a raster: a local file, a path of one of GDAL's virtual file
    systems, or an HTTP(S) URL, of which only the parts needed of a
    Cloud-Optimized GeoTIFF (COG) are read (by GDAL's `/vsicurl/`), without
    first looking for other files beside it (unless GDAL's
    `GDAL_DISABLE_READDIR_ON_OPEN` is set in the environment).

    Args:
        path (str | os.PathLike): The path or URL.

    Yields:
        rasterio.DatasetReader: the open raster
    """
    path = os.fspath(path)
    options = {}
    if is_remote(path) and _LISTING_OPTION not in os.environ:
        options[_LISTING_OPTION] = "EMPTY_DIR"
    if path.startswith(("http://", "https://")):
        path = f"/vsicurl/{path}"
    with rasterio.Env(**options), rasterio.open(path) as dataset:
        yield dataset
