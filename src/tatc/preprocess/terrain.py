"""
Terrain-based preprocessing utilities: derive a `TerrainMask` for a
ground-based radar station or a fixed surface platform by sampling a
digital elevation model (DEM) for terrain obstructions, and the terrain
slope, aspect, and local incidence angle at observed targets.

A convenient, public, global, 30-meter-resolution DEM requiring no
authentication is the Copernicus DEM GLO-30 dataset, hosted on AWS Open
Data (https://registry.opendata.aws/copernicus-dem/) as Cloud-Optimized
GeoTIFFs (COGs) tiled on a 1x1-degree grid; `get_copernicus_dem_tile_urls`
builds the tile URL(s) covering a region of interest. Any other DEM
readable by `rasterio` (a local GeoTIFF, another public COG dataset, etc.)
also works, whatever its coordinate reference system or convention of
longitudes.

Requires the optional `rasterio` dependency: `pip install "tatc[preprocess]"`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math

import geopandas as gpd
import numpy as np
import pandas as pd

from .. import constants
from .._core.warnings import warn
from ..schemas.air._paths import get_radius_of_curvature
from ..schemas.surface import RadarStation, SurfacePlatform, TerrainMask
from ..utils.geoid import compute_geoid_height
from ..utils.geometry import geodesic_destination
from ..utils.observation import compute_local_incidence_angle
from ..utils.radar import compute_terrain_elevation_angle
from ._dem import (
    DemPaths,
    get_paths,
    interpolate_elevations,
    lookup_elevations,
    read_source,
    read_tiles,
)

_COPERNICUS_DEM_URL_TEMPLATE = (
    "https://copernicus-dem-30m.s3.amazonaws.com/"
    "Copernicus_DSM_COG_10_{ns}{lat:02d}_00_{ew}{lon:03d}_00_DEM/"
    "Copernicus_DSM_COG_10_{ns}{lat:02d}_00_{ew}{lon:03d}_00_DEM.tif"
)

_COPERNICUS_DEM_SPACINGS = ((85, 10), (80, 5), (70, 3), (60, 2), (50, 1.5), (0, 1))
"""The spacing (arc-seconds) in longitude of the cells of Copernicus DEM
GLO-30 tiles from each latitude (degrees, north or south). In latitude, it is
one arc-second."""


def _get_search_bounds(
    longitude: float, latitude: float, radius: float
) -> tuple[float, float, float, float]:
    """
    Gets longitude/latitude bounds that contain a circle about a point on the
    WGS 84 ellipsoid: those of a spherical cap of the ellipsoid's least radius
    of curvature in it (along the meridian nearest the equator), whose longitudes
    extend asin(sin r / cos lat) about its center, or every longitude
    (-180 to 180) if it contains a pole. Longitudes about the center are
    not wrapped (they may extend past -180 or 180).

    Args:
        longitude (float): Longitude (decimal degrees) of the center point.
        latitude (float): Latitude (decimal degrees) of the center point.
        radius (float): Radius (meters) of the circle.

    Returns:
        tuple[float, float, float, float]: The minimum longitude, minimum
        latitude, maximum longitude, and maximum latitude (decimal degrees).
    """
    least_radius = get_radius_of_curvature(0.0, 0.0)
    lowest = max(abs(latitude) - math.degrees(radius / least_radius), 0.0)
    lat_buffer = math.degrees(radius / get_radius_of_curvature(lowest, 0.0))
    min_lat = max(latitude - lat_buffer, -90.0)
    max_lat = min(latitude + lat_buffer, 90.0)
    if lat_buffer >= 90 - abs(latitude):
        return -180.0, min_lat, 180.0, max_lat
    lon_buffer = math.degrees(
        math.asin(math.sin(math.radians(lat_buffer)) / math.cos(math.radians(latitude)))
    )
    return longitude - lon_buffer, min_lat, longitude + lon_buffer, max_lat


def get_copernicus_dem_tile_urls(
    longitude: float, latitude: float, radius: float = 0
) -> list[str]:
    """
    Builds the Copernicus DEM GLO-30 tile URL(s) covering a circular region
    of a specified radius around a longitude/latitude, using the dataset's
    1x1-degree tile grid. The dataset is public and requires no
    authentication (see
    https://registry.opendata.aws/copernicus-dem/); each URL is a direct
    HTTPS link to a Cloud-Optimized GeoTIFF (COG), readable by `rasterio`
    (including via `/vsicurl/` for partial, range-request reads without
    downloading the entire file -- `compute_terrain_mask` and
    `sample_dem_elevation` do this automatically).

    Args:
        longitude (float): Longitude (decimal degrees) of the center point.
        latitude (float): Latitude (decimal degrees) of the center point.
        radius (float): Radius (meters) around the center point to cover;
            `0` (the default) returns only the single tile containing the
            center point.

    Returns:
        list[str]: HTTPS URLs to the covering Copernicus DEM GLO-30 tiles,
            wrapped across the antimeridian (W180 to E179) and limited to
            the tiles' latitudes (S90 to N89), each once. The dataset has no
            tiles of the open sea, whose URLs do not exist:
            `compute_terrain_mask` and the other functions of this module
            leave them out.
    """
    min_lon, min_lat, max_lon, max_lat = _get_search_bounds(longitude, latitude, radius)
    # the cells are centered on whole arc-seconds, so that a tile extends half
    # a cell south and west of its degrees, and ends as far short of the next
    half = 0.5 / 3600
    tile_lats = range(
        max(math.floor(min_lat - half), -90), min(math.floor(max_lat - half), 89) + 1
    )
    urls = []
    for tile_lat in tile_lats:
        if max_lon - min_lon >= 359:
            tile_lons = list(range(-180, 180))
        else:
            spacing = next(
                spacing
                for start, spacing in _COPERNICUS_DEM_SPACINGS
                if abs(tile_lat + 0.5) > start
            )
            half = spacing / 2 / 3600
            tile_lons = list(
                dict.fromkeys(
                    (tile_lon + 180) % 360 - 180
                    for tile_lon in range(
                        math.floor(min_lon + half), math.floor(max_lon + half) + 1
                    )
                )
            )
        urls.extend(
            _COPERNICUS_DEM_URL_TEMPLATE.format(
                ns="N" if tile_lat >= 0 else "S",
                lat=abs(tile_lat),
                ew="E" if tile_lon >= 0 else "W",
                lon=abs(tile_lon),
            )
            for tile_lon in tile_lons
        )
    return urls


def sample_dem_elevation(
    dem_paths: DemPaths,
    longitude: float,
    latitude: float,
    above_ellipsoid: bool = False,
) -> float:
    """
    Samples terrain elevation at a specified longitude/latitude, from the
    first of one or more DEM raster sources whose extent contains the
    point and reports valid (non-nodata) data. Elevation is reported in
    whatever vertical datum the DEM uses: for most public global DEMs,
    including Copernicus DEM GLO-30, this is mean sea level (the EGM2008
    geoid), which differs from the WGS 84 ellipsoid by the local geoid
    height (up to about 107 m in magnitude). With `above_ellipsoid`, the
    EGM2008 geoid height (see `tatc.utils.compute_geoid_height`) is added
    to give the elevation above the WGS 84 ellipsoid, as for the
    `elevation` (of the ground) of a `tatc.schemas.SurfacePlatform` or a
    `tatc.schemas.RadarStation`.

    Args:
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]):
            One or more DEM raster sources, each either a local file path or
            an HTTP(S) URL to a Cloud-Optimized GeoTIFF (COG), tried in order.
        longitude (float): Longitude (decimal degrees) of the sample point.
        latitude (float): Latitude (decimal degrees) of the sample point.
        above_ellipsoid (bool): `True` to give the elevation above the WGS
            84 ellipsoid, of a DEM whose elevations are above the EGM2008
            geoid (as those of Copernicus DEM GLO-30).

    Returns:
        float: The sampled terrain elevation (meters).

    Raises:
        ValueError: If none of the provided DEM sources cover the
            specified point with valid data.
    """
    point = np.array([longitude], dtype=float), np.array([latitude], dtype=float)
    if not np.all(np.isfinite(point)):
        raise ValueError(f"The point ({longitude}, {latitude}) is not finite.")
    for path in get_paths(dem_paths):
        elevation = float(lookup_elevations(read_source(path, *point) or [], *point)[0])
        if not math.isnan(elevation):
            if above_ellipsoid:
                elevation += compute_geoid_height(longitude, latitude)
            return elevation
    raise ValueError(
        f"No DEM data available at ({longitude}, {latitude}) from the provided source(s)."
    )


def compute_terrain_mask(
    dem_paths: DemPaths,
    longitude: float,
    latitude: float,
    station_elevation: float,
    search_radius: float = 100000,
    min_range: float = 1000,
    number_azimuths: int = 360,
    number_range_samples: int = 400,
    range_spacing: str = "geometric",
    effective_earth_radius_factor: float = constants.EFFECTIVE_EARTH_RADIUS_FACTOR,
    above_ellipsoid: bool = False,
) -> TerrainMask:
    """
    Computes a `TerrainMask` for a ground-based radar station (or other
    fixed antenna or instrument) by ray-tracing a digital elevation model
    (DEM): at each sampled azimuth,
    terrain elevation is sampled at a series of ranges out to
    `search_radius`, converted to a curvature-corrected elevation angle as
    seen from the station (`tatc.utils.compute_terrain_elevation_angle`),
    and the maximum (highest obstruction) angle along that ray is taken as
    the azimuth's blocking angle. This is the standard approach used by
    radio/radar line-of-sight terrain-masking tools, under the simplifying
    assumption that a single nearest/highest ridge along each azimuth
    dominates (see `tatc.schemas.TerrainMask`).

    `search_radius` defaults to a shorter distance than a typical radar's
    full hardware range, which keeps the DEM read volume (and, for a
    remote source, the download size) modest. The curvature-drop
    correction grows with the square of distance (about 0.3 degrees of
    angle at 75 km), so distant terrain must be much taller than nearby
    terrain to block the same angle; in mountainous regions, however,
    ranges 50 to 100 km away commonly set the blocking angle (validation
    against NEXRAD radars in Arizona found differences of up to about
    1.4 degrees between 50 and 100 km search radii). Choose a radius that
    reaches the significant relief around the station, and a range
    sampling (`number_range_samples`) fine enough not to skip narrow
    ridge crests close to the station, where small sampling errors
    produce the largest angle errors.

    Args:
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]):
            One or more DEM raster sources, each either a local file path or
            an HTTP(S) URL to a Cloud-Optimized GeoTIFF (COG); see
            `get_copernicus_dem_tile_urls`
            for a public, global, no-authentication option. Only sources
            that overlap the search region are read (several remote ones at
            once); provide enough sources to fully cover it, or some
            azimuths/ranges may be skipped for lack of data (see return value
            notes). Remote sources that do not exist, such as tiles of the
            open sea, are left out with a warning.
        longitude (float): Longitude (decimal degrees) of the radar station.
        latitude (float): Latitude (decimal degrees) of the radar station.
        station_elevation (float): Elevation (meters) of the radar
            station's antenna, above the same vertical datum as the DEM
            (mean sea level for Copernicus DEM GLO-30 and most public
            global DEMs; NOAA's NEXRAD station tables report antenna
            heights above mean sea level), or, with `above_ellipsoid`,
            above the WGS 84 ellipsoid (as `RadarStation.get_altitude`).
            This should include antenna tower height, not just bare-ground
            elevation; see `sample_dem_elevation` to determine the ground
            elevation at the station's location.
        search_radius (float): The maximum ground distance (meters) to
            examine for obstructions (more than `min_range`).
        min_range (float): The minimum ground distance (meters) to
            examine, excluding the immediate vicinity of the antenna itself.
        number_azimuths (int): The number of evenly-spaced azimuth samples
            (one terrain profile per azimuth) spanning a full revolution.
        number_range_samples (int): The number of range samples per
            azimuthal profile, between `min_range` and `search_radius`.
        range_spacing (str): The spacing of range samples: `"geometric"`
            (the default) spaces samples in proportion to their range,
            densely near the station and sparsely far away, so a missed
            ridge crest causes a similar angle error at every range;
            `"linear"` spaces samples evenly.
        effective_earth_radius_factor (float): The ratio of the effective
            Earth radius to the mean Earth radius, accounting for refraction
            (see `tatc.utils.compute_terrain_elevation_angle`): 4/3 for radio
            waves in a standard atmosphere (the default), or 1 for straight
            lines of sight (as for the footprints of a `SurfacePlatform`).
        above_ellipsoid (bool): `True` if `station_elevation` is above the
            WGS 84 ellipsoid, adding the EGM2008 geoid height (see
            `tatc.utils.compute_geoid_height`) at each sample to the
            elevations of a DEM above the EGM2008 geoid (as those of
            Copernicus DEM GLO-30). Those of a DEM above another vertical
            datum (such as NAVD 88, for USGS 3DEP) are then off by the height
            of its zero above the geoid (up to about 1.7 m in the United
            States): where that matters, give the `station_elevation` above
            the DEM's own datum instead (as the ground elevation that
            `sample_dem_elevation` gives of it plus the antenna's height),
            without `above_ellipsoid`.

    Returns:
        TerrainMask: The resulting azimuthal terrain blockage mask. An
        azimuth with no valid DEM data at any sampled range (e.g. the
        provided `dem_paths` do not cover that direction) reports a
        minimum elevation angle of `-90` degrees (no blockage assumed).

    Raises:
        ValueError: If `range_spacing` is not `"geometric"` or `"linear"`,
            if `min_range` is negative, zero for geometric spacing, or not
            less than `search_radius`, if the station's position or elevation
            is not finite, or if none of the provided DEM sources overlap the
            search region.
    """
    return _trace_terrain(
        dem_paths,
        longitude,
        latitude,
        station_elevation,
        above_ellipsoid,
        search_radius=search_radius,
        min_range=min_range,
        number_azimuths=number_azimuths,
        number_range_samples=number_range_samples,
        range_spacing=range_spacing,
        effective_earth_radius_factor=effective_earth_radius_factor,
    )[0]


def _get_ranges(
    min_range: float, search_radius: float, number_range_samples: int, spacing: str
) -> np.ndarray:
    """Gets the ranges (meters) of the samples of a terrain profile."""
    if spacing not in ("geometric", "linear"):
        raise ValueError(
            f"range_spacing must be 'geometric' or 'linear', not '{spacing}'."
        )
    if min_range < 0 or (min_range == 0 and spacing == "geometric"):
        raise ValueError(
            "min_range must be positive for geometric range spacing, and not "
            f"negative for linear, not {min_range}."
        )
    if not min_range < search_radius:
        raise ValueError(
            f"search_radius ({search_radius} m) must be more than min_range "
            f"({min_range} m)."
        )
    space = np.geomspace if spacing == "geometric" else np.linspace
    return space(min_range, search_radius, number_range_samples)


def _trace_terrain(
    dem_paths: DemPaths,
    longitude: float,
    latitude: float,
    station_elevation: float,
    above_ellipsoid: bool,
    *,
    search_radius: float,
    min_range: float,
    number_azimuths: int,
    number_range_samples: int,
    range_spacing: str,
    effective_earth_radius_factor: float,
) -> tuple[TerrainMask, float]:
    """
    Computes a terrain mask (see `compute_terrain_mask`, for the arguments).

    Returns:
        tuple[TerrainMask, float]: The mask, and the elevation (meters, above
        the ellipsoid with `above_ellipsoid`) of the terrain at the station,
        or `NaN` if unknown.
    """
    if not np.all(np.isfinite([longitude, latitude, station_elevation])):
        raise ValueError(
            f"The station's position ({longitude}, {latitude}) and elevation "
            f"({station_elevation} m) must be finite."
        )
    ranges = _get_ranges(min_range, search_radius, number_range_samples, range_spacing)
    azimuths = np.linspace(0, 360, number_azimuths, endpoint=False)
    azimuth_grid, range_grid = np.meshgrid(azimuths, ranges, indexing="ij")
    sample_longitudes, sample_latitudes = geodesic_destination(
        np.full(azimuth_grid.shape, float(longitude)),
        np.full(azimuth_grid.shape, float(latitude)),
        azimuth_grid,
        range_grid,
    )
    # the samples of each azimuth, and the station
    sample_longitudes = np.append(sample_longitudes, longitude)
    sample_latitudes = np.append(sample_latitudes, latitude)
    elevations = lookup_elevations(
        read_tiles(dem_paths, sample_longitudes, sample_latitudes),
        sample_longitudes,
        sample_latitudes,
    )
    if above_ellipsoid:
        elevations = elevations + compute_geoid_height(
            sample_longitudes, sample_latitudes
        )
    terrain_elevations = elevations[:-1].reshape(range_grid.shape)
    angles = compute_terrain_elevation_angle(
        range_grid, terrain_elevations, station_elevation, effective_earth_radius_factor
    )
    # the highest obstruction along each azimuth (-90 if no valid DEM data)
    min_elevation_angles = np.max(np.where(np.isnan(angles), -90.0, angles), axis=1)
    mask = TerrainMask(
        azimuth=azimuths.tolist(), min_elevation_angle=min_elevation_angles.tolist()
    )
    return mask, float(elevations[-1])


_GROUND_TOLERANCE = 15.0
"""
The difference (meters) between the ground elevation of a fixed platform and
that of a DEM below it (converted to the WGS 84 ellipsoid) above which the
terrain masks of the platform warn (see `_compute_platform_terrain_mask`):
more than the error of a DEM at a graded site, and less than the geoid
height in most places, so that a height above mean sea level (or a default
of zero) given as the elevation warns.
"""


def _compute_platform_terrain_mask(
    dem_paths: DemPaths,
    platform: RadarStation | SurfacePlatform,
    dem_above_ellipsoid: bool = False,
    **kwargs,
) -> TerrainMask:
    """
    Computes the terrain mask of a fixed platform (see `compute_terrain_mask`)
    from the elevation of its antenna or instruments (see `get_altitude`),
    above the WGS 84 ellipsoid, converting the DEM's elevations (above the
    EGM2008 geoid, as those of Copernicus DEM GLO-30, unless
    `dem_above_ellipsoid`) to the ellipsoid. Warns if the platform's ground
    elevation (its `elevation`) differs from that of the DEM at its location
    by more than `_GROUND_TOLERANCE`, as for a height above mean sea level or
    a default of zero.

    Args:
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]):
            See `compute_terrain_mask`.
        platform (RadarStation | SurfacePlatform): The platform.
        dem_above_ellipsoid (bool): `True` if the DEM's elevations are above
            the WGS 84 ellipsoid (not converted), otherwise above the EGM2008
            geoid.
        **kwargs: The other arguments of `compute_terrain_mask`.

    Returns:
        TerrainMask: The resulting azimuthal terrain blockage mask.
    """
    mask, ground = _trace_terrain(
        dem_paths,
        platform.longitude,
        platform.latitude,
        platform.get_altitude(),
        above_ellipsoid=not dem_above_ellipsoid,
        **kwargs,
    )
    # (nothing to compare without DEM data at the platform)
    if abs(platform.elevation - ground) > _GROUND_TOLERANCE:
        warn(
            f"the ground elevation of {platform.name!r} ({platform.elevation:.0f} m "
            "above the WGS 84 ellipsoid) differs from that of the DEM below it "
            f"({ground:.0f} m above the ellipsoid): give "
            "the elevation of the ground above the ellipsoid (for example, from "
            "sample_dem_elevation with above_ellipsoid=True) and the height of "
            "the antenna or instruments above it as the height"
        )
    return mask


def compute_terrain_mask_for_station(
    dem_paths: DemPaths,
    station: RadarStation,
    search_radius: float = 100000,
    min_range: float = 1000,
    number_azimuths: int = 360,
    number_range_samples: int = 400,
    range_spacing: str = "geometric",
    effective_earth_radius_factor: float = constants.EFFECTIVE_EARTH_RADIUS_FACTOR,
    dem_above_ellipsoid: bool = False,
) -> TerrainMask:
    """
    Convenience wrapper around `compute_terrain_mask` for the antenna of a
    `RadarStation`, at its `get_altitude` (the ground `elevation` plus the
    antenna `height`) above the WGS 84 ellipsoid, as
    `compute_terrain_mask_for_platform` does for a `SurfacePlatform`. The
    DEM's elevations, above the EGM2008 geoid (mean sea level, as those of
    Copernicus DEM GLO-30) unless `dem_above_ellipsoid`, are converted to the
    ellipsoid (see `compute_terrain_mask`'s `above_ellipsoid`). Warns if the station's
    ground elevation differs from that of the DEM at its location by more
    than 15 m (as for an antenna elevation given as the ground elevation, or
    a height above mean sea level).

    Args:
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]):
            See `compute_terrain_mask`.
        station (RadarStation): The radar station (its `longitude`,
            `latitude`, `elevation`, and `height` are used).
        search_radius (float): See `compute_terrain_mask`.
        min_range (float): See `compute_terrain_mask`.
        number_azimuths (int): See `compute_terrain_mask`.
        number_range_samples (int): See `compute_terrain_mask`.
        range_spacing (str): See `compute_terrain_mask`.
        effective_earth_radius_factor (float): See `compute_terrain_mask`.
            Defaults to 4/3, for radio waves in a standard atmosphere.
        dem_above_ellipsoid (bool): `True` if the DEM's elevations are
            already above the WGS 84 ellipsoid (as for some lidar DEMs), so
            that they are not converted; by default, they are above the
            EGM2008 geoid (mean sea level).

    Returns:
        TerrainMask: The resulting azimuthal terrain blockage mask.
    """
    return _compute_platform_terrain_mask(
        dem_paths,
        station,
        search_radius=search_radius,
        min_range=min_range,
        number_azimuths=number_azimuths,
        number_range_samples=number_range_samples,
        range_spacing=range_spacing,
        effective_earth_radius_factor=effective_earth_radius_factor,
        dem_above_ellipsoid=dem_above_ellipsoid,
    )


def compute_terrain_mask_for_platform(
    dem_paths: DemPaths,
    platform: SurfacePlatform,
    search_radius: float = 100000,
    min_range: float = 1000,
    number_azimuths: int = 360,
    number_range_samples: int = 400,
    range_spacing: str = "geometric",
    effective_earth_radius_factor: float = 1,
    dem_above_ellipsoid: bool = False,
) -> TerrainMask:
    """
    Convenience wrapper around `compute_terrain_mask` for the instruments of
    a `SurfacePlatform`, at its `get_altitude` (the ground `elevation` plus
    the instruments' `height`) above the WGS 84 ellipsoid, as its footprints
    are projected (see `tatc.analysis.collect_surface_track`). The DEM's
    elevations, above the EGM2008 geoid (mean sea level, as those of
    Copernicus DEM GLO-30) unless `dem_above_ellipsoid`, are converted to the
    ellipsoid (see `compute_terrain_mask`'s `above_ellipsoid`). Warns if the platform's
    ground elevation differs from that of the DEM at its location by more
    than 15 m (as for the default of zero, or a height above mean sea level).

    Args:
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]):
            See `compute_terrain_mask`.
        platform (SurfacePlatform): The platform (its `longitude`,
            `latitude`, `elevation`, and `height` are used).
        search_radius (float): See `compute_terrain_mask`.
        min_range (float): See `compute_terrain_mask`.
        number_azimuths (int): See `compute_terrain_mask`.
        number_range_samples (int): See `compute_terrain_mask`.
        range_spacing (str): See `compute_terrain_mask`.
        effective_earth_radius_factor (float): See `compute_terrain_mask`.
            Defaults to 1 (straight lines of sight, without refraction), as
            for the platform's footprints.
        dem_above_ellipsoid (bool): `True` if the DEM's elevations are
            already above the WGS 84 ellipsoid (as for some lidar DEMs), so
            that they are not converted; by default, they are above the
            EGM2008 geoid (mean sea level).

    Returns:
        TerrainMask: The resulting azimuthal terrain blockage mask.
    """
    return _compute_platform_terrain_mask(
        dem_paths,
        platform,
        search_radius=search_radius,
        min_range=min_range,
        number_azimuths=number_azimuths,
        number_range_samples=number_range_samples,
        range_spacing=range_spacing,
        effective_earth_radius_factor=effective_earth_radius_factor,
        dem_above_ellipsoid=dem_above_ellipsoid,
    )


def compute_terrain_slope_aspect(
    dem_paths: DemPaths,
    longitudes: float | np.ndarray,
    latitudes: float | np.ndarray,
    baseline: float = 30,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Computes the terrain slope and aspect at specified longitudes/latitudes
    from a digital elevation model (DEM), by central differences of the
    elevations (interpolated bilinearly) a `baseline` distance east, west,
    north, and south of each point. The baseline sets the scale of the
    terrain the slope represents: the DEM's cell size (30 meters for
    Copernicus DEM GLO-30, the default) for the steepest local slopes, or a
    larger distance, such as an instrument's ground sample size, for the
    slope averaged over its samples.

    Args:
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]):
            One or more DEM raster sources (see
            `compute_terrain_mask`), covering the points and their baselines.
        longitudes (float | numpy.ndarray): Longitudes (decimal degrees) of
            the points.
        latitudes (float | numpy.ndarray): Latitudes (decimal degrees) of
            the points, with the same shape as `longitudes`.
        baseline (float): The distance (meters) from each point at which
            elevations are differenced.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: The slope (degrees from
        horizontal) and aspect (the azimuth of the downslope direction, in
        degrees clockwise from north, or 0 on flat terrain) at each point,
        with the shape of `longitudes`; `numpy.nan` where the DEM sources do
        not cover a point with valid data, or for a `NaN` point.

    Raises:
        ValueError: If `baseline` is not positive, or if none of the
            provided DEM sources overlap the points.
    """
    if baseline <= 0:
        raise ValueError("baseline must be positive.")
    longitudes, latitudes = np.broadcast_arrays(
        np.asarray(longitudes, dtype=float), np.asarray(latitudes, dtype=float)
    )
    # sample points east, west, north, and south of each point
    shape = (4,) + longitudes.shape
    azimuths = np.array([90.0, 270.0, 0.0, 180.0]).reshape(
        (4,) + (1,) * longitudes.ndim
    )
    sample_longitudes, sample_latitudes = (
        np.asarray(values)
        for values in geodesic_destination(
            np.broadcast_to(longitudes, shape),
            np.broadcast_to(latitudes, shape),
            np.broadcast_to(azimuths, shape),
            np.full(shape, float(baseline)),
        )
    )
    tiles = read_tiles(dem_paths, sample_longitudes, sample_latitudes)
    east, west, north, south = interpolate_elevations(
        tiles, sample_longitudes, sample_latitudes
    )
    # the elevation gradient (rise per meter) toward the east and north
    gradient_east = (east - west) / (2 * baseline)
    gradient_north = (north - south) / (2 * baseline)
    slope = np.degrees(np.arctan(np.hypot(gradient_east, gradient_north)))
    # the downslope direction is opposite the gradient
    aspect = np.where(
        (gradient_east == 0) & (gradient_north == 0),
        0.0,
        np.degrees(np.arctan2(-gradient_east, -gradient_north)) % 360,
    )
    return slope, aspect


def add_local_incidence_angles(
    observations: gpd.GeoDataFrame,
    dem_paths: DemPaths,
    baseline: float = 30,
) -> gpd.GeoDataFrame:
    """
    Adds the terrain slope and aspect (see `compute_terrain_slope_aspect`)
    and the local incidence angle (see
    `tatc.utils.compute_local_incidence_angle`) at each target of a data
    frame of observations with point geometries and platform angles, such
    as the ground pixels of `tatc.analysis.collect_ground_pixels` (with
    `platform_altaz=True`) or the observations of
    `tatc.analysis.collect_observations`. Observations may then be
    constrained by their local incidence angle, for example, for
    side-looking instruments over mountainous terrain (an angle above 90
    degrees means the target is hidden behind its own slope).

    Args:
        observations (geopandas.GeoDataFrame): The observations, with point
            geometries (longitude and latitude, in degrees, if without a
            coordinate reference system) and the platform's elevation angle
            and azimuth (`platform_alt` and `platform_az` columns, in degrees)
            at each.
        dem_paths (str | os.PathLike | Sequence[str | os.PathLike]):
            One or more DEM raster sources (see
            `compute_terrain_mask`), covering the points.
        baseline (float): See `compute_terrain_slope_aspect`.

    Returns:
        geopandas.GeoDataFrame: A copy of the observations, with added
        columns `terrain_slope`, `terrain_aspect`, and
        `local_incidence_angle` (degrees; `numpy.nan` where the DEM sources
        do not cover a target with valid data).

    Raises:
        ValueError: If the observations lack the platform angles, or have
            geometries other than points.
    """
    missing = [
        column
        for column in ["platform_alt", "platform_az"]
        if column not in observations.columns
    ]
    if missing:
        raise ValueError(
            f"observations lack the column(s) {missing}; collect ground pixels "
            "with platform_altaz=True."
        )
    result = observations.copy()
    columns = ["terrain_slope", "terrain_aspect", "local_incidence_angle"]
    if result.empty:
        for column in columns:
            result[column] = pd.Series(dtype=float)
        return result
    if not (result.geometry.geom_type == "Point").all():
        raise ValueError("observations must have point geometries.")
    points = result.geometry
    if points.crs is not None:
        points = points.to_crs("EPSG:4326")
    slope, aspect = compute_terrain_slope_aspect(
        dem_paths, points.x.values, points.y.values, baseline
    )
    result["terrain_slope"] = slope
    result["terrain_aspect"] = aspect
    result["local_incidence_angle"] = compute_local_incidence_angle(
        result.platform_alt.values, result.platform_az.values, slope, aspect
    )
    return result
