"""
Unit tests for the tatc.preprocess.terrain module.

These tests use a small synthetic GeoTIFF written to a temporary
directory and never access the network, so they remain fast and
deterministic regardless of connectivity.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import geopandas as gpd
import numpy as np

try:
    import rasterio
    import rasterio.windows
    from rasterio.transform import from_origin
except ImportError as error:
    raise unittest.SkipTest("requires the optional 'rasterio' dependency") from error
from pyproj import Geod, Transformer
from shapely.geometry import Point, box

from tatc import constants
from tatc.preprocess import _dem
from tatc.utils import compute_geoid_height
from tatc.preprocess import (
    add_local_incidence_angles,
    compute_terrain_mask,
    compute_terrain_mask_for_platform,
    compute_terrain_mask_for_station,
    compute_terrain_slope_aspect,
    get_copernicus_dem_tile_urls,
    sample_dem_elevation,
)
from tatc.schemas import RadarStation, SurfacePlatform


def _write_ridge_dem(path: str) -> None:
    """
    Writes a small synthetic DEM, centered near (0, 0): flat terrain at 0
    meters everywhere, except a 2000-meter "ridge" directly east of the
    origin at roughly 20-36 km range, used to test that terrain masking
    identifies a single, specific blocked azimuth (90 degrees) and leaves
    all others clear.
    """
    resolution = 0.001  # ~111 m/pixel at the equator
    width = height = 2000
    transform = from_origin(-1.0, 1.0, resolution, resolution)
    data = np.zeros((height, width), dtype=np.float32)
    col_min = int((0.18 - (-1.0)) / resolution)
    col_max = int((0.32 - (-1.0)) / resolution)
    row_center = int((1.0 - 0.0) / resolution)
    data[row_center - 5 : row_center + 5, col_min:col_max] = 2000.0
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=height,
        width=width,
        count=1,
        dtype="float32",
        crs="EPSG:4326",
        transform=transform,
        nodata=-9999,
    ) as dst:
        dst.write(data, 1)


def _write_antimeridian_dems(directory: str) -> list[str]:
    """
    Writes two synthetic one-degree DEM tiles on either side of the
    antimeridian (179 to 180 and -180 to -179 longitude, -0.5 to 0.5
    latitude): flat terrain at 0 meters, except a 2000-meter ridge on the
    western tile at -179.88 to -179.74 longitude (about 19 to 34 km east of
    179.95 longitude) along the equator.
    """
    resolution = 0.001
    paths = []
    for name, west in (("east.tif", 179.0), ("west.tif", -180.0)):
        data = np.zeros((1000, 1000), dtype=np.float32)
        if west < 0:
            row = int(0.5 / resolution)
            col_min = int((-179.88 - west) / resolution)
            col_max = int((-179.74 - west) / resolution)
            data[row - 5 : row + 5, col_min:col_max] = 2000.0
        path = str(Path(directory) / name)
        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            height=1000,
            width=1000,
            count=1,
            dtype="float32",
            crs="EPSG:4326",
            transform=from_origin(west, 0.5, resolution, resolution),
            nodata=-9999,
        ) as dst:
            dst.write(data, 1)
        paths.append(path)
    return paths


class TestGetCopernicusDemTileUrls(unittest.TestCase):
    """
    Unit tests for get_copernicus_dem_tile_urls.
    """

    def test_single_tile_northeast(self):
        """
        Test tile naming for a point in the northern, eastern hemisphere.
        """
        urls = get_copernicus_dem_tile_urls(10.5, 20.5)
        self.assertEqual(len(urls), 1)
        self.assertIn("N20_00_E010_00", urls[0])

    def test_single_tile_southwest(self):
        """
        Test tile naming for a point in the southern, western hemisphere.
        Tiles are named by their lower-left (southernmost, westernmost)
        corner, so (-70.5, -30.5) falls in tile S31/W071, which spans
        [-31, -30] latitude and [-71, -70] longitude (verified against the
        real dataset's published tile bounds).
        """
        urls = get_copernicus_dem_tile_urls(-70.5, -30.5)
        self.assertEqual(len(urls), 1)
        self.assertIn("S31_00_W071_00", urls[0])

    def test_edges_of_tiles(self):
        """
        Test that tiles extend half a cell south and west of their degrees, so
        that a whole degree of latitude is in the tile south of it. The cells
        are wider in longitude from 80 degrees latitude (5 arc-seconds).
        """
        (url,) = get_copernicus_dem_tile_urls(-105.0, 40.0)
        self.assertIn("N39_00_W105_00", url)
        (url,) = get_copernicus_dem_tile_urls(-104.0001, 40.5)
        self.assertIn("N40_00_W104_00", url)
        (url,) = get_copernicus_dem_tile_urls(-104.0002, 40.5)
        self.assertIn("N40_00_W105_00", url)
        (url,) = get_copernicus_dem_tile_urls(-39.0006, 80.5)
        self.assertIn("N80_00_W039_00", url)

    def test_tiles_cover_circles(self):
        """
        Test that the tiles cover the whole circle on the ellipsoid, whose
        latitudes near the equator are wider than those of a sphere.
        """
        geod = Geod(ellps="WGS84")
        azimuths = np.arange(0, 360, 5.0)
        for latitude in (0.1005, -0.0985, 0.0962, 45.1, -66.4, 88.5):
            urls = get_copernicus_dem_tile_urls(20.5, latitude, radius=100000)
            lon, lat, _ = geod.fwd(
                np.full(72, 20.5), np.full(72, latitude), azimuths, np.full(72, 1e5)
            )
            for point in zip(lon, lat):
                (url,) = get_copernicus_dem_tile_urls(*point)
                self.assertIn(url, urls)

    def test_positive_radius_spans_multiple_tiles(self):
        """
        Test that a large enough radius spans more than one tile.
        """
        urls = get_copernicus_dem_tile_urls(-111.670, 33.289, radius=100000)
        self.assertGreater(len(urls), 1)

    def test_wraps_across_antimeridian(self):
        """
        Test that a circle across the antimeridian covers the tiles on both
        sides of it (E179 and W180), from either side and from a longitude
        past 180, and never names a tile beyond them (E180 or W181).
        """
        expected = {
            f"N{lat:02d}_00_{lon}_00" for lat in (9, 10) for lon in ("E179", "W180")
        }
        for longitude in (179.9, -179.9, 180.1):
            urls = get_copernicus_dem_tile_urls(longitude, 10.0, radius=50000)
            names = {name for name in expected if any(name in url for url in urls)}
            self.assertEqual(names, expected)
            self.assertEqual(len(urls), 4)
        self.assertIn("N10_00_W170_00", get_copernicus_dem_tile_urls(190.5, 10.5)[0])

    def test_circle_containing_pole(self):
        """
        Test that a circle containing a pole covers every longitude of the
        tiles nearest it (whose latitudes end at N89 and S90), each once,
        and that a circle near (but not containing) a pole spans the
        longitudes of a spherical cap, asin(sin r / cos lat), wider than
        r / cos lat.
        """
        for latitude, row in ((89.9, "N89"), (-89.9, "S90")):
            urls = get_copernicus_dem_tile_urls(0, latitude, radius=50000)
            self.assertEqual(len(urls), 360)
            self.assertEqual(len(set(urls)), 360)
            self.assertTrue(all(f"_{row}_00_" in url for url in urls))
        # a radius of 8.5 deg at 80 deg latitude: asin(sin 8.5 / cos 80) is
        # 58.4 deg, but 8.5 / cos 80 is 49.0 deg
        radius = np.radians(8.5) * constants.EARTH_MEAN_RADIUS
        urls = get_copernicus_dem_tile_urls(0.5, 80.0, radius=radius)
        self.assertTrue(any("N80_00_E058_00" in url for url in urls))
        self.assertFalse(any("N80_00_E059_00" in url for url in urls))


class TestSampleDemElevation(unittest.TestCase):
    """
    Unit tests for sample_dem_elevation.
    """

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.dem_path = str(Path(self.tmpdir.name) / "ridge.tif")
        _write_ridge_dem(self.dem_path)

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_samples_ridge(self):
        """
        Test sampling a point on the synthetic ridge (2000 m).
        """
        self.assertAlmostEqual(
            sample_dem_elevation(self.dem_path, 0.25, 0.0), 2000.0, delta=1e-6
        )

    def test_accepts_list_of_paths(self):
        """
        Test that a list containing the DEM path works the same as a bare
        string path.
        """
        self.assertAlmostEqual(
            sample_dem_elevation([self.dem_path], 0.25, 0.0), 2000.0, delta=1e-6
        )

    def test_above_ellipsoid(self):
        """
        Test that the elevation above the ellipsoid adds the geoid height.
        """
        self.assertAlmostEqual(
            sample_dem_elevation(self.dem_path, 0.25, 0.0, above_ellipsoid=True),
            2000.0 + compute_geoid_height(0.25, 0.0),
            delta=1e-6,
        )

    def test_raises_outside_coverage(self):
        """
        Test that a point outside every provided DEM's extent raises a
        ValueError.
        """
        with self.assertRaises(ValueError):
            sample_dem_elevation(self.dem_path, 50.0, 50.0)


class TestAntimeridian(unittest.TestCase):
    """
    Unit tests for sampling DEM tiles across the antimeridian.
    """

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.dem_paths = _write_antimeridian_dems(self.tmpdir.name)

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_samples_past_180(self):
        """
        Test that a longitude past 180 samples the tile west of the
        antimeridian.
        """
        self.assertEqual(sample_dem_elevation(self.dem_paths, 180.2, 0.0), 2000.0)

    def test_mask_sees_terrain_across_antimeridian(self):
        """
        Test that a station east of 179 is blocked by the ridge across the
        antimeridian, due east, and not elsewhere.
        """
        mask = compute_terrain_mask(
            self.dem_paths,
            179.95,
            0.0,
            station_elevation=0,
            search_radius=50000,
            number_azimuths=36,
            number_range_samples=50,
        )
        angles = dict(zip(mask.azimuth, mask.min_elevation_angle))
        self.assertGreater(angles[90.0], 2.0)
        self.assertLess(angles[270.0], 0.0)


class TestComputeTerrainMask(unittest.TestCase):
    """
    Unit tests for compute_terrain_mask and compute_terrain_mask_for_station.
    """

    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.dem_path = str(Path(self.tmpdir.name) / "ridge.tif")
        _write_ridge_dem(self.dem_path)

    def tearDown(self):
        self.tmpdir.cleanup()

    def test_identifies_blocked_azimuth(self):
        """
        Test that the synthetic ridge (due east of the station) is
        identified as a significant obstruction near azimuth 90 degrees,
        with a plausible (few-degree) blocking angle, while azimuths far from
        the ridge report a low (near-zero or negative) blocking angle.
        """
        mask = compute_terrain_mask(
            self.dem_path,
            0.0,
            0.0,
            station_elevation=0,
            search_radius=50000,
            number_azimuths=36,
            number_range_samples=50,
        )
        angles = dict(zip(mask.azimuth, mask.min_elevation_angle))
        blocked_azimuth = min(angles, key=lambda az: abs(az - 90))
        self.assertAlmostEqual(blocked_azimuth, 90.0, delta=1e-6)
        self.assertGreater(angles[blocked_azimuth], 2.0)
        self.assertLess(angles[blocked_azimuth], 10.0)
        clear_azimuth = min(angles, key=lambda az: abs(az - 270))
        self.assertLess(angles[clear_azimuth], 1.0)

    def test_linear_and_geometric_range_spacing_find_ridge(self):
        """
        Test that both range spacings identify the ridge, with the same
        blocking angle to within the sampling of its crest.
        """
        masks = {
            range_spacing: compute_terrain_mask(
                self.dem_path,
                0.0,
                0.0,
                station_elevation=0,
                search_radius=50000,
                number_azimuths=36,
                range_spacing=range_spacing,
            )
            for range_spacing in ("linear", "geometric")
        }
        angles = {
            key: dict(zip(m.azimuth, m.min_elevation_angle)) for key, m in masks.items()
        }
        self.assertGreater(angles["geometric"][90.0], 2.0)
        self.assertAlmostEqual(
            angles["linear"][90.0], angles["geometric"][90.0], delta=0.5
        )

    def test_geometric_range_spacing_samples_densely_near_station(self):
        """
        Test that geometric range spacing captures a narrow obstruction
        close to the station that sparse, evenly spaced samples skip.
        """
        resolution = 0.0001  # ~11 m/pixel
        data = np.zeros((400, 400), dtype=np.float32)
        # a 50 m tall wall due east, from about 1.40 to 1.48 km
        data[195:205, 326:333] = 50.0
        path = str(Path(self.tmpdir.name) / "wall.tif")
        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            height=400,
            width=400,
            count=1,
            dtype="float32",
            crs="EPSG:4326",
            transform=from_origin(-0.02, 0.02, resolution, resolution),
        ) as dst:
            dst.write(data, 1)
        # evenly spaced samples (every 192 m) fall at 1.38 and 1.58 km,
        # on either side of the wall; geometric samples are ~43 m apart there
        kwargs = {
            "search_radius": 20000,
            "number_azimuths": 4,
            "number_range_samples": 100,
        }
        linear = compute_terrain_mask(
            path, 0.0, 0.0, 0, range_spacing="linear", **kwargs
        )
        geometric = compute_terrain_mask(path, 0.0, 0.0, 0, **kwargs)
        self.assertLess(linear.min_elevation_angle[1], 1.0)
        self.assertGreater(geometric.min_elevation_angle[1], 1.0)

    def test_bad_range_spacing(self):
        """
        Test that an unknown range spacing, or geometric spacing starting
        at zero range, raises a ValueError.
        """
        with self.assertRaises(ValueError):
            compute_terrain_mask(self.dem_path, 0.0, 0.0, 0, range_spacing="log")
        with self.assertRaises(ValueError):
            compute_terrain_mask(self.dem_path, 0.0, 0.0, 0, min_range=0)

    def test_raises_when_no_dem_overlaps(self):
        """
        Test that a station far outside the DEM's coverage raises a
        ValueError rather than silently returning an empty/meaningless mask.
        """
        with self.assertRaises(ValueError):
            compute_terrain_mask(
                self.dem_path, 50.0, 50.0, station_elevation=0, search_radius=10000
            )

    def test_compute_terrain_mask_for_station_matches_direct_call(self):
        """
        Test that the RadarStation convenience wrapper produces the same
        result as calling compute_terrain_mask directly with the station's
        own longitude/latitude and antenna elevation (its ground elevation
        plus its antenna height), above the ellipsoid.
        """
        ground = compute_geoid_height(0.0, 0.0)  # the DEM is at sea level here
        station = RadarStation(
            name="test", latitude=0.0, longitude=0.0, elevation=ground, height=20
        )
        kwargs = {"search_radius": 50000, "number_azimuths": 36}
        kwargs["number_range_samples"] = 50
        direct = compute_terrain_mask(
            self.dem_path, 0.0, 0.0, ground + 20, above_ellipsoid=True, **kwargs
        )
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            wrapped = compute_terrain_mask_for_station(self.dem_path, station, **kwargs)
        self.assertEqual(direct.azimuth, wrapped.azimuth)
        self.assertEqual(direct.min_elevation_angle, wrapped.min_elevation_angle)
        # without refraction, as for a surface platform
        straight = compute_terrain_mask_for_station(
            self.dem_path, station, effective_earth_radius_factor=1, **kwargs
        )
        self.assertLess(straight.min_elevation_angle[9], wrapped.min_elevation_angle[9])

    def test_platform_terrain_masks_warn_of_other_ground(self):
        """
        Test that the terrain masks of a station and a platform whose ground
        elevation differs from the DEM's (above the ellipsoid), as a height
        above mean sea level or the default of zero, warn.
        """
        kwargs = {"search_radius": 20000, "number_azimuths": 4}
        kwargs["number_range_samples"] = 10
        geoid_height = compute_geoid_height(0.0, 0.0)
        self.assertGreater(abs(geoid_height), 15)
        for platform, compute in (
            (
                RadarStation(name="r", latitude=0.0, longitude=0.0, height=20),
                compute_terrain_mask_for_station,
            ),
            (
                SurfacePlatform(name="p", latitude=0.0, longitude=0.0, height=30),
                compute_terrain_mask_for_platform,
            ),
        ):
            with self.assertWarnsRegex(UserWarning, "ground elevation of"):
                compute(self.dem_path, platform, **kwargs)
            above = platform.model_copy(update={"elevation": geoid_height + 5})
            with warnings.catch_warnings():
                warnings.simplefilter("error", UserWarning)
                compute(self.dem_path, above, **kwargs)
                # a DEM above the ellipsoid is not converted
                mask = compute(
                    self.dem_path, platform, dem_above_ellipsoid=True, **kwargs
                )
            direct = compute_terrain_mask(
                self.dem_path,
                0.0,
                0.0,
                platform.get_altitude(),
                effective_earth_radius_factor=(
                    1
                    if isinstance(platform, SurfacePlatform)
                    else constants.EFFECTIVE_EARTH_RADIUS_FACTOR
                ),
                **kwargs,
            )
            self.assertEqual(mask.min_elevation_angle, direct.min_elevation_angle)

    def test_above_ellipsoid(self):
        """
        Test that a station elevation above the ellipsoid, with the DEM
        converted to the ellipsoid, gives nearly the mask of the same
        station above mean sea level (the geoid height varies little
        around the station).
        """
        kwargs = {"search_radius": 50000, "number_azimuths": 36}
        geoid_height = compute_geoid_height(0.0, 0.0)
        mean_sea_level = compute_terrain_mask(self.dem_path, 0.0, 0.0, 0, **kwargs)
        ellipsoid = compute_terrain_mask(
            self.dem_path, 0.0, 0.0, geoid_height, above_ellipsoid=True, **kwargs
        )
        unconverted = compute_terrain_mask(
            self.dem_path, 0.0, 0.0, geoid_height, **kwargs
        )
        np.testing.assert_allclose(
            ellipsoid.min_elevation_angle, mean_sea_level.min_elevation_angle, atol=0.02
        )
        self.assertGreater(
            np.max(
                np.abs(
                    np.subtract(
                        unconverted.min_elevation_angle,
                        mean_sea_level.min_elevation_angle,
                    )
                )
            ),
            0.1,
        )

    def test_compute_terrain_mask_for_platform_matches_direct_call(self):
        """
        Test that the SurfacePlatform convenience wrapper places the
        instruments a platform height above its ground elevation (above the
        ellipsoid, as the DEM converted to it), without refraction by
        default.
        """
        ground = compute_geoid_height(0.0, 0.0)  # the DEM is at sea level here
        platform = SurfacePlatform(
            name="test", latitude=0.0, longitude=0.0, elevation=ground, height=30
        )
        kwargs = {"search_radius": 50000, "number_azimuths": 36}
        kwargs["number_range_samples"] = 50
        direct = compute_terrain_mask(
            self.dem_path,
            0.0,
            0.0,
            ground + 30,
            effective_earth_radius_factor=1,
            above_ellipsoid=True,
            **kwargs,
        )
        wrapped = compute_terrain_mask_for_platform(self.dem_path, platform, **kwargs)
        self.assertEqual(direct.azimuth, wrapped.azimuth)
        self.assertEqual(direct.min_elevation_angle, wrapped.min_elevation_angle)
        # refraction (4/3) raises the apparent terrain
        refracted = compute_terrain_mask_for_platform(
            self.dem_path, platform, effective_earth_radius_factor=4 / 3, **kwargs
        )
        self.assertTrue(
            all(
                a > b
                for a, b in zip(
                    refracted.min_elevation_angle, wrapped.min_elevation_angle
                )
            )
        )


def _write_plane_dem(path: str, slope: float, aspect: float) -> None:
    """
    Writes a small synthetic DEM near (0, 0) of a tilted plane with a given
    slope (degrees) facing a given aspect (degrees), with meters per degree
    of the WGS 84 ellipsoid at the equator, and a band of nodata cells
    along its northern edge.
    """
    resolution = 0.0003  # about 33 m/pixel
    size = 400
    transform = from_origin(-0.06, 0.06, resolution, resolution)
    centers = -0.06 + resolution * (np.arange(size) + 0.5)
    east = np.radians(centers) * constants.EARTH_EQUATORIAL_RADIUS
    north = (
        np.radians(-centers)
        * constants.EARTH_EQUATORIAL_RADIUS
        * (1 - constants.EARTH_ECCENTRICITY**2)
    )
    east_grid, north_grid = np.meshgrid(east, north)
    # elevation rises opposite the downslope (aspect) direction
    rise = -np.tan(np.radians(slope)) * (
        east_grid * np.sin(np.radians(aspect)) + north_grid * np.cos(np.radians(aspect))
    )
    data = (1000 + rise).astype(np.float32)
    data[:20, :] = -9999
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=size,
        width=size,
        count=1,
        dtype="float32",
        crs="EPSG:4326",
        transform=transform,
        nodata=-9999,
    ) as dst:
        dst.write(data, 1)


class TestTerrainSlopeAspect(unittest.TestCase):
    """
    Unit tests for compute_terrain_slope_aspect and add_local_incidence_angles.
    """

    def setUp(self):
        self.tmp_dir = tempfile.TemporaryDirectory()
        self.west_path = str(Path(self.tmp_dir.name) / "west.tif")
        _write_plane_dem(self.west_path, 20, 270)
        self.northeast_path = str(Path(self.tmp_dir.name) / "northeast.tif")
        _write_plane_dem(self.northeast_path, 10, 45)
        self.flat_path = str(Path(self.tmp_dir.name) / "flat.tif")
        _write_plane_dem(self.flat_path, 0, 0)

    def tearDown(self):
        self.tmp_dir.cleanup()

    def test_slope_and_aspect_of_planes(self):
        """
        Test the slope and aspect of tilted planes at several points,
        including one between cell centers.
        """
        longitudes = np.array([0.0, 0.01, -0.023456])
        latitudes = np.array([0.0, -0.02, 0.011111])
        for path, slope, aspect in [
            (self.west_path, 20, 270),
            (self.northeast_path, 10, 45),
        ]:
            with self.subTest(aspect=aspect):
                slopes, aspects = compute_terrain_slope_aspect(
                    path, longitudes, latitudes
                )
                np.testing.assert_allclose(slopes, slope, atol=0.05)
                np.testing.assert_allclose(aspects, aspect, atol=0.1)

    def test_slope_across_tile_seam(self):
        """
        Test that points whose samples fall between the cells of two
        adjacent tiles are interpolated across the seam.
        """
        paths = []
        with rasterio.open(self.northeast_path) as source:
            for name, rows in [("north", (0, 200)), ("south", (200, 400))]:
                window = rasterio.windows.Window(0, rows[0], source.width, 200)
                profile = source.profile.copy()
                profile.update(height=200, transform=source.window_transform(window))
                paths.append(str(Path(self.tmp_dir.name) / f"{name}.tif"))
                with rasterio.open(paths[-1], "w", **profile) as dst:
                    dst.write(source.read(1, window=window), 1)
        # the seam is at latitude 0; samples lie 30 m north and south
        longitudes = np.array([0.0, 0.0001, -0.0002])
        latitudes = np.array([0.0, 0.0001, -0.00005])
        slopes, aspects = compute_terrain_slope_aspect(paths, longitudes, latitudes)
        np.testing.assert_allclose(slopes, 10, atol=0.05)
        np.testing.assert_allclose(aspects, 45, atol=0.1)

    def test_flat_terrain(self):
        """
        Test that flat terrain has zero slope and zero aspect, for a scalar
        point and a larger baseline.
        """
        slope, aspect = compute_terrain_slope_aspect(
            self.flat_path, 0.0, 0.0, baseline=500
        )
        self.assertEqual(slope.shape, ())
        self.assertAlmostEqual(float(slope), 0)
        self.assertAlmostEqual(float(aspect), 0)

    def test_nodata_and_outside_are_nan(self):
        """
        Test that points with nodata or outside the DEM have NaN slopes.
        """
        slopes, aspects = compute_terrain_slope_aspect(
            self.west_path, np.array([0.0, 0.0, 0.0599]), np.array([0.0, 0.056, 0.0])
        )
        self.assertFalse(np.isnan(slopes[0]))
        self.assertTrue(np.isnan(slopes[1]))
        self.assertTrue(np.isnan(slopes[2]))
        self.assertTrue(np.isnan(aspects[1]))

    def test_invalid_inputs(self):
        """
        Test that a non-positive baseline or DEMs that do not overlap the
        points raise a ValueError.
        """
        with self.assertRaises(ValueError):
            compute_terrain_slope_aspect(self.west_path, 0.0, 0.0, baseline=0)
        with self.assertRaises(ValueError):
            compute_terrain_slope_aspect(self.west_path, 10.0, 10.0)

    def test_add_local_incidence_angles(self):
        """
        Test the local incidence angles of a satellite to the west of a
        west-facing slope, and on flat terrain.
        """
        observations = gpd.GeoDataFrame(
            {"platform_alt": [40.0, 40.0], "platform_az": [270.0, 90.0]},
            geometry=[Point(0, 0), Point(0.01, 0.01)],
            crs="EPSG:4326",
        )
        result = add_local_incidence_angles(observations, self.west_path)
        self.assertNotIn("local_incidence_angle", observations.columns)
        np.testing.assert_allclose(result.terrain_slope, 20, atol=0.05)
        np.testing.assert_allclose(result.local_incidence_angle, [30, 70], atol=0.1)
        flat = add_local_incidence_angles(observations, self.flat_path)
        np.testing.assert_allclose(flat.local_incidence_angle, 50, atol=1e-6)

    def test_add_local_incidence_angles_invalid(self):
        """
        Test that observations without satellite angles or with geometries
        other than points raise a ValueError, and that empty observations
        gain the columns.
        """
        with self.assertRaises(ValueError):
            add_local_incidence_angles(
                gpd.GeoDataFrame(geometry=[Point(0, 0)], crs="EPSG:4326"),
                self.west_path,
            )
        with self.assertRaises(ValueError):
            add_local_incidence_angles(
                gpd.GeoDataFrame(
                    {"platform_alt": [40.0], "platform_az": [0.0]},
                    geometry=[box(0, 0, 0.01, 0.01)],
                    crs="EPSG:4326",
                ),
                self.west_path,
            )
        empty = add_local_incidence_angles(
            gpd.GeoDataFrame(
                {"platform_alt": [], "platform_az": []}, geometry=[], crs="EPSG:4326"
            ),
            self.west_path,
        )
        self.assertIn("local_incidence_angle", empty.columns)
        self.assertEqual(len(empty.index), 0)


def _write_dem(path, data, west, north, resolution, **options):
    """Writes a synthetic DEM of an array of elevations."""
    options = {"crs": "EPSG:4326", **options}
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        height=data.shape[0],
        width=data.shape[1],
        count=1,
        dtype=data.dtype.name,
        transform=from_origin(west, north, resolution, resolution),
        **options,
    ) as dataset:
        dataset.write(data, 1)
    return str(path)


class TestDemSources(unittest.TestCase):
    """
    Unit tests for DEMs of other coordinates, extents, and missing data.
    """

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.directory = Path(self.temporary.name)
        # a ridge of 3000 meters about 17 to 26 km east of (-104, 40)
        self.ridge = np.zeros((400, 400), dtype=np.float32)
        self.ridge[:, 220:230] = 3000
        self.path = _write_dem(self.directory / "ridge.tif", self.ridge, -106, 42, 0.01)
        self.options = {"search_radius": 50000, "number_azimuths": 36}

    def tearDown(self):
        self.temporary.cleanup()

    def test_longitudes_to_360(self):
        """
        Test that a DEM with longitudes from 0 to 360 degrees gives the same
        results as one with longitudes from -180 to 180 degrees.
        """
        other = _write_dem(self.directory / "360.tif", self.ridge, 254, 42, 0.01)
        mask = compute_terrain_mask(self.path, -104, 40, 0, **self.options)
        self.assertGreater(mask.get_min_elevation_angle(90), 5)
        np.testing.assert_allclose(
            compute_terrain_mask(
                other, -104, 40, 0, **self.options
            ).min_elevation_angle,
            mask.min_elevation_angle,
        )
        self.assertEqual(sample_dem_elevation(other, -103.75, 40), 3000)
        points = np.array([-104, -103.8]), np.array([40.0, 40.0])
        np.testing.assert_allclose(
            compute_terrain_slope_aspect(other, *points, baseline=1000),
            compute_terrain_slope_aspect(self.path, *points, baseline=1000),
        )

    def test_global_dem_across_antimeridian(self):
        """
        Test that one DEM of all longitudes is read on both sides of the
        antimeridian, for masks and slopes.
        """
        data = np.zeros((1800, 3600), dtype=np.float32)
        data[:, 2] = 3000
        path = _write_dem(self.directory / "global.tif", data, -180, 90, 0.1)
        mask = compute_terrain_mask(
            path, 179.9, 0.05, 0, search_radius=60000, number_azimuths=4
        )
        self.assertGreater(mask.min_elevation_angle[1], 4)
        data[:] = 0
        data[:, 0] = 1000
        path = _write_dem(self.directory / "step.tif", data, -180, 90, 0.1)
        slope, aspect = compute_terrain_slope_aspect(
            path, np.array([180.0, -180.0]), np.array([0.05, 0.05]), baseline=100
        )
        self.assertTrue(np.all(slope > 0))
        np.testing.assert_allclose(slope[0], slope[1])
        np.testing.assert_allclose(aspect, 270)

    def test_seams_of_tiles(self):
        """
        Test that samples along the seams of tiles have the elevations of
        their last rows and columns.
        """
        rng = np.random.default_rng(0)
        data = rng.uniform(0, 1000, (200, 200)).astype(np.float32)
        whole = _write_dem(self.directory / "whole.tif", data, -1.003, 1.003, 0.01)
        tiles = [
            _write_dem(
                self.directory / f"{row}{column}.tif",
                data[row : row + 100, column : column + 100],
                -1.003 + column * 0.01,
                1.003 - row * 0.01,
                0.01,
            )
            for row in (0, 100)
            for column in (0, 100)
        ]
        for search_radius in (30000, 45500, 61000):
            np.testing.assert_allclose(
                *(
                    compute_terrain_mask(
                        dem, 0, 0, 0, search_radius=search_radius
                    ).min_elevation_angle
                    for dem in (tiles, whole)
                )
            )

    def test_projected_dem(self):
        """
        Test that a DEM of a projection is read in longitudes and latitudes,
        without data outside it.
        """
        data = np.full((1000, 1000), 2000, dtype=np.int16)
        path = _write_dem(
            self.directory / "utm.tif", data, 400000, 4000000, 200, crs="EPSG:32612"
        )
        self.assertAlmostEqual(sample_dem_elevation(path, -111, 35.2), 2000)
        mask = compute_terrain_mask(path, -111, 35.2, 2000, search_radius=20000)
        self.assertLess(np.ptp(mask.min_elevation_angle), 0.01)
        with self.assertRaises(ValueError):
            sample_dem_elevation(path, -112.4, 35.2)

    def test_polar_dems(self):
        """
        Test that DEMs of polar stereographic projections (as those of the
        Arctic and Antarctica) are sampled in their own cells, at a pole and
        across the antimeridian, by itself and as adjacent tiles.
        """
        for crs, sign in (("EPSG:3413", 1), ("EPSG:3031", -1)):
            project = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
            for longitude, latitude in ((-180.0, 75.0), (10.0, 89.95)):
                x, y = project.transform(longitude, sign * latitude)
                west, north = round(x, -3) - 5e4, round(y, -3) + 5e4
                column, row = np.meshgrid(np.arange(500), np.arange(500))
                # (rising 1 meter per cell east and 2 per cell south)
                data = (column + 2 * row).astype(np.float32)
                name = f"{crs[5:]}_{latitude}"
                tiles = [
                    _write_dem(
                        self.directory / f"{name}_{start}.tif",
                        data[:, start : start + 250],
                        west + 200 * start,
                        north,
                        200,
                        crs=crs,
                    )
                    for start in (0, 250)
                ]
                columns, rows = np.array([20.3, 249.8, 480.6]), np.array(
                    [30.4, 250.5, 9.5]
                )
                lon, lat = project.transform(
                    west + 200 * columns, north - 200 * rows, direction="INVERSE"
                )
                for i in range(3):
                    self.assertEqual(
                        sample_dem_elevation(tiles, lon[i], lat[i]),
                        int(columns[i]) + 2 * int(rows[i]),
                    )
                scale = Geod(ellps="WGS84").inv(
                    lon[0],
                    lat[0],
                    *project.transform(
                        west + 200 * columns[0] + 200,
                        north - 200 * rows[0],
                        direction="INVERSE",
                    ),
                )[2]
                slope, _ = compute_terrain_slope_aspect(tiles, lon, lat, baseline=300)
                expected = np.degrees(np.arctan(np.sqrt(5) / scale))
                np.testing.assert_allclose(slope, expected, rtol=0.01)

    def test_unknown_station(self):
        """
        Test that a station without a position or elevation raises an error,
        rather than having a mask without blockage.
        """
        for station in ((np.nan, 40, 0), (-104, np.nan, 0), (-104, 40, np.nan)):
            with self.assertRaisesRegex(ValueError, "finite"):
                compute_terrain_mask(self.path, *station)

    def test_missing_values_and_edges(self):
        """
        Test that cells of NaN are without data, and that points on the last
        edges of a DEM are in its last cells.
        """
        data = np.full((100, 100), 500, dtype=np.float32)
        data[50, 50] = np.nan
        path = _write_dem(self.directory / "nan.tif", data, 0, 1, 0.01, nodata=np.nan)
        with self.assertRaises(ValueError):
            sample_dem_elevation(path, 0.505, 0.495)
        for point in ((0, 1), (1, 0.5), (0.5, 0), (1, 0)):
            self.assertEqual(sample_dem_elevation(path, *point), 500)
        self.assertEqual(sample_dem_elevation([Path(path)], 0.1, 0.1), 500)
        with self.assertRaises(ValueError):
            sample_dem_elevation(path, np.nan, 0.5)

    def test_unknown_points(self):
        """
        Test that slopes of unknown points are unknown, and of none are none.
        """
        slope, aspect = compute_terrain_slope_aspect(
            self.path, np.array([-104, np.nan]), np.array([40, np.nan])
        )
        np.testing.assert_array_equal(slope, [0, np.nan])
        np.testing.assert_array_equal(aspect, [0, np.nan])
        slope, _ = compute_terrain_slope_aspect(self.path, np.array([]), np.array([]))
        self.assertEqual(len(slope), 0)

    def test_projected_observations(self):
        """
        Test local incidence angles of observations of another coordinate
        reference system.
        """
        observations = gpd.GeoDataFrame(
            {"platform_alt": [60.0], "platform_az": [90.0]},
            geometry=[Point(-104, 40)],
            crs="EPSG:4326",
        ).to_crs("EPSG:3857")
        result = add_local_incidence_angles(observations, self.path)
        self.assertEqual(result.crs, observations.crs)
        self.assertAlmostEqual(result.local_incidence_angle[0], 30)

    def test_missing_remote_sources(self):
        """
        Test that remote sources that do not exist are left out with a
        warning, and that other sources that cannot be read raise an error.
        """
        read_source = _dem.read_source

        def read(path, *points):
            return None if "sea" in path else read_source(self.path, *points)

        with mock.patch.object(_dem, "read_source", read):
            with self.assertWarnsRegex(UserWarning, "1 of 2 .*sea.tif"):
                mask = compute_terrain_mask(
                    ["https://example.com/sea.tif", "https://example.com/land.tif"],
                    -104,
                    40,
                    0,
                    **self.options,
                )
            with self.assertRaisesRegex(ValueError, "do not exist"):
                compute_terrain_mask("https://example.com/sea.tif", -104, 40, 0)
        self.assertEqual(
            mask, compute_terrain_mask(self.path, -104, 40, 0, **self.options)
        )
        with self.assertRaises(rasterio.errors.RasterioIOError):
            compute_terrain_mask(str(self.directory / "none.tif"), -104, 40, 0)

    def test_invalid_ranges(self):
        """
        Test that ranges that are negative or out of order raise an error.
        """
        for ranges in (
            {"min_range": 0},
            {"min_range": -1, "range_spacing": "linear"},
            {"search_radius": 500},
        ):
            with self.assertRaises(ValueError):
                compute_terrain_mask(self.path, -104, 40, 0, **ranges)

    def test_scaled_dem(self):
        """
        Test that the scale and offset of a DEM of integers are applied.
        """
        path = Path(self.directory) / "scaled.tif"
        _write_dem(path, (self.ridge / 10).astype(np.int16), -106, 42, 0.01)
        with rasterio.open(path, "r+") as dataset:
            dataset.scales, dataset.offsets = (10.0,), (5.0,)
        self.assertAlmostEqual(sample_dem_elevation(str(path), -103.75, 40), 3005)
        self.assertAlmostEqual(sample_dem_elevation(str(path), -104, 40), 5)
