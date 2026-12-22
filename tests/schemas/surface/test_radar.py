"""
Unit tests for the RadarStation schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timezone

import numpy as np
import shapely
from pydantic import ValidationError
from shapely.geometry import LineString, MultiPolygon, Polygon
from skyfield.api import wgs84
from skyfield.framelib import itrs

from tatc import config, constants
from tatc.schemas import RadarBand, RadarStation, TerrainMask
from tatc.utils import compute_radar_ground_range_bounds


class TestRadarStation(unittest.TestCase):
    """
    Unit tests for the RadarStation schema.
    """

    def test_height(self):
        """
        Test that the antenna is the height above the ground elevation (by
        default, at it), and that its coverage depends only on their sum.
        """
        self.assertEqual(
            RadarStation(name="test", latitude=0, longitude=0, elevation=400).height, 0
        )
        split = RadarStation(
            name="test", latitude=0, longitude=0, elevation=385, height=19
        )
        whole = RadarStation(name="test", latitude=0, longitude=0, elevation=404)
        self.assertEqual(split.get_altitude(), 404)
        self.assertEqual(
            split.compute_ground_ranges(3000), whole.compute_ground_ranges(3000)
        )
        self.assertTrue(
            split.compute_footprint(3000).equals(whole.compute_footprint(3000))
        )
        with self.assertRaises(ValidationError):
            RadarStation(name="test", latitude=0, longitude=0, height=-1)

    def test_zero_beam_width_bounds_beam_centers(self):
        """
        Test that a zero beam_width bounds coverage by the lowest and
        highest beam centers.
        """
        o = RadarStation(
            name="test", latitude=0, longitude=0, elevation=400, beam_width=0
        )
        self.assertEqual(
            o.compute_ground_ranges(3048),
            compute_radar_ground_range_bounds(0.5, 19.5, 460000, 3048, 400),
        )

    def test_beam_width_extends_ground_ranges(self):
        """
        Test that half the beam_width extends the observed elevation angles
        beyond the lowest and highest beam centers, widening the annulus
        at both edges.
        """
        o = RadarStation(name="test", latitude=0, longitude=0, elevation=400)
        centers = RadarStation(
            name="test", latitude=0, longitude=0, elevation=400, beam_width=0
        )
        self.assertEqual(
            o.compute_ground_ranges(3048),
            compute_radar_ground_range_bounds(0.025, 19.975, 460000, 3048, 400),
        )
        inner, outer = o.compute_ground_ranges(3048)
        self.assertLess(inner, centers.compute_ground_ranges(3048)[0])
        self.assertGreater(outer, centers.compute_ground_ranges(3048)[1])

    def test_get_effective_max_elevation_angle(self):
        """
        Test that the effective maximum elevation angle adds half the beam
        width and is capped at 90 degrees.
        """
        o = RadarStation(name="test", latitude=0, longitude=0)
        self.assertAlmostEqual(
            o.get_effective_max_elevation_angle(), 19.975, delta=1e-9
        )
        o = RadarStation(name="test", latitude=0, longitude=0, max_elevation_angle=90)
        self.assertEqual(o.get_effective_max_elevation_angle(), 90)

    def test_negative_min_elevation_angle(self):
        """
        Test that a negative minimum elevation angle (scanning below local
        horizontal from an elevated site) is accepted and extends coverage
        at a target height above the station.
        """
        o = RadarStation(
            name="test",
            latitude=0,
            longitude=0,
            elevation=2290,
            min_elevation_angle=-0.2,
        )
        self.assertEqual(o.min_elevation_angle, -0.2)
        nominal = RadarStation(name="test", latitude=0, longitude=0, elevation=2290)
        self.assertGreater(
            o.compute_ground_ranges(3048)[1], nominal.compute_ground_ranges(3048)[1]
        )

    def test_bad_max_elevation_angle_less_than_min(self):
        """
        Test that a max_elevation_angle below min_elevation_angle is rejected.
        """
        with self.assertRaises(ValidationError):
            RadarStation(
                name="test",
                latitude=0,
                longitude=0,
                min_elevation_angle=10,
                max_elevation_angle=5,
            )

    def test_compute_footprint_empty_at_and_below_station_elevation(self):
        """
        Test that a target at or below the station's own elevation is not
        observable when every beam departs above local horizontal.
        """
        station = RadarStation(name="test", latitude=0, longitude=0, elevation=2000)
        self.assertTrue(station.compute_footprint(elevation=2000).is_empty)
        self.assertTrue(station.compute_footprint(elevation=1500).is_empty)

    def test_compute_footprint_below_station_negative_tilt(self):
        """
        Test that a beam departing below local horizontal observes a target
        below the station in an annulus between its descending and climbing
        crossings, and nothing below the beam's lowest point.
        """
        station = RadarStation(
            name="test",
            latitude=0,
            longitude=0,
            elevation=2290,
            min_elevation_angle=-0.2,
        )
        footprint = station.compute_footprint(elevation=2000)
        self.assertIsInstance(footprint, Polygon)
        self.assertEqual(len(footprint.interiors), 1)
        self.assertTrue(station.compute_footprint(elevation=1500).is_empty)

    def test_compute_footprint_annulus_above_station(self):
        """
        Test that a target well above the station's elevation produces an
        annulus (one interior "cone of silence" ring).
        """
        station = RadarStation(name="test", latitude=0, longitude=0, elevation=0)
        footprint = station.compute_footprint(elevation=3048)
        self.assertIsInstance(footprint, Polygon)
        self.assertFalse(footprint.is_empty)
        self.assertEqual(len(footprint.interiors), 1)

    def test_compute_footprint_empty_when_unreachable(self):
        """
        Test that a target too high to be reached within max_range yields
        an empty footprint.
        """
        station = RadarStation(
            name="test", latitude=0, longitude=0, elevation=0, max_range=1000
        )
        footprint = station.compute_footprint(elevation=100000)
        self.assertTrue(footprint.is_empty)

    def test_compute_footprint_annulus_area_matches_ground_ranges(self):
        """
        Test that the computed footprint's area (in a local equal-distance
        projection, approximated here via the planar area near the
        equator) is consistent with the analytic annulus area
        pi * (outer^2 - inner^2), within a tolerance that accounts for
        oblate-Earth/projection distortion.
        """
        station = RadarStation(name="test", latitude=0, longitude=0, elevation=0)
        inner, outer = station.compute_ground_ranges(elevation=3048)
        footprint = station.compute_footprint(elevation=3048)
        # reproject to the same local equidistant CRS used internally to
        # compare areas on a comparable (meters) basis
        import pyproj

        from tatc.utils.footprints import _transform

        to_crs = pyproj.Transformer.from_crs(
            "EPSG:4326", "+proj=eqc +lat_ts=0 +datum=WGS84 +units=m", always_xy=True
        )
        projected = _transform(footprint, to_crs)
        expected_area = math.pi * (outer**2 - inner**2)
        self.assertAlmostEqual(projected.area / expected_area, 1.0, delta=0.05)


class TestRadarStationTerrainMask(unittest.TestCase):
    """
    Unit tests for RadarStation's terrain_mask-aware behavior.
    """

    def setUp(self):
        self.mask = TerrainMask(
            azimuth=[0, 45, 90, 180, 270, 315],
            min_elevation_angle=[0.5, 5, 0.5, 0.5, 0.5, 5],
        )
        self.station = RadarStation(
            name="test", latitude=0, longitude=0, elevation=0, terrain_mask=self.mask
        )
        self.unmasked = RadarStation(name="test", latitude=0, longitude=0, elevation=0)

    def test_get_effective_min_elevation_angle_uses_terrain(self):
        """
        Test that the effective minimum elevation angle is raised at a
        blocked azimuth and matches the nominal value at a clear azimuth.
        """
        self.assertAlmostEqual(
            self.station.get_effective_min_elevation_angle(45), 5, delta=1e-6
        )
        self.assertAlmostEqual(
            self.station.get_effective_min_elevation_angle(180),
            self.station.min_elevation_angle,
            delta=1e-6,
        )

    def test_get_effective_min_elevation_angle_capped_at_max(self):
        """
        Test that the effective minimum elevation angle never exceeds the
        effective maximum elevation angle, even if terrain blockage would
        otherwise be higher.
        """
        mask = TerrainMask(azimuth=[0, 180], min_elevation_angle=[0.5, 50])
        station = RadarStation(
            name="test",
            latitude=0,
            longitude=0,
            max_elevation_angle=19.5,
            terrain_mask=mask,
        )
        self.assertAlmostEqual(
            station.get_effective_min_elevation_angle(180), 19.975, delta=1e-9
        )

    def test_get_effective_min_elevation_angle_no_mask(self):
        """
        Test that, without a terrain_mask, the effective minimum elevation
        angle is the lower half-power edge of the lowest beam.
        """
        self.assertAlmostEqual(
            self.unmasked.get_effective_min_elevation_angle(45),
            self.unmasked.min_elevation_angle - self.unmasked.beam_width / 2,
            delta=1e-9,
        )

    def test_get_effective_min_elevation_angle_terrain_within_beam(self):
        """
        Test that terrain below the lowest beam center but above its lower
        half-power edge raises the effective minimum elevation angle to the
        terrain angle.
        """
        mask = TerrainMask(azimuth=[0, 180], min_elevation_angle=[0.3, 0.3])
        station = RadarStation(name="test", latitude=0, longitude=0, terrain_mask=mask)
        self.assertAlmostEqual(
            station.get_effective_min_elevation_angle(90), 0.3, delta=1e-9
        )

    def test_compute_ground_range_profile_shape(self):
        """
        Test that the ground range profile returns the requested number of
        azimuth samples, evenly spaced.
        """
        profile = self.station.compute_ground_range_profile(
            elevation=3048, number_points=36
        )
        self.assertEqual(len(profile), 36)
        azimuths = [azimuth for azimuth, _, _ in profile]
        self.assertEqual(azimuths, sorted(azimuths))
        self.assertAlmostEqual(azimuths[1] - azimuths[0], 10, delta=1e-9)

    def test_compute_ground_range_profile_shrinks_outer_at_blocked_azimuth(self):
        """
        Test that, for a target elevation well above the station, the outer
        ground range is smaller at a terrain-blocked azimuth than at a
        clear one.
        """
        profile = {
            azimuth: (inner, outer)
            for azimuth, inner, outer in self.station.compute_ground_range_profile(
                elevation=3048, number_points=360
            )
        }
        self.assertLess(profile[45][1], profile[180][1])

    def test_compute_ground_range_profile_inner_unaffected_by_terrain(self):
        """
        Test that the inner (cone of silence) ground range is the same at
        every non-blocked azimuth, since it depends only on
        max_elevation_angle, not terrain.
        """
        profile = self.station.compute_ground_range_profile(
            elevation=3048, number_points=360
        )
        inner_values = {round(inner, 3) for _, inner, outer in profile if outer > 0}
        self.assertEqual(len(inner_values), 1)

    def test_compute_footprint_with_terrain_mask_smaller_than_symmetric(self):
        """
        Test that a terrain-masked footprint at an elevated target is
        non-empty and smaller in area than the azimuthally symmetric
        (unmasked) footprint: along a blocked azimuth, it extends only to
        where a beam at the mask's elevation angle reaches the target
        elevation, and along a clear azimuth to the symmetric range.
        """
        # blocked at 5 deg toward the east (azimuth 90), clear (below the
        # lowest beam's lower edge) toward the west (azimuth 270)
        mask = TerrainMask(azimuth=[0, 90, 180, 270], min_elevation_angle=[0, 5, 0, 0])
        station = RadarStation(
            name="test", latitude=0, longitude=0, elevation=0, terrain_mask=mask
        )
        masked = station.compute_footprint(elevation=3048, number_points=360)
        unmasked = self.unmasked.compute_footprint(elevation=3048)
        self.assertFalse(masked.is_empty)
        self.assertLess(masked.area, unmasked.area)

        def ground_range(elevation_angle, height):
            # 4/3 Earth model: a beam leaving at elevation angle theta reaches
            # height h above the antenna where the central angle phi satisfies
            # (R' + h) cos(theta + phi) = R' cos(theta) (law of sines in the
            # triangle of Earth center, antenna, and target), and the ground
            # range is the arc R' phi
            radius = (
                constants.EFFECTIVE_EARTH_RADIUS_FACTOR * constants.EARTH_MEAN_RADIUS
            )
            theta = math.radians(elevation_angle)
            return radius * (
                math.acos(radius * math.cos(theta) / (radius + height)) - theta
            )

        def extent(footprint, east):
            # ground distance from the station (on the equator) to the far
            # edge of the footprint along the equator: a WGS 84 geodesic
            ray = LineString([(0, 0), (10 if east else -10, 0)])
            bounds = shapely.force_2d(footprint).intersection(ray).bounds
            longitude = bounds[2] if east else -bounds[0]
            return constants.EARTH_EQUATORIAL_RADIUS * math.radians(longitude)

        # blocked azimuth: the beam clears the terrain at 5 deg (34.0 km);
        # 3048 m / tan(5 deg) is 34.8 km on a flat Earth
        self.assertAlmostEqual(extent(masked, True), ground_range(5, 3048), delta=1)
        # clear azimuth: the lowest beam's lower half-power edge (0.5 - 0.95 / 2
        # = 0.025 deg), as without a mask (223.8 km)
        lowest = self.unmasked.min_elevation_angle - self.unmasked.beam_width / 2
        self.assertAlmostEqual(
            extent(masked, False), ground_range(lowest, 3048), delta=1
        )
        self.assertAlmostEqual(
            extent(unmasked, False), ground_range(lowest, 3048), delta=1
        )

    def test_compute_footprint_with_terrain_mask_is_valid(self):
        """
        Test that a terrain-masked footprint is a valid, non-empty geometry.
        """
        footprint = self.station.compute_footprint(elevation=3048, number_points=72)
        self.assertIsInstance(footprint, (Polygon, MultiPolygon))
        self.assertTrue(footprint.is_valid)
        self.assertFalse(footprint.is_empty)

    def test_compute_footprint_with_terrain_mask_below_station(self):
        """
        Test that a terrain-masked footprint of a target below the station,
        whose inner bound varies with the terrain-raised lowest angle, is
        valid, non-empty, and smaller than the unmasked footprint.
        """
        mask = TerrainMask(
            azimuth=[0, 90, 180, 270], min_elevation_angle=[-1, -0.3, 0.5, -1]
        )
        masked = RadarStation(
            name="test",
            latitude=0,
            longitude=0,
            elevation=2290,
            min_elevation_angle=-0.2,
            terrain_mask=mask,
        )
        unmasked = RadarStation(
            name="test",
            latitude=0,
            longitude=0,
            elevation=2290,
            min_elevation_angle=-0.2,
        )
        footprint = masked.compute_footprint(elevation=2000, number_points=72)
        self.assertTrue(footprint.is_valid)
        self.assertFalse(footprint.is_empty)
        self.assertLess(footprint.area, unmasked.compute_footprint(elevation=2000).area)

    def test_compute_footprint_fully_blocked_is_empty(self):
        """
        Test that a station with every azimuth blocked beyond what the
        target elevation requires returns an empty footprint.
        """
        mask = TerrainMask(azimuth=[0, 180], min_elevation_angle=[19.5, 19.5])
        station = RadarStation(
            name="test", latitude=0, longitude=0, max_range=1000, terrain_mask=mask
        )
        footprint = station.compute_footprint(elevation=100000, number_points=36)
        self.assertTrue(footprint.is_empty)

    def test_compute_footprint_with_terrain_mask_across_anti_meridian(self):
        """
        Test that a terrain-masked footprint crossing the anti-meridian, with
        a cone of silence (a uniform inner circle, for a target above the
        station) or an inner profile (for a target below it), is split along
        the anti-meridian and has the same area as that of the same station
        180 degrees of longitude away.
        """
        below_mask = TerrainMask(
            azimuth=[0, 90, 180, 270], min_elevation_angle=[-1, -0.3, 0.5, -1]
        )
        cases = [
            (3048, {"terrain_mask": self.mask}),
            (
                2000,
                {
                    "terrain_mask": below_mask,
                    "elevation": 2290,
                    "min_elevation_angle": -0.2,
                },
            ),
        ]
        for elevation, fields in cases:
            with self.subTest(elevation=elevation):
                near = RadarStation(
                    name="test", latitude=52.9, longitude=179.9, **fields
                )
                far = RadarStation(name="test", latitude=52.9, longitude=-0.1, **fields)
                footprint = near.compute_footprint(elevation, number_points=72)
                reference = far.compute_footprint(elevation, number_points=72)
                self.assertTrue(footprint.is_valid)
                self.assertIsInstance(footprint, MultiPolygon)
                min_longitude, _, max_longitude, _ = footprint.bounds
                self.assertGreaterEqual(min_longitude, -180)
                self.assertLessEqual(max_longitude, 180)
                self.assertAlmostEqual(
                    footprint.area, reference.area, delta=1e-9 * reference.area
                )

    def test_compute_ground_range_profile_default_shape(self):
        """
        Test that the number of azimuth samples is that of the configuration by
        default.
        """
        points = config.get_rc().footprint_points_radar_azimuthal
        self.assertEqual(
            self.station.compute_ground_range_profile(elevation=3048),
            self.station.compute_ground_range_profile(
                elevation=3048, number_points=points
            ),
        )


class TestRadarBand(unittest.TestCase):
    """
    Unit tests for the RadarBand enum and RadarStation.from_band.
    """

    def test_from_band_tags_band(self):
        """
        Test that from_band tags the constructed station with the
        requested band.
        """
        for band in (RadarBand.S, RadarBand.C, RadarBand.X):
            station = RadarStation.from_band(band, name="test", latitude=0, longitude=0)
            self.assertEqual(station.band, band)

    def test_from_band_max_range_decreases_s_to_x(self):
        """
        Test that the nominal max_range decreases from S-band to C-band to
        X-band, reflecting greater susceptibility to attenuation at
        shorter wavelengths.
        """
        s = RadarStation.from_band(RadarBand.S, name="s", latitude=0, longitude=0)
        c = RadarStation.from_band(RadarBand.C, name="c", latitude=0, longitude=0)
        x = RadarStation.from_band(RadarBand.X, name="x", latitude=0, longitude=0)
        self.assertGreater(s.max_range, c.max_range)
        self.assertGreater(c.max_range, x.max_range)

    def test_from_band_s_matches_default_max_range(self):
        """
        Test that the S-band nominal max_range matches RadarStation's own
        default (both represent the same NEXRAD WSR-88D convention).
        """
        s = RadarStation.from_band(RadarBand.S, name="s", latitude=0, longitude=0)
        default = RadarStation(name="default", latitude=0, longitude=0)
        self.assertEqual(s.max_range, default.max_range)

    def test_from_band_max_range_override(self):
        """
        Test that an explicit max_range keyword argument overrides the
        band's nominal default.
        """
        station = RadarStation.from_band(
            RadarBand.X, name="test", latitude=0, longitude=0, max_range=12345
        )
        self.assertEqual(station.max_range, 12345)


class TestRadarStationTrack(unittest.TestCase):
    """
    Unit tests for `RadarStation.get_track`.
    """

    def test_get_track(self):
        """
        Test that the track is at the antenna's Earth-fixed position, at one
        or more times.
        """
        station = RadarStation(
            name="KIWA", latitude=33.289, longitude=-111.67, elevation=385, height=19
        )
        expected = wgs84.latlon(33.289, -111.67, 404).itrs_xyz.m
        position, _ = station.get_track().frame_xyz_and_velocity(itrs)
        np.testing.assert_allclose(position.m, expected, atol=1e-3)
        times = [datetime(2020, 6, 1, hour, tzinfo=timezone.utc) for hour in (0, 12)]
        position, _ = station.get_track(times).frame_xyz_and_velocity(itrs)
        np.testing.assert_allclose(
            position.m, np.stack([expected] * 2, axis=1), atol=1e-3
        )
