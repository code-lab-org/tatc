"""
Unit tests for the PointedInstrument schema.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np
from pydantic import ValidationError
from pyproj import Proj
from shapely.geometry import Point
from skyfield.api import EarthSatellite, wgs84

from tatc.constants import timescale
from tatc.schemas import (
    Attitude,
    CircularOrbit,
    GeosynchronousOrbit,
    PointedInstrument,
    Satellite,
)
from tatc.utils import field_of_regard_to_swath_width, geodesic_distance
from tatc.utils.projection import (
    VelocityFrame,
    ViewGeometry,
    compute_ground_advance,
    compute_incidence_angle,
    compute_projected_ray_position,
    compute_view_angles,
)


class TestPointedInstrument(unittest.TestCase):
    """
    Unit tests for the PointedInstrument schema.
    """

    def setUp(self):
        noon_utc = datetime(2020, 3, 20, 12, tzinfo=timezone.utc)
        self.test_time = timescale.from_datetime(noon_utc)
        self.test_sat = EarthSatellite.from_satrec(
            CircularOrbit(
                mean_altitude=500000,
                true_anomaly=0,
                epoch=noon_utc,
                inclination=0.0,
                right_ascension_ascending_node=0.0,
            )
            .to_gp_orbit()
            .elements[0]
            .to_satrec(),
            timescale,
        )
        self.orbit_track = self.test_sat.at(self.test_time)  # type: ignore

    def test_good_data(self):
        """
        Test that a PointedInstrument can be created with valid data.
        """
        good_data = {
            "name": "Test Instrument",
            "cross_track_field_of_view": 20.0,
            "along_track_field_of_view": 10.0,
            "roll_angle": 5.0,
            "pitch_angle": -5.0,
            "is_rectangular": True,
            "cross_track_pixels": 4,
            "along_track_pixels": 2,
            "cross_track_oversampling": 0.1,
            "along_track_oversampling": 0.2,
        }
        o = PointedInstrument(**good_data)
        self.assertEqual(
            o.cross_track_field_of_view, good_data["cross_track_field_of_view"]
        )
        self.assertEqual(
            o.along_track_field_of_view, good_data["along_track_field_of_view"]
        )
        self.assertEqual(o.roll_angle, good_data["roll_angle"])
        self.assertEqual(o.pitch_angle, good_data["pitch_angle"])
        self.assertEqual(o.is_rectangular, good_data["is_rectangular"])
        self.assertEqual(o.cross_track_pixels, good_data["cross_track_pixels"])
        self.assertEqual(o.along_track_pixels, good_data["along_track_pixels"])
        self.assertEqual(
            o.cross_track_oversampling, good_data["cross_track_oversampling"]
        )
        self.assertEqual(
            o.along_track_oversampling, good_data["along_track_oversampling"]
        )

    def test_defaults(self):
        """
        Test that optional fields default to a single non-rectangular,
        boresight-pointed pixel with no oversampling.
        """
        o = PointedInstrument(
            name="Test Instrument",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=10.0,
        )
        self.assertEqual(o.roll_angle, 0)
        self.assertEqual(o.pitch_angle, 0)
        self.assertFalse(o.is_rectangular)
        self.assertEqual(o.cross_track_pixels, 1)
        self.assertEqual(o.along_track_pixels, 1)
        self.assertEqual(o.cross_track_oversampling, 0)
        self.assertEqual(o.along_track_oversampling, 0)
        self.assertEqual(o.velocity_frame, VelocityFrame.EARTH_FIXED)

    def test_field_of_view_bounds(self):
        """
        Test that cross/along track field of view must be in (0, 180].
        """
        PointedInstrument(
            name="t", cross_track_field_of_view=180.0, along_track_field_of_view=180.0
        )
        with self.assertRaises(ValidationError):
            PointedInstrument(
                name="t", cross_track_field_of_view=0.0, along_track_field_of_view=10.0
            )
        with self.assertRaises(ValidationError):
            PointedInstrument(
                name="t",
                cross_track_field_of_view=10.0,
                along_track_field_of_view=180.1,
            )

    def test_angle_bounds(self):
        """
        Test that roll/pitch angle must be in [-180, 180].
        """
        PointedInstrument(
            name="t",
            cross_track_field_of_view=10.0,
            along_track_field_of_view=10.0,
            roll_angle=180.0,
            pitch_angle=-180.0,
        )
        with self.assertRaises(ValidationError):
            PointedInstrument(
                name="t",
                cross_track_field_of_view=10.0,
                along_track_field_of_view=10.0,
                roll_angle=180.1,
            )
        with self.assertRaises(ValidationError):
            PointedInstrument(
                name="t",
                cross_track_field_of_view=10.0,
                along_track_field_of_view=10.0,
                pitch_angle=-180.1,
            )

    def test_pixel_count_bounds(self):
        """
        Test that cross/along track pixel counts must be at least 1.
        """
        with self.assertRaises(ValidationError):
            PointedInstrument(
                name="t",
                cross_track_field_of_view=10.0,
                along_track_field_of_view=10.0,
                cross_track_pixels=0,
            )
        with self.assertRaises(ValidationError):
            PointedInstrument(
                name="t",
                cross_track_field_of_view=10.0,
                along_track_field_of_view=10.0,
                along_track_pixels=0,
            )

    def test_oversampling_bounds(self):
        """
        Test that cross/along track oversampling must be less than 1, and
        may be negative (a gap between pixels).
        """
        gaps = PointedInstrument(
            name="t",
            cross_track_field_of_view=10.0,
            along_track_field_of_view=10.0,
            cross_track_oversampling=-1.5,
        )
        self.assertEqual(gaps.cross_track_oversampling, -1.5)
        with self.assertRaises(ValidationError):
            PointedInstrument(
                name="t",
                cross_track_field_of_view=10.0,
                along_track_field_of_view=10.0,
                along_track_oversampling=1.0,
            )

    def test_get_cross_track_instantaneous_field_of_view_single_pixel(self):
        """
        Test that a single pixel's instantaneous field of view equals the
        full cross track field of view when there is no oversampling.
        """
        o = PointedInstrument(
            name="t", cross_track_field_of_view=20.0, along_track_field_of_view=10.0
        )
        self.assertAlmostEqual(o.get_cross_track_instantaneous_field_of_view(), 20.0)

    def test_get_cross_track_instantaneous_field_of_view_with_oversampling(self):
        """
        Test that oversampling (fractional pixel overlap) inflates each
        pixel's instantaneous field of view beyond the non-overlapping
        pixel pitch (field of view / pixel count), consistent with the
        pixel footprints overlapping by the requested fraction.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=10.0,
            cross_track_pixels=4,
            cross_track_oversampling=0.5,
        )
        # pitch = 20 / 4 = 5 degrees; ifov = pitch / (1 - 0.5) = 10 degrees
        self.assertAlmostEqual(o.get_cross_track_instantaneous_field_of_view(), 10.0)

    def test_get_along_track_instantaneous_field_of_view_with_oversampling(self):
        """
        Test that oversampling inflates the along track instantaneous
        field of view analogously to the cross track case.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=10.0,
            along_track_pixels=2,
            along_track_oversampling=0.5,
        )
        # pitch = 10 / 2 = 5 degrees; ifov = pitch / (1 - 0.5) = 10 degrees
        self.assertAlmostEqual(o.get_along_track_instantaneous_field_of_view(), 10.0)

    def test_pixel_offsets_span_field_of_view_with_oversampling(self):
        """
        Test that the pixel centers are spaced evenly across the field of
        view (by its share per pixel), whatever the oversampling, so that the
        outermost centers lie half a spacing inside its edges.
        """
        for oversampling in (-0.5, 0, 0.5):
            o = PointedInstrument(
                name="t",
                cross_track_field_of_view=96.0,
                along_track_field_of_view=1.0,
                cross_track_pixels=96,
                cross_track_oversampling=oversampling,
            )
            first, _ = o._get_pixel_offsets(0, 0)
            last, _ = o._get_pixel_offsets(95, 0)
            self.assertAlmostEqual(first, -47.5)
            self.assertAlmostEqual(last, 47.5)
            self.assertAlmostEqual(o.get_cross_track_sample_spacing(), 1.0)
            self.assertAlmostEqual(
                o.get_cross_track_instantaneous_field_of_view(),
                1.0 / (1 - oversampling),
            )

    def test_compute_sample_size_at_nadir(self):
        """
        Test that a pixel viewing the sub-satellite point spans about its
        instantaneous field of view times the altitude, along and across
        track, and that a gap between pixels makes the spacing larger than
        the pixel.
        """
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        orbit = CircularOrbit(altitude=800e3, inclination=98, epoch=start)
        track = orbit.to_gp_orbit().get_orbit_track(start)
        target = wgs84.subpoint_of(track)
        height = wgs84.height_of(track).m
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=100.0,
            along_track_field_of_view=1.0,
            cross_track_pixels=100,
            cross_track_oversampling=-1.0,
        )
        along, cross = o.compute_sample_size(track, target)
        self.assertAlmostEqual(along / (height * np.radians(1.0)), 1, places=3)
        self.assertAlmostEqual(cross / (height * np.radians(0.5)), 1, places=3)
        along_spacing, cross_spacing = o.compute_sample_spacing(track, target)
        self.assertAlmostEqual(along_spacing, along, delta=1)
        self.assertAlmostEqual(cross_spacing / cross, 2, places=3)

    def test_compute_sample_size_off_nadir(self):
        """
        Test that a pixel viewing a target off nadir, across track, is longer
        across track than along track by about the secant of the target's
        zenith angle, and that both grow with the slant range.
        """
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        orbit = CircularOrbit(altitude=800e3, inclination=98, epoch=start)
        track = orbit.to_gp_orbit().get_orbit_track(start)
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=100.0,
            along_track_field_of_view=1.0,
            cross_track_pixels=100,
            roll_angle=40,
        )
        target = o.compute_footprint_center(track)
        along, cross = o.compute_sample_size(track, target)
        altitude, _, distance = (track - target.at(track.t)).altaz()
        zenith = np.radians(90 - altitude.degrees)
        self.assertAlmostEqual(along / (distance.m * np.radians(1.0)), 1, places=2)
        self.assertAlmostEqual(cross * np.cos(zenith) / along, 1, places=2)

    def test_scan_period_bounds(self):
        """
        Test that the scan period defaults to None and must be positive.
        """
        o = PointedInstrument(
            name="t", cross_track_field_of_view=100.0, along_track_field_of_view=1.0
        )
        self.assertIsNone(o.scan_period)
        for value in (0, -1):
            with self.assertRaises(ValidationError):
                PointedInstrument(
                    name="t",
                    cross_track_field_of_view=100.0,
                    along_track_field_of_view=1.0,
                    scan_period=value,
                )

    def test_compute_ground_advance_matches_subpoints(self):
        """
        Test that the ground advance at the sub-satellite point over a short
        period matches the distance between the sub-satellite points at the
        start and end of the period.
        """
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        orbit = CircularOrbit(altitude=800e3, inclination=98, epoch=start).to_gp_orbit()
        track = orbit.get_orbit_track(start)
        later = wgs84.subpoint_of(orbit.get_orbit_track(start + timedelta(seconds=2)))
        target = wgs84.subpoint_of(track)
        advance = compute_ground_advance(track, target, 2)
        expected = geodesic_distance(
            target.longitude.degrees,
            target.latitude.degrees,
            later.longitude.degrees,
            later.latitude.degrees,
        )
        self.assertIsInstance(float(advance), float)
        self.assertAlmostEqual(advance / expected, 1, places=3)

    def test_compute_sample_spacing_with_scan_period(self):
        """
        Test that the along-track spacing of a scanner with one pixel along
        track is the advance of its scans, nearly constant across the scan,
        while its angular spacing grows toward the edges; and that the
        spacing of an array of detectors is the larger of its pitch and the
        advance per detector.
        """
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        orbit = CircularOrbit(altitude=800e3, inclination=98, epoch=start)
        track = orbit.to_gp_orbit().get_orbit_track(start)
        scanner = PointedInstrument(
            name="t",
            cross_track_field_of_view=100.0,
            along_track_field_of_view=1.0,
            cross_track_pixels=100,
            view_geometry=ViewGeometry.SCAN,
            scan_period=2.0,
        )
        angular = scanner.model_copy(update={"scan_period": None})
        nadir = wgs84.subpoint_of(track)
        edge = compute_projected_ray_position(track, 0, 0, 50)
        advance = compute_ground_advance(track, nadir, 2.0)
        along_nadir, _ = scanner.compute_sample_spacing(track, nadir)
        along_edge, _ = scanner.compute_sample_spacing(track, edge)
        self.assertAlmostEqual(along_nadir, advance)
        self.assertGreater(along_edge / along_nadir, 0.95)
        self.assertLess(along_edge / along_nadir, 1.0)
        angular_nadir, _ = angular.compute_sample_spacing(track, nadir)
        angular_edge, _ = angular.compute_sample_spacing(track, edge)
        self.assertGreater(angular_edge / angular_nadir, 1.5)
        # an array of 10 detectors whose pitch matches the advance per detector at nadir
        pitch = np.degrees(advance / 10 / wgs84.height_of(track).m)
        array = scanner.model_copy(
            update={"along_track_field_of_view": 10 * pitch, "along_track_pixels": 10}
        )
        array_nadir, _ = array.compute_sample_spacing(track, nadir)
        array_edge, _ = array.compute_sample_spacing(track, edge)
        self.assertAlmostEqual(array_nadir / (advance / 10), 1, places=2)
        pitch_edge, _ = array.model_copy(
            update={"scan_period": None}
        ).compute_sample_spacing(track, edge)
        self.assertAlmostEqual(array_edge, pitch_edge)
        self.assertGreater(array_edge, along_edge / 10)

    def test_get_pixel_cone_and_clock_angle_single_pixel(self):
        """
        Test that a single pixel (spanning the full field of view) is
        centered on boresight: zero cone angle, with a clock angle of zero
        (the arctangent of zero along-track and cross-track offsets).
        """
        o = PointedInstrument(
            name="t", cross_track_field_of_view=20.0, along_track_field_of_view=10.0
        )
        cone, clock = o.get_pixel_cone_and_clock_angle(0, 0)
        self.assertAlmostEqual(cone, 0.0)
        self.assertAlmostEqual(clock, 0.0)

    def test_get_pixel_cone_and_clock_angle_cross_track(self):
        """
        Test the cone and clock angles for a 2-pixel cross-track-only
        array: each pixel is offset a quarter of the full field of view
        from boresight, in opposite cross-track (clock 0/180) directions.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=10.0,
            cross_track_pixels=2,
        )
        cone_0, clock_0 = o.get_pixel_cone_and_clock_angle(0, 0)
        cone_1, clock_1 = o.get_pixel_cone_and_clock_angle(1, 0)
        self.assertAlmostEqual(cone_0, 5.0)
        self.assertAlmostEqual(cone_1, 5.0)
        self.assertAlmostEqual(clock_0, 180.0)
        self.assertAlmostEqual(clock_1, 0.0)

    def test_get_pixel_cone_and_clock_angle_along_track(self):
        """
        Test the cone and clock angles for a 2-pixel along-track-only
        array: each pixel is offset a quarter of the full field of view
        from boresight, in opposite along-track (clock 90/-90) directions.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=10.0,
            along_track_pixels=2,
        )
        cone_0, clock_0 = o.get_pixel_cone_and_clock_angle(0, 0)
        cone_1, clock_1 = o.get_pixel_cone_and_clock_angle(0, 1)
        self.assertAlmostEqual(cone_0, 2.5)
        self.assertAlmostEqual(cone_1, 2.5)
        self.assertAlmostEqual(clock_0, 90.0)
        self.assertAlmostEqual(clock_1, -90.0)

    def test_compute_footprint_center_matches_subpoint_when_unpointed(self):
        """
        Test that with zero roll/pitch, the footprint center coincides
        with Skyfield's own WGS 84 sub-satellite point (same as a plain
        nadir Instrument).
        """
        o = PointedInstrument(
            name="t", cross_track_field_of_view=20.0, along_track_field_of_view=10.0
        )
        center = o.compute_footprint_center(self.orbit_track)
        subpoint = wgs84.subpoint_of(self.orbit_track)
        self.assertAlmostEqual(
            geodesic_distance(
                center.longitude.degrees,
                center.latitude.degrees,
                subpoint.longitude.degrees,
                subpoint.latitude.degrees,
            ),
            0,
            delta=1e-3,
        )

    def test_compute_footprint_center_moves_with_roll(self):
        """
        Test that increasing the magnitude of the roll angle moves the
        footprint center monotonically farther from the sub-satellite
        point, in both directions.
        """
        subpoint = wgs84.subpoint_of(self.orbit_track)

        def distance_for_roll(roll):
            o = PointedInstrument(
                name="t",
                cross_track_field_of_view=1.0,
                along_track_field_of_view=1.0,
                roll_angle=roll,
            )
            center = o.compute_footprint_center(self.orbit_track)
            return geodesic_distance(
                subpoint.longitude.degrees,
                subpoint.latitude.degrees,
                center.longitude.degrees,
                center.latitude.degrees,
            )

        distances = [distance_for_roll(r) for r in (0, 5, 10, 20)]
        self.assertEqual(distances, sorted(distances))
        distances_negative = [distance_for_roll(r) for r in (0, -5, -10, -20)]
        self.assertEqual(distances_negative, sorted(distances_negative))

    def test_compute_footprint_center_velocity_frame(self):
        """
        Test that the velocity frame passes through to projections: in an
        inclined orbit, a pitched footprint center moves with an inertial
        velocity frame, while an unpointed center does not.
        """
        orbit_track = EarthSatellite.from_satrec(
            CircularOrbit(
                mean_altitude=500000,
                true_anomaly=0,
                epoch=self.test_time.utc_datetime(),
                inclination=51.6,
                right_ascension_ascending_node=0.0,
            )
            .to_gp_orbit()
            .elements[0]
            .to_satrec(),
            timescale,
        ).at(self.test_time)

        def center(velocity_frame, pitch):
            o = PointedInstrument(
                name="t",
                cross_track_field_of_view=1.0,
                along_track_field_of_view=1.0,
                pitch_angle=pitch,
                velocity_frame=velocity_frame,
            )
            return o.compute_footprint_center(orbit_track)

        for pitch, moves in [(0, False), (20, True)]:
            earth_fixed = center(VelocityFrame.EARTH_FIXED, pitch)
            inertial = center("inertial", pitch)
            distance = geodesic_distance(
                earth_fixed.longitude.degrees,
                earth_fixed.latitude.degrees,
                inertial.longitude.degrees,
                inertial.latitude.degrees,
            )
            if moves:
                self.assertGreater(distance, 1e3)
            else:
                self.assertAlmostEqual(distance, 0, delta=1e-3)

    def test_is_in_field_of_view_rolled_edges(self):
        """
        Test that a rolled view is rotated rigidly: a 40 deg view rolled by 10
        deg spans scan angles from -10 to 30 deg.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=40.0,
            along_track_field_of_view=10.0,
            roll_angle=10,
            is_rectangular=True,
        )
        for roll, expected in [
            (29.9, True),
            (30.1, False),
            (-9.9, True),
            (-10.1, False),
        ]:
            target = compute_projected_ray_position(self.orbit_track, 0, 0, roll)
            self.assertEqual(
                o.is_in_field_of_view(self.orbit_track, target).tolist(),
                [expected],
                f"roll {roll}",
            )

    def test_is_in_field_of_view(self):
        """
        Test that targets just inside (outside) the edges of rectangular and
        elliptical rolled and pitched views are (are not) in the field of
        view, with targets placed relative to the view center.
        """
        for is_rectangular in (True, False):
            o = PointedInstrument(
                name="t",
                cross_track_field_of_view=40.0,
                along_track_field_of_view=10.0,
                roll_angle=10,
                pitch_angle=-5,
                is_rectangular=is_rectangular,
            )

            def target(cross, along, rectangular=False, angle=0):
                # a ray offset from the view center by the given half widths
                return compute_projected_ray_position(
                    self.orbit_track, 2 * cross, 2 * along, 10, -5, rectangular, angle
                )

            for position, expected in [
                (target(0, 0), True),
                (target(19.9, 0), True),
                (target(20.1, 0), False),
                (target(19.9, 0, angle=180), True),
                (target(20.1, 0, angle=180), False),
                (target(0, 4.9, angle=90), True),
                (target(0, 5.1, angle=90), False),
                (target(0, 4.9, angle=270), True),
                (target(0, 5.1, angle=270), False),
                # near a corner: inside the rectangle, outside the ellipse
                (target(19.5, 4.8, True, 15), is_rectangular),
            ]:
                self.assertEqual(
                    o.is_in_field_of_view(self.orbit_track, position).tolist(),
                    [expected],
                    f"rectangular {is_rectangular}",
                )

    def test_compute_projected_pixel_position_matches_direct_cone_offset(self):
        """
        Test that a pixel's projected position matches an independent
        computation using its cone angle as a direct roll offset (the
        angular displacement convention used elsewhere, e.g. `roll_angle`,
        which is not halved). This is a regression test for a bug where
        `compute_projected_pixel_position` passed the pixel's cone angle
        directly as a field of view, which `compute_projected_ray_position`
        halves internally, landing pixels at roughly half their intended
        offset from boresight.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=20.0,
            cross_track_pixels=2,
        )
        cone, _ = o.get_pixel_cone_and_clock_angle(1, 0)
        pixel_position = o.compute_projected_pixel_position(self.orbit_track, 1, 0)
        # clock = 0 for this pixel, so its offset is purely in the roll direction
        direct_position = compute_projected_ray_position(
            self.orbit_track,
            cross_track_field_of_view=0,
            along_track_field_of_view=0,
            roll_angle=cone,
            pitch_angle=0,
            is_rectangular=False,
            angle=0,
            elevation=0,
        )
        self.assertAlmostEqual(
            geodesic_distance(
                pixel_position.longitude.degrees,
                pixel_position.latitude.degrees,
                direct_position.longitude.degrees,
                direct_position.latitude.degrees,
            ),
            0,
            delta=50.0,
        )

    def test_compute_footprint_pixel_array_shape(self):
        """
        Test that the pixel array contains one point per cross/along
        track pixel, for each orbit track time.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=10.0,
            cross_track_pixels=3,
            along_track_pixels=2,
        )
        times = timescale.utc(2020, 3, 20, 12, 0, [0, 1, 2])  # type: ignore
        orbit_track = self.test_sat.at(times)  # type: ignore
        pixel_arrays = o.compute_footprint_pixel_array(orbit_track)
        self.assertEqual(len(pixel_arrays), 3)
        for pixel_array in pixel_arrays:
            self.assertEqual(len(pixel_array.geoms), 6)

    def test_compute_pixel_footprints_contain_pixel_centers(self):
        """
        Test that the footprints of the pixels, in each view geometry, are
        one per pixel at each time, in the order of the pixel array, each
        containing its pixel's center.
        """
        times = timescale.utc(2020, 3, 20, 12, 0, [0, 1, 2])  # type: ignore
        orbit_track = self.test_sat.at(times)  # type: ignore
        for view_geometry in ViewGeometry:
            o = PointedInstrument(
                name="t",
                cross_track_field_of_view=60.0,
                along_track_field_of_view=6.0,
                roll_angle=5,
                pitch_angle=2,
                yaw_angle=3,
                is_rectangular=True,
                cross_track_pixels=5,
                along_track_pixels=3,
                view_geometry=view_geometry,
            )
            centers = o.compute_footprint_pixel_array(orbit_track)
            footprints = o.compute_pixel_footprints(orbit_track)
            self.assertEqual(len(footprints), 3)
            for step, points in zip(footprints, centers):
                self.assertEqual(len(step), 15)
                for footprint, point in zip(step, points.geoms):
                    self.assertTrue(
                        footprint.contains(Point(point.x, point.y)), view_geometry
                    )

    def test_compute_pixel_footprints_match_sample_size(self):
        """
        Test that the footprint of a beam off nadir spans the pixel's sample
        size along and across track (see `compute_sample_size`), oriented by
        its sample azimuth.
        """
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        orbit = CircularOrbit(altitude=830e3, inclination=98.7, epoch=start)
        track = orbit.to_gp_orbit().get_orbit_track(start)
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=106.752,
            along_track_field_of_view=1.112,
            is_rectangular=True,
            cross_track_pixels=96,
            cross_track_oversampling=0.494545,
            along_track_oversampling=0.494545,
        )
        centers = o.compute_footprint_pixel_array(track)[0].geoms
        footprints = o.compute_pixel_footprints(track, number_points=360)[0]
        for index in (48, 80, 95):
            center = centers[index]
            target = wgs84.latlon(center.y, center.x)
            along, cross = o.compute_sample_size(track, target)
            azimuth = np.radians(o.compute_sample_azimuth(track, target))
            project = Proj(proj="aeqd", lat_0=center.y, lon_0=center.x)
            x, y = project(*np.asarray(footprints[index].exterior.coords)[:, :2].T)
            extent_along = x * np.sin(azimuth) + y * np.cos(azimuth)
            extent_cross = x * np.cos(azimuth) - y * np.sin(azimuth)
            self.assertAlmostEqual(np.ptp(extent_along) / along, 1, delta=0.005)
            self.assertAlmostEqual(np.ptp(extent_cross) / cross, 1, delta=0.005)

    def test_compute_pixel_footprints_overlap_and_gaps(self):
        """
        Test that the footprints of neighboring pixels overlap with positive
        oversampling and are separated by a gap with negative oversampling.
        """
        for oversampling, overlap in ((0.5, True), (-0.2, False)):
            o = PointedInstrument(
                name="t",
                cross_track_field_of_view=20.0,
                along_track_field_of_view=2.0,
                is_rectangular=True,
                cross_track_pixels=10,
                cross_track_oversampling=oversampling,
                along_track_oversampling=oversampling,
            )
            footprints = o.compute_pixel_footprints(self.orbit_track)[0]
            for first, second in zip(footprints[:-1], footprints[1:]):
                self.assertEqual(first.intersects(second), overlap)

    def test_compute_pixel_footprints_shape(self):
        """
        Test that rectangular pixel footprints have the points of each side
        and the area of the rectangle about their elliptical footprints, and
        that other shapes raise a `ValueError`.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=2.0,
            is_rectangular=True,
            cross_track_pixels=10,
        )
        rectangles = o.compute_pixel_footprints(
            self.orbit_track, "rectangular", number_points=5
        )[0]
        ellipses = o.compute_pixel_footprints(self.orbit_track)[0]
        for rectangle, ellipse in zip(rectangles, ellipses):
            self.assertEqual(len(rectangle.exterior.coords), 4 * 5 + 1)
            self.assertAlmostEqual(rectangle.area / ellipse.area, 4 / np.pi, delta=0.03)
        with self.assertRaises(ValueError):
            o.compute_pixel_footprints(self.orbit_track, "square")  # type: ignore

    def test_compute_footprint_pixel_array_scalar_time(self):
        """
        Test that the pixel array of a single-time (scalar) orbit track
        matches that of the same time in a vector of times.
        """
        o = PointedInstrument(
            name="t",
            cross_track_field_of_view=20.0,
            along_track_field_of_view=10.0,
            cross_track_pixels=3,
            along_track_pixels=2,
        )
        times = timescale.utc(2020, 3, 20, 12, 0, [0, 1])  # type: ignore
        pixel_arrays = o.compute_footprint_pixel_array(self.test_sat.at(times[0]))
        self.assertEqual(len(pixel_arrays), 1)
        expected = o.compute_footprint_pixel_array(self.test_sat.at(times))[0]
        self.assertTrue(pixel_arrays[0].equals_exact(expected, 1e-9))

    def test_compute_footprint_cross_track_extent_matches_swath_width(self):
        """
        Test that the cross-track and along-track extents of a computed
        footprint match `field_of_regard_to_swath_width` evaluated at the
        satellite's actual height above the WGS 84 ellipsoid, cross-checking
        the closed-form swath width formula against the WGS 84 ellipsoid
        footprint geometry (same validation as for the nadir Instrument,
        extended to distinct cross/along track fields of view).
        """
        o = PointedInstrument(
            name="t", cross_track_field_of_view=30.0, along_track_field_of_view=10.0
        )
        height = wgs84.geographic_position_of(self.orbit_track).elevation.m
        expected_cross_track = field_of_regard_to_swath_width(
            height, o.cross_track_field_of_view
        )
        expected_along_track = field_of_regard_to_swath_width(
            height, o.along_track_field_of_view
        )
        # angle = [0, 90, 180, 270, 360] degrees, sampling both axes exactly
        footprint = o.compute_footprint(self.orbit_track, number_points=5)
        coords = list(footprint[0].exterior.coords)
        cross_track_extent = geodesic_distance(
            coords[0][0], coords[0][1], coords[2][0], coords[2][1]
        )
        along_track_extent = geodesic_distance(
            coords[1][0], coords[1][1], coords[3][0], coords[3][1]
        )
        self.assertAlmostEqual(cross_track_extent, expected_cross_track, delta=50.0)
        self.assertAlmostEqual(along_track_extent, expected_along_track, delta=50.0)


if __name__ == "__main__":
    unittest.main()


class TestRollAngleProfile(unittest.TestCase):
    """
    Unit tests for a PointedInstrument roll angle that varies around the
    orbit (roll_angle_profile).
    """

    def setUp(self):
        epoch = datetime(2020, 3, 20, 12, tzinfo=timezone.utc)
        self.satellite = EarthSatellite.from_satrec(
            CircularOrbit(
                mean_altitude=700000,
                true_anomaly=0,
                epoch=epoch,
                inclination=98.0,
                right_ascension_ascending_node=0.0,
            )
            .to_gp_orbit()
            .elements[0]
            .to_satrec(),
            timescale,
        )
        period = 2 * np.pi * np.sqrt((6378137.0 + 700000) ** 3 / 3.986004418e14)
        # a quarter orbit apart: arguments of latitude near 0, 90, 180, 270 deg
        self.track = self.satellite.at(
            timescale.from_datetimes(
                [epoch + timedelta(seconds=float(k * period / 4)) for k in range(4)]
            )
        )
        self.base = dict(
            name="radar",
            field_of_regard=90,
            cross_track_field_of_view=10,
            along_track_field_of_view=1,
            roll_angle=-30,
            is_rectangular=True,
        )

    def test_default_uses_roll_angle(self):
        """
        Test that, without a profile, the roll angle is constant.
        """
        instrument = PointedInstrument(**self.base)
        self.assertEqual(instrument.get_roll_angle(self.track), -30)

    def test_profile_sorted_and_interpolated_periodically(self):
        """
        Test that the profile is sorted by argument of latitude and
        interpolated linearly, wrapping around 360 degrees.
        """
        instrument = PointedInstrument(
            **self.base, roll_angle_profile=[(270, -32), (90, -28)]
        )
        self.assertEqual(instrument.roll_angle_profile, [(90, -28), (270, -32)])
        roll = instrument.get_roll_angle(self.track)
        # 0 and 180 deg are midway between the profile points (wrapping at 360)
        np.testing.assert_allclose(roll, [-30, -28, -30, -32], atol=0.05)

    def test_profile_validation(self):
        """
        Test that arguments of latitude outside [0, 360) and roll angles
        outside [-180, 180] are rejected.
        """
        for profile in ([(360, -30)], [(-1, -30)], [(10, 181)], []):
            with self.assertRaises(ValidationError):
                PointedInstrument(**self.base, roll_angle_profile=profile)

    def test_constant_profile_matches_fixed_roll(self):
        """
        Test that a constant profile gives the same footprints and fields
        of view as the fixed roll angle.
        """
        fixed = PointedInstrument(**self.base)
        steered = PointedInstrument(**self.base, roll_angle_profile=[(0, -30)])
        for a, b in zip(
            fixed.compute_footprint(self.track), steered.compute_footprint(self.track)
        ):
            self.assertTrue(a.equals(b))
        target = fixed.compute_footprint_center(self.track[1])
        self.assertTrue(steered.is_in_field_of_view(self.track[1], target)[0])

    def test_profile_moves_view(self):
        """
        Test that the view center follows the profile: rolling 5 degrees
        farther to the right in the northern part of the orbit moves the
        footprint center farther from the ground track there only.
        """
        fixed = PointedInstrument(**self.base)
        steered = PointedInstrument(
            **self.base,
            roll_angle_profile=[(0, -30), (90, -35), (180, -30), (270, -30)],
        )
        sub = wgs84.subpoint_of(self.track)
        distance = {}
        for name, instrument in [("fixed", fixed), ("steered", steered)]:
            center = instrument.compute_footprint_center(self.track)
            distance[name] = [
                geodesic_distance(
                    sub.longitude.degrees[k],
                    sub.latitude.degrees[k],
                    center.longitude.degrees[k],
                    center.latitude.degrees[k],
                )
                for k in range(4)
            ]
        self.assertGreater(distance["steered"][1], distance["fixed"][1] + 50e3)
        for k in (0, 2, 3):
            self.assertAlmostEqual(
                distance["steered"][k], distance["fixed"][k], delta=1e3
            )


class TestTiltedScanViewGeometry(unittest.TestCase):
    """
    Unit tests for a pitched PointedInstrument in scan geometry: the pitch
    angle tilts the scan plane, as for a scanner that tilts fore or aft
    (such as PACE OCI).
    """

    def setUp(self):
        epoch = datetime(2026, 10, 4, tzinfo=timezone.utc)
        satellite = EarthSatellite.from_satrec(
            CircularOrbit(mean_altitude=676e3, inclination=98.1, epoch=epoch)
            .to_gp_orbit()
            .elements[0]
            .to_satrec(),
            timescale,
        )
        self.track = satellite.at(timescale.from_datetime(epoch))
        # an OCI-like scanner tilted 20 deg forward
        self.base = dict(
            name="tilted scanner",
            field_of_regard=120,
            cross_track_field_of_view=112.9,
            along_track_field_of_view=0.1,
            pitch_angle=20,
            is_rectangular=True,
            cross_track_pixels=11,
        )

    def test_scan_line_matches_tilted_frame(self):
        """
        Test that the pixels of a tilted scan lie on the same line as those
        of a frame view pitched by the same angle (the plane containing the
        cross-track axis and the tilted boresight), rather than on a cone of
        constant along-track angle, which would be up to hundreds of
        kilometers farther forward at the swath edges.
        """
        scan = PointedInstrument(**self.base, view_geometry="scan")
        for index in range(11):
            pixel = scan.compute_projected_pixel_position(self.track, index, 0)
            # pylint: disable-next=protected-access
            cross_offset, _ = scan._get_pixel_offsets(index, 0)
            plane = compute_projected_ray_position(
                self.track,
                2 * abs(cross_offset),
                2 * abs(cross_offset),
                0,
                20,
                False,
                0 if cross_offset >= 0 else 180,
            )
            self.assertLess(
                geodesic_distance(
                    pixel.longitude.degrees,
                    pixel.latitude.degrees,
                    plane.longitude.degrees,
                    plane.latitude.degrees,
                ),
                1,
            )

    def test_field_of_view_follows_tilted_scan_plane(self):
        """
        Test that targets on the tilted scan line are in the field of view
        at all scan angles, and that targets displaced along track by more
        than half the along-track field of view are not.
        """
        scan = PointedInstrument(**self.base, view_geometry="scan")
        for roll in (-55, -30, 0, 30, 55):
            for pitch, inside in [(0, True), (0.04, True), (0.06, False)]:
                ray = compute_projected_ray_position(
                    self.track, 0, 0, roll, pitch, tilt_angle=20
                )
                target = wgs84.latlon(ray.latitude.degrees, ray.longitude.degrees)
                self.assertEqual(
                    bool(scan.is_in_field_of_view(self.track, target)[0]), inside
                )


class TestPitchAngleProfile(unittest.TestCase):
    """
    Unit tests for a PointedInstrument pitch angle that varies around the
    orbit (pitch_angle_profile).
    """

    def setUp(self):
        epoch = datetime(2020, 3, 20, 12, tzinfo=timezone.utc)
        self.satellite = EarthSatellite.from_satrec(
            CircularOrbit(
                mean_altitude=700000,
                true_anomaly=0,
                epoch=epoch,
                inclination=98.0,
                right_ascension_ascending_node=0.0,
            )
            .to_gp_orbit()
            .elements[0]
            .to_satrec(),
            timescale,
        )
        period = 2 * np.pi * np.sqrt((6378137.0 + 700000) ** 3 / 3.986004418e14)
        # a quarter orbit apart: arguments of latitude near 0, 90, 180, 270 deg
        self.track = self.satellite.at(
            timescale.from_datetimes(
                [epoch + timedelta(seconds=float(k * period / 4)) for k in range(4)]
            )
        )
        self.base = dict(
            name="imager",
            field_of_regard=120,
            cross_track_field_of_view=100,
            along_track_field_of_view=1,
            pitch_angle=20,
            is_rectangular=True,
        )

    def test_default_uses_pitch_angle(self):
        """
        Test that, without a profile, the pitch angle is constant.
        """
        instrument = PointedInstrument(**self.base)
        self.assertEqual(instrument.get_pitch_angle(self.track), 20)
        self.assertEqual(instrument.get_pitch_angle(), 20)

    def test_profile_sorted_and_interpolated_periodically(self):
        """
        Test that the profile is sorted by argument of latitude and
        interpolated linearly, wrapping around 360 degrees.
        """
        instrument = PointedInstrument(
            **self.base, pitch_angle_profile=[(270, -20), (90, 20)]
        )
        self.assertEqual(instrument.pitch_angle_profile, [(90, 20), (270, -20)])
        pitch = instrument.get_pitch_angle(self.track)
        # 0 and 180 deg are midway between the profile points (wrapping at 360)
        np.testing.assert_allclose(pitch, [0, 20, 0, -20], atol=0.2)
        # the roll angle is unaffected
        self.assertEqual(instrument.get_roll_angle(self.track), 0)

    def test_profile_validation(self):
        """
        Test that arguments of latitude outside [0, 360) and pitch angles
        outside [-180, 180] are rejected.
        """
        for profile in ([(360, 20)], [(-1, 20)], [(10, -181)], []):
            with self.assertRaises(ValidationError) as context:
                PointedInstrument(**self.base, pitch_angle_profile=profile)
            if profile == [(10, -181)]:
                self.assertIn("Pitch angles", str(context.exception))

    def test_constant_profile_matches_fixed_pitch(self):
        """
        Test that a constant profile gives the same footprints, footprint
        centers, pixel positions, and fields of view as the fixed pitch angle,
        in both view geometries.
        """
        for view_geometry in ("frame", "scan"):
            fixed = PointedInstrument(**self.base, view_geometry=view_geometry)
            steered = PointedInstrument(
                **{**self.base, "pitch_angle": 0},
                view_geometry=view_geometry,
                pitch_angle_profile=[(0, 20)],
            )
            for a, b in zip(
                fixed.compute_footprint(self.track),
                steered.compute_footprint(self.track),
            ):
                self.assertTrue(a.equals(b))
            target = fixed.compute_footprint_center(self.track[1])
            self.assertAlmostEqual(
                steered.compute_footprint_center(self.track[1]).latitude.degrees,
                target.latitude.degrees,
            )
            self.assertTrue(steered.is_in_field_of_view(self.track[1], target)[0])
            pixel = fixed.compute_projected_pixel_position(self.track, 0, 0)
            np.testing.assert_allclose(
                steered.compute_projected_pixel_position(
                    self.track, 0, 0
                ).latitude.degrees,
                pixel.latitude.degrees,
            )

    def test_profile_moves_view(self):
        """
        Test that the view center follows the profile: pitching forward in
        the northern part of the orbit and aft in the southern part moves the
        footprint center ahead of the satellite in the north and behind it in
        the south, by about 700 km * tan(20 deg) = 255 km.
        """
        instrument = PointedInstrument(
            **{**self.base, "pitch_angle": 0},
            pitch_angle_profile=[(0, 0), (90, 20), (180, 0), (270, -20)],
        )
        sub = wgs84.subpoint_of(self.track)
        center = instrument.compute_footprint_center(self.track)
        offsets = [
            geodesic_distance(
                sub.longitude.degrees[k],
                sub.latitude.degrees[k],
                center.longitude.degrees[k],
                center.latitude.degrees[k],
            )
            for k in range(4)
        ]
        np.testing.assert_allclose(offsets, [0, 255e3, 0, 255e3], atol=15e3)
        # the center is near the subsatellite point 36 s (255 km) later in
        # the north (forward) and 36 s earlier in the south (aft)
        times = self.track.t.utc_datetime()
        for k, sign in [(1, 1), (3, -1)]:
            ahead, behind = (
                wgs84.subpoint_of(
                    self.satellite.at(
                        timescale.from_datetime(
                            times[k] + timedelta(seconds=float(direction * 36))
                        )
                    )
                )
                for direction in (sign, -sign)
            )
            to_ahead, to_behind = (
                geodesic_distance(
                    position.longitude.degrees,
                    position.latitude.degrees,
                    center.longitude.degrees[k],
                    center.latitude.degrees[k],
                )
                for position in (ahead, behind)
            )
            self.assertLess(to_ahead, 20e3)
            self.assertGreater(to_behind, 400e3)


class TestScanViewGeometry(unittest.TestCase):
    """
    Unit tests for PointedInstrument views defined in scan (angular)
    geometry, as for cross-track scanners.
    """

    def setUp(self):
        epoch = datetime(2026, 10, 1, tzinfo=timezone.utc)
        satellite = EarthSatellite.from_satrec(
            CircularOrbit(mean_altitude=834e3, inclination=98.7, epoch=epoch)
            .to_gp_orbit()
            .elements[0]
            .to_satrec(),
            timescale,
        )
        self.track = satellite.at(timescale.from_datetime(epoch))
        # a VIIRS-like scanner: 112.1 deg across track, 0.814 deg along track
        self.base = dict(
            name="scanner",
            field_of_regard=115,
            cross_track_field_of_view=112.1,
            along_track_field_of_view=0.814,
            is_rectangular=True,
        )

    def along_track_extent(self, instrument, cross_angle):
        """
        Distance (km) between the footprint's fore and aft edges at a
        cross-track angle (degrees): between the polygon vertices nearest
        that cross-track angle ahead of and behind the cross-track plane.
        """
        footprint = instrument.compute_footprint(self.track, number_points=200)[0]
        best = {}
        for lon, lat in np.array(footprint.exterior.coords)[:, :2]:
            roll, pitch = compute_view_angles(self.track, wgs84.latlon(lat, lon))
            side = pitch > 0
            if side not in best or abs(roll - cross_angle) < best[side][0]:
                best[side] = (abs(roll - cross_angle), lon, lat)
        (_, lon_0, lat_0), (_, lon_1, lat_1) = best[True], best[False]
        return geodesic_distance(lon_0, lat_0, lon_1, lat_1) / 1e3

    def test_default_frame_geometry(self):
        """
        Test that views are defined in frame geometry by default.
        """
        self.assertEqual(
            PointedInstrument(**self.base).view_geometry, ViewGeometry.FRAME
        )

    def test_scan_footprint_widens_away_from_nadir(self):
        """
        Test that, in scan geometry, the footprint's along-track extent is
        that of the rays at the edges of the along-track field of view: at
        nadir, about 11.8 km in both geometries; 50 deg across track, wider
        in scan geometry (where the along-track angular extent is constant)
        than in frame geometry (where it narrows with the cosine of the
        cross-track angle) by about 1 / cos(50 deg).
        """
        scan = PointedInstrument(**self.base, view_geometry=ViewGeometry.SCAN)
        frame = PointedInstrument(**self.base)
        half = self.base["along_track_field_of_view"] / 2
        fore = compute_projected_ray_position(self.track, 0, 0, 50, half)
        aft = compute_projected_ray_position(self.track, 0, 0, 50, -half)
        expected = (
            geodesic_distance(
                fore.longitude.degrees,
                fore.latitude.degrees,
                aft.longitude.degrees,
                aft.latitude.degrees,
            )
            / 1e3
        )
        self.assertAlmostEqual(self.along_track_extent(scan, 0), 11.8, delta=0.5)
        self.assertAlmostEqual(self.along_track_extent(frame, 0), 11.8, delta=0.5)
        self.assertAlmostEqual(self.along_track_extent(scan, 50), expected, delta=0.5)
        self.assertAlmostEqual(
            self.along_track_extent(scan, 50) / self.along_track_extent(frame, 50),
            1 / np.cos(np.radians(50)),
            delta=0.1,
        )

    def test_scan_field_of_view_bounds(self):
        """
        Test that, in scan geometry, a target just inside the angular
        bounds at the swath edge is in the field of view, and one just
        outside is not (in frame geometry, the along-track bound narrows
        there, so the inside target is outside).
        """
        scan = PointedInstrument(**self.base, view_geometry=ViewGeometry.SCAN)
        frame = PointedInstrument(**self.base)
        for pitch, inside in [(0.39, True), (0.42, False)]:
            ray = compute_projected_ray_position(self.track, 0, 0, 55, pitch)
            target = wgs84.latlon(ray.latitude.degrees, ray.longitude.degrees)
            self.assertEqual(scan.is_in_field_of_view(self.track, target)[0], inside)
            self.assertFalse(frame.is_in_field_of_view(self.track, target)[0])

    def test_scan_pixel_positions(self):
        """
        Test that, in scan geometry, pixel centers are evenly spaced in
        cross-track angle (the rays at the pixels' angular offsets).
        """
        scan = PointedInstrument(
            **{**self.base, "cross_track_field_of_view": 100},
            cross_track_pixels=5,
            view_geometry=ViewGeometry.SCAN,
        )
        for index, angle in enumerate([-40, -20, 0, 20, 40]):
            pixel = scan.compute_projected_pixel_position(self.track, index, 0)
            ray = compute_projected_ray_position(self.track, 0, 0, angle, 0)
            self.assertAlmostEqual(
                pixel.latitude.degrees, ray.latitude.degrees, places=8
            )
            self.assertAlmostEqual(
                pixel.longitude.degrees, ray.longitude.degrees, places=8
            )


class TestScanAlongFirst(unittest.TestCase):
    """
    Unit tests for views in angles with the along-track angle first
    (`ViewGeometry.SCAN_ALONG_FIRST`), as of the fixed grids of geostationary
    imagers, against the geostationary projection of PROJ.
    """

    def setUp(self):
        self.epoch = datetime(2026, 11, 8, 12, tzinfo=timezone.utc)
        orbit = GeosynchronousOrbit(longitude=140.7, epoch=self.epoch, inclination=0)
        self.satellite = Satellite(name="geo", orbit=orbit)
        self.track = orbit.to_gp_orbit().get_orbit_track(self.epoch)
        # the projection seen from the satellite's position
        subpoint = wgs84.subpoint_of(self.track)
        self.height = float(wgs84.height_of(self.track).m)
        self.longitude = float(subpoint.longitude.degrees)
        # a coarse grid of 11 by 11 pixels of 1 deg, within the Earth's disk (whose
        # edge is about 8.7 deg from nadir) to its corners
        self.pixels, self.angle = 11, 1.0

    def grid(self, view_geometry: ViewGeometry):
        """Gets the grid as a pointed instrument bound to the satellite."""
        field_of_view = self.pixels * self.angle
        instrument = PointedInstrument(
            name="grid",
            field_of_regard=20,
            cross_track_field_of_view=field_of_view,
            along_track_field_of_view=field_of_view,
            cross_track_pixels=self.pixels,
            along_track_pixels=self.pixels,
            is_rectangular=True,
            view_geometry=view_geometry,
            velocity_frame=VelocityFrame.INERTIAL,
        )
        return self.satellite.model_copy(
            update={"instruments": [instrument]}
        ).get_instrument(0)

    def distance(self, instrument, sweep: str, row: int, column: int) -> float:
        """
        Gets the distance (km) between a pixel (rows from the north, columns from
        the west) and the point of its scan angles in the geostationary
        projection with a sweep axis.
        """
        geos = Proj(
            proj="geos", h=self.height, lon_0=self.longitude, sweep=sweep, ellps="WGS84"
        )
        center = (self.pixels - 1) / 2
        x = np.radians((column - center) * self.angle) * self.height
        y = np.radians((center - row) * self.angle) * self.height
        longitude, latitude = geos(x, y, inverse=True)
        # TAT-C numbers pixels from the right of the motion (east): from the south,
        # and from the east
        pixel = instrument.compute_projected_pixel_position(
            self.track, self.pixels - 1 - row, self.pixels - 1 - column
        )
        return (
            geodesic_distance(
                pixel.longitude.degrees, pixel.latitude.degrees, longitude, latitude
            )
            / 1e3
        )

    def test_fixed_grids(self):
        """
        Test that pixels in scan geometry lie at the points of a grid that sweeps
        about the x axis (as GOES-R's), and along track first at those of a grid
        that sweeps about the y axis (as CGMS's), within about a kilometer, whereas
        4 deg from nadir in both directions the two orders differ by about 9 km.
        """
        scan = self.grid(ViewGeometry.SCAN)
        along_first = self.grid(ViewGeometry.SCAN_ALONG_FIRST)
        for row, column in [(5, 5), (0, 5), (5, 10), (1, 1), (9, 2)]:
            self.assertLess(self.distance(scan, "x", row, column), 1.0)
            self.assertLess(self.distance(along_first, "y", row, column), 1.0)
        self.assertGreater(self.distance(scan, "y", 1, 1), 5)
        self.assertGreater(self.distance(along_first, "x", 1, 1), 5)

    def test_scan_line(self):
        """
        Test that the two orders give the same pixels on the scan line (where the
        along-track angle is zero).
        """
        scan = self.grid(ViewGeometry.SCAN)
        along_first = self.grid(ViewGeometry.SCAN_ALONG_FIRST)
        for index in (0, 3, 10):
            a = scan.compute_projected_pixel_position(self.track, index, 5)
            b = along_first.compute_projected_pixel_position(self.track, index, 5)
            self.assertAlmostEqual(a.latitude.degrees, b.latitude.degrees, places=8)
            self.assertAlmostEqual(a.longitude.degrees, b.longitude.degrees, places=8)

    def test_field_of_view(self):
        """
        Test that a pixel at a corner of the grid is in the field of view along
        track first, and that one beyond its edge is not.
        """
        along_first = self.grid(ViewGeometry.SCAN_ALONG_FIRST)
        corner = along_first.compute_projected_pixel_position(self.track, 1, 1)
        beyond = along_first.compute_projected_pixel_position(self.track, -1, 1)
        for pixel, inside in [(corner, True), (beyond, False)]:
            target = wgs84.latlon(pixel.latitude.degrees, pixel.longitude.degrees)
            self.assertEqual(
                along_first.is_in_field_of_view(self.track, target)[0], inside
            )

    def test_sample_spacing_follows_order(self):
        """
        Test that, off the scan line and off nadir across track, the spacing that
        each order predicts is that of its projected pixels (half the distance
        between a pixel's neighbors), along and across track, on a grid as fine as
        a geostationary imager's (whose steps are nearly linear on the ground).
        """
        pixels, angle = 5500, np.degrees(55.888e-6)
        for geometry in (ViewGeometry.SCAN, ViewGeometry.SCAN_ALONG_FIRST):
            instrument = PointedInstrument(
                name="grid",
                field_of_regard=20,
                cross_track_field_of_view=pixels * angle,
                along_track_field_of_view=pixels * angle,
                cross_track_pixels=pixels,
                along_track_pixels=pixels,
                is_rectangular=True,
                view_geometry=geometry,
                velocity_frame=VelocityFrame.INERTIAL,
            )
            grid = self.satellite.model_copy(
                update={"instruments": [instrument]}
            ).get_instrument(0)

            def step(a, b):
                p, q = (
                    grid.compute_projected_pixel_position(self.track, *x)
                    for x in (a, b)
                )
                return (
                    geodesic_distance(
                        p.longitude.degrees,
                        p.latitude.degrees,
                        q.longitude.degrees,
                        q.latitude.degrees,
                    )
                    / 2
                )

            for i, j in [(1500, 1500), (2750, 1200), (1200, 2750)]:
                center = grid.compute_projected_pixel_position(self.track, i, j)
                target = wgs84.latlon(center.latitude.degrees, center.longitude.degrees)
                along, cross = grid.compute_sample_spacing(self.track, target)
                self.assertAlmostEqual(
                    float(along) / step((i, j - 1), (i, j + 1)), 1, delta=2e-4
                )
                self.assertAlmostEqual(
                    float(cross) / step((i - 1, j), (i + 1, j)), 1, delta=2e-4
                )

    def test_view_angles_along_first_from_tilt(self):
        """
        Test that the along-track angle along track first is measured from the
        tilt, as in the other order.
        """
        target = wgs84.subpoint_of(self.track)
        _, untilted = compute_view_angles(
            self.track, target, VelocityFrame.INERTIAL, along_first=True
        )
        _, tilted = compute_view_angles(
            self.track, target, VelocityFrame.INERTIAL, tilt_angle=5, along_first=True
        )
        self.assertAlmostEqual(float(tilted), float(untilted) - 5, places=9)

    def test_footprint_contains_pixels(self):
        """
        Test that the footprint along track first contains the grid's corner
        pixels.
        """
        along_first = self.grid(ViewGeometry.SCAN_ALONG_FIRST)
        footprint = along_first.compute_footprint(self.track)
        footprint = footprint[0] if isinstance(footprint, list) else footprint
        for i, j in [(0, 0), (0, 10), (10, 0), (10, 10)]:
            pixel = along_first.compute_projected_pixel_position(self.track, i, j)
            self.assertTrue(
                footprint.contains(
                    Point(pixel.longitude.degrees, pixel.latitude.degrees)
                )
            )


class TestRadarResolution(unittest.TestCase):
    """
    Unit tests for the resolutions of a radar's samples (`range_resolution` and
    `azimuth_resolution`), which replace the sizes of a pixel's angles, and for the
    incidence angle at a target.
    """

    def setUp(self):
        epoch = datetime(2026, 10, 1, tzinfo=timezone.utc)
        orbit = CircularOrbit(altitude=693e3, inclination=98.18, epoch=epoch)
        self.track = orbit.to_gp_orbit().get_orbit_track(epoch)
        self.base = dict(
            name="sar",
            field_of_regard=90,
            cross_track_field_of_view=5,
            along_track_field_of_view=1,
            roll_angle=-34,
            is_rectangular=True,
        )
        ray = compute_projected_ray_position(self.track, 0, 0, -34, 0)
        self.target = wgs84.latlon(ray.latitude.degrees, ray.longitude.degrees)

    def test_incidence_angle(self):
        """
        Test that the incidence angle is about zero at nadir, and that, off nadir,
        it is that of the look angle on a sphere (within the ellipsoid's
        difference).
        """
        nadir = wgs84.subpoint_of(self.track)
        self.assertAlmostEqual(
            float(compute_incidence_angle(self.track, nadir)), 0, delta=0.01
        )
        radius = 6371e3
        height = float(wgs84.height_of(self.track).m)
        expected = np.degrees(
            np.arcsin((radius + height) / radius * np.sin(np.radians(34)))
        )
        self.assertAlmostEqual(
            float(compute_incidence_angle(self.track, self.target)),
            expected,
            delta=0.3,
        )

    def test_slant_range_resolution(self):
        """
        Test that a slant range resolution is divided by the sine of the incidence
        angle across track, and that the azimuth resolution is the size along track.
        """
        instrument = PointedInstrument(
            **self.base, range_resolution=12.6, azimuth_resolution=22.5
        )
        along, cross = instrument.compute_sample_size(self.track, self.target)
        incidence = np.radians(compute_incidence_angle(self.track, self.target))
        self.assertAlmostEqual(float(along), 22.5)
        self.assertAlmostEqual(float(cross), 12.6 / float(np.sin(incidence)), places=6)

    def test_ground_range_resolution(self):
        """
        Test that a ground range resolution is the size across track wherever the
        target is.
        """
        instrument = PointedInstrument(
            **self.base,
            range_resolution=2000,
            range_resolution_frame="ground",
            azimuth_resolution=2000,
        )
        along, cross = instrument.compute_sample_size(self.track, self.target)
        self.assertEqual((float(along), float(cross)), (2000.0, 2000.0))

    def test_resolutions_spacing_and_visibility(self):
        """
        Test that the spacing of a radar's samples is not modeled (`NaN` in the
        directions of its resolutions), that a target whose pixel's rays miss the
        Earth has no size, and that a slant range resolution at nadir is infinite,
        without a warning.
        """
        instrument = PointedInstrument(
            **self.base, range_resolution=12.6, azimuth_resolution=22.5
        )
        along, cross = instrument.compute_sample_spacing(self.track, self.target)
        self.assertTrue(np.isnan(along) and np.isnan(cross))
        # near the limb (about 64.4 deg from nadir), where half the pixel's 5 deg
        # across track misses the Earth
        ray = compute_projected_ray_position(self.track, 0, 0, -63.5, 0)
        near_limb = wgs84.latlon(ray.latitude.degrees, ray.longitude.degrees)
        _, cross = instrument.compute_sample_size(self.track, near_limb)
        self.assertTrue(np.isnan(cross))
        subpoint = wgs84.subpoint_of(self.track)
        nadir = wgs84.latlon(subpoint.latitude.degrees, subpoint.longitude.degrees)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            _, cross = PointedInstrument(
                **{**self.base, "roll_angle": 0}, range_resolution=12.6
            ).compute_sample_size(self.track, nadir)
        self.assertGreater(float(cross), 1e6)

    def test_without_resolutions(self):
        """
        Test that, without resolutions, the sizes are those of the pixel's angles,
        and that a resolution replaces only its own direction.
        """
        instrument = PointedInstrument(**self.base)
        with_azimuth = PointedInstrument(**self.base, azimuth_resolution=10)
        along, cross = instrument.compute_sample_size(self.track, self.target)
        along_r, cross_r = with_azimuth.compute_sample_size(self.track, self.target)
        self.assertGreater(float(along), 1000)
        self.assertEqual(float(along_r), 10)
        self.assertAlmostEqual(float(cross_r), float(cross))


class TestInstrumentYaw(unittest.TestCase):
    """
    Unit tests for the yaw angle of a PointedInstrument: a rotation of its view
    about the body's nadir axis, before its tilt, roll, and pitch, as the yaw
    of a body rotates the instruments it carries.
    """

    def setUp(self):
        epoch = datetime(2026, 10, 4, tzinfo=timezone.utc)
        satellite = EarthSatellite.from_satrec(
            CircularOrbit(mean_altitude=824e3, inclination=98.7, epoch=epoch)
            .to_gp_orbit()
            .elements[0]
            .to_satrec(),
            timescale,
        )
        self.track = satellite.at(
            timescale.from_datetimes(
                [epoch + timedelta(minutes=m) for m in (0, 20, 40, 60)]
            )
        )
        self.base = dict(
            name="scanner",
            field_of_regard=110,
            cross_track_field_of_view=100,
            along_track_field_of_view=2,
            roll_angle=-0.4,
            is_rectangular=True,
            cross_track_pixels=5,
            along_track_pixels=3,
            velocity_frame=VelocityFrame.INERTIAL,
        )

    def _assert_same_positions(self, first, second, tolerance=1e-3):
        """Asserts that positions lie within a distance (meters) of each other."""
        self.assertLess(
            np.max(
                geodesic_distance(
                    np.atleast_1d(first.longitude.degrees),
                    np.atleast_1d(first.latitude.degrees),
                    np.atleast_1d(second.longitude.degrees),
                    np.atleast_1d(second.latitude.degrees),
                )
            ),
            tolerance,
        )

    def _pair(self, yaw, **fields):
        """
        Gets an instrument yawed on an unrotated body, and the same instrument
        without a yaw on a body yawed by the same angle.
        """
        mounted = PointedInstrument(**{**self.base, **fields}, yaw_angle=yaw)
        carried = PointedInstrument(**{**self.base, **fields})
        return (
            mounted.bind_attitude(Attitude(velocity_frame=VelocityFrame.INERTIAL)),
            carried.bind_attitude(
                Attitude(velocity_frame=VelocityFrame.INERTIAL, yaw_angle=yaw)
            ),
        )

    def test_default_is_unrotated(self):
        """
        Test that the yaw angle defaults to zero, and that an explicit zero
        gives the same footprint as the default.
        """
        default = PointedInstrument(**self.base)
        self.assertEqual(default.yaw_angle, 0)
        zero = PointedInstrument(**self.base, yaw_angle=0)
        self.assertTrue(
            default.compute_footprint(self.track)[0].equals_exact(
                zero.compute_footprint(self.track)[0], 0
            )
        )

    def test_yaw_bounds(self):
        """
        Test that a yaw angle beyond 180 degrees is rejected.
        """
        with self.assertRaises(ValidationError):
            PointedInstrument(**self.base, yaw_angle=180.5)

    def test_serialization(self):
        """
        Test that the yaw angle survives serialization.
        """
        instrument = PointedInstrument(**self.base, yaw_angle=0.9343)
        copied = PointedInstrument.model_validate_json(instrument.model_dump_json())
        self.assertEqual(copied.yaw_angle, 0.9343)

    def test_frame_matches_body_yaw(self):
        """
        Test that, in frame geometry, an instrument's yaw gives the pixels,
        footprints, swept footprints, field of view, and sample sizes of a body
        yawed by the same angle.
        """
        for yaw in (0.3, -1.3, 25):
            mounted, carried = self._pair(yaw)
            for i in range(5):
                for j in range(3):
                    self._assert_same_positions(
                        mounted.compute_projected_pixel_position(self.track, i, j),
                        carried.compute_projected_pixel_position(self.track, i, j),
                    )
            self._assert_same_positions(
                mounted.compute_footprint_center(self.track),
                carried.compute_footprint_center(self.track),
            )
            for a, b in zip(
                mounted.compute_footprint(self.track),
                carried.compute_footprint(self.track),
            ):
                self.assertLess(a.symmetric_difference(b).area / a.area, 1e-9)
            for a, b in zip(
                mounted.compute_swept_footprints(self.track, [2, 2]),
                carried.compute_swept_footprints(self.track, [2, 2]),
            ):
                self.assertLess(a.symmetric_difference(b).area / a.area, 1e-9)
            pixel = carried.compute_projected_pixel_position(self.track, 4, 0)
            target = wgs84.latlon(pixel.latitude.degrees, pixel.longitude.degrees)
            np.testing.assert_array_equal(
                mounted.is_in_field_of_view(self.track, target),
                carried.is_in_field_of_view(self.track, target),
            )
            np.testing.assert_allclose(
                mounted.compute_sample_size(self.track, target),
                carried.compute_sample_size(self.track, target),
                rtol=1e-9,
            )

    def test_scan_matches_body_yaw(self):
        """
        Test that, in scan geometry, an instrument's yaw comes before the tilt
        of its scan plane, as a body's yaw does.
        """
        mounted, carried = self._pair(
            0.9341, view_geometry=ViewGeometry.SCAN, pitch_angle=-0.1362
        )
        for i in range(5):
            self._assert_same_positions(
                mounted.compute_projected_pixel_position(self.track, i, 1),
                carried.compute_projected_pixel_position(self.track, i, 1),
            )
        for a, b in zip(
            mounted.compute_footprint(self.track), carried.compute_footprint(self.track)
        ):
            self.assertLess(a.symmetric_difference(b).area / a.area, 1e-9)
        pixel = carried.compute_projected_pixel_position(self.track, 0, 0)
        target = wgs84.latlon(pixel.latitude.degrees, pixel.longitude.degrees)
        np.testing.assert_array_equal(
            mounted.is_in_field_of_view(self.track, target),
            carried.is_in_field_of_view(self.track, target),
        )

    def test_yaw_composes_with_body(self):
        """
        Test that an instrument's yaw adds to a body's yaw about the same nadir
        axis.
        """
        mounted = PointedInstrument(**self.base, yaw_angle=0.4).bind_attitude(
            Attitude(velocity_frame=VelocityFrame.INERTIAL, yaw_angle=0.6)
        )
        carried = PointedInstrument(**self.base).bind_attitude(
            Attitude(velocity_frame=VelocityFrame.INERTIAL, yaw_angle=1.0)
        )
        for i in (0, 4):
            self._assert_same_positions(
                mounted.compute_projected_pixel_position(self.track, i, 0),
                carried.compute_projected_pixel_position(self.track, i, 0),
            )

    def test_yaw_180_swaps_sides(self):
        """
        Test that a yaw of 180 degrees swaps the left and right, and the fore
        and aft, of an unrolled view.
        """
        fields = {**self.base, "roll_angle": 0}
        yawed = PointedInstrument(**fields, yaw_angle=180)
        plain = PointedInstrument(**fields)
        for i in range(5):
            for j in range(3):
                self._assert_same_positions(
                    yawed.compute_projected_pixel_position(self.track, i, j),
                    plain.compute_projected_pixel_position(self.track, 4 - i, 2 - j),
                )

    def test_yaw_before_roll(self):
        """
        Test that the yaw turns the view about the nadir axis before the roll,
        so that a view rolled to the left and yawed by 90 degrees looks aft.
        """
        yawed = PointedInstrument(**{**self.base, "roll_angle": 30}, yaw_angle=90)
        aft = compute_projected_ray_position(
            self.track, 0, 0, 0, -30, velocity_frame=VelocityFrame.INERTIAL
        )
        self._assert_same_positions(yawed.compute_footprint_center(self.track), aft)
