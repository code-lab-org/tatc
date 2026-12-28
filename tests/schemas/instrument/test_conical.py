"""
Unit tests for the ConicalInstrument schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timezone

import numpy as np
from pydantic import ConfigDict, ValidationError
from shapely.geometry import Point as ShapelyPoint
from skyfield.api import EarthSatellite, wgs84

from tatc.constants import timescale
from tatc.schemas import CircularOrbit, ConicalInstrument, Satellite
from tatc.utils import (
    compute_cone_and_azimuth,
    compute_projected_ray_position,
    field_of_regard_to_swath_width,
)


class TestConicalInstrument(unittest.TestCase):
    """
    Unit tests for the ConicalInstrument schema.
    """

    def setUp(self):
        noon_utc = datetime(2020, 3, 20, 12, tzinfo=timezone.utc)
        self.orbit = CircularOrbit(
            mean_altitude=700000,
            true_anomaly=0,
            epoch=noon_utc,
            inclination=51.6,
            right_ascension_ascending_node=0.0,
        )
        self.satellite = EarthSatellite.from_satrec(
            self.orbit.to_gp_orbit().elements[0].to_satrec(), timescale
        )
        self.orbit_track = self.satellite.at(timescale.from_datetime(noon_utc))

    def ray(self, cone_angle, azimuth, seconds=0):
        """Ground position of a ray at a cone angle and scan azimuth, seconds after the test time."""
        c, a = np.radians(cone_angle), np.radians(azimuth)
        roll = np.degrees(np.arctan2(np.sin(c) * np.sin(a), np.cos(c)))
        pitch = np.degrees(np.arcsin(np.sin(c) * np.cos(a)))
        orbit_track = self.satellite.at(timescale.utc(2020, 3, 20, 12, 0, seconds))
        return compute_projected_ray_position(orbit_track, 0, 0, roll, pitch)

    def test_invalid_cone_angle(self):
        """
        Test that an invalid cone angle is reported as one.
        """
        for angle in (None, "wide", [45]):
            with self.subTest(angle):
                with self.assertRaisesRegex(ValidationError, "cone_angle"):
                    ConicalInstrument(cone_angle=angle, along_track_field_of_view=1)

    def test_defaults(self):
        """
        Test that a conical instrument defaults to a full forward-centered
        rotation and a field of regard containing the scanned arc.
        """
        o = ConicalInstrument(name="t", cone_angle=45, along_track_field_of_view=2)
        self.assertEqual(o.scan_center_azimuth, 0)
        self.assertEqual(o.scan_half_width, 180)
        self.assertEqual(o.field_of_regard, 2 * (45 + 1 + 1))
        o = ConicalInstrument(
            name="t", cone_angle=45, along_track_field_of_view=2, field_of_regard=100
        )
        self.assertEqual(o.field_of_regard, 100)

    def test_derived_field_of_regard(self):
        """
        Test that a derived field of regard is not marked as set, so that it
        is derived again for other angles, and that a given one is kept.
        """
        angles = {"cone_angle": 30, "along_track_field_of_view": 1}
        for given in ({}, {"field_of_regard": None}):
            with self.subTest(given):
                o = ConicalInstrument(name="t", **angles, **given)
                self.assertEqual(o.field_of_regard, 63)
                self.assertNotIn("field_of_regard", o.model_fields_set)
                data = o.model_dump(exclude_unset=True)
                self.assertNotIn("field_of_regard", data)
                other = ConicalInstrument(**{**data, "cone_angle": 50})
                self.assertEqual(other.field_of_regard, 103)
                # and all of its fields make an equal instrument
                self.assertEqual(ConicalInstrument(**o.model_dump()), o)
        o = ConicalInstrument(name="t", **angles, field_of_regard=100)
        data = o.model_dump(exclude_unset=True)
        other = ConicalInstrument(**{**data, "cone_angle": 50})
        self.assertEqual(other.field_of_regard, 100)
        # at most 180 degrees
        o = ConicalInstrument(cone_angle=89.5, along_track_field_of_view=2)
        self.assertEqual(o.field_of_regard, 180)

    def test_derived_field_of_regard_model_copy(self):
        """
        Test that the derived field of regard of a copy with another cone
        angle is derived again when the copy is given to a satellite, and
        that one given to a copy is kept.
        """
        o = ConicalInstrument(name="t", cone_angle=30, along_track_field_of_view=1)
        for update, expected in (
            ({"cone_angle": 50}, 103),
            ({"cone_angle": 50, "field_of_regard": 120}, 120),
        ):
            with self.subTest(update):
                satellite = Satellite(
                    name="s",
                    orbit=self.orbit,
                    instruments=[o.model_copy(update=update)],
                )
                self.assertEqual(satellite.instruments[0].field_of_regard, expected)
        self.assertEqual(o.field_of_regard, 63)

    def test_derived_field_of_regard_frozen(self):
        """
        Test that the field of regard of a frozen subclass is derived too.
        """

        class FrozenInstrument(ConicalInstrument):
            """A conical instrument that cannot be changed."""

            model_config = ConfigDict(frozen=True)

        o = FrozenInstrument(cone_angle=30, along_track_field_of_view=1)
        self.assertEqual(o.field_of_regard, 63)
        self.assertNotIn("field_of_regard", o.model_fields_set)

    def test_get_swath_width(self):
        """
        Test that the swath width spans the full cone for a sector including
        the cross-track directions, and the sector's ends otherwise.
        """
        full = ConicalInstrument(name="t", cone_angle=45, along_track_field_of_view=1)
        self.assertAlmostEqual(
            full.get_swath_width(700e3),
            field_of_regard_to_swath_width(700e3, 90),
            delta=1,
        )
        forward = full.model_copy(update={"scan_half_width": 60})
        self.assertLess(forward.get_swath_width(700e3), full.get_swath_width(700e3))
        # a sector entirely to the left of the track
        left = full.model_copy(
            update={"scan_center_azimuth": 90, "scan_half_width": 30}
        )
        self.assertLess(left.get_swath_width(700e3), full.get_swath_width(700e3) / 2)

    def test_is_in_field_of_view(self):
        """
        Test that points on the arc within (outside) the scan sector are (are
        not) in the field of view, and that points on the arc a few seconds
        earlier or later are in the field of view if, and only if, the
        satellite's motion in that time is within the along-track distance
        swept by the footprint.
        """
        # 2 deg subtends 2 * 700 km * tan(1 deg) = 24 km at nadir, about 3.6 s
        o = ConicalInstrument(
            name="t", cone_angle=45, along_track_field_of_view=2, scan_half_width=60
        )
        for azimuth, seconds, expected in [
            (0, 0, True),
            (59, 0, True),
            (-59, 0, True),
            (61, 0, False),
            (180, 0, False),
            (0, 1.5, True),
            (0, -1.5, True),
            (0, 2.5, False),
            (0, -2.5, False),
            (50, 1.5, True),
            (50, -2.5, False),
        ]:
            self.assertEqual(
                o.is_in_field_of_view(
                    self.orbit_track, self.ray(45, azimuth, seconds)
                ).tolist(),
                [expected],
                f"azimuth {azimuth}, seconds {seconds}",
            )
        aft = o.model_copy(update={"scan_center_azimuth": 180})
        self.assertTrue(
            aft.is_in_field_of_view(self.orbit_track, self.ray(45, 170)).all()
        )
        self.assertFalse(
            aft.is_in_field_of_view(self.orbit_track, self.ray(45, 0)).all()
        )

    def test_compute_footprint(self):
        """
        Test that the footprint of a forward sector contains points on its arc
        and not nadir, and that of a full rotation contains points around the
        cone (except near the cross-track directions, where the swept band
        narrows to the arc itself).
        """
        subpoint = wgs84.subpoint_of(self.orbit_track)
        nadir = ShapelyPoint(subpoint.longitude.degrees, subpoint.latitude.degrees)
        point = lambda p: ShapelyPoint(p.longitude.degrees, p.latitude.degrees)
        forward = ConicalInstrument(
            name="t", cone_angle=45, along_track_field_of_view=2, scan_half_width=60
        )
        footprint = forward.compute_footprint(self.orbit_track)[0]
        self.assertTrue(
            footprint.contains(
                point(forward.compute_footprint_center(self.orbit_track))
            )
        )
        self.assertTrue(footprint.contains(point(self.ray(45, 50, 1.5))))
        self.assertFalse(footprint.contains(point(self.ray(45, 0, 2.5))))
        self.assertFalse(footprint.contains(point(self.ray(45, 70))))
        self.assertFalse(footprint.contains(nadir))
        full = forward.model_copy(update={"scan_half_width": 180})
        footprint = full.compute_footprint(self.orbit_track)[0]
        for azimuth in (0, 60, 120, 180, -120, -60):
            self.assertTrue(footprint.contains(point(self.ray(45, azimuth))), azimuth)
        self.assertFalse(footprint.contains(nadir))

    def test_wide_field_of_view_does_not_widen_swath(self):
        """
        Test that a wide along-track field of view extends the footprint
        along track everywhere on the arc, but not across track at its ends.
        """
        point = lambda p: ShapelyPoint(p.longitude.degrees, p.latitude.degrees)
        # 10 deg subtends about 18 s of motion
        o = ConicalInstrument(
            name="t", cone_angle=45, along_track_field_of_view=10, scan_half_width=75
        )
        footprint = o.compute_footprint(self.orbit_track)[0]
        for cone, azimuth, seconds, expected in [
            (45, 0, 8, True),
            (45, 74, 8, True),
            (45, 74, -8, True),
            (48, 74, 0, False),
        ]:
            target = self.ray(cone, azimuth, seconds)
            self.assertEqual(
                footprint.contains(point(target)), expected, (cone, azimuth)
            )
            self.assertEqual(
                o.is_in_field_of_view(self.orbit_track, target).tolist(), [expected]
            )

    def test_compute_footprint_vectorized(self):
        """
        Test that a vectorized orbit track produces one footprint per time,
        each equal to the footprint computed for its time alone.
        """
        o = ConicalInstrument(name="t", cone_angle=45, along_track_field_of_view=2)
        minutes = [0, 10, 20]
        footprints = o.compute_footprint(
            self.satellite.at(timescale.utc(2020, 3, 20, 12, minutes))
        )
        self.assertEqual(len(footprints), 3)
        for i, minute in enumerate(minutes):
            scalar = o.compute_footprint(
                self.satellite.at(timescale.utc(2020, 3, 20, 12, minute))
            )
            self.assertEqual(len(scalar), 1)
            # the same region (the rings may differ by redundant vertices)
            self.assertLess(
                footprints[i].symmetric_difference(scalar[0]).area,
                1e-9 * scalar[0].area,
            )
        # and the footprints follow the satellite (10 minutes apart, they
        # do not overlap)
        self.assertFalse(footprints[0].intersects(footprints[1]))

    def test_compute_cone_and_azimuth(self):
        """
        Test that the cone angle and scan azimuth of a ray are recovered.
        """
        for cone, azimuth in [(30, 0), (45, 75), (45, -120), (20, 180)]:
            c, a = compute_cone_and_azimuth(self.orbit_track, self.ray(cone, azimuth))
            self.assertAlmostEqual(float(c), cone, delta=1e-6)
            self.assertAlmostEqual(
                ((float(a) - azimuth + 180) % 360) - 180, 0, delta=1e-6
            )

    def test_sample_size_of_forward_view(self):
        """
        Test that the beam of a forward conical view (as of AMSR2's 6.9 GHz
        channel, 1.8 deg from 700 km at a cone angle of 47.5 deg, about 35 by
        62 km) is longer along track, in the oblique direction of the view, by
        about the secant of its zenith angle, and spans the beam width times
        the slant range across track.
        """
        instrument = ConicalInstrument(
            name="amsr2",
            cone_angle=47.5,
            along_track_field_of_view=0.82,
            scan_half_width=75,
            beam_width=1.8,
            scan_sample_spacing=0.8,
        )
        target = instrument.compute_footprint_center(self.orbit_track)
        altitude, _, distance = (
            self.orbit_track - target.at(self.orbit_track.t)
        ).altaz()
        along, cross = instrument.compute_sample_size(self.orbit_track, target)
        self.assertAlmostEqual(cross / (distance.m * np.radians(1.8)), 1, places=2)
        self.assertAlmostEqual(
            along * np.cos(np.radians(90 - altitude.degrees)) / cross, 1, delta=0.03
        )
        self.assertAlmostEqual(cross / 35e3, 1, delta=0.05)
        self.assertAlmostEqual(along / 62e3, 1, delta=0.05)

    def test_sample_spacing(self):
        """
        Test that samples are spaced along track by the distance the arc
        advances per scan, and across track by the scan sample spacing times
        the arc's radius on the ground.
        """
        instrument = ConicalInstrument(
            name="amsr2",
            cone_angle=47.5,
            along_track_field_of_view=0.82,
            beam_width=1.8,
            scan_sample_spacing=0.8,
        )
        target = instrument.compute_footprint_center(self.orbit_track)
        along, cross = instrument.compute_sample_spacing(self.orbit_track, target)
        self.assertAlmostEqual(
            along / (2 * 700e3 * np.tan(np.radians(0.41))), 1, delta=0.01
        )
        subpoint = wgs84.subpoint_of(self.orbit_track)
        radius = (
            np.radians(
                np.degrees(
                    np.arccos(
                        np.sin(np.radians(subpoint.latitude.degrees))
                        * np.sin(np.radians(target.latitude.degrees))
                        + np.cos(np.radians(subpoint.latitude.degrees))
                        * np.cos(np.radians(target.latitude.degrees))
                        * np.cos(
                            np.radians(
                                target.longitude.degrees - subpoint.longitude.degrees
                            )
                        )
                    )
                )
            )
            * 6371e3
        )
        self.assertAlmostEqual(cross / (radius * np.radians(0.8)), 1, delta=0.01)

    def test_sample_size_not_modeled(self):
        """
        Test that the sample sizes are undefined without a beam width, and the
        cross-track spacing without a scan sample spacing.
        """
        instrument = ConicalInstrument(
            name="c", cone_angle=47.5, along_track_field_of_view=0.82
        )
        target = instrument.compute_footprint_center(self.orbit_track)
        along, cross = instrument.compute_sample_size(self.orbit_track, target)
        self.assertTrue(np.isnan(along) and np.isnan(cross))
        along, cross = instrument.compute_sample_spacing(self.orbit_track, target)
        self.assertGreater(along, 0)
        self.assertTrue(np.isnan(cross))
