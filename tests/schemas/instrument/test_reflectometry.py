"""
Unit tests for the ReflectometryReceiver, ReceiverAntenna, and GainPattern
schemas.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timezone

import numpy as np
from pydantic import TypeAdapter, ValidationError

from tatc.schemas import (
    Aircraft,
    GainPattern,
    ReceiverAntenna,
    ReflectometryReceiver,
    Satellite,
    SunSynchronousOrbit,
)
from tatc.schemas.air import Trajectory
from tatc.schemas.instrument import AllInstruments

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
ORBIT = SunSynchronousOrbit(altitude=700e3, equator_crossing_time="13:30")


class TestReceiverAntenna(unittest.TestCase):
    """
    Unit tests for the ReceiverAntenna schema.
    """

    def test_beam(self):
        """
        Test the beam's peak at its boresight, 3 dB less at half its
        beamwidth (in any direction), and its minimum gain far from it.
        """
        antenna = ReceiverAntenna(
            peak_gain=15,
            beamwidth=40,
            boresight_off_nadir=28,
            boresight_azimuth=90,
            min_gain=-5,
        )
        np.testing.assert_allclose(antenna.get_gain(28, 90), 15)
        np.testing.assert_allclose(antenna.get_gain([8, 48], [90, 90]), [12, 12])
        # 20 degrees from the boresight across the plane
        across = np.degrees(np.arccos(np.cos(np.radians(28)) * np.cos(np.radians(20))))
        azimuth = 90 - np.degrees(
            np.arctan2(np.tan(np.radians(20)), np.sin(np.radians(28)))
        )
        self.assertAlmostEqual(float(antenna.get_gain(across, azimuth)), 12, places=6)
        np.testing.assert_allclose(antenna.get_gain(28, 270), -5)
        with self.assertRaisesRegex(ValidationError, "minimum gain is at most"):
            ReceiverAntenna(peak_gain=0, min_gain=1)
        with self.assertRaises(ValidationError):
            ReceiverAntenna(beamwidth=0)

    def test_pattern(self):
        """
        Test a tabulated pattern: linear interpolation around the azimuths,
        the minimum gain where values are missing or beyond the angles off
        nadir, and invalid tables.
        """
        pattern = GainPattern(
            off_nadir=[0, 10, 20],
            azimuth=[0, 90, 180, 270],
            gain=[[10, 10, 10, 10], [8, 6, float("nan"), 4], [2, 2, 2, 2]],
        )
        antenna = ReceiverAntenna(pattern=pattern, min_gain=-20)
        np.testing.assert_allclose(
            antenna.get_gain([0, 5, 10], [0, 45, 45]), [10, 8.5, 7]
        )
        # around the azimuths, between 270 and 360 (= 0)
        np.testing.assert_allclose(antenna.get_gain(10, 315), 6)
        np.testing.assert_allclose(antenna.get_gain(10, -45), 6)
        # the known corners only, next to a missing value, and none known
        np.testing.assert_allclose(antenna.get_gain(10, 135), 6)
        np.testing.assert_allclose(antenna.get_gain(10, 180), -20)
        np.testing.assert_allclose(antenna.get_gain(30, 0), -20)
        # the beam's fields are unused with a pattern
        self.assertEqual(
            ReceiverAntenna(pattern=pattern, peak_gain=0, min_gain=5).min_gain, 5
        )
        with self.assertRaisesRegex(ValidationError, "angles off nadir increase"):
            GainPattern(off_nadir=[10, 0], azimuth=[0, 90], gain=[[0, 0], [0, 0]])
        with self.assertRaisesRegex(ValidationError, "azimuths increase"):
            GainPattern(off_nadir=[0, 10], azimuth=[0, 360], gain=[[0, 0], [0, 0]])
        with self.assertRaisesRegex(ValidationError, "a row of each"):
            GainPattern(off_nadir=[0, 10], azimuth=[0, 90], gain=[[0, 0]])
        # missing values round-trip through JSON (as null)
        antenna = ReceiverAntenna(pattern=pattern, min_gain=-20)
        copy = ReceiverAntenna.model_validate_json(antenna.model_dump_json())
        self.assertTrue(np.isnan(copy.pattern.gain[1][2]))
        np.testing.assert_array_equal(
            np.asarray(copy.pattern.gain), np.asarray(pattern.gain)
        )
        self.assertTrue(
            np.isnan(
                GainPattern(
                    off_nadir=[0, 1], azimuth=[0, 1], gain=[[None, 0], [0, 0]]
                ).gain[0][0]
            )
        )


class TestReflectometryReceiver(unittest.TestCase):
    """
    Unit tests for the ReflectometryReceiver schema.
    """

    def test_defaults_and_parsing(self):
        """
        Test the defaults (one nadir antenna, four reflections) and parsing
        by type or fields.
        """
        receiver = ReflectometryReceiver(name="DDMI", constellations=["gps"])
        self.assertEqual(receiver.type, "reflectometry")
        self.assertEqual(receiver.max_reflections, 4)
        self.assertEqual(len(receiver.antennas), 1)
        # every reflection the thresholds allow
        self.assertIsNone(ReflectometryReceiver(max_reflections=None).max_reflections)
        adapter = TypeAdapter(AllInstruments)
        data = receiver.model_dump(mode="json")
        self.assertEqual(adapter.validate_python(data), receiver)
        del data["type"]
        self.assertEqual(adapter.validate_python(data), receiver)
        # a pointed instrument's roll without a type is still a pointed one
        self.assertEqual(
            type(
                adapter.validate_python(
                    {
                        "name": "P",
                        "roll_angle": 20,
                        "cross_track_field_of_view": 10,
                        "along_track_field_of_view": 10,
                    }
                )
            ).__name__,
            "PointedInstrument",
        )

    def test_gain_of_antennas(self):
        """
        Test that a direction takes the gain of the antenna of the greatest
        gain toward it.
        """
        receiver = ReflectometryReceiver(
            antennas=[
                ReceiverAntenna(
                    name="starboard", boresight_off_nadir=30, boresight_azimuth=90
                ),
                ReceiverAntenna(
                    name="port", boresight_off_nadir=30, boresight_azimuth=270
                ),
            ]
        )
        gain, index = receiver.get_gain([30, 30, 0], [90, 270, 0])
        np.testing.assert_array_equal(index, [0, 1, 0])
        np.testing.assert_allclose(gain, [13, 13, 13 - 12 * 0.25])

    def test_bad_data(self):
        """
        Test that invalid fields, unused fields, and views raise.
        """
        with self.assertRaises(ValidationError):
            ReflectometryReceiver(max_reflections=0)
        with self.assertRaises(ValidationError):
            ReflectometryReceiver(antennas=[])
        with self.assertRaisesRegex(ValidationError, "unique"):
            ReflectometryReceiver(antennas=[ReceiverAntenna(), ReceiverAntenna()])
        with self.assertRaises(ValidationError):
            ReflectometryReceiver(max_incidence_angle=0)
        with self.assertRaises(ValidationError):
            ReflectometryReceiver(min_range_corrected_gain=-1)
        # the roll is the satellite's attitude's, not the receiver's
        with self.assertRaises(ValidationError):
            ReflectometryReceiver(roll_angle=10)
        with self.assertRaisesRegex(ValidationError, "does not use"):
            ReflectometryReceiver(field_of_regard=90)
        with self.assertRaisesRegex(TypeError, "collect_reflections"):
            ReflectometryReceiver().get_swath_width(500e3)

    def test_platforms(self):
        """
        Test that a satellite carries a receiver (round-tripping through
        JSON) and an aircraft does not.
        """
        satellite = Satellite(
            name="S", orbit=ORBIT, instruments=[ReflectometryReceiver(name="R")]
        )
        self.assertEqual(
            Satellite.model_validate_json(satellite.model_dump_json()), satellite
        )
        trajectory = Trajectory.from_waypoints(
            [(-100, 35), (-99, 35)], start=START, speed=200, altitude=8000
        )
        with self.assertRaisesRegex(ValidationError, "only supported on a sat"):
            Aircraft(
                name="A",
                trajectory=trajectory,
                instruments=[ReflectometryReceiver(name="R")],
            )


if __name__ == "__main__":
    unittest.main()
