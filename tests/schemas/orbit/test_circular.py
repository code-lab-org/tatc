"""
Unit tests for the CircularOrbit schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
from pydantic import ValidationError

from tatc.constants import EARTH_MEAN_RADIUS, EARTH_MU
from tatc.schemas import CircularOrbit


class TestCircularOrbit(unittest.TestCase):
    """
    Unit tests for the CircularOrbit schema.
    """

    def setUp(self):
        self.test_data = {
            "mean_altitude": 400000,
            "true_anomaly": 10.0,
            "epoch": datetime(2022, 1, 1, 12, tzinfo=timezone.utc),
            "inclination": 45.0,
            "right_ascension_ascending_node": 50.0,
        }
        self.test_orbit = CircularOrbit(**self.test_data)

    def test_bad_mean_altitude_negative(self):
        """
        Test that a negative mean_altitude is rejected, since a circular
        orbit cannot have a semimajor axis below Earth's mean radius.
        """
        with self.assertRaises(ValidationError):
            CircularOrbit(mean_altitude=-1)

    def test_bad_inclination_too_large(self):
        """
        Test that an inclination of 180 degrees or more is rejected
        (inclination is conventionally bounded to [0, 180)).
        """
        with self.assertRaises(ValidationError):
            CircularOrbit(mean_altitude=500000, inclination=180)

    def test_bad_right_ascension_ascending_node_too_large(self):
        """
        Test that a right_ascension_ascending_node of 360 degrees or more
        is rejected.
        """
        with self.assertRaises(ValidationError):
            CircularOrbit(mean_altitude=500000, right_ascension_ascending_node=360)

    def test_get_orbit_period(self):
        """
        Test that the CircularOrbit class correctly calculates the orbit period.
        """
        orbit_period = (
            2
            * np.pi
            * np.sqrt(
                np.power(EARTH_MEAN_RADIUS + self.test_orbit.mean_altitude, 3)
                / EARTH_MU
            )
        )
        self.assertAlmostEqual(
            self.test_orbit.get_orbit_period(),
            timedelta(seconds=orbit_period),
            delta=1.0,
        )

    def test_get_derived_orbit(self):
        """
        Test that the CircularOrbit schema correctly derives a new orbit.
        """
        derived_orbit = self.test_orbit.get_derived_orbit(20, 10)
        self.assertAlmostEqual(
            derived_orbit.get_mean_anomaly(),
            self.test_orbit.get_mean_anomaly() + 20,
            delta=0.001,
        )
        self.assertAlmostEqual(
            derived_orbit.right_ascension_ascending_node,
            self.test_orbit.right_ascension_ascending_node + 10,
            delta=0.001,
        )

    def test_get_derived_orbit_preserves_other_fields(self):
        """
        Test that get_derived_orbit preserves mean_altitude, inclination,
        and epoch unchanged, only perturbing mean anomaly and RAAN.
        """
        derived_orbit = self.test_orbit.get_derived_orbit(20, 10)
        self.assertEqual(derived_orbit.mean_altitude, self.test_orbit.mean_altitude)
        self.assertEqual(derived_orbit.inclination, self.test_orbit.inclination)
        self.assertEqual(derived_orbit.epoch, self.test_orbit.epoch)

    def test_get_derived_orbit_wraps_past_360_degrees(self):
        """
        Test that get_derived_orbit wraps both mean anomaly and RAAN back
        into [0, 360) when the perturbation pushes them past 360 degrees.
        """
        orbit = CircularOrbit(
            mean_altitude=400000,
            true_anomaly=350.0,
            right_ascension_ascending_node=350.0,
        )
        derived_orbit = orbit.get_derived_orbit(20, 20)
        self.assertAlmostEqual(derived_orbit.get_mean_anomaly(), 10.0, delta=0.001)
        self.assertAlmostEqual(
            derived_orbit.right_ascension_ascending_node, 10.0, delta=0.001
        )

    def test_to_gp_orbit(self):
        """
        Test that the CircularOrbit schema correctly converts to a general perturbations orbit.
        """
        gp_orbit = self.test_orbit.to_gp_orbit()
        self.assertAlmostEqual(
            gp_orbit.get_mean_altitude(), self.test_data.get("mean_altitude"), delta=1.0
        )
        self.assertAlmostEqual(
            gp_orbit.get_true_anomaly(), self.test_data.get("true_anomaly"), delta=0.001
        )
        self.assertAlmostEqual(
            gp_orbit.get_epoch().timestamp(),
            self.test_data.get("epoch").timestamp(),
            delta=1,
        )
        self.assertEqual(
            gp_orbit.get_inclination(),
            self.test_data.get("inclination"),
        )
        self.assertAlmostEqual(
            gp_orbit.get_right_ascension_ascending_node(),
            self.test_data.get("right_ascension_ascending_node"),
        )
        self.assertAlmostEqual(gp_orbit.get_eccentricity(), 0, delta=0.001)
        self.assertAlmostEqual(gp_orbit.get_perigee_argument(), 0, delta=0.001)
