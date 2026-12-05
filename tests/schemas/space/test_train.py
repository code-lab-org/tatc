"""
Unit tests for the TrainConstellation schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, time, timedelta, timezone

import numpy as np

from pydantic import ValidationError

from tatc import constants
from skyfield.api import wgs84

from tatc.schemas import (
    CircularOrbit,
    SunSynchronousOrbit,
    TrainConstellation,
)
from tatc.utils import geodesic_distance


class TestTrainConstellation(unittest.TestCase):
    """
    Unit tests for the TrainConstellation schema.
    """

    def setUp(self):
        self.test_data = {
            "name": "Test Constellation",
            "orbit": {
                "mean_altitude": "400000",
                "inclination": 51.6,
                "right_ascension_ascending_node": 180,
                "true_anomaly": 180,
            },
            "instruments": [{"name": "Test Instrument", "field_of_regard": 25.0}],
            "number_satellites": 4,
            "interval": timedelta(minutes=10),
        }
        self.test_orbit = CircularOrbit(**self.test_data.get("orbit"))
        self.test_con_rgt = TrainConstellation(
            **self.test_data, repeat_ground_track=True
        )
        self.test_con_nrgt = TrainConstellation(
            **self.test_data, repeat_ground_track=False
        )

    def _secular_rates(self):
        """SGP4 secular rates (degrees/second) of the test orbit."""
        satrec = self.test_orbit.to_gp_orbit().elements[0].to_satrec()
        return (
            np.degrees(satrec.mdot + satrec.argpdot) / 60,
            np.degrees(satrec.nodedot) / 60,
        )

    def test_get_delta_mean_anomaly_repeat_ground_track_tle(self):
        """
        Test that the delta mean anomaly is the distance the (circular) lead
        orbit advances along the orbit (its propagated argument of latitude
        rate) during the interval, close to the two-body estimate for a
        short interval.
        """
        along, _ = self._secular_rates()
        interval = self.test_con_rgt.interval.total_seconds()
        self.assertAlmostEqual(
            self.test_con_rgt.get_delta_mean_anomaly(), -along * interval, delta=1e-9
        )
        self.assertAlmostEqual(
            self.test_con_rgt.get_delta_mean_anomaly(),
            -360 * self.test_con_rgt.interval / self.test_orbit.get_orbit_period(),
            delta=0.05,
        )

    def test_get_delta_mean_anomaly_no_repeat_ground_track_tle(self):
        """
        Test that the delta mean anomaly does not depend on whether the
        ground track repeats.
        """
        self.assertAlmostEqual(
            self.test_con_nrgt.get_delta_mean_anomaly(),
            self.test_con_rgt.get_delta_mean_anomaly(),
            delta=1e-12,
        )

    def test_get_delta_raan_repeat_ground_track_tle(self):
        """
        Test that the delta right ascension of ascending node for a repeat
        ground track is the Earth's rotation during the interval less the
        precession of the lead orbit's plane.
        """
        _, precession = self._secular_rates()
        interval = self.test_con_rgt.interval.total_seconds()
        self.assertAlmostEqual(
            self.test_con_rgt.get_delta_raan(),
            (360 / constants.EARTH_SIDEREAL_DAY_S - precession) * interval,
            delta=1e-9,
        )

    def test_repeat_ground_track_sun_synchronous_days(self):
        """
        Test that a train on a sun-synchronous orbit with an interval of
        whole days keeps its members in the lead's plane, and that each
        member's ground track position is that of the one ahead of it one
        interval earlier.
        """
        lead = SunSynchronousOrbit(
            mean_altitude=786000,
            equator_crossing_time=time(10, 30),
            equator_crossing_ascending=False,
            epoch=datetime(2026, 10, 4, tzinfo=timezone.utc),
        )
        train = TrainConstellation(
            name="Train", orbit=lead, number_satellites=2, interval=timedelta(days=5)
        )
        follower = train.generate_members()[1].orbit
        self.assertAlmostEqual(
            (
                follower.get_right_ascension_ascending_node()
                - lead.get_right_ascension_ascending_node()
                + 180
            )
            % 360
            - 180,
            0,
            delta=0.01,
        )
        t = datetime(2026, 10, 6, tzinfo=timezone.utc)
        ahead = wgs84.subpoint_of(
            lead.to_gp_orbit().get_orbit_track(t - train.interval)
        )
        behind = wgs84.subpoint_of(follower.to_gp_orbit().get_orbit_track(t))
        self.assertLess(
            geodesic_distance(
                ahead.longitude.degrees,
                ahead.latitude.degrees,
                behind.longitude.degrees,
                behind.latitude.degrees,
            ),
            20e3,
        )

    def test_get_delta_raan_no_repeat_ground_track_tle(self):
        """
        Test that the delta right ascension of ascending node can be retrieved from the
        TrainConstellation object for a non-repeat ground track TLE orbit.
        """
        self.assertEqual(self.test_con_nrgt.get_delta_raan(), 0.0)

    def _first_order_j2_rates(self):
        """
        First-order J2 secular rates (degrees/second) of the circular test
        orbit (Vallado, Fundamentals of Astrodynamics, Sec. 9.6), independent
        of SGP4: of the argument of latitude, n [1 + k (1 - 3/2 sin^2 i)]
        + n k (2 - 5/2 sin^2 i), and of the ascending node, -n k cos i, where
        k = 3/2 J2 (R / a)^2 and n is the two-body mean motion.
        """
        # semimajor axis (m): the mean altitude above the mean Earth radius
        a = constants.EARTH_MEAN_RADIUS + 400000
        n = np.sqrt(constants.EARTH_MU / a**3)
        k = 1.5 * constants.EARTH_J2 * (constants.EARTH_EQUATORIAL_RADIUS / a) ** 2
        sin_i = np.sin(np.radians(51.6))
        along = n * (1 + k * (1 - 1.5 * sin_i**2)) + n * k * (2 - 2.5 * sin_i**2)
        precession = -n * k * np.cos(np.radians(51.6))
        return np.degrees(along), np.degrees(precession)

    def helper_test_generate_members(self, constellation, delta_raan):
        """
        Helper function to test that the members of a TrainConstellation
        object can be generated correctly: each trails the one ahead of it by
        the distance along the orbit the lead travels in the 10 minute
        interval (first-order J2 rates, about 38.99 deg; SGP4's own rates
        differ by about 0.005 deg, while two-body motion would differ by
        0.03 deg), with a specified difference in right ascension of
        ascending node (degrees).
        """
        along, _ = self._first_order_j2_rates()
        delta_mean_anomaly = -along * 600
        members = constellation.generate_members()
        self.assertEqual(len(members), 4)
        for i in range(len(members) - 1):
            self.assertAlmostEqual(
                (
                    members[i + 1].orbit.get_mean_anomaly()
                    - members[i].orbit.get_mean_anomaly()
                    - delta_mean_anomaly
                    + 180
                )
                % 360
                - 180,
                0,
                delta=0.01,
            )
            self.assertAlmostEqual(
                (
                    members[i + 1].orbit.right_ascension_ascending_node
                    - members[i].orbit.right_ascension_ascending_node
                    - delta_raan
                    + 180
                )
                % 360
                - 180,
                0,
                delta=0.001,
            )

    def test_generate_members_repeat_ground_track_tle(self):
        """
        Test that the members of a TrainConstellation object can be generated
        correctly for a repeat ground track on a circular orbit: each member's
        ascending node is east of the one ahead of it by the Earth's rotation
        during the interval (360 deg per sidereal day) less the lead orbit's
        nodal precession (about -5.0 deg/day), about 2.542 deg.
        """
        _, precession = self._first_order_j2_rates()
        self.helper_test_generate_members(
            self.test_con_rgt, (360 / 86164.0905 - precession) * 600
        )

    def test_generate_members_non_repeat_ground_track_tle(self):
        """
        Test that the members of a TrainConstellation object can be generated
        correctly for a non-repeat ground track on a circular orbit: all in
        the lead's plane.
        """
        self.helper_test_generate_members(self.test_con_nrgt, 0)

    def test_generate_members_first_satellite_matches_lead_orbit(self):
        """
        Test that the first generated member (index 0, zero mean anomaly
        and RAAN offset) matches the constellation's own lead orbit.
        """
        members = self.test_con_rgt.generate_members()
        self.assertEqual(members[0].orbit, self.test_orbit)

    def test_number_satellites_must_be_at_least_one(self):
        """
        Test that number_satellites must be at least 1.
        """
        with self.assertRaises(ValidationError):
            TrainConstellation(**{**self.test_data, "number_satellites": 0})
