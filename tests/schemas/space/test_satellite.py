"""
Unit tests for the Satellite schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import numpy as np

from tatc.schemas import Satellite
from tatc.utils.time import _to_time


class TestSatellite(unittest.TestCase):
    """
    Unit tests for the Satellite schema.
    """

    def setUp(self):
        self.test_data = {
            "name": "Test Satellite",
            "orbit": {
                "type": "circular",
                "mean_altitude": 400000,
                "inclination": 51.6,
                "epoch": "2000-01-01T00:00:00Z",
            },
            "instruments": [{"name": "Test Instrument", "field_of_regard": 25.0}],
        }
        self.test_sat = Satellite(**self.test_data)

    def test_get_track(self):
        """
        Test that the track of a satellite is that of its orbit, at a time,
        at times, or at Skyfield times.
        """
        times = [
            datetime(2000, 1, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(3)
        ]
        expected = self.test_sat.orbit.to_gp_orbit().get_orbit_track_at_time(
            _to_time(times)
        )
        for value in (times, _to_time(times)):
            track = self.test_sat.get_track(value)
            np.testing.assert_allclose(track.position.m, expected.position.m)
        single = self.test_sat.get_track(times[1])
        np.testing.assert_allclose(single.position.m, expected.position.m[:, 1])
