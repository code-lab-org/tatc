"""
Unit tests for the CommonGroundTrackConstellation schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
from pydantic import ValidationError
from skyfield.framelib import itrs

from tatc._core.time import to_time
from tatc.schemas import (
    CircularOrbit,
    CommonGroundTrackConstellation,
    RepeatGroundTrackOrbit,
    TrainConstellation,
)
from tatc.schemas.orbit import AscendingNode

NODE_TIME = datetime(2025, 1, 1, tzinfo=timezone.utc)


def _itrs(orbit, time):
    """The Earth-fixed position (meters) of an orbit at a time."""
    track = orbit.to_gp_orbit().get_orbit_track_at_time(to_time(time))
    return np.asarray(track.frame_xyz(itrs).m)


class TestCommonGroundTrackConstellation(unittest.TestCase):
    """
    Unit tests for the CommonGroundTrackConstellation schema.
    """

    def setUp(self):
        self.orbit = RepeatGroundTrackOrbit(
            revolutions=15,
            days=1,
            ascending_node=AscendingNode(time=NODE_TIME, longitude=-45.0),
        )

    def test_members_trail_seed(self):
        """Each member occupies the Earth-fixed position of the seed orbit
        its delay earlier."""
        delays = [timedelta(0), timedelta(minutes=17), timedelta(hours=5, seconds=3)]
        constellation = CommonGroundTrackConstellation(
            name="pattern", orbit=self.orbit, delays=delays
        )
        members = constellation.generate_members()
        self.assertEqual(len(members), 3)
        self.assertEqual(members[0].name, "pattern 1")
        time = NODE_TIME + timedelta(hours=7)
        for member, delay in zip(members, delays):
            np.testing.assert_allclose(
                _itrs(member.orbit, time), _itrs(self.orbit, time - delay), atol=1.0
            )

    def test_matches_train(self):
        """Evenly spaced delays give the members of a train."""
        orbit = CircularOrbit(altitude=600000, inclination=60)
        interval = timedelta(minutes=12)
        train = TrainConstellation(
            name="train", orbit=orbit, number_satellites=3, interval=interval
        )
        pattern = CommonGroundTrackConstellation(
            name="train", orbit=orbit, delays=[interval * i for i in range(3)]
        )
        time = datetime(2025, 1, 2, tzinfo=timezone.utc)
        for first, second in zip(train.generate_members(), pattern.generate_members()):
            np.testing.assert_allclose(
                _itrs(first.orbit, time), _itrs(second.orbit, time), atol=1e-6
            )

    def test_from_pattern(self):
        """A pattern's steps are fractions of the repeat cycle."""
        cycle = self.orbit.to_gp_orbit().get_repeat_cycle()
        constellation = CommonGroundTrackConstellation.from_pattern(
            self.orbit, [0, 3, 250], 360, name="pattern"
        )
        self.assertEqual(constellation.name, "pattern")
        self.assertEqual(
            constellation.delays, [timedelta(0), cycle / 120, cycle * 250 / 360]
        )

    def test_from_pattern_steps(self):
        """A pattern's steps must be within the repeat cycle."""
        with self.assertRaises(ValueError):
            CommonGroundTrackConstellation.from_pattern(self.orbit, [360], 360)

    def test_from_pattern_repeat_cycle(self):
        """A pattern needs an orbit with a repeat cycle."""
        orbit = CircularOrbit(altitude=600000, inclination=60)
        with self.assertRaises(ValueError):
            CommonGroundTrackConstellation.from_pattern(orbit, [0], 10)

    def test_delays_required(self):
        """A constellation has at least one member."""
        with self.assertRaises(ValidationError):
            CommonGroundTrackConstellation(name="empty", orbit=self.orbit, delays=[])
