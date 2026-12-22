"""
Unit tests for the TwoLineElements schema.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timezone

from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import (
    GeneralPerturbationsOrbit,
    TwoLineElements,
    WalkerConstellation,
)

LINES = (
    "1 25544U 98067A   21156.30527927  .00003432  00000-0  70541-4 0  9993",
    "2 25544  51.6455  41.4969 0003508  68.0432  78.3395 15.48957534286754",
)


def _replace(line: str, start: int, value: str) -> str:
    """Replaces part of a TLE line, and its checksum."""
    line = line[:start] + value + line[start + len(value) : 68]
    return line + str(sum(int(c) if c.isdigit() else c == "-" for c in line) % 10)


class TestTwoLineElements(unittest.TestCase):
    """
    Unit tests for the TwoLineElements schema.
    """

    def setUp(self):
        self.orbit = TwoLineElements(tle=LINES)

    def test_epoch_is_of_the_lines(self):
        """
        Test that the state is that of the lines alone: there is no other epoch
        or true anomaly, and those written with the orbit before are ignored.
        """
        self.assertEqual(self.orbit.get_epoch().date().isoformat(), "2021-06-05")
        self.assertFalse(hasattr(self.orbit, "epoch"))
        self.assertFalse(hasattr(self.orbit, "true_anomaly"))
        loaded = TwoLineElements.model_validate(
            {
                "type": "tle",
                "tle": LINES,
                "true_anomaly": 0,
                "epoch": datetime(2020, 1, 1, tzinfo=timezone.utc),
            }
        )
        self.assertEqual(loaded, self.orbit)

    def test_angles_of_360_degrees(self):
        """
        Test that angles written as 360 degrees are 0.
        """
        for start, getter in (
            (17, "get_right_ascension_ascending_node"),
            (34, "get_perigee_argument"),
            (43, "get_mean_anomaly"),
        ):
            lines = (LINES[0], _replace(LINES[1], start, "360.0000"))
            for orbit in (
                TwoLineElements(tle=lines),
                GeneralPerturbationsOrbit.from_tle(list(lines)),
            ):
                with self.subTest(getter, orbit=orbit.type):
                    self.assertEqual(getattr(orbit, getter)(), 0)

    def test_derived_orbit_rounds_to_360_degrees(self):
        """
        Test that an orbit is derived whose angles round to 360 degrees in its
        lines, also as a member of a constellation.
        """
        derived = self.orbit.get_derived_orbit(359.99998 - 78.3395, 359.99998 - 41.4969)
        self.assertEqual(derived.get_mean_anomaly(), 0)
        self.assertEqual(derived.get_right_ascension_ascending_node(), 0)
        lead = TwoLineElements(tle=(LINES[0], _replace(LINES[1], 43, "269.99998"[:8])))
        members = WalkerConstellation(
            name="w", orbit=lead, number_satellites=4, number_planes=1
        ).generate_members()
        self.assertEqual(len(members), 4)

    def test_state_is_of_the_lines(self):
        """
        Test the catalog number, drag terms, and altitude against the lines.
        """
        day = 86400
        self.assertEqual(self.orbit.get_catalog_number(), int(LINES[0][2:7]))
        self.assertAlmostEqual(self.orbit.get_bstar(), 0.70541e-4)
        # as written (revolutions/day^2), which is half the derivative
        self.assertAlmostEqual(
            self.orbit.get_mean_motion_dot() * day**2 / 360, 0.00003432
        )
        self.assertEqual(self.orbit.get_mean_motion_ddot(), 0)
        self.assertAlmostEqual(
            self.orbit.get_mean_motion() * day / 360, 15.48957534, places=7
        )
        self.assertAlmostEqual(
            self.orbit.get_orbit_period().total_seconds(), day / 15.48957534, places=3
        )
        self.assertAlmostEqual(
            self.orbit.get_altitude(),
            self.orbit.get_semimajor_axis() - EARTH_MEAN_RADIUS,
        )
