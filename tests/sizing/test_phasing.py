"""
Unit tests for phasing by differential drag.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timezone

import numpy as np

from tatc.constants import EARTH_MEAN_RADIUS, EARTH_MU, JULIAN_YEAR_S
from tatc.schemas import CircularOrbit
from tatc.sizing import compute_drag_phasing_time, get_argument_of_latitude
from tatc.utils import SolarCycle, compute_decay_rates

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
BALLISTIC = (20, 60)


def _get_acceleration(altitude):
    """The relative acceleration (radians per second squared) of two satellites."""
    axis = EARTH_MEAN_RADIUS + altitude
    rates = [compute_decay_rates(axis, 0, 97.4, value, 0.5)[0] for value in BALLISTIC]
    return 1.5 * math.sqrt(EARTH_MU / axis**5) * (rates[1] - rates[0])


class TestDragPhasing(unittest.TestCase):
    """Test cases for the time of a phasing by differential drag."""

    def _compute(self, change, altitude=700e3, **options):
        options.setdefault("activity", 0.5)
        return compute_drag_phasing_time(altitude, 97.4, change, BALLISTIC, **options)

    def test_at_rest(self):
        """From rest, half of the change is gained by each satellite in turn."""
        acceleration = _get_acceleration(700e3)
        for change in (1, 12, 24):
            expected = 2 * math.sqrt(math.radians(change) / acceleration)
            for sign in (1, -1):
                found = self._compute(sign * change) * JULIAN_YEAR_S
                self.assertLess(found, expected)  # (the density rises as they sink)
                self.assertAlmostEqual(found / expected, 1, delta=0.01)
        self.assertEqual(self._compute(0), 0)

    def test_moving(self):
        """From an initial drift, one sinks until the other's sinking stops both."""
        acceleration = _get_acceleration(700e3)
        for change, drift in ((30, 1.0), (30, -0.2), (-5, 0.3), (1, 1.0), (0, 0.3)):
            with self.subTest(change=change, drift=drift):
                rate = math.radians(drift) / 86400
                times = []
                for sign in (1, -1):
                    gain = sign * acceleration
                    roots = np.roots(
                        [
                            gain,
                            2 * rate,
                            rate**2 / (2 * gain) - math.radians(change),
                        ]
                    )
                    for first in roots[np.isreal(roots)].real:
                        second = first + rate / gain
                        if first >= 0 and second >= 0:
                            times.append(first + second)
                found = self._compute(change, drift_rate=drift) * JULIAN_YEAR_S
                self.assertAlmostEqual(found / min(times), 1, delta=0.02)

    def test_first_rest(self):
        """The changes about that of the first rest, between those for which one or
        the other satellite sinks first, are reached in times without a gap."""
        for drift, change in ((1.0, 3.915), (3.0, 35.17), (-3.0, -35.17)):
            with self.subTest(drift=drift):
                times = [
                    compute_drag_phasing_time(
                        500e3, 97.4, change + offset, BALLISTIC, drift_rate=drift
                    )
                    for offset in np.linspace(-0.05, 0.05, 41)
                ]
                self.assertLess(max(times), 1.25 * min(times))

    def test_trends(self):
        """Phasing is faster in denser air, and by a larger ratio of areas."""
        base = self._compute(180)
        self.assertLess(self._compute(180, altitude=500e3), base)
        self.assertLess(self._compute(180, activity="high"), base)
        self.assertLess(
            compute_drag_phasing_time(700e3, 97.4, 180, (60, 10), activity=0.5), base
        )
        self.assertGreater(self._compute(330), base)
        cycle = SolarCycle(minimum=START)
        early = self._compute(180, activity=cycle, start=START)
        later = self._compute(180, activity=cycle, start=START.replace(year=2030))
        self.assertGreater(early, later)

    def test_out_of_reach(self):
        """Without a difference of drag, air, or time, the change is not reached."""
        self.assertEqual(compute_drag_phasing_time(500e3, 97.4, 10, (20, 20)), math.inf)
        self.assertEqual(self._compute(180, horizon=0.1), math.inf)
        self.assertEqual(self._compute(180, altitude=20000e3), math.inf)
        self.assertEqual(self._compute(36000, altitude=250e3), math.inf)
        with self.assertRaises(ValueError):
            compute_drag_phasing_time(500e3, 97.4, 10, (0, 20))
        with self.assertRaises(ValueError):
            self._compute(10, altitude=50e3)
        with self.assertRaises(ValueError):
            self._compute(10, activity=SolarCycle(minimum=START))


class TestArgumentOfLatitude(unittest.TestCase):
    """Test cases for the argument of latitude of a satellite."""

    def test_position(self):
        """It is the anomaly from the node, which repeats each nodal period."""
        orbit = CircularOrbit(
            mean_altitude=700e3, inclination=60, true_anomaly=350, epoch=START
        )
        self.assertAlmostEqual(get_argument_of_latitude(orbit, START), 350)
        ahead = orbit.get_derived_orbit(20, 0)
        later = START.replace(month=6)
        change = get_argument_of_latitude(ahead, later) - get_argument_of_latitude(
            orbit, later
        )
        self.assertAlmostEqual(change % 360, 20, places=6)
        with self.assertRaises(ValueError):
            get_argument_of_latitude(orbit, datetime(2026, 1, 1))


if __name__ == "__main__":
    unittest.main()
