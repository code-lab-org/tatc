"""
Unit tests for the tatc.schemas.agility module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np
from pydantic import ValidationError

from tatc.schemas import Agility


class TestAgility(unittest.TestCase):
    """
    Tests the slew times of agility.
    """

    def test_constant_rate(self):
        """
        Tests that slews without an acceleration turn at the maximum rate.
        """
        agility = Agility(max_rate=2, settle_time=5)
        self.assertAlmostEqual(agility.get_slew_time(30), 20)
        self.assertEqual(agility.get_slew_time(0), 0)

    def test_trapezoidal_profile(self):
        """
        Tests the triangular and trapezoidal profiles of rate, which meet at
        the angle at which a slew reaches the maximum rate.
        """
        agility = Agility(max_rate=2, max_acceleration=0.5)
        # rate ** 2 / acceleration = 8 degrees
        np.testing.assert_allclose(
            agility.get_slew_time([2, 8, 30]),
            [2 * np.sqrt(2 / 0.5), 8.0, 30 / 2 + 2 / 0.5],
        )
        times = agility.get_slew_time(np.linspace(0, 40, 401))
        self.assertTrue(np.all(np.diff(times) > 0))
        # slower than turning at the maximum rate throughout
        self.assertGreater(
            agility.get_slew_time(30), Agility(max_rate=2).get_slew_time(30)
        )

    def test_settle_time(self):
        """
        Tests that the settle time is added to every slew.
        """
        settled = Agility(max_rate=2, max_acceleration=0.5, settle_time=5)
        unsettled = Agility(max_rate=2, max_acceleration=0.5)
        self.assertAlmostEqual(
            settled.get_slew_time(30), unsettled.get_slew_time(30) + 5
        )

    def test_validation(self):
        """
        Tests that rates, accelerations, and settle times are validated, and
        that negative angles raise errors.
        """
        with self.assertRaises(ValidationError):
            Agility(max_rate=0)
        with self.assertRaises(ValidationError):
            Agility(max_rate=1, max_acceleration=0)
        with self.assertRaises(ValidationError):
            Agility(max_rate=1, settle_time=-1)
        with self.assertRaises(ValueError):
            Agility(max_rate=1).get_slew_time(-1)


# the table of slew times of EOS-Bench (Yin et al., 2026), after Liu et al. (2017)
TABLE = ((10, 11.66), (30, 25), (60, 40), (90, 52), (180, 82))


class TestSlewTable(unittest.TestCase):
    """
    Tests the slew times of a table.
    """

    def test_interpolation(self):
        """
        Tests that slew times are constant below the first angle, linear
        between angles, and extended beyond the last at the last slope, and
        that a slew of no angle takes no time.
        """
        agility = Agility(slew_times=TABLE, slew_angle="axes")
        np.testing.assert_allclose(
            agility.get_slew_time([0, 5, 10, 45, 90, 120, 270]),
            [0, 11.66, 11.66, 32.5, 52, 62, 112],
        )
        # the piecewise model of the literature: offsets plus angle / rate
        for angle, offset, rate in ((20, 5, 1.5), (50, 10, 2), (75, 16, 2.5)):
            self.assertAlmostEqual(
                agility.get_slew_time(angle), offset + angle / rate, delta=0.01
            )
        settled = Agility(slew_times=TABLE, settle_time=2)
        self.assertAlmostEqual(settled.get_slew_time(45), 34.5)

    def test_validation(self):
        """
        Tests that a slew has a rate or a table, not both or neither, and
        that tables are validated.
        """
        with self.assertRaises(ValidationError):
            Agility()
        with self.assertRaises(ValidationError):
            Agility(max_rate=1, slew_times=TABLE)
        with self.assertRaises(ValidationError):
            Agility(slew_times=TABLE, max_acceleration=1)
        with self.assertRaises(ValidationError):
            Agility(slew_times=((10, 5),))
        with self.assertRaises(ValidationError):
            Agility(slew_times=((10, 5), (5, 10)))
        with self.assertRaises(ValidationError):
            Agility(slew_times=((10, 15), (20, 10)))
        with self.assertRaises(ValidationError):
            Agility(slew_times=((-1, 5), (10, 10)))
        with self.assertRaises(ValidationError):
            Agility(max_rate=1, slew_angle="other")
