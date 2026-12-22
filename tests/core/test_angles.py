"""
Unit tests for tatc._core.angles methods.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest

from tatc._core.angles import wrap_degrees


class TestWrapDegrees(unittest.TestCase):
    """
    Unit tests for wrap_degrees.
    """

    def test_wraps(self):
        """
        Test that angles wrap to [0, 360), without rounding to 360.
        """
        for angle, expected in (
            (0, 0),
            (359.5, 359.5),
            (360, 0),
            (725, 5),
            (-10, 350),
            (-1e-15, 0),
        ):
            with self.subTest(angle):
                self.assertEqual(wrap_degrees(angle), expected)

    def test_unknown(self):
        """
        Test that an unknown angle stays unknown.
        """
        self.assertTrue(math.isnan(wrap_degrees(math.nan)))
