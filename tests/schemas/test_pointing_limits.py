"""
Unit tests for the tatc.schemas.pointing_limits module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np
from pydantic import ValidationError

from tatc.schemas import PointingLimits


class TestPointingLimits(unittest.TestCase):
    """
    Tests the limits to the pointing of spacecraft.
    """

    def test_no_limits(self):
        """
        Tests that there are no margins without limits.
        """
        self.assertEqual(PointingLimits().compute_margins([0, 1], 0, 0).shape, (0, 2))

    def test_margins(self):
        """
        Tests that margins are not negative within every limit alone.
        """
        limits = PointingLimits(
            min_roll=10, max_roll=40, max_pitch=5, min_incidence=15, max_incidence=45
        )
        within = [
            # roll, pitch, incidence, and whether they are within the limits
            (20, 0, 22, True),
            (-20, -4, 22, True),
            (10, 5, 15, True),
            (9, 0, 22, False),
            (-41, 0, 44, False),
            (20, -6, 22, False),
            (20, 0, 14, False),
            (39, 0, 46, False),
        ]
        roll, pitch, incidence, expected = np.array(within).T
        margins = limits.compute_margins(roll, pitch, incidence)
        # (the maximum roll and pitch angles in each direction)
        self.assertEqual(margins.shape, (7, len(within)))
        np.testing.assert_array_equal((margins >= 0).all(axis=0), expected == 1)

    def test_sides(self):
        """
        Tests that a side limits the sign of the roll angle (positive left).
        """
        roll = np.array([-20, -5, 5, 20])
        for side, expected in (
            ("either", [True, False, False, True]),
            ("left", [False, False, False, True]),
            ("right", [True, False, False, False]),
        ):
            limits = PointingLimits(min_roll=10, side=side)
            margins = limits.compute_margins(roll, 0, 0)
            np.testing.assert_array_equal((margins >= 0).all(axis=0), expected)

    def test_invalid(self):
        """
        Tests that limits without angles between them, and unknown fields,
        are rejected.
        """
        for values in (
            {"min_roll": 30, "max_roll": 20},
            {"min_incidence": 45, "max_incidence": 45},
            {"max_pitch": 0},
            {"side": "up"},
            {"max_yaw": 5},
        ):
            with self.assertRaises(ValidationError):
                PointingLimits(**values)


if __name__ == "__main__":
    unittest.main()
