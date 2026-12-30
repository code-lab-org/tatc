"""
Unit tests for operations on arrays of the parts of items.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np

from tatc._core.arrays import expand_counts, merge_periods


class TestArrays(unittest.TestCase):
    """
    Unit tests for operations on arrays of the parts of items.
    """

    def test_expand_counts(self):
        """Tests the parts of items, some of which have none."""
        items, positions = expand_counts(np.array([0, 2, 0, 3, 1, 0]))
        self.assertEqual(items.tolist(), [1, 1, 3, 3, 3, 4])
        self.assertEqual(positions.tolist(), [0, 1, 0, 1, 2, 0])

    def test_expand_no_counts(self):
        """Tests no items, and items without parts."""
        for counts in (np.zeros(0, dtype=int), np.zeros(3, dtype=int)):
            items, positions = expand_counts(counts)
            self.assertEqual((len(items), len(positions)), (0, 0))

    def test_merge_periods(self):
        """
        Tests that periods out of order that overlap, meet, or are within
        others are merged, and others are not.
        """
        starts, ends = merge_periods(
            np.array([8.0, 0.0, 1.0, 5.0, 4.0]), np.array([9.0, 4.0, 2.0, 7.0, 5.0])
        )
        self.assertEqual(starts.tolist(), [0, 8])
        self.assertEqual(ends.tolist(), [7, 9])

    def test_merge_no_periods(self):
        """Tests that no periods merge into none."""
        starts, ends = merge_periods(np.empty(0), np.empty(0))
        self.assertEqual((len(starts), len(ends)), (0, 0))


if __name__ == "__main__":
    unittest.main()
