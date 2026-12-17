"""
Unit tests for the shared helpers of analysis results.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from tatc._core.results import get_local_hours


class TestLocalHours(unittest.TestCase):
    """
    Test the local (mean solar) times of day of times at longitudes.
    """

    def test_universal_time_plus_longitude(self):
        """
        Test that local hours are the universal time of day plus 15 degrees
        of longitude per hour, wrapped to 0 to 24.
        """
        times = pd.to_datetime(
            ["2025-01-01 10:30", "2025-01-01 23:00", "2025-01-02 01:00"], utc=True
        )
        np.testing.assert_allclose(
            get_local_hours(times, [0, 30, -45]), [10.5, 1.0, 22.0]
        )

    def test_naive_times_are_utc_and_seconds_count(self):
        """
        Test that naive times are taken as UTC and that fractions of a
        second are kept.
        """
        naive = datetime(2025, 6, 1, 12, 0, 0, 500000)
        aware = naive.replace(tzinfo=timezone.utc)
        np.testing.assert_allclose(
            get_local_hours([naive], 90.0), get_local_hours([aware], 90.0)
        )
        self.assertAlmostEqual(get_local_hours([aware], 0.0)[0], 12 + 0.5 / 3600)


if __name__ == "__main__":
    unittest.main()
