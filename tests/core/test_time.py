"""
Unit tests for the times of analyses: naive datetimes are rejected, except
where they are still taken as UTC (deprecated).

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc._core.time import as_aware, check_times, get_local_solar_hours, to_time
from tatc.schemas import SunSynchronousOrbit
from tatc.schemas.architecture import ActiveWindow
from tatc.utils import compute_subsolar_latitude

AWARE = datetime(2025, 1, 1, tzinfo=timezone.utc)
NAIVE = datetime(2025, 1, 1)


class TestTime(unittest.TestCase):
    """
    Unit tests for the times of analyses.
    """

    def test_check_times(self):
        """Naive datetimes raise a `ValueError` naming the first."""
        check_times(None)
        check_times([AWARE, AWARE + timedelta(hours=1)])
        with self.assertRaisesRegex(ValueError, "2025-01-01T01:00:00"):
            check_times([AWARE, NAIVE + timedelta(hours=1)])

    def test_check_times_of_arrays(self):
        """
        Naive datetimes in object arrays and pandas series, and pandas times
        without a time zone, raise; numpy `datetime64` values and other
        values do not.
        """
        for times in (
            np.array([AWARE, NAIVE], dtype=object),
            np.array([[NAIVE]], dtype=object),
            pd.Series([NAIVE], dtype=object),
            pd.date_range("2025-01-01", periods=2),
            pd.Series(pd.date_range("2025-01-01", periods=2)),
        ):
            with self.subTest(times=times):
                with self.assertRaisesRegex(ValueError, "timezone-aware"):
                    check_times(times)
        for times in (
            np.array([AWARE], dtype=object),
            pd.date_range("2025-01-01", periods=2, tz="UTC"),
            np.array(["2025-01-01"], dtype="datetime64[s]"),
            np.datetime64("2025-01-01"),
            np.array(AWARE, dtype=object),
            0.5,
        ):
            with self.subTest(times=times):
                check_times(times)

    def test_local_solar_hours(self):
        """
        Tests local solar times of series, of naive times broadcast against
        longitudes, and of missing times.
        """
        times = pd.Series(
            pd.to_datetime(["2025-01-01 06:30", "2025-01-01 23:00", None], utc=True)
        )
        np.testing.assert_allclose(
            get_local_solar_hours(times, [-97.5, 45.0, 0.0]), [0.0, 2.0, np.nan]
        )
        eastern = pd.Series(pd.to_datetime(["2025-01-01 01:30"]).tz_localize("-05:00"))
        np.testing.assert_allclose(get_local_solar_hours(eastern, 15.0), [7.5])
        naive = np.array(["2025-01-01T00:00", "2025-01-01T12:00:36"], "datetime64[s]")
        hours = get_local_solar_hours(naive[:, None], np.array([[0.0, -15.0]]))
        np.testing.assert_allclose(hours, [[0.0, 23.0], [12.01, 11.01]])

    def test_to_time_rejects_naive(self):
        """Every conversion to Skyfield rejects naive datetimes."""
        self.assertEqual(to_time(AWARE).utc_datetime(), AWARE)
        for times in (NAIVE, [AWARE, NAIVE]):
            with self.subTest(times=times):
                with self.assertRaisesRegex(ValueError, "timezone-aware"):
                    to_time(times)
        orbit = SunSynchronousOrbit(altitude=500e3, equator_crossing_time="10:30")
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            orbit.to_gp_orbit().get_orbit_track([NAIVE])
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            compute_subsolar_latitude(NAIVE)

    def test_as_aware(self):
        """Naive datetimes are taken as UTC, with a `DeprecationWarning`."""
        eastern = AWARE.astimezone(timezone(timedelta(hours=-5)))
        self.assertIs(as_aware(eastern), eastern)
        with self.assertWarnsRegex(
            DeprecationWarning, "naive datetime as the start .* raise a ValueError"
        ):
            self.assertEqual(as_aware(NAIVE, "start"), AWARE)

    def test_active_window(self):
        """An active window takes naive datetimes as UTC (deprecated)."""
        window = ActiveWindow(start=AWARE)
        self.assertTrue(window.contains(AWARE))
        with self.assertWarns(DeprecationWarning):
            self.assertTrue(window.contains(NAIVE))
        with self.assertWarns(DeprecationWarning):
            self.assertEqual(
                window.overlap(NAIVE - timedelta(days=1), NAIVE + timedelta(days=1)),
                (AWARE, AWARE + timedelta(days=1)),
            )


if __name__ == "__main__":
    unittest.main()
