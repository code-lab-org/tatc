"""
Unit tests for the times of analyses: naive datetimes are rejected, except
where they are still taken as UTC (deprecated).

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd

from skyfield.framelib import itrs

from tatc._core.time import (
    as_aware,
    check_time_window,
    check_times,
    get_elapsed_time,
    get_local_solar_hours,
    get_seconds,
    index_orbit_track,
    shift_time,
    to_time,
    to_time_from_offsets,
)
from tatc.constants import timescale
from tatc.schemas import SunSynchronousOrbit
from tatc.schemas.architecture import ActiveWindow
from tatc.utils import compute_subsolar_latitude

AWARE = datetime(2025, 1, 1, tzinfo=timezone.utc)
NAIVE = datetime(2025, 1, 1)


class TestTime(unittest.TestCase):
    """
    Unit tests for the times of analyses.
    """

    def test_elapsed_time(self):
        """
        Tests that the time between datetimes, and the times that a duration
        elapses from them, count changes of the clocks of their time zone.
        """
        zone = ZoneInfo("America/New_York")
        day = timedelta(days=1)
        for start, hours in (
            (datetime(2025, 3, 8, 12, tzinfo=zone), 23),
            (datetime(2025, 11, 1, 12, tzinfo=zone), 25),
            (AWARE, 24),
            (NAIVE, 24),
        ):
            with self.subTest(start=start):
                duration = timedelta(hours=hours)
                self.assertEqual(get_elapsed_time(start, start + day), duration)
                self.assertEqual(shift_time(start, duration), start + day)
                self.assertEqual(shift_time(start + day, -duration), start)
                self.assertIs(shift_time(start, duration).tzinfo, start.tzinfo)
        # the clocks repeat an hour, whose times are in order
        first = datetime(2025, 11, 2, 1, 30, tzinfo=zone)
        second = datetime(2025, 11, 2, 1, 15, tzinfo=zone, fold=1)
        self.assertEqual(get_elapsed_time(first, second), timedelta(minutes=45))
        check_time_window(first, second)
        with self.assertRaises(ValueError):
            check_time_window(second, first)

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

    def test_get_seconds(self):
        """
        Tests that times are seconds after an origin in any time zone, missing
        ones `NaN`, of a series (whatever its index) or an index.
        """
        origin = AWARE.astimezone(ZoneInfo("America/New_York"))
        times = pd.Series(
            [AWARE + timedelta(seconds=1.5), pd.NaT, AWARE - timedelta(hours=1)],
            index=[7, 7, 3],
        )
        np.testing.assert_array_equal(get_seconds(times, origin), [1.5, np.nan, -3600])
        known = pd.DatetimeIndex(times.dropna())
        np.testing.assert_array_equal(get_seconds(known, origin), [1.5, -3600])

    def test_get_seconds_of_none(self):
        """Tests that columns without times, of any type, have no seconds."""
        for empty in (pd.Series(dtype=object), pd.Series([], dtype="datetime64[ns]")):
            seconds = get_seconds(empty, AWARE)
            self.assertEqual((seconds.dtype, len(seconds)), (np.dtype(float), 0))
        missing = get_seconds(pd.Series([None, None], dtype=object), AWARE)
        self.assertTrue(np.isnan(missing).all())

    def test_get_seconds_takes_naive_times_but_no_naive_origin(self):
        """Tests that times without a time zone are in UTC, unlike an origin."""
        times = pd.Series([NAIVE + timedelta(seconds=2)])
        self.assertEqual(get_seconds(times, AWARE).tolist(), [2.0])
        with self.assertRaises(TypeError):
            get_seconds(times, NAIVE)

    def test_to_time_matches_skyfield(self):
        """
        Datetimes convert to the times of Skyfield's conversion: of different
        time zones (one with a daylight saving change), at a leap second,
        before 1970, and as pandas times.
        """
        eastern = timezone(timedelta(hours=-5))
        times = [
            datetime(1965, 3, 1, 5, tzinfo=timezone.utc),
            datetime(2016, 12, 31, 23, 59, 59, 999999, tzinfo=timezone.utc),
            datetime(2017, 1, 1, tzinfo=timezone.utc),
            datetime(2024, 2, 29, 23, 30, 15, 250000, tzinfo=eastern),
        ]
        zoned = pd.date_range("2024-11-03", periods=4, freq="h", tz="America/New_York")
        for values in (
            times,
            tuple(times),
            np.array(times, dtype=object),
            zoned,
            pd.Series(zoned),
            list(zoned),
        ):
            with self.subTest(values=type(values).__name__):
                expected = timescale.from_datetimes(values)
                t = to_time(values)
                difference = (t.whole - expected.whole) + (
                    t.tt_fraction - expected.tt_fraction
                )
                np.testing.assert_allclose(difference * 86400, 0, atol=1e-9)
                self.assertEqual(list(t.utc_datetime()), list(expected.utc_datetime()))

    def test_to_time_of_iterators_and_datetime64(self):
        """
        Iterators, `datetime64` values (as UTC), and empty lists convert to
        Skyfield times; missing times raise.
        """
        times = [AWARE + timedelta(hours=i) for i in range(3)]
        expected = to_time(times).tt
        np.testing.assert_array_equal(to_time(t for t in times).tt, expected)
        values = np.array([t.replace(tzinfo=None) for t in times], "datetime64[ns]")
        np.testing.assert_array_equal(to_time(values).tt, expected)
        self.assertEqual(to_time(values[0]).shape, ())
        self.assertEqual(to_time([]).shape, (0,))
        with self.assertRaisesRegex(ValueError, "missing"):
            to_time(np.array(["NaT"], "datetime64[us]"))
        with self.assertRaises(TypeError):
            to_time(["2025-01-01"])
        orbit = SunSynchronousOrbit(altitude=500e3, equator_crossing_time="10:30")
        track = orbit.to_gp_orbit().get_orbit_track([])
        self.assertEqual(track.position.m.shape, (3, 0))

    def test_check_times_rejects_iterators(self):
        """An iterator, which checking would exhaust, raises a `TypeError`."""
        times = iter([AWARE])
        with self.assertRaisesRegex(TypeError, "read only once"):
            check_times(times)
        self.assertEqual(list(times), [AWARE])

    def test_offsets_reject_naive_reference(self):
        """
        A naive reference time raises, rather than being taken as local time,
        and offsets give the times of datetimes.
        """
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            to_time_from_offsets(NAIVE, [0, 60])
        np.testing.assert_allclose(
            to_time_from_offsets(AWARE, [0, 90000]).tt,
            to_time([AWARE, AWARE + timedelta(hours=25)]).tt,
            rtol=0,
            atol=1e-9,
        )

    def test_index_orbit_track(self):
        """
        An indexed orbit track keeps its center, target, and error messages,
        and the positions of its times.
        """
        orbit = SunSynchronousOrbit(altitude=500e3, equator_crossing_time="10:30")
        track = orbit.to_gp_orbit().get_orbit_track(
            [AWARE + timedelta(minutes=i) for i in range(4)]
        )
        index = [3, 1]
        indexed = index_orbit_track(track, index)
        self.assertEqual(indexed.center, track.center)
        self.assertEqual(indexed.target, track.target)
        self.assertEqual(indexed.message, [None, None])
        # (within errors of rounding, which vary by platform)
        np.testing.assert_allclose(
            indexed.frame_xyz(itrs).m,
            track.frame_xyz(itrs).m[:, index],
            rtol=0,
            atol=1e-6,
        )
        track.message = ["a", "b", None, "d"]
        self.assertEqual(index_orbit_track(track, index).message, ["d", "b"])
        mask = np.array([False, False, True, True])
        self.assertEqual(index_orbit_track(track, mask).message, [None, "d"])
        self.assertEqual(index_orbit_track(track, 3).message, "d")
        # one time, without error messages
        track.message = [None] * 4
        single = index_orbit_track(track, 2)
        self.assertIsNone(single.message)
        np.testing.assert_allclose(
            single.frame_xyz(itrs).m, track.frame_xyz(itrs).m[:, 2], rtol=0, atol=1e-6
        )


if __name__ == "__main__":
    unittest.main()
