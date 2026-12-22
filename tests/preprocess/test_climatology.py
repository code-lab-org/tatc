"""
Unit tests for climatologies of fields over time.
"""

import unittest

import numpy as np
import pandas as pd
import pytest

from tatc.preprocess import build_climatology

xr = pytest.importorskip("xarray")

LAT = np.array([-10.0, 0.0, 10.0])
LON = np.array([-180.0, -90.0, 0.0, 90.0])


def _field(times, values):
    """A field over times on the test grid, of values (time, lat, lon)."""
    return xr.DataArray(
        values,
        dims=("time", "lat", "lon"),
        coords={"time": times, "lat": LAT, "lon": LON},
        name="cloud",
    )


def _local_field(times):
    """A field of 100 times the month plus the local solar time (hours)."""
    hours = (times.hour.to_numpy() + times.minute.to_numpy() / 60)[:, None, None]
    local = (hours + LON[None, None, :] / 15) % 24 + 0 * LAT[None, :, None]
    return _field(times, times.month.to_numpy()[:, None, None] * 100 + local)


class TestBuildClimatology(unittest.TestCase):
    """
    Tests climatologies by month and local solar time.
    """

    def test_months(self):
        """
        Tests the means, counts, and fractions at most a threshold by month.
        """
        times = pd.date_range("2020-01-01", "2021-12-31", freq="D")
        rng = np.random.default_rng(1)
        values = rng.uniform(size=(len(times), len(LAT), len(LON)))
        values[5, 1, 2] = np.nan
        climatology = build_climatology(_field(times, values), at_most=[0.25, 0.5])
        self.assertEqual(tuple(climatology["mean"].dims), ("month", "lat", "lon"))
        np.testing.assert_array_equal(climatology.month, np.arange(1, 13))
        months = times.month.to_numpy()
        for month in (1, 7):
            chosen = values[months == month]
            np.testing.assert_allclose(
                climatology["mean"].sel(month=month), np.nanmean(chosen, axis=0)
            )
            np.testing.assert_array_equal(
                climatology["count"].sel(month=month), np.sum(~np.isnan(chosen), axis=0)
            )
            np.testing.assert_allclose(
                climatology["at_most_0.25"].sel(month=month),
                np.sum(chosen <= 0.25, axis=0) / np.sum(~np.isnan(chosen), axis=0),
            )
        # the missing value of 6 January is left out
        self.assertEqual(int(climatology["count"].sel(month=1, lat=0, lon=0)), 61)

    def test_local_hours(self):
        """
        Tests that the values of each interval of the local solar time are
        those whose universal time plus their longitude falls in it.
        """
        times = pd.date_range("2020-01-01", "2020-12-31 23:00", freq="h")
        climatology = build_climatology(_local_field(times), local_hours=8)
        self.assertEqual(
            tuple(climatology["mean"].dims), ("month", "local_hour", "lat", "lon")
        )
        np.testing.assert_allclose(climatology.local_hour, np.arange(1.5, 24, 3))
        # the hourly values of each interval (such as 3 to 5 h) have the
        # mean of its hours (4 h)
        np.testing.assert_allclose(
            climatology["mean"].sel(month=3, local_hour=4.5), 304
        )
        np.testing.assert_allclose(
            climatology["mean"].sel(month=12, local_hour=22.5), 1222
        )

    def test_other_grids(self):
        """
        Tests local solar times of a curvilinear grid whose coordinates vary
        in time, with a cell without coordinates and another dimension.
        """
        times = pd.date_range("2020-01-01", "2020-12-31 23:00", freq="3h")
        regular = _local_field(times)
        lon, lat = np.meshgrid(LON, LAT)
        lon[0, 0] = np.nan
        shape = (len(times), *lon.shape)
        field = xr.DataArray(
            np.stack([regular.values, regular.values + 1], axis=1),
            dims=("time", "level", "y", "x"),
            coords={
                "time": times,
                "XLAT": (("time", "y", "x"), np.broadcast_to(lat, shape)),
                "XLONG": (("time", "y", "x"), np.broadcast_to(lon, shape)),
            },
        )
        expected = build_climatology(regular, local_hours=8)
        climatology = build_climatology(field, local_hours=8)
        self.assertEqual(
            climatology["mean"].dims, ("month", "local_hour", "level", "y", "x")
        )
        self.assertEqual(climatology.XLAT.dims, ("y", "x"))
        values = climatology["mean"].to_numpy()
        self.assertTrue(np.isnan(values[..., 0, 0]).all())
        for level in (0, 1):
            np.testing.assert_allclose(
                values[:, :, level, 1:], expected["mean"].to_numpy()[:, :, 1:] + level
            )

    def test_threshold_names(self):
        """
        Tests that thresholds that differ by little are both kept.
        """
        times = pd.date_range("2020-01-01", "2020-12-31", freq="D")
        field = _field(times, np.zeros((len(times), 3, 4)))
        climatology = build_climatology(field, at_most=[0.1, 0.1234567, 0.1234568])
        self.assertEqual(
            list(climatology.data_vars)[2:],
            ["at_most_0.1", "at_most_0.1234567", "at_most_0.1234568"],
        )

    def test_invalid(self):
        """
        Tests that fields without every month, intervals of the day without
        values, and invalid arguments are rejected.
        """
        times = pd.date_range("2020-01-01", "2020-06-30", freq="D")
        with self.assertRaises(ValueError):
            build_climatology(_field(times, np.zeros((len(times), 3, 4))))
        daily = pd.date_range("2020-01-01", "2020-12-31", freq="D")
        field = _field(daily, np.zeros((len(daily), 3, 4)))
        # a daily field at midnight samples one interval of the day per cell
        with self.assertRaises(ValueError):
            build_climatology(field.isel(lon=[2]), local_hours=4)
        with self.assertRaises(ValueError):
            build_climatology(field, local_hours=0)
        with self.assertRaises(ValueError):
            build_climatology(field.rename(time="t"))
