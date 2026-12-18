"""
Tests for estimating means of a field from samples binned in cells.
"""

import unittest
from datetime import datetime, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely

from tatc import constants
from tatc.analysis import compare_binned_means, summarize_binned_means
from tatc.generation import generate_cells_uniform_angular_spacing

xr = pytest.importorskip("xarray")

START = datetime(2001, 1, 1, tzinfo=timezone.utc)
END = datetime(2002, 1, 1, tzinfo=timezone.utc)
CELLS = generate_cells_uniform_angular_spacing(30, 30)


def _field(values, times=("2001-07-01",)):
    """A global field on a regular 1 degree grid."""
    lat = np.arange(89.5, -90, -1.0)
    lon = np.arange(-179.5, 180, 1.0)
    data = np.broadcast_to(values, (len(times), len(lat), len(lon))).astype(float)
    return xr.DataArray(
        data.copy(),
        dims=("time", "lat", "lon"),
        coords={"time": pd.to_datetime(list(times)), "lat": lat, "lon": lon},
        name="flux",
    )


def _samples(longitude, latitude, values, times=None):
    """Samples with values at places (and times, by default at the start of July)."""
    times = (
        [pd.Timestamp("2001-07-01", tz="UTC")] * len(values) if times is None else times
    )
    return gpd.GeoDataFrame(
        {"time": times, "flux": values},
        geometry=shapely.points(longitude, latitude, np.full(len(values), 700e3)),
        crs="EPSG:4326",
    )


class TestBinnedMeans(unittest.TestCase):
    """
    Tests for binned means and their summaries.
    """

    def test_cell_areas(self):
        """The cells' areas are those of cells of latitude and longitude on a
        sphere of the Earth's mean radius."""
        binned = compare_binned_means(
            _samples([0], [0], [1.0]), _field(1.0), CELLS, START, END
        )
        sphere = 4 * np.pi * constants.EARTH_MEAN_RADIUS**2
        self.assertAlmostEqual(binned.cell_area.sum() / sphere, 1.0, places=9)
        polar = binned[binned.geometry.bounds.maxy == 90].cell_area.iloc[0]
        expected = (
            constants.EARTH_MEAN_RADIUS**2
            * np.radians(30)
            * (1 - np.sin(np.radians(60)))
        )
        self.assertAlmostEqual(polar / expected, 1.0, places=9)

    def test_sampled_means(self):
        """Samples are binned by the cell containing them and pooled, in the
        period, without missing values."""
        times = [pd.Timestamp("2001-07-01", tz="UTC")] * 4 + [
            pd.Timestamp("2002-01-01", tz="UTC"),
            pd.Timestamp("2000-12-31 23:59", tz="UTC"),
        ]
        samples = _samples(
            [10, 20, 10, -100, 10, 10],
            [10, 20, 40, -30, 10, 10],
            [1.0, 3.0, 5.0, np.nan, 100.0, 100.0],
            times,
        )
        binned = compare_binned_means(samples, _field(2.0), CELLS, START, END)
        first = binned.geometry.contains(shapely.Point(15, 15))
        self.assertEqual(binned.samples[first].item(), 2)
        self.assertEqual(binned.sampled_mean[first].item(), 2.0)
        self.assertEqual(binned.error[first].item(), 0.0)
        self.assertEqual(binned.samples.sum(), 3)
        self.assertTrue(np.isnan(binned.sampled_mean[binned.samples == 0]).all())
        # several satellites (concatenated) are pooled
        pooled = compare_binned_means(
            pd.concat([samples, samples]), _field(2.0), CELLS, START, END
        )
        self.assertEqual(pooled.samples[first].item(), 4)
        self.assertEqual(pooled.sampled_mean[first].item(), 2.0)

    def test_antimeridian(self):
        """Samples on the antimeridian fall in a cell, of either side."""
        binned = compare_binned_means(
            _samples([180.0, -180.0], [5.0, 5.0], [1.0, 1.0]),
            _field(1.0),
            CELLS,
            START,
            END,
        )
        self.assertEqual(binned.samples.sum(), 2)
        east = CELLS[CELLS.geometry.bounds.maxx == 180]
        binned = compare_binned_means(
            _samples([180.0, -180.0], [5.0, 5.0], [1.0, 1.0]),
            _field(1.0),
            east,
            START,
            END,
        )
        self.assertEqual(binned.samples.sum(), 2)

    def test_true_means(self):
        """The true mean of a cell is the mean of the field in the period over
        its cells whose centers are in the cell, weighted by their areas."""
        lat = np.arange(89.5, -90, -1.0)
        field = _field(
            np.array([1.0, 3.0])[:, None, None]
            * np.sin(np.radians(lat))[None, :, None],
            times=("2001-03-01", "2001-09-01"),
        )
        binned = compare_binned_means(
            _samples([0], [0], [0.0]), field, CELLS, START, END
        )
        north = binned[binned.geometry.bounds.miny == 60].true_mean.iloc[0]
        # the mean of 2 sin(latitude) over 60 to 90 degrees, by area
        expected = (
            2 * (1 - np.sin(np.radians(60)) ** 2) / 2 / (1 - np.sin(np.radians(60)))
        )
        self.assertAlmostEqual(north, expected, delta=1e-3)
        # only the times in the period
        binned = compare_binned_means(
            _samples([0], [0], [0.0]), field, CELLS, START, datetime(2001, 6, 1)
        )
        self.assertAlmostEqual(
            binned[binned.geometry.bounds.miny == 60].true_mean.iloc[0],
            expected / 2,
            delta=1e-3,
        )
        # cells smaller than the field's cells take the nearest cell's value
        small = gpd.GeoDataFrame(
            geometry=[shapely.box(10.1, 10.1, 10.2, 10.2)], crs="EPSG:4326"
        )
        binned = compare_binned_means(
            _samples([10.15], [10.15], [1.0]), field, small, START, END
        )
        self.assertAlmostEqual(binned.true_mean.iloc[0], 2 * np.sin(np.radians(10.5)))

    def test_summary(self):
        """The summary averages the cells with samples by area."""
        samples = _samples([15, 15], [15, 75], [1.0, 2.0])
        binned = compare_binned_means(samples, _field(1.5), CELLS, START, END)
        summary = summarize_binned_means(binned)
        equator = binned.geometry.contains(shapely.Point(15, 15))
        polar = binned.geometry.contains(shapely.Point(15, 75))
        weights = binned.cell_area[equator].item(), binned.cell_area[polar].item()
        self.assertEqual(summary.cells, 2)
        self.assertAlmostEqual(
            summary.area_fraction, sum(weights) / binned.cell_area.sum()
        )
        self.assertAlmostEqual(
            summary.sampled_mean, np.average([1.0, 2.0], weights=weights)
        )
        self.assertAlmostEqual(summary.true_mean, 1.5)
        self.assertAlmostEqual(summary.error, summary.sampled_mean - 1.5)
        binned["corrected"] = 2 * binned.sampled_mean
        self.assertAlmostEqual(
            summarize_binned_means(binned, ["corrected"]).corrected,
            2 * summary.sampled_mean,
        )

    def test_errors(self):
        """The samples need values, and the field times in the period."""
        samples = _samples([0], [0], [1.0])
        with self.assertRaises(ValueError):
            compare_binned_means(samples, _field(1.0), CELLS, START, END, name="other")
        with self.assertRaises(ValueError):
            compare_binned_means(samples, _field(1.0), CELLS, END, START)
        with self.assertRaises(ValueError):
            compare_binned_means(samples, _field(1.0), CELLS, END, datetime(2003, 1, 1))
        with self.assertRaises(ValueError):
            summarize_binned_means(pd.DataFrame({"samples": [1]}))
        empty = compare_binned_means(samples.iloc[:0], _field(1.0), CELLS, START, END)
        self.assertEqual(summarize_binned_means(empty).cells, 0)
