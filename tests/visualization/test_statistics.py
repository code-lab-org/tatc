"""
Unit tests for plots of the distributions of TAT-C results.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
import warnings
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:  # pragma: no cover
    plt = None

try:
    import cartopy  # pylint: disable=unused-import
except ImportError:  # pragma: no cover
    plt = None

if plt is not None:
    from tatc.visualization import plot_cdf, plot_local_times, plot_statistic_map
    from tatc.visualization.statistics import _bins, _local_hours, _summarize


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestStatisticMap(unittest.TestCase):
    """
    Unit tests for maps of statistics of targets.
    """

    def setUp(self):
        self.results = gpd.GeoDataFrame(
            {
                "revisit": pd.to_timedelta([1, 2, 4, 8, None], unit="h"),
                "area": [1.0, 1.0, 1.0, 5.0, 2.0],
            },
            geometry=shapely.points([(0, 0), (10, 10), (20, 20), (30, 30), (40, 40)]),
            crs="EPSG:4326",
        )

    def tearDown(self):
        plt.close("all")

    def test_summary(self):
        np.testing.assert_allclose(
            _summarize(np.array([1.0, 2.0, 4.0]), np.ones(3), "mean"), 7 / 3
        )
        np.testing.assert_allclose(
            _summarize(np.array([1.0, 2.0, 4.0]), np.ones(3), "harmonic mean"),
            3 / (1 + 1 / 2 + 1 / 4),
        )
        np.testing.assert_allclose(
            _summarize(np.array([1.0, 2.0, 4.0]), np.array([1, 1, 5.0]), "median"), 4
        )
        with self.assertRaisesRegex(ValueError, "unknown statistic"):
            _summarize(np.ones(1), np.ones(1), "mode")

    def test_median_between_halves(self):
        self.assertEqual(_summarize(np.array([1.0, 2.0]), np.ones(2), "median"), 1.5)
        self.assertEqual(
            _summarize(np.array([1.0, 2.0, 4.0]), np.ones(3), "median"), 2.0
        )

    def test_bins(self):
        edges = _bins(np.array([1.3, 7.9]), 6)
        self.assertLessEqual(edges[0], 1.3)
        self.assertGreaterEqual(edges[-1], 7.9)
        self.assertLessEqual(len(edges) - 1, 7)
        np.testing.assert_allclose(_bins(np.array([1.0]), [0, 1, 2]), [0, 1, 2])
        with self.assertRaisesRegex(ValueError, "increasing"):
            _bins(np.array([1.0]), [2, 1])

    def test_figure(self):
        figure = plot_statistic_map(
            self.results,
            statistic="harmonic mean",
            bins=[0, 2, 4, 6],
            projection="plate_carree",
        )
        map_ax, share_ax, colorbar_ax = figure.axes
        self.assertTrue(hasattr(map_ax, "projection"))
        self.assertEqual(colorbar_ax.get_xlabel(), "Revisit (hr)")
        # the shares of the targets in each bin (8 hours, beyond the bins,
        # in the last), of all targets
        heights = [bar.get_height() for bar in share_ax.patches]
        np.testing.assert_allclose(heights, [0.2, 0.2, 0.4])
        title = figure._suptitle.get_text()  # pylint: disable=protected-access
        self.assertIn(
            f"Harmonic mean revisit: {4 / (1 + 1/2 + 1/4 + 1/8):.3g} hr", title
        )
        self.assertIn("20% of targets without a value", title)
        figure.canvas.draw()

    def test_weights(self):
        figure = plot_statistic_map(
            self.results, weights="area", statistic="mean", projection="plate_carree"
        )
        title = figure._suptitle.get_text()  # pylint: disable=protected-access
        self.assertIn(f"Mean revisit: {(1 + 2 + 4 + 40) / 8:.3g} hr", title)
        self.assertIn("20% of targets", title)

    def test_extent_across_antimeridian(self):
        # centered on an extent across the antimeridian, without a warning that
        # it crosses the edge of the map (other warnings, such as of downloads
        # of coastlines, may occur)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            figure = plot_statistic_map(
                self.results, extent=(170, -10, 190, 10), projection="plate_carree"
            )
        self.assertFalse(
            [warning for warning in caught if "edge of the map" in str(warning.message)]
        )
        west, east, _, _ = figure.axes[0].get_extent(
            figure.axes[0].projection.__class__(central_longitude=180)
        )
        self.assertAlmostEqual(west, -10, places=3)
        self.assertAlmostEqual(east, 10, places=3)

    def test_legend_with_title(self):
        figure = plot_statistic_map(
            self.results, title="Revisits", projection="plate_carree"
        )
        labels = [text.get_text() for text in figure.axes[0].get_legend().get_texts()]
        self.assertEqual(labels, ["No value"])

    def test_summaries_without_weight(self):
        # the targets with values have no weight
        results = self.results.assign(area=[0.0, 0, 0, 0, 1])
        figure = plot_statistic_map(results, weights="area", projection="plate_carree")
        title = figure._suptitle.get_text()  # pylint: disable=protected-access
        self.assertNotIn("nan", title)
        self.assertIn("100% of targets without a value", title)
        self.assertTrue(np.isnan(_summarize(np.zeros(2), np.ones(2), "harmonic mean")))

    def test_unknown_statistic(self):
        with self.assertRaisesRegex(ValueError, "unknown statistic"):
            plot_statistic_map(self.results, statistic="medain", title="Revisits")

    def test_invalid_weights(self):
        for area in ([1.0, np.nan, 1, 1, 1], [1.0, -1, 1, 1, 1], [0.0] * 5):
            with self.assertRaisesRegex(ValueError, "weights"):
                plot_statistic_map(
                    self.results.assign(area=area),
                    weights="area",
                    projection="plate_carree",
                )

    def test_title_and_errors(self):
        figure = plot_statistic_map(
            self.results, title="Revisits", statistic=None, projection="plate_carree"
        )
        self.assertEqual(
            figure._suptitle.get_text(), "Revisits"  # pylint: disable=protected-access
        )
        with self.assertRaisesRegex(ValueError, "no column"):
            plot_statistic_map(self.results, "latency")
        with self.assertRaisesRegex(ValueError, "no column"):
            plot_statistic_map(self.results, weights="weight")


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestDistributions(unittest.TestCase):
    """
    Unit tests for cumulative distributions and local times.
    """

    def tearDown(self):
        plt.close("all")

    def test_cdf(self):
        revisits = pd.Series(pd.to_timedelta([1, 2, 3, None], unit="h"), name="revisit")
        ax = plot_cdf(revisits, quantiles=(0.5,))
        self.assertEqual(ax.get_xlabel(), "Revisit (hr)")
        line = ax.lines[0]
        np.testing.assert_allclose(line.get_xdata(), [1, 1, 2, 3])
        np.testing.assert_allclose(line.get_ydata(), [0, 1 / 3, 2 / 3, 1])
        self.assertIsNone(ax.get_legend())
        ax = plot_cdf({"A": [1, 2], "B": [3, 4]}, label="Latency (min)")
        self.assertEqual(ax.get_xlabel(), "Latency (min)")
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "B"])

    def test_names_of_sets(self):
        ax = plot_cdf({0: [1, 2], 1: [3, 4]})
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["0", "1"])
        observations = gpd.GeoDataFrame(
            {"time": [datetime(2022, 1, 1, 12, tzinfo=timezone.utc)]},
            geometry=[shapely.Point(0, 0)],
        )
        ax = plot_local_times({0: observations, 1: observations})
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["0", "1"])

    def test_one_set_of_colors_by_name(self):
        ax = plot_cdf([1, 2, 3], colors={"x": "red"})
        self.assertEqual(ax.lines[0].get_color(), "red")
        observations = gpd.GeoDataFrame(
            {"time": [datetime(2022, 1, 1, 12, tzinfo=timezone.utc)]},
            geometry=[shapely.Point(0, 0)],
        )
        ax = plot_local_times(observations, colors={"x": "red"})
        np.testing.assert_allclose(ax.patches[0].get_edgecolor()[:3], (1, 0, 0))

    def test_local_hours(self):
        observations = gpd.GeoDataFrame(
            {
                "time": [
                    datetime(2022, 1, 1, 12, tzinfo=timezone.utc),
                    datetime(2022, 1, 1, 23, tzinfo=timezone.utc),
                ]
            },
            geometry=shapely.points([(90, 0), (-45, 0)]),
        )
        np.testing.assert_allclose(_local_hours(observations, None), [18, 20])
        ax = plot_local_times({"A": observations, "B": observations}, bins=4)
        self.assertEqual(len(ax.patches), 8)
        heights = [patch.get_height() for patch in ax.patches[:4]]
        np.testing.assert_allclose(heights, [0, 0, 0, 1])
        with self.assertRaisesRegex(ValueError, "bins"):
            plot_local_times(observations, bins=0)

    def test_empty_sets(self):
        """
        Test that sets without known values are not drawn, and do not change the
        colors of the others.
        """
        both = plot_cdf({"A": [2, 1], "B": [3, 4]})
        ax = plot_cdf({"A": [np.nan, np.nan], "B": [3, 4]})
        self.assertEqual(len(ax.lines), 1)
        self.assertEqual(ax.lines[0].get_color(), both.lines[1].get_color())
        observations = gpd.GeoDataFrame(
            {"time": [datetime(2022, 1, 1, 12, tzinfo=timezone.utc)]},
            geometry=[shapely.Point(0, 0)],
        )
        ax = plot_local_times({"A": observations.iloc[:0], "B": observations}, bins=4)
        self.assertEqual(len(ax.patches), 4)

    def test_other_units(self):
        """
        Test that durations are shown in any unit.
        """
        revisits = pd.Series(pd.to_timedelta([1, 2], unit="h"), name="revisit")
        ax = plot_cdf(revisits, unit=timedelta(minutes=90))
        np.testing.assert_allclose(ax.lines[0].get_xdata(), [2 / 3, 2 / 3, 4 / 3])
        self.assertEqual(ax.get_xlabel(), "Revisit (5400 s)")


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestSummaries(unittest.TestCase):
    """
    Unit tests for the summaries and bins of statistics of targets.
    """

    def tearDown(self):
        plt.close("all")

    def test_median_of_weights(self):
        # without the values of no weight
        self.assertEqual(
            _summarize(np.array([1.0, 2, 3]), np.array([1.0, 0, 1]), "median"), 2
        )
        # halves of the weight that are equal but for rounding
        for weights in np.random.default_rng(0).random((100, 3)):
            weights = np.concatenate([weights, weights[::-1]])
            self.assertEqual(_summarize(np.arange(6.0), weights, "median"), 2.5)

    def test_title(self):
        results = gpd.GeoDataFrame(
            {"GDOP": np.r_[np.nan, np.full(399, 2.0)]},
            geometry=shapely.points(np.arange(400) / 10, 0),
        )
        figure = plot_statistic_map(results, "GDOP")
        self.assertEqual(
            figure.get_suptitle(), "Mean GDOP: 2; <1% of targets without a value"
        )

    def test_shares_above_their_colors(self):
        results = gpd.GeoDataFrame(
            {"x": np.arange(10.0)}, geometry=shapely.points(np.arange(10), 0)
        )
        for bins in ([2, 4, 5, 7], [0, 4, 7], [2, 4, 9], [0, 4, 9]):
            with self.subTest(bins=bins):
                figure = plot_statistic_map(results, "x", bins=bins)
                figure.canvas.draw()
                _, shares, colorbar = figure.axes
                for edge in bins:
                    self.assertAlmostEqual(
                        shares.transData.transform((edge, 0))[0],
                        colorbar.transData.transform((edge, 0))[0],
                        delta=0.5,
                    )

    def test_sets_of_durations_and_numbers(self):
        durations = pd.Series(pd.to_timedelta([1, 2], unit="h"))
        with self.assertRaisesRegex(ValueError, "durations"):
            plot_cdf({"A": durations, "B": [1, 2]})

    def test_invalid_bins_and_colors(self):
        results = gpd.GeoDataFrame({"x": [1.0]}, geometry=[shapely.Point(0, 0)])
        figures = plt.get_fignums()
        with self.assertRaisesRegex(ValueError, "bins"):
            plot_statistic_map(results, "x", bins=0)
        with self.assertRaisesRegex(ValueError, "bins"):
            plot_statistic_map(results, "x", bins=[0, np.nan, 2])
        with self.assertRaisesRegex(ValueError, "color"):
            plot_statistic_map(results, "x", color="r")
        self.assertEqual(plt.get_fignums(), figures)


if __name__ == "__main__":
    unittest.main()
