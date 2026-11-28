"""
Unit tests for animations of TAT-C results.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import cartopy  # pylint: disable=unused-import
except ImportError:  # pragma: no cover
    plt = None

if plt is not None:
    from tatc.visualization import animate_map, animate_results, create_map, plot_map

START = datetime(2022, 7, 14, 12, tzinfo=timezone.utc)


def _shown(ax) -> int:
    """The number of geometries drawn in a frame."""
    return sum(len(collection.get_offsets()) for collection in ax.collections)


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestAnimation(unittest.TestCase):
    """
    Unit tests for animations.
    """

    def setUp(self):
        self.times = [START + timedelta(minutes=k) for k in range(6)]
        self.results = gpd.GeoDataFrame(
            {
                "time": self.times,
                "satellite": ["A", "B"] * 3,
                "value": np.arange(6.0),
            },
            geometry=shapely.points([(10 * k, k) for k in range(6)]),
            crs="EPSG:4326",
        )

    def tearDown(self):
        plt.close("all")

    def test_animate_map(self):
        ax = create_map(coastlines=False)
        base = len(ax.get_children())

        def draw(axes, time):
            plot_map(self.results[self.results.time == time], ax=axes)

        animation = animate_map(draw, self.times, ax=ax, title="%H:%M")
        for frame in range(3):
            animation._func(frame)  # pylint: disable=protected-access
            # the layers of the frame replace those of the last
            self.assertEqual(_shown(ax), 1)
            self.assertEqual(len(ax.get_children()), base + 1)
        self.assertEqual(ax.get_title(), "12:02")
        with self.assertRaisesRegex(ValueError, "at least one"):
            animate_map(draw, [])

    def test_windows_and_trails(self):
        animation = animate_results(
            self.results,
            self.times[::2],
            by="satellite",
            map_options={"coastlines": False},
        )
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "B"])
        animation._func(1)  # pylint: disable=protected-access
        # a window of 2 minutes
        self.assertEqual(_shown(ax), 2)
        self.assertIsNotNone(ax.get_legend())
        animation = animate_results(
            self.results,
            [self.times[4]],
            trail=timedelta(minutes=2),
            map_options={"coastlines": False},
        )
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        animation._func(0)  # pylint: disable=protected-access
        # an instant, and a trail of 2 minutes before it
        self.assertEqual(_shown(ax), 3)

    def test_values(self):
        animation = animate_results(
            self.results,
            self.times,
            "value",
            map_options={"coastlines": False},
        )
        figure = animation._fig  # pylint: disable=protected-access
        self.assertEqual(len(figure.axes), 2)
        for frame in range(3):
            animation._func(frame)  # pylint: disable=protected-access
        # one colorbar, of the values of every frame
        self.assertEqual(len(figure.axes), 2)
        self.assertEqual(figure.axes[1].get_xlim(), (0, 5))

    def test_results_of_different_kinds(self):
        # footprints with periods, and soundings at instants
        footprints = self.results.iloc[:3].assign(
            start=self.times[:3],
            end=[time + timedelta(seconds=30) for time in self.times[:3]],
        )
        soundings = self.results.iloc[3:]
        both = pd.concat([footprints, soundings], ignore_index=True)
        self.assertTrue(both["start"].isna().any())
        animation = animate_results(both, self.times, map_options={"coastlines": False})
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        for frame in range(6):
            animation._func(frame)  # pylint: disable=protected-access
            self.assertEqual(_shown(ax), 1)
        closest = self.results.drop(columns="time").assign(closest_time=self.times)
        animation = animate_results(
            closest, self.times, map_options={"coastlines": False}
        )
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        animation._func(2)  # pylint: disable=protected-access
        self.assertEqual(_shown(ax), 1)

    def test_groups_without_values(self):
        results = self.results.assign(satellite=["A", None] * 3)
        animation = animate_results(
            results, self.times, by="satellite", map_options={"coastlines": False}
        )
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "No value"])
        animation._func(1)  # pylint: disable=protected-access
        self.assertEqual(_shown(ax), 1)

    def test_times_of_functions_and_titles(self):
        naive = [time.replace(tzinfo=None) for time in self.times]
        given = []
        animation = animate_results(
            self.results,
            naive,
            draw=lambda axes, time: given.append(time),
            map_options={"coastlines": False},
        )
        animation._func(2)  # pylint: disable=protected-access
        self.assertEqual(given, [naive[2]])
        self.assertEqual(
            _shown(animation._fig.axes[0]), 1  # pylint: disable=protected-access
        )
        eastern = pd.date_range(
            "2022-07-14 08:00", periods=3, freq="min", tz="US/Eastern"
        )
        animation = animate_results(
            self.results, eastern, title="%H:%M", map_options={"coastlines": False}
        )
        animation._func(1)  # pylint: disable=protected-access
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        self.assertEqual(ax.get_title(), "12:01")
        self.assertEqual(_shown(ax), 1)

    def test_negative_windows(self):
        figures = plt.get_fignums()
        with self.assertRaisesRegex(ValueError, "window"):
            animate_results(self.results, self.times[::-1])
        with self.assertRaisesRegex(ValueError, "window"):
            animate_results(self.results, self.times, window=timedelta(minutes=-1))
        self.assertEqual(plt.get_fignums(), figures)
        animation = animate_results(
            self.results,
            self.times[::-1],
            window=timedelta(minutes=2),
            map_options={"coastlines": False},
        )
        animation._func(0)  # pylint: disable=protected-access
        self.assertEqual(
            _shown(animation._fig.axes[0]), 1  # pylint: disable=protected-access
        )

    def test_errors(self):
        with self.assertRaisesRegex(ValueError, "color"):
            animate_results(self.results, self.times, "value", color="k")
        with self.assertRaisesRegex(ValueError, "not both"):
            animate_results(self.results, self.times, "value", by="satellite")
        with self.assertRaisesRegex(ValueError, "trail"):
            animate_results(self.results, self.times, trail=timedelta(minutes=-1))
        with self.assertRaisesRegex(ValueError, "no times"):
            animate_results(
                self.results.drop(columns="time"),
                self.times,
                map_options={"coastlines": False},
            )


if __name__ == "__main__":
    unittest.main()
