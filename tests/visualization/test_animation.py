"""
Unit tests for animations of TAT-C results.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import tempfile
import unittest
import unittest.mock
from datetime import datetime, timedelta, timezone
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    import cartopy  # pylint: disable=unused-import
except ImportError:  # pragma: no cover
    plt = None

if plt is not None:
    from tatc.visualization import (
        animate_map,
        animate_results,
        create_map,
        plot_field,
        plot_map,
        save_animation,
        show_animation,
    )

START = datetime(2022, 7, 14, 12, tzinfo=timezone.utc)


def _draw(animation, frame: int) -> None:
    """Draws a frame of an animation, once started by a first draw of its
    figure (which draws its first frame, and in matplotlib 3.10 would draw it
    over the frame, when a later frame stales the figure)."""
    # pylint: disable=protected-access
    if not getattr(animation, "_started_in_test", False):
        animation._fig.canvas.draw()
        animation._started_in_test = True
        _rendered(animation)
    animation._func(frame)


def _rendered(animation) -> None:
    """Marks an animation as rendered, as saving it does: its figure is
    closed, so drawing it does not start the animation, which matplotlib warns
    of when it is deleted."""
    animation._draw_was_started = True  # pylint: disable=protected-access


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
            _draw(animation, frame)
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
        _draw(animation, 1)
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
        _draw(animation, 0)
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
            _draw(animation, frame)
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
            _draw(animation, frame)
            self.assertEqual(_shown(ax), 1)
        closest = self.results.drop(columns="time").assign(closest_time=self.times)
        animation = animate_results(
            closest, self.times, map_options={"coastlines": False}
        )
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        _draw(animation, 2)
        self.assertEqual(_shown(ax), 1)

    def test_groups_without_values(self):
        results = self.results.assign(satellite=["A", None] * 3)
        animation = animate_results(
            results, self.times, by="satellite", map_options={"coastlines": False}
        )
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "No value"])
        _draw(animation, 1)
        self.assertEqual(_shown(ax), 1)

    def test_times_of_functions_and_titles(self):
        naive = [time.replace(tzinfo=None) for time in self.times]
        given = []
        with self.assertWarnsRegex(DeprecationWarning, "naive datetime"):
            animation = animate_results(
                self.results,
                naive,
                draw=lambda axes, time: given.append(time),
                map_options={"coastlines": False},
            )
            _draw(animation, 2)
        # the frame (after the first, of the first draw in matplotlib 3.10)
        self.assertEqual(given[-1], naive[2])
        self.assertEqual(
            _shown(animation._fig.axes[0]), 1  # pylint: disable=protected-access
        )
        eastern = pd.date_range(
            "2022-07-14 08:00", periods=3, freq="min", tz="US/Eastern"
        )
        animation = animate_results(
            self.results, eastern, title="%H:%M", map_options={"coastlines": False}
        )
        _draw(animation, 1)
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
        _draw(animation, 0)
        self.assertEqual(
            _shown(animation._fig.axes[0]), 1  # pylint: disable=protected-access
        )

    def test_frames_with_colorbars_and_legends(self):
        longitudes = np.arange(0.5, 10)
        latitudes = np.arange(0.5, 10)

        def draw(axes, time):
            plot_field(np.ones((10, 10)), longitudes, latitudes, ax=axes)
            plot_map(self.results.iloc[:1], ax=axes, name="Extra")

        animation = animate_results(
            self.results,
            self.times,
            by="satellite",
            draw=draw,
            map_options={"coastlines": False},
        )
        figure = animation._fig  # pylint: disable=protected-access
        ax = figure.axes[0]
        positions = []
        for frame in range(3):
            _draw(animation, frame)
            figure.canvas.draw()
            positions.append(ax.get_position().bounds)
            self.assertEqual(len(figure.axes), 2)
            labels = [text.get_text() for text in ax.get_legend().get_texts()]
            self.assertEqual(labels, ["A", "B", "Extra"])
        # the map keeps its size
        np.testing.assert_allclose(positions[0], positions[-1])

    def test_times_of_epochs(self):
        results = self.results.assign(epoch=self.times[::-1])
        animation = animate_results(
            results, [self.times[0]], map_options={"coastlines": False}
        )
        _draw(animation, 0)
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        # the result of epoch 12:00 (and time 12:05)
        np.testing.assert_allclose(ax.collections[0].get_offsets()[0], (50, 5))

    def test_periods_of_events(self):
        # events from their onsets until they expire (or for ever)
        events = gpd.GeoDataFrame(
            {
                "onset": [self.times[0], self.times[2], self.times[4]],
                "expires": pd.to_datetime([self.times[1], None, None], utc=True),
            },
            geometry=shapely.points([(0, 0), (10, 0), (20, 0)]),
            crs="EPSG:4326",
        )
        animation = animate_results(
            events,
            self.times,
            window=timedelta(0),
            period=("onset", "expires"),
            map_options={"coastlines": False},
        )
        ax = animation._fig.axes[0]  # pylint: disable=protected-access
        shown = []
        for frame in range(len(self.times)):
            _draw(animation, frame)
            shown.append(_shown(ax))
        self.assertEqual(shown, [1, 1, 1, 1, 2, 2])
        with self.assertRaisesRegex(ValueError, "no column 'onset'"):
            animate_results(self.results, self.times, period=("onset", "expires"))

    def test_save_and_show(self):
        animation = animate_results(
            self.results, self.times[:3], map_options={"coastlines": False}
        )
        with tempfile.TemporaryDirectory() as directory:
            for suffix, magic in ((".webp", b"RIFF"), (".gif", b"GIF8")):
                path = save_animation(
                    animation, Path(directory) / f"animation{suffix}", fps=2, dpi=30
                )
                self.assertEqual(path.read_bytes()[:4], magic)
        try:
            import IPython.display  # pylint: disable=import-outside-toplevel,unused-import
        except ImportError:  # pragma: no cover
            return
        with unittest.mock.patch("IPython.display.display") as display:
            show_animation(animation, dpi=30, alt="Swaths")
        data = display.call_args.args[0]
        self.assertIn('alt="Swaths"', data["text/html"])
        self.assertIn("image/jpeg", data)
        with self.assertRaisesRegex(ValueError, "fps"):
            save_animation(animation, "animation.gif", fps=0)

    def test_facecolor_with_groups(self):
        with self.assertRaisesRegex(ValueError, "facecolor"):
            animate_results(self.results, self.times, by="satellite", facecolor="none")
        with self.assertRaisesRegex(ValueError, "facecolor"):
            animate_results(self.results, self.times, "value", fc="none")

    def test_show_without_ipython(self):
        animation = animate_results(
            self.results, self.times[:2], map_options={"coastlines": False}
        )
        # as if IPython were not installed
        with unittest.mock.patch.dict(
            "sys.modules", {"IPython": None, "IPython.display": None}
        ):
            with self.assertRaisesRegex(ImportError, "save_animation"):
                show_animation(animation, dpi=20)
        _rendered(animation)

    def test_alt_text_of_html(self):
        try:
            import IPython.display  # pylint: disable=import-outside-toplevel,unused-import
        except ImportError:  # pragma: no cover
            self.skipTest("requires IPython")
        animation = animate_results(
            self.results, self.times[:2], map_options={"coastlines": False}
        )
        with unittest.mock.patch("IPython.display.display") as display:
            show_animation(animation, dpi=20, alt='Swaths of "A" <and> B')
        text = display.call_args.args[0]["text/html"]
        self.assertIn('alt="Swaths of &quot;A&quot; &lt;and&gt; B"', text)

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


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestKeys(unittest.TestCase):
    """
    Unit tests for the colorbars and legends of animations.
    """

    def setUp(self):
        self.times = [START + timedelta(minutes=10 * k) for k in range(3)]
        self.results = gpd.GeoDataFrame(
            {"time": self.times, "x": [1.0, 100.0, np.nan]},
            geometry=shapely.points([(0, 0), (1, 1), (2, 2)]),
        )
        self.ax = create_map(coastlines=False)

    def tearDown(self):
        plt.close("all")

    def _labels(self) -> list[str]:
        return [text.get_text() for text in self.ax.get_legend().get_texts()]

    def test_logarithmic_colors(self):
        norm = LogNorm()
        _rendered(animate_results(self.results, self.times, "x", norm=norm, ax=self.ax))
        self.assertEqual((norm.vmin, norm.vmax), (1, 100))

    def test_missing_values(self):
        _rendered(
            animate_results(self.results, self.times, "x", missing="None", ax=self.ax)
        )
        self.assertEqual(self._labels(), ["None"])

    def test_named_results(self):
        _rendered(animate_results(self.results, self.times, name="Pass", ax=self.ax))
        self.assertEqual(self._labels(), ["Pass"])


if __name__ == "__main__":
    unittest.main()
