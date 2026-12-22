"""
Unit tests for maps of TAT-C results.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import io
import json
import unittest
import unittest.mock
import urllib.error
import urllib.parse
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from pyproj import Geod

from tatc.schemas import GroundStation

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, to_rgba
    import cartopy.crs as ccrs
except ImportError:  # pragma: no cover
    plt = None

if plt is not None:
    from tatc.visualization import (
        COLORS,
        MISSING,
        WATER,
        create_map,
        get_projection,
        plot_azimuths,
        plot_density,
        plot_field,
        plot_map,
        plot_stations,
        plot_track,
    )
    from tatc.visualization._common import _positions
    from tatc.visualization._layers import _project_geometries, _project_polygons
    from tatc.visualization.maps import _read_hydrography, _split_track

START = datetime(2022, 7, 14, 12, tzinfo=timezone.utc)


def _map(**kwargs):
    """Map axes without base features (which would be downloaded)."""
    return create_map(coastlines=False, **kwargs)


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestCreateMap(unittest.TestCase):
    """
    Unit tests for map axes.
    """

    def tearDown(self):
        plt.close("all")

    def test_projections(self):
        self.assertIsInstance(get_projection(), ccrs.PlateCarree)
        self.assertIsInstance(get_projection("robinson", (-110, 0)), ccrs.Robinson)
        ortho = get_projection("orthographic", (-100, 40))
        self.assertEqual(ortho.proj4_params["lat_0"], 40)
        with self.assertRaisesRegex(ValueError, "unknown projection"):
            get_projection("mercator")

    def test_extents(self):
        ax = _map(extent=(-125, 24, -66, 50))
        np.testing.assert_allclose(
            ax.get_extent(ccrs.PlateCarree()), (-125, -66, 24, 50)
        )
        region = gpd.GeoSeries([shapely.box(10, 20, 30, 40)])
        ax = _map(extent=region, pad=5)
        np.testing.assert_allclose(ax.get_extent(ccrs.PlateCarree()), (5, 35, 15, 45))
        ax = _map(extent=shapely.box(170, 80, 180, 90), pad=5)
        west, east, south, north = ax.get_extent(ccrs.PlateCarree())
        self.assertLessEqual(east, 180)
        self.assertLessEqual(north, 90)
        with self.assertRaisesRegex(ValueError, "4 bounds"):
            _map(extent=(0, 1, 2))

    def test_all_longitudes_around_center(self):
        points = gpd.GeoSeries(
            [shapely.Point(x, y) for x in range(-180, 181, 30) for y in (-60, 60)],
            crs="EPSG:4326",
        )
        for projection in ("plate_carree", "robinson"):
            for center in ((180, 0), (170, 0), (90, 0), (10, 0), (-170, 0)):
                globe = _map(projection=projection, center=center)
                # bounds, points, and a band of all longitudes (corners at 180)
                band = shapely.box(-180, -60, 180, 60)
                for extent in ((-180, -60, 180, 60), (0, -60, 360, 60), points, band):
                    with self.subTest(projection=projection, center=center):
                        ax = _map(extent=extent, projection=projection, center=center)
                        # the width of the globe, not a strip
                        np.testing.assert_allclose(ax.get_xlim(), globe.get_xlim())
                        _, _, south, north = ax.get_extent(ccrs.PlateCarree())
                        np.testing.assert_allclose((south, north), (-60, 60), atol=1e-3)
                plt.close("all")
        # given map axes (as of plot_statistic_map)
        _, ax = plt.subplots(subplot_kw={"projection": ccrs.Robinson(180)})
        create_map((-180, -60, 180, 60), ax=ax, coastlines=False)
        self.assertGreater(np.ptp(ax.get_xlim()), 3e7)
        # polar maps, around the pole
        for center in (None, (180, 0), (90, 0), (-170, 0)):
            for extent in (None, (-180, 60, 180, 90), shapely.box(-180, 60, 180, 90)):
                ax = _map(extent=extent, projection="north_polar", center=center)
                west, east = ax.get_xlim()
                self.assertGreater(east - west, 1e6)
                np.testing.assert_allclose(west, -east)
                np.testing.assert_allclose(ax.get_ylim(), ax.get_xlim())

    def test_extents_across_antimeridian(self):
        split = shapely.MultiPolygon(
            [shapely.box(170, -10, 180, 10), shapely.box(-180, -10, -170, 10)]
        )
        extents = (
            (170, -10, 190, 10),
            (170, -10, -170, 10),
            (-190, -10, -170, 10),
            split,
            gpd.GeoSeries([split], crs="EPSG:4326"),
            gpd.GeoDataFrame(geometry=[split], crs="EPSG:4326").to_crs("EPSG:3832"),
            # a region drawn across the antimeridian, not split
            shapely.box(170, -10, 190, 10),
            # parts beside one another across it, and a point at 180 degrees
            gpd.GeoSeries(
                [
                    shapely.box(170, -10, 175, 10),
                    shapely.box(-175, -10, -170, 10),
                    shapely.Point(180, 0),
                ]
            ),
        )
        for projection in ("plate_carree", "robinson"):
            for center in (None, (180, 0)):
                for extent in extents:
                    with self.subTest(
                        projection=projection, center=center, extent=extent
                    ):
                        ax = _map(extent=extent, projection=projection, center=center)
                        # centered on the region, and framing it
                        np.testing.assert_allclose(
                            ax.get_extent(ccrs.PlateCarree(180)),
                            (-10, 10, -10, 10),
                            atol=1e-3,
                        )
                plt.close("all")
        # with a margin across the antimeridian
        ax = _map(extent=split, pad=5)
        np.testing.assert_allclose(
            ax.get_extent(ccrs.PlateCarree(180)), (-15, 15, -15, 15), atol=1e-6
        )
        # a margin across the edge of the map is cut at its edge
        ax = _map(extent=shapely.box(170, 0, 180, 10), pad=5)
        np.testing.assert_allclose(
            ax.get_extent(ccrs.PlateCarree()), (165, 180, -5, 15), atol=1e-6
        )
        # a polar map across the antimeridian
        ax = _map(extent=(170, 60, 190, 80), projection="north_polar")
        west, east, south, north = ax.get_extent(ccrs.PlateCarree(180))
        self.assertTrue(west <= -10 and east >= 10 and south <= 60 and north >= 80)
        self.assertLess(east - west, 90)

    def test_extent_across_edge_of_map(self):
        for projection in ("plate_carree", "robinson"):
            globe = _map(projection=projection)
            with self.assertWarnsRegex(UserWarning, "edge of the map"):
                ax = _map(
                    extent=(170, -10, 190, 10), projection=projection, center=(0, 0)
                )
            np.testing.assert_allclose(ax.get_xlim(), globe.get_xlim())
            _, _, south, north = ax.get_extent(ccrs.PlateCarree())
            np.testing.assert_allclose((south, north), (-10, 10), atol=1e-3)

    def test_given_axes(self):
        _, ax = plt.subplots(subplot_kw={"projection": ccrs.Robinson()})
        self.assertIs(create_map(ax=ax, coastlines=False, title="Map"), ax)
        self.assertEqual(ax.get_title(), "Map")
        _, plain = plt.subplots()
        with self.assertRaisesRegex(ValueError, "map axes"):
            create_map(ax=plain)

    def test_features(self):
        """
        Test that a map has only the features asked for (without drawing them,
        which downloads their data).
        """
        names = {
            "land": ["land"],
            "borders": ["admin_0_boundary_lines_land"],
            "rivers": ["lakes", "rivers_lake_centerlines"],
        }
        for option, expected in names.items():
            ax = _map()
            with unittest.mock.patch.object(type(ax), "add_feature") as add_feature:
                create_map(ax=ax, coastlines=False)
                add_feature.assert_not_called()
                create_map(ax=ax, coastlines=False, **{option: True})
            features = [call.args[0] for call in add_feature.call_args_list]
            self.assertEqual([feature.name for feature in features], expected)
        # lakes are filled and rivers drawn in the color of water
        self.assertEqual(add_feature.call_args_list[0].kwargs["facecolor"], WATER)
        self.assertEqual(add_feature.call_args_list[1].kwargs["edgecolor"], WATER)
        # below the results drawn on the map
        for call in add_feature.call_args_list:
            self.assertEqual(call.kwargs["zorder"], 0)

    def test_usgs_hydrography_extent(self):
        """
        Test that the USGS hydrography is drawn for maps 1 degree across,
        whatever the rounding of their padded bounds, and not for larger ones.
        """
        empty = gpd.GeoDataFrame(geometry=[], crs="EPSG:4326")
        with unittest.mock.patch(
            "tatc.visualization.maps._read_hydrography", return_value=empty
        ) as read:
            # 1.0000000000000142 degrees across when padded
            extent = (-124.9, 33.5, -124.1, 34.3)
            create_map(extent, pad=0.1, ax=_map(), rivers="usgs")
            self.assertEqual(read.call_count, 2)
            with self.assertRaisesRegex(ValueError, "at most 1 degree across"):
                create_map((-125, 33.5, -123.999, 34), ax=_map(), rivers="usgs")
            self.assertEqual(read.call_count, 2)

    def test_usgs_hydrography(self):
        """
        Test that the USGS hydrography of a local map is read (without
        connecting to the service, following its pages) and drawn as water,
        and that it is refused for a large map, an unknown source, or an error
        of the service.
        """

        def line(i):
            coordinates = [[-88.0 + i / 100, 43.0], [-88.0 + i / 100, 43.01]]
            return {
                "type": "Feature",
                "geometry": {"type": "LineString", "coordinates": coordinates},
                "properties": {"featuretype": 1},
            }

        lake = {
            "type": "Feature",
            "geometry": shapely.geometry.mapping(shapely.box(-88, 43, -87.99, 43.01)),
            "properties": {"featuretype": 3},
        }

        def respond(url, timeout):
            del timeout
            query = urllib.parse.parse_qs(urllib.parse.urlsplit(url).query)
            if "/60/" in url:
                page = {"features": [lake]}
            elif query["resultOffset"] == ["0"]:
                self.assertEqual(query["where"], ["featuretype IN (1, 2, 4)"])
                page = {"features": [line(0), line(1)], "exceededTransferLimit": True}
            else:
                self.assertEqual(query["resultOffset"], ["2"])
                page = {"features": [line(2)]}
            return io.BytesIO(json.dumps(page).encode())

        _read_hydrography.cache_clear()
        self.addCleanup(_read_hydrography.cache_clear)
        ax = _map()
        with (
            unittest.mock.patch("urllib.request.urlopen", side_effect=respond) as get,
            unittest.mock.patch.object(type(ax), "add_geometries") as add,
        ):
            create_map((-88.1, 42.95, -87.9, 43.1), ax=ax, rivers="usgs")
            self.assertEqual(get.call_count, 3)
            # the hydrography of an extent is read once
            create_map((-88.1, 42.95, -87.9, 43.1), ax=ax, rivers="usgs")
            self.assertEqual(get.call_count, 3)
        bodies, lines = (call.args[0] for call in add.call_args_list[:2])
        self.assertEqual((len(bodies), len(lines)), (1, 3))
        self.assertEqual(add.call_args_list[0].kwargs["facecolor"], WATER)
        self.assertEqual(add.call_args_list[1].kwargs["edgecolor"], WATER)
        # below the results drawn on the map
        for call in add.call_args_list:
            self.assertEqual(call.kwargs["zorder"], 0)
        with self.assertRaisesRegex(ValueError, "at most 1 degree across"):
            create_map((-90, 40, -88, 42), ax=_map(), rivers="usgs")
        with self.assertRaisesRegex(ValueError, "needs an extent"):
            create_map(ax=_map(), rivers="usgs")
        with self.assertRaisesRegex(ValueError, "rivers must be"):
            create_map(ax=_map(), rivers="nhd")
        error = io.BytesIO(json.dumps({"error": {"message": "busy"}}).encode())
        with (
            unittest.mock.patch("urllib.request.urlopen", return_value=error),
            self.assertRaisesRegex(RuntimeError, "busy"),
        ):
            create_map((-89.1, 42.95, -88.9, 43.1), ax=_map(), rivers="usgs")

    def test_usgs_hydrography_retries(self):
        """
        Test that the USGS hydrography is read again after the service is busy
        or times out, at most twice, and not after other errors.
        """

        def status(code):
            return urllib.error.HTTPError("url", code, "status", None, None)

        def body(page):
            return io.BytesIO(json.dumps(page).encode())

        busy = {"error": {"code": 503, "message": "busy"}}
        lake = {
            "type": "Feature",
            "geometry": shapely.geometry.mapping(shapely.box(-88, 43, -87.99, 43.01)),
            "properties": {"featuretype": 3},
        }
        cases = [
            # (responses, expected sleeps, features read or error raised)
            ([status(504), body(busy), body({"features": [lake]})], [2.0, 4.0], 1),
            ([urllib.error.URLError(TimeoutError()), body({"features": []})], [2.0], 0),
            ([TimeoutError(), body({"features": []})], [2.0], 0),
            ([status(504)] * 3, [2.0, 4.0], urllib.error.HTTPError),
            ([body(busy) for _ in range(3)], [2.0, 4.0], RuntimeError),
            ([status(404)], [], urllib.error.HTTPError),
            ([urllib.error.URLError("no host")], [], urllib.error.URLError),
        ]
        for responses, sleeps, outcome in cases:
            _read_hydrography.cache_clear()
            with (
                self.subTest(responses=responses),
                unittest.mock.patch("urllib.request.urlopen", side_effect=responses),
                unittest.mock.patch("time.sleep") as sleep,
            ):
                if isinstance(outcome, int):
                    frame = _read_hydrography(60, (-88.1, 42.95, -87.9, 43.1), "1=1")
                    self.assertEqual(len(frame), outcome)
                else:
                    with self.assertRaises(outcome):
                        _read_hydrography(60, (-88.1, 42.95, -87.9, 43.1), "1=1")
                self.assertEqual([c.args[0] for c in sleep.call_args_list], sleeps)
        _read_hydrography.cache_clear()

    def test_gridlines(self):
        """
        Test that a map has labeled gridlines if asked for.
        """
        ax = _map()
        with unittest.mock.patch.object(type(ax), "gridlines") as gridlines:
            create_map(ax=ax, coastlines=False)
            gridlines.assert_not_called()
            create_map(ax=ax, coastlines=False, gridlines=True)
        self.assertEqual(gridlines.call_args.kwargs["draw_labels"], ["bottom", "left"])


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestProjection(unittest.TestCase):
    """
    Unit tests for the projection of geometries onto maps.
    """

    def test_points_beyond_horizon(self):
        ortho = get_projection("orthographic", (0, 0))
        projected = _project_geometries(
            [shapely.Point(10, 10), shapely.Point(180, 0), None], ortho
        )
        self.assertFalse(projected[0].is_empty)
        self.assertTrue(projected[1].is_empty)
        self.assertTrue(projected[2].is_empty)

    def test_polygon_cut_at_edge(self):
        # the edge of a map centered on 110 W is at 70 E
        robinson = get_projection("robinson", (-110, 0))
        (projected,) = _project_geometries([shapely.box(60, -10, 80, 10)], robinson)
        self.assertEqual(len(shapely.get_parts(projected)), 2)

    def test_polygon_without_area(self):
        robinson = get_projection("robinson")
        flat = shapely.Polygon([(0, 0), (10, 0), (20, 0)])
        (projected,) = _project_geometries([flat], robinson)
        self.assertTrue(projected.is_empty)

    def test_longitudes_and_latitudes_as_given(self):
        geometries = [shapely.Point(1, 2, 3)]
        (projected,) = _project_geometries(geometries, ccrs.PlateCarree())
        self.assertEqual(projected, shapely.Point(1, 2))


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestPlotMap(unittest.TestCase):
    """
    Unit tests for maps of results.
    """

    def setUp(self):
        self.results = gpd.GeoDataFrame(
            {
                "satellite": ["A", "B", "A", "B"],
                "revisit": pd.to_timedelta([1, 2, 4, None], unit="h"),
                "samples": [3, 2, 1, 0],
            },
            geometry=shapely.points([(0, 0), (10, 10), (20, 20), (30, 30)]),
            crs="EPSG:4326",
        )

    def tearDown(self):
        plt.close("all")

    def test_values_with_colorbar(self):
        ax = plot_map(self.results, "revisit", ax=_map())
        figure = ax.figure
        self.assertEqual(len(figure.axes), 2)
        self.assertEqual(figure.axes[1].get_xlabel(), "Revisit (hr)")
        # the target without a revisit, in the legend
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["No value"])
        colors = np.concatenate(
            [collection.get_facecolor() for collection in ax.collections]
        )
        self.assertEqual(len(colors), 4)
        self.assertTrue(
            np.any(
                np.all(np.isclose(colors, matplotlib.colors.to_rgba(MISSING)), axis=1)
            )
        )
        figure.canvas.draw()

    def test_values_in_minutes(self):
        ax = plot_map(
            self.results, "revisit", unit=timedelta(minutes=1), vmin=0, ax=_map()
        )
        colorbar = ax.figure.axes[1]
        self.assertEqual(colorbar.get_xlabel(), "Revisit (min)")
        self.assertEqual(colorbar.get_xlim(), (0, 240))

    def test_groups(self):
        ax = plot_map(
            self.results,
            by="satellite",
            names={"A": "Alpha"},
            ax=_map(projection="robinson"),
        )
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["Alpha", "B"])
        self.assertEqual(len(ax.figure.axes), 1)
        ax.figure.canvas.draw()

    def test_colors_by_group(self):
        ax = plot_map(
            self.results, by="satellite", colors={"A": "red", "B": "blue"}, ax=_map()
        )
        handles = ax.get_legend().legend_handles
        self.assertEqual(handles[0].get_color(), "red")
        with self.assertRaisesRegex(ValueError, "no color"):
            plot_map(self.results, by="satellite", colors={"A": "red"}, ax=_map())

    def test_one_color(self):
        ax = plot_map(self.results.geometry, ax=_map())
        self.assertIsNone(ax.get_legend())
        np.testing.assert_allclose(
            ax.collections[0].get_facecolor()[0], matplotlib.colors.to_rgba(COLORS[0])
        )

    def test_errors(self):
        with self.assertRaisesRegex(ValueError, "not both"):
            plot_map(self.results, "revisit", by="satellite", ax=_map())
        with self.assertRaisesRegex(ValueError, "no column"):
            plot_map(self.results, "latency", ax=_map())
        _, plain = plt.subplots()
        with self.assertRaisesRegex(ValueError, "map axes"):
            plot_map(self.results, ax=plain)


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestPlotTrack(unittest.TestCase):
    """
    Unit tests for maps of tracks.
    """

    def tearDown(self):
        plt.close("all")

    def test_split_at_antimeridian(self):
        lines = _split_track(
            np.array([170.0, 178.0, -178.0, -170.0]),
            np.array([0.0, 2.0, 4.0, 6.0]),
            np.zeros(4, dtype=bool),
        )
        self.assertEqual(len(lines), 2)
        np.testing.assert_allclose(lines[0][-1], (180, 3))
        np.testing.assert_allclose(lines[1][0], (-180, 3))

    def test_split_at_breaks(self):
        lines = _split_track(
            np.array([0.0, 1.0, 2.0, 3.0]),
            np.array([0.0, 1.0, 2.0, 3.0]),
            np.array([False, False, True, False]),
        )
        self.assertEqual([len(line) for line in lines], [2, 2])

    def test_tracks_of_platforms(self):
        times = [START + timedelta(minutes=k) for k in (0, 1, 2, 10, 11)]
        track = gpd.GeoDataFrame(
            {"time": times * 2, "satellite": ["A"] * 5 + ["B"] * 5},
            geometry=shapely.points(
                [(0, 0), (1, 1), (2, 2), (3, 3), (4, 4)]
                + [(170, 0), (175, 0), (-179, 0), (-170, 0), (-165, 0)]
            ),
        )
        ax = plot_track(track, ax=_map())
        # A: broken at the gap of 8 minutes; B: at the gap and the antimeridian
        self.assertEqual(len(ax.lines), 5)
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "B"])
        ax = plot_track(
            track[track.satellite == "B"],
            by=None,
            max_gap=timedelta(hours=1),
            ax=_map(),
            color="k",
        )
        self.assertEqual(len(ax.lines), 2)
        self.assertEqual({line.get_color() for line in ax.lines}, {"k"})

    def test_errors(self):
        with self.assertRaisesRegex(ValueError, "no time"):
            plot_track(gpd.GeoDataFrame(geometry=[shapely.Point(0, 0)]), ax=_map())

    def test_missing_positions(self):
        """
        Test that a platform without positions has no line, nor does one with
        one position.
        """
        track = gpd.GeoDataFrame(
            {
                "time": [START + timedelta(minutes=k) for k in range(2)] * 2,
                "satellite": ["A", "A", "B", "B"],
            },
            geometry=[shapely.Point(0, 0), shapely.Point(1, 1), None, shapely.Point()],
        )
        ax = plot_track(track, ax=_map())
        self.assertEqual(len(ax.lines), 1)


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestPlotLayers(unittest.TestCase):
    """
    Unit tests for maps of stations, fields, densities, and azimuths.
    """

    def tearDown(self):
        plt.close("all")

    def test_stations(self):
        stations = [
            GroundStation(name="Svalbard", latitude=78.2, longitude=15.4),
            GroundStation(name="McMurdo", latitude=-77.8, longitude=166.7),
        ]
        ax = plot_stations(stations, ax=_map())
        self.assertEqual(len(ax.lines[0].get_xdata()), 2)
        self.assertEqual(
            [text.get_text() for text in ax.texts], ["Svalbard", "McMurdo"]
        )
        frame = gpd.GeoDataFrame(
            {"name": ["X"]}, geometry=[shapely.Point(0, 0)], crs="EPSG:4326"
        )
        ax = plot_stations(frame, labels=False, ax=_map())
        self.assertEqual(len(ax.texts), 0)

    def test_field(self):
        longitudes = np.arange(0.5, 360, 1.0)
        latitudes = np.arange(-89.5, 90, 1.0)
        values = np.tile(longitudes, (len(latitudes), 1))
        ax = plot_field(
            values,
            longitudes,
            latitudes,
            within=gpd.GeoSeries([shapely.box(-10, -10, 10, 10)]),
            ax=_map(),
            label="Longitude",
        )
        mesh = ax.collections[0].get_array()
        shown = mesh.compressed()
        self.assertEqual(len(shown), 20 * 20)
        # longitudes of [0, 360), in order from -180 degrees
        self.assertEqual(set(np.floor(shown)), set(np.r_[0.0:10, 350:360]))
        self.assertEqual(ax.figure.axes[1].get_xlabel(), "Longitude")
        with self.assertRaisesRegex(ValueError, "longitudes and latitudes"):
            plot_field(values, ax=_map())
        with self.assertRaisesRegex(ValueError, "each latitude"):
            plot_field(values.T, longitudes, latitudes, ax=_map())

    def test_field_of_data_array(self):
        try:
            import xarray as xr  # pylint: disable=import-outside-toplevel
        except ImportError:  # pragma: no cover
            self.skipTest("requires xarray")
        field = xr.DataArray(
            np.ones((3, 4, 2)),
            coords={"lat": [-1, 0, 1], "lon": [0, 1, 2, 3], "time": [0, 1]},
            dims=("lat", "lon", "time"),
            name="lwtup",
        )
        with self.assertRaisesRegex(ValueError, "besides"):
            plot_field(field, ax=_map())
        ax = plot_field(field.isel(time=0).transpose("lon", "lat"), ax=_map())
        self.assertEqual(ax.collections[0].get_array().shape, (3, 4))
        self.assertEqual(ax.figure.axes[1].get_xlabel(), "lwtup")

    def test_density(self):
        observations = gpd.GeoDataFrame(
            {"position": shapely.points([(1, 1), (2, 2), (-178, 50), (182, 50)])},
            geometry=[shapely.MultiPoint([(0, 0), (9, 9)])] * 4,
        )
        ax = plot_density(observations, cell_size=10, ax=_map())
        density = ax.collections[0].get_array()
        self.assertEqual(density.shape, (18, 36))
        self.assertEqual(density.sum(), 4)
        self.assertEqual(density.max(), 2)
        ax = plot_density(
            observations, cell_size=10, duration=timedelta(days=2), ax=_map()
        )
        self.assertEqual(ax.collections[0].get_array().sum(), 2)
        self.assertEqual(ax.figure.axes[1].get_xlabel(), "Samples per day")
        with self.assertRaisesRegex(ValueError, "cell_size"):
            plot_density(observations, cell_size=0, ax=_map())

    def test_azimuths(self):
        observations = gpd.GeoDataFrame(
            {
                "tp_tx_azimuth": [0.0, 90.0, np.nan],
                "is_rising": [1.0, 0.0, 1.0],
            },
            geometry=shapely.points([(0, 0), (10, 10), (20, 20)]),
        )
        ax = plot_azimuths(observations, ax=_map())
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["Setting", "Rising"])
        self.assertEqual(sum(len(q.U) for q in ax.collections), 2)
        ax.figure.canvas.draw()
        with self.assertRaisesRegex(ValueError, "no column"):
            plot_azimuths(observations, "azimuth", ax=_map())


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestEdgeCases(unittest.TestCase):
    """
    Unit tests of maps of results of different kinds and edge cases.
    """

    def tearDown(self):
        plt.close("all")

    def test_invalid_polygon(self):
        # repaired, a collection of a multipolygon and a line
        bowtie = shapely.Polygon(
            [(0, 0), (2, 2), (2, 0), (0, 2), (0, 0), (0, 3), (0, 0)]
        )
        (projected,) = _project_geometries([bowtie], get_projection("robinson"))
        self.assertFalse(projected.is_empty)
        self.assertEqual(len(shapely.get_parts(projected)), 2)
        ax = plot_map(gpd.GeoSeries([bowtie]), ax=_map(projection="robinson"))
        ax.figure.canvas.draw()

    def test_positions_of_concatenated_results(self):
        soundings = gpd.GeoDataFrame(
            {"position": [shapely.Point(10, 10)], "tp_tx_azimuth": [0.0]},
            geometry=[shapely.MultiPoint([(9, 9), (11, 11)])],
        )
        points = gpd.GeoDataFrame(
            {"tp_tx_azimuth": [90.0]}, geometry=[shapely.Point(-20, 5)]
        )
        both = pd.concat([soundings, points], ignore_index=True)
        self.assertTrue(pd.isna(both["position"].iloc[1]))
        longitudes, latitudes = _positions(both)
        np.testing.assert_allclose(longitudes, [10, -20])
        np.testing.assert_allclose(latitudes, [10, 5])
        ax = plot_density(both, cell_size=10, ax=_map())
        self.assertEqual(ax.collections[0].get_array().sum(), 2)
        ax = plot_azimuths(both, by=None, ax=_map())
        self.assertEqual(len(ax.collections[0].U), 2)

    def test_density_of_uneven_cells(self):
        observations = gpd.GeoDataFrame(
            geometry=shapely.points([(178, 0), (-179, 89.5), (0, -90)])
        )
        ax = plot_density(observations, cell_size=7, ax=_map())
        density = ax.collections[0].get_array()
        self.assertEqual(density.sum(), 3)
        # 52 cells of longitude (the last of 3 degrees) and 26 of latitude
        self.assertEqual(density.shape, (26, 52))
        with self.assertRaisesRegex(ValueError, "latitudes"):
            plot_density(observations, latitudes=(10, -10), ax=_map())

    def test_track_with_repeated_times(self):
        times = [START + timedelta(minutes=k) for k in range(5)]
        track = gpd.GeoDataFrame(
            {"time": times + times},
            geometry=shapely.points([(k, 0) for k in range(5)] * 2),
        )
        ax = plot_track(track, by=None, ax=_map())
        self.assertEqual(len(ax.lines), 1)

    def test_groups_without_values(self):
        results = gpd.GeoDataFrame(
            {"satellite": ["A", None, "B"], "tp_tx_azimuth": [0.0, 0.0, 0.0]},
            geometry=shapely.points([(0, 0), (10, 10), (20, 20)]),
        )
        ax = plot_map(results, by="satellite", ax=_map())
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "B", "No value"])
        self.assertEqual(sum(len(c.get_offsets()) for c in ax.collections), 3)
        ax = plot_azimuths(results, by="satellite", ax=_map())
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "B", "No value"])
        track = results.assign(time=[START + timedelta(minutes=k) for k in range(3)])
        later = track.assign(time=track.time + timedelta(minutes=1))
        ax = plot_track(pd.concat([track, later]), ax=_map())
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["A", "B", "No value"])

    def test_color_with_values_or_groups(self):
        results = gpd.GeoDataFrame(
            {"value": [1.0], "satellite": ["A"]}, geometry=[shapely.Point(0, 0)]
        )
        for options in ({"column": "value"}, {"by": "satellite"}):
            with self.assertRaisesRegex(ValueError, "color"):
                plot_map(results, ax=_map(), color="k", **options)
        ax = plot_map(results, ax=_map(), color="k")
        np.testing.assert_allclose(ax.collections[0].get_facecolor()[0], (0, 0, 0, 1))

    def test_azimuths_on_the_ground(self):
        observations = gpd.GeoDataFrame(
            {"tp_tx_azimuth": [45.0]}, geometry=[shapely.Point(0, 60)]
        )
        projection = get_projection("north_polar")
        ax = plot_azimuths(observations, by=None, ax=_map(projection=projection))
        quiver = ax.collections[0]
        # the arrow, on the map, along the geodesic toward 45 degrees
        longitude, latitude, _ = Geod(ellps="WGS84").fwd(0, 60, 45, 1000)
        start = projection.transform_point(0, 60, ccrs.PlateCarree())
        end = projection.transform_point(longitude, latitude, ccrs.PlateCarree())
        expected = np.degrees(np.arctan2(end[1] - start[1], end[0] - start[0]))
        angle = np.degrees(np.arctan2(quiver.V[0], quiver.U[0]))
        self.assertAlmostEqual(angle, expected, delta=0.5)
        np.testing.assert_allclose(np.hypot(quiver.U, quiver.V), 1)


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestProjectedResults(unittest.TestCase):
    """
    Unit tests of maps of results in projected coordinate systems, and of
    arguments checked before a map is made.
    """

    def tearDown(self):
        plt.close("all")

    def test_layers_of_projected_results(self):
        times = [START + timedelta(minutes=k) for k in range(3)]
        points = gpd.GeoDataFrame(
            {"time": times, "tp_tx_azimuth": [0.0] * 3, "name": ["a", "b", "c"]},
            geometry=shapely.points([(10, 5), (12, 6), (14, 7)]),
            crs="EPSG:4326",
        )
        mercator = points.to_crs("EPSG:3857")
        longitudes, latitudes = _positions(mercator)
        np.testing.assert_allclose(longitudes, [10, 12, 14])
        np.testing.assert_allclose(latitudes, [5, 6, 7])
        ax = plot_track(mercator, by=None, ax=_map())
        np.testing.assert_allclose(ax.lines[0].get_xdata(), [10, 12, 14])
        ax = plot_density(mercator, cell_size=10, ax=_map())
        self.assertEqual(ax.collections[0].get_array().sum(), 3)
        ax = plot_stations(mercator, ax=_map())
        np.testing.assert_allclose(ax.lines[0].get_xdata(), [10, 12, 14])
        longitudes = np.arange(-179.5, 180, 1.0)
        latitudes = np.arange(-89.5, 90, 1.0)
        values = np.ones((len(latitudes), len(longitudes)))
        region = gpd.GeoSeries([shapely.box(0, 0, 10, 10)], crs="EPSG:4326")
        ax = plot_field(
            values, longitudes, latitudes, within=region.to_crs("EPSG:3857"), ax=_map()
        )
        self.assertEqual(len(ax.collections[0].get_array().compressed()), 100)

    def test_curvilinear_field_beyond_180(self):
        longitudes, latitudes = np.meshgrid(
            np.arange(0.5, 360, 1.0), np.arange(-89.5, 90, 1.0)
        )
        values = np.ones(longitudes.shape)
        region = shapely.box(-120, 30, -110, 40)  # 240 to 250 degrees east
        ax = plot_field(values, longitudes, latitudes, within=[region], ax=_map())
        self.assertEqual(len(ax.collections[0].get_array().compressed()), 100)

    def test_legend_of_shown_lines(self):
        lines = gpd.GeoDataFrame(
            {"satellite": ["A", "B"], "value": [1.0, np.nan]},
            geometry=[
                shapely.LineString([(0, 0), (10, 10)]),
                shapely.LineString([(170, 0), (175, 10)]),  # beyond the horizon
            ],
        )
        ortho = get_projection("orthographic", (0, 0))
        ax = plot_map(lines, by="satellite", ax=_map(projection=ortho))
        handles = ax.get_legend().legend_handles
        self.assertTrue(all(isinstance(h, matplotlib.lines.Line2D) for h in handles))
        ax = plot_map(lines, "value", ax=_map(projection=ortho))
        self.assertIsNone(ax.get_legend())

    def test_values_of_a_column_of_groups(self):
        results = gpd.GeoDataFrame(
            {"satellite": ["A", "B"]}, geometry=shapely.points([(0, 0), (1, 1)])
        )
        with self.assertRaisesRegex(ValueError, "by"):
            plot_map(results, "satellite", ax=_map())

    def test_no_map_for_invalid_arguments(self):
        results = gpd.GeoDataFrame({"satellite": ["A"]}, geometry=[shapely.Point(0, 0)])
        figures = plt.get_fignums()
        for plot, arguments in (
            (plot_track, {}),
            (plot_azimuths, {}),
            (plot_density, {"latitudes": (10, -10)}),
            (plot_map, {"column": "satellite"}),
            (plot_field, {"field": np.ones(3)}),
        ):
            with self.assertRaises(ValueError):
                if plot is plot_field:
                    plot(arguments["field"], [0], [0])
                else:
                    plot(results, **arguments)
        self.assertEqual(plt.get_fignums(), figures)


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestLegendsAndColors(unittest.TestCase):
    """
    Unit tests of the legends and colors of layers, and of fields beyond 180
    degrees.
    """

    def tearDown(self):
        plt.close("all")

    def _labels(self, ax):
        return [text.get_text() for text in ax.get_legend().get_texts()]

    def test_named_layers(self):
        results = gpd.GeoDataFrame(
            {"satellite": ["A", "B"]}, geometry=shapely.points([(0, 0), (1, 1)])
        )
        region = gpd.GeoSeries([shapely.box(-10, -10, 10, 10)])
        ax = plot_map(results, by="satellite", ax=_map())
        plot_map(region, ax=ax, name="Region", facecolor="none", edgecolor="k")
        plot_stations(
            [GroundStation(name="X", latitude=0, longitude=0)], name="Stations", ax=ax
        )
        track = gpd.GeoDataFrame(
            {"time": [START, START + timedelta(minutes=1)]},
            geometry=shapely.points([(0, 0), (1, 1)]),
        )
        plot_track(track, by=None, name="Track", ax=ax)
        plot_azimuths(
            results.assign(azimuth=[0.0, 90.0]),
            "azimuth",
            by=None,
            name="Azimuths",
            ax=ax,
        )
        self.assertEqual(
            self._labels(ax), ["A", "B", "Region", "Stations", "Track", "Azimuths"]
        )
        handles = ax.get_legend().legend_handles
        # the outline of the region
        self.assertEqual(handles[2].get_facecolor()[3], 0)
        # a second layer of the same name adds no entry
        plot_map(region, ax=ax, name="Region")
        self.assertEqual(len(self._labels(ax)), 6)
        ax = plot_map(results, ax=_map())
        self.assertIsNone(ax.get_legend())

    def test_outlines(self):
        region = gpd.GeoSeries([shapely.box(-10, -10, 10, 10)])
        ax = plot_map(region, facecolor="none", edgecolor="k", name="Region", ax=_map())
        collection = ax.collections[0]
        # no fill (matplotlib gives no colors of "none")
        self.assertTrue(np.all(collection.get_facecolor()[:, 3] == 0))
        np.testing.assert_allclose(collection.get_edgecolor()[0], (0, 0, 0, 1))
        self.assertEqual(ax.get_legend().legend_handles[0].get_facecolor()[3], 0)
        results = gpd.GeoDataFrame({"g": ["a"]}, geometry=region)
        with self.assertRaisesRegex(ValueError, "facecolor"):
            plot_map(results, by="g", facecolor="none", ax=_map())

    def test_other_geometries(self):
        # soundings at their positions, with the profiles of their geometry
        soundings = gpd.GeoDataFrame(
            {
                "position": gpd.GeoSeries(
                    shapely.points([(0, 60), (10, 70)]), crs="EPSG:4326"
                )
            },
            geometry=gpd.GeoSeries(
                [shapely.MultiPoint([(0, 59), (0, 61)])] * 2, crs="EPSG:4326"
            ),
        ).set_geometry("position")
        ax = _map()
        aspect = ax.get_aspect()
        plot_map(soundings, ax=ax)
        self.assertEqual(ax.get_aspect(), aspect)
        np.testing.assert_allclose(ax.collections[0].get_offsets(), [(0, 60), (10, 70)])

    def test_legend_background(self):
        results = gpd.GeoDataFrame(
            {"g": ["a", "b"]}, geometry=shapely.points([(0, 0), (1, 1)])
        )
        legend = plot_map(results, by="g", ax=_map()).get_legend()
        self.assertTrue(legend.get_frame_on())
        self.assertEqual(legend.get_frame().get_edgecolor()[3], 0)

    def test_track_of_one_color(self):
        times = [START, START + timedelta(minutes=1)]
        track = gpd.GeoDataFrame(
            {"time": times * 2, "satellite": ["A", "A", "B", "B"]},
            geometry=shapely.points([(0, 0), (1, 1), (5, 0), (6, 1)]),
        )
        ax = plot_track(track, color="k", ax=_map())
        self.assertIsNone(ax.get_legend())
        ax = plot_track(track, color="k", name="Tracks", ax=_map())
        self.assertEqual(self._labels(ax), ["Tracks"])

    def test_colors_without_groups(self):
        results = gpd.GeoDataFrame({"azimuth": [0.0]}, geometry=[shapely.Point(0, 0)])
        ax = plot_azimuths(results, "azimuth", by=None, colors={"a": "red"}, ax=_map())
        np.testing.assert_allclose(ax.collections[0].get_facecolor()[0], (1, 0, 0, 1))
        with self.assertRaisesRegex(ValueError, "at least one color"):
            plot_map(results, colors={}, ax=_map())
        with self.assertRaisesRegex(ValueError, "at least one color"):
            plot_map(results.assign(g=["a"]), by="g", colors=[], ax=_map())

    def test_stations_without_names(self):
        stations = gpd.GeoDataFrame(
            {"name": ["X", None]}, geometry=shapely.points([(0, 0), (1, 1)])
        )
        ax = plot_stations(stations, ax=_map())
        self.assertEqual([text.get_text() for text in ax.texts], ["X", ""])

    def test_regional_field_beyond_180(self):
        longitudes = np.arange(150.5, 250, 1.0)
        latitudes = np.arange(-9.5, 10, 1.0)
        values = np.tile(longitudes, (len(latitudes), 1))
        ax = plot_field(values, longitudes, latitudes, ax=_map(), colorbar=False)
        mesh = ax.collections[0]
        # the cells in place: of 150 to 250 degrees, without a jump
        np.testing.assert_allclose(mesh.get_array()[0, [0, -1]], [150.5, 249.5])
        ax.figure.canvas.draw()
        within = shapely.box(-120, -5, -115, 5)  # 240 to 245 degrees east
        ax = plot_field(
            values, longitudes, latitudes, within=[within], ax=_map(), colorbar=False
        )
        shown = ax.collections[0].get_array().compressed()
        self.assertEqual(len(shown), 50)
        self.assertTrue(np.all((shown > 240) & (shown < 245)))


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestStylesAndCoordinates(unittest.TestCase):
    """
    Unit tests of the short names of styles, and of coordinates of tracks
    and fields.
    """

    def tearDown(self):
        plt.close("all")

    def test_short_names_of_styles(self):
        cells = gpd.GeoDataFrame(
            {"value": [1.0, 2.0]},
            geometry=[shapely.box(0, 0, 1, 1), shapely.box(1, 0, 2, 1)],
        )
        ax = plot_map(cells, "value", ec="k", lw=2, ax=_map())
        collection = ax.collections[0]
        np.testing.assert_allclose(collection.get_edgecolor()[0], (0, 0, 0, 1))
        np.testing.assert_allclose(collection.get_linewidth()[0], 2)
        ax = plot_map(cells, fc="none", ec="k", ax=_map())
        self.assertTrue(np.all(ax.collections[0].get_facecolor()[:, 3] == 0))
        with self.assertRaisesRegex(ValueError, "same style"):
            plot_map(cells, lw=1, linewidth=2, ax=_map())
        track = gpd.GeoDataFrame(
            {"time": [START, START + timedelta(minutes=1)]},
            geometry=shapely.points([(0, 0), (1, 1)]),
        )
        ax = plot_track(track, by=None, lw=2, ls="--", ax=_map())
        self.assertEqual(ax.lines[0].get_linewidth(), 2)
        self.assertEqual(ax.lines[0].get_linestyle(), "--")

    def test_color_of_azimuths(self):
        observations = gpd.GeoDataFrame(
            {"tp_tx_azimuth": [0.0], "is_rising": [1.0]},
            geometry=[shapely.Point(0, 0)],
        )
        ax = plot_azimuths(observations, by=None, color="k", ax=_map())
        np.testing.assert_allclose(ax.collections[0].get_facecolor()[0], (0, 0, 0, 1))
        with self.assertRaisesRegex(ValueError, "color"):
            plot_azimuths(observations, color="k", ax=_map())
        with self.assertRaisesRegex(ValueError, "longitudes and latitudes"):
            plot_azimuths(
                observations, by=None, transform=ccrs.PlateCarree(), ax=_map()
            )

    def test_track_of_longitudes_beyond_180(self):
        track = gpd.GeoDataFrame(
            {"time": [START + timedelta(minutes=k) for k in range(3)]},
            geometry=shapely.points([(358, 0), (359, 0.5), (1, 1)]),
        )
        ax = plot_track(track, by=None, ax=_map())
        self.assertEqual(len(ax.lines), 1)
        np.testing.assert_allclose(ax.lines[0].get_xdata(), [-2, -1, 1])
        np.testing.assert_allclose(ax.lines[0].get_ydata(), [0, 0.5, 1])

    def test_fields_of_named_coordinates(self):
        try:
            import xarray as xr  # pylint: disable=import-outside-toplevel
        except ImportError:  # pragma: no cover
            self.skipTest("requires xarray")
        projected = xr.DataArray(
            np.ones((2, 3)),
            coords={"y": [0, 1e5], "x": [0, 1e5, 2e5]},
            dims=("y", "x"),
        )
        with self.assertRaisesRegex(ValueError, "in degrees"):
            plot_field(projected, ax=_map())
        # a curvilinear grid
        longitudes, latitudes = np.meshgrid([10.0, 11, 12], [20.0, 21])
        curvilinear = xr.DataArray(
            np.arange(6.0).reshape(2, 3),
            coords={"lon": (("y", "x"), longitudes), "lat": (("y", "x"), latitudes)},
            dims=("y", "x"),
        )
        ax = plot_field(curvilinear, ax=_map(), colorbar=False)
        np.testing.assert_allclose(
            ax.collections[0].get_array().ravel(), np.arange(6.0)
        )
        with self.assertRaisesRegex(ValueError, "besides"):
            plot_field(curvilinear.expand_dims(time=[0, 1]), ax=_map())


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestGeometriesOnMaps(unittest.TestCase):
    """
    Unit tests for the geometries of layers on maps: beyond 180 degrees of
    longitude, with holes, and projected at once or one at a time.
    """

    def tearDown(self):
        plt.close("all")

    def test_geometries_beyond_180(self):
        source = ccrs.PlateCarree()
        drawn = [
            shapely.box(170, -10, 190, 10),
            shapely.box(-200, -10, -170, 10),
            shapely.LineString([(170, 0), (190, 10)]),
            shapely.Point(200, 5),
            shapely.box(0, 0, 10, 10),
        ]
        projected = _project_geometries(drawn, source)
        self.assertTrue(
            projected[0].equals(
                shapely.MultiPolygon(
                    [shapely.box(170, -10, 180, 10), shapely.box(-180, -10, -170, 10)]
                )
            )
        )
        self.assertAlmostEqual(projected[1].area, 600)
        self.assertEqual(projected[2].bounds, (-180, 0, 180, 10))
        self.assertAlmostEqual(projected[2].length, drawn[2].length)
        self.assertEqual(projected[3], shapely.Point(-160, 5))
        self.assertEqual(projected[4], drawn[4])

    def test_collection_beyond_180(self):
        line = shapely.LineString([(181, 0), (185, 5)])
        projected = _project_geometries(
            [shapely.GeometryCollection([shapely.box(170, 0, 175, 5), line])],
            ccrs.PlateCarree(),
        )[0]
        self.assertEqual(projected.area, 25)
        self.assertEqual([part.geom_type for part in projected.geoms][1], "LineString")
        self.assertEqual(projected.geoms[1].bounds, (-179, 0, -175, 5))

    def test_hole_wound_as_exterior(self):
        ring = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
        polygon = shapely.Polygon(
            [(170 * x, 60 * y) for x, y in ring], [[(20 * x, 20 * y) for x, y in ring]]
        )
        # within the map, and cut at its edge
        for center in ((0, 0), (90, 0)):
            projection = get_projection("robinson", center)
            shown = shapely.Point(
                *projection.transform_point(0, 0, ccrs.PlateCarree())[:2]
            )
            projected = _project_geometries([polygon], projection)[0]
            self.assertGreater(projected.area, 0)
            self.assertFalse(projected.contains(shown))

    def test_projected_at_once(self):
        polygons = np.array(
            [
                shapely.box(west, south, west + 2, south + 2)
                for west in range(-180, 179, 20)
                for south in range(-80, 80, 20)
            ]
        )
        for name, center in (
            ("plate_carree", (150, 0)),
            ("robinson", (-110, 0)),
            ("equal_earth", None),
            ("mollweide", (30, 0)),
            ("orthographic", (-100, 40)),
            ("north_polar", None),
            ("south_polar", (45, 0)),
        ):
            with self.subTest(projection=name):
                projection = get_projection(name, center)
                done, projected = _project_polygons(polygons, projection)
                self.assertGreater(done.sum(), len(polygons) / 4)
                for polygon, once in zip(polygons[done][::7], projected[::7]):
                    # its edges by points 0.01 degrees apart
                    dense = shapely.get_coordinates(shapely.segmentize(polygon, 0.01))
                    exact = shapely.Polygon(
                        projection.transform_points(ccrs.PlateCarree(), *dense.T)[:, :2]
                    )
                    one = projection.project_geometry(polygon, ccrs.PlateCarree())
                    error, error_of_one = (
                        shape.symmetric_difference(exact).area / exact.area
                        for shape in (once, one)
                    )
                    self.assertLess(error, 0.06)
                    self.assertLessEqual(error, error_of_one + 1e-9)

    def test_orthographic_cap(self):
        ax = _map(extent=(-180, 60, 180, 90), projection="orthographic", center=(0, 90))
        radius = 6378137 * np.cos(np.radians(60))
        for low, high in (ax.get_xlim(), ax.get_ylim()):
            np.testing.assert_allclose((low, high), (-radius, radius), rtol=0.01)

    def test_order_of_bounds(self):
        for extent in ((0, 30, 20, 10), (0, np.nan, 20, 10)):
            with self.assertRaisesRegex(ValueError, "west, south, east"):
                _map(extent=extent)


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestValues(unittest.TestCase):
    """
    Unit tests for the values, groups, and names of layers.
    """

    def setUp(self):
        self.results = gpd.GeoDataFrame(
            {"x": [1.0, 100.0], "size": [4.0, 9.0]},
            geometry=shapely.points([(0, 0), (1, 1)]),
        )

    def tearDown(self):
        plt.close("all")

    def test_durations_as_objects(self):
        self.results["revisit"] = pd.Series([timedelta(hours=2), None], dtype=object)
        ax = plot_map(self.results, "revisit", ax=_map())
        self.assertEqual(ax.figure.axes[1].get_xlabel(), "Revisit (hr)")

    def test_names_of_columns(self):
        ax = plot_map(self.results.rename(columns={"x": 0}), 0, ax=_map())
        self.assertEqual(ax.figure.axes[1].get_xlabel(), "0")

    def test_sizes_by_column(self):
        ax = plot_map(self.results, markersize="size", ax=_map())
        np.testing.assert_allclose(ax.collections[0].get_sizes(), [4, 9])

    def test_order_of_categories(self):
        levels = pd.Categorical(["low", "high"], ["low", "mid", "high"], ordered=True)
        ax = plot_map(self.results.assign(level=levels), by="level", ax=_map())
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["low", "high"])

    def test_no_map_for_invalid_colors(self):
        results = self.results.assign(time=START, satellite="A", azimuth=0.0)
        figures = plt.get_fignums()
        for plot, arguments in (
            (plot_map, {"column": "x", "color": "r"}),
            (plot_map, {"by": "x", "colors": {5.0: "r"}}),
            (plot_track, {"colors": {"B": "r"}}),
            (plot_azimuths, {"column": "azimuth", "by": "x", "color": "r"}),
            (plot_azimuths, {"column": "azimuth", "by": "x", "colors": {5.0: "r"}}),
        ):
            with self.assertRaisesRegex(ValueError, "color"):
                plot(results, **arguments)
        self.assertEqual(plt.get_fignums(), figures)

    def test_values_not_on_a_logarithmic_scale(self):
        norm = LogNorm()
        ax = plot_map(self.results.assign(x=[0.0, 5.0]), "x", norm=norm, ax=_map())
        labels = [text.get_text() for text in ax.get_legend().get_texts()]
        self.assertEqual(labels, ["No value"])
        self.assertGreater(norm.vmin, 0)
        for value in (0.0, np.nan):
            norm = LogNorm()
            ax = plot_map(self.results.assign(x=value), "x", norm=norm, ax=_map())
            ax.figure.canvas.draw()
            self.assertFalse(norm.scaled())

    def test_one_color_of_groups(self):
        for by in (None, "x"):
            ax = plot_map(self.results, by=by, colors="tab:blue", ax=_map())
            for collection in ax.collections:
                np.testing.assert_allclose(
                    collection.get_facecolor()[0], to_rgba("tab:blue")
                )

    def test_not_rendered_by_layers(self):
        ax = _map()
        with unittest.mock.patch.object(
            type(ax.figure.canvas), "draw", autospec=True
        ) as draw:
            plot_map(self.results, by="x", ax=ax)
        draw.assert_not_called()
        self.assertNotIn("draw_idle", vars(ax.figure.canvas))

    def test_other_stations(self):
        for stations in (
            self.results.geometry,
            GroundStation(name="A", latitude=0, longitude=0),
        ):
            self.assertEqual(len(plot_stations(stations, ax=_map()).lines), 1)

    def test_results_without_positions(self):
        with self.assertRaisesRegex(ValueError, "no positions"):
            plot_density(pd.DataFrame({"x": [1]}), ax=_map())

    def test_stations_named_by_number(self):
        ax = plot_stations(self.results.assign(name=[1.0, np.nan]), ax=_map())
        self.assertEqual([text.get_text() for text in ax.texts], ["1.0", ""])


@unittest.skipIf(plt is None, "requires matplotlib and cartopy")
class TestFieldsWithin(unittest.TestCase):
    """
    Unit tests for fields within geometries.
    """

    def tearDown(self):
        plt.close("all")

    def _count(self, longitudes, latitudes, within) -> int:
        """The number of cells of a field shown within geometries."""
        ax = plot_field(
            np.ones((len(latitudes), len(longitudes))),
            longitudes,
            latitudes,
            within=within,
            colorbar=False,
            ax=_map(),
        )
        return ax.collections[0].get_array().count()

    def test_centers_on_boundaries(self):
        # a grid with nodes at the poles and the antimeridian
        longitudes, latitudes = np.arange(-180, 180, 45), np.linspace(-90, 90, 5)
        self.assertEqual(
            self._count(longitudes, latitudes, shapely.box(-180, -90, 180, 90)), 40
        )
        # at -180 degrees, within a part that ends at 180 degrees
        self.assertEqual(
            self._count(longitudes, latitudes, shapely.box(170, -10, 180, 10)), 1
        )

    def test_geometries_beyond_180(self):
        for longitudes in (np.arange(-175, 180, 10), np.arange(5, 360, 10)):
            for within in (
                shapely.box(160, -10, 200, 10),
                shapely.box(-200, -10, -160, 10),
            ):
                self.assertEqual(self._count(longitudes, [-5, 0, 5], within), 12)
        self.assertEqual(self._count([0, 10], [0, 10], shapely.Polygon()), 0)

    def test_masked_values(self):
        values = np.ma.masked_equal([[1.0, 1e20], [2.0, 3.0]], 1e20)
        ax = plot_field(values, [0, 1], [0, 1], ax=_map())
        self.assertEqual(ax.collections[0].get_array().count(), 3)
        self.assertEqual(ax.figure.axes[1].get_xlim(), (1, 3))
        with self.assertRaisesRegex(ValueError, "durations"):
            plot_field(np.ones((2, 2), "timedelta64[s]"), [0, 1], [0, 1], ax=_map())

    def test_missing_coordinates(self):
        # as beyond the disk of the Earth viewed from a geostationary orbit
        longitudes, latitudes = np.meshgrid(np.arange(5.0), np.arange(4.0))
        longitudes[0, :] = longitudes[2, 3:] = latitudes[3, 0] = np.nan
        ax = plot_field(np.ones((4, 5)), longitudes, latitudes, ax=_map())
        self.assertEqual(ax.collections[0].get_array().count(), 20 - 5 - 2 - 1)
        with self.assertRaisesRegex(ValueError, "no longitudes"):
            plot_field(np.ones((4, 5)), longitudes * np.nan, latitudes, ax=_map())

    def test_invalid_geometries(self):
        bow_tie = shapely.Polygon([(0, 0), (10, 10), (10, 0), (0, 10)])
        within = [bow_tie, shapely.box(3, 3, 8, 12), None]
        self.assertEqual(self._count([1, 5, 9], [2, 5], within), 5)

    def test_fields_without_coordinates(self):
        with self.assertRaisesRegex(ValueError, "each latitude"):
            plot_field(np.ones((3, 4)), np.ones((4, 3)), np.ones((4, 3)), ax=_map())
        try:
            import xarray as xr  # pylint: disable=import-outside-toplevel
        except ImportError:  # pragma: no cover
            self.skipTest("requires xarray")
        with self.assertRaisesRegex(ValueError, "no coordinate"):
            plot_field(xr.DataArray(np.ones((3, 4)), dims=("lat", "lon")), ax=_map())


if __name__ == "__main__":
    unittest.main()
