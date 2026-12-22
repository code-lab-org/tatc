"""
Tests of the coordinates of the places given to analyses: in coordinate
reference systems other than longitude and latitude, and across the
antimeridian.
"""

import importlib.util
import os
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import MultiPolygon, Point, Polygon, box

from tatc.analysis import (
    aggregate_observations,
    collect_feature_observations,
    collect_footprint_observations,
    collect_ground_track,
    collect_imaging_opportunities,
    collect_observations,
    collect_orbit_track,
    collect_region_observations,
    collect_sounding_observations,
    compare_binned_means,
    compute_event_responses,
    compute_sample_sizes,
    grid_observations,
    reduce_observations,
    sample_field,
    sample_profiles,
)
from tatc.schemas import CircularOrbit, LimbSounder, PointedInstrument, Satellite
from tatc.utils import split_polygon
from tatc.utils._polygons import split_drawn_polygon

HAS_XARRAY = importlib.util.find_spec("xarray") is not None
START = datetime(2024, 1, 1, tzinfo=timezone.utc)
END = START + timedelta(days=1)
MERCATOR = "EPSG:3857"

SATELLITE = Satellite(
    name="Test",
    orbit=CircularOrbit(altitude=600e3, inclination=97.8, epoch=START),
    instruments=[
        PointedInstrument(
            name="Imager",
            field_of_regard=100,
            cross_track_field_of_view=100,
            along_track_field_of_view=1,
            cross_track_pixels=100,
            along_track_pixels=1,
        )
    ],
)
TIMES = [START + timedelta(minutes=k) for k in range(24 * 60)]
PLACES = gpd.GeoDataFrame(
    {"onset": [START] * 3},
    geometry=[Point(20, 20), Point(-60, 40), Point(100, -30)],
    crs="EPSG:4326",
)
CELLS = gpd.GeoDataFrame(
    {"cell_id": [0, 1]},
    geometry=[box(-64, 36, -56, 44), box(16, 16, 24, 24)],
    crs="EPSG:4326",
)
# a region across the antimeridian: drawn beyond it, and split at it
BEYOND = box(170, -20, 190, 20)
SPLIT = MultiPolygon([box(170, -20, 180, 20), box(-180, -20, -170, 20)])


def _field():
    """A field that is the latitude plus a tenth of the level."""
    import xarray as xr  # pylint: disable=import-outside-toplevel

    latitude = np.arange(-90.0, 91.0, 5.0)
    longitude = np.arange(-180.0, 180.0, 5.0)
    level = np.array([0.0, 10.0])
    values = np.broadcast_to(
        (latitude[:, None] + level[None, :] / 10)[None, :, None, :],
        (3, len(latitude), len(longitude), 2),
    )
    return xr.DataArray(
        values,
        dims=("time", "lat", "lon", "level"),
        coords={
            "time": pd.date_range("2024-01-01", periods=3, freq="12h"),
            "lat": latitude,
            "lon": longitude,
            "level": level,
        },
        name="value",
    )


class TestProjectedInputs(unittest.TestCase):
    """
    Tests that places in another coordinate reference system give the results
    of the same places in longitude and latitude.
    """

    @classmethod
    def setUpClass(cls):
        cls.observations = collect_observations(PLACES, SATELLITE, START, END)

    def test_requests(self):
        """The targets of requested images are converted."""
        expected, found = (
            collect_imaging_opportunities(SATELLITE, requests, START, END)
            for requests in (PLACES, PLACES.to_crs(MERCATOR))
        )
        self.assertGreater(len(expected), 0)
        self.assertListEqual(list(found["request"]), list(expected["request"]))
        np.testing.assert_allclose(found.geometry.x, expected.geometry.x)

    def test_events(self):
        """Events match the observations of the same projected places."""
        projected = PLACES.to_crs(MERCATOR)
        found = compute_event_responses(
            collect_observations(projected, SATELLITE, START, END), projected
        )
        expected = compute_event_responses(self.observations, PLACES)
        self.assertGreater(expected["looks"].sum(), 0)
        self.assertListEqual(list(found["looks"]), list(expected["looks"]))

    def test_cells(self):
        """The cells of gridded observations are converted."""
        reduced = reduce_observations(aggregate_observations(self.observations))
        self._compare_cells(lambda cells: grid_observations(reduced, cells))

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_binned_cells(self):
        """The cells of binned means are converted."""
        samples = PLACES.assign(value=[1.0, 2.0, 3.0], time=pd.Timestamp(START))
        field = _field().isel(level=0)
        found, expected = self._compare_cells(
            lambda cells: compare_binned_means(samples, field, cells, START, END)
        )
        for column in ("true_mean", "cell_area"):
            np.testing.assert_allclose(found[column], expected[column])

    def _compare_cells(self, analyze):
        """Tests that projected cells have the samples of the cells in degrees."""
        expected = analyze(CELLS)
        found = analyze(CELLS.to_crs(MERCATOR))
        self.assertTrue((expected["samples"] > 0).all())
        self.assertEqual(found.crs, MERCATOR)
        self.assertListEqual(list(found.samples), list(expected.samples))
        return found, expected

    def test_masks(self):
        """The masks of tracks are converted."""
        for collect in (collect_orbit_track, collect_ground_track):
            with self.subTest(collect=collect.__name__):
                expected, frame, series = (
                    collect(SATELLITE, TIMES, mask=mask)
                    for mask in (
                        CELLS,
                        CELLS.to_crs(MERCATOR),
                        CELLS.geometry.to_crs(MERCATOR),
                    )
                )
                self.assertTrue(0 < len(expected) < len(TIMES))
                self.assertListEqual(list(frame.time), list(expected.time))
                self.assertListEqual(list(series.time), list(expected.time))

    def test_empty_masks(self):
        """Nothing is within an empty mask, whatever its type."""
        empty = CELLS.iloc[:0]
        for collect in (collect_orbit_track, collect_ground_track):
            for mask in (empty, empty.geometry, Polygon()):
                with self.subTest(collect=collect.__name__, mask=type(mask)):
                    self.assertEqual(len(collect(SATELLITE, TIMES[:60], mask=mask)), 0)

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_samples(self):
        """Fields are sampled at converted places, which are kept as given."""
        field = _field()
        places = PLACES.assign(time=pd.Timestamp(START))
        projected = places.to_crs(MERCATOR)
        for method in ("nearest", "linear"):
            with self.subTest(method=method):
                found = sample_field(projected, field.isel(level=0), method=method)
                np.testing.assert_allclose(found["value"], [20, 40, -30], atol=1e-6)
                self.assertEqual(found.crs, MERCATOR)
        expected, found = (
            sample_profiles(each, field)["value"] for each in (places, projected)
        )
        np.testing.assert_allclose(found, expected)


class TestAntimeridian(unittest.TestCase):
    """
    Tests that regions drawn beyond 180 degrees of longitude give the results
    of those split at the antimeridian, and are centered on it.
    """

    def test_soundings(self):
        """The soundings in a region are of both sides."""
        sounder = Satellite(
            name="Test",
            orbit=CircularOrbit(altitude=600e3, inclination=72, epoch=START),
            instruments=[
                LimbSounder(
                    name="Limb",
                    scan_azimuth=180,
                    scan_elevations=[10e3, 60e3],
                    scan_duration=timedelta(seconds=30),
                )
            ],
        )
        beyond, split = (
            collect_sounding_observations(region, sounder, START, END, radius=1e5)
            for region in (BEYOND, SPLIT)
        )
        self.assertListEqual(list(beyond.epoch), list(split.epoch))
        self.assertTrue((beyond.geometry.x > 0).any())
        self.assertTrue((beyond.geometry.x < 0).any())

    def test_orbit_track(self):
        """An orbit track is masked to both sides."""
        beyond, split = (
            collect_orbit_track(SATELLITE, TIMES, mask=mask) for mask in (BEYOND, SPLIT)
        )
        self.assertGreater(len(split), 0)
        self.assertListEqual(list(beyond.time), list(split.time))

    def test_wide_mask(self):
        """
        A mask of an orbit track of more than 180 degrees of longitude is as
        drawn, rather than its complement across the antimeridian.
        """
        with self.assertWarnsRegex(UserWarning, "taken as drawn"):
            found = collect_orbit_track(SATELLITE, TIMES, mask=box(-150, -20, 150, 20))
        track = collect_orbit_track(SATELLITE, TIMES)
        inside = (track.geometry.x.abs() < 150) & (track.geometry.y.abs() < 20)
        self.assertGreater(inside.sum(), 0)
        self.assertListEqual(list(found.time), list(track.time[inside]))

    def test_features(self):
        """
        A feature is viewed on both sides, from a satellite above the horizon
        of the center of the viewed part.
        """
        times = [START + timedelta(seconds=20 * k) for k in range(24 * 180)]
        beyond, split = (
            collect_feature_observations(
                gpd.GeoDataFrame(
                    {"start": [pd.Timestamp(START)], "end": [pd.Timestamp(END)]},
                    geometry=[region],
                    crs="EPSG:4326",
                ),
                SATELLITE,
                times,
            )
            for region in (BEYOND, SPLIT)
        )
        self.assertEqual(len(beyond), 1)
        for column in ("viewed_fraction", "viewed_area", "platform_alt"):
            self.assertAlmostEqual(beyond[column][0] / split[column][0], 1)
        self.assertGreater(beyond["platform_alt"][0], 0)

    def test_spread_features(self):
        """
        Features spread over more than 180 degrees of longitude, whose bounds
        do not cross the antimeridian, are viewed as each is alone.
        """
        times = [START + timedelta(seconds=30 * k) for k in range(24 * 120)]
        features = gpd.GeoDataFrame(
            {"start": [pd.Timestamp(START)] * 4, "end": [pd.Timestamp(END)] * 4},
            geometry=[box(x, 20, x + 8, 28) for x in (-150, -40, 30, 120)],
            crs="EPSG:4326",
        )
        found = collect_feature_observations(features, SATELLITE, times)
        alone = pd.concat(
            [
                collect_feature_observations(features.iloc[[i]], SATELLITE, times)
                for i in range(len(features))
            ]
        )
        self.assertListEqual(list(found["feature"]), [0, 1, 2, 3])
        self.assertListEqual(list(found["time"]), list(alone["time"]))
        np.testing.assert_allclose(found["viewed_area"], alone["viewed_area"])

    def test_sample_sizes(self):
        """
        The samples of observed parts of a region on both sides are sized at
        their center, within the reach of the instrument.
        """
        observations = collect_region_observations(BEYOND, SATELLITE, START, END)
        bounds = observations.geometry.bounds
        self.assertTrue((bounds.maxx - bounds.minx > 180).any())
        sizes = compute_sample_sizes(observations, SATELLITE)
        self.assertTrue((sizes["scan_angle"].abs() <= 50).all())
        self.assertTrue((sizes["platform_range"] < 1200e3).all())


class TestWidePolygons(unittest.TestCase):
    """
    Tests that polygons with edges of more than 180 degrees of longitude are
    as drawn in every analysis, with a warning.
    """

    WIDE = box(-150, -20, 150, 20)
    DIVIDED = shapely.segmentize(WIDE, 90)

    def _compare(self, collect):
        """
        Gets the results of the wide polygon, which has a warning, and tests
        that they are those of its divided edges, which have none.
        """
        with self.assertWarnsRegex(UserWarning, "from -?150 to -?150 degrees") as found:
            wide = collect(self.WIDE)
        self.assertEqual(os.path.normcase(found.filename), os.path.normcase(__file__))
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            divided = collect(self.DIVIDED)
        self.assertGreater(len(wide), 0)
        self.assertEqual(len(wide), len(divided))
        areas = [shapely.area(frame.geometry.array) for frame in (wide, divided)]
        np.testing.assert_allclose(*areas)
        return wide

    def _assert_inside(self, frame):
        """Tests that geometries are in the polygon, on both sides of Greenwich."""
        west, _, east, _ = frame.total_bounds
        self.assertTrue(-150 - 1e-6 <= west < -100 and 100 < east <= 150 + 1e-6)

    def test_ground_track(self):
        """The mask of a ground track."""
        self._assert_inside(
            self._compare(lambda g: collect_ground_track(SATELLITE, TIMES, mask=g))
        )

    def test_regions(self):
        """A region of interest."""
        self._assert_inside(
            self._compare(
                lambda g: collect_region_observations(
                    g, SATELLITE, START, START + timedelta(hours=12)
                )
            )
        )

    def test_footprints(self):
        """A region compared with footprints."""
        track = collect_ground_track(SATELLITE, TIMES)
        self._assert_inside(
            self._compare(lambda g: collect_footprint_observations(g, track))
        )

    def test_features(self):
        """A feature."""
        observations = self._compare(
            lambda g: collect_feature_observations(
                gpd.GeoDataFrame(
                    {"start": [pd.Timestamp(START)], "end": [pd.Timestamp(END)]},
                    geometry=[g],
                    crs="EPSG:4326",
                ),
                SATELLITE,
                TIMES,
            )
        )
        self.assertTrue((observations["viewed_fraction"] < 0.2).all())

    def test_soundings(self):
        """A region of soundings."""
        sounder = Satellite(
            name="Test",
            orbit=CircularOrbit(altitude=600e3, inclination=72, epoch=START),
            instruments=[
                LimbSounder(
                    name="Limb",
                    scan_azimuth=180,
                    scan_elevations=[10e3, 60e3],
                    scan_duration=timedelta(seconds=30),
                )
            ],
        )
        self._assert_inside(
            self._compare(
                lambda g: collect_sounding_observations(
                    g, sounder, START, END, radius=1e5
                )
            )
        )

    def test_warning(self):
        """Only edges of between 180 and 360 degrees are unclear."""
        jump = Polygon([(170, -10), (-170, -10), (-170, 10), (170, 10)])
        for polygon, area in ((self.WIDE, 12000), (box(0, 0, 300, 10), 3000)):
            with self.assertWarnsRegex(UserWarning, "taken as drawn"):
                self.assertAlmostEqual(split_drawn_polygon(polygon).area, area)
        with self.assertWarnsRegex(UserWarning, "from 170 to -170 degrees"):
            self.assertAlmostEqual(split_drawn_polygon(jump).area, 6800)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for polygon, area in (
                (box(-180, -90, 180, 90), 360 * 180),
                (box(-180, 80, 180, 90), 3600),
                (box(0, -10, 360, 10), 7200),
                (box(-190, -10, 170, 10), 7200),
                (box(-90, -10, 90, 10), 3600),
                (BEYOND, 800),
                (SPLIT, 800),
                (self.DIVIDED, 12000),
                (split_polygon(jump), 400),
                (Polygon(), 0),
            ):
                split = split_drawn_polygon(polygon)
                self.assertAlmostEqual(split.area, area)
                self.assertTrue(split.is_empty or abs(split.bounds[0]) <= 180)
                self.assertTrue(split.is_empty or abs(split.bounds[2]) <= 180)
                # a split polygon is not changed
                self.assertTrue(split_drawn_polygon(split).equals(split))


if __name__ == "__main__":
    unittest.main()
