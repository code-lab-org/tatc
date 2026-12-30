"""
Tests for sampling fields on grids.
"""

import unittest
from datetime import datetime, timedelta, timezone
from unittest import mock

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import Point, box

from tatc.analysis import compare_sampled_means, sample_climatology, sample_field
from tatc.utils import hash_geometry

xr = pytest.importorskip("xarray")

START = datetime(2026, 1, 1, tzinfo=timezone.utc)


def _observations(places, hours):
    """Observations of places (longitude, latitude), each at hours after the start."""
    rows = [
        {
            "geometry": Point(lon, lat),
            "target_hash": hash_geometry(Point(lon, lat)),
            "epoch": START + timedelta(hours=hour),
        }
        for (lon, lat), hour in zip(places, hours)
    ]
    return gpd.GeoDataFrame(rows, crs="EPSG:4326")


def _regular():
    """A regional field, hourly over a day, linear in time, latitude, and longitude."""
    times = pd.date_range("2026-01-01", periods=25, freq="h")
    lat = np.arange(30.0, 41.0, 0.5)
    lon = np.arange(-110.0, -94.5, 0.5)
    values = (
        np.arange(25.0)[:, None, None]
        + 10 * lat[None, :, None]
        + 0.1 * lon[None, None, :]
    )
    return xr.DataArray(
        values,
        dims=("time", "lat", "lon"),
        coords={"time": times, "lat": lat, "lon": lon},
        name="temperature",
    )


def _curvilinear(field):
    """The field on a curvilinear grid: two-dimensional coordinates over (y, x)."""
    lon, lat = np.meshgrid(field.lon.values, field.lat.values)
    return xr.DataArray(
        field.values,
        dims=("time", "y", "x"),
        coords={
            "time": field.time.values,
            "lat": (("y", "x"), lat),
            "lon": (("y", "x"), lon),
        },
        name=field.name,
    )


def _unstructured(field):
    """The field on an unstructured grid: coordinates of a dimension of cells."""
    curvilinear = _curvilinear(field)
    return xr.DataArray(
        curvilinear.values.reshape(len(field.time), -1),
        dims=("time", "cell"),
        coords={
            "time": field.time.values,
            "lat": ("cell", curvilinear.lat.values.ravel()),
            "lon": ("cell", curvilinear.lon.values.ravel()),
        },
        name=field.name,
    )


class TestGrids(unittest.TestCase):
    """
    Unit tests for sampling fields on regular, curvilinear, and unstructured grids.
    """

    def setUp(self):
        self.field = _regular()
        rng = np.random.default_rng(1)
        # places near the centers of cells, at times between steps
        lon = rng.choice(self.field.lon.values[1:-1], 40) + rng.uniform(-0.2, 0.2, 40)
        lat = rng.choice(self.field.lat.values[1:-1], 40) + rng.uniform(-0.2, 0.2, 40)
        self.observations = _observations(list(zip(lon, lat)), rng.uniform(0, 24, 40))

    def test_same_nearest_values(self):
        """Every kind of grid gives the same nearest values."""
        regular = sample_field(self.observations, self.field)
        self.assertFalse(regular.temperature.isna().any())
        for other in (_curvilinear(self.field), _unstructured(self.field)):
            sampled = sample_field(self.observations, other)
            np.testing.assert_allclose(sampled.temperature, regular.temperature)

    def test_outside_extent(self):
        """Places beyond the edge of a grid by more than half a cell have no value."""
        observations = _observations(
            [(-102.0, 40.7), (-102.0, 41.0), (-94.85, 35.0), (-94.4, 35.0)],
            [3, 3, 3, 3],
        )
        for field in (_curvilinear(self.field), _unstructured(self.field)):
            sampled = sample_field(observations, field)
            self.assertFalse(np.isnan(sampled.temperature[0]))
            self.assertTrue(np.isnan(sampled.temperature[1]))
            self.assertFalse(np.isnan(sampled.temperature[2]))
            self.assertTrue(np.isnan(sampled.temperature[3]))

    def test_outside_period(self):
        """Times up to half a step beyond the field's period have the nearest value."""
        observations = _observations([(-102.0, 35.0)] * 4, [-0.4, -0.6, 24.4, 24.6])
        for field in (self.field, _unstructured(self.field)):
            sampled = sample_field(observations, field)
            self.assertAlmostEqual(sampled.temperature[0], 350 - 10.2)
            self.assertTrue(np.isnan(sampled.temperature[1]))
            self.assertAlmostEqual(sampled.temperature[2], 24 + 350 - 10.2)
            self.assertTrue(np.isnan(sampled.temperature[3]))

    def test_requires_time(self):
        """A field without a dimension of time is an error by every method."""
        observations = _observations([(-102.0, 35.0)], [3]).assign(
            sample_along=2e5, sample_cross=2e5, sample_azimuth=0.0
        )
        regions = observations.set_geometry([box(-103, 34, -101, 36)], crs="EPSG:4326")
        satellites = observations.set_geometry(
            [Point(-102.0, 35.0, 7e5)], crs="EPSG:4326"
        )
        # (without its time, or with that selected as a coordinate)
        for drop in (True, False):
            field = self.field.isel(time=0, drop=drop)
            for method, samples in (
                ("nearest", observations),
                ("linear", observations),
                ("footprint", observations),
                ("area", regions),
                ("radiometer", satellites),
            ):
                for dimensions in (None, {"time": "time"}):
                    with self.subTest(drop=drop, method=method, dimensions=dimensions):
                        with self.assertRaisesRegex(ValueError, "no dimension named"):
                            sample_field(
                                samples, field, method=method, dimensions=dimensions
                            )

    def test_corners_inside(self):
        """Places at the corners of cells inside a grid of oblong cells have values."""
        lon = self.field.lon.values[1:-1] + 0.25
        lat = np.full(len(lon), 40.25)
        observations = _observations(list(zip(lon, lat)), [3] * len(lon))
        sampled = sample_field(observations, _unstructured(self.field))
        self.assertFalse(sampled.temperature.isna().any())

    def test_linear_requires_regular(self):
        """Linear interpolation needs a regular grid."""
        with self.assertRaisesRegex(ValueError, "regular grid"):
            sample_field(self.observations, _unstructured(self.field), method="linear")

    def test_antimeridian(self):
        """Cells across the antimeridian are nearest to places on either side."""
        lon = np.array([178.0, 179.0, -180.0, -179.0, -178.0])
        field = xr.DataArray(
            np.arange(5.0)[None, :],
            dims=("time", "cell"),
            coords={
                "time": [np.datetime64("2026-01-01")],
                "lat": ("cell", np.zeros(5)),
                "lon": ("cell", lon),
            },
            name="index",
        )
        observations = _observations([(179.9, 0), (-179.9, 0), (180.6, 0)], [0, 0, 0])
        sampled = sample_field(observations, field)
        np.testing.assert_allclose(sampled["index"], [2, 2, 3])

    def test_global_longitude_wrap(self):
        """Places between the last and first longitudes of a global regular grid
        have the nearer of them or a value interpolated between them, in either
        convention of longitudes."""
        for first in (0.0, -180.0):
            lon = first + np.arange(0.0, 360.0, 0.25)
            field = xr.DataArray(
                np.broadcast_to(np.arange(len(lon), dtype=float), (1, 3, len(lon))),
                dims=("time", "lat", "lon"),
                coords={
                    "time": [np.datetime64("2026-01-01")],
                    "lat": [-1.0, 0.0, 1.0],
                    "lon": lon,
                },
                name="index",
            )
            last = len(lon) - 1
            # 0.05 and 0.2 degrees beyond the last longitude
            places = [(first - 0.2, 0), (first - 0.05, 0)]
            observations = _observations(places, [0, 0])
            nearest = sample_field(observations, field)
            np.testing.assert_allclose(nearest["index"], [last, 0])
            linear = sample_field(observations, field, method="linear")
            np.testing.assert_allclose(linear["index"], [0.8 * last, 0.2 * last])
            footprint = sample_field(
                observations.assign(
                    sample_along=1.0, sample_cross=1.0, sample_azimuth=0.0
                ),
                field,
                method="footprint",
            )
            np.testing.assert_allclose(footprint["index"], nearest["index"])
            # descending longitudes
            reversed_field = field.isel(lon=slice(None, None, -1))
            np.testing.assert_allclose(
                sample_field(observations, reversed_field, method="linear")["index"],
                linear["index"],
            )
            np.testing.assert_allclose(
                sample_field(observations, reversed_field)["index"], nearest["index"]
            )

    def test_regional_longitudes_not_wrapped(self):
        """Places beyond the longitudes of a regional grid have no value."""
        observations = _observations([(-94.0, 35.0), (-110.6, 35.0)], [3, 3])
        for method in ("nearest", "linear"):
            sampled = sample_field(observations, self.field, method=method)
            self.assertTrue(sampled.temperature.isna().all(), method)

    def test_regional_longitudes_across_antimeridian(self):
        """
        A regional grid whose longitudes jump across the antimeridian is
        sampled as the same grid on one arc of longitudes, also with a
        meridian at both ends of the convention (-180 and 180 degrees).
        """
        lat = np.arange(30.0, 41.0, 0.5)
        places = [(-175.3, 35.2), (175.2, 35.0), (179.6, 34.0), (0.0, 35.0)]
        observations = _observations(places, [3] * 4).assign(
            sample_along=50e3, sample_cross=50e3, sample_azimuth=0.0
        )
        for lon in (
            np.concatenate(
                [np.arange(170, 180.5, 0.5), np.arange(-179.5, -169.5, 0.5)]
            ),
            np.concatenate([np.arange(170, 180.5, 0.5), np.arange(-180, -169.5, 0.5)]),
        ):
            arc = np.where(lon < 0, lon + 360, lon)
            crossing = xr.DataArray(
                (10 * lat[:, None] + 0.1 * arc[None, :])[None],
                dims=("time", "lat", "lon"),
                coords={
                    "time": [np.datetime64("2026-01-01T03:00")],
                    "lat": lat,
                    "lon": lon,
                },
                name="temperature",
            )
            unique, first = np.unique(arc, return_index=True)
            on_arc = crossing.isel(lon=first).assign_coords(lon=unique)
            for method in ("nearest", "linear", "footprint"):
                with self.subTest(columns=len(lon), method=method):
                    sampled = sample_field(observations, crossing, method=method)
                    expected = sample_field(observations, on_arc, method=method)
                    np.testing.assert_allclose(
                        sampled.temperature, expected.temperature
                    )
                    self.assertTrue(np.isnan(sampled.temperature.iloc[-1]))
            np.testing.assert_allclose(
                sample_field(observations, crossing, method="linear").temperature[:3],
                [
                    10 * 35.2 + 0.1 * 184.7,
                    10 * 35.0 + 0.1 * 175.2,
                    10 * 34.0 + 0.1 * 179.6,
                ],
            )

    def test_radians(self):
        """Coordinates in radians (as of an MPAS mesh) are converted."""
        field = _unstructured(self.field)
        field = field.assign_coords(
            lat=("cell", np.radians(field.lat.values), {"units": "radian"}),
            lon=("cell", np.radians(field.lon.values), {"units": "radians"}),
        )
        sampled = sample_field(self.observations, field)
        regular = sample_field(self.observations, self.field)
        np.testing.assert_allclose(sampled.temperature, regular.temperature)

    def test_coordinates_in_time(self):
        """Coordinates that vary in time (as of a WRF run) are taken at the first time."""
        curvilinear = _curvilinear(self.field)
        times = len(curvilinear.time)
        field = curvilinear.assign_coords(
            lat=(("time", "y", "x"), np.repeat(curvilinear.lat.values[None], times, 0)),
            lon=(("time", "y", "x"), np.repeat(curvilinear.lon.values[None], times, 0)),
        )
        sampled = sample_field(self.observations, field)
        regular = sample_field(self.observations, self.field)
        np.testing.assert_allclose(sampled.temperature, regular.temperature)

    def test_moving_coordinates(self):
        """Coordinates that move in time are taken at the field's first time,
        also at a level or by weights, whichever times are observed."""
        curvilinear = _curvilinear(self.field)
        north = 5.0 * np.arange(len(curvilinear.time))[:, None, None]
        field = curvilinear.assign_coords(
            lat=(("time", "y", "x"), curvilinear.lat.values + north),
            lon=(("time", "y", "x"), curvilinear.lon.values + 0 * north),
        )
        levels = xr.concat([field, field + 1], pd.Index([0.0, 1.0], name="level"))
        late = self.observations[
            self.observations["epoch"] > START + timedelta(hours=20)
        ]
        self.assertGreater(len(late), 0)
        weights = xr.DataArray([1.0, 0.0], dims="level")
        for method in ("nearest", "area"):
            expected = sample_field(late, self.field, method=method)
            self.assertFalse(expected.temperature.isna().any())
            for options in ({"level": 0.0}, {"weights": weights}):
                with self.subTest(method=method, options=list(options)):
                    sampled = sample_field(late, levels, method=method, **options)
                    np.testing.assert_allclose(
                        sampled.temperature, expected.temperature
                    )

    def test_named_coordinates(self):
        """Coordinates of other names are given by the dimensions."""
        field = _unstructured(self.field).rename(lat="latCell", lon="lonCell")
        field = field.rename(latCell="la", lonCell="lo")
        sampled = sample_field(
            self.observations, field, dimensions={"lat": "la", "lon": "lo"}
        )
        regular = sample_field(self.observations, self.field)
        np.testing.assert_allclose(sampled.temperature, regular.temperature)
        with self.assertRaisesRegex(ValueError, "no latitude and longitude"):
            sample_field(self.observations, field)

    def test_linear_of_booleans(self):
        """A field of booleans (as a mask) is interpolated as zeros and ones."""
        mask = self.field > self.field.mean()
        sampled = sample_field(self.observations, mask, "mask", method="linear")
        expected = sample_field(
            self.observations, mask.astype(float), "mask", method="linear"
        )
        self.assertFalse(sampled["mask"].isna().any())
        np.testing.assert_array_equal(sampled["mask"], expected["mask"])

    def test_compare_means(self):
        """The true means at targets are the same on every kind of grid."""
        observations = _observations([(-102.0, 35.0), (-100.0, 33.0)], [6, 18])
        targets = gpd.GeoSeries(
            [Point(-102.0, 35.0), Point(-100.0, 33.0), Point(-90.0, 35.0)]
        )
        results = [
            compare_sampled_means(
                sample_field(observations, field),
                field,
                START,
                START + timedelta(days=1),
                targets=targets,
            )
            for field in (
                self.field,
                _curvilinear(self.field),
                _unstructured(self.field),
            )
        ]
        for result in results:
            np.testing.assert_allclose(result.true_mean, results[0].true_mean)
            self.assertTrue(np.isnan(result.true_mean[2]))

    def test_area_means_in_chunks(self):
        """Means over areas do not depend on how many cells are read at once."""
        areas = self.observations.set_geometry(
            self.observations.geometry.to_crs("EPSG:3857")
            .buffer(150e3)
            .to_crs("EPSG:4326")
        )
        for field in (self.field, _unstructured(self.field)):
            expected = sample_field(areas, field, method="area")
            self.assertFalse(expected.temperature.isna().any())
            for chunk in (1, 500):
                with mock.patch("tatc.analysis._sample_weights._CHUNK", chunk):
                    sampled = sample_field(areas, field, method="area")
                np.testing.assert_allclose(sampled.temperature, expected.temperature)


def _climatology(hours=None):
    """
    A global climatology (1 degree) of 100 times the month plus the latitude
    (degrees) over 100, and, with local solar times (hours), plus the hour.
    """
    lat = np.arange(-89.5, 90, 1.0)
    lon = np.arange(-179.5, 180, 1.0)
    months = np.arange(1, 13)
    if hours is None:
        values = months[:, None, None] * 100 + lat[None, :, None] / 100 + 0 * lon
        dims = ("month", "lat", "lon")
        coords = {"month": months, "lat": lat, "lon": lon}
    else:
        hours = np.asarray(hours, dtype=float)
        values = (
            months[:, None, None, None] * 100
            + hours[None, :, None, None]
            + lat[None, None, :, None] / 100
            + 0 * lon
        )
        dims = ("month", "local_hour", "lat", "lon")
        coords = {"month": months, "local_hour": hours, "lat": lat, "lon": lon}
    return xr.DataArray(values, dims=dims, coords=coords, name="cloud")


class TestSampleClimatology(unittest.TestCase):
    """
    Tests sampling climatologies by month and local solar time.
    """

    def test_months(self):
        """
        Tests that each observation takes the month of its time.
        """
        observations = _observations([(10.2, 20.3), (-50.1, -40.2)], [0, 24 * 200])
        sampled = sample_climatology(observations, _climatology())
        np.testing.assert_allclose(sampled.cloud, [100 + 0.205, 700 - 0.405])
        linear = sample_climatology(observations, _climatology(), method="linear")
        np.testing.assert_allclose(linear.cloud, [100 + 0.203, 700 - 0.402])

    def test_local_hours(self):
        """
        Tests linear and nearest local solar times of day, around midnight.
        """
        # local solar times 0.2 + 6 = 6.2 h, and 23 + 3 = 2 h (the next day)
        observations = _observations([(90.0, 0.5), (45.0, 0.5)], [0.2, 23])
        climatology = _climatology([1.5, 7.5, 13.5, 19.5])
        linear = sample_climatology(observations, climatology, name="value")
        # 6.2 h lies between 1.5 h and 7.5 h, and 2 h between 1.5 h and 7.5 h
        np.testing.assert_allclose(
            linear.value,
            [100 + 1.5 + 6 * (4.7 / 6) + 0.005, 100 + 1.5 + 0.5 + 0.005],
        )
        nearest = sample_climatology(
            observations, climatology, local_time_method="nearest"
        )
        np.testing.assert_allclose(nearest.cloud, [107.505, 101.505])
        # just after midnight, between 19.5 h and 1.5 h
        midnight = sample_climatology(_observations([(0.0, 0.5)], [0.5]), climatology)
        np.testing.assert_allclose(midnight.cloud, 100 + 19.5 - 18 * (5 / 6) + 0.005)

    def test_empty(self):
        """
        Tests that no observations sample nothing.
        """
        observations = _observations([(0.0, 0.5)], [0]).iloc[:0]
        sampled = sample_climatology(observations, _climatology([12.0]))
        self.assertEqual(len(sampled), 0)
        self.assertIn("cloud", sampled.columns)

    def test_invalid(self):
        """
        Tests that climatologies without months 1 to 12 or with local solar
        times out of order are rejected.
        """
        observations = _observations([(0.0, 0.5)], [0])
        with self.assertRaises(ValueError):
            sample_climatology(observations, _climatology().isel(month=slice(0, 6)))
        with self.assertRaises(ValueError):
            sample_climatology(observations, _climatology().rename(month="m"))
        with self.assertRaises(ValueError):
            sample_climatology(observations, _climatology([13.0, 1.0]))
        with self.assertRaises(ValueError):
            sample_climatology(observations, _climatology(), local_time_method="cubic")
        with self.assertRaisesRegex(ValueError, "no variable"):
            sample_climatology(
                observations, _climatology().to_dataset(name="mean"), variable="other"
            )

    def test_dataset(self):
        """
        Tests that a dataset of climatologies samples its mean by default, or
        another variable.
        """
        observations = _observations([(10.2, 20.3)], [0])
        dataset = xr.Dataset({"mean": _climatology(), "count": _climatology() * 2})
        mean = sample_climatology(observations, dataset)
        np.testing.assert_allclose(mean["mean"], [100 + 0.205])
        count = sample_climatology(observations, dataset, name="n", variable="count")
        np.testing.assert_allclose(count.n, [2 * (100 + 0.205)])


class TestTimeInterpolation(unittest.TestCase):
    """
    Unit tests for interpolating fields in time.
    """

    def test_nearest_place(self):
        """
        Test that the nearest values in space are interpolated in time, on
        every kind of grid, with none outside the field's period.
        """
        field = _regular()
        observations = _observations(
            [(-102.1, 35.1)] * 5, [3.25, 5.0, 24.0, -0.1, 24.1]
        )
        for other in (field, _curvilinear(field), _unstructured(field)):
            sampled = sample_field(observations, other, time_method="linear")
            np.testing.assert_allclose(
                sampled.temperature,
                np.array([3.25, 5, 24, np.nan, np.nan]) + 350 - 10.2,
            )

    def test_order_of_times(self):
        """
        Test that a field with times in descending (or no) order is
        interpolated as one in ascending order, by every method.
        """
        field = _regular()
        point = _observations([(-102.0, 35.0)], [3.25])
        area = point.set_geometry([box(-103, 34, -101, 36)], crs="EPSG:4326")
        shuffled = np.random.default_rng(3).permutation(len(field.time))
        for other in (field.isel(time=slice(None, None, -1)), field[shuffled]):
            for observations, method in ((point, "linear"), (area, "area")):
                expected, sampled = (
                    sample_field(
                        observations, each, method=method, time_method="linear"
                    )
                    for each in (field, other)
                )
                self.assertAlmostEqual(sampled.temperature[0], expected.temperature[0])
                if method == "linear":
                    self.assertAlmostEqual(
                        sampled.temperature[0], 3.25 + 10 * 35 - 0.1 * 102
                    )

    def test_resolution_of_times(self):
        """
        Test that values are interpolated between times of any resolution, of
        the field and of the observations.
        """
        observations = _observations([(-100, 35)], [1.25])
        for unit in ("s", "us", "ns"):
            field = _regular()
            field = field.assign_coords(time=field.time.astype(f"datetime64[{unit}]"))
            for other in ("us", "ns"):
                epoch = observations["epoch"].dt.as_unit(other)
                sampled = sample_field(
                    observations.assign(epoch=epoch), field, method="linear"
                )
                np.testing.assert_allclose(sampled["temperature"], [1.25 + 350 - 10])

    def test_one_time(self):
        """
        Test that a field of one time has its values at that time alone when
        interpolated in time.
        """
        field = _regular().isel(time=[3])
        observations = _observations([(-102.0, 35.0)] * 3, [2.9, 3, 3.1])
        for other in (field, _unstructured(field)):
            sampled = sample_field(observations, other, time_method="linear")
            np.testing.assert_allclose(
                sampled.temperature, [np.nan, 3 + 350 - 10.2, np.nan]
            )
