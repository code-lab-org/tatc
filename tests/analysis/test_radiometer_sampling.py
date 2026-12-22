"""
Tests for sampling fields as wide-field radiometers measure them.
"""

import unittest

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely

from tatc import constants
from tatc.analysis import sample_field

xr = pytest.importorskip("xarray")

TIME = pd.Timestamp("2001-01-01 05:10", tz="UTC")


def _field(values, step=2.0, times=None):
    """A global field on a regular grid of a spacing (degrees)."""
    lat = np.arange(90 - step / 2, -90, -step)
    lon = np.arange(-180 + step / 2, 180, step)
    times = (
        pd.date_range("2001-01-01 00:30", periods=24, freq="h")
        if times is None
        else times
    )
    data = np.broadcast_to(values, (len(times), len(lat), len(lon))).astype(float)
    return xr.DataArray(
        data.copy(),
        dims=("time", "lat", "lon"),
        coords={"time": times, "lat": lat, "lon": lon},
        name="flux",
    )


def _positions(longitude, latitude, altitude=700e3, time=TIME):
    """Satellites at positions (longitude, latitude, altitude)."""
    longitude = np.atleast_1d(longitude).astype(float)
    latitude = np.broadcast_to(latitude, longitude.shape).astype(float)
    altitude = np.broadcast_to(altitude, longitude.shape).astype(float)
    return gpd.GeoDataFrame(
        {"time": [time] * len(longitude)},
        geometry=shapely.points(longitude, latitude, altitude),
        crs="EPSG:4326",
    )


def _central_angle(field, longitude, latitude):
    """The central angles (degrees) of the field's cells from a place."""
    lon, lat = np.meshgrid(np.radians(field.lon.values), np.radians(field.lat.values))
    cosine = np.sin(lat) * np.sin(np.radians(latitude)) + np.cos(lat) * np.cos(
        np.radians(latitude)
    ) * np.cos(lon - np.radians(longitude))
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


def _ecef(longitude, latitude, height=0.0):
    """Earth-fixed positions (meters) of geodetic coordinates."""
    lon, lat = np.radians(longitude), np.radians(latitude)
    e2 = constants.EARTH_ECCENTRICITY**2
    n = constants.EARTH_EQUATORIAL_RADIUS / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    return np.stack(
        [
            (n + height) * np.cos(lat) * np.cos(lon),
            (n + height) * np.cos(lat) * np.sin(lon),
            (n * (1 - e2) + height) * np.sin(lat),
        ],
        axis=-1,
    )


class TestRadiometer(unittest.TestCase):
    """
    Tests for sampling a field as a wide-field radiometer.
    """

    def test_uniform_field(self):
        """A uniform field gives its value, wherever the satellite is."""
        field = _field(240.0)
        positions = _positions([0, 179.9, -179.9, 45, 0], [0, 10, -60, 89.9, -89.9])
        sampled = sample_field(positions, field, method="radiometer")
        np.testing.assert_allclose(sampled.flux, 240.0, rtol=1e-12)
        np.testing.assert_allclose(sampled.flux_valid_fraction, 1.0)
        sampled = sample_field(positions, field, method="radiometer", field_of_view=60)
        np.testing.assert_allclose(sampled.flux, 240.0, rtol=1e-12)

    def test_kernel(self):
        """The weights are the cosines of the emission and viewing angles
        over the square of the distance, by area, of the cells seen."""
        rng = np.random.default_rng(1)
        field = _field(rng.normal(240, 30, (90, 180)))
        values = field.isel(time=5).values
        lon, lat = np.meshgrid(field.lon.values, field.lat.values)
        area = np.cos(np.radians(lat))
        cells = _ecef(lon, lat)
        normals = _ecef(lon, lat) * 0
        normals[..., 0] = np.cos(np.radians(lat)) * np.cos(np.radians(lon))
        normals[..., 1] = np.cos(np.radians(lat)) * np.sin(np.radians(lon))
        normals[..., 2] = np.sin(np.radians(lat))
        for longitude, latitude, view in ((30.0, 40.0, None), (-170.0, -75.0, 70.0)):
            satellite = _ecef(longitude, latitude, 700e3)
            up = np.array(
                [
                    np.cos(np.radians(latitude)) * np.cos(np.radians(longitude)),
                    np.cos(np.radians(latitude)) * np.sin(np.radians(longitude)),
                    np.sin(np.radians(latitude)),
                ]
            )
            line = satellite - cells
            distance = np.linalg.norm(line, axis=-1)
            emission = np.sum(normals * line, axis=-1) / distance
            viewing = line @ up / distance
            limit = 0 if view is None else np.cos(np.radians(view / 2))
            weight = np.where(
                (emission > 0) & (viewing > limit),
                emission * viewing / distance**2 * area,
                0,
            )
            expected = np.sum(weight * values) / np.sum(weight)
            sampled = sample_field(
                _positions(longitude, latitude),
                field,
                method="radiometer",
                field_of_view=view,
            )
            self.assertAlmostEqual(sampled.flux.iloc[0], expected, places=9)

    def test_view_factor(self):
        """The weight within a central angle of the sub-satellite point is
        the share of the view factor of a sphere seen within it."""
        field = _field(0.0, step=0.5)
        radius = constants.EARTH_MEAN_RADIUS
        distance = radius + 700e3
        for angle in (3, 6, 12, 20):
            inside = _central_angle(field, 0.25, 0.25) <= angle
            sampled = sample_field(
                _positions(0.25, 0.25, distance - constants.EARTH_EQUATORIAL_RADIUS),
                field.copy(data=np.broadcast_to(inside, field.shape).astype(float)),
                method="radiometer",
            )
            # the nadir angle of the edge of the central angle
            nadir = np.arctan2(
                radius * np.sin(np.radians(angle)),
                distance - radius * np.cos(np.radians(angle)),
            )
            share = np.sin(nadir) ** 2 * (distance / radius) ** 2
            self.assertAlmostEqual(sampled.flux.iloc[0], share, delta=0.01)
        # about half the signal comes from within 6 degrees, and none beyond
        # the horizon (25.7 degrees at 700 km)
        beyond = _central_angle(field, 0.25, 0.25) > 26.5
        sampled = sample_field(
            _positions(0.25, 0.25),
            field.copy(data=np.broadcast_to(beyond, field.shape).astype(float)),
            method="radiometer",
        )
        self.assertEqual(sampled.flux.iloc[0], 0.0)

    def test_grids(self):
        """Regular, curvilinear, and unstructured grids with the same cells
        and areas give the same values."""
        rng = np.random.default_rng(2)
        field = _field(rng.normal(240, 30, (90, 180)))
        lon, lat = np.meshgrid(field.lon.values, field.lat.values)
        area = (
            constants.EARTH_MEAN_RADIUS**2
            * np.radians(2.0) ** 2
            * np.cos(np.radians(lat))
        )
        field = field.assign_coords(cell_area=(("lat", "lon"), area))
        curvilinear = xr.DataArray(
            field.values,
            dims=("time", "y", "x"),
            coords={
                "time": field.time.values,
                "lat": (("y", "x"), lat),
                "lon": (("y", "x"), lon),
                "cell_area": (("y", "x"), area),
            },
            name="flux",
        )
        unstructured = xr.DataArray(
            field.values.reshape(24, -1),
            dims=("time", "cell"),
            coords={
                "time": field.time.values,
                "lat": ("cell", lat.ravel()),
                "lon": ("cell", lon.ravel()),
                "cell_area": ("cell", area.ravel()),
            },
            name="flux",
        )
        positions = _positions(
            rng.uniform(-180, 180, 50), np.degrees(np.arcsin(rng.uniform(-1, 1, 50)))
        )
        expected = sample_field(positions, field, method="radiometer")
        for other in (curvilinear, unstructured):
            sampled = sample_field(positions, other, method="radiometer")
            np.testing.assert_allclose(sampled.flux, expected.flux, rtol=1e-12)
        # longitudes from 0 to 360
        shifted = field.assign_coords(lon=field.lon.values % 360).sortby("lon")
        sampled = sample_field(positions, shifted, method="radiometer")
        np.testing.assert_allclose(sampled.flux, expected.flux, rtol=1e-12)

    def test_missing_values(self):
        """Cells without values are left out, and reduce the share of the
        weight on cells with values."""
        field = _field(240.0)
        near = _central_angle(field, 0, 0) <= 6
        field = field.where(~near)
        sampled = sample_field(
            _positions(0, 0), field, method="radiometer", min_valid_fraction=0
        )
        self.assertAlmostEqual(sampled.flux.iloc[0], 240.0)
        # the share of the weight beyond 6 degrees (about half)
        beyond = sample_field(
            _positions(0, 0),
            field.copy(data=np.broadcast_to(~near, field.shape).astype(float)),
            method="radiometer",
        )
        self.assertAlmostEqual(
            sampled.flux_valid_fraction.iloc[0], beyond.flux.iloc[0], places=12
        )
        self.assertAlmostEqual(sampled.flux_valid_fraction.iloc[0], 0.45, delta=0.05)
        sampled = sample_field(_positions(0, 0), field, method="radiometer")
        self.assertTrue(np.isnan(sampled.flux.iloc[0]))

    def test_regional_field(self):
        """Of a field that does not cover the globe, the share of a view
        within its extent counts."""
        field = _field(240.0, step=0.5).sel(lat=slice(40, -40), lon=slice(-40, 40))
        sampled = sample_field(
            _positions([0, 40, 80], 0), field, method="radiometer", min_valid_fraction=0
        )
        self.assertGreater(sampled.flux_valid_fraction.iloc[0], 0.99)
        self.assertAlmostEqual(sampled.flux_valid_fraction.iloc[1], 0.5, delta=0.02)
        self.assertEqual(sampled.flux_valid_fraction.iloc[2], 0.0)
        np.testing.assert_allclose(sampled.flux.iloc[:2], 240.0)
        self.assertTrue(np.isnan(sampled.flux.iloc[2]))

    def test_times(self):
        """A field is sampled at the nearest time or interpolated linearly,
        and samples outside its period have no value."""
        times = pd.date_range("2001-01-01 00:00", periods=3, freq="h")
        field = _field(np.arange(3.0)[:, None, None], times=times)
        start = pd.Timestamp("2001-01-01", tz="UTC")
        positions = pd.concat(
            [
                _positions(0, 0, time=start + pd.Timedelta(minutes=minutes))
                for minutes in (20, 45, 200)
            ],
            ignore_index=True,
        )
        nearest = sample_field(positions, field, method="radiometer")
        np.testing.assert_allclose(nearest.flux.iloc[:2], [0.0, 1.0])
        linear = sample_field(
            positions, field, method="radiometer", time_method="linear"
        )
        np.testing.assert_allclose(linear.flux.iloc[:2], [1 / 3, 0.75])
        self.assertTrue(np.isnan(nearest.flux.iloc[2]))
        self.assertEqual(linear.flux_valid_fraction.iloc[2], 0.0)

    def test_errors(self):
        """A radiometer needs satellites' geodetic positions with altitudes."""
        field = _field(240.0)
        flat = _positions(0, 0)
        flat.geometry = shapely.points([0.0], [0.0])
        with self.assertRaises(ValueError):
            sample_field(flat, field, method="radiometer")
        with self.assertRaises(ValueError):
            sample_field(_positions(0, 0, 0.0), field, method="radiometer")
        with self.assertRaises(ValueError):
            sample_field(
                _positions(0, 0).set_crs("EPSG:4978", allow_override=True),
                field,
                method="radiometer",
            )
        for view in (0, 181):
            with self.assertRaises(ValueError):
                sample_field(
                    _positions(0, 0), field, method="radiometer", field_of_view=view
                )
        # a field of view is only of a radiometer
        with self.assertRaises(ValueError):
            sample_field(_positions(0, 0), field, field_of_view=60)
        empty = sample_field(_positions(0, 0).iloc[:0], field, method="radiometer")
        self.assertEqual(list(empty.columns[-2:]), ["flux", "flux_valid_fraction"])

    def test_descending_times(self):
        """
        Test that a field with times in descending order is interpolated in
        time as one in ascending order.
        """
        field = _field(np.arange(24.0)[:, None, None])
        for other in (field, field.isel(time=slice(None, None, -1))):
            sampled = sample_field(
                _positions(0, 0), other, method="radiometer", time_method="linear"
            )
            # at 05:10, 2/3 of the way from 04:30 to 05:30
            self.assertAlmostEqual(sampled.flux[0], 4 + 2 / 3)
