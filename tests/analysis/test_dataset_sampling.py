"""
Tests for sampling the variables of a dataset over footprints and at levels.
"""

import unittest
from unittest import mock

import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import shapely

from tatc.analysis import _weighted_means, sample_dataset, sample_field

xr = pytest.importorskip("xarray")

TIMES = pd.date_range("2026-01-01", periods=4, freq="h")


def _dataset(unstructured=False):
    """
    A dataset of a region: temperatures at levels of members of an ensemble,
    humidity (with missing values) at levels, soil moisture at depths, surface
    pressure, and the elevation of the surface (without a time).
    """
    rng = np.random.default_rng(0)
    lat, lon = np.arange(20.0, 50.0, 0.5), np.arange(-110.0, -70.0, 0.5)
    shapes = {
        "T": ("time", "member", "lev"),
        "QV": ("time", "lev"),
        "SM": ("time", "depth"),
        "PS": ("time",),
        "PHIS": (),
    }
    sizes = {"time": 4, "member": 2, "lev": 5, "depth": 3}
    grid = ("cell",) if unstructured else ("lat", "lon")
    cells = (len(lat) * len(lon),) if unstructured else (len(lat), len(lon))
    data = {
        name: (
            (*dims, *grid),
            rng.normal(size=(*(sizes[dim] for dim in dims), *cells)),
            {"units": f"units of {name}"},
        )
        for name, dims in shapes.items()
    }
    humidity = data["QV"][1]
    humidity[:, 3:][rng.random(humidity[:, 3:].shape) < 0.1] = np.nan
    coords = {
        "time": TIMES,
        "lev": ("lev", np.arange(5.0), {"units": "hPa"}),
        "thickness": ("lev", np.arange(5.0) + 1),
        "depth": [0.1, 0.5, 1.0],
        "lat": lat,
        "lon": lon,
    }
    if unstructured:
        longitude, latitude = np.meshgrid(lon, lat)
        coords["lat"] = ("cell", latitude.ravel())
        coords["lon"] = ("cell", longitude.ravel())
    return xr.Dataset(data, coords=coords, attrs={"title": "nature run"})


def _observations(count=60):
    """
    Observations in and around the region, some before or after the period, and
    one without the size of its sample.
    """
    rng = np.random.default_rng(1)
    longitude, latitude = rng.uniform(-111, -69, count), rng.uniform(19, 51, count)
    along = rng.uniform(10e3, 300e3, count)
    along[0] = np.nan
    return gpd.GeoDataFrame(
        {
            "epoch": TIMES[0].tz_localize("UTC")
            + pd.to_timedelta(rng.uniform(-1, 4, count), unit="h"),
            "sample_along": along,
            "sample_cross": rng.uniform(10e3, 300e3, count),
            "sample_azimuth": rng.uniform(0, 360, count),
        },
        geometry=shapely.points(longitude, latitude, 0.0),
        crs="EPSG:4326",
        index=np.arange(count) // 2,  # (labels may repeat)
    )


class TestSampleDataset(unittest.TestCase):
    """
    Unit tests for sampling the variables of a dataset.
    """

    def setUp(self):
        self.dataset = _dataset()
        self.observations = _observations()

    def _check(self, observations, dataset, **options):
        """Checks the variables at each level with fields sampled one by one."""
        result = sample_dataset(observations, dataset, **options)
        self.assertEqual(result["T"].dims, ("observation", "member", "lev"))
        weighted = options.get("method", "footprint") in ("footprint", "area")
        for name, selection in (
            ("T", {"member": 1, "lev": 2}),
            ("QV", {"lev": 4}),
            ("SM", {"depth": 0}),
            ("PS", {}),
        ):
            expected = sample_field(
                observations,
                dataset[name].isel(selection, drop=True),
                **{"method": "footprint", **options},
            )
            sampled = result.isel(selection)
            self.assertFalse(expected[name].isna().all())
            np.testing.assert_allclose(sampled[name], expected[name], rtol=1e-12)
            self.assertEqual(f"{name}_valid_fraction" in result, weighted)
            if weighted:
                np.testing.assert_allclose(
                    sampled[f"{name}_valid_fraction"],
                    expected[f"{name}_valid_fraction"],
                )
        return result

    def test_methods(self):
        """
        Test that each variable at each level is as sampled alone, by each
        method, on regular and unstructured grids.
        """
        for method in ("footprint", "nearest", "linear"):
            for time_method in ("nearest", "linear"):
                with self.subTest(method=method, time_method=time_method):
                    self._check(
                        self.observations,
                        self.dataset,
                        method=method,
                        time_method=time_method,
                    )
        self._check(self.observations, _dataset(True))
        self._check(self.observations, _dataset(True), method="nearest")
        areas = self.observations.set_geometry(self.observations.buffer(0.7))
        self._check(areas, self.dataset, method="area")

    def test_result(self):
        """
        Test the coordinates and attributes of the result.
        """
        result = sample_dataset(self.observations, self.dataset)
        np.testing.assert_array_equal(result.observation, self.observations.index)
        np.testing.assert_allclose(result.latitude, self.observations.geometry.y)
        times = self.observations["epoch"].dt.tz_localize(None).to_numpy()
        np.testing.assert_array_equal(result.time, times)
        self.assertEqual(result.attrs, {"title": "nature run"})
        self.assertEqual(result.QV.attrs, {"units": "units of QV"})
        self.assertEqual(result.lev.attrs, {"units": "hPa"})
        # the thickness of each level is kept, as to sum them
        total = (result.QV * result.thickness).sum("lev", min_count=1)
        self.assertEqual(total.dims, ("observation",))

    def test_without_time(self):
        """
        Test that a variable without a time has values before and after the
        period of the others, by each method.
        """
        early = self.observations["epoch"] < TIMES[0].tz_localize("UTC") - (
            pd.Timedelta(minutes=30)
        )
        within = shapely.contains_xy(
            shapely.box(-109, 21, -71, 49),
            self.observations.geometry.x,
            self.observations.geometry.y,
        )
        rows = np.flatnonzero(early & within)
        self.assertGreater(len(rows), 0)
        static = self.dataset["PHIS"].expand_dims(time=TIMES).to_dataset(name="PHIS")
        for method in ("footprint", "nearest", "linear"):
            with self.subTest(method=method):
                result = sample_dataset(self.observations, self.dataset, method=method)
                self.assertTrue(np.isnan(result.PS[rows]).all())
                self.assertFalse(np.isnan(result.PHIS[rows]).any())
                expected = sample_dataset(self.observations, static, method=method)
                both = np.isfinite(expected.PHIS)
                np.testing.assert_allclose(result.PHIS[both], expected.PHIS[both])
                alone = sample_dataset(
                    self.observations, self.dataset[["PHIS"]], method=method
                )
                np.testing.assert_allclose(alone.PHIS, result.PHIS)

    def test_reads(self):
        """
        Test that the weights of each observation are found once for all
        variables, that only the time steps of observations are read, and that
        the result does not depend on how much is read or weighted at once.
        """
        some = self.observations[
            self.observations["epoch"].between(
                TIMES[1].tz_localize("UTC"),
                TIMES[1].tz_localize("UTC") + pd.Timedelta(minutes=20),
            )
        ]
        self.assertGreater(len(some), 1)
        steps, samples = [], []
        read = _weighted_means.FieldSlices.read
        get = _weighted_means.SampleWeights.get_matrices

        def read_step(slices, step, *args):
            steps.append(step)
            return read(slices, step, *args)

        def get_matrices(weights, rows):
            samples.extend(rows)
            return get(weights, rows)

        with (
            mock.patch.object(_weighted_means.FieldSlices, "read", read_step),
            mock.patch.object(
                _weighted_means.SampleWeights, "get_matrices", get_matrices
            ),
        ):
            sample_dataset(some, self.dataset[["T", "QV", "PS"]])
        self.assertEqual(set(steps), {1})
        self.assertEqual(sorted(samples), list(range(len(some))))
        expected = sample_dataset(self.observations, self.dataset)
        for name in ("_BLOCK", "_CHUNK", "_CELLS"):
            for size in (1, 5_000):
                with mock.patch.object(_weighted_means, name, size):
                    result = sample_dataset(self.observations, self.dataset)
                xr.testing.assert_allclose(result, expected)

    def test_variables(self):
        """
        Test the variables sampled by default (those of numbers on a grid),
        and those given.
        """
        dataset = self.dataset.assign(
            time_bounds=(("time", "bound"), np.zeros((4, 2))),
            label=(("lat", "lon"), np.full((60, 80), "a")),
            land=(("lat", "lon"), np.ones((60, 80), dtype=bool)),
        )
        result = sample_dataset(self.observations, dataset, method="nearest")
        self.assertEqual(set(result), {*self.dataset, "land"})
        for variables in ("PS", ["PS"]):
            result = sample_dataset(self.observations, dataset, variables)
            self.assertEqual(set(result), {"PS", "PS_valid_fraction"})
        for variables, message in (
            ("U", "no variable 'U'"),
            ("label", "not of numbers"),
            ("time_bounds", "'time_bounds': the field has no latitude"),
        ):
            with self.assertRaisesRegex(ValueError, message):
                sample_dataset(self.observations, dataset, variables)
        with self.assertRaisesRegex(ValueError, "no variables on a grid"):
            sample_dataset(self.observations, dataset[["time_bounds"]])

    def test_other_names(self):
        """
        Test that a time of another name is not taken as one more dimension,
        unless given.
        """
        dataset = self.dataset.rename(time="valid_time", lat="y0", lon="x0")
        names = {"lat": "y0", "lon": "x0"}
        with self.assertRaisesRegex(ValueError, "'valid_time', which looks like"):
            sample_dataset(self.observations, dataset, dimensions=names)
        result = sample_dataset(
            self.observations, dataset, dimensions={**names, "time": "valid_time"}
        )
        xr.testing.assert_allclose(
            result, sample_dataset(self.observations, self.dataset)
        )

    def test_grids(self):
        """
        Test a dataset of variables on two grids.
        """
        coarse = self.dataset[["PS"]].isel(lat=slice(0, None, 4), lon=slice(0, None, 4))
        coarse = coarse.rename(PS="PC", lat="latitude", lon="longitude")
        result = sample_dataset(
            self.observations, xr.merge([self.dataset[["PS"]], coarse])
        )
        for name, dataset in (("PS", self.dataset), ("PC", coarse)):
            expected = sample_field(
                self.observations, dataset[name], method="footprint"
            )
            np.testing.assert_allclose(result[name], expected[name])

    def test_no_observations(self):
        """
        Test that no observations give a dataset of none.
        """
        for method in ("footprint", "nearest", "linear"):
            result = sample_dataset(
                self.observations.iloc[:0], self.dataset, method=method
            )
            self.assertEqual(result["T"].shape, (0, 2, 5))

    def test_index_of_levels(self):
        """
        Test that observations with an index of several levels are numbered.
        """
        index = pd.MultiIndex.from_product([range(30), ["a", "b"]])
        result = sample_dataset(self.observations.set_axis(index), self.dataset, "PS")
        np.testing.assert_array_equal(result.observation, np.arange(60))

    def test_errors(self):
        """
        Test the errors of options that are not known and of observations
        without footprints.
        """
        for options, message in (
            ({"method": "radiometer"}, "method must be"),
            ({"footprint": "round"}, "footprint must be"),
            ({"time_method": "cubic"}, "time_method must be"),
        ):
            with self.assertRaisesRegex(ValueError, message):
                sample_dataset(self.observations, self.dataset, **options)
        with self.assertRaisesRegex(ValueError, "sample_along"):
            sample_dataset(self.observations.drop(columns="sample_along"), self.dataset)


class TestWeightsByObservation(unittest.TestCase):
    """
    Unit tests for weights of levels that vary by observation.
    """

    def test_footprints(self):
        """
        Test that weights by observation apply to the means of each level over
        a footprint, which, if the same for all, give the mean of the weighted
        column.
        """
        observations = _observations()
        field = _dataset()["T"].isel(member=0, drop=True)
        weights = np.random.default_rng(2).random((60, 5))
        by_level = sample_dataset(observations, field, "T")
        sampled = sample_field(
            observations,
            field,
            method="footprint",
            weights=xr.DataArray(weights, dims=("observation", "lev")),
        )
        np.testing.assert_allclose(
            sampled["T"], (by_level["T"] * weights).sum("lev", min_count=1)
        )
        same = [
            sample_field(observations, field, method="footprint", weights=weight)
            for weight in (
                xr.DataArray(weights[0], dims="lev"),
                xr.DataArray(np.tile(weights[0], (60, 1)), dims=("observation", "lev")),
            )
        ]
        for column in ("T", "T_valid_fraction"):
            np.testing.assert_allclose(same[0][column], same[1][column])


if __name__ == "__main__":
    unittest.main()
