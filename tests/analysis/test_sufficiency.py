"""
Unit tests for methods to assess the statistical sufficiency of observations.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib.util
import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point

from tatc.analysis import (
    compare_sampled_means,
    compute_local_time_coverage,
    compute_local_time_trajectories,
    compute_revisit_statistics,
    estimate_sampling_error,
    sample_field,
    sampling_error_variance,
)
from tatc.utils import hash_geometry

HAS_XARRAY = importlib.util.find_spec("xarray") is not None
START = datetime(2026, 1, 1, tzinfo=timezone.utc)
DAY = timedelta(days=1)


def _observations(samples):
    """Observations of points (longitude, latitude) at hours after the start."""
    rows = [
        {
            "geometry": Point(lon, lat),
            "target_hash": hash_geometry(Point(lon, lat)),
            "epoch": START + timedelta(hours=hour),
        }
        for (lon, lat), hours in samples.items()
        for hour in hours
    ]
    return gpd.GeoDataFrame(rows, crs="EPSG:4326")


def _no_observations():
    """Observations without any rows (as of targets never observed)."""
    return gpd.GeoDataFrame(
        {"target_hash": [], "epoch": pd.to_datetime([], utc=True)},
        geometry=[],
        crs="EPSG:4326",
    )


# targets, none of them observed by `_no_observations`
UNOBSERVED = gpd.GeoSeries([Point(0, 0), Point(10, 0)], crs="EPSG:4326")


class TestSamplingErrorVariance(unittest.TestCase):
    """
    Unit tests for the variance of sampling errors.
    """

    def test_limits(self):
        """Independent samples give 1/n; dense samples give no error."""
        length = 1000.0
        # samples far apart relative to the decorrelation time
        sparse = sampling_error_variance(np.linspace(50, 950, 10), length, 1.0)
        self.assertAlmostEqual(sparse, 1 / 10, delta=0.01)
        dense = sampling_error_variance(np.arange(0.5, 1000, 1.0), length, 10.0)
        self.assertLess(dense, 0.001)
        # a field that hardly varies over the period is estimated by one sample
        self.assertLess(sampling_error_variance([500.0], length, 1e6), 0.01)
        self.assertTrue(np.isnan(sampling_error_variance([], length, 1.0)))
        # samples closer than the decorrelation time repeat each other
        clustered = sampling_error_variance(np.linspace(0, 1, 10), length, 10.0)
        self.assertGreater(clustered, 0.5)
        with self.assertRaises(ValueError):
            sampling_error_variance([1.0], 0, 1.0)

    def test_monte_carlo(self):
        """The variance matches simulations of a first-order Markov process."""
        rng = np.random.default_rng(0)
        dt, length, scale = 0.1, 48.0, 3.0
        steps = int(length / dt)
        rho = np.exp(-dt / scale)
        n = 4000
        x = np.empty((n, steps))
        x[:, 0] = rng.normal(size=n)
        noise = rng.normal(size=(n, steps)) * np.sqrt(1 - rho**2)
        for k in range(1, steps):
            x[:, k] = rho * x[:, k - 1] + noise[:, k]
        grid = (np.arange(steps) + 0.5) * dt
        for times in ([10.0, 22.0, 34.0, 46.0], [12.0, 13.0, 14.0], [24.0]):
            index = [int(t / dt) for t in times]
            errors = x[:, index].mean(axis=1) - x.mean(axis=1)
            expected = sampling_error_variance(grid[index], length, scale)
            self.assertAlmostEqual(np.var(errors) / expected, 1, delta=0.08)


class TestEstimateSamplingError(unittest.TestCase):
    """
    Unit tests for estimates of sampling errors.
    """

    def test_targets(self):
        """Each target's error follows its samples, and unobserved targets have none."""
        observations = _observations(
            {(0, 0): [2, 8, 14, 20], (10, 0): [2, 3], (20, 0): [12]}
        )
        targets = gpd.GeoSeries([Point(0, 0), Point(10, 0), Point(20, 0), Point(30, 0)])
        error = estimate_sampling_error(
            observations,
            START,
            START + DAY,
            timedelta(hours=1),
            standard_deviation=2.0,
            targets=targets,
        )
        self.assertEqual(list(error.samples), [4, 2, 1, 0])
        self.assertTrue(
            error.relative_error[0] < error.relative_error[1] < error.relative_error[2]
        )
        np.testing.assert_allclose(
            error.sampling_error[:3], 2 * error.relative_error[:3]
        )
        self.assertTrue(np.isnan(error.relative_error[3]))
        self.assertEqual(error.effective_samples[3], 0)
        # four samples six hours apart are nearly independent; two an hour apart are not
        self.assertAlmostEqual(error.effective_samples[0], 4, delta=0.5)
        self.assertLess(error.effective_samples[1], 2)

    def test_without_observations(self):
        """Without any observations, every target has no samples and no error."""
        error = estimate_sampling_error(
            _no_observations(),
            START,
            START + DAY,
            timedelta(hours=1),
            standard_deviation=2.0,
            targets=UNOBSERVED,
        )
        self.assertEqual(len(error), 2)
        self.assertEqual(list(error.samples), [0, 0])
        self.assertTrue(error.relative_error.isna().all())
        self.assertTrue(error.sampling_error.isna().all())
        self.assertEqual(list(error.effective_samples), [0, 0])
        # nor are there targets, if none is given
        self.assertEqual(
            len(
                estimate_sampling_error(
                    _no_observations(), START, START + DAY, timedelta(hours=1)
                )
            ),
            0,
        )

    def test_standard_deviation_by_target(self):
        """The standard deviation may differ between targets."""
        observations = _observations({(0, 0): [6, 18], (10, 0): [6, 18]})
        sigma = {hash_geometry(Point(0, 0)): 1.0, hash_geometry(Point(10, 0)): 3.0}
        error = estimate_sampling_error(
            observations, START, START + DAY, timedelta(hours=2), sigma
        )
        self.assertAlmostEqual(error.sampling_error[1], 3 * error.sampling_error[0])


class TestDecorrelationByTarget(unittest.TestCase):
    """
    Unit tests for decorrelation times of each target.
    """

    def test_by_target(self):
        """Each target may have its own decorrelation time."""
        observations = _observations({(0, 0): [6, 7], (10, 0): [6, 7]})
        scales = {
            hash_geometry(Point(0, 0)): timedelta(minutes=10),
            hash_geometry(Point(10, 0)): timedelta(hours=10),
        }
        error = estimate_sampling_error(observations, START, START + DAY, scales)
        # samples an hour apart are independent for the shorter decorrelation time
        self.assertAlmostEqual(error.effective_samples[0], 2, delta=0.01)
        self.assertLess(error.effective_samples[1], 1.2)
        single = estimate_sampling_error(
            observations, START, START + DAY, timedelta(minutes=10)
        )
        self.assertAlmostEqual(single.relative_error[0], error.relative_error[0])

    def test_groups_of_different_sizes(self):
        """The terms of groups computed together equal those of each alone."""
        # pylint: disable=import-outside-toplevel
        from tatc.analysis.sufficiency import _error_terms, _error_terms_by_group

        rng = np.random.default_rng(1)
        sizes = [0, 1, 2, 7, 30]
        codes = np.repeat(np.arange(len(sizes)), sizes)
        seconds = rng.uniform(0, 86400, len(codes))
        shuffle = rng.permutation(len(codes))
        scales = np.array([600.0, 3600.0, 7200.0, 1800.0, 10800.0])
        counts, pairs, variance = _error_terms_by_group(
            seconds[shuffle], codes[shuffle], len(sizes), 86400.0, scales
        )
        self.assertEqual(list(counts), sizes)
        self.assertTrue(np.isnan(pairs[0]) and np.isnan(variance[0]))
        for group in range(1, len(sizes)):
            expected = _error_terms(seconds[codes == group], 86400.0, scales[group])
            self.assertAlmostEqual(pairs[group], expected[0], places=12)
            self.assertAlmostEqual(variance[group], expected[1], places=12)


class TestRevisitStatistics(unittest.TestCase):
    """
    Unit tests for revisit statistics.
    """

    def test_gaps(self):
        """Revisits are between samples; gaps include the edges of the period."""
        observations = _observations({(0, 0): [1, 3, 11], (10, 0): [12]})
        targets = gpd.GeoSeries([Point(0, 0), Point(10, 0), Point(20, 0)])
        stats = compute_revisit_statistics(
            observations, START, START + DAY, quantiles=(0.5,), targets=targets
        )
        self.assertEqual(list(stats.samples), [3, 1, 0])
        self.assertEqual(stats.revisit[0], timedelta(hours=5))
        self.assertEqual(stats["revisit p50"][0], timedelta(hours=5))
        self.assertEqual(stats.max_gap[0], timedelta(hours=13))
        self.assertEqual(stats.max_gap[1], timedelta(hours=12))
        self.assertTrue(pd.isna(stats.revisit[1]))
        self.assertEqual(stats.max_gap[2], DAY)
        # targets given as a data frame keep their other columns
        frame = gpd.GeoDataFrame({"region": ["a", "b", "c"]}, geometry=targets)
        named = compute_revisit_statistics(
            observations, START, START + DAY, targets=frame
        )
        self.assertListEqual(list(named.region), ["a", "b", "c"])
        self.assertListEqual(
            list(named.columns[:4]), ["target_hash", "geometry", "region", "samples"]
        )

    def test_without_observations(self):
        """Without any observations, every target's gap is the whole period."""
        stats = compute_revisit_statistics(
            _no_observations(), START, START + DAY, targets=UNOBSERVED
        )
        self.assertEqual(list(stats.samples), [0, 0])
        self.assertTrue(stats.revisit.isna().all())
        self.assertTrue(stats["revisit p90"].isna().all())
        self.assertTrue((stats.max_gap == DAY).all())


class TestLocalTimeCoverage(unittest.TestCase):
    """
    Unit tests for local time coverage.
    """

    def test_bins(self):
        """Samples are binned by local mean solar time."""
        # at 90 degrees east, local time is six hours after universal time
        observations = _observations({(90, 0): [0, 1, 12], (-90, 0): [10, 22]})
        coverage = compute_local_time_coverage(observations, bins=4)
        east = coverage.iloc[0]
        self.assertEqual(east["local 06:00"], 2)
        self.assertEqual(east["local 18:00"], 1)
        self.assertEqual(east.local_bins_sampled, 2)
        west = coverage.iloc[1]
        # 04:00 and 16:00 local time
        self.assertEqual((west["local 00:00"], west["local 12:00"]), (1, 1))
        self.assertEqual(west.local_time_coverage, 0.5)
        with self.assertRaises(ValueError):
            compute_local_time_coverage(observations, bins=0)

    def test_without_observations(self):
        """Without any observations, no target samples any time of day."""
        coverage = compute_local_time_coverage(
            _no_observations(), bins=4, targets=UNOBSERVED
        )
        self.assertEqual(len(coverage), 2)
        self.assertEqual(coverage["local 00:00"].sum(), 0)
        self.assertEqual(list(coverage.local_bins_sampled), [0, 0])
        self.assertEqual(list(coverage.local_time_coverage), [0, 0])


def _track(satellite, minutes, local_hours, latitudes):
    """A satellite's samples at minutes after the start, at local times (hours)."""
    times = [START + timedelta(minutes=m) for m in minutes]
    longitudes = [
        ((hour - (t.hour + t.minute / 60)) * 15 + 180) % 360 - 180
        for t, hour in zip(times, local_hours)
    ]
    return gpd.GeoDataFrame(
        {"satellite": satellite, "time": times},
        geometry=[Point(lon, lat) for lon, lat in zip(longitudes, latitudes)],
        crs="EPSG:4326",
    )


class TestLocalTimeTrajectories(unittest.TestCase):
    """
    Unit tests for local time trajectories.
    """

    def test_sides(self):
        """Samples are grouped by satellite, side of the orbit, and interval."""
        minutes = [0, 10, 20, 30, 40, 50, 60 * 24 + 5, 60 * 24 + 15]
        track = pd.concat(
            [
                _track(
                    "a",
                    minutes,
                    [10, 10.5, 11, 22, 22.5, 23, 9, 9],
                    [0, 10, 20, 30, 20, 10, 0, 10],
                ),
                _track("b", [0, 10], [3, 3], [5, 0]),
            ],
            ignore_index=True,
        )
        result = compute_local_time_trajectories(track)
        a = result[result.satellite == "a"].set_index(["side", "start"])
        first = START.replace(tzinfo=None)
        ascending = a.loc[("ascending", pd.Timestamp(first, tz="UTC"))]
        # the latitude rises to the fourth sample, then falls
        self.assertEqual(ascending.samples, 3)
        self.assertAlmostEqual(ascending.local_time, 10.5)
        self.assertAlmostEqual(ascending.local_time_std, 0.5)
        descending = a.loc[("descending", pd.Timestamp(first, tz="UTC"))]
        self.assertEqual(descending.samples, 3)
        self.assertAlmostEqual(descending.local_time, 22.5)
        second = a.loc[
            ("ascending", pd.Timestamp(first, tz="UTC") + pd.Timedelta(days=1))
        ]
        self.assertEqual(second.samples, 2)
        self.assertAlmostEqual(second.local_time, 9)
        b = result[result.satellite == "b"]
        self.assertEqual(list(b.side), ["descending"])
        self.assertEqual(
            list(result.columns),
            ["satellite", "side", "start", "samples", "local_time", "local_time_std"],
        )

    def test_instruments(self):
        """A satellite's rows at the same time (of its instruments) are one
        sample, whose side is that of the satellite's motion."""
        track = _track("a", [0, 10, 20, 30], [10, 10.5, 22, 22.5], [0, 10, 20, 10])
        both = pd.concat([track, track], ignore_index=True)
        result = compute_local_time_trajectories(both)
        expected = compute_local_time_trajectories(track)
        pd.testing.assert_frame_equal(result, expected)
        self.assertEqual(list(result.side), ["ascending", "descending"])
        self.assertEqual(list(result.samples), [2, 2])

    def test_midnight(self):
        """The median and spread are continuous across midnight."""
        track = _track("a", [0, 10, 20], [23.8, 0.0, 0.2], [0, 1, 2])
        result = compute_local_time_trajectories(track, interval=timedelta(hours=6))
        self.assertEqual(len(result), 1)
        self.assertAlmostEqual(result.local_time.iloc[0], 0.0, places=9)
        self.assertAlmostEqual(result.local_time_std.iloc[0], 0.2, places=9)
        # intervals from a given start
        result = compute_local_time_trajectories(
            track, interval=timedelta(minutes=15), start=START - timedelta(minutes=5)
        )
        self.assertEqual(list(result.samples), [1, 2])

    def test_errors(self):
        """The track needs satellites, and intervals must be positive."""
        track = _track("a", [0, 10], [1, 1], [0, 1])
        with self.assertRaises(ValueError):
            compute_local_time_trajectories(track.drop(columns="satellite"))
        with self.assertRaises(ValueError):
            compute_local_time_trajectories(track, interval=timedelta(0))

    def test_empty(self):
        """A track without samples has no intervals, of the same types."""
        track = _track("a", [0, 10], [1, 1], [0, 1])
        some = compute_local_time_trajectories(track)
        none = compute_local_time_trajectories(track.iloc[:0])
        self.assertEqual(len(none), 0)
        self.assertListEqual(list(none.columns), list(some.columns))
        self.assertEqual(str(none["start"].dt.tz), "UTC")
        for column in ("samples", "local_time", "local_time_std"):
            self.assertEqual(none[column].dtype, some[column].dtype)


class TestOverlappingSamples(unittest.TestCase):
    """
    Unit tests for merging the overlapping observations of a target, and
    for finding the times of observations.
    """

    def setUp(self):
        point = Point(0, 0)

        def observation(satellite, start, end, epoch):
            return {
                "geometry": point,
                "target_hash": hash_geometry(point),
                "satellite": satellite,
                "instrument": "imager",
                "start": START + timedelta(hours=start),
                "epoch": START + timedelta(hours=epoch),
                "end": START + timedelta(hours=end),
            }

        # two satellites observe at once (overlapping), then one alone
        self.observations = gpd.GeoDataFrame(
            [
                observation("A", 1.0, 1.2, 1.1),
                observation("B", 1.1, 1.3, 1.3),
                observation("A", 7.0, 7.2, 7.1),
            ],
            crs="EPSG:4326",
        )

    def test_merged_samples(self):
        """
        Each observation is a sample by default; with `merge_overlapping`,
        overlapping observations are one sample (at the midpoint of their
        times), as `reduce_observations` counts them.
        """
        from tatc.analysis import aggregate_observations, reduce_observations

        raw = compute_revisit_statistics(self.observations, START, START + DAY)
        self.assertEqual(raw.samples[0], 3)
        self.assertEqual(raw.revisit[0], timedelta(hours=3))
        merged = compute_revisit_statistics(
            self.observations, START, START + DAY, merge_overlapping=True
        )
        reduced = reduce_observations(aggregate_observations(self.observations))
        self.assertEqual(merged.samples[0], 2)
        self.assertEqual(merged.samples[0], reduced.samples[0])
        self.assertEqual(merged.revisit[0], timedelta(hours=7.1 - 1.2))
        error = estimate_sampling_error(
            self.observations, START, START + DAY, DAY, merge_overlapping=True
        )
        self.assertEqual(error.samples[0], 2)
        coverage = compute_local_time_coverage(
            self.observations, bins=24, merge_overlapping=True
        )
        self.assertEqual(coverage.local_bins_sampled[0], 2)
        self.assertEqual(coverage["local 01:00"][0], 1)

    def test_time_columns(self):
        """
        The time of an observation is its `epoch`, `time`, or else the
        midpoint of its `start` and `end` (as of regions without epochs).
        """
        timed = self.observations.rename(columns={"epoch": "time"})
        periods = self.observations.drop(columns="epoch")
        for observations, revisit in (
            (timed, 7.1 - 1.2),
            (periods, 7.1 - 1.15),
        ):
            stats = compute_revisit_statistics(
                observations, START, START + DAY, merge_overlapping=True
            )
            self.assertAlmostEqual(
                stats.revisit[0] / timedelta(hours=1), revisit, places=9
            )
        stats = compute_revisit_statistics(
            self.observations,
            START,
            START + DAY,
            time_column="start",
            merge_overlapping=True,
        )
        self.assertAlmostEqual(stats.revisit[0] / timedelta(hours=1), 5.95, places=9)
        with self.assertRaisesRegex(ValueError, "must have a time"):
            compute_revisit_statistics(periods.drop(columns="end"), START, START + DAY)


@unittest.skipUnless(HAS_XARRAY, "requires xarray")
class TestSampleField(unittest.TestCase):
    """
    Unit tests for sampling fields.
    """

    def setUp(self):
        import xarray as xr  # pylint: disable=import-outside-toplevel

        times = pd.date_range("2026-01-01", periods=25, freq="h")
        lat = np.arange(-10.0, 11.0, 1.0)
        lon = np.arange(0.0, 360.0, 1.0)
        hours = np.arange(25, dtype=float)
        # a field linear in time, latitude, and longitude (0-360)
        values = (
            hours[:, None, None] + 10 * lat[None, :, None] + 0.1 * lon[None, None, :]
        )
        self.field = xr.DataArray(
            values,
            dims=("time", "lat", "lon"),
            coords={"time": times, "lat": lat, "lon": lon},
            name="temperature",
        )

    def test_linear(self):
        """Linear interpolation recovers a linear field, across longitude conventions."""
        observations = _observations({(10.5, 2.25): [3.5], (-20, -1): [6]})
        sampled = sample_field(observations, self.field, method="linear")
        expected = [3.5 + 22.5 + 1.05, 6 - 10 + 0.1 * 340]
        np.testing.assert_allclose(sampled.temperature, expected)

    def test_nearest_and_outside(self):
        """Nearest values snap to the grid; times outside the field have no value."""
        observations = _observations({(10.4, 2.2): [3.4, 30]})
        sampled = sample_field(observations, self.field, name="t")
        self.assertAlmostEqual(sampled.t[0], 3 + 20 + 1.0)
        self.assertTrue(np.isnan(sampled.t[1]))

    def test_nearest_outside_extent(self):
        """Nearest values outside a regional field's extent have no value."""
        regional = self.field.sel(lon=slice(0.0, 20.0))
        # inside, within half a spacing of the outer latitude, and outside
        observations = _observations({(10, 2): [3], (10, 10.4): [3], (10, 12): [3]})
        observations = pd.concat(
            [observations, _observations({(25, 0): [3], (-2, 0): [3]})],
            ignore_index=True,
        )
        sampled = sample_field(observations, regional, name="t")
        self.assertAlmostEqual(sampled.t[0], 3 + 20 + 1.0)
        self.assertAlmostEqual(sampled.t[1], 3 + 100 + 1.0)
        self.assertTrue(np.isnan(sampled.t[2:]).all())
        # a global field goes around in longitude: none is outside
        sampled = sample_field(_observations({(359.8, 0): [3]}), self.field, name="t")
        self.assertFalse(np.isnan(sampled.t[0]))
        comparison = compare_sampled_means(
            sample_field(_observations({(10, 2): [12]}), regional),
            regional,
            START,
            START + DAY,
            targets=gpd.GeoSeries([Point(10, 2), Point(25, 0)]),
        )
        self.assertAlmostEqual(comparison.true_mean[0], 12 + 20 + 1)
        self.assertTrue(np.isnan(comparison.true_mean[1]))

    def test_compare_means(self):
        """Sampled means are compared with the means of the field over the period."""
        observations = _observations({(10, 2): [0, 24], (20, 0): [12]})
        sampled = sample_field(observations, self.field)
        comparison = compare_sampled_means(
            sampled,
            self.field,
            START,
            START + DAY,
            targets=gpd.GeoSeries([Point(10, 2), Point(20, 0), Point(30, 0)]),
        )
        # the field's mean over hours 0 to 24 is its value at hour 12
        np.testing.assert_allclose(comparison.true_mean, [12 + 20 + 1, 12 + 2, 12 + 3])
        np.testing.assert_allclose(comparison.error[:2], [0, 0], atol=1e-9)
        self.assertEqual(list(comparison.samples), [2, 1, 0])
        self.assertTrue(np.isnan(comparison.sampled_mean[2]))

    def test_compare_means_without_observations(self):
        """Without any samples, targets have a true mean but no sampled mean."""
        sampled = sample_field(_no_observations(), self.field)
        self.assertEqual(len(sampled), 0)
        comparison = compare_sampled_means(
            sampled, self.field, START, START + DAY, targets=UNOBSERVED
        )
        np.testing.assert_allclose(comparison.true_mean, [12, 12 + 1])
        self.assertEqual(list(comparison.samples), [0, 0])
        self.assertTrue(comparison.sampled_mean.isna().all())
        self.assertTrue(comparison.error.isna().all())

    def test_compare_means_at_interval(self):
        """
        A long observation is sampled every interval, with the field at each
        time, counting the samples as `estimate_sampling_error` does.
        """
        point = Point(10, 2)
        observations = gpd.GeoDataFrame(
            {
                "target_hash": [hash_geometry(point)],
                "start": [START + timedelta(hours=6)],
                "epoch": [START + timedelta(hours=12)],
                "end": [START + timedelta(hours=18)],
            },
            geometry=[point],
            crs="EPSG:4326",
        )
        sampled = sample_field(observations, self.field)
        interval = timedelta(hours=3)
        comparison = compare_sampled_means(
            sampled, self.field, START, START + DAY, sample_interval=interval
        )
        errors = estimate_sampling_error(
            observations,
            START,
            START + DAY,
            timedelta(hours=1),
            sample_interval=interval,
        )
        self.assertEqual(list(comparison.samples), [5])
        self.assertEqual(list(comparison.samples), list(errors.samples))
        # hours 6, 9, 12, 15, and 18, whose mean is that at hour 12
        self.assertAlmostEqual(comparison.sampled_mean[0], 12 + 20 + 1.0)
        # at a later time than the epoch
        later = compare_sampled_means(
            sampled, self.field, START, START + DAY, time_column="end"
        )
        self.assertAlmostEqual(later.sampled_mean[0], 12 + 20 + 1.0)

    def test_unordered_times(self):
        """
        Test that the order of the times of the field does not matter.
        """
        observations = gpd.GeoDataFrame(
            {"epoch": [START + timedelta(hours=h) for h in (2, 5)]},
            geometry=[Point(10, 2)] * 2,
            crs="EPSG:4326",
        )
        observations["target_hash"] = hash_geometry(Point(10, 2))
        count = self.field.sizes["time"]
        orders = {
            "ascending": np.arange(count),
            "descending": np.arange(count)[::-1],
            "shuffled": np.random.default_rng(0).permutation(count),
        }
        results = {
            name: compare_sampled_means(
                sample_field(observations, self.field.isel(time=order)),
                self.field.isel(time=order),
                START,
                START + DAY / 2,
            )
            for name, order in orders.items()
        }
        self.assertTrue(np.isfinite(results["ascending"].error[0]))
        for name in ("descending", "shuffled"):
            for column in ("true_mean", "sampled_mean"):
                with self.subTest(name=name, column=column):
                    self.assertAlmostEqual(
                        results[name][column][0], results["ascending"][column][0]
                    )


class TestSampleInterval(unittest.TestCase):
    """
    Unit tests for sampling long observations at an interval.
    """

    def setUp(self):
        point = Point(0, 0)
        # a fixed platform's continuous view for a day, and a satellite's
        # five-minute pass
        self.observations = gpd.GeoDataFrame(
            {
                "target_hash": [hash_geometry(point)] * 2,
                "start": [START, START + timedelta(hours=6)],
                "epoch": [
                    START + timedelta(hours=12),
                    START + timedelta(hours=6, minutes=2.5),
                ],
                "end": [START + DAY, START + timedelta(hours=6, minutes=5)],
            },
            geometry=[point, point],
            crs="EPSG:4326",
        )

    def test_revisit_statistics(self):
        """
        Test that a continuous observation is sampled every interval, while
        a short one is a single sample.
        """
        once = compute_revisit_statistics(
            self.observations.iloc[:1], START, START + DAY
        )
        self.assertEqual(once.samples[0], 1)
        self.assertEqual(once.max_gap[0], timedelta(hours=12))
        hourly = compute_revisit_statistics(
            self.observations, START, START + DAY, sample_interval=timedelta(hours=1)
        )
        self.assertEqual(hourly.samples[0], 25 + 1)
        self.assertEqual(hourly.max_gap[0], timedelta(hours=1))

    def test_sampling_error_and_local_time(self):
        """
        Test that a continuous observation is worth the samples of the
        interval in the sampling error and the local time coverage.
        """
        kwargs = {"decorrelation_time": timedelta(hours=6)}
        once = estimate_sampling_error(
            self.observations.iloc[:1], START, START + DAY, **kwargs
        )
        hourly = estimate_sampling_error(
            self.observations.iloc[:1],
            START,
            START + DAY,
            sample_interval=timedelta(hours=1),
            **kwargs,
        )
        self.assertEqual(once.effective_samples[0], 1)
        self.assertGreater(hourly.effective_samples[0], 2)
        self.assertLess(hourly.relative_error[0], once.relative_error[0])
        coverage = compute_local_time_coverage(
            self.observations.iloc[:1], sample_interval=timedelta(hours=1)
        )
        self.assertEqual(coverage.local_bins_sampled[0], 8)
        with self.assertRaisesRegex(ValueError, "positive"):
            compute_local_time_coverage(self.observations, sample_interval=timedelta(0))

    def test_merged(self):
        """
        Test that merged observations are sampled over their merged period.
        """
        merged = compute_revisit_statistics(
            self.observations,
            START,
            START + DAY,
            merge_overlapping=True,
            sample_interval=timedelta(hours=1),
        )
        # every hour from the midpoint of the epochs (09:01:15) within the day
        self.assertEqual(merged.samples[0], 24)
        self.assertLessEqual(merged.max_gap[0], timedelta(hours=1))


class TestPeriods(unittest.TestCase):
    """
    Unit tests for the period, quantiles, and targets of the statistics.
    """

    def setUp(self):
        self.end = START + timedelta(hours=4)
        self.within = _observations({(0, 0): [0, 1, 3]})
        # also observed before the period and after it
        self.around = _observations({(0, 0): [-12, 0, 1, 3, 48]})

    def test_samples_outside_period(self):
        """
        Test that samples outside the period are left out of the statistics.
        """
        for function, args in (
            (compute_revisit_statistics, ()),
            (estimate_sampling_error, (timedelta(hours=1),)),
        ):
            pd.testing.assert_frame_equal(
                pd.DataFrame(function(self.around, START, self.end, *args)),
                pd.DataFrame(function(self.within, START, self.end, *args)),
            )

    @unittest.skipUnless(HAS_XARRAY, "requires xarray")
    def test_sampled_means_outside_period(self):
        """
        Test that the mean of samples is that of those within the period, as
        the mean of the field is.
        """
        import xarray as xr

        field = xr.DataArray(
            np.arange(5.0)[:, None, None] * np.ones((5, 3, 3)),
            dims=("time", "lat", "lon"),
            coords={
                "time": pd.date_range("2026-01-01", periods=5, freq="h"),
                "lat": [-1.0, 0.0, 1.0],
                "lon": [-1.0, 0.0, 1.0],
            },
            name="v",
        )
        around, within = (
            compare_sampled_means(
                frame.assign(v=np.where(frame.epoch > self.end, 100.0, 1.0)),
                field,
                START,
                self.end,
            )
            for frame in (self.around, self.within)
        )
        pd.testing.assert_frame_equal(pd.DataFrame(around), pd.DataFrame(within))

    def test_quantiles(self):
        """
        Test that close quantiles have columns of their own, and that those
        repeated or not from 0 to 1 raise a `ValueError`.
        """
        result = compute_revisit_statistics(
            self.within, START, self.end, quantiles=(0.5, 0.995, 1)
        )
        self.assertLessEqual(
            {"revisit p50", "revisit p99.5", "revisit p100"}, set(result.columns)
        )
        for quantiles in ((0.5, 0.5), (0.5, 1.5)):
            with self.assertRaises(ValueError):
                compute_revisit_statistics(
                    self.within, START, self.end, quantiles=quantiles
                )

    def test_targets(self):
        """
        Test that targets are those of the active geometry, in any coordinate
        reference system.
        """
        expected = compute_revisit_statistics(
            self.within, START, self.end, targets=UNOBSERVED
        )
        named = gpd.GeoDataFrame(
            {"geometry": ["a", "b"], "place": UNOBSERVED},
            geometry="place",
            crs="EPSG:4326",
        )
        for targets in (named, UNOBSERVED.to_crs("EPSG:3857")):
            result = compute_revisit_statistics(
                self.within, START, self.end, targets=targets
            )
            self.assertEqual(len(result), len(expected))
            self.assertListEqual(list(result.samples), list(expected.samples))

    def test_local_time_labels(self):
        """
        Test that the bins of local time that do not start on a whole minute
        have labels of distinct times of day.
        """
        result = compute_local_time_coverage(self.within, bins=121)
        labels = [c for c in result.columns if str(c).startswith("local")]
        self.assertFalse(any(":60" in label for label in labels))
        self.assertEqual(len(set(labels)), len(labels))
