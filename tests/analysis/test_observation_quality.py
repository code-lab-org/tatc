"""
Unit tests for the quality of observations in tatc.analysis.
"""

import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.stats import multivariate_normal, norm
from shapely.geometry import Point

from tatc.analysis import (
    collect_footprint_observations,
    collect_footprints,
    collect_limb_observations,
    collect_observations,
    collect_occultations,
    compute_observation_quality,
    estimate_correlation_time,
    simulate_clear_sky,
    simulate_observation_errors,
)
from tatc.schemas import (
    Aircraft,
    CircularOrbit,
    Instrument,
    InstrumentPerformance,
    OccultationReceiver,
    PointedInstrument,
    RadarStation,
    Satellite,
    SunSynchronousOrbit,
    Trajectory,
)
from tatc.utils import VelocityFrame

START = datetime(2026, 3, 1, tzinfo=timezone.utc)
END = START + timedelta(days=1)
POINTS = [Point(-100, 35), Point(-60, -10)]
PERFORMANCE = InstrumentPerformance(
    reference_altitude=830e3,
    ground_sample_distance=16e3,
    signal_to_noise_ratio=100,
    signal_to_noise_exponent=2,
)


class TestObservationQuality(unittest.TestCase):
    """
    Unit tests for `compute_observation_quality`.
    """

    def setUp(self):
        self.scanner = PointedInstrument(
            name="scanner",
            field_of_regard=105.6,
            cross_track_field_of_view=105.6,
            along_track_field_of_view=1.1,
            cross_track_pixels=96,
            is_rectangular=True,
            velocity_frame=VelocityFrame.INERTIAL,
            performance=PERFORMANCE,
        )
        self.simple = Instrument(
            name="simple",
            field_of_regard=100,
            performance=InstrumentPerformance(
                reference_altitude=830e3, ground_sample_distance=1e3
            ),
        )
        self.satellite = Satellite(
            name="sat",
            orbit=SunSynchronousOrbit(
                altitude=830e3, equator_crossing_time="13:30", epoch=START
            ),
            instruments=[self.scanner, self.simple],
        )

    def test_scaled_performance(self):
        """Performance scales by its power laws to the slant range."""
        observations = collect_observations(
            POINTS, self.satellite, START, END, instrument_index=0
        )
        quality = compute_observation_quality(observations, self.satellite)
        self.assertGreater(len(quality), 0)
        ratio = quality.platform_range / 830e3
        np.testing.assert_allclose(quality.noise_scale, ratio**2)
        np.testing.assert_allclose(quality.signal_to_noise_ratio, 100 / ratio**2)
        np.testing.assert_allclose(quality.ground_sample_distance, 16e3 * ratio)
        np.testing.assert_allclose(
            quality.resolution_along,
            np.maximum(quality.sample_along, quality.spacing_along),
        )
        np.testing.assert_allclose(
            quality.resolution_cross,
            np.maximum(quality.sample_cross, quality.spacing_cross),
        )
        self.assertTrue(quality.sample_azimuth.notna().all())

    def test_without_samples(self):
        """An instrument without pixels resolves its nominal ground sample distance."""
        observations = collect_observations(
            POINTS, self.satellite, START, END, instrument_index=1
        )
        quality = compute_observation_quality(observations, self.satellite)
        self.assertGreater(len(quality), 0)
        self.assertTrue(quality.sample_along.isna().all())
        np.testing.assert_allclose(quality.noise_scale, 1)
        self.assertTrue(quality.signal_to_noise_ratio.isna().all())
        expected = 1e3 * quality.platform_range / 830e3
        np.testing.assert_allclose(quality.resolution_along, expected)
        np.testing.assert_allclose(quality.resolution_cross, expected)

    def test_without_performance(self):
        """An instrument without performance has no scaled performance."""
        satellite = self.satellite.model_copy(
            update={
                "instruments": [self.scanner.model_copy(update={"performance": None})]
            }
        )
        observations = collect_observations(POINTS, satellite, START, END)
        quality = compute_observation_quality(observations, satellite)
        self.assertTrue(
            quality[["ground_sample_distance", "noise_scale", "signal_to_noise_ratio"]]
            .isna()
            .all(axis=None)
        )
        self.assertTrue(quality.resolution_along.notna().all())

    def test_instrument_override(self):
        """A given instrument's samples and performance replace the observing one's."""
        observations = collect_observations(
            POINTS, self.satellite, START, END, instrument_index=1
        )
        quality = compute_observation_quality(
            observations, self.satellite, instrument={"simple": self.scanner}
        )
        ratio = quality.platform_range / 830e3
        np.testing.assert_allclose(quality.noise_scale, ratio**2)
        self.assertTrue(quality.sample_along.notna().all())

    def test_other_platforms(self):
        """A radar station's observations have a slant range only."""
        aircraft = Aircraft(
            name="P-3",
            trajectory=Trajectory.from_waypoints(
                [(-100.2, 35.0), (-99.8, 35.0)], START, 150.0, 8000.0
            ),
            instruments=[
                self.scanner.model_copy(
                    update={
                        "velocity_frame": VelocityFrame.EARTH_FIXED,
                        "performance": InstrumentPerformance(
                            reference_altitude=8000, signal_to_noise_ratio=50
                        ),
                    }
                )
            ],
        )
        radar = RadarStation(name="KXXX", latitude=35.0, longitude=-100.3)
        times = list(aircraft.trajectory.time)
        footprints = collect_footprints([aircraft, radar], times, elevation=3000)
        observations = collect_footprint_observations(Point(-100, 35, 3000), footprints)
        quality = compute_observation_quality(observations, [aircraft, radar])
        flown = quality[quality.aircraft.notna()]
        self.assertEqual(len(flown), 1)
        self.assertAlmostEqual(flown.signal_to_noise_ratio.iloc[0], 50)
        station = quality[quality.radar_station.notna()]
        self.assertGreater(station.platform_range.iloc[0], 20e3)
        self.assertTrue(
            station[["noise_scale", "resolution_along"]].isna().all(axis=None)
        )

    def test_limb_range_to_tangent_point(self):
        """
        The slant range of a limb scan (an observation without an instrument)
        is to its representative tangent point (its `position`), not to its
        sampled points, and it has no scaled performance.
        """
        observations = collect_limb_observations(
            self.satellite,
            [START + timedelta(minutes=m) for m in range(3)],
            scan_azimuth=0,
            scan_elevations=[10e3, 50e3, 90e3],
            scan_duration=timedelta(seconds=20),
        )
        quality = compute_observation_quality(observations, self.satellite)
        points = observations.drop(columns="position").set_geometry(
            gpd.GeoSeries(observations["position"], crs="EPSG:4326")
        )
        expected = compute_observation_quality(points, self.satellite)
        np.testing.assert_allclose(quality.platform_range, expected.platform_range)
        # without an instrument, there is no scaled performance
        self.assertTrue(quality.noise_scale.isna().all())

    def test_occultations(self):
        """
        Radio occultations, which name the satellite of their receiver in a
        `receiver` column, have the slant range to their tangent points.
        """
        receiver = Satellite(
            name="receiver",
            orbit=CircularOrbit(altitude=520e3, inclination=24, epoch=START),
            instruments=[OccultationReceiver(name="RO", max_yaw=60)],
        )
        transmitters = [
            Satellite(
                name=f"transmitter {i}",
                orbit=CircularOrbit(
                    altitude=20200e3,
                    inclination=55,
                    right_ascension_ascending_node=60 * i,
                    epoch=START,
                ),
            )
            for i in range(6)
        ]
        observations = collect_occultations(
            receiver, transmitters, START, START + timedelta(hours=3)
        )
        self.assertGreater(len(observations), 0)
        quality = compute_observation_quality(observations, receiver)
        self.assertNotIn("satellite", quality.columns)
        # from the receiver to the limb, beyond its altitude
        self.assertTrue((quality.platform_range > 520e3).all())

    def test_empty(self):
        """Empty observations get empty quality columns."""
        observations = collect_observations(
            [Point(0, 89.9)], self.satellite, START, START + timedelta(minutes=1)
        )
        quality = compute_observation_quality(observations, self.satellite)
        self.assertEqual(len(quality), 0)
        self.assertIn("noise_scale", quality.columns)


class TestObservationErrors(unittest.TestCase):
    """
    Unit tests for `simulate_observation_errors`.
    """

    def setUp(self):
        count = 20000
        self.sampled = gpd.GeoDataFrame(
            {
                "value": np.linspace(0, 1, count),
                "noise_scale": np.where(np.arange(count) % 2 == 0, 1.0, 2.0),
                "sigma": np.full(count, 0.5),
            },
            geometry=[Point(0, 0)] * count,
            crs="EPSG:4326",
        )

    def test_scaled_errors(self):
        """Errors are scaled by the noise scale, with the standard deviation given."""
        result = simulate_observation_errors(self.sampled, "value", 0.3, seed=1)
        np.testing.assert_allclose(
            result.value_error_std, 0.3 * self.sampled.noise_scale
        )
        error = result.value_observed - result.value
        even = np.arange(len(error)) % 2 == 0
        self.assertAlmostEqual(np.std(error[even]), 0.3, delta=0.01)
        self.assertAlmostEqual(np.std(error[~even]), 0.6, delta=0.02)
        self.assertAlmostEqual(np.mean(error), 0.0, delta=0.01)

    def test_reproducible(self):
        """Errors of the same seed are the same."""
        first = simulate_observation_errors(self.sampled, "value", 0.3, seed=7)
        second = simulate_observation_errors(self.sampled, "value", 0.3, seed=7)
        third = simulate_observation_errors(self.sampled, "value", 0.3, seed=8)
        np.testing.assert_array_equal(first.value_observed, second.value_observed)
        self.assertFalse(np.allclose(first.value_observed, third.value_observed))

    def test_columns_and_bias(self):
        """Standard deviations and biases may be columns; scaling may be off."""
        result = simulate_observation_errors(
            self.sampled, "value", "sigma", noise_scale=False, bias=1.0, seed=2
        )
        np.testing.assert_allclose(result.value_error_std, 0.5)
        error = result.value_observed - result.value
        self.assertAlmostEqual(np.mean(error), 1.0, delta=0.02)
        result = simulate_observation_errors(
            self.sampled, "value", 0.0, noise_scale="sigma", bias="sigma"
        )
        np.testing.assert_allclose(result.value_observed, result.value + 0.5)

    def test_without_noise_scale(self):
        """Without a noise scale column, scaling needs compute_observation_quality."""
        sampled = self.sampled.drop(columns="noise_scale")
        with self.assertRaisesRegex(ValueError, "compute_observation_quality"):
            simulate_observation_errors(sampled, "value", 0.3)
        missing = self.sampled.assign(noise_scale=np.nan)
        result = simulate_observation_errors(missing, "value", 0.3)
        np.testing.assert_allclose(result.value_error_std, 0.3)
        with self.assertRaisesRegex(ValueError, "no column"):
            simulate_observation_errors(self.sampled, "other", 0.3)


def _looks(hours, chance, places=(Point(0, 0),)):
    """Observations of places, each at hours after a start, with a chance."""
    start = datetime(2026, 1, 1, tzinfo=timezone.utc)
    rows = [(place, hour) for place in places for hour in hours]
    return gpd.GeoDataFrame(
        {
            "target_hash": [str(place) for place, _ in rows],
            "epoch": [start + timedelta(hours=float(hour)) for _, hour in rows],
            "chance": chance,
        },
        geometry=[place for place, _ in rows],
        crs="EPSG:4326",
    )


class TestClearSky(unittest.TestCase):
    """
    Tests simulating whether observations are clear of clouds.
    """

    def test_independent(self):
        """
        Tests that independent observations succeed with their chances.
        """
        looks = _looks(np.arange(20000), 0.3)
        clear = simulate_clear_sky(looks, "chance", seed=1).clear.to_numpy()
        self.assertAlmostEqual(clear.mean(), 0.3, delta=0.01)
        both = np.mean(clear[1:] & clear[:-1])
        self.assertAlmostEqual(both, 0.09, delta=0.01)

    def test_persistent(self):
        """
        Tests that observations a day apart, with a correlation time of a
        day, succeed together as the Gaussian copula of their correlation
        `exp(-1)` gives, in each realization.
        """
        looks = _looks(np.arange(0, 24 * 4000, 24), 0.3)
        simulated = simulate_clear_sky(
            looks,
            "chance",
            correlation_time=timedelta(days=1),
            realizations=3,
            seed=2,
        )
        self.assertEqual(len(simulated), 3 * len(looks))
        threshold = norm.ppf(0.3)
        rho = np.exp(-1)
        expected = multivariate_normal(cov=[[1, rho], [rho, 1]]).cdf(
            [threshold, threshold]
        )
        for _, realization in simulated.groupby("realization"):
            clear = realization.clear.to_numpy()
            self.assertAlmostEqual(clear.mean(), 0.3, delta=0.03)
            self.assertAlmostEqual(
                np.mean(clear[1:] & clear[:-1]), expected, delta=0.02
            )

    def test_simultaneous_and_targets(self):
        """
        Tests that simultaneous observations of a target agree, that those of
        other targets are independent, and that certain chances hold.
        """
        looks = _looks([0, 0, 5, 5], 0.5, places=[Point(0, 0), Point(1, 1)])
        looks = looks.loc[np.tile(np.arange(len(looks)), 2000)].reset_index(drop=True)
        looks["target_hash"] = [
            f"{h}-{i // 8}" for i, h in enumerate(looks.target_hash)
        ]
        clear = (
            simulate_clear_sky(
                looks, "chance", correlation_time=timedelta(hours=1), seed=3
            )
            .clear.to_numpy()
            .reshape(-1, 8)
        )
        np.testing.assert_array_equal(clear[:, 0], clear[:, 1])
        # 5 h apart (a correlation of exp(-5)) and other targets, nearly independent
        self.assertAlmostEqual(np.mean(clear[:, 0] & clear[:, 2]), 0.25, delta=0.04)
        self.assertAlmostEqual(np.mean(clear[:, 0] & clear[:, 4]), 0.25, delta=0.04)
        looks["chance"] = np.where(np.arange(len(looks)) % 2 == 0, 1.0, 0.0)
        certain = simulate_clear_sky(looks, "chance", seed=4).clear.to_numpy()
        np.testing.assert_array_equal(certain, np.arange(len(looks)) % 2 == 0)

    def test_reproducible_and_invalid(self):
        """
        Tests that a seed reproduces the successes, and that invalid chances,
        correlation times, and realizations are rejected.
        """
        looks = _looks(np.arange(50), 0.5)
        first = simulate_clear_sky(looks, "chance", seed=5, name="sunny")
        second = simulate_clear_sky(looks, "chance", seed=5, name="sunny")
        np.testing.assert_array_equal(first.sunny, second.sunny)
        with self.assertRaises(ValueError):
            simulate_clear_sky(looks.assign(chance=1.5), "chance")
        with self.assertRaises(ValueError):
            simulate_clear_sky(looks, "chance", correlation_time=timedelta(0))
        with self.assertRaises(ValueError):
            simulate_clear_sky(looks, "chance", realizations=0)

    def test_without_times(self):
        """
        Tests that an observation without a time succeeds independently and
        leaves the others (also of other targets) to their chances.
        """
        looks = _looks(np.arange(400), 0.999, places=[Point(0, 0), Point(1, 1)])
        looks.loc[3, "epoch"] = pd.NaT
        clear = simulate_clear_sky(
            looks, "chance", correlation_time=timedelta(days=1), seed=6
        ).clear
        self.assertGreater(clear.drop(index=3).mean(), 0.99)


def _weather(steps, rho, seed=7):
    """A daily series of an AR(1) process of the correlation `rho` a day."""
    generator = np.random.default_rng(seed)
    values = np.empty(steps)
    values[0] = generator.standard_normal()
    for i in range(1, steps):
        values[i] = rho * values[i - 1] + np.sqrt(1 - rho**2) * (
            generator.standard_normal()
        )
    times = pd.date_range("2000-01-01 10:30", periods=steps, freq="D", tz="UTC")
    return pd.Series(values, index=times)


class TestCorrelationTime(unittest.TestCase):
    """
    Tests estimating the correlation time of the weather.
    """

    def test_persistent(self):
        """
        Tests that the correlation time of an AR(1) process is recovered,
        also of values transformed monotonically within each month.
        """
        weather = _weather(20000, np.exp(-1 / 1.5))
        estimated = estimate_correlation_time(weather)
        self.assertAlmostEqual(estimated / timedelta(days=1), 1.5, delta=0.1)
        # cloud fractions from the weather, with a season of each month
        season = np.cos(2 * np.pi * weather.index.month / 12)
        cloud = norm.cdf(weather + season)
        seasonal = estimate_correlation_time(pd.Series(cloud, index=weather.index))
        self.assertAlmostEqual(seasonal / estimated, 1.0, places=9)
        self.assertGreater(
            estimate_correlation_time(
                pd.Series(cloud, index=weather.index), by_month=False
            ),
            seasonal,
        )

    def test_independent_and_invalid(self):
        """
        Tests that values uncorrelated a step apart have no correlation time,
        and that irregular series, too few values, and lags are rejected.
        """
        weather = _weather(5000, -0.3)
        self.assertIsNone(estimate_correlation_time(weather))
        with self.assertRaises(ValueError):
            estimate_correlation_time(weather.drop(weather.index[10]))
        with self.assertRaises(ValueError):
            estimate_correlation_time(weather.iloc[:5])
        with self.assertRaises(ValueError):
            estimate_correlation_time(weather, max_lag=0)
