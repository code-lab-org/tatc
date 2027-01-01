"""
Unit tests for the tatc.analysis.response module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import functools
import itertools
import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.stats import norm
from shapely.geometry import Point

from tatc.analysis import (
    compute_event_responses,
    compute_latencies,
    compute_response_statistics,
    estimate_onset_density,
    select_captures,
)
from tatc.utils.geometry import hash_geometry

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
END = START + timedelta(hours=10)
PLACE = Point(10, 20)
OTHER = Point(0, 0)


def _observations(looks):
    """
    Observations of places at hours from the start, each with the hours of
    its downlink (`None` for none): {place: [(hour, downlink hour), ...]}.
    """
    rows = [
        (place, hour, downlink)
        for place, items in looks.items()
        for hour, downlink in items
    ]
    return gpd.GeoDataFrame(
        {
            "target_hash": [hash_geometry(place) for place, _, _ in rows],
            "epoch": [START + timedelta(hours=hour) for _, hour, _ in rows],
            "downlinked": pd.to_datetime(
                [
                    None if downlink is None else START + timedelta(hours=downlink)
                    for _, _, downlink in rows
                ],
                utc=True,
            ),
        },
        geometry=[place for place, _, _ in rows],
        crs="EPSG:4326",
    )


def _brute_force(looks, delivered):
    """
    The waits (hours, NaN if not answered) of onsets every second of the
    period (at the middle of each), answered by the next look (or the
    earliest delivery of the looks at or after the onset).
    """
    times = np.array([hour for hour, _ in looks]) * 3600
    answers = (
        np.array([np.inf if d is None else d for _, d in looks]) * 3600
        if delivered
        else times
    )
    onsets = np.arange(0, (END - START).total_seconds()) + 0.5
    # the answers of the looks at or after each onset (of the others, never)
    later = np.where(times >= onsets[:, None], answers, np.inf)
    waits = (later.min(axis=1) - onsets) / 3600
    return np.where(np.isfinite(waits), waits, np.nan)


class TestResponseStatistics(unittest.TestCase):
    """
    Tests the statistics of responses to events at uniform onsets.
    """

    LOOKS = [(1.0, 3.0), (1.5, 2.0), (4.0, 7.0), (9.0, None)]

    def _check(self, delivered):
        waits = _brute_force(self.LOOKS, delivered)
        answered = ~np.isnan(waits)
        statistics = compute_response_statistics(
            _observations({PLACE: self.LOOKS}),
            START,
            END,
            quantiles=(0.25, 0.5, 0.9),
            deadline=timedelta(hours=1),
            delivered=delivered,
        ).iloc[0]
        hours = timedelta(hours=1)
        self.assertAlmostEqual(statistics.responded, answered.mean(), places=6)
        self.assertAlmostEqual(
            statistics.response / hours, waits[answered].mean(), places=3
        )
        for q in (0.25, 0.5, 0.9):
            self.assertAlmostEqual(
                statistics[f"response p{round(100 * q)}"] / hours,
                np.quantile(waits[answered], q),
                delta=1e-3,
            )
        self.assertAlmostEqual(
            statistics.max_response / hours, np.nanmax(waits), delta=1e-3
        )
        self.assertAlmostEqual(
            statistics.within_deadline,
            np.mean(answered & (np.nan_to_num(waits, nan=np.inf) <= 1)),
            places=4,
        )

    def test_first_looks(self):
        """
        Tests the waits for the next look against brute force.
        """
        self._check(delivered=False)

    def test_deliveries(self):
        """
        Tests the waits for the earliest delivery against brute force.
        """
        self._check(delivered=True)

    def test_mean_of_gaps(self):
        """
        Tests that the mean wait for a look is the sum of the squares of the
        gaps over twice the period, for looks that end the period.
        """
        statistics = compute_response_statistics(
            _observations({PLACE: [(2.0, None), (5.0, None), (10.0, None)]}),
            START,
            END,
        ).iloc[0]
        self.assertAlmostEqual(statistics.responded, 1)
        self.assertAlmostEqual(
            statistics.response / timedelta(hours=1), (4 + 9 + 25) / (2 * 10)
        )

    def test_targets_without_observations(self):
        """
        Tests that targets without observations answer no onsets.
        """
        statistics = compute_response_statistics(
            _observations({PLACE: self.LOOKS}),
            START,
            END,
            deadline=timedelta(hours=1),
            targets=gpd.GeoSeries([PLACE, OTHER], crs="EPSG:4326"),
        )
        self.assertEqual(len(statistics), 2)
        other = statistics.iloc[1]
        self.assertEqual(other.responded, 0)
        self.assertEqual(other.within_deadline, 0)
        self.assertTrue(pd.isna(other.response))
        self.assertNotIn(
            "within_deadline",
            compute_response_statistics(
                _observations({PLACE: self.LOOKS}), START, END
            ).columns,
        )

    def test_observations_without_times(self):
        """
        Tests that observations without times answer no onsets, rather than
        hiding the answers of the others.
        """
        observations = _observations({PLACE: [(1.0, None), (2.0, None)]})
        observations.loc[1, "epoch"] = pd.NaT
        statistics = compute_response_statistics(observations, START, END)
        expected = compute_response_statistics(observations.iloc[:1], START, END)
        self.assertAlmostEqual(statistics.responded.iloc[0], 0.1)
        self.assertEqual(statistics.response.iloc[0], expected.response.iloc[0])

    def test_quantile_of_all(self):
        """
        Tests that the quantile 1 is the longest wait, although rounding can
        leave the cumulative waits just short of all answered.
        """
        rng = np.random.default_rng(0)
        for _ in range(50):
            hours = np.sort(rng.uniform(0, 10, rng.integers(2, 8)))
            statistics = compute_response_statistics(
                _observations({PLACE: [(hour, None) for hour in hours]}),
                START,
                END,
                quantiles=(0.5, 1.0),
            ).iloc[0]
            self.assertAlmostEqual(
                statistics["response p100"] / timedelta(seconds=1),
                statistics.max_response / timedelta(seconds=1),
                places=3,
            )

    def test_quantile_names(self):
        """
        Tests that the columns of quantiles are named by their percentages,
        without rounding them together.
        """
        statistics = compute_response_statistics(
            _observations({PLACE: self.LOOKS}),
            START,
            END,
            quantiles=(0.5, 0.995, 1.0),
        )
        for name in ("response p50", "response p99.5", "response p100"):
            self.assertIn(name, statistics.columns)

    def test_times_without_time_zones(self):
        """
        Tests that a period without time zones raises an error, as of other
        analyses.
        """
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            compute_response_statistics(
                _observations({PLACE: self.LOOKS}),
                START.replace(tzinfo=None),
                END.replace(tzinfo=None),
            )

    def test_invalid(self):
        """
        Tests that empty periods, quantiles that are out of range or
        repeated, and deliveries without downlinks raise errors.
        """
        observations = _observations({PLACE: self.LOOKS})
        with self.assertRaises(ValueError):
            compute_response_statistics(observations, END, START)
        for quantiles in ((0.5, 1.5), (-0.1,), (0.5, 0.5)):
            with self.assertRaises(ValueError):
                compute_response_statistics(
                    observations, START, END, quantiles=quantiles
                )
        with self.assertRaises(ValueError):
            compute_response_statistics(
                observations.drop(columns="downlinked"), START, END, delivered=True
            )

    def test_extreme_quantiles(self):
        """
        Tests that the quantiles of all and of none of the onsets are the
        longest and the shortest wait.
        """
        statistics = compute_response_statistics(
            _observations({PLACE: self.LOOKS}), START, END, quantiles=(0.0, 1.0)
        ).iloc[0]
        self.assertEqual(statistics["response p0"], timedelta(0))
        self.assertAlmostEqual(
            statistics["response p100"] / statistics.max_response, 1, places=9
        )


def _density(rates):
    """
    A density of onsets of rates from hours from the start: {hour: rate}.
    """
    return pd.Series(
        list(rates.values()),
        index=pd.DatetimeIndex([START + timedelta(hours=h) for h in rates]),
    )


def _rates_per_second(rates):
    """
    The rate of onsets every second of the period (at the middle of each),
    of a density of rates from hours from the start, none before the first.
    """
    onsets = np.arange(0, (END - START).total_seconds()) + 0.5
    hours = np.array(list(rates))
    values = np.array(list(rates.values()), dtype=float)
    index = np.searchsorted(hours * 3600, onsets, side="right") - 1
    return np.where(index >= 0, values[np.clip(index, 0, None)], 0.0)


class TestOnsetDensity(unittest.TestCase):
    """
    Tests the statistics of responses to events whose onsets follow a
    density.
    """

    LOOKS = TestResponseStatistics.LOOKS
    RATES = {-2.0: 1.0, 2.5: 0.0, 3.25: 4.0, 6.0: 0.5}

    def _check(self, delivered, rates):
        waits = _brute_force(self.LOOKS, delivered)
        weights = _rates_per_second(rates)
        weights = weights / weights.sum()
        answered = ~np.isnan(waits)
        statistics = compute_response_statistics(
            _observations({PLACE: self.LOOKS}),
            START,
            END,
            quantiles=(0.25, 0.5, 0.9),
            deadline=timedelta(hours=1),
            delivered=delivered,
            onset_density=_density(rates),
        ).iloc[0]
        hours = timedelta(hours=1)
        kept = answered & (weights > 0)
        responded = weights[answered].sum()
        self.assertAlmostEqual(statistics.responded, responded, places=6)
        self.assertAlmostEqual(
            statistics.response / hours,
            np.sum(weights[answered] * waits[answered]) / responded,
            places=3,
        )
        order = np.argsort(waits[kept])
        cumulative = np.cumsum(weights[kept][order]) / responded
        for q in (0.25, 0.5, 0.9):
            expected = waits[kept][order][np.searchsorted(cumulative, q)]
            self.assertAlmostEqual(
                statistics[f"response p{round(100 * q)}"] / hours, expected, delta=1e-3
            )
        self.assertAlmostEqual(
            statistics.max_response / hours, waits[kept].max(), delta=1e-3
        )
        self.assertAlmostEqual(
            statistics.within_deadline,
            weights[answered & (np.nan_to_num(waits, nan=np.inf) <= 1)].sum(),
            places=4,
        )

    def test_first_looks(self):
        """
        Tests the waits for the next look against brute force, with rates
        that change within gaps, are zero, and begin before the period.
        """
        self._check(delivered=False, rates=self.RATES)

    def test_deliveries(self):
        """
        Tests the waits for the earliest delivery against brute force.
        """
        self._check(delivered=True, rates=self.RATES)

    def test_no_onsets_before_first_time(self):
        """
        Tests that a density whose first time is after the start has no
        onsets before it.
        """
        self._check(delivered=False, rates={3.0: 2.0, 8.0: 1.0})

    def test_uniform_density(self):
        """
        Tests that a constant density from the start gives the statistics of
        onsets equally likely at any time.
        """
        observations = _observations({PLACE: self.LOOKS})
        uniform = compute_response_statistics(
            observations, START, END, deadline=timedelta(hours=1)
        )
        for hour in (0.0, -5.0):
            density = compute_response_statistics(
                observations,
                START,
                END,
                deadline=timedelta(hours=1),
                onset_density=_density({hour: 3.0}),
            )
            for column in ("responded", "within_deadline"):
                self.assertAlmostEqual(density[column].iloc[0], uniform[column].iloc[0])
            for column in ("response", "response p50", "response p90", "max_response"):
                self.assertAlmostEqual(
                    density[column].iloc[0] / timedelta(seconds=1),
                    uniform[column].iloc[0] / timedelta(seconds=1),
                    places=6,
                )

    def test_invalid(self):
        """
        Tests that densities without time zones, out of order, with negative
        or infinite rates, or without onsets during the period raise errors.
        """
        observations = _observations({PLACE: self.LOOKS})
        naive = pd.Series([1.0], index=pd.DatetimeIndex([START.replace(tzinfo=None)]))
        densities = [
            naive,
            _density({2.0: 1.0, 1.0: 1.0}),
            _density({0.0: -1.0}),
            _density({0.0: np.inf}),
            _density({0.0: 0.0}),
            _density({11.0: 1.0}),
            pd.Series([1.0, 2.0]),
        ]
        for density in densities:
            with self.assertRaises(ValueError):
                compute_response_statistics(
                    observations, START, END, onset_density=density
                )


@functools.lru_cache
def _cumulative_onsets(rates):
    """
    The onsets every second of the period, their weights (with rates as items
    of `_rates_per_second`, or equal if none), and the weight before each.
    """
    onsets = np.arange(0, (END - START).total_seconds()) + 0.5
    weights = _rates_per_second(dict(rates)) if rates else np.ones(len(onsets))
    return onsets, weights, np.append(0, np.cumsum(weights))


def _mean_wait_to_end(hours, rates=None):
    """
    The mean wait (hours) of onsets every second of the period (with rates
    as in `_rates_per_second`, or equal), for the next look, or the end of
    the period after the last.
    """
    onsets, weights, cumulative = _cumulative_onsets(tuple((rates or {}).items()))
    looks = np.append(np.sort(hours) * 3600, onsets[-1] + 0.5)
    # the weight of the onsets that each look answers: since the look before it
    answered = np.diff(cumulative[np.searchsorted(onsets, looks)], prepend=0)
    return (looks @ answered - onsets @ weights) / cumulative[-1] / 3600


def _probable_brute_force(looks, chances, delivered, rates=None, at_end=False):
    """
    The waits (hours) of onsets every second of the period (as `_brute_force`)
    for each combination of the looks that succeed, and the weight of each
    (the chance of the combination times the density of the onset), with the
    waits of onsets not answered `NaN` (or, `at_end`, until the end).
    """
    onsets = np.arange(0, (END - START).total_seconds()) + 0.5
    density = np.ones(len(onsets))
    if rates is not None:
        hours = np.array(list(rates))
        values = np.array(list(rates.values()))
        index = np.searchsorted(hours * 3600, onsets, side="right") - 1
        density = np.where(index >= 0, values[np.maximum(index, 0)], 0.0)
    all_waits, all_weights = [], []
    for succeeded in itertools.product((False, True), repeat=len(looks)):
        chance = np.prod([c if s else 1 - c for c, s in zip(chances, succeeded)])
        if chance == 0:
            continue
        kept = [look for look, s in zip(looks, succeeded) if s]
        waits = _brute_force(kept, delivered) if kept else np.full(len(onsets), np.nan)
        if at_end:
            waits = np.where(np.isnan(waits), (onsets[-1] + 0.5 - onsets) / 3600, waits)
        all_waits.append(waits)
        all_weights.append(chance * density)
    waits, weights = np.concatenate(all_waits), np.concatenate(all_weights)
    return waits, weights / weights.sum()


def _weighted_quantile(values, weights, q):
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    return values[order][np.searchsorted(cumulative, q * cumulative[-1])]


class TestProbableResponses(unittest.TestCase):
    """
    Tests the statistics of responses of observations that succeed by chance.
    """

    LOOKS = [(1.0, 3.0), (1.5, 2.0), (4.0, 7.0), (6.0, 6.5), (9.0, None)]
    CHANCES = [0.5, 0.25, 0.8, 0.4, 0.6]

    def _statistics(self, delivered, chances=None, **keywords):
        observations = _observations({PLACE: self.LOOKS})
        observations["clear"] = self.CHANCES if chances is None else chances
        return compute_response_statistics(
            observations,
            START,
            END,
            quantiles=(0.25, 0.5, 0.9),
            deadline=timedelta(hours=1),
            delivered=delivered,
            probability_column="clear",
            **keywords,
        ).iloc[0]

    def _check(self, delivered, rates=None, at_end=False):
        waits, weights = _probable_brute_force(
            self.LOOKS, self.CHANCES, delivered, rates, at_end
        )
        statistics = self._statistics(
            delivered,
            onset_density=None if rates is None else _density(rates),
            answer_at_end=at_end,
        )
        answered = ~np.isnan(waits)
        hours = timedelta(hours=1)
        responded = weights[answered].sum()
        self.assertAlmostEqual(statistics.responded, responded, places=5)
        self.assertAlmostEqual(
            statistics.response / hours,
            np.sum(weights[answered] * waits[answered]) / responded,
            places=3,
        )
        for q in (0.25, 0.5, 0.9):
            self.assertAlmostEqual(
                statistics[f"response p{round(100 * q)}"] / hours,
                _weighted_quantile(waits[answered], weights[answered], q),
                delta=1e-3,
            )
        self.assertAlmostEqual(
            statistics.max_response / hours,
            np.max(waits[answered & (weights > 0)]),
            delta=1e-3,
        )
        self.assertAlmostEqual(
            statistics.within_deadline,
            np.sum(weights[answered & (np.nan_to_num(waits, nan=np.inf) <= 1)]),
            places=4,
        )

    def test_first_looks(self):
        """
        Tests the waits for the first successful look against brute force.
        """
        self._check(delivered=False)

    def test_deliveries(self):
        """
        Tests the waits for the earliest delivery of a successful look, whose
        deliveries are out of order, against brute force.
        """
        self._check(delivered=True)

    def test_density_and_end(self):
        """
        Tests the waits with a density of onsets and onsets answered at the
        end of the period against brute force.
        """
        for delivered in (False, True):
            self._check(delivered, TestOnsetDensity.RATES, at_end=True)

    def test_certain(self):
        """
        Tests that observations certain to succeed respond as without
        chances, and those certain to fail as no observations.
        """
        expected = compute_response_statistics(
            _observations({PLACE: self.LOOKS}),
            START,
            END,
            quantiles=(0.25, 0.5, 0.9),
            deadline=timedelta(hours=1),
        ).iloc[0]
        actual = self._statistics(False, chances=[1.0] * len(self.LOOKS))
        for column in ("responded", "within_deadline"):
            self.assertAlmostEqual(actual[column], expected[column])
        for column in ("response", "response p50", "max_response"):
            self.assertAlmostEqual(
                actual[column] / timedelta(seconds=1),
                expected[column] / timedelta(seconds=1),
                places=3,
            )
        never = self._statistics(False, chances=[0.0] * len(self.LOOKS))
        self.assertEqual(never.responded, 0)
        self.assertTrue(pd.isna(never.response))

    def test_regular_looks(self):
        """
        Tests that looks every hour that each succeed with a chance `q`
        answer an onset within `n` hours with the chance `1 - (1 - q)^n`.
        """
        end = START + timedelta(days=20)
        # looks after the end answer the onsets before it
        times = pd.date_range(
            START, end + timedelta(days=5), freq="1h", inclusive="right"
        )
        observations = gpd.GeoDataFrame(
            {"target_hash": hash_geometry(PLACE), "epoch": times, "clear": 0.3},
            geometry=[PLACE] * len(times),
            crs="EPSG:4326",
        )
        statistics = compute_response_statistics(
            observations,
            START,
            end,
            deadline=timedelta(hours=5),
            probability_column="clear",
        ).iloc[0]
        # an onset waits a uniform part of an hour plus a whole hour per failure
        self.assertAlmostEqual(statistics.within_deadline, 1 - 0.7**5, places=6)
        self.assertAlmostEqual(
            statistics.response / timedelta(hours=1), 0.5 + 0.7 / 0.3, places=6
        )

    def test_invalid(self):
        """
        Tests that chances outside 0 to 1 (or missing) are rejected.
        """
        for chances in ([0.5, 1.5, 0.5, 0.5, 0.5], [0.5, np.nan, 0.5, 0.5, 0.5]):
            with self.assertRaises(ValueError):
                self._statistics(False, chances=chances)

    def test_without_times(self):
        """
        Tests that the chances of observations without times, which answer
        no onsets, are not checked.
        """
        observations = _observations({PLACE: self.LOOKS})
        observations["clear"] = self.CHANCES
        untimed = pd.concat(
            [observations, observations.iloc[:1].assign(epoch=pd.NaT, clear=np.nan)],
            ignore_index=True,
        )
        expected, statistics = (
            compute_response_statistics(
                frame, START, END, probability_column="clear"
            ).iloc[0]
            for frame in (observations, untimed)
        )
        self.assertAlmostEqual(statistics.responded, expected.responded)
        self.assertEqual(statistics.response, expected.response)


def _intervals(items):
    """
    Observations of a place from and to hours from the start, each with the
    hours of its downlink (`None` for none) and its chance of success.
    """
    frame = _observations({PLACE: [(start, sent) for start, _, sent, _ in items]})
    return frame.drop(columns="epoch").assign(
        start=[START + timedelta(hours=start) for start, _, _, _ in items],
        end=[START + timedelta(hours=end) for _, end, _, _ in items],
        chance=[chance for _, _, _, chance in items],
    )


class TestIntervals(unittest.TestCase):
    """
    Tests the responses of observations treated as intervals.
    """

    # overlapping, nested, touching, of no duration, and beyond the period
    ITEMS = [
        (-1.0, 0.5, 0.25, 0.5),
        (1.0, 3.0, 3.5, 0.4),
        (1.5, 2.0, 1.75, 0.9),
        (2.5, 4.0, 6.0, 0.7),
        (4.0, 4.5, None, 0.6),
        (6.0, 6.0, 6.5, 0.8),
        (8.0, 11.0, 9.0, 0.3),
        (10.5, 12.0, 12.5, 0.5),
    ]

    @staticmethod
    def _brute_force(items, delivered, chances):
        """
        The waits (hours) of onsets every 10 seconds (at the middle of each)
        for each observation, in order, and the chance that each answers.
        """
        onsets = (np.arange(0, (END - START).total_seconds(), 10) + 5) / 3600
        start, end, sent, chance = np.array(
            [[np.nan if value is None else value for value in item] for item in items]
        ).T
        onsets = onsets[:, None]
        if delivered:
            answers = np.where((end >= onsets) & (sent >= onsets), sent, np.inf)
        else:
            answers = np.where(end >= onsets, np.maximum(start, onsets), np.inf)
        waits = answers - onsets
        order = np.argsort(waits, axis=1, kind="stable")
        waits = np.take_along_axis(waits, order, axis=1)
        chance = np.where(chances, chance, 1.0)[order] * np.isfinite(waits)
        missed = np.cumprod(1 - chance, axis=1)
        first = chance * np.column_stack([np.ones(len(waits)), missed[:, :-1]])
        return onsets, waits, first

    def _check(self, items, delivered, chances=False, density=False):
        rates = None
        if density:
            rates = pd.Series(
                [1.0, 0.0, 3.0],
                index=pd.DatetimeIndex(
                    [START + timedelta(hours=hour) for hour in (0, 2.25, 3)]
                ),
            )
        statistics = compute_response_statistics(
            _intervals(items),
            START,
            END,
            quantiles=(0.25, 0.5, 0.9),
            deadline=timedelta(hours=0.5),
            delivered=delivered,
            onset_density=rates,
            probability_column="chance" if chances else None,
            as_intervals=True,
        ).iloc[0]
        onsets, waits, first = self._brute_force(items, delivered, chances)
        weight = np.ones(len(onsets))
        if density:
            hours = onsets[:, 0]
            weight = np.select([hours < 2.25, hours < 3], [1.0, 0.0], 3.0)
        mass = first * (weight / weight.sum())[:, None]
        waits, mass = waits[mass > 0], mass[mass > 0]
        order = np.argsort(waits)
        waits, mass = waits[order], mass[order]
        hour = timedelta(hours=1)
        self.assertAlmostEqual(statistics.responded, mass.sum(), delta=2e-3)
        self.assertAlmostEqual(
            statistics.response / hour, np.average(waits, weights=mass), delta=5e-3
        )
        self.assertAlmostEqual(statistics.max_response / hour, waits[-1], delta=5e-3)
        self.assertAlmostEqual(
            statistics.within_deadline, mass[waits <= 0.5].sum(), delta=2e-3
        )
        # (the distribution at each quantile, which may lie on a flat part of it)
        for q in (0.25, 0.5, 0.9):
            wait = statistics[f"response p{round(100 * q)}"] / hour
            below = mass[waits < wait - 5e-3].sum() / mass.sum()
            within = mass[waits <= wait + 5e-3].sum() / mass.sum()
            self.assertLessEqual(below, q + 2e-3)
            self.assertGreaterEqual(within, q - 2e-3)

    def test_statistics(self):
        """
        Tests the statistics against brute force, also of the deliveries, with
        chances, and with a density of onsets.
        """
        for case in itertools.product((False, True), repeat=3):
            with self.subTest(case):
                self._check(self.ITEMS, *case)

    def test_random_statistics(self):
        """
        Tests the statistics of random intervals against brute force.
        """
        rng = np.random.default_rng(272)
        for case in itertools.product(range(5), (False, True), (False, True)):
            with self.subTest(case):
                start = rng.uniform(-1, 11, 8)
                end = start + rng.exponential(0.8, 8)
                sent = start + rng.exponential(1.5, 8)
                chance = rng.uniform(0.1, 1, 8)
                items = list(zip(start, end, sent, chance))
                self._check(items, case[1], case[2])

    def test_always_in_view(self):
        """
        Tests that a place always in view answers every onset at once, whose
        observation of one time would leave those of its second half
        unanswered.
        """
        observations = _intervals([(0, 10, None, 1)])
        keywords = {"deadline": timedelta(0)}
        moment = compute_response_statistics(observations, START, END, **keywords)
        self.assertAlmostEqual(moment.responded[0], 0.5)
        for chances in (None, "chance"):
            view = compute_response_statistics(
                observations,
                START,
                END,
                as_intervals=True,
                probability_column=chances,
                **keywords,
            ).iloc[0]
            self.assertAlmostEqual(view.responded, 1)
            self.assertAlmostEqual(view.within_deadline, 1)
            for column in ("response", "response p50", "response p90", "max_response"):
                self.assertEqual(view[column], timedelta(0), column)

    def test_without_duration(self):
        """
        Tests that intervals of no duration are observations of one time.
        """
        looks = TestResponseStatistics.LOOKS
        moments = _observations({PLACE: looks})
        intervals = _intervals([(hour, hour, sent, 1) for hour, sent in looks])
        for delivered in (False, True):
            keywords = {"delivered": delivered, "answer_at_end": True}
            pd.testing.assert_frame_equal(
                compute_response_statistics(
                    intervals, START, END, as_intervals=True, **keywords
                ),
                compute_response_statistics(moments, START, END, **keywords),
            )

    def test_events(self):
        """
        Tests that the mean response to events of regular onsets, and their
        deliveries, are those of the statistics.
        """
        observations = _intervals(self.ITEMS)
        onsets = pd.date_range(START, END, periods=2001)[:-1] + timedelta(seconds=9)
        events = gpd.GeoDataFrame(
            {"onset": onsets}, geometry=[PLACE] * len(onsets), crs="EPSG:4326"
        )
        responses = compute_event_responses(observations, events, as_intervals=True)
        for column, delivered in (("response", False), ("delivery", True)):
            with self.subTest(column):
                statistics = compute_response_statistics(
                    observations, START, END, delivered=delivered, as_intervals=True
                ).iloc[0]
                self.assertGreaterEqual(responses[column].min(), timedelta(0))
                self.assertAlmostEqual(
                    responses[column].notna().mean(), statistics.responded, delta=2e-3
                )
                self.assertAlmostEqual(
                    responses[column].mean() / timedelta(hours=1),
                    statistics.response / timedelta(hours=1),
                    delta=5e-3,
                )

    def test_event_looks(self):
        """
        Tests that an event is observed at once by the observations during
        which it begins, also of its last instant, unless it has expired.
        """
        observations = _intervals([(1, 3, None, 1), (5, 6, None, 1)])
        hours = [(0, None), (2, None), (3, None), (4, 4.5), (7, None)]
        events = gpd.GeoDataFrame(
            {
                "onset": [START + timedelta(hours=hour) for hour, _ in hours],
                "expires": pd.to_datetime(
                    [
                        None if hour is None else START + timedelta(hours=hour)
                        for _, hour in hours
                    ],
                    utc=True,
                ),
            },
            geometry=[PLACE] * len(hours),
            crs="EPSG:4326",
        )
        result = compute_event_responses(observations, events, as_intervals=True)
        self.assertEqual(result.looks.tolist(), [2, 2, 2, 0, 0])
        waits = result.response / timedelta(hours=1)
        np.testing.assert_allclose(waits, [1, 0, 0, np.nan, np.nan])

    def test_event_contacts(self):
        """
        Tests that the data of an event that begins during an observation is
        sent at the next downlink, also during the observation, and that a
        command received during it is carried out at once.
        """
        observations = _intervals([(1, 6, None, 1)]).drop(columns="downlinked")
        observations["satellite"] = "A"
        contacts = pd.DataFrame(
            {
                "satellite": "A",
                "ground_station": "S",
                "start": [START + timedelta(hours=hour) for hour in (3, 8)],
                "epoch": [START + timedelta(hours=hour) for hour in (3.05, 8.05)],
                "end": [START + timedelta(hours=hour) for hour in (3.1, 8.1)],
            }
        )
        events = gpd.GeoDataFrame(
            {"onset": [START + timedelta(hours=hour) for hour in (0, 2, 4)]},
            geometry=[PLACE] * 3,
            crs="EPSG:4326",
        )
        result = compute_event_responses(
            observations, events, downlinks=contacts, as_intervals=True
        )
        hour = timedelta(hours=1)
        np.testing.assert_allclose(result.response / hour, [1, 0, 0])
        delivered = (result.delivered - START) / hour
        self.assertTrue(delivered[:2].between(3, 3.1).all())
        self.assertTrue(8 <= delivered[2] <= 8.1)
        commanded = compute_event_responses(
            observations, events, uplinks=contacts, as_intervals=True
        )
        # as of observations from their starts, as soon as commanded
        expected = compute_event_responses(
            observations, events, uplinks=contacts, time_column="start"
        )
        pd.testing.assert_frame_equal(commanded, expected)
        np.testing.assert_allclose(commanded.response / hour, [3, 1, np.nan])

    def test_without_times(self):
        """
        Tests that observations without a start or end answer no onsets.
        """
        observations = _intervals([(1, 2, 3, 1), (4, 5, 6, 1), (7, 8, 9, 1)])
        expected = _intervals([(4, 5, 6, 1)])
        observations.loc[0, "start"] = pd.NaT
        observations.loc[2, "end"] = pd.NaT
        for delivered in (False, True):
            pd.testing.assert_frame_equal(
                *(
                    compute_response_statistics(
                        frame, START, END, delivered=delivered, as_intervals=True
                    )
                    for frame in (observations, expected)
                )
            )
        # nor events, including those that begin before the known end or start
        events = gpd.GeoDataFrame(
            {"onset": [START + timedelta(hours=hour) for hour in (0, 1.5, 4.5, 7.5)]},
            geometry=[PLACE] * 4,
            crs="EPSG:4326",
        )
        contacts = pd.DataFrame(
            {
                "satellite": "A",
                "ground_station": "S",
                "start": [START + timedelta(hours=0.5)],
                "epoch": [START + timedelta(hours=0.55)],
                "end": [START + timedelta(hours=0.6)],
            }
        )
        for uplinks in (None, contacts):
            frames = [
                (
                    frame
                    if uplinks is None
                    else frame.drop(columns="downlinked").assign(satellite="A")
                )
                for frame in (observations, expected)
            ]
            results = [
                compute_event_responses(
                    frame, events, uplinks=uplinks, as_intervals=True
                )
                for frame in frames
            ]
            self.assertEqual(results[0].looks.iloc[0], 1)
            pd.testing.assert_frame_equal(*results)

    def test_invalid(self):
        """
        Tests that intervals need a start and an end, in order, and no column
        of times.
        """
        observations = _intervals([(1, 2, 3, 1)])
        events = gpd.GeoDataFrame({"onset": [START]}, geometry=[PLACE], crs="EPSG:4326")
        reverse = observations.rename(columns={"start": "end", "end": "start"})
        for frame, keywords in (
            (observations.drop(columns="end"), {}),
            (reverse, {}),
            (observations, {"time_column": "start"}),
        ):
            with self.assertRaises(ValueError):
                compute_response_statistics(
                    frame, START, END, as_intervals=True, **keywords
                )
            with self.assertRaises(ValueError):
                compute_event_responses(frame, events, as_intervals=True, **keywords)


class TestSelectCaptures(unittest.TestCase):
    """
    Tests the selection of captures within a budget.
    """

    HOURS = [0.4, 1.0, 1.1, 2.5, 3.0, 4.2, 5.0, 5.1, 6.6, 8.0, 8.3, 9.5]

    def _selected_hours(self, captures, rates=None, hours=None):
        observations = _observations(
            {PLACE: [(hour, None) for hour in hours or self.HOURS]}
        )
        selected = select_captures(
            observations,
            START,
            END,
            captures,
            onset_density=None if rates is None else _density(rates),
        )
        return [(t - START) / timedelta(hours=1) for t in selected.epoch]

    def _check(self, rates=None):
        for captures in range(len(self.HOURS) + 2):
            hours = self._selected_hours(captures, rates)
            self.assertEqual(len(hours), min(captures, len(self.HOURS)))
            best = min(
                _mean_wait_to_end(list(choice), rates)
                for choice in itertools.combinations(
                    self.HOURS, min(captures, len(self.HOURS))
                )
            )
            self.assertAlmostEqual(_mean_wait_to_end(hours, rates), best, places=4)

    def test_optimal(self):
        """
        Tests that the captures minimize the mean wait for onsets equally
        likely at any time, against every choice.
        """
        self._check()

    def test_optimal_with_density(self):
        """
        Tests that the captures minimize the mean wait for onsets of a
        density, against every choice, and capture more where onsets are
        more likely.
        """
        rates = {0.0: 0.1, 5.0: 5.0}
        self._check(rates)
        hours = self._selected_hours(4, rates)
        self.assertGreaterEqual(sum(hour >= 5 for hour in hours), 3)

    def test_periodic_looks(self):
        """
        Tests that captures of looks every hour are spread evenly.
        """
        hours = self._selected_hours(4, hours=[h + 0.5 for h in range(10)])
        self.assertTrue(np.allclose(np.diff(hours), np.diff(hours)[0]))

    def test_targets_and_duplicates(self):
        """
        Tests that each target has its own budget, that observations at the
        same time capture once, and that observations outside the period are
        not captured.
        """
        observations = _observations(
            {
                PLACE: [(1.0, None), (1.0, None), (5.0, None), (-1.0, None)],
                OTHER: [(2.0, None), (12.0, None), (6.0, None), (9.0, None)],
            }
        )
        selected = select_captures(observations, START, END, 2)
        self.assertEqual(list(selected.index), [0, 2, 4, 6])
        self.assertEqual(len(select_captures(observations, START, END, 0)), 0)

    def test_invalid(self):
        """
        Tests that budgets that are not non-negative integers, empty periods,
        and invalid densities raise errors.
        """
        observations = _observations({PLACE: [(1.0, None)]})
        for captures in (-1, 1.5, True):
            with self.assertRaises(ValueError):
                select_captures(observations, START, END, captures)
        with self.assertRaises(ValueError):
            select_captures(observations, END, START, 1)
        with self.assertRaises(ValueError):
            select_captures(
                observations, START, END, 1, onset_density=_density({0.0: -1.0})
            )

    def test_optimal_between_onsets(self):
        """
        Tests that the captures are optimal where no onsets fall between some
        looks, which then answer as many onsets.
        """
        self._check({0.0: 1.0, 2.0: 0.0, 7.0: 3.0})
        self._check({0.0: 0.0, 4.5: 1.0})


class TestAnswerAtEnd(unittest.TestCase):
    """
    Tests the responses of onsets after the last observation at the end of
    the period.
    """

    LOOKS = TestResponseStatistics.LOOKS

    def _statistics(self, looks, delivered, **keywords):
        return compute_response_statistics(
            _observations({PLACE: looks}),
            START,
            END,
            quantiles=(0.25, 0.5, 0.9),
            deadline=timedelta(hours=1),
            delivered=delivered,
            **keywords,
        ).iloc[0]

    def test_virtual_look_at_end(self):
        """
        Tests that answering at the end is a look (and delivery) at the end
        of the period, with and without a density of onsets.
        """
        end = (END - START) / timedelta(hours=1)
        for delivered in (False, True):
            for density in (None, _density(TestOnsetDensity.RATES)):
                actual = self._statistics(
                    self.LOOKS, delivered, answer_at_end=True, onset_density=density
                )
                expected = self._statistics(
                    self.LOOKS + [(end, end)], delivered, onset_density=density
                )
                self.assertAlmostEqual(actual.responded, 1)
                for column in expected.index.drop("target_hash", errors="ignore"):
                    if isinstance(expected[column], timedelta):
                        self.assertAlmostEqual(
                            actual[column] / timedelta(seconds=1),
                            expected[column] / timedelta(seconds=1),
                            places=3,
                        )
                    elif isinstance(expected[column], float):
                        self.assertAlmostEqual(actual[column], expected[column])

    def test_answers_after_end(self):
        """
        Tests that onsets answered by a delivery after the end of the period
        keep their answer, and those that nothing answers wait for the end.
        """
        observations = _observations({PLACE: [(5.0, 12.0)]})
        statistics = compute_response_statistics(
            observations, START, END, delivered=True, answer_at_end=True
        ).iloc[0]
        hours = timedelta(hours=1)
        self.assertAlmostEqual(statistics.responded, 1)
        self.assertAlmostEqual(statistics.max_response / hours, 12)
        # onsets to 5 h wait for 12 h, those after it for 10 h
        mean = (5 * (12 - 2.5) + 5 * (10 - 7.5)) / 10
        self.assertAlmostEqual(statistics.response / hours, mean)

    def test_targets_without_observations(self):
        """
        Tests that the onsets of targets without observations wait for the
        end of the period.
        """
        statistics = compute_response_statistics(
            _observations({PLACE: self.LOOKS}),
            START,
            END,
            targets=gpd.GeoSeries([PLACE, OTHER], crs="EPSG:4326"),
            answer_at_end=True,
        ).iloc[1]
        self.assertEqual(statistics.responded, 1)
        self.assertAlmostEqual(statistics.response / timedelta(hours=1), 5)
        self.assertAlmostEqual(statistics.max_response / timedelta(hours=1), 10)

    def test_selected_captures(self):
        """
        Tests that the mean response of selected captures answered at the
        end is the mean wait that the selection minimizes.
        """
        hours = TestSelectCaptures.HOURS
        observations = _observations({PLACE: [(hour, None) for hour in hours]})
        selected = select_captures(observations, START, END, 3)
        statistics = compute_response_statistics(
            selected, START, END, answer_at_end=True
        ).iloc[0]
        self.assertAlmostEqual(
            statistics.response / timedelta(hours=1),
            _mean_wait_to_end(
                [(t - START) / timedelta(hours=1) for t in selected.epoch]
            ),
            places=4,
        )


class TestEstimateOnsetDensity(unittest.TestCase):
    """
    Tests the estimates of densities of onsets from past events.
    """

    DAY = timedelta(days=1)

    def test_counts_without_smoothing(self):
        """
        Tests that the density without smoothing is the counts of events in
        each step, relative to their mean, and that weights count as events.
        """
        events = [START + timedelta(hours=h) for h in (2, 50, 51, 60)]
        density = estimate_onset_density(
            events, START, START + 4 * self.DAY, bandwidth=None
        )
        self.assertEqual(density.name, "onset_density")
        self.assertEqual(list(density.index), [START + i * self.DAY for i in range(4)])
        self.assertTrue(np.allclose(density, [1, 0, 3, 0]))
        weighted = estimate_onset_density(
            [START + timedelta(hours=2), START + timedelta(hours=50)],
            START,
            START + 4 * self.DAY,
            weights=[1, 3],
            bandwidth=None,
        )
        self.assertTrue(np.allclose(weighted, density))

    def test_fractional_steps(self):
        """
        Tests that steps of a fraction of a second that divide the period have
        none of no length at its end.
        """
        density = estimate_onset_density(
            [START + timedelta(seconds=5), START + timedelta(seconds=100)],
            START,
            START + timedelta(seconds=290),
            step=timedelta(seconds=0.29),
            bandwidth=timedelta(seconds=30),
        )
        self.assertEqual(len(density), 1000)
        self.assertFalse(density.isna().any())

    def test_last_step_shorter(self):
        """
        Tests that a last step shorter than the others has the rate of its
        events over its own duration.
        """
        events = [START + timedelta(hours=h) for h in (6, 54)]
        density = estimate_onset_density(
            events, START, START + 2.5 * self.DAY, bandwidth=None
        )
        self.assertEqual(len(density), 3)
        # half the events in a day, half in half a day, over 2.5 days
        self.assertTrue(np.allclose(density, [1.25, 0, 2.5]))

    def test_kernel_mass(self):
        """
        Tests that each step has the mass of the kernel within it.
        """
        length = 20 * self.DAY
        density = estimate_onset_density(
            [START + 10 * self.DAY],
            START,
            START + length,
            bandwidth=self.DAY,
            step=timedelta(hours=6),
        )
        edges = np.arange(0, 20.01, 0.25) - 10
        mass = np.diff(norm.cdf(edges)) / (norm.cdf(10) - norm.cdf(-10))
        self.assertTrue(np.allclose(density, mass / 0.25 * 20))
        self.assertAlmostEqual(density.mean(), 1)

    def test_periodic(self):
        """
        Tests that events of past repetitions count at their phase in the
        period, and that the kernel wraps around the period.
        """
        period = 10 * self.DAY
        events = [START - 3 * period + timedelta(hours=12)]
        density = estimate_onset_density(
            events, START, START + period, period=period, bandwidth=None
        )
        self.assertTrue(np.allclose(density, [10] + [0] * 9))
        wrapped = estimate_onset_density(
            [START], START, START + period, period=period, bandwidth=self.DAY
        )
        self.assertTrue(np.allclose(wrapped.iloc[:5], wrapped.iloc[::-1].iloc[:5]))
        self.assertAlmostEqual(wrapped.mean(), 1)
        unwrapped = estimate_onset_density(
            [START], START, START + period, bandwidth=self.DAY
        )
        self.assertGreater(wrapped.iloc[-1], 100 * unwrapped.iloc[-1])

    def test_short_period(self):
        """
        Tests a period of repetition much shorter than the analysis: the
        density repeats every period, of the events of any day.
        """
        events = [START + timedelta(hours=h) for h in (-30.5, 6.25, 6.5, 100.0)]
        density = estimate_onset_density(
            events,
            START,
            START + 60 * self.DAY,
            period=self.DAY,
            bandwidth=timedelta(hours=2),
            step=timedelta(hours=1),
        )
        days = density.to_numpy().reshape(60, 24)
        self.assertTrue(np.allclose(days, days[0]))
        self.assertAlmostEqual(density.mean(), 1)
        hours = np.arange(24) + 0.5
        expected = sum(
            norm.pdf((hours - center + 24 * k) / 2)
            for center in (17.5, 6.25, 6.5, 4.0)
            for k in (-1, 0, 1)
        )
        self.assertTrue(
            np.allclose(days[0] / days[0].max(), expected / expected.max(), atol=0.01)
        )

    def test_scott(self):
        """
        Tests Scott's rule, with the circular spread of events over a
        period, and without spread for events at one time.
        """
        days = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
        events = [START + d * self.DAY for d in days + 10]
        end = START + 20 * self.DAY
        width = days.std() * len(days) ** -0.2
        self.assertTrue(
            np.allclose(
                estimate_onset_density(events, START, end),
                estimate_onset_density(events, START, end, bandwidth=width * self.DAY),
            )
        )
        # events about the turn of a year are close over the year
        year = timedelta(days=365)
        turn = [START - 2 * self.DAY, START + 2 * self.DAY, START + year - self.DAY]
        seasonal = estimate_onset_density(turn, START, START + year, period=year)
        self.assertGreater(seasonal.iloc[0], 30)
        self.assertGreater(seasonal.iloc[-1], 30)
        self.assertLess(seasonal.iloc[180], 1e-6)
        self.assertTrue(
            np.allclose(
                estimate_onset_density(events[:1] * 3, START, end),
                estimate_onset_density(events[:1], START, end, bandwidth=None),
            )
        )
        # one event of a past year, whose circular spread rounds to zero
        past = [datetime(2020, 3, 4, 5, 17, tzinfo=timezone.utc)]
        year = timedelta(days=365.2425)
        start = datetime(2024, 1, 1, tzinfo=timezone.utc)
        single = estimate_onset_density(past, start, start + year, period=year)
        self.assertEqual(single.idxmax(), datetime(2024, 3, 4, tzinfo=timezone.utc))
        self.assertEqual(int((single > 0).sum()), 1)

    def test_uniform_fraction(self):
        """
        Tests the mixture of a density with a uniform density.
        """
        events = [START + timedelta(hours=h) for h in (2, 50, 51, 60)]
        end = START + 4 * self.DAY
        density = estimate_onset_density(events, START, end, bandwidth=None)
        mixed = estimate_onset_density(
            events, START, end, bandwidth=None, uniform_fraction=0.25
        )
        self.assertTrue(np.allclose(mixed, 0.75 * density + 0.25))
        uniform = estimate_onset_density(
            events, START, end, bandwidth=None, uniform_fraction=1
        )
        self.assertTrue(np.allclose(uniform, 1))

    def test_onsets(self):
        """
        Tests that the estimate is a density of onsets of the response
        statistics and the selection of captures.
        """
        density = estimate_onset_density(
            [START + timedelta(hours=h) for h in (1, 7, 8)],
            START,
            END,
            bandwidth=timedelta(hours=1),
            step=timedelta(minutes=30),
        )
        observations = _observations({PLACE: TestResponseStatistics.LOOKS})
        statistics = compute_response_statistics(
            observations, START, END, onset_density=density
        )
        self.assertEqual(len(statistics), 1)
        self.assertEqual(
            len(select_captures(observations, START, END, 2, onset_density=density)),
            2,
        )

    def test_invalid(self):
        """
        Tests that invalid events, weights, and options raise errors.
        """
        events = [START + timedelta(hours=2)]
        naive = [datetime(2026, 1, 1, 2)]
        cases = [
            (naive, {}),
            (events, {"weights": [1, 2]}),
            (events, {"weights": [-1]}),
            (events, {"weights": [np.nan]}),
            (events, {"weights": [0]}),
            (events, {"step": timedelta(0)}),
            (events, {"period": timedelta(0)}),
            (events, {"bandwidth": "silverman"}),
            (events, {"bandwidth": timedelta(hours=-1)}),
            (events, {"uniform_fraction": 1.5}),
            ([START - timedelta(hours=2)], {"bandwidth": None}),
        ]
        for values, keywords in cases:
            with self.subTest(keywords=keywords, naive=values is naive):
                with self.assertRaises(ValueError):
                    estimate_onset_density(values, START, END, **keywords)
        with self.assertRaises(ValueError):
            estimate_onset_density(events, END, START)


class TestEventResponses(unittest.TestCase):
    """
    Tests the responses to given events.
    """

    def test_responses(self):
        """
        Tests the first looks and deliveries of events, before and after
        their expiry, and of places not observed.
        """
        observations = _observations(
            {PLACE: [(1.0, 3.0), (1.5, 2.0), (4.0, 7.0), (9.0, None)]}
        )
        events = gpd.GeoDataFrame(
            {
                "onset": [START + timedelta(hours=h) for h in (1.2, 8.5, 0, 1.2)],
                "expires": pd.to_datetime(
                    [None, None, None, START + timedelta(hours=1.4)], utc=True
                ),
                "name": ["a", "b", "c", "d"],
            },
            geometry=[PLACE, PLACE, OTHER, PLACE],
            crs="EPSG:4326",
        )
        responses = compute_event_responses(observations, events)
        self.assertEqual(list(responses["name"]), ["a", "b", "c", "d"])
        self.assertEqual(list(responses["looks"]), [3, 1, 0, 0])
        self.assertEqual(
            list(responses["response"].iloc[:2]),
            [timedelta(minutes=18), timedelta(minutes=30)],
        )
        # the earliest delivery is of a later look than the first
        self.assertEqual(responses["delivery"].iloc[0], timedelta(minutes=48))
        self.assertTrue(pd.isna(responses["delivered"].iloc[1]))
        self.assertTrue(responses["first_look"].iloc[2:].isna().all())
        # times in nanoseconds, with or without observations
        for frame in (responses, compute_event_responses(observations[:0], events)):
            for column in ("first_look", "response", "delivered", "delivery"):
                self.assertEqual(frame[column].dt.unit, "ns")

    def test_without_downlinks(self):
        """
        Tests that observations without downlinks give no deliveries, and
        that events require onsets.
        """
        observations = _observations({PLACE: [(1.0, None)]}).drop(columns="downlinked")
        events = gpd.GeoDataFrame({"onset": [START]}, geometry=[PLACE], crs="EPSG:4326")
        responses = compute_event_responses(observations, events)
        self.assertNotIn("delivery", responses.columns)
        self.assertEqual(responses["response"].iloc[0], timedelta(hours=1))
        with self.assertRaises(ValueError):
            compute_event_responses(observations, events.drop(columns="onset"))

    def test_without_observations_or_events(self):
        """
        Tests that no events have no responses, with or without
        observations.
        """
        observations = _observations({PLACE: [(1.0, 1.5)]})
        events = gpd.GeoDataFrame({"onset": [START]}, geometry=[PLACE], crs="EPSG:4326")
        some = compute_event_responses(observations, events)
        for frame in (observations, observations[:0]):
            responses = compute_event_responses(frame, events[:0])
            self.assertEqual(len(responses), 0)
            self.assertListEqual(list(responses.columns), list(some.columns))

    def test_unused_ends(self):
        """
        Tests that observations of one time each do not need valid ends, such
        as text of mixed formats (as read from a file), without contacts.
        """
        observations = _observations({PLACE: [(1.0, None), (2.0, None)]})
        events = gpd.GeoDataFrame({"onset": [START]}, geometry=[PLACE], crs="EPSG:4326")
        expected = compute_event_responses(observations, events)
        observations["end"] = [
            "2026-01-01 02:01:00.123456+00:00",
            "2026-01-01 05:01:00+00:00",
        ]
        pd.testing.assert_frame_equal(
            compute_event_responses(observations, events), expected
        )


def _hours(hour):
    return pd.Timestamp(START) + pd.Timedelta(hours=hour)


def _passes(rows):
    """Observations of places by satellites (None for other platforms):
    [(place, satellite, start hour, epoch hour, end hour), ...]."""
    return gpd.GeoDataFrame(
        {
            "target_hash": [hash_geometry(place) for place, *_ in rows],
            "satellite": [satellite for _, satellite, *_ in rows],
            "start": [_hours(row[2]) for row in rows],
            "epoch": [_hours(row[3]) for row in rows],
            "end": [_hours(row[4]) for row in rows],
        },
        geometry=[place for place, *_ in rows],
        crs="EPSG:4326",
    )


def _contacts(rows):
    """Contacts of satellites: [(satellite, start hour, end hour), ...]."""
    return gpd.GeoDataFrame(
        {
            "ground_station": "station",
            "satellite": [satellite for satellite, _, _ in rows],
            "start": [_hours(start) for _, start, _ in rows],
            "epoch": [_hours((start + end) / 2) for _, start, end in rows],
            "end": [_hours(end) for _, _, end in rows],
        },
        geometry=[Point(0, 0)] * len(rows),
        crs="EPSG:4326",
    )


# satellite a passes over the place at 2, 5, and 8 h, and b at 1 h (without
# uplinks); a radar (no satellite) observes the other place at 1.5 h
PASSES = _passes(
    [
        (PLACE, "a", 1.9, 2.0, 2.1),
        (PLACE, "a", 4.9, 5.0, 5.1),
        (PLACE, "a", 7.9, 8.0, 8.1),
        (PLACE, "b", 0.9, 1.0, 1.1),
        (OTHER, None, 1.5, 1.5, 1.5),
    ]
)
UPLINKS = _contacts([("a", 3.0, 3.5), ("a", 5.05, 5.2)])
DOWNLINKS = _contacts([("a", 6.0, 6.5), ("a", 9.0, 9.5)])


class TestCommandedResponses(unittest.TestCase):
    """
    Tests the responses of observations that follow commands.
    """

    def _events(self, places_onsets):
        return gpd.GeoDataFrame(
            {"onset": [_hours(onset) for _, onset in places_onsets]},
            geometry=[place for place, _ in places_onsets],
            crs="EPSG:4326",
        )

    def test_without_uplinks_or_commands(self):
        """Without uplinks, only other platforms observe events; with them,
        events that no satellite observes need no commands."""
        events = self._events([(PLACE, 1.0), (OTHER, 0.0)])
        found = compute_event_responses(PASSES, events, uplinks=UPLINKS[:0])
        self.assertTrue(pd.isna(found["first_look"][0]))
        self.assertEqual(found["first_look"][1], _hours(1.5))
        # observed by the radar only, and not at all
        for onset, looks in ((0.0, 1), (3.0, 0)):
            found = compute_event_responses(
                PASSES, self._events([(OTHER, onset)]), uplinks=UPLINKS
            )
            self.assertEqual(found["looks"][0], looks)
            self.assertTrue(pd.isna(found["commanded"][0]))

    def test_commands(self):
        """Satellites observe an event once commanded at an uplink contact: a
        pass in progress then is taken at once, and a satellite without
        uplinks never; other platforms need no command."""
        events = self._events([(PLACE, 1.0), (PLACE, 4.0), (OTHER, 0.0)])
        plain = compute_event_responses(PASSES, events)
        self.assertEqual(plain["first_look"][0], _hours(1.0))  # (by b)
        found = compute_event_responses(PASSES, events, uplinks=UPLINKS)
        # commanded at 3 h, then the passes at 5 and 8 h
        self.assertEqual(found["commanded"][0], _hours(3.0))
        self.assertEqual(found["first_look"][0], _hours(5.0))
        self.assertEqual(found["looks"][0], 2)
        # commanded at 5.05 h, during the pass that ends at 5.1 h
        self.assertEqual(found["commanded"][1], _hours(5.05))
        self.assertEqual(found["first_look"][1], _hours(5.05))
        self.assertEqual(found["response"][1], pd.Timedelta(hours=1.05))
        # the radar's observation needs no command
        self.assertEqual(found["first_look"][2], _hours(1.5))
        self.assertTrue(pd.isna(found["commanded"][2]))
        # a delay of planning moves the first command to the next contact
        delayed = compute_event_responses(
            PASSES, events, uplinks=UPLINKS, command_delay=timedelta(hours=2.6)
        )
        self.assertEqual(delayed["commanded"][0], _hours(5.05))
        self.assertEqual(delayed["first_look"][0], _hours(5.05))

    def test_deliveries(self):
        """Commanded observations are delivered by the downlinks after they
        are taken."""
        events = self._events([(PLACE, 1.0), (PLACE, 4.0)])
        found = compute_event_responses(
            PASSES, events, uplinks=UPLINKS, downlinks=DOWNLINKS
        )
        # taken at 5 and 5.05 h, delivered at the middle of the contact at 6 h
        self.assertEqual(list(found["delivered"]), [_hours(6.25), _hours(6.25)])
        with self.assertRaises(ValueError):
            compute_event_responses(
                PASSES.assign(downlinked=_hours(9)), events, uplinks=UPLINKS
            )

    def test_downlinks_by_satellite(self):
        """Each satellite's observations are delivered by its own
        during_contact option, as with its latencies; a satellite without an
        option, or an unknown option, raises a ValueError."""
        events = self._events([(PLACE, 0.0), (PLACE, 4.0)])
        satellites = PASSES[PASSES.satellite.notna()]
        # b's pass at 1 h ends during its contact from 1 to 1.5 h
        downlinks = pd.concat(
            [DOWNLINKS, _contacts([("b", 1.0, 1.5), ("b", 3.0, 3.5)])],
            ignore_index=True,
        )
        for during, delivered in [("next", 3.25), ("end", 1.5), ("immediate", 1.0)]:
            options = {"a": "end", "b": during}
            found = compute_event_responses(
                PASSES, events, downlinks=downlinks, during_contact=options
            )
            self.assertEqual(found["delivered"].iloc[0], _hours(delivered))
            # (after b's pass, a's at 5 h is delivered at its contact at 6 h)
            self.assertEqual(found["delivered"].iloc[1], _hours(6.25))
            latencies = compute_latencies(satellites, downlinks, options)
            expected = compute_event_responses(
                latencies, events, time_column="observed"
            )
            pd.testing.assert_series_equal(found["delivered"], expected["delivered"])
        with self.assertRaisesRegex(ValueError, "no option.*'b'"):
            compute_event_responses(
                PASSES, events, downlinks=downlinks, during_contact={"a": "end"}
            )
        with self.assertRaisesRegex(ValueError, "during_contact"):
            compute_event_responses(
                PASSES, events, downlinks=downlinks, during_contact="later"
            )

    def test_crosslinks(self):
        """Data routed through crosslinks is delivered by the earliest
        downlink of any satellite it reaches, as with its latencies; a
        mapping of options need not name a satellite without downlinks."""
        events = self._events([(PLACE, 0.0), (PLACE, 4.0)])
        satellites = PASSES[PASSES.satellite.notna()]
        # b (without downlinks) links to c, which downlinks from 3 to 3.5 h
        downlinks = pd.concat(
            [DOWNLINKS, _contacts([("c", 3.0, 3.5)])], ignore_index=True
        )
        crosslinks = pd.DataFrame(
            {
                "satellite": ["b"],
                "crosslink_satellite": ["c"],
                "start": [_hours(1.2)],
                "end": [_hours(1.5)],
            }
        )
        routing = {"crosslinks": crosslinks, "crosslink_time": timedelta(minutes=5)}
        plain = compute_event_responses(PASSES, events, downlinks=downlinks)
        # without crosslinks, b's pass at 1 h is not delivered: a's at 2 h is
        self.assertEqual(plain["delivered"].iloc[0], _hours(6.25))
        options = {"a": "end", "c": "end"}
        found = compute_event_responses(
            PASSES, events, downlinks=downlinks, during_contact=options, **routing
        )
        # (at 1.28 h, before c's contact, delivered at its time)
        self.assertEqual(found["delivered"].iloc[0], _hours(3.25))
        self.assertEqual(found["delivered"].iloc[1], _hours(6.25))
        latencies = compute_latencies(satellites, downlinks, options, **routing)
        expected = compute_event_responses(latencies, events, time_column="observed")
        pd.testing.assert_series_equal(found["delivered"], expected["delivered"])
        with self.assertRaisesRegex(ValueError, "give the downlinks"):
            compute_event_responses(PASSES, events, crosslinks=crosslinks)
        with self.assertRaisesRegex(ValueError, "buffer_time"):
            compute_event_responses(
                PASSES,
                events,
                downlinks=downlinks,
                buffer_time=timedelta(minutes=-1),
                **routing,
            )

    def test_downlinks_as_latencies(self):
        """Without commands, deliveries by the downlinks are those of the
        observations' latencies."""
        events = self._events([(PLACE, 0.0), (PLACE, 4.0), (PLACE, 7.0)])
        satellites = PASSES[PASSES.satellite.notna()]
        for during in ("end", "next", "immediate"):
            latencies = compute_latencies(satellites, DOWNLINKS, during_contact=during)
            expected = compute_event_responses(
                latencies, events, time_column="observed"
            )
            found = compute_event_responses(
                satellites, events, downlinks=DOWNLINKS, during_contact=during
            )
            pd.testing.assert_series_equal(found["delivered"], expected["delivered"])


class TestEventColumn(unittest.TestCase):
    """Observations made only because of one event."""

    def setUp(self):
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        place = Point(10, 20)
        self.events = gpd.GeoDataFrame(
            {"onset": [start, start]},
            geometry=[place, place],
            index=["x", "y"],
            crs="EPSG:4326",
        )
        self.looks = pd.DataFrame(
            {
                "target_hash": hash_geometry(place),
                "epoch": [start + timedelta(hours=hours) for hours in (1, 2, 3, 4)],
                "only": ["y", "x", None, "z"],
            }
        )

    def test_responses(self):
        found = compute_event_responses(self.looks, self.events, event_column="only")
        self.assertEqual(list(found.looks), [2, 2])
        self.assertEqual(
            list(found.response), [pd.Timedelta(hours=2), pd.Timedelta(hours=1)]
        )
        every = compute_event_responses(self.looks, self.events)
        self.assertEqual(list(every.looks), [4, 4])

    def test_numbered_events(self):
        # labels that are numbers, with some missing (and so not integers)
        found = compute_event_responses(
            self.looks.assign(only=[1, 0, None, 7]),
            self.events.reset_index(drop=True),
            event_column="only",
        )
        self.assertEqual(list(found.looks), [2, 2])

    def test_without_observations(self):
        found = compute_event_responses(
            self.looks.iloc[:0], self.events, event_column="only"
        )
        self.assertEqual(list(found.looks), [0, 0])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            compute_event_responses(self.looks, self.events, event_column="other")
        with self.assertRaises(ValueError):
            compute_event_responses(
                self.looks, self.events.set_axis(["x", "x"]), event_column="only"
            )
