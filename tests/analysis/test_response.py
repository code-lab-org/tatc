"""
Unit tests for the tatc.analysis.response module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point

import itertools

from tatc.analysis import (
    compute_event_responses,
    compute_latencies,
    compute_response_statistics,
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
    waits = np.full(len(onsets), np.nan)
    for i, onset in enumerate(onsets):
        later = answers[times >= onset]
        if len(later) and np.isfinite(later.min()):
            waits[i] = (later.min() - onset) / 3600
    return waits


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


def _mean_wait_to_end(hours, rates=None):
    """
    The mean wait (hours) of onsets every second of the period (with rates
    as in `_rates_per_second`, or equal), for the next look, or the end of
    the period after the last.
    """
    onsets = np.arange(0, (END - START).total_seconds()) + 0.5
    weights = np.ones(len(onsets)) if rates is None else _rates_per_second(rates)
    looks = np.append(np.sort(hours) * 3600, (END - START).total_seconds())
    waits = looks[np.searchsorted(looks, onsets)] - onsets
    return np.sum(weights * waits) / weights.sum() / 3600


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
