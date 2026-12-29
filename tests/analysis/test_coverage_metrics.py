"""
Unit tests for the metrics of coverage: counts of observations over time, and
their aggregation, reduction, and summary.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point

from tatc.analysis import (
    aggregate_observations,
    collect_observations,
    count_observations,
    evaluate_architecture,
    reduce_observations,
    summarize_coverage,
)
from tatc.schemas import Architecture, CircularOrbit, Instrument, Satellite
from tatc.utils import hash_geometry

START = datetime(2026, 1, 1, tzinfo=timezone.utc)


def _minutes(value):
    return pd.Timestamp(START + timedelta(minutes=value))


class TestCountObservations(unittest.TestCase):
    """
    Unit tests for `count_observations`.
    """

    def setUp(self):
        self.observations = pd.DataFrame(
            {
                "start": [_minutes(1), _minutes(2.5), _minutes(-5), _minutes(9)],
                "end": [_minutes(3), _minutes(2.5), _minutes(0.5), _minutes(20)],
                "kind": ["a", "b", "a", "b"],
                "plane": [0, 0, 1, 1],
            }
        )

    def test_counts(self):
        """
        Test that each step counts the observations that overlap it
        (inclusive of their ends), within the period, including those that
        start before it or end after it, and the last partial step.
        """
        counts = count_observations(
            self.observations,
            START,
            START + timedelta(minutes=9.5),
            timedelta(minutes=1),
        )
        self.assertListEqual(list(counts.columns), ["observations"])
        self.assertEqual(counts.index[0], pd.Timestamp(START))
        self.assertEqual(len(counts), 10)
        self.assertListEqual(list(counts.observations), [1, 1, 2, 1, 0, 0, 0, 0, 0, 1])
        # none that start after the period, within the last whole step
        counts = count_observations(
            self.observations,
            START + timedelta(minutes=5),
            START + timedelta(minutes=8.5),
            timedelta(minutes=3),
        )
        self.assertListEqual(list(counts.observations), [0, 0])

    def test_groups(self):
        """
        Test that the counts of each group (of one or more columns) are
        separate columns that sum to the counts.
        """
        end = START + timedelta(minutes=10)
        step = timedelta(minutes=1)
        total = count_observations(self.observations, START, end, step)
        by_kind = count_observations(self.observations, START, end, step, by="kind")
        self.assertListEqual(list(by_kind.columns), ["a", "b"])
        pd.testing.assert_series_equal(
            by_kind.sum(axis=1), total.observations, check_names=False
        )
        by_both = count_observations(
            self.observations, START, end, step, by=["kind", "plane"]
        )
        self.assertIn(("a", 1), by_both.columns)
        self.assertEqual(by_both[("a", 1)].iloc[0], 1)

    def test_groups_without_observations(self):
        """
        Test that there are no groups without observations in the period.
        """
        for observations, start in (
            (self.observations.iloc[:0], START),
            (self.observations, START + timedelta(days=1)),
        ):
            for by in ("kind", ["kind", "plane"]):
                with self.subTest(observations=len(observations), by=by):
                    counts = count_observations(
                        observations,
                        start,
                        start + timedelta(minutes=2),
                        timedelta(minutes=1),
                        by=by,
                    )
                    self.assertEqual(counts.shape, (2, 0))

    def test_invalid(self):
        """
        Test that a step that is not positive or a reversed period raises a
        `ValueError`, and that no observations give counts of zero.
        """
        with self.assertRaises(ValueError):
            count_observations(
                self.observations, START, START + timedelta(hours=1), timedelta(0)
            )
        with self.assertRaises(ValueError):
            count_observations(
                self.observations, START, START - timedelta(hours=1), timedelta(1)
            )
        empty = count_observations(
            self.observations.iloc[:0],
            START,
            START + timedelta(minutes=2),
            timedelta(minutes=1),
        )
        self.assertListEqual(list(empty.observations), [0, 0])


if __name__ == "__main__":
    unittest.main()

    def test_without_columns(self):
        """
        Test that a data frame without columns has no observations to count.
        """
        period = START, START + timedelta(minutes=3), timedelta(minutes=1)
        counts = count_observations(pd.DataFrame(), *period)
        self.assertListEqual(list(counts.observations), [0, 0, 0])
        groups = count_observations(pd.DataFrame(), *period, by=["kind", "plane"])
        self.assertEqual(groups.shape, (3, 0))


class TestDurations(unittest.TestCase):
    """
    Unit tests for the durations of observations that are reduced or gridded.
    """

    def test_numbers(self):
        """
        Test that durations given as numbers, whose unit is not known, raise
        an error rather than being read as nanoseconds, and that those given
        as text are read.
        """
        import geopandas as gpd
        from shapely.geometry import Point, box

        from tatc.analysis import grid_observations, reduce_observations

        spans = pd.to_timedelta([25.0, 35.0], unit="s")
        observations = gpd.GeoDataFrame(
            {"target_hash": ["0"] * 2, "access": spans, "revisit": spans},
            geometry=[Point(0, 0)] * 2,
            crs="EPSG:4326",
        )
        expected = reduce_observations(observations)
        self.assertEqual(expected.access[0], pd.Timedelta(seconds=30))
        text = observations.assign(access=observations.access.astype(str))
        self.assertEqual(reduce_observations(text).access[0], expected.access[0])
        missing = reduce_observations(observations.assign(revisit=None))
        self.assertTrue(pd.isna(missing.revisit[0]))
        cells = gpd.GeoDataFrame(
            {"cell_id": [0]}, geometry=[box(-1, -1, 1, 1)], crs="EPSG:4326"
        )
        for column in ("access", "revisit"):
            with self.subTest(column=column):
                message = f"the {column} must be spans of time, not numbers"
                with self.assertRaisesRegex(ValueError, message):
                    reduce_observations(observations.assign(**{column: [25, 35]}))
                with self.assertRaisesRegex(ValueError, message):
                    grid_observations(expected.assign(**{column: 30.0}), cells)


class TestAggregateKinds(unittest.TestCase):
    """
    Unit tests for the contributors of aggregated and coincident
    observations of several kinds of platforms.
    """

    def test_instruments_pair_with_platforms(self):
        """
        Test that contributors are in order of their kind and then start, so
        that the instruments pair with the platform columns in turn.
        """
        from tatc.analysis import find_coincident_observations

        rows = [
            ("radar_station", "R", None, 0),
            ("aircraft", "A", "camera", 1),
            ("satellite", "S", "wide", 2),
            ("aircraft", "B", "lidar", 3),
        ]
        columns = ("satellite", "aircraft", "radar_station")
        observations = gpd.GeoDataFrame(
            {
                "target_hash": ["0"] * len(rows),
                **{
                    column: [
                        name if kind == column else None for kind, name, *_ in rows
                    ]
                    for column in columns
                },
                "instrument": [row[2] for row in rows],
                "start": [_minutes(row[3]) for row in rows],
                "epoch": [_minutes(row[3] + 5) for row in rows],
                "end": [_minutes(row[3] + 10) for row in rows],
            },
            geometry=[Point(0, 0)] * len(rows),
            crs="EPSG:4326",
        )
        for result in (
            aggregate_observations(observations),
            find_coincident_observations(observations),
        ):
            self.assertEqual(len(result), 1)
            self.assertEqual(result["satellite"].iloc[0], "S")
            self.assertEqual(result["aircraft"].iloc[0], "A, B")
            self.assertEqual(result["radar_station"].iloc[0], "R")
            self.assertEqual(result["instrument"].iloc[0], "wide, camera, lidar")


class TestSummarizeCoverage(unittest.TestCase):
    """
    Unit tests for `summarize_coverage`.
    """

    end = START + timedelta(minutes=100)
    targets = gpd.GeoDataFrame(
        {"area": [1.0, 1.0, 2.0, 6.0]},
        geometry=[Point(x, 0) for x in range(4)],
        crs="EPSG:4326",
    )

    def _observe(self, *periods):
        """Observations of targets (by index) from and to minutes."""
        places = [self.targets.geometry.iloc[k] for k, *_ in periods]
        return gpd.GeoDataFrame(
            {
                "target_hash": [hash_geometry(place) for place in places],
                "satellite": "S",
                "instrument": "I",
                "start": [_minutes(first) for _, first, _ in periods],
                "end": [_minutes(last) for *_, last in periods],
            },
            geometry=places,
            crs="EPSG:4326",
        )

    def _summarize(self, observations, **arguments):
        arguments = {"targets": self.targets} | arguments
        return summarize_coverage(observations, START, self.end, **arguments)

    def assert_minutes(self, summary, **expected):
        """Checks times (minutes, or `None` if missing), with `_` for a space."""
        for name, minutes in expected.items():
            value = summary[name.replace("_p", " p")]
            with self.subTest(name=name):
                if minutes is None:
                    self.assertIs(value, pd.NaT)
                else:
                    self.assertEqual(value, pd.Timedelta(minutes=minutes))

    def test_every_target_counts(self):
        """Targets without observations, or a revisit, are longer than others."""
        observations = self._observe(
            # two samples, of which the first is of two observations
            *[(0, 10, 12), (0, 11, 14), (0, 34, 36)],
            # three samples
            *[(1, 0, 1), (1, 11, 12), (1, 32, 34)],
            # one sample
            (2, 50, 52),
        )
        summary = self._summarize(observations)
        self.assertEqual(summary["targets"], 4)
        self.assertEqual(summary["observed_fraction"], 0.75)
        self.assertEqual(summary["revisited_fraction"], 0.5)
        self.assertEqual(summary["samples"], 1.5)
        # revisits of 15 (10 and 20) and 20 minutes, and two without one
        self.assert_minutes(summary, revisit=None, revisit_p50=20, revisit_p90=None)
        # gaps of 64, 66, 50, and 100 minutes
        self.assert_minutes(summary, max_gap=100, max_gap_p50=64, max_gap_p90=100)
        self.assert_minutes(
            summary, coverage_time=None, coverage_time_p50=10, coverage_time_p90=None
        )
        # of the targets observed twice, the revisit is that of
        # `reduce_observations`
        targets = self.targets.iloc[:2]
        summary = self._summarize(observations, targets=targets, quantiles=[1])
        reduced = reduce_observations(aggregate_observations(observations), targets)
        self.assertEqual(summary["revisit"], reduced["revisit"].mean())
        self.assertEqual(summary["samples"], reduced["samples"].mean())
        self.assert_minutes(summary, revisit=17.5, revisit_p100=20, coverage_time=10)

    def test_weights(self):
        """Weights apply to the fractions, means, and quantiles."""
        observations = self._observe(
            (0, 10, 10), (0, 20, 20), (1, 5, 5), (2, 40, 40), (2, 80, 80)
        )
        summary = self._summarize(observations, weight="area")
        self.assertAlmostEqual(summary["observed_fraction"], 0.4)
        self.assertAlmostEqual(summary["revisited_fraction"], 0.3)
        self.assertAlmostEqual(summary["samples"], 0.7)
        # the target never observed is 60% of the weight
        self.assert_minutes(summary, max_gap_p50=100, coverage_time_p50=None)
        # targets of zero weight do not count
        targets = self.targets.assign(area=[1, 0, 1, 0])
        summary = self._summarize(observations, targets=targets, weight="area")
        self.assertEqual(summary["targets"], 2)
        self.assertEqual(summary["observed_fraction"], 1)
        self.assert_minutes(summary, revisit=25, revisit_p50=10, coverage_time=40)

    def test_full_coverage(self):
        """The fractions and samples of full coverage are exactly one."""
        generator = np.random.default_rng(5)
        end = START + timedelta(minutes=1)
        for count in range(1, 40):
            targets = gpd.GeoDataFrame(
                {"area": generator.random(count) + 0.1},
                geometry=[Point(x, 0) for x in range(count)],
                crs="EPSG:4326",
            )
            observations = gpd.GeoDataFrame(
                {
                    "target_hash": [hash_geometry(place) for place in targets.geometry],
                    "start": START,
                    "end": end,
                },
                geometry=targets.geometry,
            )
            for weight in (None, "area"):
                with self.subTest(count=count, weight=weight):
                    summary = summarize_coverage(
                        observations, START, end, targets, weight=weight
                    )
                    self.assertEqual(summary["observed_fraction"], 1)
                    self.assertEqual(summary["revisited_fraction"], 1)
                    self.assertEqual(summary["samples"], 1)

    def test_small_weights(self):
        """The quantile of all targets includes those of the smallest weights."""
        targets = self.targets.iloc[:2].assign(area=[1e20, 1])
        summary = self._summarize(
            self._observe((0, 10, 10)), targets=targets, weight="area", quantiles=[1]
        )
        self.assert_minutes(summary, max_gap=100, max_gap_p100=100)
        self.assert_minutes(summary, coverage_time=None, coverage_time_p100=None)
        # others include them if they are more than the rest
        targets = targets.assign(area=[1e10, 1])
        summary = self._summarize(
            self._observe((0, 10, 10)),
            targets=targets,
            weight="area",
            quantiles=[0.99, 1 - 1e-11],
        )
        self.assertEqual(
            [summary.iloc[-2], summary.iloc[-1]], [pd.Timedelta(minutes=10), pd.NaT]
        )

    def test_random(self):
        """The coverage is that of a timeline of each second."""
        generator = np.random.default_rng(3)
        length, count = 300, 25
        end = START + timedelta(seconds=length)
        places = [Point(x, 1) for x in range(count)]
        target = generator.integers(0, count - 2, 60)
        first = generator.integers(-40, length + 20, 60)
        last = first + generator.integers(1, 60, 60)
        observed = np.zeros((count, length), dtype=bool)
        for k, a, b in zip(target, first, last):
            observed[k, max(a, 0) : max(b, 0)] = True
        samples, gaps, revisits, waits = [], [], [], []
        for row in observed:
            # the lengths of the runs of seconds observed and not
            edges = np.flatnonzero(np.diff(row.astype(int))) + 1
            runs = np.split(row, edges)
            between = [len(run) for run in runs[1:-1] if not run[0]]
            samples.append(sum(run[0] for run in runs))
            gaps.append(max([len(run) for run in runs if not run[0]], default=0))
            revisits.append(np.mean(between) if between else np.inf)
            waits.append(np.argmax(row) if row.any() else np.inf)
        summary = summarize_coverage(
            gpd.GeoDataFrame(
                {
                    "target_hash": [hash_geometry(places[k]) for k in target],
                    "start": [START + timedelta(seconds=int(a)) for a in first],
                    "end": [START + timedelta(seconds=int(b)) for b in last],
                },
                geometry=[places[k] for k in target],
                crs="EPSG:4326",
            ),
            START,
            end,
            gpd.GeoSeries(places, crs="EPSG:4326"),
            quantiles=(0, 0.2, 0.5),
        )
        self.assertAlmostEqual(summary["samples"], np.mean(samples))
        self.assertEqual(summary["max_gap"].total_seconds(), max(gaps))
        for name, values in (
            ("revisit", revisits),
            ("max_gap", gaps),
            ("coverage_time", waits),
        ):
            expected = np.quantile(values, [0, 0.2, 0.5], method="inverted_cdf")
            for q, value in zip((0, 20, 50), expected):
                with self.subTest(name=name, q=q):
                    self.assertAlmostEqual(
                        summary[f"{name} p{q}"].total_seconds(), value, places=5
                    )

    def test_continuous(self):
        """A target observed throughout has no gaps and a revisit of zero."""
        observations = self._observe((0, -10, 60), (0, 60, 200))
        summary = self._summarize(observations, targets=self.targets.iloc[:1])
        self.assertEqual(summary["revisited_fraction"], 1)
        self.assertEqual(summary["samples"], 1)
        self.assert_minutes(summary, revisit=0, max_gap=0, coverage_time=0)
        # one sample of any less of the period has no revisit
        observations = self._observe((0, 1, 100))
        summary = self._summarize(observations, targets=self.targets.iloc[:1])
        self.assertEqual(summary["revisited_fraction"], 0)
        self.assert_minutes(summary, revisit=None, max_gap=1, coverage_time=1)

    def test_outside(self):
        """Observations outside the period are left out, and others are cut."""
        observations = self._observe(
            (0, -9, -5), (0, -5, 0), (0, 90, 130), (1, 100, 101)
        )
        summary = self._summarize(observations, targets=self.targets.iloc[:2])
        self.assertEqual(summary["samples"], 0.5)
        self.assert_minutes(summary, max_gap_p50=90, max_gap=100)

    def test_none(self):
        """Without observations, no target is observed."""
        for observations in (self._observe((0, 1, 2)).iloc[:0], pd.DataFrame()):
            summary = self._summarize(observations)
            self.assertEqual(summary["observed_fraction"], 0)
            self.assert_minutes(summary, revisit=None, max_gap_p50=100, max_gap=100)

    def test_instants(self):
        """Observations of a time alone last an instant."""
        observations = self._observe((0, 10, 10), (0, 30, 30))
        instants = observations.rename(columns={"start": "time"}).drop(columns="end")
        pd.testing.assert_series_equal(
            self._summarize(observations), self._summarize(instants)
        )
        # also with others that have periods
        both = pd.concat([instants, self._observe((1, 5, 8))])
        self.assertEqual(self._summarize(both)["observed_fraction"], 0.5)
        # those at the start and at the end are within the period
        observations = self._observe((0, 0, 0), (0, 100, 100), (1, 101, 101))
        summary = self._summarize(observations, targets=self.targets.iloc[:2])
        self.assertEqual(summary["samples"], 1)
        self.assert_minutes(summary, revisit_p50=100, max_gap_p50=100)

    def test_other_targets(self):
        """Observations of none of the targets give a warning."""
        others = gpd.GeoSeries([Point(9, 9)], crs="EPSG:4326")
        with self.assertWarnsRegex(UserWarning, "none of the observations"):
            summary = self._summarize(self._observe((0, 1, 2)), targets=others)
        self.assertEqual(summary["observed_fraction"], 0)

    def test_invalid(self):
        """Invalid arguments are rejected."""
        observations = self._observe((0, 1, 2))
        for message, arguments in (
            ("give all of the targets", {"targets": None}),
            ("no targets", {"targets": self.targets.iloc[:0]}),
            ("no column 'people'", {"weight": "people"}),
            ("quantiles must be from 0 to 1", {"quantiles": [90]}),
            *(
                (
                    "weights",
                    {"targets": self.targets.assign(area=area), "weight": "area"},
                )
                for area in (0, -1, np.nan)
            ),
        ):
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    self._summarize(observations, **arguments)
        with self.assertRaisesRegex(ValueError, "must not be empty"):
            summarize_coverage(observations, START, START, self.targets)

    def test_architecture(self):
        """The summary can be the metrics of an architecture."""
        satellites = [
            Satellite(
                name=f"S{k}",
                orbit=CircularOrbit(
                    mean_altitude=600e3, inclination=10, true_anomaly=180 * k
                ),
                instruments=[Instrument(name="I", field_of_regard=100)],
            )
            for k in range(2)
        ]
        end = START + timedelta(hours=12)
        evaluation = evaluate_architecture(
            Architecture(name="A", satellites=satellites),
            list(self.targets.geometry),
            START,
            end,
            metrics=lambda observations: summarize_coverage(
                observations, START, end, self.targets
            ),
        )
        expected = summarize_coverage(
            collect_observations(list(self.targets.geometry), satellites, START, end),
            START,
            end,
            self.targets,
        )
        self.assertGreater(expected["samples"], 2)
        pd.testing.assert_series_equal(pd.Series(evaluation.metrics), expected)
