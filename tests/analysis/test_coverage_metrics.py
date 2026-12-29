"""
Unit tests for counting observations over time.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import pandas as pd

from tatc.analysis import count_observations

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
        import geopandas as gpd
        from shapely.geometry import Point

        from tatc.analysis import aggregate_observations, find_coincident_observations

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
