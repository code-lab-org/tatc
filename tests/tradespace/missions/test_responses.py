"""
Unit tests for the metrics of the responses of observations to events.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point

from tatc.analysis import compute_response_statistics, select_captures
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import Instrument
from tatc.tradespace import (
    DesignSpace,
    Integer,
    Observations,
    ObservationStudy,
    ResponseMetrics,
    Targets,
    build_constellation,
    walker_space,
)
from tatc.tradespace.fingerprint import get_fingerprint

START = datetime(2026, 7, 1, tzinfo=timezone.utc)
END = START + timedelta(hours=10)
PLACES = [Point(0, 0), Point(10, 0), Point(20, 0)]
HOURS = {0: [1.0, 4.0, 9.0], 1: [2.0, 2.5, 6.0, 7.0], 2: [5.0]}


def _observations(hours=None):
    rows = [(i, h) for i, items in (hours or HOURS).items() for h in items]
    return gpd.GeoDataFrame(
        {
            "target_hash": [f"t{i}" for i, _ in rows],
            "epoch": [START + timedelta(hours=h) for _, h in rows],
        },
        geometry=[PLACES[i] for i, _ in rows],
        crs="EPSG:4326",
    )


def _hours(statistics, column):
    return statistics[column].dt.total_seconds().to_numpy() / 3600


class TestResponseMetrics(unittest.TestCase):
    """
    Unit tests for the metrics of responses.
    """

    def test_statistics_of_targets(self):
        """
        Tests that the metrics are statistics of the targets' response
        statistics, in hours.
        """
        statistics = compute_response_statistics(
            _observations(), START, END, quantiles=(0.5, 0.9)
        )
        for name in ("mean", "median", "max"):
            metrics = ResponseMetrics(START, END, statistic=name)(_observations())
            self.assertEqual(
                list(metrics),
                [
                    "responded",
                    "response",
                    "response p50",
                    "response p90",
                    "max_response",
                ],
            )
            self.assertAlmostEqual(metrics["responded"], statistics.responded.mean())
            for column in ("response", "response p50", "response p90"):
                self.assertAlmostEqual(
                    metrics[column], getattr(np, name)(_hours(statistics, column))
                )

    def test_chances(self):
        """
        Tests that the metrics take each observation's chance of success,
        also with captures (selected without regard to the chances) and
        targets not observed.
        """
        observations = _observations().assign(
            clear=np.linspace(0.2, 0.9, len(_observations()))
        )
        metrics = ResponseMetrics(START, END, targets=4, probability_column="clear")(
            observations
        )
        statistics = compute_response_statistics(
            observations, START, END, probability_column="clear"
        )
        self.assertAlmostEqual(metrics["responded"], statistics.responded.sum() / 4)
        self.assertLess(statistics.responded.max(), 1)
        self.assertAlmostEqual(
            metrics["response"], _hours(statistics, "response").mean()
        )
        captured = ResponseMetrics(START, END, captures=1, probability_column="clear")(
            observations
        )
        selected = select_captures(observations, START, END, 1)
        expected = compute_response_statistics(
            selected, START, END, answer_at_end=True, probability_column="clear"
        )
        self.assertAlmostEqual(
            captured["response"], _hours(expected, "response").mean()
        )

    def test_unobserved_targets(self):
        """
        Tests that unobserved targets answer no onsets, or all at the end of
        the period.
        """
        observed = ResponseMetrics(START, END)(_observations())
        padded = ResponseMetrics(START, END, targets=4)(_observations())
        self.assertAlmostEqual(padded["responded"], 3 / 4 * observed["responded"])
        self.assertAlmostEqual(padded["response"], observed["response"])
        at_end = ResponseMetrics(START, END, targets=4, answer_at_end=True)
        statistics = compute_response_statistics(
            _observations(), START, END, answer_at_end=True
        )
        metrics = at_end(_observations())
        self.assertAlmostEqual(metrics["responded"], 1)
        self.assertAlmostEqual(
            metrics["response"], np.mean([*_hours(statistics, "response"), 5])
        )
        self.assertAlmostEqual(
            metrics["max_response"], np.mean([*_hours(statistics, "max_response"), 10])
        )
        with self.assertRaises(ValueError):
            ResponseMetrics(START, END, targets=2)(_observations())

    def test_targets_without_captures(self):
        """
        Tests that an observed target without captures in the period counts
        as one not observed.
        """
        late = _observations({**HOURS, 2: [11.0]})
        metrics = ResponseMetrics(START, END, captures=10)(late)
        padded = ResponseMetrics(START, END, targets=3, answer_at_end=True)(
            _observations({0: HOURS[0], 1: HOURS[1]})
        )
        self.assertAlmostEqual(metrics["responded"], padded["responded"])
        self.assertAlmostEqual(metrics["response"], padded["response"])

    def test_captures_deadline_and_prefix(self):
        """
        Tests a budget of captures, a deadline, and a prefix of the names.
        """
        metrics = ResponseMetrics(
            START, END, captures=1, deadline=timedelta(hours=1), prefix="fire "
        )(_observations())
        selected = select_captures(_observations(), START, END, 1)
        # onsets after the last capture are answered at the end, by default
        statistics = compute_response_statistics(
            selected, START, END, deadline=timedelta(hours=1), answer_at_end=True
        )
        self.assertTrue(all(name.startswith("fire ") for name in metrics))
        self.assertAlmostEqual(
            metrics["fire response"], _hours(statistics, "response").mean()
        )
        self.assertAlmostEqual(
            metrics["fire within_deadline"], statistics.within_deadline.mean()
        )
        self.assertEqual(metrics["fire responded"], 1)
        unanswered = ResponseMetrics(START, END, captures=1, answer_at_end=False)(
            _observations()
        )
        without_end = compute_response_statistics(selected, START, END)
        self.assertAlmostEqual(unanswered["responded"], without_end.responded.mean())
        self.assertLess(unanswered["responded"], 1)

    def test_without_observations(self):
        """
        Tests the metrics without observations: without targets, not a
        number; with targets, no onsets answered.
        """
        empty = _observations().iloc[:0]
        self.assertTrue(
            all(np.isnan(v) for v in ResponseMetrics(START, END)(empty).values())
        )
        metrics = ResponseMetrics(START, END, targets=3)(empty)
        self.assertEqual(metrics["responded"], 0)
        self.assertTrue(np.isnan(metrics["response"]))
        metrics = ResponseMetrics(START, END, targets=3, answer_at_end=True)(empty)
        self.assertAlmostEqual(metrics["response"], 5)

    def test_invalid(self):
        """
        Tests that invalid periods and options raise errors.
        """
        cases = [
            {"start": START.replace(tzinfo=None)},
            {"end": START},
            {"targets": -1},
            {"captures": True},
            {"captures": 1.5},
            {"statistic": "mode"},
            {"quantiles": (0.5, 1.5)},
            {"quantiles": (0.5, 0.5)},
            {"onset_density": pd.Series([1.0, -1.0], index=[START, END])},
        ]
        for case in cases:
            with self.subTest(case=case):
                with self.assertRaises(ValueError):
                    ResponseMetrics(**{"start": START, "end": END, **case})

    def test_study(self):
        """
        Tests the metrics of a study of observations, and that their options
        change its fingerprint.
        """
        space = DesignSpace(
            layout=walker_space(
                inclination=60, planes=Integer(1, 2), per_plane=Integer(1, 1)
            )
        )
        hours = timedelta(hours=6)

        def build(d):
            imager = Instrument(name="imager", field_of_regard=60)
            return build_constellation(d.layout, imager, epoch=START, altitude=600e3)

        observations = Observations(
            Targets(generate_points_fibonacci_lattice, count=10, rotate=True, seed=1),
            START,
            hours,
        )
        metrics = ResponseMetrics(START, START + hours, targets=10)
        results = ObservationStudy(space, build, observations, metrics).run(
            space.enumerate()
        )
        self.assertTrue(np.all(np.diff(results.responded) >= 0))
        self.assertTrue(np.all((results.responded >= 0) & (results.responded <= 1)))
        self.assertNotEqual(
            get_fingerprint(metrics),
            get_fingerprint(ResponseMetrics(START, START + hours, targets=9)),
        )
