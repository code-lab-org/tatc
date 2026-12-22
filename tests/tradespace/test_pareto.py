"""
Unit tests for the Pareto efficiency of the rows of summaries of designs:
fronts, ranks, and hypervolumes, and the dominance of points with
tolerances.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import itertools
import unittest

import numpy as np
import pandas as pd

from tatc.tradespace import (
    Criteria,
    Requirement,
    hypervolume,
    hypervolume_progress,
    pareto_front,
    pareto_ranks,
    summarize,
)
from tatc.tradespace.dominance import dominated


def _results(values):
    """Results of designs (rows) in replicates (columns), with a cost of 1."""
    return pd.DataFrame(
        [
            {
                "design": f"d{i}",
                "replicate": r,
                "cost": 1.0,
                "value": v,
                "feasible": True,
            }
            for i, row in enumerate(values)
            for r, v in enumerate(row)
        ]
    )


def _brute_hypervolume(costs: np.ndarray, reference: np.ndarray) -> float:
    """Hypervolume (to minimize) by inclusion-exclusion over subsets."""
    total = 0.0
    for size in range(1, len(costs) + 1):
        for subset in itertools.combinations(range(len(costs)), size):
            corner = costs[list(subset)].max(axis=0)
            total += (-1) ** (size + 1) * np.prod(np.clip(reference - corner, 0, None))
    return total


class TestPareto(unittest.TestCase):
    """
    Unit tests for Pareto efficiency.
    """

    def setUp(self):
        self.frame = pd.DataFrame(
            {
                "cost": [1, 2, 3, 2, 4, 1],
                "value": [1, 3, 4, 2, 4, 1],
            },
            index=list("abcdef"),
        )
        self.objectives = {"cost": "min", "value": "max"}

    def test_front(self):
        """The front is the non-dominated rows, including ties."""
        front = pareto_front(self.frame, self.objectives)
        self.assertEqual(list(front[front].index), ["a", "b", "c", "f"])
        flipped = pareto_front(self.frame, {"cost": "max", "value": "max"})
        self.assertEqual(list(flipped[flipped].index), ["e"])

    def test_ties(self):
        """Of rows with the same objectives, the first alone is efficient if
        asked, in each group."""
        front = pareto_front(self.frame, self.objectives, ties="first")
        self.assertEqual(list(front[front].index), ["a", "b", "c"])
        reordered = self.frame.loc[list("fedcba")]
        front = pareto_front(reordered, self.objectives, ties="first")
        self.assertEqual(list(front[front].index), ["f", "c", "b"])
        grouped = Criteria(self.objectives, by="sensor")
        frame = self.frame.assign(sensor=list("xxxxxy"))
        front = pareto_front(frame, grouped, ties="first")
        self.assertEqual(list(front[front].index), ["a", "b", "c", "f"])
        with self.assertRaises(ValueError):
            pareto_front(self.frame, self.objectives, ties="last")

    def test_ranks(self):
        """Ranks peel successive fronts."""
        ranks = pareto_ranks(self.frame, self.objectives)
        self.assertEqual(list(ranks), [0, 0, 0, 1, 1, 0])

    def test_hypervolume_2d(self):
        """The two-dimensional hypervolume is the area of the dominated staircase."""
        # costs (cost, -value) to (5, 0): a (1,-1), b (2,-3), c (3,-4)
        area = hypervolume(self.frame, self.objectives, {"cost": 5, "value": 0})
        self.assertAlmostEqual(area, 4 * 1 + 3 * 2 + 2 * 1)
        self.assertEqual(hypervolume(self.frame, self.objectives, [0, 10]), 0.0)
        self.assertEqual(hypervolume(self.frame.iloc[:0], self.objectives, [5, 0]), 0)

    def test_hypervolume_matches_brute_force(self):
        """Hypervolumes in three and four dimensions match inclusion-exclusion."""
        rng = np.random.default_rng(4)
        for dimensions in (3, 4):
            costs = rng.random((9, dimensions))
            frame = pd.DataFrame(costs, columns=[f"f{i}" for i in range(dimensions)])
            objectives = {column: "min" for column in frame.columns}
            reference = np.full(dimensions, 1.1)
            self.assertAlmostEqual(
                hypervolume(frame, objectives, reference),
                _brute_hypervolume(costs, reference),
            )

    def test_invalid(self):
        """Directions and references are checked."""
        with self.assertRaises(ValueError):
            pareto_front(self.frame, {"cost": "lowest"})
        with self.assertRaises(ValueError):
            hypervolume(self.frame, self.objectives, [1])

    def test_tolerance(self):
        """Rows within the tolerances of the front are efficient."""
        frame = pd.DataFrame(
            {"cost": [1.0, 1.05, 1.5, 2.0], "value": [1.0, 1.02, 0.99, 0.5]}
        )
        objectives = {"cost": "min", "value": "max"}
        self.assertEqual(
            list(pareto_front(frame, objectives)), [True, True, False, False]
        )
        # c is worse than a and b by 0.01 and 0.03 in value, within the
        # tolerance; d is not
        loose = Criteria(objectives, tolerances={"value": 0.05})
        self.assertEqual(list(pareto_front(frame, loose)), [True, True, True, False])
        self.assertEqual(list(pareto_ranks(frame, loose)), [0, 0, 0, 1])
        # a larger tolerance keeps d (worse than a by 0.5 in value)
        looser = Criteria(objectives, tolerances={"value": 0.6})
        self.assertTrue(pareto_front(frame, looser).all())

    def test_requirements_and_groups(self):
        """Rows that miss requirements are not efficient, and groups are separate."""
        frame = self.frame.assign(
            reliability=[1.0, 1.0, 0.2, 1.0, 1.0, np.nan], sensor=list("xxxxxy")
        )
        criteria = Criteria(
            self.objectives, requirements=[Requirement("reliability", ">=", 0.5)]
        )
        front = pareto_front(frame, criteria)
        # c (efficient by its objectives) and f (unknown) miss the
        # requirement, and e is efficient without c
        self.assertEqual(list(front[front].index), ["a", "b", "e"])
        ranks = pareto_ranks(frame, criteria)
        self.assertEqual(list(ranks[list("abde")]), [0, 0, 1, 0])
        # those that miss it rank after, in order of their violations
        self.assertEqual(list(ranks[["c", "f"]]), [2, 3])
        area = hypervolume(frame, criteria, {"cost": 5, "value": 0})
        self.assertAlmostEqual(area, 4 * 1 + 3 * 2 + 1 * 1)
        # f is alone in its group
        grouped = Criteria(self.objectives, by="sensor")
        front = pareto_front(frame, grouped)
        self.assertEqual(list(front[front].index), ["a", "b", "c", "f"])
        self.assertEqual(pareto_ranks(frame, grouped)["f"], 0)
        with self.assertRaises(ValueError):
            hypervolume(frame, grouped, [5, 0])
        with self.assertRaises(ValueError):
            pareto_front(self.frame, criteria)  # no column of the requirement

    def test_missing_group(self):
        """Rows without a value of a column of groups are a group of their own."""
        frame = pd.DataFrame(
            {"cost": [1.0, 0.5, 2.0, 0.2], "sensor": ["x", None, "x", np.nan]}
        )
        grouped = Criteria({"cost": "min"}, by="sensor")
        # the rows without a sensor are judged together, not left out
        self.assertEqual(list(pareto_front(frame, grouped)), [True, False, False, True])
        self.assertEqual(list(pareto_ranks(frame, grouped)), [0, 1, 1, 0])


class TestRelativeTolerance(unittest.TestCase):
    """
    Unit tests for tolerances proportional to objectives.
    """

    def test_relative(self):
        """A percentage tolerates differences in proportion to the values."""
        frame = pd.DataFrame({"cost": [1, 1, 2, 2], "value": [100.0, 96.0, 4.0, 3.0]})
        objectives = {"cost": "min", "value": "max"}
        # 5% of 96 (4.8) tolerates 96 against 100; 5% of 3 (0.15) does not
        # tolerate 3 against 4
        front = pareto_front(frame, Criteria(objectives, tolerances={"value": "5%"}))
        self.assertEqual(list(front), [True, True, False, False])
        # an absolute tolerance of 1 does not tolerate 96 against 100
        absolute = pareto_front(frame, Criteria(objectives, tolerances={"value": 1.0}))
        self.assertEqual(list(absolute), [True, False, False, False])


class TestSummaries(unittest.TestCase):
    """
    Unit tests for the efficient designs of summaries (a row per design), and
    the functions of summaries given the results of a study.
    """

    def setUp(self):
        self.results = _results([[1, 2, 3], [5, 6, 7]])
        self.objectives = {"cost": "min", "value": "max"}

    def test_pareto(self):
        """Summaries of criteria give the efficient designs, in each group."""
        results = pd.concat(
            [
                _results([[10, 12, 14, 16], [5, 30, 5, 30]]).assign(
                    cost=2.0, size="small"
                ),
                _results([[1] * 4]).assign(design="d2", size="large"),
            ],
            ignore_index=True,
        )
        criteria = Criteria(self.objectives, by="size")
        summary = summarize(results, criteria)
        self.assertEqual(
            list(summary.pareto),
            list(pareto_front(summary.drop(columns="pareto"), criteria)),
        )
        # designs d0 (a mean of 13) and d1 (17.5) of the same cost, and d2 alone
        self.assertEqual(
            dict(zip(summary.design, summary.pareto)),
            {"d0": False, "d1": True, "d2": True},
        )

    def test_results_raise(self):
        """Results with a row per replicate are not summaries of designs."""
        for function in (pareto_front, pareto_ranks):
            with self.assertRaisesRegex(ValueError, "summarize"):
                function(self.results, self.objectives)
        with self.assertRaisesRegex(ValueError, "summarize"):
            hypervolume(self.results, self.objectives, [2, 0])
        indexed = self.results.set_index("design")
        with self.assertRaisesRegex(ValueError, "summarize"):
            pareto_front(indexed, self.objectives)

    def test_groups_of_designs(self):
        """A design may have a row in each group of the criteria's `by`."""
        summary = pd.concat(
            [
                pd.DataFrame({"design": ["a", "b"], "value": [1, 2], "s": "x"}),
                pd.DataFrame({"design": ["a", "b"], "value": [2, 1], "s": "y"}),
            ]
        )
        front = pareto_front(summary, Criteria({"value": "max"}, by="s"))
        self.assertEqual(list(front), [False, True, True, False])
        with self.assertRaises(ValueError):
            pareto_front(summary, {"value": "max"})
        # rows without designs are any rows
        rows = pd.DataFrame({"value": [1, 1, 2]})
        self.assertEqual(
            list(pareto_front(rows, {"value": "max"})), [False, False, True]
        )


class TestManyPoints(unittest.TestCase):
    """
    Unit tests for the dominance of many points.
    """

    @staticmethod
    def _every_pair(costs, tolerances=None):
        """Dominance by comparing every pair of points."""
        absolute, relative = (
            np.zeros((2, costs.shape[1])) if tolerances is None else tolerances
        )
        beaten = np.zeros(len(costs), dtype=bool)
        for i, point in enumerate(costs):
            penalized = costs + absolute + relative * np.abs(point)
            no_worse = np.all(penalized <= point, axis=1)
            better = np.any(penalized < point, axis=1)
            beaten[i] = np.any(no_worse & better)
        return beaten

    def test_matches_every_pair(self):
        """Dominance, with or without tolerances, is that of every pair."""
        rng = np.random.default_rng(3)
        sets = (
            rng.random((700, 3)),
            rng.integers(0, 4, (700, 3)).astype(float),
            np.vstack([rng.random((150, 2))] * 3),
            np.column_stack([rng.integers(1, 11, 900), rng.normal(0, 30, 900)]),
        )
        tolerances = (
            None,
            np.array([[0.0, 0.0, 0.1], [0.0, 0.0, 0.0]]),
            np.array([[0.0, 0.0, 0.0], [0.05, 0.0, 0.1]]),
        )
        for costs in sets:
            for tolerance in tolerances:
                if tolerance is not None:
                    tolerance = tolerance[:, : costs.shape[1]]
                np.testing.assert_array_equal(
                    dominated(costs, tolerance),
                    self._every_pair(costs, tolerance),
                )

    @staticmethod
    def _beaten_by_any(points, others, relative=0.0):
        """
        Whether any of others dominates each point (in blocks of points),
        penalized by a share of the magnitude of the point's last cost.
        """
        beaten = np.zeros(len(points), dtype=bool)
        for start in range(0, len(points), 50):
            part = points[start : start + 50, None, :]
            penalized = np.broadcast_to(others[None], (len(part),) + others.shape)
            penalized = penalized.copy()
            penalized[..., -1] += relative * np.abs(part[..., -1])
            no_worse = np.all(penalized <= part, axis=2)
            better = np.any(penalized < part, axis=2)
            beaten[start : start + 50] = np.any(no_worse & better, axis=1)
        return beaten

    def test_many_points(self):
        """
        Fronts of many points are found quickly, and are those of comparing
        every pair: no point dominates a point of the front, and a point of
        the front dominates each other point.
        """
        rng = np.random.default_rng(4)
        frame = pd.DataFrame(rng.random((20_000, 3)), columns=["a", "b", "c"])
        front = pareto_front(frame, {"a": "min", "b": "min", "c": "max"}).to_numpy()
        # costs to minimize
        costs = frame.to_numpy() * [1, 1, -1]
        self.assertGreater(front.sum(), 0)
        self.assertFalse(self._beaten_by_any(costs[front], costs).any())
        self.assertTrue(self._beaten_by_any(costs[~front], costs[front]).all())
        tolerant = pareto_front(
            frame,
            Criteria({"a": "min", "b": "min", "c": "max"}, tolerances={"c": "5%"}),
        ).to_numpy()
        self.assertTrue((tolerant >= front).all())
        self.assertGreater(tolerant.sum(), front.sum())
        # with c better by more than 5% of the dominated point's value; a
        # point dominated so is also dominated so by a point of the front
        # (no worse than its dominator, as the penalty depends only on it)
        self.assertFalse(self._beaten_by_any(costs[tolerant], costs, 0.05).any())
        self.assertTrue(self._beaten_by_any(costs[~tolerant], costs[front], 0.05).all())


class TestHypervolumeProgress(unittest.TestCase):
    """
    Unit tests for the hypervolume of searches as they proceed.
    """

    def test_progress(self):
        """The hypervolume of the first designs evaluated, in steps."""
        results = pd.DataFrame(
            {
                "design": ["a", "a", "b", "c", "d"],
                "replicate": [0, 1, 0, 0, 0],
                "feasible": [True, True, True, True, False],
                "x": [1.0, 3.0, 4.0, 1.0, np.nan],
                "y": [4.0, 6.0, 8.0, 2.0, np.nan],
            }
        )
        objectives = {"x": "min", "y": "max"}
        # a (2, 5) and b (4, 8) dominate 58 of the box to (10, 0), and c (1,
        # 2) adds 2; the infeasible design d adds nothing
        progress = hypervolume_progress(results, objectives, (10, 0), step=2)
        self.assertEqual(progress.index.tolist(), [2, 4])
        np.testing.assert_allclose(progress.values, [58.0, 60.0])
        last = hypervolume_progress(results, objectives, (10, 0), step=3)
        self.assertEqual(last.index.tolist(), [3, 4])
        np.testing.assert_allclose(last.values, [60.0, 60.0])
        with self.assertRaises(ValueError):
            hypervolume_progress(results, objectives, (10, 0), step=0)

    def test_one_objective(self):
        """The hypervolume of one objective is the best value's improvement on the
        reference."""
        frame = pd.DataFrame({"x": [4.0, 2.0, 7.0]})
        self.assertAlmostEqual(hypervolume(frame, {"x": "min"}, (10,)), 8.0)
        self.assertAlmostEqual(hypervolume(frame, {"x": "max"}, (1,)), 6.0)


class TestMissingObjectives(unittest.TestCase):
    """
    Unit tests for designs with missing objectives.
    """

    def test_not_efficient(self):
        """A design with a missing objective is not efficient, and dominates none."""
        summary = pd.DataFrame(
            {"design": list("abc"), "x": [1.0, np.nan, 2.0], "y": [1.0, 0.0, 0.0]}
        )
        objectives = {"x": "min", "y": "min"}
        self.assertEqual(list(pareto_front(summary, objectives)), [True, False, True])
        self.assertEqual(list(pareto_ranks(summary, objectives)), [0, 1, 0])
        self.assertAlmostEqual(hypervolume(summary, objectives, {"x": 3, "y": 2}), 3.0)


class TestInfiniteObjectives(unittest.TestCase):
    """
    Unit tests for designs with infinite objectives.
    """

    def test_dominated(self):
        """A design with an infinite cost is dominated by a better one of a
        finite cost, with tolerances or without."""
        summary = pd.DataFrame(
            {"design": list("abc"), "x": [np.inf, 1.0, np.inf], "y": [2.0, 1.0, 0.5]}
        )
        objectives = {"x": "min", "y": "min"}
        for tolerances in ({}, {"y": 0.1}, {"x": "5%"}, {"x": 1.0, "y": "5%"}):
            criteria = Criteria(objectives, tolerances=tolerances)
            self.assertEqual(
                list(pareto_front(summary, criteria)), [False, True, True], tolerances
            )
