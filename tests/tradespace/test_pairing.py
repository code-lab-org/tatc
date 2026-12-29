"""
Unit tests for paired comparisons of designs, over the replicates that both
have.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import itertools
import unittest
import warnings

import numpy as np
import pandas as pd

from tatc.tradespace import (
    Across,
    Criteria,
    DesignSpace,
    Fixed,
    Infeasible,
    Integer,
    Quantile,
    Requirement,
    Study,
    Uncertain,
    pareto_probability,
    refine,
)
from tatc.tradespace.dominance import dominance_matrix, dominated_by
from tatc.tradespace.refinement import _allocate_pairs

OBJECTIVES = {"cost": "min", "value": "max"}


def _results(values, costs=None):
    """Results of designs of a cost and a value in each replicate (by index)."""
    return pd.DataFrame(
        [
            {
                "design": name,
                "replicate": k,
                "feasible": value is not None,
                "cost": (costs or {}).get(name, 1.0),
                "value": np.nan if value is None else float(value),
            }
            for name, series in values.items()
            for k, value in series.items()
        ]
    )


def _front(results, criteria=None, **options):
    """The efficient designs of the results, by paired comparisons."""
    summary = pareto_probability(
        results, criteria or OBJECTIVES, n_resamples=50, paired=True, **options
    )
    return set(summary[summary.pareto].design), summary.set_index("design")


def _noisy_study(common, seed=0, **options):
    """Ten designs 0.1 apart, whose replicates share noise."""
    space = DesignSpace(
        i=Integer(0, 9), shared=Uncertain.normal(0, 1), own=Uncertain.seed()
    )

    def evaluate(d):
        noise = np.random.default_rng([d.own, d.i]).normal()
        return {"value": 0.1 * d.i + common * d.shared + 0.3 * noise}

    return Study(space, lambda d: d, evaluate, replicates=5, seed=seed, **options)


class TestPairedProbability(unittest.TestCase):
    """
    Unit tests for probabilities of efficiency by paired comparisons.
    """

    def test_same_replicates(self):
        """
        Tests that designs of the same replicates are judged alike, paired or
        not.
        """
        rng = np.random.default_rng(0)
        values = {f"d{i}": dict(enumerate(rng.normal(size=8))) for i in range(12)}
        costs = {f"d{i}": i % 4 for i in range(12)}
        results = _results(values, costs)
        for criteria in (
            Criteria(OBJECTIVES, tolerances={"value": 0.2}),
            Criteria(
                {"cost": "min", "value p20": "max"},
                statistics={"value p20": Quantile("value", 0.2)},
            ),
        ):
            pd.testing.assert_frame_equal(
                pareto_probability(results, criteria, paired=True),
                pareto_probability(results, criteria),
            )

    def test_shared_replicates(self):
        """
        Tests that a design is compared over the replicates of both: better in
        each of them, it is efficient, though its mean over them is less than
        the other's over more.
        """
        results = _results({"a": {0: 1, 1: 2}, "b": {0: 0.5, 1: 1.5, 2: 9, 3: 9, 4: 9}})
        front, summary = _front(results)
        self.assertEqual(front, {"a"})
        self.assertEqual(summary.pareto_probability["a"], 1)
        self.assertEqual(summary.pareto_probability["b"], 0)
        # the statistics are over every replicate
        self.assertAlmostEqual(summary.value["b"], 5.8)
        self.assertEqual(
            list(pareto_probability(results, OBJECTIVES).pareto), [False, True]
        )

    def test_dominated_rival(self):
        """
        Tests that a design with few replicates that another dominates does not
        dominate one that is better over many.
        """
        results = _results(
            {
                # over the first two: c > b > a; over all six: a > c
                "a": {0: 0, 1: 0, 2: 9, 3: 9, 4: 9, 5: 9},
                "b": {0: 1, 1: 1},
                "c": {0: 2, 1: 2, 2: 1, 3: 1, 4: 1, 5: 1},
            }
        )
        self.assertEqual(_front(results)[0], {"a"})
        # without the design that dominates it, it does
        without = results[results.design != "c"]
        self.assertEqual(_front(without)[0], {"b"})

    def test_brute_force(self):
        """
        Tests the efficient designs against comparisons of each pair, for
        random sets of replicates, and that some design is efficient.
        """
        rng = np.random.default_rng(1)
        tolerance = 0.3
        criteria = Criteria(OBJECTIVES, tolerances={"value": tolerance})
        for _ in range(60):
            counts = rng.choice([2, 4, 7], size=9)
            values = {
                f"d{i}": dict(enumerate(rng.normal(size=n)))
                for i, n in enumerate(counts)
            }
            costs = {name: int(rng.integers(3)) for name in values}

            def beats(a, b, values=values, costs=costs):
                shared = sorted(set(values[a]) & set(values[b]))
                mean = {k: np.mean([values[k][r] for r in shared]) for k in (a, b)}
                return costs[a] <= costs[b] and mean[a] >= mean[b] + tolerance

            expected: set = set()
            for name in sorted(values, key=lambda k: len(values[k])):
                rivals = [k for k in values if len(values[k]) >= len(values[name])]
                rivals += [k for k in expected if k not in rivals]
                if not any(beats(k, name) for k in rivals if k != name):
                    expected.add(name)
            front, _ = _front(_results(values, costs), criteria)
            self.assertEqual(front, expected)
            self.assertTrue(front)

    def test_nothing_shared(self):
        """
        Tests that designs without a (feasible) replicate in common are
        compared over all of those of each.
        """
        for values in (
            {"a": {0: 1, 1: 1}, "b": {2: 3, 3: 3}},
            {"a": {0: 1, 1: 1}, "b": {0: None, 1: None, 2: 3, 3: 3}},
        ):
            self.assertEqual(_front(_results(values))[0], {"b"})

    def test_requirements(self):
        """
        Tests that requirements are of all of the replicates of each design,
        and that a design that does not meet them dominates none.
        """
        criteria = Criteria(
            OBJECTIVES, requirements=[Requirement("feasible", ">=", 0.9)]
        )
        results = _results(
            {"a": {0: 1, 1: 1}, "b": {0: 2, 1: 2, 2: None, 3: 2}, "c": {0: 0, 1: 0}}
        )
        self.assertEqual(_front(results, criteria)[0], {"a"})

    def test_scenarios(self):
        """
        Tests paired comparisons by the worst over scenarios, and by groups.
        """
        frames = []
        for scenario, shift in (("good", 1.0), ("bad", 0.0)):
            frame = _results(
                {"a": {0: 1, 1: 2}, "b": {0: 0.5, 1: 1.5, 2: 9, 3: 9, 4: 9}}
            )
            frames.append(frame.assign(scenario=scenario, value=frame["value"] + shift))
        results = pd.concat(frames, ignore_index=True)
        across = Criteria(OBJECTIVES, across=Across("scenario", "worst"))
        self.assertEqual(_front(results, across)[0], {"a"})
        summary = pareto_probability(
            results, Criteria(OBJECTIVES, by="scenario"), paired=True
        )
        self.assertEqual(set(summary[summary.pareto].design), {"a"})
        self.assertEqual(summary.pareto.sum(), 2)

    def test_dominance_matrix(self):
        """Tests which points dominate each, with tolerances."""
        rng = np.random.default_rng(2)
        points, others = rng.integers(4, size=(7, 2)), rng.integers(4, size=(5, 2))
        tolerances = np.array([[0.5, 0.0], [0.0, 0.1]])
        matrix = dominance_matrix(points, others, tolerances)
        for i, j in itertools.product(range(7), range(5)):
            expected = dominated_by(points[[i]], others[[j]], tolerances)[0]
            self.assertEqual(matrix[i, j], expected)
        self.assertEqual(dominance_matrix(points, others[:0]).shape, (7, 0))


class TestPairedRefinement(unittest.TestCase):
    """
    Unit tests for refinements by paired comparisons.
    """

    def setUp(self):
        catcher = warnings.catch_warnings()
        catcher.__enter__()  # pylint: disable=unnecessary-dunder-call
        self.addCleanup(catcher.__exit__, None, None, None)
        warnings.filterwarnings("ignore", r"\d+ designs remain uncertain", UserWarning)

    def test_shared_noise(self):
        """
        Tests that noise that every design shares does not change a paired
        refinement, which finds the best design more often than one that is
        not.
        """
        found = {True: 0, False: 0}
        for seed in range(8):
            fronts = {}
            for common, paired in ((0, True), (3, True), (3, False)):
                study = _noisy_study(common, seed)
                refinement = refine(
                    study,
                    {"value": "max"},
                    study.run(),
                    max_replicates=30,
                    max_rounds=4,
                    n_resamples=60,
                    paired=paired,
                )
                picked = [design.i for design in refinement.designs]
                fronts[common, paired] = (picked, refinement.evaluations)
            self.assertEqual(fronts[0, True], fronts[3, True])
            for paired in found:
                found[paired] += fronts[3, paired][0] == [9]
        self.assertGreaterEqual(found[True], found[False] + 3)

    def test_rivals(self):
        """
        Tests that a surely efficient design is refined with the uncertain ones
        that it may dominate, and that designs that are surely inefficient, or
        that dominate no uncertain one, are not.
        """
        space = DesignSpace(i=Integer(0, 3), own=Uncertain.seed())
        cost, value = (0, 1, 1, 2), (0, 50, -50, 51)
        noise = (0, 3, 0, 3)  # design 3 is uncertain by its rival, design 1

        def evaluate(d):
            draw = np.random.default_rng([d.own, d.i]).normal()
            return {"cost": cost[d.i], "value": value[d.i] + noise[d.i] * draw}

        study = Study(space, lambda d: d, evaluate, replicates=5, seed=3)
        for paired, expected in ((True, {1, 3}), (False, {3})):
            refinement = refine(
                study, OBJECTIVES, study.run(), max_rounds=1, paired=paired
            )
            counts = refinement.summary.set_index("i").replicates
            self.assertEqual(set(counts[counts > 5].index), expected)

    def test_limits(self):
        """Tests the budget and the most replicates of a paired refinement."""
        study = _noisy_study(1)
        results = study.run()
        for budget in (0, 7, 23):
            refinement = refine(
                study, {"value": "max"}, results, budget=budget, paired=True
            )
            self.assertLessEqual(refinement.evaluations, budget)
            self.assertEqual(len(refinement.results), 50 + refinement.evaluations)
        refinement = refine(
            study, {"value": "max"}, results, max_replicates=8, paired=True
        )
        self.assertEqual(refinement.summary.replicates.max(), 8)
        rows = refinement.results.duplicated(["design", "replicate"])
        self.assertFalse(rows.any())

    def test_allocation(self):
        """
        Tests that designs and their rivals are given replicates up to the
        same number, within the budget, and none that would not be shared.
        """
        following = pd.Series({"a": 5, "b": 5, "c": 20, "d": 10})
        rivals = {"a": ["c"], "b": ["d"], "d": ["b"]}

        def allocate(keys, allowed="abcd", budget=None, most=None):
            return _allocate_pairs(
                keys,
                rivals,
                following,
                set(allowed),
                step=5,
                max_replicates=most,
                budget=budget,
            )

        self.assertEqual(allocate(["a"]), {"a": 5})  # its rival has enough
        self.assertEqual(allocate(["b"]), {"b": 5})
        self.assertEqual(allocate(["b", "d"]), {"b": 10, "d": 5})
        self.assertEqual(allocate(["b", "d"], budget=9), {"b": 7, "d": 2})
        self.assertEqual(allocate(["b", "d"], most=12), {"b": 7, "d": 2})
        self.assertEqual(allocate(["b", "d"], budget=0), {})
        # a rival with fewer that cannot be refined
        self.assertEqual(allocate(["d"], allowed="d"), {})
        self.assertEqual(allocate(["b"], allowed="b"), {"b": 5})

    def test_infeasible_replicates(self):
        """Tests a paired refinement of designs infeasible in some replicates."""
        space = DesignSpace(i=Integer(0, 4), z=Uncertain.normal(0, 1), k=Fixed(0.3))

        def evaluate(d):
            if d.z > 0.5 and d.i > 2:
                raise Infeasible("too much")
            return {"value": d.k * d.i + d.z}

        study = Study(space, lambda d: d, evaluate, replicates=5)
        refinement = refine(
            study, {"value": "max"}, study.run(), max_replicates=20, paired=True
        )
        self.assertTrue(refinement.designs)

    def test_needs_common_random_numbers(self):
        """Tests that a study that draws for each design is rejected."""
        study = _noisy_study(1, common_random_numbers=False)
        with self.assertRaisesRegex(ValueError, "common random numbers"):
            refine(study, {"value": "max"}, study.run(), paired=True)
