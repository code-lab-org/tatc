"""
Unit tests for staged deployment paths under uncertain processes.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import itertools
import math
import unittest

import numpy as np

from tatc.tradespace import (
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    Economics,
    GeometricBrownianMotion,
    OperationsCost,
    Paths,
    SatelliteCost,
    Threshold,
    ThresholdStaging,
    expected_discounts,
    optimal_path,
    threshold_stages,
    walker_space,
)
from tatc.tradespace.processes import get_times

RATE = 0.1
DEMAND = Paths(
    GeometricBrownianMotion.from_growth(1.0, 3.0, 10, volatility=0.4),
    get_times(10, 1 / 12),
    2000,
    5,
)
LEVELS = np.array([1.2, 1.6, 2.0, 2.4, 3.0, 4.0])


def _discount(time):
    return (1 + RATE) ** -np.asarray(time, dtype=float)


def _accrued(time):
    """The present value of 1 a year to a time, continuously."""
    return (1 - _discount(time)) / math.log(1 + RATE)


def _passages(level, operator=">"):
    """The first decision (before the end) at which demand meets a level, in
    each scenario (infinite if none), by thresholds."""
    first = Threshold(DEMAND, operator, level).first()
    return np.where(first < 10 - 1e-9, first, np.inf)


class TestDiscounts(unittest.TestCase):
    """
    Unit tests for the expected discounts of first passages.
    """

    def test_continuous(self):
        """Discounts are the means over the scenarios of those of the first
        passages, which thresholds find one level at a time."""
        found = expected_discounts(DEMAND, LEVELS, RATE)
        for k, level in enumerate(LEVELS):
            first = _passages(level)
            reached = np.isfinite(first)
            self.assertAlmostEqual(found.reached[k], reached.mean())
            self.assertAlmostEqual(
                found.paid[k], np.where(reached, _discount(first), 0.0).mean()
            )
            self.assertAlmostEqual(
                found.operated[k], _accrued(np.where(reached, first, 10.0)).mean()
            )
        self.assertAlmostEqual(found.total, _accrued(10.0))

    def test_left_sums(self):
        """Operations accrued at the start of each month sum the discounts of
        the months before the passage."""
        found = expected_discounts(DEMAND, LEVELS, RATE, rule="left")
        months = np.arange(120) / 12
        for k, level in enumerate(LEVELS):
            first = _passages(level)
            ends = np.where(np.isfinite(first), first, 10.0)
            sums = [(_discount(months[months < t - 1e-9]) / 12).sum() for t in ends]
            self.assertAlmostEqual(found.operated[k], np.mean(sums))
        self.assertAlmostEqual(found.total, (_discount(months) / 12).sum())

    def test_options(self):
        """Decisions at other times, an earlier end, an offset of the
        discounting, and conditions below a level."""
        found = expected_discounts(
            DEMAND,
            [0.8, 0.6],
            RATE,
            operator="<",
            times=[1, 2, 3, 4, 5],
            end=4.5,
            start=2,
        )
        for k, level in enumerate([0.8, 0.6]):
            values = DEMAND.values[:, DEMAND.index([1, 2, 3, 4])]
            below = values < level
            index = np.where(below.any(axis=1), below.argmax(axis=1), -1)
            first = np.where(index >= 0, np.array([1, 2, 3, 4])[index], np.inf)
            paid = np.where(np.isfinite(first), (1 + RATE) ** -(2 + first), 0.0)
            self.assertAlmostEqual(found.paid[k], paid.mean())
        np.testing.assert_array_equal(found.later(), [[False, True], [False, False]])
        with self.assertRaises(ValueError):
            expected_discounts(DEMAND, LEVELS, RATE, rule="right")
        with self.assertRaises(ValueError):
            expected_discounts(DEMAND, LEVELS, RATE, operator="==")


def _all_paths(count, length):
    """Every sequence of distinct states of a length."""
    return itertools.permutations(range(count), length)


class TestOptimalPath(unittest.TestCase):
    """
    Unit tests for the search of paths.
    """

    def setUp(self):
        rng = np.random.default_rng(3)
        self.count = 6
        self.initial = rng.uniform(1, 10, self.count)
        self.initial[[1, 4]] = np.inf
        self.moves = rng.uniform(0, 5, (self.count, self.count))
        self.moves[rng.uniform(size=self.moves.shape) < 0.3] = np.inf
        np.fill_diagonal(self.moves, np.inf)
        self.final = rng.uniform(0, 20, self.count)
        self.final[[0, 2]] = np.nan  # (not allowed)

    def _cost(self, states):
        final = self.final[states[-1]]
        cost = self.initial[states[0]] + (math.inf if np.isnan(final) else final)
        return cost + sum(self.moves[a, b] for a, b in zip(states[:-1], states[1:]))

    def test_enumeration(self):
        """The search finds the cheapest of every path, of any length and of
        each."""
        every = [p for n in range(1, self.count + 1) for p in _all_paths(self.count, n)]
        best = min(every, key=self._cost)
        found = optimal_path(self.initial, self.moves, self.final)
        self.assertAlmostEqual(found.cost, self._cost(best))
        self.assertAlmostEqual(self._cost(found.states), found.cost)
        for n in (1, 2, 3):
            cheapest = min(self._cost(p) for p in _all_paths(self.count, n))
            found = optimal_path(self.initial, self.moves, self.final, stages=n)
            self.assertAlmostEqual(found.cost, cheapest)
            self.assertEqual(len(found), n if math.isfinite(cheapest) else 0)

    def test_no_decisions(self):
        """Without decisions before the end, no level is met."""
        found = expected_discounts(DEMAND, LEVELS, RATE, times=[], end=5)
        np.testing.assert_array_equal(found.reached, np.zeros(len(LEVELS)))
        np.testing.assert_array_equal(found.paid, np.zeros(len(LEVELS)))
        np.testing.assert_allclose(found.operated, found.total)
        late = expected_discounts(DEMAND, LEVELS, RATE, times=[5, 6], end=5)
        np.testing.assert_array_equal(late.reached, found.reached)

    def test_limit_of_stages(self):
        """The most stages of a path are at least one."""
        with self.assertRaisesRegex(ValueError, "max_stages"):
            optimal_path([1.0], np.array([[math.inf]]), [0.0], max_stages=0)

    def test_impossible(self):
        """Without an allowed start, no path is found."""
        found = optimal_path(np.full(3, np.inf), np.zeros((3, 3)), np.zeros(3))
        self.assertEqual(found.cost, math.inf)
        self.assertEqual(found.states, ())
        with self.assertRaises(ValueError):
            optimal_path(np.zeros(3), np.zeros((2, 2)), np.zeros(3))


# states of 1 to 4 planes of 2 satellites, of capacity 0.6 a satellite
CAPACITIES = np.array([1.2, 2.4, 3.6, 4.8])
SATELLITES = np.array([2, 4, 6, 8])
UNIT, OPERATIONS = 1.0, 0.5


def _staging():
    discounts = expected_discounts(DEMAND, CAPACITIES, RATE)
    moves = UNIT * (SATELLITES[None, :] - SATELLITES[:, None]).astype(float)
    return ThresholdStaging(
        discounts,
        initial=UNIT * SATELLITES,
        transitions=np.where(moves > 0, moves, np.inf),
        operations=OPERATIONS * SATELLITES,
        final=CAPACITIES > 3.0,
    )


class TestThresholdStaging(unittest.TestCase):
    """
    Unit tests for the expected costs of staged deployments.
    """

    def test_expected_cost(self):
        """The expected cost of a path is the mean of its cost in each
        scenario, deployed as demand first exceeds each capacity."""
        staging = _staging()
        for states in [(0, 2), (0, 1, 3), (1, 2, 3), (2,)]:
            passages = [_passages(CAPACITIES[s]) for s in states]
            starts = [np.zeros(DEMAND.count)] + [
                np.minimum(np.maximum.accumulate(passages[:k]), 10.0)[-1]
                for k in range(1, len(states))
            ]
            cost = UNIT * SATELLITES[states[0]]
            for k, state in enumerate(states):
                if k > 0:
                    added = SATELLITES[state] - SATELLITES[states[k - 1]]
                    cost = (
                        cost + np.where(starts[k] < 10, _discount(starts[k]), 0) * added
                    )
                stop = (
                    starts[k + 1]
                    if k + 1 < len(states)
                    else np.full(DEMAND.count, 10.0)
                )
                rate = OPERATIONS * SATELLITES[state]
                cost = cost + rate * (_accrued(stop) - _accrued(starts[k]))
            expected = cost.mean() if CAPACITIES[states[-1]] > 3 else math.inf
            self.assertAlmostEqual(staging.expected_cost(states), expected)

    def test_search(self):
        """The search finds the cheapest of every path of increasing capacity
        that ends above 3."""
        staging = _staging()
        paths = [
            p
            for n in range(1, 5)
            for p in itertools.combinations(range(4), n)
            if CAPACITIES[p[-1]] > 3
        ]
        costs = {p: staging.expected_cost(p) for p in paths}
        found = staging.search()
        self.assertEqual(found.states, min(costs, key=costs.get))
        self.assertAlmostEqual(found.cost, min(costs.values()))
        # decreasing capacities are not allowed
        self.assertEqual(staging.expected_cost((3, 2)), math.inf)

    def test_deployment(self):
        """The stages of a path deploy its planes as demand first exceeds each
        capacity: TAT-C's cost model prices them as the expected cost (with
        costs dated within years at their middles)."""
        staging = _staging()
        layout = (
            DesignSpace(layout=walker_space(inclination=60, planes=4, per_plane=2))
            .enumerate()[0]
            .layout
        )
        states = (0, 1, 3)
        planes = [[1], [2, 3]]
        times = DEMAND.grid[1:-1]
        stages = threshold_stages(DEMAND, CAPACITIES[list(states)], planes, times)
        self.assertEqual([s.planes for s in stages], [(1,), (2, 3)])
        self.assertEqual(stages[0].rule, Threshold(DEMAND, ">", CAPACITIES[0]))
        model = CostModel(
            SatelliteCost(first_unit=UNIT),
            operations=OperationsCost(per_satellite_year=OPERATIONS),
            discount_rate=RATE,
        )
        deployment = DeploymentSchedule(years=10).plan(layout, stages=stages)
        priced = Economics(model).scenarios(deployment)["cost present"].mean()
        self.assertAlmostEqual(
            priced, staging.expected_cost(states), delta=0.002 * priced
        )
        with self.assertRaises(ValueError):
            threshold_stages(DEMAND, CAPACITIES, planes, times)


if __name__ == "__main__":
    unittest.main()
