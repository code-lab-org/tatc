"""
Unit tests for uncertain processes in time and the stages that read them.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import pickle
import unittest

import numpy as np

from tatc.tradespace import (
    DesignSpace,
    DeploymentSchedule,
    GeometricBrownianMotion,
    LogisticGrowth,
    OrnsteinUhlenbeck,
    Paths,
    PoissonProcess,
    Stage,
    Threshold,
    Uncertain,
    walker_space,
)
from tatc.tradespace.processes import get_times

# four planes of three satellites
LAYOUT = DesignSpace(layout=walker_space(inclination=60, planes=4, per_plane=3))
SCHEDULE = DeploymentSchedule(
    years=10, development_years=1, production_rate=6, launch_interval=0.25
)
GROWTH = GeometricBrownianMotion.from_growth(1.0, 10.0, years=10, volatility=0.3)
DEMAND = Paths(GROWTH, get_times(10, 1 / 12), 400, 7)
DECISIONS = np.arange(1, 120) / 12


def _layout():
    return LAYOUT.enumerate()[0].layout


def _stages(paths=DEMAND):
    """Planes 1 to 3, each deployed when demand exceeds its level."""
    return [Stage([k], DECISIONS, Threshold(paths, ">", 0.8 * k)) for k in (1, 2, 3)]


def _within(test, values, expected, sigmas=4.0):
    """Asserts that the mean of samples is within sigmas of its standard error."""
    error = np.std(values, ddof=1) / math.sqrt(len(values))
    test.assertLess(abs(np.mean(values) - expected), sigmas * error)


class TestProcesses(unittest.TestCase):
    """
    Unit tests for the distributions of processes.
    """

    def test_geometric_brownian_motion(self):
        """Its logarithm is normal with the drift and volatility, and its mean
        grows at the drift rate (from its expected growth)."""
        paths = Paths(GROWTH, get_times(10, 0.5), 20_000, 1).values
        self.assertTrue(np.all(paths[:, 0] == 1.0))
        logs = np.log(paths[:, -1])
        mu, sigma = math.log(10) / 10, 0.3
        _within(self, logs, (mu - sigma**2 / 2) * 10)
        self.assertAlmostEqual(np.std(logs), sigma * math.sqrt(10), delta=0.03)
        _within(self, paths[:, -1], 10.0)

    def test_jumps_keep_the_mean(self):
        """Jumps are compensated, so that the expected value still grows at the
        drift rate, while the logarithm spreads by the jumps too."""
        process = GeometricBrownianMotion(
            2.0, 0.05, 0.1, jump_rate=2.0, jump_mean=-0.1, jump_std=0.2
        )
        values = Paths(process, get_times(5, 0.25), 40_000, 3).values[:, -1]
        _within(self, values, 2.0 * math.exp(0.05 * 5))
        # the variance of the logarithm: diffusion and compound Poisson jumps
        variance = 0.1**2 * 5 + 2.0 * 5 * (0.2**2 + 0.1**2)
        self.assertAlmostEqual(np.var(np.log(values)), variance, delta=0.05)

    def test_mean_reversion(self):
        """An Ornstein-Uhlenbeck process has its exact mean and variance on any
        grid, and a logarithmic one its lognormal mean."""
        process = OrnsteinUhlenbeck(5.0, 1.0, reversion=0.5, volatility=0.4)
        values = Paths(process, get_times(3, 0.7), 40_000, 5).values[:, -1]
        _within(self, values, 1.0 + 4.0 * math.exp(-1.5))
        variance = 0.4**2 * (1 - math.exp(-3)) / (2 * 0.5)
        self.assertAlmostEqual(np.var(values), variance, delta=0.01)
        logged = OrnsteinUhlenbeck(5.0, 1.0, reversion=0.5, volatility=0.4, log=True)
        paths = Paths(logged, get_times(3, 0.7), 40_000, 5)
        _within(self, paths.values[:, -1], float(paths.expected()[-1]))

    def test_poisson_events(self):
        """The first event of a Poisson process is exponentially distributed."""
        paths = Paths(PoissonProcess(0.2), get_times(10, 0.01), 20_000, 2)
        first = Threshold(paths, ">=", 1).first()
        _within(self, np.isfinite(first), 1 - math.exp(-2))
        _within(self, first[first <= 5], 1 / 0.2 - 5 / math.expm1(1))

    def test_logistic_growth(self):
        """A logistic curve is deterministic, solves its differential equation,
        and passes through its expected value."""
        curve = LogisticGrowth.from_growth(0.1e6, 20e6, 5e6, 10)
        paths = Paths(curve, get_times(10, 0.01), 3, 1).values
        np.testing.assert_array_equal(paths[0], paths[2])
        self.assertAlmostEqual(paths[0, 0], 0.1e6)
        self.assertAlmostEqual(paths[0, -1], 5e6, delta=1e-3)
        # dx/dt = r x (1 - x / K), by central differences
        x = paths[0]
        slope = (x[2:] - x[:-2]) / 0.02
        expected = curve.rate * x[1:-1] * (1 - x[1:-1] / 20e6)
        np.testing.assert_allclose(slope, expected, rtol=1e-3)
        with self.assertRaises(ValueError):
            LogisticGrowth(5.0, 2.0, 1.0)

    def test_validation(self):
        """Processes reject impossible parameters."""
        with self.assertRaises(ValueError):
            GeometricBrownianMotion(0.0)
        with self.assertRaises(ValueError):
            GeometricBrownianMotion(1.0, volatility=-1)
        with self.assertRaises(ValueError):
            OrnsteinUhlenbeck(-1.0, 1.0, log=True)
        with self.assertRaises(ValueError):
            PoissonProcess(-1.0)

    def test_expected_values(self):
        """The expected values of processes are the means of their paths."""
        times = get_times(4, 1.0)
        for process in (
            GeometricBrownianMotion(2.0, 0.05, 0.1),
            OrnsteinUhlenbeck(1.0, mean=3.0, reversion=0.5, volatility=0.2),
            OrnsteinUhlenbeck(1.0, mean=3.0, reversion=0.0, volatility=0.2),
            PoissonProcess(2.0, initial=1.0),
        ):
            with self.subTest(process=process):
                values = Paths(process, times, 20_000, 5).values
                for j, expected in enumerate(process.expected(times)):
                    if j == 0:
                        np.testing.assert_allclose(values[:, 0], expected)
                    else:
                        _within(self, values[:, j], expected)


class TestPaths(unittest.TestCase):
    """
    Unit tests for sample paths.
    """

    def test_times(self):
        """Grids run from 0 by the step, ending at the years."""
        self.assertEqual(get_times(1, 0.25), (0.0, 0.25, 0.5, 0.75, 1.0))
        self.assertEqual(get_times(1, 0.4), (0.0, 0.4, 0.8, 1.0))
        self.assertEqual(get_times(times=[0, 2, 3]), (0.0, 2.0, 3.0))
        for times in ([1, 2], [0, 2, 2], [0]):
            with self.assertRaises(ValueError):
                get_times(times=times)
        with self.assertRaises(ValueError):
            get_times(1, 0.25, times=[0, 1])

    def test_values_drawn_once(self):
        """Values are drawn when first read, read-only, kept for the same paths,
        and not pickled with the paths."""
        paths = Paths(GROWTH, get_times(10, 0.5), 1000, 11)
        values = paths.values
        self.assertIs(Paths(GROWTH, get_times(10, 0.5), 1000, 11).values, values)
        self.assertFalse(values.flags.writeable)
        self.assertLess(len(pickle.dumps(paths)), 2000)
        np.testing.assert_array_equal(pickle.loads(pickle.dumps(paths)).values, values)
        other = Paths(GROWTH, get_times(10, 0.5), 1000, 12).values
        self.assertFalse(np.array_equal(other, values))

    def test_values_at_times(self):
        """The value at a time is that of the grid at or before it."""
        paths = Paths(GROWTH, get_times(2, 0.5), 3, 1)
        grid = paths.values
        np.testing.assert_array_equal(paths.at(0.74), grid[:, 1])
        np.testing.assert_array_equal(paths.at(0.75), grid[:, 1])
        self.assertEqual(paths.at(1.0, 2), grid[2, 2])
        self.assertEqual(paths.at(-1.0, 0), grid[0, 0])
        self.assertEqual(paths.at(5.0, 0), grid[0, -1])
        with self.assertRaises(ValueError):
            paths.scenario(None)
        with self.assertRaises(ValueError):
            paths.scenario(3)

    def test_uncertain_process(self):
        """Designs of a replicate share the paths of an uncertain process, which
        replicates draw anew."""
        space = DesignSpace(
            planes=Uncertain.process(GROWTH, 10, 1 / 12, paths=50),
            other=Uncertain.seed(),
        )
        designs = space.enumerate()
        first = designs[0].realize(0, seed=3).planes
        self.assertIsInstance(first, Paths)
        self.assertEqual(len(first), 50)
        self.assertEqual(first, designs[0].realize(0, seed=3).planes)
        self.assertNotEqual(first, designs[0].realize(1, seed=3).planes)
        self.assertIsNone(designs[0].planes)
        self.assertIn("paths=50", repr(space.children["planes"]))


class TestThresholds(unittest.TestCase):
    """
    Unit tests for thresholds of processes as rules of stages.
    """

    def test_decide(self):
        """A threshold decides at the first time it holds, in every scenario,
        as a loop over the times does."""
        threshold = Threshold(DEMAND, ">=", 2.0)
        times = [0.5, 1.25, 3.0, 7.9]
        found = threshold.decide(times)
        for k in range(len(DEMAND)):
            held = [t for t in times if DEMAND.at(t, k) >= 2.0]
            self.assertEqual(found[k], times.index(held[0]) if held else -1)
        first = threshold.first()
        for k in range(len(DEMAND)):
            held = [t for t in DEMAND.times if DEMAND.at(t, k) >= 2.0]
            self.assertEqual(first[k], held[0] if held else math.inf)
        with self.assertRaises(ValueError):
            Threshold(DEMAND, "==", 1)

    def test_scenarios_match_simulations(self):
        """The histories of every scenario at once equal those simulated one
        scenario at a time, by rules that read the processes."""
        deployment = SCHEDULE.plan(_layout(), stages=_stages())
        self.assertEqual(deployment.scenario_count(), len(DEMAND))
        histories = deployment.planned_scenarios()
        self.assertEqual(len(histories), len(DEMAND))
        # scenarios of the same decisions share a history
        self.assertLess(len({id(h) for h in histories}), len(DEMAND))
        decided = deployment.decisions()
        for k in range(0, len(DEMAND), 13):
            simulated = deployment.simulate(scenario=k)
            self.assertEqual(simulated.decided, histories[k].decided)
            self.assertEqual(simulated.launches, histories[k].launches)
            self.assertEqual(simulated.operating, histories[k].operating)
            np.testing.assert_array_equal(
                decided[k], [np.nan if t is None else t for t in simulated.decided]
            )
        with self.assertRaises(ValueError):
            deployment.planned()  # which scenario?

    def test_other_rules(self):
        """Rules that read processes otherwise decide by simulating each
        scenario, as thresholds do."""
        rules = [
            Stage([k], DECISIONS, lambda d, k=k: d.value(DEMAND) > 0.8 * k)
            for k in (1, 2, 3)
        ]
        by_rules = SCHEDULE.plan(_layout(), stages=rules).decisions(len(DEMAND))
        by_thresholds = SCHEDULE.plan(_layout(), stages=_stages()).decisions()
        np.testing.assert_array_equal(by_rules, by_thresholds)

    def test_counts_agree(self):
        """The thresholds of a deployment read paths of one number of scenarios."""
        other = Paths(GROWTH, get_times(10, 1 / 12), 3, 7)
        stages = [Stage([1], 1.0, Threshold(DEMAND)), Stage([2], 1.0, Threshold(other))]
        with self.assertRaises(ValueError):
            SCHEDULE.plan(_layout(), stages=stages).scenario_count()
        single = Paths(GROWTH, get_times(10, 1 / 12), 1, 7)
        plain = SCHEDULE.plan(_layout(), stages=_stages(single))
        self.assertEqual(plain.scenario_count(), 1)
        self.assertEqual(plain.planned().decided, plain.planned_scenarios()[0].decided)

    def test_no_decisions(self):
        """A condition holds at none of no times."""
        np.testing.assert_array_equal(
            Threshold(DEMAND, ">", 0.0).decide([]), np.full(DEMAND.count, -1)
        )


if __name__ == "__main__":
    unittest.main()
