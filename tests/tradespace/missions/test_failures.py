"""
Unit tests for failures of satellites and launches, their restoration, and
simulations of missions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import math
import unittest
import warnings
from unittest import mock

import numpy as np
import pandas as pd

from tatc.tradespace import (
    BathtubLifetime,
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    Integer,
    LaunchCost,
    Mean,
    OperationsCost,
    PiecewiseLifetime,
    Probability,
    Quantile,
    RestorationPolicy,
    SatelliteCost,
    Stage,
    StandardDeviation,
    Study,
    Uncertain,
    WeibullLifetime,
    build_constellation,
    pareto_front,
    policy_space,
    summarize,
    walker_space,
)
from tatc.tradespace.missions import expectations as expectations_module
from tatc.tradespace.missions.expectations import (
    ExactExpectationsError,
    exact_expectations,
)
from tatc.tradespace.missions.failures import Lifetime
from tatc.tradespace.missions.histories import (
    allocate_histories,
    evaluate_histories,
    summarize_histories,
)
from tatc.tradespace.missions.mission import (
    Capability,
    PhaseCache,
    evaluate_phases,
    summarize_phases,
)
from tatc.tradespace.missions.simulation import _Simulation
from tatc.tradespace import configure


def _walker(planes=1, per_plane=2):
    (design,) = DesignSpace(
        layout=walker_space(
            inclination=55.0, planes=planes, per_plane=per_plane, relative_spacing=0
        )
    ).enumerate()
    return design.layout


def _names(count):
    return [f"satellite {k + 1}" for k in range(count)]


DEGRADE = RestorationPolicy(restore=False)


@dataclasses.dataclass(frozen=True)
class _Fixed(Lifetime):
    """A life of a fixed duration (the first satellite only, if `first`)."""

    years: float

    def cumulative_hazard(self, age):
        return np.where(np.asarray(age) >= self.years, np.inf, 0.0)

    def hazard(self, age):
        return np.zeros_like(np.asarray(age, dtype=float))

    def from_uniform(self, uniform):
        return self.years


def _empirical(life, ages, n=40_000, seed=1):
    rng = np.random.default_rng(seed)
    lives = np.array([life.sample(rng) for _ in range(n)])
    return np.array([(lives > age).mean() for age in ages])


class TestLifetimes(unittest.TestCase):
    """
    Unit tests for distributions of life.
    """

    ages = np.array([0.5, 2.0, 5.0, 9.0])

    def test_former_names(self):
        """The former names of the distributions are deprecated aliases."""
        # pylint: disable=import-outside-toplevel
        import tatc.tradespace
        from tatc.tradespace.missions import failures

        for former, name in [
            ("Exponential", ExponentialLifetime),
            ("Weibull", WeibullLifetime),
            ("Bathtub", BathtubLifetime),
            ("Piecewise", PiecewiseLifetime),
        ]:
            for module in (tatc.tradespace, failures):
                with self.subTest(former, module=module.__name__):
                    with self.assertWarnsRegex(DeprecationWarning, name.__name__):
                        self.assertIs(getattr(module, former), name)
        self.assertNotIn("Weibull", tatc.tradespace.__all__)
        with self.assertRaises(AttributeError):
            _ = tatc.tradespace.Gamma

    def test_exponential(self):
        """A constant failure rate."""
        life = ExponentialLifetime(0.2)
        np.testing.assert_allclose(life.survival(self.ages), np.exp(-0.2 * self.ages))
        np.testing.assert_allclose(life.hazard(self.ages), 0.2)
        np.testing.assert_allclose(
            _empirical(life, self.ages), life.survival(self.ages), atol=0.01
        )
        self.assertEqual(
            ExponentialLifetime(0).sample(np.random.default_rng(0)), math.inf
        )
        with self.assertRaises(ValueError):
            ExponentialLifetime(-1)

    def test_weibull(self):
        """Decreasing and increasing failure rates."""
        infant, wear = WeibullLifetime(0.5, 20), WeibullLifetime(4, 6)
        for life in (infant, wear):
            np.testing.assert_allclose(
                _empirical(life, self.ages), life.survival(self.ages), atol=0.01
            )
        self.assertGreater(infant.hazard(0.5), infant.hazard(5))
        self.assertLess(wear.hazard(0.5), wear.hazard(5))
        with self.assertRaises(ValueError):
            WeibullLifetime(0, 1)

    def test_bathtub(self):
        """Competing causes: hazards add, the earliest fails."""
        parts = (
            WeibullLifetime(0.5, 30),
            ExponentialLifetime(0.05),
            WeibullLifetime(5, 7),
        )
        life = BathtubLifetime(*parts)
        np.testing.assert_allclose(
            life.hazard(self.ages), sum(p.hazard(self.ages) for p in parts)
        )
        np.testing.assert_allclose(
            life.survival(self.ages),
            np.prod([p.survival(self.ages) for p in parts], axis=0),
        )
        np.testing.assert_allclose(
            _empirical(life, self.ages), life.survival(self.ages), atol=0.01
        )
        # high early, low in the middle, high late
        hazard = life.hazard(np.array([0.05, 3.0, 9.0]))
        self.assertTrue(hazard[0] > hazard[1] < hazard[2])
        self.assertEqual(BathtubLifetime().sample(np.random.default_rng(0)), math.inf)

    def test_piecewise(self):
        """Failure rates by intervals of age."""
        life = PiecewiseLifetime([0, 1, 4], [0.3, 0.05, 0.2])
        np.testing.assert_allclose(life.hazard(np.array([0.5, 2, 6])), [0.3, 0.05, 0.2])
        expected = np.exp(
            -np.array([0.15, 0.3 + 0.05, 0.3 + 0.15 + 0.2, 0.3 + 0.15 + 1.0])
        )
        np.testing.assert_allclose(life.survival(self.ages), expected)
        np.testing.assert_allclose(
            _empirical(life, self.ages), life.survival(self.ages), atol=0.01
        )
        never = PiecewiseLifetime([0, 1], [0.5, 0.0])
        self.assertGreater(
            np.mean(
                [never.sample(np.random.default_rng(s)) == math.inf for s in range(400)]
            ),
            0.5,
        )
        for breaks, rates in (
            ([1, 2], [0.1, 0.1]),
            ([0, 2], [0.1]),
            ([0, 2, 1], [1, 1, 1]),
        ):
            with self.assertRaises(ValueError):
                PiecewiseLifetime(breaks, rates)

    def test_models(self):
        """Lives of each type of satellite, and failures of launches."""
        model = FailureModel(
            life={"a": ExponentialLifetime(0.1), "b": None}, launch=0.05
        )
        self.assertEqual(model.life_of("a"), ExponentialLifetime(0.1))
        self.assertIsNone(model.life_of("b"))
        with self.assertRaises(ValueError):
            model.life_of("c")
        with self.assertRaises(ValueError):
            FailureModel(launch=1.5)


class TestSimulation(unittest.TestCase):
    """
    Unit tests for simulated missions.
    """

    def setUp(self):
        # one plane of 2 satellites, launched at year 1, for a mission of 4 years
        self.schedule = DeploymentSchedule(
            years=4, development_years=1, production_rate=4, launch_interval=0.5
        )
        self.layout = _walker(1, 2)
        self.names = _names(2)
        # every satellite fails 1.5 years after it begins to operate
        self.failures = FailureModel(life=_Fixed(1.5))

    def _simulate(self, policy, failures=None, seed=0):
        deployment = self.schedule.plan(self.layout, policy=policy)
        return deployment.simulate(failures or self.failures, seed)

    def test_without_failures(self):
        """Without failures, the history is the deployment's."""
        deployment = self.schedule.plan(self.layout)
        history = deployment.simulate()
        self.assertEqual(history.failures, [])
        self.assertEqual(
            history.operating, {(0, 0): [(1.5, 5.5)], (0, 1): [(1.5, 5.5)]}
        )
        model = CostModel(
            SatelliteCost(development=10, first_unit=5),
            launch=LaunchCost(per_launch=3),
            operations=OperationsCost(per_satellite_year=1),
        )
        self.assertAlmostEqual(
            model.estimate(deployment).total, model.estimate(history).total
        )
        # a failure model without a seed draws no failures
        with self.assertWarnsRegex(UserWarning, "without a seed"):
            unfailed = deployment.simulate(self.failures, seed=None)
        self.assertEqual(unfailed.failures, [])
        self.assertEqual(history.metrics()["availability"], 1.0)

    def test_degrade(self):
        """Without restoration, failed satellites stay failed."""
        history = self._simulate(RestorationPolicy(restore=False))
        # both fail at 3.0 (1.5 years after their launch at 1.5)
        self.assertEqual(history.operating[0, 0], [(1.5, 3.0)])
        self.assertEqual(len(history.failures), 2)
        self.assertEqual(history.restorations, [])
        self.assertAlmostEqual(history.metrics()["availability"], 1.5 / 4)
        phases = history.phases(self.names)
        self.assertEqual(
            [(p.start, p.end, len(p.satellites)) for p in phases],
            [(1.5, 3.0, 2), (3.0, 5.5, 0)],
        )

    def test_restore_by_production(self):
        """A failed satellite is produced, then launched at the next slot."""
        policy = RestorationPolicy(detection_years=0.1, procurement_years=0.2)
        history = self._simulate(policy)
        # failed at 3.0, ordered at 3.1, produced from 3.3 to 3.55 (the
        # second after it, to 3.8), each launched when ready (slots 0.5 apart)
        restored = sorted(
            (p, failed, round(when, 6), source)
            for p, failed, when, source in [
                (pos, f, r, s) for _, pos, f, r, s in history.restorations[:2]
            ]
        )
        self.assertEqual([r[2] for r in restored], [3.55, 4.05])
        self.assertTrue(all(r[3] == "production" for r in restored))
        produced = [
            (round(b.begin, 6), round(b.end, 6), b.satellites)
            for b in history.production
            if b.purpose == "restoration"
        ]
        self.assertEqual(produced[:2], [(3.3, 3.55, 1), (3.55, 3.8, 1)])
        launched = [
            (round(l.time, 6), l.satellites)
            for l in history.launches
            if l.purpose == "restoration"
        ]
        self.assertEqual(launched, [(3.55, 1), (4.05, 1)])

    def test_restorations_after_the_end(self):
        """Satellites that could not fly before the end of the mission are not
        produced to restore others (as planned replacements are not), but for a
        sustained constellation."""
        failures = FailureModel(life=ExponentialLifetime(1.0))
        policies = [
            RestorationPolicy(procurement_years=0.5),
            RestorationPolicy(orbit_spares=1, ground_spares=1, replenish=True),
        ]
        late = 0
        for policy in policies:
            for seed in range(10):
                schedule = DeploymentSchedule(
                    years=5, production_rate=2, launch_interval=0.2
                )
                histories = [
                    dataclasses.replace(schedule, sustained=sustained)
                    .plan(_walker(1, 2), policy=policy)
                    .simulate(failures, seed)
                    for sustained in (False, True)
                ]
                end = histories[0].end
                self.assertTrue(all(b.end < end for b in histories[0].production))
                late += any(b.end >= end for b in histories[1].production)
                # the missions are the same but for what they produce
                self.assertEqual(histories[0].operating, histories[1].operating)
                self.assertEqual(histories[0].launches, histories[1].launches)
        self.assertGreater(late, 0)

    def test_failures_need_a_seed(self):
        """A simulation of failures without a seed warns that nothing fails."""
        deployment = DeploymentSchedule(years=5).plan(_walker(1, 2))
        failures = FailureModel(life=ExponentialLifetime(1.0))
        with self.assertWarnsRegex(UserWarning, "without a seed"):
            self.assertEqual(deployment.simulate(failures).failures, [])
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            deployment.simulate(FailureModel())
            deployment.simulate(failures, 0)

    def test_restore_from_orbit(self):
        """A spare in orbit takes a failed satellite's place after drifting."""
        policy = RestorationPolicy(detection_years=0.1, drift_years=0.2, orbit_spares=1)
        history = self._simulate(policy)
        first = sorted(history.restorations, key=lambda r: r[3])[0]
        self.assertEqual(first[4], "orbit")
        self.assertAlmostEqual(first[3] - first[2], 0.3)
        # the other satellite, failing at the same time, waits for production
        sources = [r[4] for r in history.restorations]
        self.assertIn("production", sources)
        self.assertGreater(history.metrics()["spares used"], 0)

    def test_restore_from_ground(self):
        """A spare on the ground is launched at the next slot."""
        policy = RestorationPolicy(detection_years=0.1, ground_spares=2)
        history = self._simulate(policy)
        sources = [r[4] for r in history.restorations[:2]]
        self.assertEqual(sources, ["ground", "ground"])
        delays = sorted(round(r[3] - r[2], 6) for r in history.restorations[:2])
        # both known at 3.1, and launched together then
        self.assertEqual(delays, [0.1, 0.1])
        restorations = [l for l in history.launches if l.purpose == "restoration"]
        self.assertEqual(restorations[0].satellites, 2)
        spares = [b for b in history.production if b.purpose == "spare"]
        self.assertEqual(sum(b.satellites for b in spares), 2)

    def test_ground_spare_at_the_next_slot(self):
        """A spare on the ground is launched at the next slot, not on a launch
        booked for the plane later (such as of a spare in orbit replenished)."""
        policy = RestorationPolicy(
            orbit_spares=1, ground_spares=1, replenish=True, procurement_years=3
        )
        deployment = DeploymentSchedule(years=10).plan(self.layout, policy=policy)
        lives = {(0, 0, 0): 1.0, (0, 1, 0): 1.5}  # position 0 fails at 1, 1 at 1.5

        def life(simulation, plane, position, generation, start=0.0):
            del simulation, start
            return lives.get((plane, position, generation), math.inf)

        with mock.patch.object(_Simulation, "_life", life):
            history = deployment.simulate(self.failures, seed=0)
        restored = {r.position: (r.source, r.restored) for r in history.restorations}
        self.assertEqual(restored[0], ("orbit", 1.0 + 0.1 + 0.25))
        # known at 1.6, while the replenished spare is launched at 4.1
        self.assertEqual(restored[1][0], "ground")
        self.assertAlmostEqual(restored[1][1], 1.6)
        launches = [(l.purpose, round(l.time, 6)) for l in history.launches[1:]]
        self.assertEqual(launches, [("restoration", 1.6), ("spare", 4.1)])

    def test_batching(self):
        """Restorations of a plane waiting within a window share a launch."""
        alone = self._simulate(RestorationPolicy(ground_spares=2))
        shared = self._simulate(RestorationPolicy(ground_spares=2, batch_years=0.2))
        count = lambda h: sum(l.purpose == "restoration" for l in h.launches)
        self.assertGreater(count(alone), count(shared))

    def test_launch_failures(self):
        """A failed launch loses its satellites."""
        always = FailureModel(launch=1.0)
        degraded = self._simulate(RestorationPolicy(restore=False), failures=always)
        self.assertEqual(degraded.operating, {})
        self.assertTrue(all(launch.failed for launch in degraded.launches))
        self.assertEqual(degraded.metrics()["availability"], 0)
        restored = self._simulate(RestorationPolicy(), failures=always)
        # restorations are attempted (and fail) until the end of the mission
        self.assertGreater(len(restored.launches), len(degraded.launches))
        self.assertEqual(restored.operating, {})

    def test_planned_replacement(self):
        """A planned replacement restores a degraded satellite."""
        schedule = DeploymentSchedule(years=4, design_life=2, development_years=1)
        degrade = RestorationPolicy(restore=False)
        history = schedule.plan(self.layout, policy=degrade).simulate(
            self.failures, seed=0
        )
        # launched at 1, failed at 2.5, replaced at 3, failed at 4.5
        self.assertEqual(history.operating[0, 0], [(1, 2.5), (3, 4.5)])

    def test_planned_replacement_fails_soon(self):
        """A planned replacement that fails before the failure of the former satellite
        is known is restored once its own is, by one satellite."""
        schedule = DeploymentSchedule(years=4, design_life=2, development_years=1)
        policy = RestorationPolicy(detection_years=0.5, ground_spares=2)
        deployment = schedule.plan(self.layout, policy=policy)
        # launched at 1, failed at 2.9, replaced at 3, failed at 3.2
        lives = {(0, 0, 0): 1.9, (0, 0, 1): 0.2}

        def life(simulation, plane, position, generation, start=0.0):
            del simulation, start
            return lives.get((plane, position, generation), math.inf)

        with mock.patch.object(_Simulation, "_life", life):
            history = deployment.simulate(self.failures, seed=0)
        (restoration,) = history.restorations
        self.assertAlmostEqual(restoration.failed, 3.2)
        self.assertAlmostEqual(restoration.restored, 3.7)
        launches = [l.time for l in history.launches if l.purpose == "restoration"]
        np.testing.assert_allclose(launches, [3.7])

    def test_design_life_does_not_retire(self):
        """A satellite whose planned replacement fails to launch operates past
        its design life, and the replacement is not flown again."""
        schedule = DeploymentSchedule(years=6, design_life=2, development_years=1)
        deployment = schedule.plan(self.layout, policy=RestorationPolicy(restore=False))
        launches_fail = FailureModel(launch=0.5)
        for seed in range(50):
            history = deployment.simulate(launches_fail, seed)
            deployed = [l for l in history.launches if l.purpose == "deployment"]
            replaced = [l for l in history.launches if l.purpose == "replacement"]
            if not deployed[0].failed and replaced[0].failed:
                break
        else:
            self.fail("no history with a failed replacement")
        failed = replaced[0]
        spans = history.operating[failed.plane, failed.first]
        self.assertTrue(any(a < failed.time < b for a, b in spans))
        # only the planned replacements are launched: none is flown again
        self.assertEqual(
            len(replaced), sum(l.purpose == "replacement" for l in deployment.launches)
        )

    def test_common_random_numbers(self):
        """The satellite at the same position fails at the same age."""
        failures = FailureModel(life=ExponentialLifetime(0.3), launch=0.1)
        first = self._simulate(
            RestorationPolicy(restore=False), failures=failures, seed=4
        )
        other = self._simulate(RestorationPolicy(), failures=failures, seed=4)
        self.assertEqual(first.failures[0], other.failures[0])
        different = self._simulate(RestorationPolicy(), failures=failures, seed=5)
        self.assertNotEqual(first.failures, different.failures)

    def test_costs_of_policies(self):
        """Restorations and spares cost more than degrading."""
        model = CostModel(
            SatelliteCost(development=10, first_unit=5),
            launch=LaunchCost(per_launch=3),
            operations=OperationsCost(per_satellite_year=1),
        )
        failures = FailureModel(life=ExponentialLifetime(0.3))
        totals = {}
        for name, policy in (
            ("degrade", RestorationPolicy(restore=False)),
            ("produce", RestorationPolicy()),
            ("orbit", RestorationPolicy(replenish=True, orbit_spares=1)),
        ):
            costs, availability = [], []
            for seed in range(100):
                history = self._simulate(policy, failures=failures, seed=seed)
                costs.append(model.estimate(history).total)
                availability.append(history.metrics()["availability"])
            totals[name] = (np.mean(costs), np.mean(availability))
        self.assertLess(totals["degrade"][0], totals["produce"][0])
        self.assertLess(totals["degrade"][1], totals["produce"][1])
        self.assertLess(totals["produce"][0], totals["orbit"][0])

    def test_policy_validation(self):
        """Policies are validated."""
        for invalid in (
            {"detection_years": -1},
            {"drift_years": -1},
            {"procurement_years": -1},
            {"batch_years": -1},
            {"ground_spares": -1},
            {"orbit_spares": {"a": -1}},
        ):
            with self.assertRaises(ValueError):
                RestorationPolicy(**invalid)
        with self.assertRaisesRegex(ValueError, "ground spares"):
            RestorationPolicy(ground_spares={"a": 2}).ground_spares_of("b")
        self.assertEqual(
            RestorationPolicy(orbit_spares={"a": 2}).orbit_spares_of("a"), 2
        )


class TestPolicySpace(unittest.TestCase):
    """
    Unit tests for policies as decisions of designs.
    """

    def test_fragment(self):
        """Policies are enumerated, without spares that are never used."""
        space = policy_space(orbit_spares=Integer(0, 1), ground_spares=Integer(0, 1))
        flats = [d.flat() for d in space.enumerate()]
        self.assertEqual(len(flats), 5)
        self.assertNotIn(
            {"restore": False, "orbit_spares": 1, "ground_spares": 0}, flats
        )
        loose = policy_space(
            orbit_spares=Integer(0, 1),
            ground_spares=Integer(0, 1),
            require_restoration=False,
        )
        self.assertEqual(len(loose.enumerate()), 8)
        with self.assertRaises(ValueError):
            policy_space(drift=0.1)

    def test_configure(self):
        """Values of a design configure a policy or a schedule."""
        space = DesignSpace(
            policy=policy_space(
                restore=True, ground_spares=Integer(1, 2), drift_years=0.5
            ),
            launch_interval=Integer(0, 1),
        )
        design = space.enumerate()[-1]
        base = RestorationPolicy(procurement_years=0.3)
        policy = configure(base, design.policy)
        self.assertEqual(
            (policy.restore, policy.ground_spares, policy.drift_years), (True, 2, 0.5)
        )
        self.assertEqual(policy.procurement_years, 0.3)
        schedule = configure(DeploymentSchedule(years=5), design.values, years=6)
        self.assertEqual((schedule.launch_interval, schedule.years), (1, 6))
        with self.assertRaises(ValueError):
            configure(base, design.policy, unknown=1)
        with self.assertRaises(TypeError):
            configure(RestorationPolicy, design.policy)

    def test_trade_of_policies(self):
        """Policies trade cost against availability on a front."""
        schedule = DeploymentSchedule(
            years=5, development_years=1, production_rate=4, launch_capacity=3
        )
        failures = FailureModel(life=ExponentialLifetime(0.3), launch=0.05)
        model = CostModel(
            SatelliteCost(development=10, first_unit=5),
            launch=LaunchCost(per_launch=3),
            operations=OperationsCost(per_satellite_year=1),
        )
        space = DesignSpace(
            layout=walker_space(
                inclination=55.0, planes=Integer(1, 2), per_plane=2, relative_spacing=0
            ),
            policy=policy_space(
                orbit_spares=Integer(0, 1), ground_spares=Integer(0, 1)
            ),
            failure_seed=Uncertain.seed(),
        )

        def evaluate(d):
            policy = configure(RestorationPolicy(), d.policy)
            deployment = schedule.plan(d.layout, policy=policy)
            history = deployment.simulate(failures, d.failure_seed)
            return {
                "cost": model.estimate(history).total,
                "availability": history.metrics()["availability"],
            }

        designs = space.enumerate()
        self.assertEqual(len(designs), 2 * 5)
        results = Study(space, lambda d: d, evaluate, replicates=30).run(designs)
        summary = summarize(results, statistics=["cost", "availability"])
        front = summary[pareto_front(summary, {"cost": "min", "availability": "max"})]
        columns = [
            "layout.planes",
            "policy.restore",
            "policy.orbit_spares",
            "policy.ground_spares",
        ]
        members = set(front[columns].itertuples(index=False, name=None))
        # degrading on one plane is the cheapest design (the fewest satellites,
        # none replaced), so it is on the front
        self.assertIn((1, False, 0, 0), members)
        self.assertEqual(
            summary.loc[summary.cost.idxmin(), columns].tolist(), [1, False, 0, 0]
        )
        # a second plane doubles the cost for the same expected availability
        # (a share of the satellites' possible years), so it is dominated
        self.assertEqual({d[0] for d in members}, {1})
        # restoring without spares is dominated by restoring from an orbit
        # spare, which rides the deployment launch (3 seats for 2 satellites):
        # it saves the launch of a produced replacement and restores sooner
        self.assertNotIn((1, True, 0, 0), members)
        # the most available design restores with a ground spare (without
        # waiting for production), far more available than degrading
        most = front.loc[front.availability.idxmax()]
        self.assertEqual(
            (most["policy.restore"], most["policy.ground_spares"]), (True, 1)
        )
        least = front.loc[front.availability.idxmin()]
        self.assertFalse(least["policy.restore"])
        self.assertGreater(most.availability - least.availability, 0.25)


class TestManyMissions(unittest.TestCase):
    """
    Unit tests for many histories of missions in a replicate, and their
    evaluation with a cache.
    """

    def setUp(self):
        from datetime import (
            datetime,
            timezone,
        )  # pylint: disable=import-outside-toplevel

        from tatc.schemas import Instrument  # pylint: disable=import-outside-toplevel

        self.schedule = DeploymentSchedule(
            years=5, development_years=1, production_rate=4, launch_capacity=3
        )
        self.layout = _walker(2, 2)
        self.satellites = build_constellation(
            self.layout,
            Instrument(name="imager", field_of_regard=60),
            epoch=datetime(2026, 1, 1, tzinfo=timezone.utc),
            altitude=700e3,
        )
        names = [s.name for s in self.satellites]
        self.observations = pd.DataFrame({"satellite": names * 5, "target": range(20)})
        self.failures = FailureModel(life=ExponentialLifetime(0.3), launch=0.05)
        self.calls = []

    def _metric(self, observations):
        self.calls.append(len(observations))
        return {"share": 25.0 * observations["satellite"].nunique()}

    def test_simulate_many(self):
        """Histories of a replicate differ, and are the same in every design."""
        deployment = self.schedule.plan(self.layout)
        histories = deployment.simulate_many(
            self.failures, 7, histories=10, sampling="random"
        )
        self.assertEqual(len(histories), 10)
        self.assertGreater(len({tuple(h.failures) for h in histories}), 1)
        again = deployment.simulate(self.failures, (7, 3))
        self.assertEqual(again.failures, histories[3].failures)
        degrading = self.schedule.plan(self.layout, policy=DEGRADE)
        degraded = degrading.simulate_many(
            self.failures, 7, histories=10, sampling="random"
        )
        self.assertEqual(degraded[3].failures[0], histories[3].failures[0])
        # without a seed, the one history without failures
        (unseeded,) = deployment.simulate_many(self.failures, None)
        self.assertEqual(unseeded.failures, [])
        with self.assertRaisesRegex(ValueError, "seed"):
            deployment.simulate_many(self.failures, None, histories=10)
        self.assertIs(deployment.planned(), deployment.planned())
        with self.assertRaises(ValueError):
            deployment.simulate_many(self.failures, 7, histories=0)
        # without a model of failures, as simulate, nothing fails
        unfailing = deployment.simulate_many(seed=7, histories=3)
        self.assertEqual([h.failures for h in unfailing], [[], [], []])
        # pylint: disable-next=protected-access
        self.assertEqual(deployment._expected_metrics(histories=3)["availability"], 1)

    def test_phase_cache(self):
        """A cache evaluates each set of satellites once, as without it."""
        deployment = self.schedule.plan(self.layout)
        histories = deployment.simulate_many(self.failures, 7, histories=20)
        cache = PhaseCache(self._metric)
        capability = Capability(self.satellites, self.observations, cache, context="r0")
        for history in histories:
            phases = history.phases(self.satellites)
            cached = capability.evaluate(phases)
            direct = evaluate_phases(phases, self.observations, self._metric)
            pd.testing.assert_frame_equal(cached, direct)
        self.assertGreater(cache.hits, cache.misses)
        # satellites of the same content (other names) share results
        renamed = [
            s.model_copy(update={"name": f"other {k}"})
            for k, s in enumerate(self.satellites)
        ]
        observations = self.observations.replace(
            {s.name: r.name for s, r in zip(self.satellites, renamed)}
        )
        misses = cache.misses
        Capability(renamed, observations, cache, context="r0").evaluate(
            histories[0].phases(renamed)
        )
        self.assertEqual(cache.misses, misses)
        # other observations (another context) are evaluated again
        Capability(self.satellites, self.observations, cache, context="r1").evaluate(
            histories[0].phases(self.satellites)
        )
        self.assertGreater(cache.misses, misses)
        cache.clear()
        self.assertEqual((cache.hits, cache.misses), (0, 0))

    def test_phase_cache_of_identical_satellites(self):
        """Satellites of the same content each count in the sets of a cache."""
        one = self.satellites[0]
        twin = one.model_copy(update={"name": "twin"})
        observations = pd.DataFrame(
            {"satellite": [one.name] * 3 + ["twin"] * 3, "target": [0, 1, 2] * 2}
        )

        def count(subset):
            return {"observations": float(len(subset))}

        for sets in (
            [[one.name], [one.name, "twin"]],
            [[one.name, "twin"], [one.name]],
        ):
            capability = Capability([one, twin], observations, PhaseCache(count))
            self.assertEqual(
                [capability(names)["observations"] for names in sets],
                [3.0 * len(names) for names in sets],
            )

    def test_evaluate_and_summarize(self):
        """Histories are evaluated, priced, and summarized as one record."""
        deployment = self.schedule.plan(self.layout)
        histories = deployment.simulate_many(self.failures, 7, histories=30)
        model = CostModel(
            SatelliteCost(development=10, first_unit=5), launch=LaunchCost(per_launch=3)
        )
        capability = Capability(
            self.satellites, self.observations, PhaseCache(self._metric), context="r0"
        )
        missions = evaluate_histories(histories, capability, cost_model=model)
        self.assertEqual(len(missions), 30)
        for column in (
            "share mission",
            "availability",
            "failures",
            "cost",
            "cost present",
        ):
            self.assertIn(column, missions.columns)
        summary = summarize_histories(
            missions,
            statistics=[
                Quantile("share mission", 0.1),
                Quantile("share mission", 0.5),
                Quantile("cost", 0.7),
                Probability("share mission", ">=", 60),
            ],
        )
        self.assertAlmostEqual(
            summary["share mission"], missions["share mission"].mean()
        )
        self.assertAlmostEqual(
            summary["share mission histories p10"],
            missions["share mission"].quantile(0.1),
        )
        self.assertIn("share mission histories p50", summary)
        self.assertIn("cost histories p70", summary)
        self.assertAlmostEqual(
            summary["P(share mission >= 60) histories"],
            (missions["share mission"] >= 60).mean(),
        )
        # without a cache, the same evaluations
        direct = evaluate_histories(
            histories, Capability(self.satellites, self.observations, self._metric)
        )
        np.testing.assert_allclose(direct["share mission"], missions["share mission"])


class TestVarianceReduction(unittest.TestCase):
    """
    Unit tests for stratified histories and control variates.
    """

    def setUp(self):
        self.schedule = DeploymentSchedule(years=5, development_years=1)
        self.layout = _walker(2, 2)
        self.failures = FailureModel(life=ExponentialLifetime(0.3))

    def test_lifetimes_from_uniform(self):
        """Lives drawn from uniform numbers follow their distributions."""
        uniform = np.array([0.05, 0.5, 0.95])
        for life in (
            ExponentialLifetime(0.2),
            WeibullLifetime(0.5, 30),
            WeibullLifetime(4, 7),
            PiecewiseLifetime([0, 1, 4], [0.3, 0.05, 0.2]),
        ):
            lives = np.array([life.from_uniform([u]) for u in uniform])
            np.testing.assert_allclose(1 - life.survival(lives), uniform)
        parts = (
            WeibullLifetime(0.5, 30),
            ExponentialLifetime(0.05),
            WeibullLifetime(5, 7),
        )
        bathtub = BathtubLifetime(*parts)
        self.assertEqual(bathtub.dimensions, 3)
        self.assertEqual(
            bathtub.from_uniform([0.1, 0.2, 0.3]),
            min(part.from_uniform([u]) for part, u in zip(parts, (0.1, 0.2, 0.3))),
        )
        self.assertEqual(ExponentialLifetime(0).from_uniform([0.5]), math.inf)

    def test_strata(self):
        """Each draw of the histories of a replicate takes each stratum once."""
        from tatc.tradespace.missions.simulation import (
            _Sampler,
        )  # pylint: disable=import-outside-toplevel

        count = 16
        draws = np.array([_Sampler(3, k, count)((0, 1, 2, 0), 2) for k in range(count)])
        for dimension in range(2):
            strata = np.sort(np.floor(draws[:, dimension] * count).astype(int))
            np.testing.assert_array_equal(strata, np.arange(count))
        self.assertFalse(np.array_equal(draws[:, 0], draws[:, 1]))

    def test_stratified_histories(self):
        """Stratified histories estimate means more precisely, without bias."""
        deployment = self.schedule.plan(self.layout)
        degrading = self.schedule.plan(self.layout, policy=DEGRADE)
        estimates = {}
        for sampling in ("random", "stratified"):
            estimates[sampling] = np.array(
                [
                    np.mean(
                        [
                            h.metrics()["availability"]
                            for h in degrading.simulate_many(
                                self.failures, seed, histories=20, sampling=sampling
                            )
                        ]
                    )
                    for seed in range(40)
                ]
            )
        self.assertLess(estimates["stratified"].var(), 0.5 * estimates["random"].var())
        self.assertAlmostEqual(
            estimates["stratified"].mean(), estimates["random"].mean(), delta=0.02
        )
        # common random numbers: the same failures of a slot under other policies
        first = degrading.simulate_many(self.failures, 1, histories=8)
        other = deployment.simulate_many(self.failures, 1, histories=8)
        self.assertEqual(first[3].failures[0], other[3].failures[0])
        with self.assertRaises(ValueError):
            deployment.simulate_many(
                self.failures, 1, histories=8, sampling="antithetic"
            )

    def test_control_variates(self):
        """Control variates correct means by the deviations of the controls."""
        rng = np.random.default_rng(0)
        estimates = {"plain": [], "controlled": []}
        for _ in range(200):
            x = rng.normal(0.8, 0.1, 20)
            y = 3 * x + rng.normal(0, 0.05, 20)
            missions = pd.DataFrame(
                {"availability": x, "share": y, "failures": rng.poisson(2, 20)}
            )
            plain = summarize_histories(missions)
            controlled = summarize_histories(missions, controls={"availability": 0.8})
            self.assertEqual(controlled["availability"], 0.8)
            self.assertAlmostEqual(plain["failures"], missions.failures.mean(), delta=1)
            estimates["plain"].append(plain["share"])
            estimates["controlled"].append(controlled["share"])
        plain, controlled = (np.array(v) for v in estimates.values())
        # the true mean is 3 * 0.8 = 2.4; the controls remove most of the variance
        self.assertAlmostEqual(controlled.mean(), 2.4, delta=0.01)
        self.assertLess(controlled.var(), 0.1 * plain.var())
        # histories without a value are left out of the regression
        missions = pd.DataFrame(
            {"availability": [0.7, 0.8, 0.9, 1.0], "years": [np.nan, 1.0, 2.0, 3.0]}
        )
        summary = summarize_histories(missions, controls={"availability": 0.85})
        self.assertTrue(np.isfinite(summary["years"]))
        with self.assertRaises(ValueError):
            summarize_histories(missions, controls={"cost": 1.0})
        # a time that a history never meets keeps its infinite mean
        availability = rng.uniform(0.6, 1.0, 20)
        time = 3 + 2 * (1 - availability) + rng.normal(0, 0.05, 20)
        time[availability < 0.65] = math.inf
        missions = pd.DataFrame({"availability": availability, "share time": time})
        controlled = summarize_histories(missions, controls={"availability": 0.8})
        self.assertEqual(controlled["share time"], math.inf)

    def test_statistics_with_infinite_values(self):
        """Statistics over histories of equal weights are those over
        replicates, also of infinite values; weighted spreads of infinite
        values are missing."""
        times = [float(t) for t in range(1, 21)]
        statistics = [Quantile("time", 0.1), Quantile("time", 0.5)]
        finite = summarize_histories(
            pd.DataFrame({"time": times[:-1] + [1e9]}), statistics=statistics
        )
        never = summarize_histories(
            pd.DataFrame({"time": times[:-1] + [math.inf]}), statistics=statistics
        )
        # a history that never meets it (the latest) moves no lower quantile
        self.assertAlmostEqual(never["time histories p10"], 2.9)
        for name in ("time histories p10", "time histories p50"):
            self.assertAlmostEqual(never[name], finite[name])
        spread = [StandardDeviation("time")]
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            plain = summarize_histories(
                pd.DataFrame({"time": [1.0, 2.0, math.inf]}), statistics=spread
            )
            weighted = summarize_histories(
                pd.DataFrame({"time": [1.0, 2.0, math.inf], "weight": [0.5, 1.0, 1.5]}),
                statistics=spread,
            )
        self.assertTrue(math.isnan(plain["time histories std"]))
        self.assertTrue(math.isnan(weighted["time histories std"]))
        self.assertEqual(weighted["time"], math.inf)


def _costs(replicate_seconds, history_seconds):
    """The histories of a pilot of 20 and the costs of an allocation."""
    return {
        "histories": 20,
        "replicate_seconds": replicate_seconds,
        "history_seconds": history_seconds,
    }


class TestAllocateHistories(unittest.TestCase):
    """
    Unit tests for dividing evaluations between replicates and histories.
    """

    def _pilot(self, between, within, replicates=200, histories=20, seed=0):
        rng = np.random.default_rng(seed)
        rows = []
        for _ in range(replicates):
            expected = rng.normal(50, between)
            missions = pd.DataFrame({"share": rng.normal(expected, within, histories)})
            rows.append(
                summarize_histories(missions, statistics=[StandardDeviation("share")])
            )
        return pd.DataFrame(rows)

    def test_recommendation(self):
        """Histories balance the variances and costs of the two levels."""
        records = self._pilot(between=2, within=6)
        self.assertIn("share histories std", records.columns)
        result = allocate_histories(
            records,
            "share",
            histories=20,
            replicate_seconds=100,
            history_seconds=1,
            standard_error=0.5,
        )
        # sqrt(100 * 36 / (1 * 4)) = 30
        self.assertAlmostEqual(result["histories"], 30, delta=6)
        self.assertAlmostEqual(result["between"], 2, delta=0.4)
        self.assertAlmostEqual(result["within"], 6, delta=0.3)
        variance = result["between"] ** 2 + result["within"] ** 2 / result["histories"]
        self.assertEqual(result["replicates"], math.ceil(variance / 0.25))
        self.assertAlmostEqual(
            result["seconds"], result["replicates"] * result["replicate seconds"]
        )
        # costlier histories call for fewer of them
        fewer = allocate_histories(records, "share", **_costs(100, 10))
        self.assertLess(fewer["histories"], result["histories"])

    def test_limits(self):
        """Without variance between replicates, the most histories."""
        records = self._pilot(between=0, within=6, replicates=50)
        result = allocate_histories(
            records, "share", **_costs(100, 1), max_histories=500
        )
        self.assertLessEqual(result["histories"], 500)
        self.assertGreater(result["histories"], 100)
        # a standard error that two replicates achieve: the fewest histories
        enough = allocate_histories(
            records, "share", **_costs(100, 1), standard_error=0.5
        )
        self.assertEqual(enough["replicates"], 2)
        self.assertLess(enough["histories"], 100)
        self.assertLessEqual(
            enough["between"] ** 2 + enough["within"] ** 2 / enough["histories"],
            2 * 0.5**2 + 1e-9,
        )
        # means that vary less than independent histories can (stratified)
        steady = records.assign(share=50.0)
        with self.assertWarns(UserWarning):
            allocate_histories(steady, "share", **_costs(100, 1))
        with self.assertRaises(ValueError):
            allocate_histories(records.iloc[:1], "share", **_costs(100, 1))
        with self.assertRaises(ValueError):
            allocate_histories(records, "share", **_costs(0, 1))


class TestExpectedMissions(unittest.TestCase):
    """
    Unit tests for exact expectations of missions without restoration.
    """

    def setUp(self):
        from datetime import (
            datetime,
            timezone,
        )  # pylint: disable=import-outside-toplevel

        from tatc.schemas import Instrument  # pylint: disable=import-outside-toplevel

        self.layout = _walker(2, 2)
        self.satellites = build_constellation(
            self.layout,
            Instrument(name="imager", field_of_regard=60),
            epoch=datetime(2026, 1, 1, tzinfo=timezone.utc),
            altitude=700e3,
        )
        names = [s.name for s in self.satellites]
        self.observations = pd.DataFrame({"satellite": names * 3, "target": range(12)})

    @staticmethod
    def _metric(observations):
        # a nonlinear metric of the operating satellites (the first counts double)
        names = set(observations["satellite"]) if len(observations) else set()
        score = len(names) + ("satellite 1" in names)
        return {"score": float(score**2)}

    def _compare(self, schedule, failures):
        deployment = schedule.plan(self.layout, policy=DEGRADE)
        capability = Capability(
            self.satellites, self.observations, PhaseCache(self._metric)
        )
        exact = exact_expectations(deployment, failures, capability)
        histories = deployment.simulate_many(failures, 3, histories=2000)
        missions = evaluate_histories(histories, capability)
        for name in ("score mission", "availability"):
            error = missions[name].std() / np.sqrt(len(missions))
            self.assertAlmostEqual(exact[name], missions[name].mean(), delta=3 * error)
        self.assertGreaterEqual(exact["coverage"], 0.999)
        return exact

    def test_matches_simulation(self):
        """Expectations are the means of many simulated histories."""
        failures = FailureModel(life=ExponentialLifetime(0.2), launch=0.1)
        self._compare(
            DeploymentSchedule(years=5, development_years=1, production_rate=2),
            failures,
        )

    def test_matches_simulation_of_replacements(self):
        """So are those of planned replacements, which a failed launch leaves
        to the old satellites."""
        failures = FailureModel(life=ExponentialLifetime(0.2), launch=0.1)
        self._compare(
            DeploymentSchedule(years=6, design_life=2, development_years=1), failures
        )

    def test_matches_simulation_of_changing_rates(self):
        """So are those of satellites that fail at rates that change with age."""
        bathtub = FailureModel(
            life=BathtubLifetime(
                WeibullLifetime(0.5, 40),
                ExponentialLifetime(0.05),
                WeibullLifetime(4, 5),
            ),
            launch=0.05,
        )
        self._compare(DeploymentSchedule(years=5, launch_interval=0.5), bathtub)

    def test_without_failures(self):
        """Without failures, the expectation is the mission's."""
        deployment = DeploymentSchedule(
            years=4, development_years=1, production_rate=2
        ).plan(self.layout, policy=DEGRADE)
        capability = Capability(self.satellites, self.observations, self._metric)
        exact = exact_expectations(deployment, FailureModel(), capability)
        phases = deployment.phases(self.satellites)
        planned = summarize_phases(
            evaluate_phases(phases, self.observations, self._metric)
        )
        self.assertAlmostEqual(
            exact["score mission"], planned["score mission"], places=6
        )
        self.assertEqual(exact["availability"], 1.0)
        # every launch fails: nothing operates
        lost = exact_expectations(deployment, FailureModel(launch=1.0), capability)
        self.assertEqual(lost["availability"], 0.0)
        self.assertEqual(lost["score mission"], 0.0)

    def test_sets_known_before_enumerating(self):
        """The sets that exact expectations enumerate are counted before they
        are, so that a constellation of too many fails at once (and the
        failures of a study fall back to histories, see Failures)."""
        schedule = DeploymentSchedule(years=4, launch_interval=0.5)
        deployment = schedule.plan(self.layout, policy=DEGRADE)
        failures = FailureModel(life=ExponentialLifetime(0.3), launch=0.05)
        capability = Capability(self.satellites, self.observations, self._metric)
        exact = exact_expectations(deployment, failures, capability, max_sets=2**4)
        self.assertGreaterEqual(exact["coverage"], 0.999)
        # reliable satellites: the sets of at most two missing cover the mission
        reliable = FailureModel(life=ExponentialLifetime(0.001))
        exact_expectations(deployment, reliable, capability, max_sets=11)
        with self.assertRaisesRegex(ExactExpectationsError, "too many sets"):
            exact_expectations(deployment, failures, capability, max_sets=11)
        # 20 satellites (of 4 planes of 5) of a few years: too many, at once
        large = DeploymentSchedule(years=5).plan(_walker(4, 5), policy=DEGRADE)
        failures = FailureModel(life=ExponentialLifetime(0.3))
        names = _names(20)
        enumerate_sets = mock.Mock(wraps=expectations_module._get_sets)
        with mock.patch.object(expectations_module, "_get_sets", enumerate_sets):
            with self.assertRaisesRegex(ExactExpectationsError, "too many sets"):
                exact_expectations(
                    large,
                    failures,
                    Capability(names, pd.DataFrame({"satellite": names}), len),
                )
        enumerate_sets.assert_not_called()

    def test_limits(self):
        """Sets are enumerated within limits, of missions without restoration
        that are not staged."""
        schedule = DeploymentSchedule(years=4)
        deployment = schedule.plan(self.layout, policy=DEGRADE)
        failures = FailureModel(life=ExponentialLifetime(0.5))
        capability = Capability(self.satellites, self.observations, self._metric)
        with self.assertRaises(ExactExpectationsError):
            exact_expectations(deployment, failures, capability, max_sets=3)
        with self.assertRaises(ValueError) as caught:
            exact_expectations(
                deployment,
                failures,
                Capability(self.satellites[:3], self.observations, self._metric),
            )
        self.assertNotIsInstance(caught.exception, ExactExpectationsError)
        # the policy of the deployment restores failures, or it is staged
        with self.assertRaisesRegex(ExactExpectationsError, "restore"):
            exact_expectations(schedule.plan(self.layout), failures, capability)
        staged = schedule.plan(self.layout, policy=DEGRADE, stages=[Stage(1, 1.0)])
        with self.assertRaisesRegex(ExactExpectationsError, "staged"):
            exact_expectations(staged, failures, capability)


class TestImportanceSampling(unittest.TestCase):
    """
    Unit tests for histories of stressed failures and their weights.
    """

    def test_stressed_lives(self):
        """Stressed lives are weighted to their distribution, up to a horizon."""
        rng = np.random.default_rng(0)
        for life in (
            ExponentialLifetime(0.1),
            WeibullLifetime(2, 8),
            BathtubLifetime(WeibullLifetime(0.5, 40), ExponentialLifetime(0.05)),
        ):
            draws = [
                life.stressed(rng.random(life.dimensions), 4.0, 5.0)
                for _ in range(20000)
            ]
            lives = np.array([d[0] for d in draws])
            weights = np.exp([d[1] for d in draws])
            self.assertAlmostEqual(weights.mean(), 1.0, delta=0.03)
            # the weighted share that survives the horizon is this distribution's
            survived = np.sum(weights * (lives > 5)) / weights.sum()
            self.assertAlmostEqual(
                survived, float(life.survival(np.array([5.0]))[0]), delta=0.02
            )
            # the stressed lives fail more often
            self.assertGreater(
                (lives <= 5).mean(), 1 - life.survival(np.array([5.0]))[0]
            )

    def test_relieved_lives(self):
        """A stress less than 1 (of less failures) draws a finite life of any
        uniform number."""
        life = ExponentialLifetime(0.1)
        for uniform in (0.0, 0.5, 0.99, 1 - 2.0**-53):
            value, log_ratio = life.stressed([uniform], 0.1, 5.0)
            self.assertTrue(math.isfinite(value) and math.isfinite(log_ratio))
        # the ratio of a life beyond the horizon is that of the survivals to it
        value, log_ratio = life.stressed([0.5], 0.1, 5.0)
        self.assertGreater(value, 5)
        self.assertAlmostEqual(log_ratio, (0.1 - 1) * 0.1 * 5)

    def test_bounded_lives(self):
        """A stressed life beyond a bounded support has no weight."""
        life = _Fixed(2.0)
        self.assertEqual(life.stressed([0.5], 4.0, 5.0), (2.0, -math.inf))
        self.assertEqual(life.stressed([0.5], 0.5, 5.0), (2.0, -math.inf))
        # (a life that outlasts the horizon has the ratio of the survivals)
        self.assertEqual(life.stressed([0.5], 4.0, 1.0), (2.0, 0.0))

    def test_histories_of_no_weight(self):
        """Histories of no weight count in no statistic."""
        rows = pd.DataFrame({"time": [1.0, 3.0, math.inf], "weight": [1.0, 3.0, 0.0]})
        summary = summarize_histories(
            rows, statistics=[Quantile("time", 0.0), StandardDeviation("time")]
        )
        self.assertEqual(summary["time"], 2.5)
        self.assertEqual(summary["time histories p0"], 1.0)
        self.assertAlmostEqual(summary["time histories std"], math.sqrt(1.5))

    def test_rare_losses(self):
        """Stress estimates the probability of a rare loss with less variance."""
        deployment = DeploymentSchedule(years=5).plan(_walker(1, 3), policy=DEGRADE)
        failures = FailureModel(life=ExponentialLifetime(0.01))
        p = 1 - math.exp(-0.05)
        exact = 3 * p**2 * (1 - p) + p**3
        estimates = {}
        for stress in (1.0, 8.0):
            values = []
            for seed in range(25):
                histories = deployment.simulate_many(
                    failures, seed, histories=200, stress=stress
                )
                rows = pd.DataFrame(
                    [{**h.metrics(), "weight": h.weight} for h in histories]
                )
                summary = summarize_histories(
                    rows, statistics=[Probability("failures", ">=", 2)]
                )
                values.append(summary["P(failures >= 2) histories"])
                if stress > 1:
                    self.assertGreater(summary["effective histories"], 30)
            estimates[stress] = np.array(values)
        self.assertAlmostEqual(estimates[8.0].mean(), exact, delta=0.001)
        self.assertLess(estimates[8.0].var(), estimates[1.0].var() / 5)
        # without stress, histories are not weighted
        plain = deployment.simulate_many(failures, 1, histories=5)
        self.assertTrue(all(h.weight == 1.0 for h in plain))
        with self.assertRaises(ValueError):
            deployment.simulate_many(failures, 1, histories=5, stress=0)

    def test_stressed_launches(self):
        """Stressed launches are weighted to their probability of failure."""
        deployment = DeploymentSchedule(years=2).plan(_walker(1, 2), policy=DEGRADE)
        failures = FailureModel(launch=0.02)
        histories = deployment.simulate_many(failures, 4, histories=3000, stress=10.0)
        weights = np.array([h.weight for h in histories])
        lost = np.array([h.launches[0].failed for h in histories])
        self.assertGreater(lost.mean(), 0.1)  # stressed: failures are common
        self.assertAlmostEqual(
            np.sum(weights * lost) / weights.sum(), 0.02, delta=0.005
        )

    def test_times_and_columns(self):
        """Times that a history never meets are infinite in the summaries,
        missing values are left out, and statistics need columns of the
        histories, of the kinds that summarize histories."""
        histories = pd.DataFrame({"accurate time": [2.0, 3.0, math.inf, np.nan]})
        summary = summarize_histories(
            histories,
            statistics=[
                Quantile("accurate time", 0.3),
                Quantile("accurate time", 0.9),
                Probability("accurate time", "<=", 3),
            ],
        )
        self.assertEqual(summary["accurate time"], math.inf)
        # linear between the known values, as over replicates
        self.assertAlmostEqual(summary["accurate time histories p30"], 2.6)
        self.assertEqual(summary["accurate time histories p90"], math.inf)
        self.assertEqual(summary["P(accurate time <= 3) histories"], 2 / 3)
        with self.assertRaisesRegex(ValueError, "other"):
            summarize_histories(histories, statistics=[Quantile("other", 0.5)])
        with self.assertRaisesRegex(ValueError, "other"):
            summarize_histories(histories, statistics=[Probability("other", ">", 1)])
        with self.assertRaises(TypeError):
            summarize_histories(histories, statistics=[Mean("accurate time")])

    def test_weighted_summaries(self):
        """Weighted histories give weighted statistics."""
        missions = pd.DataFrame(
            {"value": [1.0, 2.0, 3.0, 4.0], "weight": [4.0, 1.0, 1.0, 2.0]}
        )
        summary = summarize_histories(
            missions,
            statistics=[
                Quantile("value", 0.5),
                Probability("value", ">=", 3),
                StandardDeviation("value"),
            ],
        )
        self.assertAlmostEqual(summary["value"], (4 + 2 + 3 + 8) / 8)
        self.assertEqual(summary["value histories p50"], 1.0)  # half the weight is at 1
        self.assertAlmostEqual(summary["P(value >= 3) histories"], 3 / 8)
        self.assertAlmostEqual(summary["effective histories"], 64 / 22)
        self.assertNotIn("weight", summary)
        self.assertGreater(summary["value histories std"], 0)
