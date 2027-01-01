"""
Unit tests for the failures of the instruments of satellites in missions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import dataclasses
import math
import unittest
import unittest.mock
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.tradespace import (
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    Failures,
    Fixed,
    MissionPlan,
    RestorationPolicy,
    SparesPolicy,
    Stage,
    Uncertain,
    walker_space,
)
from tatc.tradespace.missions.cashflows import _periods
from tatc.tradespace.missions.expectations import (
    ExactExpectationsError,
    exact_expectations,
)
from tatc.tradespace.missions.mission import (
    Capability,
    MissionWindows,
    PhaseCache,
    evaluate_phases,
)
from tatc.tradespace.missions.simulation._draws import Draws

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
DEGRADE = RestorationPolicy(restore=False)
REPLACE = RestorationPolicy(
    detection_years=0.1, procurement_years=0.4, critical_instruments=["A"]
)
LIFE = ExponentialLifetime(0.1)
MODEL = FailureModel(LIFE, instruments={"A": LIFE, "B": LIFE})


def _satellites(planes=1, per_plane=1, names="AB"):
    return [
        Satellite(
            name=f"{plane}-{k}",
            orbit=CircularOrbit(mean_altitude=600e3, inclination=60, epoch=START),
            instruments=[Instrument(name=name) for name in names],
        )
        for plane in range(planes)
        for k in range(per_plane)
    ]


def _layout(planes=1, per_plane=1):
    space = DesignSpace(
        layout=walker_space(inclination=60, planes=planes, per_plane=per_plane)
    )
    return space.enumerate()[0].layout


def _observations(satellites):
    return pd.DataFrame(
        [
            {"satellite": satellite.name, "instrument": instrument.name}
            for satellite in satellites
            for instrument in satellite.instruments
        ],
        columns=["satellite", "instrument"],
    )


def _count(observations):
    """The observations of each instrument."""
    return {
        name: float(np.sum(observations["instrument"] == name)) for name in ("A", "B")
    }


def _capability(satellites, **options):
    return Capability(satellites, _observations(satellites), _count, **options)


def _plan(planes=1, per_plane=1, *, years=10, schedule=None, **options):
    options.setdefault("policy", DEGRADE)
    options.setdefault("capability", _capability(_satellites(planes, per_plane)))
    schedule = schedule or DeploymentSchedule(years=years)
    return schedule.plan(_layout(planes, per_plane), **options)


def _simulate(deployment, lives, model=MODEL):
    """Simulates satellites (`""`) and instruments that fail at given ages, by name,
    plane, position, and generation."""

    def life(_, __, key, ___):
        name = "" if key[0] == 0 else list(model.instruments)[key[4]]
        return lives.get((name, *key[1:4]), math.inf)

    with unittest.mock.patch.object(Draws, "life", life):
        return deployment.simulate(model, 0)


class TestInstrumentFailures(unittest.TestCase):
    """Test cases for satellites that operate without instruments that failed."""

    def test_lost(self):
        """A satellite operates without an instrument, until it has lost them all."""
        deployment = _plan()
        history = _simulate(deployment, {("A", 0, 0, 0): 2, ("B", 0, 0, 0): 5})
        self.assertEqual(history.operating, {(0, 0): [(0.0, 5.0)]})
        self.assertEqual([f.cause for f in history.failures], ["instruments"])
        self.assertEqual(history.impaired(1), {})
        self.assertEqual(history.impaired(3), {(0, 0): ("A",)})
        phases = history.phases(deployment.capability.satellites)
        self.assertEqual([phase.lost for phase in phases], [{}, {"0-0": ("A",)}, {}])
        rows = deployment.capability.evaluate(phases)
        self.assertEqual(list(rows["A"]), [1, 0, 0])
        self.assertEqual(list(rows["B"]), [1, 1, 0])
        metrics = history.metrics()
        self.assertEqual(metrics["instrument failures"], 2)
        self.assertAlmostEqual(metrics["availability"], 0.5)
        self.assertAlmostEqual(metrics["availability A"], 0.2)
        self.assertAlmostEqual(metrics["availability B"], 0.5)

    def test_satellite_fails(self):
        """The instruments of a satellite that failed do not fail."""
        lives = {("", 0, 0, 0): 3, ("A", 0, 0, 0): 2, ("B", 0, 0, 0): 5}
        history = _simulate(_plan(), lives)
        self.assertEqual([f.cause for f in history.failures], ["life"])
        self.assertEqual(history.instrument_failures, 1)
        self.assertEqual(history.impairments[0][:2], (2.0, 3.0))

    def test_instruments_that_do_not_fail(self):
        """A satellite operates while one of its instruments does."""
        satellites = _satellites(names="ABC")
        deployment = _plan(capability=_capability(satellites))
        lives = {("A", 0, 0, 0): 2, ("B", 0, 0, 0): 5}
        for model in (
            MODEL,
            FailureModel(instruments={**MODEL.instruments, "C": None}),
        ):
            with self.subTest(model=model):
                history = _simulate(deployment, lives, model)
                self.assertFalse(history.failures)
                self.assertEqual(history.impaired(6), {(0, 0): ("A", "B")})
                self.assertNotIn("availability C", history.metrics())

    def test_exact(self):
        """The availabilities are those of independent lives of constant rates."""
        satellite, a, b = 0.1, 0.2, 0.3
        model = FailureModel(
            ExponentialLifetime(satellite),
            instruments={"A": ExponentialLifetime(a), "B": ExponentialLifetime(b)},
        )

        def mean(rate, years=10):
            """The share of the years in which a life of a rate has not ended."""
            return (1 - math.exp(-rate * years)) / rate / years

        # the satellite operates with either
        expected = {
            "availability": mean(satellite + a)
            + mean(satellite + b)
            - mean(satellite + a + b),
            "availability A": mean(satellite + a),
            "availability B": mean(satellite + b),
        }
        deployment = _plan(per_plane=2)
        for stress in (1.0, 1.5):
            histories = deployment.simulate_many(
                model, 1, histories=3000, stress=stress
            )
            weights = [history.weight for history in histories]
            self.assertAlmostEqual(np.mean(weights), 1, delta=0.05)
            for name, value in expected.items():
                with self.subTest(stress=stress, name=name):
                    values = [history.metrics()[name] for history in histories]
                    found = np.average(values, weights=weights)
                    self.assertAlmostEqual(found, value, delta=0.012 * stress)

    def test_common_numbers(self):
        """The instruments of a model do not change the failures of satellites."""
        deployment = _plan(per_plane=3, policy=dataclasses.replace(REPLACE))
        model = FailureModel(ExponentialLifetime(0.3))
        satellites = [f for f in deployment.simulate(model, 3).failures if f.time < 2]
        late = {"A": ExponentialLifetime(1e-9), "B": None}
        with_instruments = dataclasses.replace(model, instruments=late)
        found = deployment.simulate(with_instruments, 3)
        self.assertTrue(satellites)
        self.assertEqual([f for f in found.failures if f.time < 2], satellites)

    def test_without_seed(self):
        """No instrument fails without a seed, with a warning."""
        with self.assertWarns(UserWarning):
            history = _plan().simulate(FailureModel(instruments={"A": LIFE}))
        self.assertFalse(history.impairments)
        self.assertNotIn("instrument failures", history.metrics())

    def test_names(self):
        """Satellites given by their names carry the instruments of the model."""
        deployment = _plan(capability=None)
        history = _simulate(deployment, {("A", 0, 0, 0): 2, ("B", 0, 0, 0): 5})
        self.assertEqual(history.operating, {(0, 0): [(0.0, 5.0)]})
        # ... and others must have them
        for names in ({"C": LIFE}, {"A": LIFE, "C": None}):
            with self.subTest(names=names), self.assertRaises(ValueError):
                _plan().simulate(FailureModel(instruments=names), 0)
        policy = dataclasses.replace(REPLACE, critical_instruments=["A", "C"])
        with self.assertRaises(ValueError):
            _plan(policy=policy)

    def test_types(self):
        """Each satellite loses the instruments that it carries."""
        satellites = _satellites(2, names="A")
        satellites[1] = satellites[1].model_copy(
            update={"instruments": [Instrument(name="B")]}
        )
        deployment = _plan(2, capability=_capability(satellites))
        lives = {("A", 0, 0, 0): 2, ("A", 1, 0, 0): 1, ("B", 1, 0, 0): 5}
        history = _simulate(deployment, lives)
        self.assertEqual(
            history.operating, {(0, 0): [(0.0, 2.0)], (1, 0): [(0.0, 5.0)]}
        )
        metrics = history.metrics()
        self.assertAlmostEqual(metrics["availability A"], 0.2)
        self.assertAlmostEqual(metrics["availability B"], 0.5)

    def test_validation(self):
        """The instruments are a mapping, and the critical ones a sequence."""
        with self.assertRaises(TypeError):
            FailureModel(instruments=["A"])
        with self.assertRaises(TypeError):
            RestorationPolicy(critical_instruments="A")
        with self.assertRaises(ValueError):
            RestorationPolicy(anticipation_years=-1)
        self.assertFalse(FailureModel(instruments={"A": None}).is_random)
        self.assertTrue(MODEL.is_random)


class TestCriticalInstruments(unittest.TestCase):
    """Test cases for satellites that are replaced without critical instruments."""

    def test_replaced(self):
        """A satellite operates until the replacement of its instrument arrives."""
        deployment = _plan(policy=REPLACE)
        history = _simulate(deployment, {("A", 0, 0, 0): 2, ("B", 0, 0, 1): 1})
        self.assertEqual(len(history.restorations), 1)
        np.testing.assert_allclose(history.operating[0, 0], [(0, 2.5), (2.5, 10)])
        self.assertAlmostEqual(history.restorations[0].failed, 2)
        self.assertAlmostEqual(history.metrics()["restoration years"], 0.5)
        self.assertFalse(history.failures)
        rows = deployment.capability.evaluate(
            history.phases(deployment.capability.satellites)
        )
        self.assertEqual(list(rows["A"]), [1, 0, 1, 1])
        self.assertEqual(list(rows["B"]), [1, 1, 1, 0])

    def test_not_critical(self):
        """A satellite is not replaced without another instrument, nor by a policy
        that does not restore satellites."""
        history = _simulate(_plan(policy=REPLACE), {("B", 0, 0, 0): 2})
        self.assertEqual(history.operating[0, 0], [(0.0, 10.0)])
        policy = dataclasses.replace(REPLACE, restore=False)
        history = _simulate(_plan(policy=policy), {("A", 0, 0, 0): 2})
        self.assertEqual(history.operating[0, 0], [(0.0, 10.0)])

    def test_fails_meanwhile(self):
        """A satellite that then fails is not restored twice."""
        lives = {("A", 0, 0, 0): 2, ("", 0, 0, 0): 2.3}
        for policy in (
            REPLACE,
            dataclasses.replace(REPLACE, orbit_spares=1, drift_years=0.4),
        ):
            with self.subTest(policy=policy):
                history = _simulate(_plan(policy=policy), lives)
                self.assertEqual(len(history.restorations), 1)
                np.testing.assert_allclose(
                    history.operating[0, 0], [(0, 2.3), (2.5, 10)]
                )
                self.assertAlmostEqual(history.restorations[0].failed, 2)

    def test_spares(self):
        """Spares in orbit or on the ground replace satellites too."""
        reorder = SparesPolicy(order=1, reorder=0)
        for policy, source in (
            ({"orbit_spares": 1, "drift_years": 0.2}, "orbit"),
            ({"ground_spares": 1}, "ground"),
            ({"resupply": reorder, "drift_years": 0.2}, "orbit"),
        ):
            with self.subTest(source=source, policy=policy):
                deployment = _plan(policy=dataclasses.replace(REPLACE, **policy))
                history = _simulate(deployment, {("A", 0, 0, 0): 2})
                self.assertEqual(history.restorations[0].source, source)
                time = 2.3 if source == "orbit" else 2.1
                np.testing.assert_allclose(
                    history.operating[0, 0], [(0, time), (time, 10)]
                )

    def test_planned_replacement(self):
        """A planned replacement that arrives first leaves the other as a spare."""
        schedule = DeploymentSchedule(years=10, design_life=2.2)
        history = _simulate(
            _plan(policy=REPLACE, schedule=schedule), {("A", 0, 0, 0): 2}
        )
        self.assertFalse(history.restorations)
        self.assertEqual(history.impairments[0][:2], (2.0, 2.2))
        self.assertEqual(sum(count for *_, count in history.parked[:1]), 1)

    def test_lost_replacement(self):
        """A replacement lost in its launch is launched again, and the satellite
        operates meanwhile."""
        deployment = _plan(policy=REPLACE)
        model = dataclasses.replace(MODEL, launch=0.5)
        with unittest.mock.patch.object(
            Draws, "launch_fails", lambda _, __, key: key == (1, 1, 0, 0)
        ):
            history = _simulate(deployment, {("A", 0, 0, 0): 2}, model)
        self.assertEqual([f.cause for f in history.failures], ["launch"])
        np.testing.assert_allclose(history.operating[0, 0], [(0, 3), (3, 10)])

    def test_moved(self):
        """A satellite that lost an instrument before a stage moves it is replaced in
        its new place."""
        policy = dataclasses.replace(REPLACE, procurement_years=3)
        stage = Stage([1], 2.05, reconfigure=[0], transfer_years=0.5)
        deployment = _plan(2, policy=policy, stages=[stage])
        history = _simulate(deployment, {("A", 0, 0, 0): 2})
        self.assertEqual(history.instrument_failures, 1)
        self.assertEqual(history.metrics()["instrument failures"], 1)
        self.assertEqual(
            {(i.plane, round(i.time, 9)) for i in history.impairments},
            {(0, 2.0), (1, 2.55)},
        )
        restored = [r for r in history.restorations if r.plane == 1]
        self.assertEqual(len(restored), 1)
        self.assertEqual(len(history.operating[1, 0]), 2)

    def test_moved_to_other_instruments(self):
        """A stage does not move satellites to positions of others with different
        instruments, as they keep their own."""
        stage = Stage([1], 3.0, reconfigure=[0], transfer_years=0.1)

        def plan(*carried, stages=(stage,)):
            satellites = [
                satellite.model_copy(
                    update={"instruments": [Instrument(name=name) for name in names]}
                )
                for satellite, names in zip(_satellites(len(carried)), carried)
            ]
            capability = _capability(satellites)
            return _plan(len(carried), stages=stages, capability=capability)

        for carried in (("AB", "B"), ("B", "AB"), ("A", "B")):
            with self.subTest(carried=carried):
                with self.assertRaisesRegex(ValueError, "instruments"):
                    plan(*carried)
                plan(*carried, stages=[Stage([1], 3.0)])  # (that moves none)
        plan("AB", "AB", "C")  # (nor those of other planes)
        # ... and the instruments of those moved fail as before, in any order
        history = _simulate(plan("AB", "BA"), {("A", 0, 0, 0): 1})
        metrics = history.metrics()
        self.assertAlmostEqual(metrics["availability A"], 0.1)
        self.assertAlmostEqual(metrics["availability B"], 0.99)

    def test_stage_on_failure(self):
        """A stage that waits for failures is deployed after one of a critical
        instrument."""
        stage = Stage([1], [], on_failure=True)
        for name, decided in (("A", 2.1), ("B", None)):
            with self.subTest(name=name):
                deployment = _plan(2, policy=REPLACE, stages=[stage])
                history = _simulate(deployment, {(name, 0, 0, 0): 2})
                self.assertEqual(history.decided, [decided])


class TestEvaluation(unittest.TestCase):
    """Test cases for the evaluation of satellites that lost instruments."""

    LIVES = {("A", 0, 0, 0): 2}

    def test_cache(self):
        """A cache keeps the metrics of satellites with and without instruments
        apart."""
        cache = PhaseCache(_count)
        satellites = _satellites(per_plane=2)
        capability = Capability(satellites, _observations(satellites), cache)
        names = [satellite.name for satellite in satellites]
        self.assertEqual(capability(names), {"A": 2, "B": 2})
        for lost, expected in (
            ({"0-0": ("A",)}, {"A": 1, "B": 2}),
            ({"0-1": ("A",)}, {"A": 1, "B": 2}),
            ({"0-0": ("A", "B")}, {"A": 1, "B": 1}),
            ({"0-0": ("A",), "0-1": ("B",)}, {"A": 1, "B": 1}),
            ({}, {"A": 2, "B": 2}),
        ):
            with self.subTest(lost=lost):
                self.assertEqual(capability(names, lost=lost), expected)
        # (the satellites are alike, so that either may lack the instrument)
        self.assertEqual((cache.misses, cache.hits), (4, 2))

    def test_evaluate_phases(self):
        """The phases of given observations lack those of instruments lost, which
        they must name."""
        deployment = _plan()
        satellites = deployment.capability.satellites
        phases = _simulate(deployment, self.LIVES).phases(satellites)
        observations = _observations(satellites)
        rows = evaluate_phases(phases, observations, _count)
        self.assertEqual(list(rows["A"]), [1, 0])
        with self.assertRaises(ValueError):
            evaluate_phases(phases, observations[["satellite"]], dict)

    def test_windows(self):
        """Phases over several windows lack the instruments lost, too."""
        satellites = _satellites()
        observed = _observations(satellites)
        windows = MissionWindows(10, 2.5, lambda after, moving=None: observed)
        deployment = _plan(capability=_capability(satellites, windows=windows))
        history = _simulate(deployment, self.LIVES)
        rows = deployment.capability.evaluate(history.phases(satellites))
        self.assertEqual(list(rows["A"]), [1, 0, 0, 0, 0])

    def test_periods(self):
        """The periods of the income of a mission are of the same instruments."""
        history = _simulate(_plan(), self.LIVES)
        periods = _periods(history)
        np.testing.assert_allclose(periods._bounds, [0, 2, 10])
        np.testing.assert_allclose(np.ravel(periods.metric("A")), [1, 0])
        np.testing.assert_allclose(np.ravel(periods.metric("B")), [1, 1])

    def test_decision(self):
        """The rule of a stage reads the capability of the instruments left."""
        seen = []

        def rule(decision):
            seen.append(decision.capability)
            return False

        deployment = _plan(2, stages=[Stage([1], [1.0, 3.0], rule)])
        _simulate(deployment, self.LIVES)
        self.assertEqual(seen, [{"A": 1, "B": 1}, {"A": 0, "B": 1}])

    def test_exact_expectations(self):
        """Exact expectations do not lose instruments."""
        deployment = _plan()
        with self.assertRaises(ExactExpectationsError):
            exact_expectations(deployment, MODEL, deployment.capability)

    def test_mission(self):
        """The histories of the mission of a plan record the instruments."""
        plan = MissionPlan(DeploymentSchedule(years=10), policy=DEGRADE)
        space = DesignSpace(layout=Fixed(1), failure_seed=Uncertain.seed())
        design = space.enumerate()[0].realize(0)
        failures = Failures(
            dataclasses.replace(MODEL, life=None), seed="failure_seed", histories=200
        )
        mission = plan.plan_mission(
            design, _layout(), _capability(_satellites()), failures=failures
        )
        rows = mission.histories()
        expected = (1 - math.exp(-1)) / 1
        for column in ("A mission", "availability A", "B mission"):
            with self.subTest(column=column):
                self.assertAlmostEqual(rows[column].mean(), expected, delta=0.03)


if __name__ == "__main__":
    unittest.main()
