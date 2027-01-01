"""
Unit tests for the propellant of satellites as a limit of their lives in missions.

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
from tatc.sizing import SpacecraftSizing
from tatc.tradespace import (
    DeltaVUse,
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    Fixed,
    Infeasible,
    MissionPlan,
    MissionTransfers,
    PropellantSupply,
    RestorationPolicy,
    SparesPolicy,
    Stage,
    walker_space,
)
from tatc.tradespace.missions.expectations import (
    ExactExpectationsError,
    exact_expectations,
)
from tatc.tradespace.missions.mission import Capability
from tatc.tradespace.missions.simulation import Simulation
from tatc.tradespace.missions.simulation._draws import Draws
from tatc.utils import SolarCycle

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
DEGRADE = RestorationPolicy(restore=False)
REPLACE = RestorationPolicy(detection_years=0.1, procurement_years=0.4)
# four years in place
SUPPLY = PropellantSupply(delta_v=100, annual_delta_v=20, reserve=20)
MOVES = MissionTransfers(delta_v=40)


def _satellites(planes=1, per_plane=1, altitude=600e3):
    return [
        Satellite(
            name=f"{plane}-{k}",
            orbit=CircularOrbit(
                mean_altitude=altitude,
                inclination=60,
                right_ascension_ascending_node=2 * plane,
                true_anomaly=360 * k / per_plane,
                epoch=START,
            ),
            instruments=[Instrument(field_of_regard=60)],
        )
        for plane in range(planes)
        for k in range(per_plane)
    ]


def _layout(planes=1, per_plane=1):
    space = DesignSpace(
        layout=walker_space(inclination=60, planes=planes, per_plane=per_plane)
    )
    return space.enumerate()[0].layout


def _capability(satellites):
    names = pd.DataFrame({"satellite": [satellite.name for satellite in satellites]})
    return Capability(
        satellites,
        names,
        lambda observations: {"count": float(len(observations))},
        period=(START, START + timedelta(days=1)),
        observe=lambda moving: names,
    )


def _plan(planes=1, per_plane=1, *, years=10, schedule=None, **options):
    options.setdefault("propellant", SUPPLY)
    options.setdefault("policy", DEGRADE)
    options.setdefault("capability", _capability(_satellites(planes, per_plane)))
    schedule = schedule or DeploymentSchedule(years=years)
    return schedule.plan(_layout(planes, per_plane), **options)


def _simulate(deployment, lives):
    """Simulates satellites that fail at given ages (by plane, position, and
    generation)."""

    def uniforms(key, dimensions):
        life = lives.get(tuple(key[1:]), 30) if key[0] == 0 else 30
        return np.full(dimensions, -math.expm1(-life))

    model = FailureModel(ExponentialLifetime(1))
    return Simulation(deployment, model, 0, uniforms).run()


class TestDeltaVUse(unittest.TestCase):
    """Test cases for a use of delta-v that varies over a mission."""

    USE = DeltaVUse([0, 1, 3], [0, 30, 50])

    def test_total(self):
        """The use is at a constant rate between its times, and at the mean after."""
        for time, used in ((0, 0), (0.5, 15), (1, 30), (2, 40), (3, 50), (6, 100)):
            self.assertAlmostEqual(self.USE.total(time), used)

    def test_until(self):
        """The time at which a delta-v is used is the inverse of the total."""
        for start in (0, 0.4, 1, 2.5, 3, 7):
            for delta_v in (0, 5, 35, 60, 200):
                with self.subTest(start=start, delta_v=delta_v):
                    time = self.USE.until(start, delta_v)
                    self.assertGreaterEqual(time, start)
                    used = self.USE.total(time) - self.USE.total(start)
                    self.assertAlmostEqual(used, delta_v)
        self.assertEqual(DeltaVUse([0, 1], [0, 0]).until(0.5, 10), math.inf)

    def test_validation(self):
        """The times and totals must be from 0, and not decrease."""
        for years, used in (
            ([0], [0]),
            ([0, 1], [0]),
            ([1, 2], [0, 1]),
            ([0, 1], [1, 2]),
            ([0, 0], [0, 1]),
            ([0, 1, 2], [0, 2, 1]),
            ([0, 1], [0, math.inf]),
        ):
            with self.subTest(years=years, used=used), self.assertRaises(ValueError):
                DeltaVUse(years, used)


class TestPropellantSupply(unittest.TestCase):
    """Test cases for the delta-v of satellites."""

    def test_until(self):
        """A satellite uses its delta-v but the reserve, sooner if it moves."""
        self.assertAlmostEqual(SUPPLY.until(None, 2.0), 6.0)
        self.assertAlmostEqual(SUPPLY.until(None, 2.0, 40), 4.0)
        self.assertAlmostEqual(SUPPLY.until(None, 2.0, 40, 0.5), 6.0)
        self.assertEqual(SUPPLY.until(None, 2.0, 90), 2.0)
        unused = PropellantSupply(20, 0, 20)
        self.assertEqual(unused.until(None, 2.0), math.inf)
        use = DeltaVUse([0, 1, 3], [0, 30, 50])
        varying = PropellantSupply({"a": 60}, {"a": use}, {"a": 20})
        self.assertAlmostEqual(varying.until("a", 0), 2.0)
        self.assertAlmostEqual(varying.until("a", 0, factor=2), 20 / 30)
        with self.assertRaises(ValueError):
            varying.until("b", 0)

    def test_spread(self):
        """The factor of the use is lognormal about 1."""
        supply = dataclasses.replace(SUPPLY, spread=0.3)
        self.assertAlmostEqual(supply.factor(0.5), 1)
        self.assertAlmostEqual(supply.factor(0.8413447), math.exp(0.3), places=5)
        self.assertEqual(SUPPLY.factor(0.9), 1)

    def test_validation(self):
        """The values must be finite, and not negative."""
        for name in ("delta_v", "annual_delta_v", "reserve", "spread"):
            for value in (-1, math.inf, math.nan):
                with self.subTest(name=name, value=value):
                    with self.assertRaises(ValueError):
                        PropellantSupply(**{name: value})
        with self.assertRaises(ValueError):
            PropellantSupply(delta_v={"a": -1})

    def test_deployment(self):
        """A deployment needs every value, of satellites that last in place."""
        for supply in (
            PropellantSupply(),
            PropellantSupply(100, 20),
            PropellantSupply({"a": 100}, 20, 20),
        ):
            with self.subTest(supply=supply), self.assertRaises(ValueError):
                _plan(propellant=supply)
        for supply in (PropellantSupply(20, 20, 20), PropellantSupply(10, 0, 20)):
            with self.subTest(supply=supply), self.assertRaises(Infeasible):
                _plan(propellant=supply)
        # ... also once they move as spares
        policy = RestorationPolicy(orbit_spares=1, drift_years=None)
        short = PropellantSupply(60, 20, 20)
        with self.assertRaises(Infeasible) as raised:
            _plan(policy=policy, transfers=MOVES, propellant=short)
        self.assertGreater(raised.exception.violation, 0)
        _plan(policy=policy, transfers=MOVES)


class TestDepletion(unittest.TestCase):
    """Test cases for satellites that run out of propellant."""

    def test_without_failures(self):
        """A mission without failures ends the lives of its satellites."""
        history = _plan().planned()
        self.assertEqual(history.operating, {(0, 0): [(0.0, 4.0)]})
        self.assertEqual([f.cause for f in history.failures], ["propellant"])
        metrics = history.metrics()
        self.assertEqual(metrics["depletions"], 1)
        self.assertAlmostEqual(metrics["availability"], 0.4)
        # ... and one whose propellant does not limit them does not
        history = _plan(propellant=None).planned()
        self.assertEqual(history.operating, {(0, 0): [(0.0, 10.0)]})
        self.assertNotIn("depletions", history.metrics())

    def test_failures(self):
        """A satellite fails or runs out of propellant, whichever is first."""
        deployment = _plan(per_plane=2)
        history = _simulate(deployment, {(0, 0, 0): 3.0, (0, 1, 0): 5.0})
        self.assertEqual(
            {(round(f.time, 9), f.position, f.cause) for f in history.failures},
            {(3.0, 0, "life"), (4.0, 1, "propellant")},
        )
        # exactly, of lives with a constant rate: the mean of the life to 4 years
        histories = deployment.simulate_many(
            FailureModel(ExponentialLifetime(1 / 5)), 1, histories=2000
        )
        found = np.mean([h.metrics()["availability"] for h in histories])
        self.assertAlmostEqual(found, 5 * (1 - math.exp(-4 / 5)) / 10, delta=0.003)

    def test_restoration(self):
        """A satellite out of propellant is restored as one that fails."""
        history = _plan(policy=REPLACE).planned()
        spans = history.operating[0, 0]
        self.assertEqual(len(spans), 3)
        np.testing.assert_allclose(spans, [(0, 4), (4.5, 8.5), (9, 10)])
        self.assertAlmostEqual(history.metrics()["restoration years"], 0.5)

    def test_anticipation(self):
        """A replacement is requested before, and the satellite operates until it
        arrives, or runs out."""
        for years, spans in (
            (0.3, [(0, 4), (4.1, 8.1), (8.2, 10)]),
            (1.0, [(0, 3.4), (3.4, 6.8), (6.8, 10)]),
        ):
            with self.subTest(years=years):
                policy = dataclasses.replace(REPLACE, anticipation_years=years)
                history = _plan(policy=policy).planned()
                np.testing.assert_allclose(history.operating[0, 0], spans)
                late = spans[1][0] - spans[0][1]
                self.assertAlmostEqual(history.metrics()["restoration years"], late)
                self.assertEqual(len(history.failures), 2 if late else 0)
        # (not one that lasts the mission)
        policy = dataclasses.replace(REPLACE, anticipation_years=3)
        history = _plan(policy=policy, years=4).planned()
        self.assertEqual(history.operating, {(0, 0): [(0.0, 4.0)]})
        # ... but that of a sustained constellation, whose production goes on
        schedule = DeploymentSchedule(years=4, sustained=True)
        history = _plan(policy=policy, schedule=schedule).planned()
        self.assertGreater(len(history.production), 1)

    def test_planned_replacement(self):
        """A satellite that is replaced before it runs out is not replaced twice."""
        policy = dataclasses.replace(REPLACE, anticipation_years=2)
        schedule = DeploymentSchedule(years=10, design_life=3.5)
        history = _plan(policy=policy, schedule=schedule).planned()
        np.testing.assert_allclose(
            history.operating[0, 0], [(0, 3.5), (3.5, 7), (7, 10)]
        )
        self.assertFalse(history.restorations)
        # ... but one that runs out before its replacement is
        schedule = DeploymentSchedule(years=10, design_life=4.5)
        history = _plan(policy=policy, schedule=schedule).planned()
        self.assertEqual(len(history.restorations), 2)
        self.assertFalse(history.failures)

    def test_development(self):
        """A use that varies is by the time after the first launch, whenever that is."""
        use = DeltaVUse([0, 1, 3], [0, 30, 50])
        supply = PropellantSupply(60, use, 20)
        for years in (0, 3):
            with self.subTest(years=years):
                schedule = DeploymentSchedule(years=10, development_years=years)
                history = _plan(propellant=supply, schedule=schedule).planned()
                np.testing.assert_allclose(
                    history.operating[0, 0], [(years, years + 2)]
                )

    def test_anticipation_longer_than_life(self):
        """A satellite that lasts no longer than it is anticipated is replaced at
        once, but its replacement not before it would have run out."""
        for procurement, starts in (
            (0.4, [0, 0.4, 4.4, 4.8, 8.8]),
            (0.0, [0, 4, 8]),
        ):
            for restoring in ({}, {"orbit_spares": 9, "replenish": False}):
                policy = RestorationPolicy(
                    procurement_years=procurement,
                    drift_years=procurement,
                    anticipation_years=5,
                    **restoring,
                )
                with self.subTest(policy=policy):
                    history = _plan(policy=policy).planned()
                    spans = history.operating[0, 0]
                    np.testing.assert_allclose([a for a, _ in spans], starts, atol=1e-8)
                    self.assertAlmostEqual(sum(b - a for a, b in spans), 10)
                    self.assertFalse(history.failures)
        # ... also of the lives of a spread
        supply = dataclasses.replace(SUPPLY, spread=0.35)
        policy = RestorationPolicy(anticipation_years=2)
        deployment = _plan(propellant=supply, policy=policy)
        for seed in range(40):
            with self.subTest(seed=seed):
                simulation = Simulation(deployment, FailureModel(), seed)
                history, life = simulation.run(), 4 / simulation.lives.factor
                # (at most two in each life)
                self.assertLessEqual(len(history.launches), 2 * (10 / life + 1))
                self.assertFalse(history.failures)

    def test_rounding(self):
        """A satellite that lasts until its planned replacement, or the end of the
        mission, but for rounding, does not run out."""
        less = dataclasses.replace(SUPPLY, delta_v=100 - 1e-12)
        self.assertLess(less.until(None, 0), 4)
        policy = RestorationPolicy()
        schedule = DeploymentSchedule(years=20, design_life=4)
        history = _plan(propellant=less, policy=policy, schedule=schedule).planned()
        self.assertFalse(history.failures)
        self.assertEqual(sum(batch.satellites for batch in history.production), 5)
        history = _plan(propellant=less, years=4).planned()
        self.assertFalse(history.failures)
        self.assertEqual(history.operating[0, 0], [(0.0, 4.0)])
        # ... but one that fails then has run out when it did
        history = _plan(propellant=less, years=5).planned()
        self.assertEqual(history.failures[0].time, less.until(None, 0))

    def test_planned_replacement_lost(self):
        """Another replacement is requested once the planned one fails, or is late."""
        policy = dataclasses.replace(REPLACE, anticipation_years=2)
        schedule = DeploymentSchedule(years=6, design_life=3.5)
        deployment = _plan(policy=policy, schedule=schedule)
        with unittest.mock.patch.object(
            Draws, "launch_fails", lambda _, __, key: key == (1, 0, 0, 0, 1)
        ):
            history = deployment.simulate(FailureModel(launch=0.5), 0)
        np.testing.assert_allclose(history.operating[0, 0], [(0, 3.9), (3.9, 6)])
        self.assertEqual(len(history.restorations), 1)
        # (the one after is not needed, as the mission ends before)
        for late, starts, restored in (
            (0.3, [0, 3.8], 0),  # (still before the satellite runs out)
            (1.0, [0, 3.9, 4.5], 1),
        ):
            with (
                self.subTest(late=late),
                unittest.mock.patch.object(
                    Draws,
                    "delay",
                    lambda _, __, key, late=late: late if key == (2, 0, 0, 0, 1) else 0,
                ),
            ):
                history = deployment.simulate(FailureModel(launch_delay_years=1), 0)
                spans = history.operating[0, 0]
                np.testing.assert_allclose([a for a, _ in spans], starts)
                self.assertEqual(len(history.restorations), restored)
                self.assertFalse(history.failures)

    def test_planned_replacement_waits(self):
        """Another replacement is requested once a stand-down holds the planned one
        until the satellite has run out."""
        policy = dataclasses.replace(
            REPLACE, orbit_spares=1, drift_years=0.1, anticipation_years=2
        )
        schedule = DeploymentSchedule(
            years=6, design_life=3.5, launch_interval=0.1, launch_capacity=1
        )
        deployment = _plan(2, policy=policy, schedule=schedule)
        planned = sorted(
            launch.time
            for launch in deployment.launches
            if launch.purpose == "replacement"
        )
        self.assertGreater(len(planned), 1)
        with unittest.mock.patch.object(
            Draws, "launch_fails", lambda _, __, key: key == (1, 0, 0, 0, 1)
        ):
            history = deployment.simulate(
                FailureModel(launch=0.5, stand_down_years=1), 0
            )
        # (spares in orbit replace both satellites before they run out)
        self.assertEqual({f.cause for f in history.failures}, set())
        self.assertEqual(
            {(r.plane, r.source) for r in history.restorations[:2]},
            {(0, "orbit"), (1, "orbit")},
        )

    def test_planned_replacement_after_end(self):
        """A satellite of a sustained constellation whose planned replacement comes
        after the end of the mission is not replaced twice."""
        policy = dataclasses.replace(REPLACE, anticipation_years=2)
        for development in (0, 1):
            with self.subTest(development=development):
                schedule = DeploymentSchedule(
                    years=10,
                    design_life=3.5,
                    sustained=True,
                    development_years=development,
                    production_rate=2,
                )
                deployment = _plan(policy=policy, schedule=schedule)
                history = deployment.planned()
                self.assertFalse(history.restorations)
                self.assertEqual(history.production, deployment.production)
                self.assertEqual(history.launches, deployment.launches)
                self.assertGreaterEqual(
                    deployment.upcoming[0].time, deployment.end - 1e-9
                )
        # ... also of a stage
        schedule = DeploymentSchedule(years=10, design_life=3.5, sustained=True)
        deployment = _plan(2, policy=policy, schedule=schedule, stages=[Stage([1], 1)])
        for _ in range(2):
            history = deployment.simulate(FailureModel(), 0)
            self.assertEqual(len(history.operating), 2)
            self.assertFalse(history.restorations)

    def test_failed_before_replaced(self):
        """A satellite that fails once its replacement is on its way is restored by
        it."""
        policy = dataclasses.replace(
            REPLACE, procurement_years=1.5, anticipation_years=2
        )
        history = _simulate(_plan(policy=policy), {(0, 0, 0): 3.0})
        self.assertEqual(history.operating[0, 0][0], (0.0, 3.0))
        self.assertAlmostEqual(history.operating[0, 0][1][0], 3.5)
        first = history.restorations[0]
        self.assertAlmostEqual(first.failed, 3.0)
        self.assertAlmostEqual(first.restored, 3.5)

    def test_reorder_points(self):
        """The spares of reorder points anticipate satellites that run out."""
        policy = RestorationPolicy(
            detection_years=0.1,
            drift_years=0.2,
            anticipation_years=1,
            resupply=SparesPolicy(order=1, reorder=0),
        )
        history = _plan(policy=policy, per_plane=2).planned()
        for spans in history.operating.values():
            self.assertAlmostEqual(sum(b - a for a, b in spans), 10)
        self.assertFalse(history.failures)
        self.assertTrue(all(r.source == "orbit" for r in history.restorations))

    def test_spread(self):
        """Every satellite of a history uses the same factor, about 1."""
        supply = dataclasses.replace(SUPPLY, spread=0.3)
        deployment = _plan(per_plane=2, years=40, propellant=supply)
        histories = deployment.simulate_many(seed=1, histories=400)
        lives = []
        for history in histories:
            ends = {spans[0][1] for spans in history.operating.values()}
            self.assertEqual(len(ends), 1)
            lives.append(ends.pop())
        self.assertAlmostEqual(np.median(lives), 4, delta=0.03)
        self.assertAlmostEqual(np.std(np.log(lives)), 0.3, delta=0.01)
        # (none without a seed)
        self.assertEqual(deployment.planned().operating[0, 0], [(0.0, 4.0)])

    def test_exact_expectations(self):
        """Exact expectations do not limit lives."""
        deployment = _plan(per_plane=2)
        with self.assertRaises(ExactExpectationsError):
            exact_expectations(
                deployment,
                FailureModel(ExponentialLifetime(5)),
                deployment.capability,
            )


class TestMoves(unittest.TestCase):
    """Test cases for the propellant of moves."""

    def test_spares(self):
        """A spare uses the delta-v of its move, if its time is computed."""
        for drift, life in ((None, 2.0), (0.1, 4.0)):
            with self.subTest(drift=drift):
                policy = RestorationPolicy(orbit_spares=1, drift_years=drift)
                deployment = _plan(per_plane=2, policy=policy, transfers=MOVES)
                history = _simulate(deployment, {(0, 0, 0): 1.0})
                start, end = history.operating[0, 0][1]
                self.assertEqual(history.restorations[0].source, "orbit")
                self.assertAlmostEqual(end - start, life)

    def test_reconfiguration(self):
        """A satellite moved by a stage runs out sooner, and one without enough
        propellant is lost."""
        for time, lost in ((1.0, False), (2.5, True)):
            with self.subTest(time=time):
                stage = Stage([1], time, reconfigure=[0], transfer_years=None)
                history = _plan(2, stages=[stage], transfers=MOVES).planned()
                self.assertEqual(history.operating[0, 0], [(0.0, time)])
                failure = history.failures[0]
                self.assertEqual(failure.cause, "propellant")
                self.assertEqual((failure.plane, failure.position), (1, 0))
                self.assertAlmostEqual(failure.time, time if lost else 2.0)
                self.assertEqual((1, 0) in history.operating, not lost)

    def test_respacing(self):
        """Satellites spread along their plane only with propellant for it."""
        policy = RestorationPolicy(
            restore=False, detection_years=0.1, respacings=3, respace_years=None
        )
        deployment = _plan(per_plane=6, policy=policy, transfers=MOVES)
        history = _simulate(deployment, {(0, 0, 0): 0.5})
        self.assertGreater(history.respacings, 0)
        ends = {
            round(spans[0][1], 9)
            for place, spans in history.operating.items()
            if place != (0, 0)
        }
        self.assertEqual(ends, {2.0, 4.0})  # (the opposite one does not move)
        history = _simulate(deployment, {(0, 0, 0): 2.5})
        self.assertEqual(history.respacings, 0)
        # ... with any, if the time is given
        policy = dataclasses.replace(policy, respace_years=0.1)
        deployment = _plan(per_plane=6, policy=policy)
        history = _simulate(deployment, {(0, 0, 0): 2.5})
        self.assertGreater(history.respacings, 0)


class TestSizedPropellant(unittest.TestCase):
    """Test cases for the propellant for which satellites are sized."""

    SIZING = SpacecraftSizing(
        dry_mass=70,
        drag_area=1.0,
        specific_impulse=220,
        injection_altitude=500e3,
        margin=0,
    )

    def _mission(self, years=12, altitude=450e3, **options):
        options.setdefault("sizing", self.SIZING)
        options.setdefault("propellant", PropellantSupply())
        options.setdefault("policy", DEGRADE)
        plan = MissionPlan(
            DeploymentSchedule(years=years), **{"masses": None, **options}
        )
        design = DesignSpace(layout=Fixed(1)).enumerate()[0]
        return plan.plan_mission(
            design, _layout(), _capability(_satellites(altitude=altitude))
        )

    def _sized(self, **update):
        return self.SIZING.model_copy(update={"design_life": 5.0, **update})

    def _life(self, **options):
        # (not as simulated, as satellites are replaced at the end of their design life)
        return self._mission(**options).deployment.propellant.until(None, 0)

    def test_design_life(self):
        """A satellite sized without a margin lasts its design life."""
        self.assertAlmostEqual(self._life(sizing=self._sized()), 5.0)
        self.assertAlmostEqual(self._life(sizing=self._sized(other_delta_v=50.0)), 5.0)
        # ... longer with one, also of its disposal and injection
        self.assertGreater(self._life(sizing=self._sized(margin=0.1)), 5.5)

    def test_solar_cycle(self):
        """Drag follows the activity of the Sun at the dates of the mission, as that
        for which the satellite is sized."""
        sizing = self._sized(activity=SolarCycle())
        self.assertAlmostEqual(self._life(sizing=sizing), 5.0, delta=0.05)
        use = self._mission(sizing=sizing).deployment.propellant.annual_delta_v
        rates = np.diff(use[None].delta_v) / np.diff(use[None].years)
        # (the minimum of December 2030 is 5 years after the first launch)
        self.assertAlmostEqual(use[None].years[int(np.argmin(rates))], 4.9, delta=0.3)

    def test_given_values(self):
        """Values that are given replace those of the sizing."""
        supply = PropellantSupply(annual_delta_v=10)
        found = self._mission(
            sizing=self._sized(), propellant=supply
        ).deployment.propellant
        self.assertEqual(found.annual_delta_v, {None: 10})
        self.assertGreater(found.delta_v[None], found.reserve[None])

    def test_launch_delta_v(self):
        """The delta-v by which satellites reach their places is used by then."""
        life = self._life(
            sizing=self._sized(),
            transfers=MissionTransfers(injection_altitude=500e3, launch_delta_v=120),
        )
        self.assertAlmostEqual(life, 5.0, delta=0.05)

    def test_reference(self):
        """The propellant may be a value of the design, and must be one."""
        with self.assertRaises(ValueError):
            self._mission(sizing=None)  # (without values)
        deployment = self._mission(sizing=None, propellant=SUPPLY).deployment
        self.assertEqual(deployment.planned().operating[0, 0], [(0.0, 4.0)])
        self.assertEqual(self._life(propellant=lambda design: SUPPLY, sizing=None), 4)
        with self.assertRaises(TypeError):
            self._mission(sizing=None, propellant=lambda design: 3)
        with self.assertRaises(ValueError):  # (without propulsion)
            self._mission(
                sizing=self._sized(specific_impulse=None, disposal=None),
                altitude=700e3,
            )


if __name__ == "__main__":
    unittest.main()
