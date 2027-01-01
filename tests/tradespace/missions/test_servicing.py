"""
Unit tests for the servicing of the satellites of missions in orbit.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import math
import unittest
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from tatc.constants import JULIAN_YEAR_S
from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.sizing import plan_transfer_to
from tatc.tradespace import (
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    ExponentialDelay,
    ExponentialLifetime,
    FailureModel,
    Infeasible,
    Integer,
    LaunchCost,
    OperationsCost,
    PropellantSupply,
    RestorationPolicy,
    SatelliteCost,
    ServicingPolicy,
    SparesCost,
    SparesPolicy,
    Stage,
    SupplyChain,
    configure,
    evaluate_spares,
    policy_space,
    simulate_spares,
    walker_space,
)
from tatc.tradespace.missions.expectations import (
    ExactExpectationsError,
    exact_expectations,
)
from tatc.tradespace.missions.mission import Arrival, Capability
from tatc.tradespace.missions.simulation import _Simulation
from tatc.tradespace.missions.spares._simulation import get_warmup
from tatc.tradespace.missions.spares._steady_state import (
    _get_backorders,
    _get_repaired_echelon,
)
from tatc.tradespace.missions.transfers import MissionTransfers

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
# four years in place
SUPPLY = PropellantSupply(delta_v=100, annual_delta_v=20, reserve=20)
REPAIR = ServicingPolicy(refuel=False, repairable=1, travel_years=0.4)
REFUEL = ServicingPolicy(travel_years=0.4)
WEEK = 7 / 365.25


def _satellites(planes=1, per_plane=1, altitudes=(600e3,), spacing=2, inclination=60):
    return [
        Satellite(
            name=f"{plane}-{k}",
            orbit=CircularOrbit(
                mean_altitude=altitudes[plane % len(altitudes)],
                inclination=inclination,
                right_ascension_ascending_node=spacing * plane,
                true_anomaly=360 * k / per_plane,
                epoch=START,
            ),
            instruments=[Instrument(name=name) for name in "AB"],
        )
        for plane in range(planes)
        for k in range(per_plane)
    ]


def _layout(planes=1, per_plane=1):
    space = DesignSpace(
        layout=walker_space(inclination=60, planes=planes, per_plane=per_plane)
    )
    return space.enumerate()[0].layout


def _plan(planes=1, per_plane=1, *, satellites=None, schedule=None, **options):
    """A mission of ten years, whose satellites are only serviced by default."""
    satellites = satellites or _satellites(planes, per_plane)
    names = pd.DataFrame({"satellite": [item.name for item in satellites]})
    fields = {"restore": False, **options.pop("policy", {})}
    capability = Capability(
        satellites, names, lambda observed: {"count": float(len(observed))}
    )
    return (schedule or DeploymentSchedule(years=10)).plan(
        _layout(planes, per_plane),
        policy=RestorationPolicy(**fields),
        capability=capability,
        **options,
    )


def _simulate(deployment, lives=None, refused=(), instruments=None):
    """Simulates satellites that fail at ages (by plane, position, and generation),
    whose failures of given numbers (by plane, position, generation, and number) are not
    repaired, and instruments that fail at ages (by name and the same)."""
    names = sorted({name for name, *_ in instruments or ()})

    def uniforms(key, dimensions):
        life = 30
        if key[0] == 0:
            life = (lives or {}).get(tuple(key[1:]), 30)
        elif key[0] == 6:
            life = instruments.get((names[key[4]], *key[1:4]), 30)
        elif key[0] == 7:
            return np.full(dimensions, 1.0 if tuple(key[1:]) in refused else 0.0)
        return np.full(dimensions, -math.expm1(-life))

    model = FailureModel(
        ExponentialLifetime(1),
        instruments={name: ExponentialLifetime(1) for name in names} or None,
    )
    return _Simulation(deployment, model, 0, uniforms).run()


class _Case(unittest.TestCase):
    """A test case of the times of a mission."""

    def assert_spans(self, spans, expected):
        """Asserts the intervals in which a satellite operates."""
        self.assertEqual(len(spans), len(expected), spans)
        for span, other in zip(spans, expected):
            np.testing.assert_allclose(span, other, atol=1e-6)


class TestServicingPolicy(unittest.TestCase):
    """Test cases for the fields of a policy."""

    def test_validation(self):
        """Values out of range, and times that cannot be computed, raise errors."""
        for fields in (
            {"repairable": -0.1},
            {"repairable": 1.1},
            {"refuel": False},
            {"travel_years": -1},
            {"service_years": math.inf},
            {"servicers": 0},
            {"servicers": 1.5},
            {"max_services": -1},
            {"available_years": -1},
            {"servicers": 1, "travel_years": None},
            {"servicer_delta_v": 50, "travel_years": None},
            {"servicers": 1, "servicer_delta_v": 50},
            {"servicers": 1, "servicer_delta_v": 0, "travel_years": None},
        ):
            with self.subTest(fields=fields), self.assertRaises(ValueError):
                ServicingPolicy(**fields)
        for name in ("service_years", "turnaround_years"):
            with self.subTest(name=name), self.assertRaises(TypeError):
                ServicingPolicy(**{name: None})
        with self.assertRaises(TypeError):
            RestorationPolicy(servicing=0.5)
        self.assertIsInstance(ServicingPolicy(servicers=2.0).servicers, int)

    def test_configure(self):
        """The values of a design configure a policy."""
        space = policy_space(
            restore=True,
            servicing=DesignSpace(servicers=Integer(1, 2), repairable=0.5),
        )
        policies = [
            configure(RestorationPolicy(), design) for design in space.enumerate()
        ]
        self.assertEqual([p.servicing.servicers for p in policies], [1, 2])
        self.assertEqual({p.servicing.repairable for p in policies}, {0.5})
        base = RestorationPolicy(servicing=REPAIR)
        changed = configure(base, next(iter(space.enumerate())))
        self.assertFalse(changed.servicing.refuel)
        self.assertEqual(changed.servicing.travel_years, 0.4)

    def test_deployment(self):
        """Satellites are refueled only if they run out."""
        with self.assertRaises(ValueError):
            _plan(policy={"servicing": REFUEL})
        _plan(policy={"servicing": REFUEL}, propellant=SUPPLY)
        _plan(policy={"servicing": REPAIR})

    def test_exact_expectations(self):
        """Missions whose satellites are serviced are simulated."""
        deployment = _plan(policy={"servicing": REPAIR})
        with self.assertRaises(ExactExpectationsError):
            exact_expectations(
                deployment, FailureModel(ExponentialLifetime(1)), deployment.capability
            )


class TestRefuel(_Case):
    """Test cases for satellites that are refueled."""

    def test_after(self):
        """A satellite that ran out operates again once it is refueled."""
        history = _plan(policy={"servicing": REFUEL}, propellant=SUPPLY).planned()
        self.assert_spans(history.operating[0, 0], [(0, 4), (4.5, 8.5), (9, 10)])
        metrics = history.metrics()
        self.assertEqual(metrics["refuels"], 2)
        self.assertEqual(metrics["repairs"], 0)
        self.assertEqual(metrics["depletions"], 2)
        self.assertEqual(metrics["spares used"], 0)
        self.assertAlmostEqual(metrics["service years"], 0.4)
        self.assertAlmostEqual(metrics["restoration years"], 0.5)
        self.assertNotIn("servicer use", metrics)
        self.assertEqual({r.source for r in history.restorations}, {"service"})

    def test_before(self):
        """A satellite refueled before it runs out operates all the time."""
        policy = {"servicing": REFUEL, "anticipation_years": 1}
        history = _plan(policy=policy, propellant=SUPPLY).planned()
        self.assert_spans(history.operating[0, 0], [(0, 10)])
        # (from a year before it runs out, for 0.4 years)
        times = [(item.requested, item.completed) for item in history.servicings]
        # (and then not before the end of the mission)
        np.testing.assert_allclose(times, [(3, 3.4), (6.4, 6.8)])
        self.assertEqual([item.done for item in history.servicings], [True, True])
        self.assertEqual(history.metrics()["depletions"], 0)
        self.assertEqual(history.restorations, [])

    def test_late(self):
        """A satellite that runs out before its servicer arrives waits for it."""
        policy = {"servicing": REFUEL, "anticipation_years": 0.1}
        history = _plan(policy=policy, propellant=SUPPLY).planned()
        self.assert_spans(history.operating[0, 0], [(0, 4), (4.3, 8.3), (8.6, 10)])

    def test_short_lives(self):
        """Satellites that last less than they are anticipated are not refueled before
        they would have run out."""
        policy = {"servicing": ServicingPolicy(travel_years=3), "anticipation_years": 9}
        history = _plan(policy=policy, propellant=SUPPLY).planned()
        self.assert_spans(history.operating[0, 0], [(0, 10)])
        times = [item.completed for item in history.servicings]
        np.testing.assert_allclose(times, [3, 7], atol=1e-9)

    def test_keeps_its_life(self):
        """A satellite that is refueled fails at the same age, for which it does not
        count the time without propellant."""
        policy = {"servicing": REFUEL, "anticipation_years": 1}
        deployment = _plan(policy=policy, propellant=SUPPLY)
        history = _simulate(deployment, {(0, 0, 0): 5})
        self.assert_spans(history.operating[0, 0], [(0, 5)])
        deployment = _plan(policy={"servicing": REFUEL}, propellant=SUPPLY)
        history = _simulate(deployment, {(0, 0, 0): 5})
        self.assert_spans(history.operating[0, 0], [(0, 4), (4.5, 5.5)])

    def test_keeps_its_instruments(self):
        """A satellite refueled while it operates loses the instruments that fail after
        it would have run out."""
        servicing = ServicingPolicy(travel_years=0.1, repairable=1)
        failing = {("A", 0, 0, 0): 5, ("B", 0, 0, 0): 30}
        for critical, end in (((), 10), (("A",), 5.2)):
            policy = {
                "servicing": servicing,
                "anticipation_years": 0.5,
                "critical_instruments": critical,
            }
            deployment = _plan(policy=policy, propellant=SUPPLY)
            history = _simulate(deployment, instruments=failing)
            with self.subTest(critical=critical):
                (impaired,) = history.impairments
                np.testing.assert_allclose((impaired.time, impaired.end), (5, end))
                self.assertEqual(history.metrics()["repairs"], len(critical))

    def test_instruments_after_the_end(self):
        """A satellite that is not refueled loses no instruments once it ran out."""
        deployment = _plan(propellant=SUPPLY)
        failing = {("A", 0, 0, 0): 5, ("B", 0, 0, 0): 3}
        history = _simulate(deployment, instruments=failing)
        self.assertEqual([item.instrument for item in history.impairments], ["B"])

    def test_critical_instrument_not_replaced(self):
        """A satellite without a critical instrument that cannot be repaired is refueled
        if no replacement is to come."""
        failing = {("A", 0, 0, 0): 2, ("B", 0, 0, 0): 30}
        spans = [(0, 4), (4.5, 8.5), (9, 10)]
        for fields, expected in (
            ({}, spans),
            # (a replacement would be launched after the mission)
            ({"restore": True, "procurement_years": 9}, spans),
            ({"restore": True, "resupply": SparesPolicy(1, 0)}, None),
            ({"restore": True, "procurement_years": 0.3}, [(0, 2.4), (2.4, 6.4)]),
        ):
            policy = {
                "servicing": REFUEL,
                "critical_instruments": ["A"],
                "drift_years": 0,
                **fields,
            }
            history = _simulate(
                _plan(policy=policy, propellant=SUPPLY), instruments=failing
            )
            with self.subTest(fields=fields):
                found = history.operating[0, 0]
                if expected is None:
                    self.assertEqual(history.restorations[0].source, "orbit")
                    self.assertLess(found[0][1], 4)
                else:
                    self.assert_spans(found[: len(expected)], expected)
                # (without the instrument, each time that it operates)
                self.assertEqual(history.instrument_failures, 1)
        # ... and before it runs out, if that is foreseen
        policy = {
            "servicing": REFUEL,
            "critical_instruments": ["A"],
            "anticipation_years": 1,
        }
        deployment = _plan(policy=policy, propellant=SUPPLY)
        history = _simulate(deployment, instruments=failing)
        self.assert_spans(history.operating[0, 0], [(0, 10)])

    def test_replaced_once(self):
        """A satellite refueled before its replacement is requested has only one."""
        policy = {
            "servicing": ServicingPolicy(travel_years=0.9),
            "critical_instruments": ["A"],
            "anticipation_years": 0.5,
            "detection_years": 0.8,
            "restore": True,
            "procurement_years": 0.2,
        }
        # (it runs out at 4, is refueled at 4.4, and is known at 4.6 to have lost it)
        history = _simulate(
            _plan(policy=policy, propellant=SUPPLY),
            instruments={("A", 0, 0, 0): 3.8, ("B", 0, 0, 0): 30},
        )
        self.assert_spans(history.operating[0, 0][:2], [(0, 4), (4.4, 5.4)])
        times = [item.time for item in history.launches if item.time < 6]
        np.testing.assert_allclose(times, [0, 5.4])

    def test_fails_meanwhile(self):
        """A satellite that fails before it is refueled is not, but replaced."""
        policy = {
            "servicing": ServicingPolicy(travel_years=0.8),
            "anticipation_years": 1,
            "restore": True,
        }
        deployment = _plan(policy=policy, propellant=SUPPLY)
        history = _simulate(deployment, {(0, 0, 0): 3.5})
        self.assert_spans(history.operating[0, 0][:2], [(0, 3.5), (3.6, 10)][:2])
        self.assertFalse(history.servicings[0].done)
        self.assertEqual(history.restorations[0].source, "production")

    def test_most_services(self):
        """A satellite serviced the most times is then replaced."""
        servicing = ServicingPolicy(travel_years=0.4, max_services=1)
        policy = {"servicing": servicing, "procurement_years": 0.2}
        history = _plan(policy=policy, propellant=SUPPLY).planned()
        self.assert_spans(history.operating[0, 0], [(0, 4), (4.5, 8.5)])
        policy["restore"] = True
        history = _plan(policy=policy, propellant=SUPPLY).planned()
        self.assert_spans(history.operating[0, 0], [(0, 4), (4.5, 8.5), (8.8, 10)])

    def test_available_later(self):
        """Satellites that need a service before it is available are not serviced."""
        for years, spans in ((4.2, [(0, 4)]), (4, [(0, 4), (4.5, 8.5), (9, 10)])):
            servicing = ServicingPolicy(travel_years=0.4, available_years=years)
            deployment = _plan(policy={"servicing": servicing}, propellant=SUPPLY)
            with self.subTest(years=years):
                self.assert_spans(deployment.planned().operating[0, 0], spans)

    def test_planned_replacement(self):
        """The planned replacement of a satellite ends its servicing."""
        schedule = DeploymentSchedule(years=10, design_life=4.2)
        deployment = _plan(
            policy={"servicing": REFUEL}, propellant=SUPPLY, schedule=schedule
        )
        history = deployment.planned()
        self.assert_spans(history.operating[0, 0], [(0, 4), (4.2, 8.2), (8.4, 10)])
        self.assertEqual(history.metrics()["refuels"], 0)


class TestRepair(_Case):
    """Test cases for satellites that are repaired."""

    def test_as_new(self):
        """A satellite is repaired with a new life, and its propellant."""
        deployment = _plan(policy={"servicing": REPAIR}, propellant=SUPPLY)
        history = _simulate(deployment, {(0, 0, 0): 3, (0, 0, 1): 3.5})
        self.assert_spans(history.operating[0, 0], [(0, 3), (3.5, 7), (7.5, 10)])
        self.assertEqual([f.cause for f in history.failures], ["life"] * 2)
        self.assertEqual(history.metrics()["repairs"], 2)
        # ... but not one that runs out, if none is refueled
        history = _simulate(deployment, {(0, 0, 0): 5})
        self.assert_spans(history.operating[0, 0], [(0, 4)])

    def test_refused(self):
        """A satellite that cannot be repaired is replaced, if the policy does."""
        for restore, spans in (
            (False, [(0, 3), (3.5, 7)]),
            (True, [(0, 3), (3.5, 7), (7.3, 10)]),
        ):
            policy = {
                "servicing": REPAIR,
                "restore": restore,
                "procurement_years": 0.2,
            }
            history = _simulate(
                _plan(policy=policy), {(0, 0, 0): 3, (0, 0, 1): 3.5}, {(0, 0, 1, 1)}
            )
            with self.subTest(restore=restore):
                self.assert_spans(history.operating[0, 0], spans)

    def test_spare(self):
        """A spare takes the place of a satellite, which is then a spare itself."""
        policy = {
            "servicing": REPAIR,
            "restore": True,
            "orbit_spares": 1,
            "drift_years": 0.2,
            "replenish": True,
        }
        deployment = _plan(policy=policy)
        history = _simulate(deployment, {(0, 0, 0): 3, (0, 0, 1): 4})
        # (and is the spare of the next that fails)
        self.assert_spans(history.operating[0, 0], [(0, 3), (3.3, 7.3), (7.6, 10)])
        self.assertEqual([r.source for r in history.restorations], ["orbit"] * 2)
        self.assertEqual(sum(l.satellites for l in history.launches), 2)
        self.assertEqual(history.metrics()["repairs"], 2)
        parked = [(0, 3.1, 1), (3.5, 7.4, 1), (7.8, 10, 1)]
        np.testing.assert_allclose(history.parked, parked, atol=1e-6)

    def test_most_services_of_spares(self):
        """A spare that was serviced the most times is not serviced again."""
        servicing = ServicingPolicy(
            refuel=False, repairable=1, travel_years=0.4, max_services=1
        )
        policy = {
            "servicing": servicing,
            "restore": True,
            "orbit_spares": 1,
            "drift_years": 0.2,
            "procurement_years": 5,
        }
        lives = {(0, 0, 0): 2, (0, 0, 1): 1, (0, 0, 2): 1, (0, 0, 3): 1}
        history = _simulate(_plan(policy=policy), lives)
        # (a second spare, each repaired once, and neither again)
        self.assert_spans(
            history.operating[0, 0], [(0, 2), (2.3, 3.3), (3.6, 4.6), (4.9, 5.9)]
        )
        self.assertEqual(history.metrics()["repairs"], 2)

    def test_resupplied_spares(self):
        """Satellites that are repaired are spares of a policy by reorder points."""
        policy = {
            "servicing": REPAIR,
            "restore": True,
            "resupply": SparesPolicy(order=1, reorder=-1),
            "drift_years": 0,
            "procurement_years": 1,
        }
        history = _simulate(_plan(1, 2, policy=policy), {(0, 0, 0): 3})
        # (it returns to its place before the spare that was ordered arrives)
        self.assert_spans(history.operating[0, 0], [(0, 3), (3.5, 10)])
        np.testing.assert_allclose(history.parked, [(4.1, 10, 1)])
        self.assertEqual([r.source for r in history.restorations], ["service"])

    def test_critical_instrument(self):
        """A satellite without a critical instrument operates until it is repaired."""
        deployment = _plan(policy={"servicing": REPAIR, "critical_instruments": ["A"]})
        failing = {("A", 0, 0, 0): 3, ("B", 0, 0, 0): 2}
        history = _simulate(deployment, instruments=failing)
        # (one that has lost them all does not)
        self.assert_spans(history.operating[0, 0], [(0, 3), (3.5, 10)])
        failing = {("A", 0, 0, 0): 3, ("B", 0, 0, 0): 30}
        history = _simulate(deployment, instruments=failing)
        self.assert_spans(history.operating[0, 0], [(0, 3.5), (3.5, 10)])
        (impaired,) = history.impairments
        self.assertEqual(impaired.instrument, "A")
        np.testing.assert_allclose((impaired.time, impaired.end), (3, 3.5), atol=1e-6)
        metrics = history.metrics()
        self.assertAlmostEqual(metrics["availability A"], 0.95)
        self.assertAlmostEqual(metrics["restoration years"], 0.5)

    def test_critical_instrument_refused(self):
        """A satellite whose instrument cannot be repaired is replaced."""
        policy = {
            "servicing": REPAIR,
            "critical_instruments": ["A"],
            "restore": True,
            "procurement_years": 0.3,
        }
        history = _simulate(
            _plan(policy=policy),
            refused={(0, 0, 0, 1)},
            instruments={("A", 0, 0, 0): 3, ("B", 0, 0, 0): 30},
        )
        self.assert_spans(history.operating[0, 0], [(0, 3.4), (3.4, 10)])
        self.assertEqual([r.source for r in history.restorations], ["production"])
        self.assertEqual(history.servicings, [])

    def test_last_instrument(self):
        """The loss of a critical instrument that was also the last is one failure."""
        deployment = _plan(
            policy={"servicing": REPAIR, "critical_instruments": ["A", "B"]}
        )
        failing = {("A", 0, 0, 0): 3, ("B", 0, 0, 0): 3}
        for refused, spans in (
            ({(0, 0, 0, 1)}, [(0, 3)]),
            (
                {(0, 0, 0, number) for number in range(2, 9)},
                [(0, 3), (3.5, 10)],
            ),
        ):
            history = _simulate(deployment, refused=refused, instruments=failing)
            with self.subTest(refused=refused):
                self.assert_spans(history.operating[0, 0], spans)
        # (but not if the satellite fails later, while it waits)
        failing = {("A", 0, 0, 0): 3, ("B", 0, 0, 0): 3.2}
        deployment = _plan(policy={"servicing": REPAIR, "critical_instruments": ["A"]})
        refused = {(0, 0, 0, number) for number in range(2, 9)}
        history = _simulate(deployment, refused=refused, instruments=failing)
        self.assert_spans(history.operating[0, 0], [(0, 3.2)])

    def test_in_transfer(self):
        """A satellite that fails as it observes on the way to its place is not
        repaired."""
        deployment = _plan(policy={"servicing": REPAIR})
        deployment.transfers = MissionTransfers()
        for arrival, repaired in ((0.5, False), (0.05, True)):
            simulation = _Simulation(deployment, FailureModel(), 0)
            simulation.end = 10
            simulation._up(0, 0, 0)
            simulation.slots[0, 0].craft.fails = 0.1
            simulation.drifting[0, 0] = 0
            simulation.history.transfers.append(
                Arrival(0, arrival, arrival, 0, 0, None)
            )
            simulation._on_fail(0.1, 0, 0, 0)
            with self.subTest(arrival=arrival):
                self.assertEqual(len(simulation.services.visits), int(repaired))

    def test_retired(self):
        """A satellite of a plane that is reconfigured is not serviced."""
        stage = Stage([1], [3.2], reconfigure=[0], transfer_years=0.1)
        deployment = _plan(2, 1, policy={"servicing": REPAIR}, stages=[stage])
        history = _simulate(deployment, {(0, 0, 0): 3})
        self.assert_spans(history.operating[0, 0], [(0, 3)])
        self.assertNotIn((1, 0), history.operating)
        self.assertEqual([item.done for item in history.servicings], [False])


class TestServicers(_Case):
    """Test cases for a number of servicers."""

    def test_queue(self):
        """Satellites wait in order for a servicer that is free."""
        servicing = ServicingPolicy(
            refuel=False,
            repairable=1,
            travel_years=0.2,
            service_years=0.1,
            turnaround_years=0.3,
            servicers=1,
        )
        lives = {(0, 0, 0): 3, (0, 1, 0): 3.1, (0, 2, 0): 3.2}
        deployment = _plan(1, 3, policy={"servicing": servicing})
        history = _simulate(deployment, lives)
        # (each takes 0.6 years of the servicer, from 3.1)
        for position, end, back in ((0, 3, 3.4), (1, 3.1, 4.0), (2, 3.2, 4.6)):
            spans = history.operating[0, position]
            self.assert_spans(spans, [(0, end), (back, 10)])
        metrics = history.metrics()
        self.assertAlmostEqual(metrics["servicer use"], 0.18, places=6)
        self.assertAlmostEqual(metrics["service years"], np.mean([0.3, 0.8, 1.3]))
        # ... and with two, only the third waits
        two = configure(servicing, servicers=2)
        history = _simulate(_plan(1, 3, policy={"servicing": two}), lives)
        begun = [item.begun for item in history.servicings]
        np.testing.assert_allclose(begun, [3.1, 3.2, 3.7])
        self.assertEqual([item.servicer for item in history.servicings], [0, 1, 0])

    def test_travel(self):
        """The travel of a servicer is that of a transfer between the satellites."""
        servicing = ServicingPolicy(
            refuel=False,
            repairable=1,
            travel_years=None,
            servicers=1,
            servicer_delta_v=60,
        )
        satellites = _satellites(3, 2, spacing=5)
        deployment = _plan(3, 2, satellites=satellites, policy={"servicing": servicing})
        lives = {(0, 0, 0): 1, (2, 1, 0): 2, (1, 0, 0): 5}
        history = _simulate(deployment, lives)
        orbits = [satellite.orbit for satellite in satellites]
        expected = [0] + [
            plan_transfer_to(source, target, START, delta_v=60).duration.total_seconds()
            / JULIAN_YEAR_S
            for source, target in ((orbits[0], orbits[5]), (orbits[5], orbits[2]))
        ]
        travel = [item.completed - item.begun for item in history.servicings]
        np.testing.assert_allclose(travel, expected, rtol=1e-6)
        self.assertGreater(travel[1], travel[2])  # (to a plane farther away)
        self.assertGreater(travel[2], 0.05)

    def test_travel_between_altitudes(self):
        """Servicers without the delta-v to reach a plane are infeasible."""
        satellites = _satellites(2, 1, altitudes=(600e3, 900e3))
        for delta_v, feasible in ((60, False), (300, True)):
            servicing = ServicingPolicy(
                refuel=False,
                repairable=1,
                travel_years=None,
                servicers=2,
                servicer_delta_v=delta_v,
            )
            options = {"satellites": satellites, "policy": {"servicing": servicing}}
            with self.subTest(delta_v=delta_v):
                if feasible:
                    deployment = _plan(2, 1, **options)
                    # (one starts in each plane)
                    history = _simulate(deployment, {(0, 0, 0): 1, (1, 0, 0): 2})
                    travel = [v.completed - v.begun for v in history.servicings]
                    self.assertEqual(travel, [0, 0])
                else:
                    with self.assertRaises(Infeasible):
                        _plan(2, 1, **options)

    def test_travel_between_planes(self):
        """Servicers that cannot travel between the planes of one altitude and
        inclination, or along a plane, are infeasible."""
        for planes, per_plane, inclination, delta_v, feasible in (
            (3, 1, 90, 100, False),
            (3, 1, 89.9, 1, False),
            (3, 1, 60, 0.01, False),
            (3, 1, 60, 60, True),
            (1, 1, 90, 100, True),
            (1, 2, 90, 100, True),
            (1, 2, 60, 1e-6, False),
        ):
            servicing = ServicingPolicy(
                refuel=False,
                repairable=1,
                travel_years=None,
                servicers=1,
                servicer_delta_v=delta_v,
            )
            satellites = _satellites(
                planes, per_plane, spacing=60, inclination=inclination
            )
            options = {"satellites": satellites, "policy": {"servicing": servicing}}
            with self.subTest(planes=planes, inclination=inclination, delta_v=delta_v):
                if feasible:
                    _plan(planes, per_plane, **options)
                else:
                    with self.assertRaises(Infeasible):
                        _plan(planes, per_plane, **options)

    def test_finite_source_queue(self):
        """The availability of satellites repaired by few servicers is that of the
        M/M/c queue of a finite source (the machine repair problem)."""
        count, rate, mean = 12, 0.5, 0.25
        for servicers in (1, 2, None):
            # the probability that each number of satellites waits for its repair
            shares = [1.0]
            for failed in range(count):
                busy = failed + 1 if servicers is None else min(failed + 1, servicers)
                shares.append(shares[-1] * (count - failed) * rate * mean / busy)
            waiting = np.dot(shares, range(count + 1)) / sum(shares)
            servicing = ServicingPolicy(
                refuel=False,
                repairable=1,
                travel_years=0,
                service_years=ExponentialDelay(mean),
                servicers=servicers,
            )
            deployment = _plan(
                1,
                count,
                policy={"servicing": servicing, "detection_years": 0},
                schedule=DeploymentSchedule(years=200),
            )
            model = FailureModel(ExponentialLifetime(rate))
            values = [
                history.metrics()["availability"]
                for history in deployment.simulate_many(model, 1, histories=12)
            ]
            error = np.std(values, ddof=1) / len(values) ** 0.5
            with self.subTest(servicers=servicers):
                self.assertLess(error, 0.008)
                expected = 1 - waiting / count
                self.assertLess(abs(np.mean(values) - expected), 4 * error)

    def test_share_repaired(self):
        """The share of failures that are repaired is that given."""
        servicing = ServicingPolicy(refuel=False, repairable=0.3, travel_years=0)
        policy = {"servicing": servicing, "restore": True, "detection_years": 0}
        deployment = _plan(2, 6, policy=policy)
        model = FailureModel(ExponentialLifetime(1))
        table = pd.DataFrame(
            [h.metrics() for h in deployment.simulate_many(model, 1, histories=20)]
        ).sum()
        share, count = table["repairs"] / table["failures"], table["failures"]
        self.assertLess(abs(share - 0.3), 4 * (0.3 * 0.7 / count) ** 0.5)

    def test_cost(self):
        """Services cost when a servicer departs, and servicers when available."""
        servicing = ServicingPolicy(
            travel_years=0.4, servicers=2, repairable=1, available_years=1
        )
        deployment = _plan(
            policy={"servicing": servicing, "anticipation_years": 1},
            propellant=SUPPLY,
        )
        operations = OperationsCost(per_repair=5, per_refuel=3, per_servicer=40)
        model = CostModel(SatelliteCost(), operations=operations)
        history = _simulate(deployment, {(0, 0, 0): 5})
        flows = [(time, amount) for time, _, amount in model.estimate(history).flows]
        # (refueled from 3 years, repaired from 5.1 years, and refueled from 8.5 years)
        np.testing.assert_allclose(flows, [(1, 80), (3, 3), (5.1, 5), (8.5, 3)])


class TestSparesRepaired(unittest.TestCase):
    """Test cases for the spares of a constellation with repairs in orbit, by the
    designs of Kim et al. (2026)."""

    SERVICING = ServicingPolicy(
        refuel=False,
        repairable=0.25,
        travel_years=ExponentialDelay(12 * WEEK),
        max_services=4,
    )

    @staticmethod
    def _costs(repair=0.6):
        launch = LaunchCost(per_launch=67)
        return SparesCost(0.5, 0.5, [launch], maneuvering=0.01, repair=repair)

    @staticmethod
    def _chain():
        return SupplyChain(
            planes=40,
            satellites_per_plane=40,
            altitude=1200e3,
            inclination=60,
            failure_rate=0.2,
            procurement_years=12 * WEEK,
            launch_wait_years=8 * WEEK,
            launch_capacity=40,
            dry_mass=150,
            specific_impulse=1200,
        )

    def test_repaired_stock(self):
        """The stock of a plane is that of its orders and repairs, drawn at random."""
        order, reorder, rate, repaired = 3, 2, 8.0, 0.6
        times, weights = np.array([0.2, 0.5]), np.array([0.7, 0.3])
        rng = np.random.default_rng(0)
        size = 200_000
        # the inventory position, of a walk from one reorder to the next
        steps = np.where(rng.random(size) < 1 / (1 + repaired), -1, 1)
        walk, positions = reorder + order, np.empty(size)
        for index, step in enumerate(steps):
            walk = walk + step if walk + step > reorder else reorder + order
            positions[index] = walk
        mean = rate * rng.choice(times, size, p=weights)
        levels = positions - rng.poisson(mean) + rng.poisson(repaired * mean)
        expected = (
            np.mean(levels > 0),
            np.maximum(levels, 0).mean(),
            np.maximum(-levels, 0).mean(),
        )
        found = _get_repaired_echelon(
            SparesPolicy(order, reorder), rate, times, weights, repaired
        )
        np.testing.assert_allclose(found, expected, rtol=0.04)
        # ... and with almost no repairs, that without any
        found = _get_repaired_echelon(
            SparesPolicy(order, reorder), rate, times, weights, 1e-9
        )
        waiting, empty = _get_backorders(order, reorder, rate, times, weights)
        self.assertAlmostEqual(found[0], 1 - empty, places=6)
        self.assertAlmostEqual(found[2], waiting, places=6)

    def test_few_repaired_of_many(self):
        """The stock of a plane with many failures in a lead time, of which few are
        repaired, is close to that without repairs."""
        policy, times, weights = SparesPolicy(5, 220), np.array([1.0]), np.array([1.0])
        waiting, empty = _get_backorders(5, 220, 200.0, times, weights)
        for repaired in (1e-12, 1e-4):
            fill, stock, shortage = _get_repaired_echelon(
                policy, 200.0, times, weights, repaired
            )
            with self.subTest(repaired=repaired):
                self.assertAlmostEqual(fill, 1 - empty, delta=0.002)
                # (the mean position, less the failures that are not repaired)
                mean = 223 + repaired / (1 - repaired) - 200 * (1 - repaired)
                self.assertAlmostEqual(stock - shortage, mean, places=6)
                self.assertAlmostEqual(shortage, waiting, delta=0.01)

    def test_warmup(self):
        """A simulation warms up until as many satellites are repaired as fail."""
        chain, policy = self._chain(), SparesPolicy(2, 2)
        lead = chain.procurement_years + chain.launch_wait_years
        self.assertAlmostEqual(get_warmup(chain, policy, 15, 2), 2 * (lead + 2))
        servicing = ServicingPolicy(refuel=False, repairable=0.3, travel_years=4)
        options = {"servicing": servicing}
        found = simulate_spares(
            chain, policy, self._costs(), years=10, runs=3, **options
        ).mean()
        expected = evaluate_spares(chain, policy, self._costs(), **options).repairs
        self.assertAlmostEqual(found["repairs"] / expected, 1, delta=0.05)

    def test_published(self):
        """The costs are those published, without repairs and with them."""
        # (the flight of a low-thrust transfer, 23 and 29 days)
        policy = SparesPolicy(4, 4, 6, 795.4e3, 10, 10, flight_years=23.1 / 365.25)
        found = evaluate_spares(self._chain(), policy, self._costs())
        self.assertAlmostEqual(found.cost, 925.1, delta=1)
        self.assertEqual(found.repairs, 0)
        policy = SparesPolicy(4, 3, 7, 700.4e3, 10, 6, flight_years=29 / 365.25)
        found = evaluate_spares(
            self._chain(), policy, self._costs(), servicing=self.SERVICING
        )
        # (the study leaves out the repaired spares beyond those ordered)
        share = found.repairs / self._chain().failures
        beyond = 0.5 * 40 * share / (1 - share)
        for name, value in (
            ("cost", 790.6 + beyond),
            ("launch", 402.4),
            ("holding", 212.6 + beyond),
            ("manufacturing", 120.1),
            ("repairing", 48.1),
        ):
            with self.subTest(name=name):
                self.assertAlmostEqual(getattr(found, name) / value, 1, delta=0.01)
        self.assertGreater(found.plane_fill_rate, 0.98)
        self.assertAlmostEqual(found.parking_fill_rate, 0.981, delta=0.002)

    def test_simulated(self):
        """A simulation agrees with the model."""
        policy = SparesPolicy(4, 3, 7, 700.4e3, 10, 6)
        options = {"servicing": self.SERVICING}
        model = evaluate_spares(self._chain(), policy, self._costs(), **options)
        found = simulate_spares(
            self._chain(), policy, self._costs(), years=10, runs=4, **options
        ).mean()
        for name, delta in (
            ("repairs", 0.03),
            ("repairing_stock", 0.04),
            ("launch", 0.05),
            ("cost", 0.04),
            ("plane_stock", 0.03),
        ):
            with self.subTest(name=name):
                ratio = found[name] / getattr(model, name)
                self.assertAlmostEqual(ratio, 1, delta=delta)

    def test_all_repaired(self):
        """A limit of the repairs of each satellite leaves some to be replaced."""
        policy = SparesPolicy(order=2, reorder=1)
        for most, share in ((0, 0), (1, 1 / 2), (3, 3 / 4)):
            servicing = ServicingPolicy(
                refuel=False, repairable=1, travel_years=0.1, max_services=most
            )
            found = evaluate_spares(
                self._chain(), policy, self._costs(), servicing=servicing
            )
            with self.subTest(most=most):
                self.assertAlmostEqual(found.repairs / self._chain().failures, share)

    def test_invalid(self):
        """Repairs that are not modeled raise errors."""
        for fields in (
            {"servicers": 1},
            {"available_years": 1},
            {"repairable": 1},
        ):
            servicing = configure(self.SERVICING, max_services=None, **fields)
            with self.subTest(fields=fields), self.assertRaises(ValueError):
                evaluate_spares(
                    self._chain(),
                    SparesPolicy(),
                    self._costs(),
                    servicing=servicing,
                )
        with self.assertRaises(ValueError):
            SparesPolicy(flight_years=-1)


if __name__ == "__main__":
    unittest.main()
