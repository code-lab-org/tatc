"""
Unit tests for the spares of missions by reorder points, from the ground or from
parking orbits (`RestorationPolicy.resupply`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timedelta, timezone

from tatc.constants import JULIAN_YEAR_S
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.sizing import get_mean_elements
from tatc.tradespace import (
    Categorical,
    Choice,
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    ExponentialDelay,
    ExponentialLifetime,
    FailureModel,
    Failures,
    Infeasible,
    Integer,
    LaunchCost,
    MissionPlan,
    Observations,
    ObservationStudy,
    RestorationPolicy,
    SatelliteCost,
    SparesCost,
    SparesPolicy,
    SupplyChain,
    Targets,
    configure,
    evaluate_spares,
    policy_space,
    spares_space,
    walker_space,
)
from tatc.tradespace.missions.mission import Capability
from tests.tradespace.missions.test_failures import _Fixed, _walker

START = datetime(2030, 1, 1, tzinfo=timezone.utc)
ALTITUDE, PARKING_ALTITUDE, INCLINATION = 1200e3, 700e3, 50.0
DIRECT = SparesPolicy(order=2, reorder=0)
PARKING = SparesPolicy(
    order=2,
    reorder=0,
    parking_orbits=2,
    parking_altitude=PARKING_ALTITUDE,
    parking_order=2,
    parking_reorder=0,
)


def _capability(planes, per_plane, inclinations=None):
    """The satellites of evenly spaced planes."""
    return Capability(
        [
            Satellite(
                name=f"satellite {plane}-{position}",
                orbit=CircularOrbit(
                    altitude=ALTITUDE,
                    inclination=(
                        INCLINATION if inclinations is None else inclinations[plane]
                    ),
                    epoch=START,
                    right_ascension_ascending_node=360 / planes * plane,
                    true_anomaly=360 / per_plane * position,
                ),
                instruments=[Instrument(name="imager", field_of_regard=90)],
            )
            for plane in range(planes)
            for position in range(per_plane)
        ],
        None,
        lambda *args, **kwargs: {},
    )


def _plan(spares, planes=2, per_plane=4, years=10, schedule=None, **fields):
    """The deployment of planes with a policy of spares by reorder points."""
    return DeploymentSchedule(years=years, **(schedule or {})).plan(
        _walker(planes, per_plane),
        policy=RestorationPolicy(**{"resupply": spares, **fields}),
        capability=_capability(planes, per_plane),
    )


class TestPolicy(unittest.TestCase):
    def test_spares_of_planes(self):
        """Planes are launched with the most spares of the policy."""
        policy = RestorationPolicy(resupply=SparesPolicy(order=3, reorder=1))
        self.assertEqual(policy.orbit_spares_of(None), 4)
        self.assertEqual(policy.resupply_of(None).order, 3)
        by_type = RestorationPolicy(
            resupply={"a": SparesPolicy(2, -1), "b": SparesPolicy(1, -2)}
        )
        self.assertEqual(by_type.orbit_spares_of("a"), 1)
        self.assertEqual(by_type.orbit_spares_of("b"), 0)
        with self.assertRaises(ValueError):
            by_type.orbit_spares_of("c")
        self.assertIsNone(RestorationPolicy().resupply_of(None))

    def test_invalid(self):
        """Reorder points replace the numbers of spares, and restore failures."""
        with self.assertRaises(ValueError):
            RestorationPolicy(restore=False, resupply=DIRECT)
        for fields in ({"orbit_spares": 1}, {"ground_spares": 1}, {"replenish": True}):
            with self.assertRaises(ValueError):
                RestorationPolicy(resupply=DIRECT, **fields)
        with self.assertRaises(TypeError):
            RestorationPolicy(resupply=2)

    def test_plan_checks_orders(self):
        """Orders fit a launch, and planes order before they are empty."""
        with self.assertRaises(Infeasible):
            _plan(SparesPolicy(order=5), schedule={"launch_capacity": 4})
        with self.assertRaises(Infeasible):  # of 2 orders of 2
            _plan(PARKING, schedule={"launch_capacity": 3})
        with self.assertRaises(ValueError):
            _plan(SparesPolicy(order=5, reorder=-4))

    def test_plan_checks_orbits(self):
        """Parking orbits need planes of one inclination, and to drift."""
        schedule, policy = DeploymentSchedule(years=5), RestorationPolicy(
            resupply=PARKING
        )
        with self.assertRaises(ValueError):
            schedule.plan(_walker(2, 4), policy=policy)
        names = Capability(list("abcdefgh"), None, lambda *args, **kwargs: {})
        with self.assertRaises(ValueError):
            schedule.plan(_walker(2, 4), policy=policy, capability=names)
        with self.assertRaises(ValueError):
            schedule.plan(_walker(2, 4), policy=policy, capability=_capability(3, 4))
        with self.assertRaises(ValueError):
            schedule.plan(
                _walker(2, 4),
                policy=policy,
                capability=_capability(2, 4, [INCLINATION, 60]),
            )
        with self.assertRaises(Infeasible):
            _plan(configure(PARKING, parking_altitude=ALTITUDE))

    def test_space(self):
        """A group of a design space configures the spares of a policy."""
        space = DesignSpace(
            policy=policy_space(
                resupply=spares_space(
                    order=2,
                    reorder=Integer(0, 1),
                    parking_orbits=0,
                    parking_altitude=None,
                    parking_order=1,
                    parking_reorder=1,
                )
            )
        )
        designs = list(space.enumerate())
        self.assertEqual([d.policy.restore for d in designs], [True, True])
        base = RestorationPolicy(resupply=SparesPolicy(), detection_years=0.2)
        policies = [configure(base, design.policy) for design in designs]
        self.assertEqual([p.resupply.reorder for p in policies], [0, 1])
        self.assertEqual(policies[0].resupply, SparesPolicy(2, 0, 0, None, 1, 1))
        self.assertEqual(policies[0].detection_years, 0.2)
        plan = MissionPlan(DeploymentSchedule(years=5))
        # pylint: disable-next=protected-access
        self.assertEqual(plan._policy_of(designs[1]).resupply.reorder, 1)

    def test_space_of_choice(self):
        """A choice may have no spares by reorder points."""
        space = DesignSpace(
            policy=policy_space(
                resupply=Choice(
                    none=None,
                    some=spares_space(
                        order=Categorical([1, 2]),
                        reorder=0,
                        parking_orbits=0,
                        parking_altitude=None,
                        parking_order=1,
                        parking_reorder=0,
                    ),
                )
            )
        )
        plan = MissionPlan(DeploymentSchedule(years=5))
        policies = [
            plan._policy_of(design)  # pylint: disable=protected-access
            for design in space.enumerate()
        ]
        found = {
            (p.restore, None if p.resupply is None else p.resupply.order)
            for p in policies
        }
        self.assertEqual(found, {(False, None), (True, None), (True, 1), (True, 2)})


class TestDirect(unittest.TestCase):
    """Spares of planes ordered from the ground."""

    def test_orders_at_the_reorder_point(self):
        """A plane orders once its spares fall to the reorder point."""
        # the first satellites of a plane fail after a year, in both planes
        deployment = _plan(
            DIRECT,
            per_plane=1,
            detection_years=0.1,
            drift_years=0.2,
            procurement_years=0.5,
        )
        self.assertEqual([p.orbit_spares for p in deployment.planes], [2, 2])
        history = deployment.simulate(FailureModel(_Fixed(1.0)), 0)
        restored = [r.restored for r in history.restorations if r.plane == 0]
        # (each from the spares of its plane: known after 0.1, in place 0.2 later)
        for index, time in enumerate(restored):
            self.assertAlmostEqual(time, 1.3 * (index + 1))
        orders = [
            launch.time
            for launch in history.launches
            if launch.purpose == "spare" and launch.plane == 0
        ]
        # every second failure leaves none, which orders two, 0.5 years later
        expected = [1.1 + 1.3 * k + 0.5 for k in range(1, 7, 2)]
        for time, other in zip(orders, expected, strict=True):
            self.assertAlmostEqual(time, other)
        self.assertEqual(
            {l.satellites for l in history.launches if l.purpose == "spare"}, {2}
        )
        self.assertEqual({r.source for r in history.restorations}, {"orbit"})
        self.assertNotIn("resupplies", history.metrics())

    def test_failures_wait(self):
        """With a negative reorder point, failures wait for the spares ordered."""
        history = _plan(
            SparesPolicy(order=2, reorder=-1),
            planes=1,
            per_plane=2,
            detection_years=0.0,
            drift_years=0.0,
            procurement_years=0.5,
            years=2.7,
        ).simulate(FailureModel(_Fixed(1.0)), 0)
        # two fail after a year, and the plane has one spare: the other waits
        times = [r.restored for r in history.restorations]
        # (that of the last would arrive after the end, and is not ordered)
        for time, expected in zip(times, [1.0, 1.5, 2.0], strict=True):
            self.assertAlmostEqual(time, expected)
        parked = sum(
            (stop - start) * count
            for start, stop, count in history.parked
            if stop <= 2 + 1e-9
        )
        # one to the first failure, and from 1.5 to 2
        self.assertAlmostEqual(parked, 1.5)

    def test_lost_launches_are_ordered_again(self):
        """An order lost in a launch is ordered again once it is known."""
        model = FailureModel(
            _Fixed(1.0), launch=0.5, launch_delay_years=ExponentialDelay(0.05)
        )
        lost = 0
        for seed in range(20):
            deployment = _plan(DIRECT, procurement_years=0.1, planes=2)
            history = deployment.simulate(model, seed)
            spares = [l for l in history.launches if l.purpose == "spare"]
            lost += sum(launch.failed for launch in spares)
            self.assertTrue(all(l.satellites % 2 == 0 for l in spares))
            failed = len([f for f in history.failures if f.time < 9])
            self.assertGreater(len(history.restorations), 0.3 * failed)
        self.assertGreater(lost, 20)

    def test_agrees_with_the_model(self):
        """The satellites missing are those of the analytic model."""
        rate, wait = 0.1, 0.1
        policy = SparesPolicy(order=2, reorder=0)
        chain = SupplyChain(
            planes=20,
            satellites_per_plane=20,
            altitude=ALTITUDE,
            inclination=INCLINATION,
            failure_rate=rate,
            procurement_years=wait,
            launch_wait_years=wait,
            launch_capacity=10,
        )
        expected = evaluate_spares(chain, policy, SparesCost(1, 1)).availability
        deployment = _plan(
            policy,
            planes=20,
            per_plane=20,
            years=25,
            detection_years=0.0,
            drift_years=0.0,
            procurement_years=wait,
        )
        model = FailureModel(
            ExponentialLifetime(rate), launch_delay_years=ExponentialDelay(wait)
        )
        # once deployed (late) and in steady state
        missing = 1.0
        for seed in range(6):
            history = deployment.simulate(model, seed)
            start = history.begin + 3
            missing -= sum(
                max(stop - max(begin, start), 0)
                for spans in history.operating.values()
                for begin, stop in spans
            ) / (6 * 400 * (history.end - start))
        self.assertAlmostEqual(missing / (1 - expected), 1, delta=0.1)


class TestParking(unittest.TestCase):
    """Spares of planes ordered from parking orbits."""

    MODEL = FailureModel(
        ExponentialLifetime(0.3), launch_delay_years=ExponentialDelay(0.1)
    )

    def test_orders_from_the_ground(self):
        """Launches are of whole orders of the parking orbits, from the first launch."""
        for reserve in (True, False):
            deployment = _plan(configure(PARKING, reserve=reserve))
            self.assertEqual(len(deployment.parking), 2)
            history = deployment.simulate(self.MODEL, 1)
            launches = [l for l in history.launches if l.parking is not None]
            self.assertEqual({l.satellites for l in launches}, {4})
            self.assertEqual({l.parking for l in launches}, {0, 1})
            self.assertEqual({l.purpose for l in launches}, {"spare"})
            self.assertEqual(
                [l for l in history.launches if l.purpose != "deployment"], launches
            )
            metrics = history.metrics()
            self.assertEqual(metrics["resupplies"], len(history.resupplies))
            self.assertGreater(metrics["resupplies"], 2)
            self.assertTrue(0 < metrics["parking outage"] < 1)
            self.assertEqual({r.satellites for r in history.resupplies}, {2})

    def test_conserves_spares(self):
        """Every spare launched is in orbit, or took the place of a satellite."""
        for reserve in (True, False):
            history = _plan(
                configure(PARKING, reserve=reserve), drift_years=0.0
            ).simulate(self.MODEL, 2)
            launched = sum(
                launch.satellites for launch in history.launches if not launch.failed
            )
            end = history.end - 1e-9
            operating = [spans[-1][1] >= end for spans in history.operating.values()]
            waiting = sum(
                count
                for start, stop, count in history.parked + history.transits
                if start < end <= stop
            )
            failed = sum(f.cause == "life" for f in history.failures)
            self.assertEqual(launched, sum(operating) + waiting + failed)

    def test_sends_spares_when_in_line(self):
        """Spares leave a parking orbit when its orbit plane is that of theirs."""
        for reserve in (True, False):
            deployment = _plan(configure(PARKING, reserve=reserve), planes=3, years=6)
            history = deployment.simulate(self.MODEL, 3)
            self.assertGreater(len(history.resupplies), 5)
            for item in history.resupplies:
                orbit = deployment.parking[item.parking]
                leaves = item.arrival - orbit.flights[item.plane]
                self.assertGreaterEqual(leaves, item.time - 1e-9)
                if not reserve:
                    self.assertAlmostEqual(leaves, item.time)
                time = START + timedelta(
                    seconds=(leaves - deployment.begin) * JULIAN_YEAR_S
                )
                # the parking orbits from the first plane, half a turn apart
                nodes = [
                    get_mean_elements(
                        CircularOrbit(
                            altitude=altitude,
                            inclination=INCLINATION,
                            epoch=START,
                            right_ascension_ascending_node=node,
                        ),
                        time,
                    ).ra_of_asc_node
                    for altitude, node in (
                        (PARKING_ALTITUDE, 180.0 * item.parking),
                        (ALTITUDE, 120.0 * item.plane),
                    )
                ]
                self.assertLess(abs(math.remainder(nodes[0] - nodes[1], 360)), 3.0)

    def test_first_epoch(self):
        """The orbits of satellites with other epochs are taken at the first launch."""
        capability = _capability(2, 4)
        later = START + timedelta(days=30)
        for satellite in capability.satellites[4:]:
            orbit = satellite.orbit
            moved = get_mean_elements(orbit, later)
            satellite.orbit = orbit.model_copy(
                update={
                    "epoch": later,
                    "right_ascension_ascending_node": moved.ra_of_asc_node,
                }
            )
        plan = DeploymentSchedule(years=5).plan
        policy = RestorationPolicy(resupply=PARKING)
        found = [
            plan(_walker(2, 4), policy=policy, capability=item).parking[1].offsets
            for item in (_capability(2, 4), capability)
        ]
        for plane in (0, 1):
            difference = found[0][plane] - found[1][plane]
            self.assertLess(
                abs(math.degrees(math.remainder(difference, 2 * math.pi))), 0.5
            )

    def test_reserved_spares_reorder_sooner(self):
        """Parking orbits that reserve spares leave fewer satellites missing."""
        policy = configure(PARKING, parking_orbits=1, parking_order=3)
        found = []
        for reserve in (True, False):
            deployment = _plan(configure(policy, reserve=reserve), planes=6, years=20)
            histories = [deployment.simulate(self.MODEL, k) for k in range(4)]
            found.append(sum(h.metrics()["availability"] for h in histories))
        self.assertGreater(found[0], found[1])

    def test_by_type(self):
        """Each type of satellite has its own policy, and parking orbits."""
        sizes = _capability(2, 4)
        deployment = DeploymentSchedule(years=8).plan(
            {"a": _walker(1, 4), "b": _walker(1, 4)},
            policy=RestorationPolicy(resupply={"a": DIRECT, "b": PARKING}),
            capability=sizes,
        )
        self.assertEqual([item.kind for item in deployment.parking], ["b", "b"])
        history = deployment.simulate(self.MODEL, 1)
        spares = [l for l in history.launches if l.purpose == "spare"]
        self.assertEqual(
            {(l.kind, l.plane, l.parking is None) for l in spares},
            {("a", 0, True), ("b", 1, False)},
        )
        self.assertEqual({item.plane for item in history.resupplies}, {1})

    def test_repeats(self):
        """The same seed gives the same history."""
        deployment = _plan(PARKING)
        histories = [deployment.simulate(self.MODEL, 5) for _ in range(2)]
        self.assertEqual(histories[0].resupplies, histories[1].resupplies)
        self.assertEqual(histories[0].launches, histories[1].launches)


class TestStudy(unittest.TestCase):
    """Studies of the coverage and cost of spares."""

    def test_study(self):
        """A study has the coverage of constellations with a policy of its designs."""
        points = generate_points_fibonacci_lattice(4e6)
        study = ObservationStudy(
            DesignSpace(
                layout=walker_space(
                    inclination=INCLINATION, planes=2, per_plane=4, relative_spacing=0
                ),
                policy=policy_space(
                    restore=True,
                    resupply=spares_space(
                        order=1,
                        reorder=Integer(-1, 1),
                        parking_orbits=1,
                        parking_altitude=PARKING_ALTITUDE,
                        parking_order=4,
                        parking_reorder=1,
                    ),
                ),
                seed=0,
            ),
            lambda design: _capability(2, 4).satellites,
            Observations(
                Targets(lambda seed: points, seed=0), START, timedelta(hours=6)
            ),
            lambda observations: {"observed": float(len(observations))},
            layout="layout",
            plan=MissionPlan(
                DeploymentSchedule(years=8),
                CostModel(
                    SatelliteCost(first_unit=1.0),
                    LaunchCost(per_launch=5.0),
                ),
            ),
            failures=Failures(
                FailureModel(ExponentialLifetime(0.2)), seed="seed", histories=6
            ),
        )
        results = study.run(study.space.enumerate())
        self.assertTrue(results["feasible"].all())
        observed = list(results["observed mission"])
        self.assertEqual(observed, sorted(observed))
        self.assertLess(observed[0], observed[2])
        self.assertTrue((results["resupplies"] > 0).all())
        self.assertTrue((results["cost"] > 8).all())


if __name__ == "__main__":
    unittest.main()
