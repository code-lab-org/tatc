"""
Unit tests for the spares of missions by reorder points, from the ground or from
parking orbits (`RestorationPolicy.resupply`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from collections.abc import Iterator
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from unittest import mock

from tatc.constants import EARTH_MEAN_RADIUS, JULIAN_YEAR_S
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import CircularOrbit, Instrument, KeplerianOrbit, Satellite
from tatc.sizing import get_mean_elements
from tatc.tradespace import (
    Categorical,
    Choice,
    CostModel,
    DeploymentSchedule,
    Derived,
    DesignSpace,
    ExponentialDelay,
    ExponentialLifetime,
    FailureModel,
    Failures,
    Fixed,
    Infeasible,
    Integer,
    JointResupply,
    JointSparesPolicy,
    JointSupplyChain,
    LaunchCost,
    MissionPlan,
    Observations,
    ObservationStudy,
    RestorationPolicy,
    SatelliteCost,
    SparesCost,
    SparesPolicy,
    Stage,
    SupplyChain,
    Targets,
    configure,
    evaluate_spares,
    policy_space,
    simulate_joint_spares,
    spares_space,
    walker_space,
)
from tatc.tradespace.missions.events import count_launches
from tatc.tradespace.missions.mission import Capability
from tatc.tradespace.missions.resupply import fill_launch
from tatc.tradespace.missions.simulation._launches import Launches
from tatc.tradespace.missions.simulation._stocks import Stocks
from tatc.utils.orbital import compute_j2_raan_rate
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


@dataclass(frozen=True)
class _Listed(_Fixed):
    """Lives in turn, and then ones longer than a mission."""

    years: Iterator[float]

    def from_uniform(self, uniform):
        return next(self.years, 99.0)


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

    def test_plan_checks_eccentricity(self):
        """Parking orbits need planes of near-circular orbits, whose eccentricity
        counts in their drift."""
        drifts = []
        for eccentricity in (0.0, 0.009, 0.1):
            capability = _capability(2, 4)
            for satellite in capability.satellites:
                satellite.orbit = KeplerianOrbit(
                    semimajor_axis=EARTH_MEAN_RADIUS + ALTITUDE,
                    inclination=INCLINATION,
                    eccentricity=eccentricity,
                    epoch=START,
                    right_ascension_ascending_node=(
                        satellite.orbit.right_ascension_ascending_node
                    ),
                )
            arguments = {
                "policy": RestorationPolicy(resupply=PARKING),
                "capability": capability,
            }
            if eccentricity > 0.01:
                with self.assertRaises(ValueError):
                    DeploymentSchedule(years=5).plan(_walker(2, 4), **arguments)
                continue
            plan = DeploymentSchedule(years=5).plan(_walker(2, 4), **arguments)
            drifts.append(plan.parking[0].drifts[0])
        # (planes drift sooner by 1 / (1 - e^2)^2, so parking orbits by less)
        plane = math.radians(
            compute_j2_raan_rate(EARTH_MEAN_RADIUS + ALTITUDE, INCLINATION, 0.0)
        )
        self.assertAlmostEqual(
            (drifts[0] - drifts[1]) / (plane * JULIAN_YEAR_S * 2 * 0.009**2),
            1,
            places=3,
        )

    def test_type_without_satellites(self):
        """A type of a design without satellites has no parking orbits."""
        deployment = DeploymentSchedule(years=5).plan(
            {"a": _walker(1, 4), "b": []},
            policy=RestorationPolicy(resupply=PARKING),
            capability=_capability(1, 4),
        )
        self.assertEqual({item.kind for item in deployment.parking}, {"a"})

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

    def test_space_without_base(self):
        """A group configures the default spares of a base policy without any."""
        (design,) = DesignSpace(
            policy=policy_space(restore=True, resupply=DesignSpace(order=2, reorder=1))
        ).enumerate()
        policy = configure(RestorationPolicy(detection_years=0.2), design.policy)
        self.assertEqual(policy.resupply, SparesPolicy(2, 1))
        self.assertEqual(policy.detection_years, 0.2)

    def test_space_by_type(self):
        """Groups by type configure the spares of each type of satellite."""
        space = DesignSpace(
            policy=policy_space(
                restore=True,
                resupply=DesignSpace(
                    a=DesignSpace(order=Integer(1, 2)),
                    b=Choice(given=SparesPolicy(3, 1), group=DesignSpace(reorder=2)),
                ),
            )
        )
        expected = {
            (a, b)
            for a in (SparesPolicy(1), SparesPolicy(2))
            for b in (SparesPolicy(3, 1), SparesPolicy(reorder=2))
        }
        plan = MissionPlan(DeploymentSchedule(years=5))
        found = set()
        for design in space.enumerate():
            policy = plan._policy_of(design)  # pylint: disable=protected-access
            self.assertEqual(set(policy.resupply), {"a", "b"})
            found.add((policy.resupply_of("a"), policy.resupply_of("b")))
        self.assertEqual(found, expected)
        # from the base of each type, or of every type
        design = space.enumerate()[0]
        for base in (SparesPolicy(reorder=-1), {"a": SparesPolicy(reorder=-1)}):
            policy = configure(RestorationPolicy(resupply=base), design.policy)
            self.assertEqual(policy.resupply_of("a").reorder, -1)
        (design,) = DesignSpace(resupply=DesignSpace(order=2)).enumerate()
        base = {"a": SparesPolicy(reorder=1), "b": SparesPolicy(reorder=2)}
        self.assertEqual(
            configure(RestorationPolicy(resupply=base), design).resupply,
            {"a": SparesPolicy(2, 1), "b": SparesPolicy(2, 2)},
        )
        (design,) = DesignSpace(resupply=DesignSpace(oder=2)).enumerate()
        with self.assertRaises(TypeError):  # neither a field nor a policy of a type
            configure(RestorationPolicy(), design)

    def test_space_of_policies(self):
        """A choice may be of given policies."""
        space = DesignSpace(
            policy=policy_space(
                restore=True, resupply=Choice(none=None, some=SparesPolicy(3, 1))
            )
        )
        found = [
            configure(RestorationPolicy(), design.policy).resupply
            for design in space.enumerate()
        ]
        self.assertCountEqual(found, [None, SparesPolicy(3, 1)])

    def test_space_excludes_other_spares(self):
        """A space has no policies of reorder points with other spares."""
        space = DesignSpace(
            policy=policy_space(
                orbit_spares=Integer(0, 1),
                ground_spares=Integer(0, 1),
                replenish=Categorical([False, True]),
                resupply=Choice(none=None, some=SparesPolicy(3, 1)),
            )
        )
        policies = [
            configure(RestorationPolicy(), design.policy)
            for design in space.enumerate()
        ]
        self.assertEqual(sum(p.resupply is not None for p in policies), 1)
        # (8 that restore, and 2 that do not, without spares)
        self.assertEqual(sum(p.resupply is None for p in policies), 10)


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

    def test_losses_are_known_later(self):
        """Spares lost in a launch are not ordered again before that is known, by a
        plane or by a parking orbit."""
        parking = configure(
            PARKING, order=1, parking_orbits=1, parking_order=1, parking_reorder=0
        )
        # after the launch of the plane (and one to its parking orbit, if any), the
        # next is lost at 1.5, which is known at 2: another satellite fails meanwhile
        for policy, flown in ((SparesPolicy(1, 0), 1), (parking, 2)):
            results = iter([False] * flown + [True])
            deployment = _plan(
                policy, planes=1, per_plane=2, years=2.1, detection_years=0.5
            )
            with mock.patch.object(
                Launches, "fails", lambda *_, r=results: next(r, False)
            ):
                history = deployment.simulate(
                    FailureModel(_Listed(iter([1.0, 1.3])), launch=0.5), 0
                )
            launches = [l for l in history.launches if l.time > 1]
            self.assertEqual([l.failed for l in launches], [True, False, False])
            self.assertEqual([l.satellites for l in launches], [1, 1, 1])
            for launch, time in zip(launches, (1.5, 1.8, 2.0)):
                self.assertAlmostEqual(launch.time, time)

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

    def test_ages_by_type(self):
        """The spares of a parking orbit age as satellites of its type do."""
        for aged, other in (("a", "b"), ("b", "a")):
            with self.subTest(aged=aged):
                deployment = DeploymentSchedule(years=15).plan(
                    {"a": _walker(2, 2), "b": _walker(1, 4)},
                    policy=RestorationPolicy(resupply=PARKING),
                    capability=_capability(2, 4),
                )
                model = FailureModel(
                    ExponentialLifetime(0.3), spare_aging={aged: 1.0, other: 0.0}
                )
                history = deployment.simulate(model, 1)
                # (each has two parking orbits, and only those of one type lose spares)
                kinds = [item.kind for item in deployment.parking]
                planes = {
                    plane for _, plane in history.spare_failures if plane is not None
                }
                self.assertTrue(
                    all(deployment.planes[plane].kind == aged for plane in planes)
                )
                lost = {kind: 0 for kind in kinds}
                for launch in history.launches:
                    if launch.parking is not None:
                        lost[launch.kind] += launch.satellites
                for item in history.resupplies:
                    lost[kinds[item.parking]] -= item.satellites
                for parking, kind in enumerate(kinds):
                    lost[kind] -= [n for *_, k, n in history.stocks if k == parking][-1]
                self.assertGreater(lost[aged], 2)
                self.assertEqual(lost[other], 0)

    def test_retired_planes(self):
        """Spares on their way to a plane that is retired meanwhile are not stored."""
        policy = configure(PARKING, parking_orbits=1)
        late = 0
        for seed in range(12):
            deployment = DeploymentSchedule(years=10).plan(
                _walker(3, 4),
                policy=RestorationPolicy(resupply=policy),
                capability=_capability(3, 4),
                stages=[Stage([2], 5.0, reconfigure=[0])],
            )
            history = deployment.simulate(self.MODEL, seed)
            arrivals = {
                item.arrival
                for item in history.resupplies
                if item.plane == 0 and item.arrival > deployment.begin + 5
            }
            late += len(arrivals)
            self.assertTrue(arrivals.isdisjoint(start for start, *_ in history.parked))
        self.assertGreater(late, 0)

    def test_starts_with_its_type(self):
        """A parking orbit orders spares once satellites of its type are launched."""

        def simulate(decides):
            deployment = DeploymentSchedule(years=8).plan(
                {"a": _walker(1, 4), "b": _walker(1, 4)},
                policy=RestorationPolicy(resupply={"a": DIRECT, "b": PARKING}),
                capability=_capability(2, 4),
                stages=[Stage([1], 3.0, lambda decision: decides)],
            )
            return deployment.simulate(FailureModel(), 0)

        history = simulate(False)
        self.assertEqual({launch.kind for launch in history.launches}, {"a"})
        self.assertEqual(history.stocks, [])
        history = simulate(True)
        launches = [l for l in history.launches if l.parking is not None]
        self.assertEqual([l.time for l in launches], [3.0, 3.0])
        self.assertEqual(min(start for start, *_ in history.stocks), 3.0)
        self.assertEqual(history.metrics()["parking outage"], 0)

    def test_repeats(self):
        """The same seed gives the same history."""
        deployment = _plan(PARKING)
        histories = [deployment.simulate(self.MODEL, 5) for _ in range(2)]
        self.assertEqual(histories[0].resupplies, histories[1].resupplies)
        self.assertEqual(histories[0].launches, histories[1].launches)


class TestJoint(unittest.TestCase):
    """Types of satellite whose spares share launches and parking orbits."""

    MODEL = FailureModel(
        ExponentialLifetime(0.3), launch=0.1, launch_delay_years=ExponentialDelay(0.1)
    )
    POLICY = JointSparesPolicy(
        orders=[2, 1],
        reorders=[0, 1],
        parking_levels=[3, 5],
        launch_slots=7,
        parking_altitude=PARKING_ALTITUDE,
        parking_orbits=2,
    )
    RESUPPLY = JointResupply(POLICY, ["a", "b"], launch_capacity=8, sizes=[1, 2])

    def _deploy(self, resupply=RESUPPLY, inclinations=None, stages=(), **fields):
        """Two planes of a type and one of another."""
        return DeploymentSchedule(years=12).plan(
            {"a": _walker(2, 4), "b": _walker(1, 4)},
            policy=RestorationPolicy(resupply=resupply, **fields),
            stages=stages,
            capability=_capability(3, 4, inclinations),
        )

    def test_shares_launches(self):
        """Each launch carries what a parking orbit lacks of both types, and is one."""
        deployment = self._deploy()
        self.assertEqual([p.kind for p in deployment.parking], ["a", "a", "b", "b"])
        self.assertEqual([p.orbit for p in deployment.parking], [0, 1, 0, 1])
        for one, other in zip(deployment.parking[:2], deployment.parking[2:]):
            # (their planes are 120 degrees apart)
            for plane, angle in {**one.offsets, **other.offsets}.items():
                turn = one.offsets[0] - angle - math.radians(120 * plane)
                self.assertAlmostEqual(math.remainder(turn, 2 * math.pi), 0)
        mixed = 0
        for seed in range(4):
            history = deployment.simulate(self.MODEL, seed)
            loads = {}
            for launch in history.launches:
                if launch.purpose == "spare":
                    self.assertEqual(
                        deployment.parking[launch.parking].kind, launch.kind
                    )
                    alone = launch.parking if launch.vehicle is None else None
                    key = launch.time, launch.vehicle, alone
                    loads.setdefault(key, []).append(launch)
            for (time, vehicle, _), launches in loads.items():
                slots = sum(l.satellites * (1 + (l.kind == "b")) for l in launches)
                self.assertLessEqual(slots, 8)
                if time > deployment.begin:
                    self.assertGreaterEqual(slots, 5)  # (7, less an order of 2)
                self.assertEqual(vehicle is None, len(launches) == 1)
                self.assertEqual(len({l.failed for l in launches}), 1)
                orbits = {deployment.parking[l.parking].orbit for l in launches}
                self.assertEqual(len(orbits), 1)
                mixed += len(launches) == 2
            spares = [l for l in history.launches if l.purpose == "spare"]
            self.assertEqual(count_launches(spares), len(loads))
        self.assertGreater(mixed, 5)

    def test_first_spares(self):
        """The first spares of the types launched together share launches, also if they
        need several."""
        resupply = configure(self.RESUPPLY, launch_capacity=7)
        history = self._deploy(resupply).simulate(FailureModel(), 0)
        first = [l for l in history.launches if l.purpose == "spare"]
        self.assertEqual({l.time for l in first}, {history.begin})
        # (levels of 3 orders of 2 slots and 5 of 2: two launches of 6 slots or more)
        self.assertEqual(count_launches(first), 4)
        held = [n for *_, n in history.stocks[-4:]]
        self.assertEqual(sum(l.satellites for l in first), sum(held))
        self.assertTrue(all(n > 0 for n in held))

    def test_conserves_spares(self):
        """Every satellite of a type launched is in orbit, or failed."""
        for aging in (0.0, 0.5):
            model = configure(self.MODEL, spare_aging=aging)
            deployment = self._deploy(drift_years=0.0)
            for seed in range(3):
                history = deployment.simulate(model, seed)
                end = history.end - 1e-9
                count = sum(l.satellites for l in history.launches if not l.failed)
                count -= sum(s[-1][1] >= end for s in history.operating.values() if s)
                count -= sum(
                    number
                    for start, stop, number in history.parked + history.transits
                    if start < end <= stop
                )
                count -= sum(f.cause == "life" for f in history.failures)
                self.assertEqual(count, len(history.spare_failures or ()))
                for item in history.resupplies:
                    self.assertEqual(
                        deployment.parking[item.parking].kind,
                        deployment.planes[item.plane].kind,
                    )

    def test_one_type(self):
        """One type has the missions of a policy of its own, whose launches are as
        large."""
        own = configure(PARKING, parking_reorder=1)
        joint = JointResupply(
            JointSparesPolicy([2], [0], [3], 4, PARKING_ALTITUDE, 2), ["a"], 4
        )
        deployments = [
            DeploymentSchedule(years=10, launch_capacity=4).plan(
                {"a": _walker(2, 4)},
                policy=RestorationPolicy(resupply=resupply),
                capability=_capability(2, 4),
            )
            for resupply in (own, joint)
        ]
        for seed in range(4):
            histories = [d.simulate(self.MODEL, seed) for d in deployments]
            for name in ("launches", "resupplies", "stocks", "operating"):
                self.assertEqual(*(getattr(history, name) for history in histories))

    def test_starts_with_its_type(self):
        """A parking orbit lacks nothing of a type until it is launched."""
        stages = [Stage([2], 3.0)]
        history = self._deploy(stages=stages).simulate(FailureModel(), 0)
        begin = history.begin
        spares = [l for l in history.launches if l.purpose == "spare"]
        before = [l for l in spares if l.time < begin + 3]
        self.assertEqual({l.kind for l in before}, set())  # (6 slots are too few)
        self.assertEqual({l.kind for l in spares}, {"a", "b"})
        history = self._deploy(stages=[Stage([2], 3.0, lambda _: False)]).simulate(
            self.MODEL, 0
        )
        self.assertEqual({l.kind for l in history.launches}, {"a"})
        self.assertIn("spare", {l.purpose for l in history.launches})

    def test_retired_planes(self):
        """An order of a plane that is retired meanwhile leaves a parking orbit with more
        than its level, which takes nothing from what other types lack or ordered."""
        resupply = JointResupply(
            JointSparesPolicy([2, 1], [0, 1], [3, 8], 5, PARKING_ALTITUDE),
            ["a", "b"],
            launch_capacity=8,
        )
        deployment = DeploymentSchedule(years=15).plan(
            {"a": _walker(3, 4), "b": _walker(1, 4)},
            policy=RestorationPolicy(
                resupply=resupply, procurement_years=2.0, detection_years=0.0
            ),
            stages=[Stage([2], 6.0, reconfigure=[0, 1])],
            capability=_capability(4, 4),
        )
        above = []
        order = Stocks._order_joint  # pylint: disable=protected-access

        def watch(stocks, time, last):
            # pylint: disable=protected-access
            levels = [resupply.level_of(item.kind) for item in stocks.parking]
            above.extend(
                stocks._position(k) > level
                for k, level in enumerate(levels)
                if stocks.parked.since[k] is not None
            )
            before = list(stocks.coming)
            (orbit,) = stocks.simulation.parking[:1]
            launched = len(stocks.simulation.bookings.open.get(orbit, ()))
            order(stocks, time, last)
            change = [b - a for a, b in zip(before, stocks.coming)]
            bookings = stocks.simulation.bookings.open.get(orbit, ())
            loads = [item.loads for item in list(bookings)[launched:]]
            for k, item in enumerate(stocks.parking):
                count = sum(load.get(k, 0) for load in loads)
                self.assertEqual(change[k] * item.policy.order, count)

        with mock.patch.object(Stocks, "_order_joint", watch):
            # (in which it has more as the other type orders a launch)
            for seed in (1, 11, 22):
                deployment.simulate(FailureModel(ExponentialLifetime(0.6)), seed)
        self.assertGreater(sum(above), 0)

    def test_types_without_satellites(self):
        """The types that a deployment has fill its launches without the others."""

        def deploy(resupply):
            return DeploymentSchedule(years=12).plan(
                {"a": _walker(2, 4)},
                policy=RestorationPolicy(resupply=resupply),
                capability=_capability(2, 4),
            )

        with self.assertRaisesRegex(Infeasible, "at most 6 slots") as caught:
            deploy(self.RESUPPLY)
        self.assertEqual(caught.exception.violation, 1)
        # (also if an order of the other would be a launch of its own)
        policy = configure(self.POLICY, launch_slots=6)
        history = deploy(
            configure(self.RESUPPLY, policy=policy, sizes=(1, 9))
        ).simulate(FailureModel(), 0)
        spares = [l for l in history.launches if l.purpose == "spare"]
        self.assertEqual([l.satellites for l in spares], [6, 6])
        self.assertEqual({l.time for l in spares}, {history.begin})

    def test_shares_the_cost_of_a_launch(self):
        """Each type pays for the slots that it fills of a launch, so that the growth of
        its costs applies to them."""
        history = self._deploy().simulate(self.MODEL, 1)
        launches = {}
        for index, launch in enumerate(history.launches):
            key = index if launch.vehicle is None else (launch.vehicle,)
            slots = launches.setdefault(key, {"a": 0, "b": 0})
            slots[launch.kind] += launch.satellites * {"a": 1, "b": 2}[launch.kind]
        self.assertTrue(any(min(slots.values()) > 0 for slots in launches.values()))
        model = CostModel(SatelliteCost(0.0, 0.0), launch=LaunchCost(per_launch=3.0))
        for kind in "ab":
            expected = sum(
                3 * (1 + slots[kind] / sum(slots.values()))
                for slots in launches.values()
            )
            growth = {"launch": {"a": 1, "b": 1, kind: 2}}
            estimate = model.estimate(history, growth=growth)
            self.assertAlmostEqual(estimate.launch, expected)

    def test_prices_a_launch_once(self):
        """The types share the cost of a launch."""
        history = self._deploy().simulate(self.MODEL, 1)
        model = CostModel(SatelliteCost(0.0, 0.0), launch=LaunchCost(per_launch=3.0))
        estimate = model.estimate(history)
        self.assertEqual(estimate.launches, count_launches(history.launches))
        self.assertLess(estimate.launches, len(history.launches))
        self.assertAlmostEqual(estimate.launch, 3.0 * estimate.launches)

    def test_agrees_with_the_simulation(self):
        """The stocks are those of `simulate_joint_spares`."""
        chains = [
            SupplyChain(
                planes=planes,
                satellites_per_plane=4,
                altitude=ALTITUDE,
                inclination=INCLINATION,
                failure_rate=0.3,
                procurement_years=0.1,
                launch_wait_years=0.1,
                launch_capacity=8,
            )
            for planes in (2, 1)
        ]
        supply = JointSupplyChain(chains, 0.1, 0.1, 8, [1, 2])
        runs = simulate_joint_spares(
            supply,
            self.POLICY,
            [SparesCost(1.0, 1.0)] * 2,
            LaunchCost(per_launch=1.0),
            years=40,
            runs=20,
        )
        deployment = DeploymentSchedule(years=45).plan(
            {"a": _walker(2, 4), "b": _walker(1, 4)},
            policy=RestorationPolicy(
                resupply=self.RESUPPLY,
                detection_years=0.0,
                drift_years=0.0,
                procurement_years=0.1,
            ),
            capability=_capability(3, 4),
        )
        values = []
        for history in deployment.simulate_many(
            configure(self.MODEL, launch=0.0), 1, histories=20
        ):
            begin = history.begin + 5
            held = [
                sum(
                    max(b - max(a, begin), 0) * n
                    for a, b, k, n in history.stocks
                    if deployment.parking[k].kind == kind
                )
                for kind in "ab"
            ]
            spares = [
                l for l in history.launches if l.purpose == "spare" and l.time > begin
            ]
            values.append([count_launches(spares) / 40, *(x / 80 for x in held)])
        found = [sum(column) / 20 for column in zip(*values)]
        self.assertAlmostEqual(found[0] / runs.launches.mean(), 1, delta=0.05)
        self.assertAlmostEqual(found[1] / runs.parking_stock_0.mean(), 1, delta=0.08)
        self.assertAlmostEqual(found[2] / runs.parking_stock_1.mean(), 1, delta=0.08)

    def test_fill_launch(self):
        """A launch is ordered once it has enough slots, without the last order if they
        do not fit, or else with a fair share of each type."""
        slots = [3, 2]
        self.assertEqual(fill_launch([1, 1], slots, 6, 8, 0), [])
        self.assertEqual(fill_launch([2, 1], slots, 6, 8, 0), [2, 1])
        self.assertEqual(fill_launch([2, 2], slots, 6, 8, 0), [1, 2])
        self.assertEqual(fill_launch([2, 2], slots, 6, 8, 1), [2, 1])
        self.assertEqual(fill_launch([10, 20], slots, 18, 20, 0), [3, 5])
        self.assertEqual(fill_launch([0, 9], slots, 7, 8, 0), [0, 4])

    def test_invalid(self):
        """The policy is checked against the types, the launches, and the orbits."""
        with self.assertRaisesRegex(ValueError, "one inclination"):
            self._deploy(inclinations=[50, 50, 60])
        with self.assertRaisesRegex(ValueError, "no resupply of satellites of type"):
            self._deploy(configure(self.RESUPPLY, kinds=("a", "c")))
        with self.assertRaisesRegex(Infeasible, "exceed the capacity"):
            self._deploy(configure(self.RESUPPLY, launch_capacity=6))
        with self.assertRaisesRegex(Infeasible, "a launch of its own"):
            self._deploy(configure(self.RESUPPLY, sizes=(4, 1)))
        with self.assertRaisesRegex(Infeasible, "run out of them"):
            policy = configure(self.POLICY, parking_levels=(1, 2))
            self._deploy(configure(self.RESUPPLY, policy=policy))
        with self.assertRaisesRegex(ValueError, "before all its satellites fail"):
            policy = configure(self.POLICY, reorders=(-4, 0))
            self._deploy(configure(self.RESUPPLY, policy=policy))
        for fields in (
            {"kinds": ["a"]},
            {"kinds": ["a", "a"]},
            {"sizes": [1]},
            {"sizes": [1, 0]},
            {"launch_capacity": 0},
            {"launch_capacity": 7.5},
        ):
            values = {"kinds": ["a", "b"], "launch_capacity": 8, **fields}
            with self.subTest(fields=fields), self.assertRaises(ValueError):
                JointResupply(self.POLICY, **values)
        with self.assertRaisesRegex(TypeError, "JointResupply of every type"):
            RestorationPolicy(resupply={"a": self.RESUPPLY, "b": DIRECT})

    def test_space(self):
        """A design gives the values of the policy and of the launches."""
        space = DesignSpace(
            policy=policy_space(
                restore=True,
                resupply=DesignSpace(
                    launch_slots=Integer(6, 8), launch_capacity=Integer(8, 9)
                ),
            )
        )
        found = {
            (policy.resupply.policy.launch_slots, policy.resupply.launch_capacity)
            for policy in (
                configure(RestorationPolicy(resupply=self.RESUPPLY), design.policy)
                for design in space.enumerate()
            )
        }
        self.assertEqual(found, {(u, c) for u in (6, 7, 8) for c in (8, 9)})

    def _configure(self, **values):
        """The policies of a design space of a group of values."""
        space = DesignSpace(resupply=DesignSpace(**values))
        base = RestorationPolicy(resupply=self.RESUPPLY)
        return [configure(base, design).resupply for design in space.enumerate()]

    def test_space_by_type(self):
        """Groups by type give the values of each type of satellite."""
        found = self._configure(
            a=DesignSpace(order=Integer(1, 3)),
            b=Choice(
                one=DesignSpace(order=1, parking_level=6),
                two=DesignSpace(order=2, reorder=0, flight_years=0.1, size=1),
            ),
            launch_slots=8,
        )
        values = {
            (r.policy.orders, r.policy.reorders, r.policy.parking_levels, r.sizes)
            for r in found
        }
        self.assertEqual(
            values,
            {((n, 1), (0, 1), (3, 6), (1, 2)) for n in (1, 2, 3)}
            | {((n, 2), (0, 0), (3, 5), (1, 1)) for n in (1, 2, 3)},
        )
        self.assertEqual({r.policy.launch_slots for r in found}, {8})
        flights = {r.policy.flight_years for r in found}
        self.assertEqual(flights, {(None, None), (None, 0.1)})

    def test_space_of_every_type(self):
        """A value of one type is for every type, but those with their own."""
        (found,) = self._configure(order=3, reorder=2, b=DesignSpace(order=1))
        self.assertEqual(found.policy.orders, (3, 1))
        self.assertEqual(found.policy.reorders, (2, 2))
        # (or only names a value from which those of each are derived)
        (found,) = self._configure(order=3, orders=Derived(lambda d: (d.order, 1)))
        self.assertEqual(found.policy.orders, (3, 1))

    def test_space_of_types(self):
        """A design may give another number of types with their policy."""
        policy = {
            "orders": (2,),
            "reorders": (0,),
            "parking_levels": (4,),
            "flight_years": (None,),
        }
        expected = JointResupply(
            configure(self.POLICY, **policy), ["a"], launch_capacity=8, sizes=[1]
        )
        types = {"kinds": Fixed(("a",)), "sizes": Fixed((1,))}
        fixed = {name: Fixed(value) for name, value in policy.items()}
        for values in (
            fixed,
            {"policy": DesignSpace(**fixed)},
            {"policy": Fixed(expected.policy)},
            {"policy": Choice(only=expected.policy)},
        ):
            with self.subTest(values=list(values)):
                self.assertEqual(self._configure(**types, **values), [expected])

    def test_space_of_unknown_names(self):
        """Names that the policy does not have raise errors, as all designs would
        otherwise have the same."""
        for values, name in (
            ({"oder": 2}, "oder"),
            ({"parking_reorder": Integer(0, 1), "launch_slots": 7}, "parking_reorder"),
            ({"c": DesignSpace(order=2)}, "c"),
            ({"a": DesignSpace(oder=2)}, "oder"),
            ({"a": DesignSpace(order=2, parking_order=3)}, "parking_order"),
        ):
            with self.subTest(values=values):
                with self.assertRaisesRegex(ValueError, f"named \\['{name}'\\]"):
                    self._configure(**values)
        with self.assertRaisesRegex(ValueError, "a group of values of type 'a'"):
            self._configure(a=SparesPolicy(2, 1))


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
