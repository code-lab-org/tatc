"""
Unit tests for the deployment of constellations and capability over its
phases.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import math
import unittest

import numpy as np
import pandas as pd

from tatc.tradespace import (
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    Infeasible,
    LaunchCost,
    OperationsCost,
    Real,
    Requirement,
    RestorationPolicy,
    SatelliteCost,
    Stage,
    sso_planes_space,
    walker_space,
)
from tatc.tradespace.missions.events import _next_slot, count_launches
from tatc.tradespace.missions.mission import Phase, evaluate_phases, summarize_phases


def _walker(planes=3, per_plane=4):
    (design,) = DesignSpace(
        layout=walker_space(
            inclination=55.0, planes=planes, per_plane=per_plane, relative_spacing=0
        )
    ).enumerate()
    return design.layout


def _names(planes, per_plane):
    """The names of the satellites of a Walker layout, in build order."""
    return [f"satellite {k + 1}" for k in range(planes * per_plane)]


class TestPlan(unittest.TestCase):
    """
    Unit tests for planned deployments.
    """

    def test_mass_capacity_by_plane(self):
        """A launch capacity in mass may differ by plane (such as by inclination),
        for the launches of a deployment and those of its restorations."""

        def capacity(index, values):
            del values  # the planes of a Walker constellation have none
            return 100.0 if index == 0 else 200.0

        schedule = DeploymentSchedule(years=5, launch_mass_capacity=capacity)
        deployment = schedule.plan(_walker(2, 4), masses=50.0)
        launches = {
            plane: sum(l.plane == plane for l in deployment.launches)
            for plane in (0, 1)
        }
        self.assertEqual(launches, {0: 2, 1: 1})
        self.assertEqual(deployment.plane_values, [None, None])
        with self.assertRaises(ValueError):
            schedule.launches_of(4, 50.0)
        self.assertEqual(schedule.launches_of(4, 50.0, (1, None)), 1)
        # restorations that wait to share a launch fill it to the plane's capacity
        batching = schedule.plan(
            _walker(2, 4), masses=50.0, policy=RestorationPolicy(batch_years=1.0)
        )
        history = batching.simulate(FailureModel(life=ExponentialLifetime(2.0)), seed=0)
        restorations = [l for l in history.launches if l.purpose == "restoration"]
        self.assertTrue(any(l.plane == 1 and l.satellites > 2 for l in restorations))
        self.assertTrue(
            all(l.satellites <= (2 if l.plane == 0 else 4) for l in restorations)
        )

    def test_production_rate(self):
        """A production line deploys planes as their satellites are built."""
        schedule = DeploymentSchedule(years=2, development_years=2, production_rate=8)
        deployment = schedule.plan(_walker(3, 4))
        # 4 satellites a plane at 8 a year: ready every half year
        self.assertEqual([l.time for l in deployment.launches], [2.5, 3.0, 3.5])
        self.assertEqual(deployment.begin, 2.5)
        self.assertEqual(deployment.deployed, 3.5)
        larger = schedule.plan(_walker(3, 6))
        self.assertGreater(larger.deployed, deployment.deployed)

    def test_lots(self):
        """Planes produced as lots are each produced over the lot's years, just
        before their launches, overlapping as on parallel lines; their
        replacements, restorations, and stages too."""
        schedule = DeploymentSchedule(
            years=4,
            design_life=2.5,
            development_years=2,
            lot_years=1,
            launch_interval=1 / 12,
        )
        deployment = schedule.plan(_walker(3, 4))
        first = [l.time for l in deployment.launches if l.generation == 0]
        np.testing.assert_allclose(first, [3, 3 + 1 / 12, 3 + 2 / 12])
        lots = [b for b in deployment.production if b.purpose == "deployment"]
        np.testing.assert_allclose([b.end for b in lots], first)
        np.testing.assert_allclose([b.end - b.begin for b in lots], [1, 1, 1])
        self.assertLess(lots[1].begin, lots[0].end)  # (they overlap)
        replacements = [b for b in deployment.production if b.purpose == "replacement"]
        self.assertEqual(len(replacements), 3)
        np.testing.assert_allclose([b.end - b.begin for b in replacements], 1)
        # a staged plane decided at 1.5 years after the first launch
        staged = schedule.plan(_walker(3, 4), stages=[Stage([2], 1.5)])
        history = staged.planned()
        lot = [b for b in history.production if b.purpose == "deployment"][-1]
        launch = min(l.time for l in history.launches if l.plane == 2)
        # ready a lot after the decision (5.5), launched after the replacements'
        # slots then (at 5.5 and 5.58), and produced just in time
        self.assertAlmostEqual(launch, 3 + 2.5 + 2 / 12)
        self.assertAlmostEqual(lot.end, launch)
        self.assertAlmostEqual(lot.end - lot.begin, 1)
        # restorations are produced as lots after the failures
        failing = schedule.plan(_walker(3, 4)).simulate(
            FailureModel(life=ExponentialLifetime(1.0)), seed=1
        )
        restored = [b for b in failing.production if b.purpose == "restoration"]
        self.assertGreater(len(restored), 0)
        np.testing.assert_allclose([b.end - b.begin for b in restored], 1)
        with self.assertRaises(ValueError):
            DeploymentSchedule(production_rate=4, lot_years=1)
        with self.assertRaises(ValueError):
            DeploymentSchedule(lot_years=-1)

    def test_shared_launches(self):
        """Launches carry the satellites of several planes, filled in the
        order the planes are ready, and fly once their satellites are ready;
        priced and counted once."""
        schedule = DeploymentSchedule(
            years=5, launch_capacity=10, launch_interval=0.1, planes_per_launch=None
        )
        deployment = schedule.plan(_walker(4, 4))
        carried = [
            (l.time, l.plane, l.first, l.satellites) for l in deployment.launches
        ]
        self.assertEqual(
            carried,
            [(0, 0, 0, 4), (0, 1, 0, 4), (0, 2, 0, 2), (0.1, 2, 2, 2), (0.1, 3, 0, 4)],
        )
        vehicles = [l.vehicle for l in deployment.launches]
        self.assertEqual(vehicles[:3], [vehicles[0]] * 3)
        self.assertEqual(vehicles[3:], [vehicles[3]] * 2)
        self.assertNotEqual(vehicles[0], vehicles[3])
        model = CostModel(
            SatelliteCost(), launch=LaunchCost(per_launch=50, per_satellite=1)
        )
        estimate = model.estimate(deployment)
        self.assertEqual(estimate.launches, 2)
        self.assertEqual(estimate.launch, 2 * 50 + 16)
        # at most two planes a launch
        pairs = dataclasses.replace(schedule, planes_per_launch=2).plan(_walker(4, 4))
        self.assertEqual(
            [(l.time, l.plane, l.satellites) for l in pairs.launches],
            [(0, 0, 4), (0, 1, 4), (0.1, 2, 4), (0.1, 3, 4)],
        )
        # a launch waits for its last satellites
        produced = dataclasses.replace(schedule, production_rate=8).plan(_walker(4, 4))
        self.assertEqual(
            [(l.time, l.plane, l.satellites) for l in produced.launches],
            [(1.5, 0, 4), (1.5, 1, 4), (1.5, 2, 2), (2.0, 2, 2), (2.0, 3, 4)],
        )
        # launches of one plane each, as by default
        alone = dataclasses.replace(schedule, planes_per_launch=1).plan(_walker(4, 4))
        self.assertEqual(len(alone.launches), 4)
        self.assertTrue(all(l.vehicle is None for l in alone.launches))
        with self.assertRaises(ValueError):
            DeploymentSchedule(planes_per_launch=0)

    def test_stages_share_launches(self):
        """Stages decided at the same time are deployed together, sharing
        launches if the schedule shares them."""
        schedule = DeploymentSchedule(
            years=5, launch_capacity=8, planes_per_launch=None
        )
        stages = [Stage([1], 1.0), Stage([2], 1.0), Stage([3], 2.0)]
        history = schedule.plan(_walker(4, 4), stages=stages).planned()
        flown = sorted({(l.time, l.vehicle) for l in history.launches})
        self.assertEqual([t for t, _ in flown], [0, 1, 2])
        together = [l.plane for l in history.launches if l.time == 1]
        self.assertEqual(sorted(together), [1, 2])
        alone = dataclasses.replace(schedule, planes_per_launch=1)
        separate = alone.plan(_walker(4, 4), stages=stages).planned()
        self.assertEqual(len([l for l in separate.launches if l.time == 1]), 2)
        self.assertTrue(all(l.vehicle is None for l in separate.launches))

    def test_shared_replacements_and_failures(self):
        """The satellites of a shared launch are replaced together, and a
        shared launch fails for all its planes."""
        schedule = DeploymentSchedule(
            years=5, design_life=2, launch_capacity=10, planes_per_launch=None
        )
        deployment = schedule.plan(_walker(4, 4))
        replacements = [l for l in deployment.launches if l.purpose == "replacement"]
        # each launch replaced at 2 and 4, together
        self.assertEqual(len({l.vehicle for l in replacements}), 4)
        for vehicle in {l.vehicle for l in replacements}:
            carried = [l for l in replacements if l.vehicle == vehicle]
            self.assertEqual(len({l.time for l in carried}), 1)
        first = {l.vehicle for l in deployment.launches if l.generation == 0}
        self.assertFalse(first & {l.vehicle for l in replacements})
        # (the same vehicles of one type, not mixing types)
        mixed = schedule.plan({"a": _walker(1, 4), "b": _walker(1, 4)})
        self.assertEqual(
            len({(l.kind, l.vehicle) for l in mixed.launches if l.generation == 0}), 2
        )
        failures = FailureModel(launch=0.5)
        failed_launches = 0
        for seed in range(20):
            history = deployment.simulate(failures, seed=seed)
            by_vehicle = {}
            for launch in history.launches:
                if launch.vehicle is not None and launch.purpose != "restoration":
                    by_vehicle.setdefault(launch.vehicle, set()).add(launch.failed)
            self.assertTrue(all(len(states) == 1 for states in by_vehicle.values()))
            failed = sum(True in states for states in by_vehicle.values())
            self.assertGreaterEqual(history.metrics()["launch failures"], failed)
            failed_launches += failed
        self.assertGreater(failed_launches, 0)

    def test_reconfiguration(self):
        """A stage moves the satellites of planes into its own, producing and
        launching only the positions they do not fill; the planes moved are
        retired, and their planned replacements follow their satellites."""
        schedule = DeploymentSchedule(years=5, design_life=2)
        stage = Stage([1, 2], 1.0, reconfigure=0, transfer_years=0.25)
        history = schedule.plan(_walker(3, 4), stages=[stage]).planned()
        self.assertEqual(
            [(m.plane, m.position, m.to_plane, m.to_position) for m in history.moves],
            [(0, k, 1, k) for k in range(4)],
        )
        self.assertTrue(all(m.time == 1 and m.arrival == 1.25 for m in history.moves))
        deployed = [l for l in history.launches if l.purpose == "deployment"]
        self.assertEqual([(l.time, l.plane) for l in deployed], [(0, 0), (1, 2)])
        self.assertEqual(history.deployed, 1.25)
        # the replacements of plane 0 (at 2 and 4) replace its satellites in plane 1
        self.assertEqual(history.operating[0, 0], [(0, 1)])
        self.assertEqual(history.operating[1, 0], [(1.25, 2), (2, 4), (4, 5)])
        self.assertEqual(history.operating[2, 0], [(1, 3), (3, 5)])
        self.assertAlmostEqual(history.metrics()["availability"], 1.0 - 4 * 0.25 / 36)
        model = CostModel(
            SatelliteCost(first_unit=1),
            operations=OperationsCost(per_move=2),
        )
        estimate = model.estimate(history)
        self.assertEqual(estimate.operations, 4 * 2)
        self.assertEqual(estimate.units, {None: 8 + 4 * 2 + 4})  # (and replacements)
        # reconfiguring into fewer positions retires the others
        shrink = Stage([1], 1.0, reconfigure=[0, 2])
        smaller = schedule.plan(_walker(3, 4), stages=[shrink]).planned()
        retired = [m for m in smaller.moves if m.to_plane is None]
        self.assertEqual(
            [(m.plane, m.position) for m in retired], [(2, k) for k in range(4)]
        )
        self.assertNotIn(
            (2, 0), [k for k, v in smaller.operating.items() if v[-1][1] > 1]
        )
        self.assertLessEqual(smaller.metrics()["availability"], 1.0)
        with self.assertRaises(ValueError):
            Stage([1], 1.0, reconfigure=[1])
        with self.assertRaises(ValueError):
            schedule.plan(_walker(3, 4), stages=[Stage([1], 1.0, reconfigure=[5])])
        with self.assertRaises(ValueError):
            schedule.plan(
                {"a": _walker(1, 4), "b": _walker(1, 4)},
                stages=[Stage([1], 1.0, reconfigure=[0])],
            )

    def test_reconfiguration_once(self):
        """A plane that several stages reconfigure moves with the first of
        them decided: the others produce and launch their own satellites."""
        stages = [
            Stage([1], 1.0, lead_years=1, reconfigure=0),
            Stage([2], 1.5, lead_years=1, reconfigure=0),
        ]
        history = DeploymentSchedule(years=5).plan(_walker(3, 2), stages=stages)
        history = history.planned()
        self.assertEqual({move.to_plane for move in history.moves}, {1})
        launched = {l.plane: l.satellites for l in history.launches}
        self.assertEqual(launched, {0: 2, 2: 2})
        self.assertEqual(history.deployed, 2.5)
        # a stage that deploys after the mission ends moves no plane
        stages[0] = Stage([1], 1.0, lead_years=10, reconfigure=0)
        stages[1] = Stage([2], 1.5, lead_years=0.5, reconfigure=0)
        history = DeploymentSchedule(years=5).plan(_walker(3, 2), stages=stages)
        history = history.planned()
        self.assertEqual({move.to_plane for move in history.moves}, {2})
        self.assertEqual({l.plane: l.satellites for l in history.launches}, {0: 2})
        self.assertEqual(history.retired, {})

    def test_availability_of_retired_satellites(self):
        """The years after a satellite is retired are not possible years of
        operation, whether it operated until then or had failed."""
        stage = Stage([1], 2.0, reconfigure=[0, 2])
        deployment = DeploymentSchedule(years=5).plan(
            _walker(3, 2), policy=RestorationPolicy(restore=False), stages=[stage]
        )
        failures = FailureModel(life=ExponentialLifetime(0.3))
        failed = 0
        for seed in range(20):
            history = deployment.simulate(failures, seed)
            self.assertEqual(history.retired, {(2, 0): 2.0, (2, 1): 2.0})
            operated = sum(b - a for s in history.operating.values() for a, b in s)
            # two satellites for five years, and two until they are retired
            self.assertAlmostEqual(
                history.metrics()["availability"], operated / (2 * 5 + 2 * 2)
            )
            failed += any(f.plane == 2 for f in history.failures)
        self.assertGreater(failed, 0)

    def test_shared_launches_of_types(self):
        """Launches shared by planes are filled by type, though the planes of
        several types are ready in turn."""
        schedule = DeploymentSchedule(
            years=5, production_rate=2, planes_per_launch=None, launch_capacity=4
        )
        layouts = {"a": _walker(2, 2), "b": _walker(2, 2)}
        launches = schedule.plan(layouts).launches
        self.assertEqual(count_launches(launches), 2)
        self.assertEqual(
            [(l.kind, l.time) for l in launches], [("a", 2)] * 2 + [("b", 2)] * 2
        )
        # the types fly in the order they are ready
        rates = {"a": 1, "b": 4}
        launches = dataclasses.replace(schedule, production_rate=rates).plan(layouts)
        self.assertEqual(
            [(l.kind, l.time) for l in launches.launches],
            [("b", 1)] * 2 + [("a", 4)] * 2,
        )

    def test_rounding_of_launches(self):
        """The rounding of sums of launch intervals skips no launch slot, nor
        that of masses a satellite that fits."""
        schedule = DeploymentSchedule(launch_interval=0.1)
        self.assertAlmostEqual(_next_slot(schedule, [0.1, 0.3], 0.12), 0.2)
        self.assertAlmostEqual(_next_slot(schedule, [0.1, 0.25], 0.12), 0.35)
        self.assertEqual(_next_slot(schedule, [0.1, 0.3], 0.5), 0.5)
        self.assertEqual(_next_slot(schedule, [0.1, 0.3], 0.0), 0.0)
        schedule = DeploymentSchedule(launch_mass_capacity=0.3)
        self.assertEqual(schedule.launches_of(3, mass=0.1), 1)

    def test_distinct_names(self):
        """The satellites of the phases of a mission have distinct names."""
        deployment = DeploymentSchedule(years=5).plan(_walker(1, 2))
        with self.assertRaisesRegex(ValueError, "distinct names"):
            deployment.phases(["a", "a"])

    def test_reconfiguration_keeps_lives(self):
        """Moved satellites keep the lives they have left."""
        failures = FailureModel(life=ExponentialLifetime(3.0))
        policy = RestorationPolicy(restore=False)
        schedule = DeploymentSchedule(years=6)
        moved = schedule.plan(
            _walker(2, 4),
            policy=policy,
            stages=[Stage([1], 1.0, reconfigure=0, transfer_years=0.25)],
        )
        kept = schedule.plan(_walker(2, 4), policy=policy, stages=[Stage([1], 1.0)])
        for seed in range(5):
            after = moved.simulate(failures, seed=seed)
            before = kept.simulate(failures, seed=seed)
            # the satellites of plane 0 fail at the same times in their new
            # positions (in transfer, or after they arrive)
            lives = sorted(
                f.time for f in before.failures if f.plane == 0 and f.time > 1
            )
            arrived = sorted(f.time for f in after.failures if f.plane == 1)
            self.assertEqual(lives, arrived)

    def test_launch_cadence(self):
        """Launches are at least an interval apart, a plane taking several,
        planned replacements too."""
        schedule = DeploymentSchedule(
            years=8,
            design_life=3,
            development_years=2,
            launch_interval=1,
            launch_capacity=3,
        )
        deployment = schedule.plan(_walker(3, 4))
        first = [l for l in deployment.launches if l.generation == 0]
        self.assertEqual([l.time for l in first], [2, 3, 4, 5, 6, 7])
        self.assertEqual(
            [(l.plane, l.first, l.satellites) for l in first[:2]],
            [(0, 0, 2), (0, 2, 2)],
        )
        # replacements needed 3 years later, from year 5, wait for the slots
        # after the first generation: two before the end of the mission at 10
        replacements = [
            (l.time, l.plane, l.first) for l in deployment.launches if l.generation > 0
        ]
        self.assertEqual(replacements, [(8, 0, 0), (9, 0, 2)])
        self.assertEqual(deployment.end, 10)
        self.assertEqual(deployment.units, {None: 12 + 4})

    def test_deployment_outlasting_the_mission(self):
        """A deployment whose launches outlast the mission is not deployed in
        it: the time it is deployed is infinite (as the time until a mission
        meets a requirement that it never meets)."""
        schedule = DeploymentSchedule(years=1.5, launch_interval=1)
        deployment = schedule.plan(_walker(3, 1))
        self.assertEqual([l.time for l in deployment.launches], [0, 1, 2])
        self.assertEqual([l.time for l in deployment.planned().launches], [0, 1])
        self.assertEqual(deployment.planned().deployed, math.inf)
        self.assertEqual(deployment.deployed, math.inf)
        longer = dataclasses.replace(schedule, years=2.5).plan(_walker(3, 1))
        self.assertEqual(longer.deployed, 2)

    def test_replacements_keep_the_interval(self):
        """Planned replacements of several types keep the launch interval, from
        the launches of the deployment and from each other, and are replaced a
        design life after their launch."""
        schedule = DeploymentSchedule(
            years=8, launch_interval=0.5, design_life={"a": 3.0, "b": 2.5}
        )
        deployment = schedule.plan({"a": _walker(1, 2), "b": _walker(1, 2)})
        launches = [(l.time, l.kind, l.purpose) for l in deployment.launches]
        self.assertEqual(
            launches,
            [
                (0.0, "a", "deployment"),
                (0.5, "b", "deployment"),
                (3.0, "a", "replacement"),
                (3.5, "b", "replacement"),  # needed at 3.0, with a's
                (6.0, "a", "replacement"),
                (6.5, "b", "replacement"),  # needed at 3.5 + 2.5, with a's
            ],
        )
        times = [time for time, _, _ in launches]
        self.assertGreaterEqual(min(np.diff(times)), 0.5)
        # produced just before they are needed
        produced = [
            (b.kind, b.end) for b in deployment.production if b.purpose == "replacement"
        ]
        self.assertEqual(
            sorted(produced), [("a", 3.0), ("a", 6.0), ("b", 3.0), ("b", 6.0)]
        )

    def test_spares_are_not_replaced(self):
        """Planned replacements replace the satellites of the layout, not the
        spares in orbit, which do not age: a spare is launched once."""
        schedule = DeploymentSchedule(years=6, design_life=2)
        spared = RestorationPolicy(orbit_spares=1)
        deployment = schedule.plan(_walker(1, 2), policy=spared)
        self.assertEqual(
            [(l.time, l.satellites, l.purpose) for l in deployment.launches],
            [(0, 3, "deployment"), (2, 2, "replacement"), (4, 2, "replacement")],
        )
        self.assertEqual(deployment.units, {None: 3 + 2 + 2})
        self.assertEqual(schedule.plan(_walker(1, 2)).units, {None: 6})
        # the spare waits in orbit for the whole mission
        self.assertEqual(deployment.simulate().parked, [(0, 6, 1)])
        # a launch of the spare alone is not replaced
        single = dataclasses.replace(schedule, launch_capacity=1)
        launches = single.plan(_walker(1, 2), policy=spared).launches
        self.assertEqual(
            sorted((l.purpose, l.first) for l in launches),
            [("deployment", 0), ("deployment", 1), ("deployment", 2)]
            + [("replacement", 0)] * 2
            + [("replacement", 1)] * 2,
        )
        # spares of each type (of every type of the deployment)
        by_type = RestorationPolicy(orbit_spares={"a": 1, "b": 0})
        mixed = schedule.plan({"a": _walker(1, 2), "b": _walker(1, 2)}, policy=by_type)
        self.assertEqual([p.orbit_spares for p in mixed.planes], [1, 0])
        for lacking in (by_type, RestorationPolicy(ground_spares={"a": 1})):
            with self.assertRaises(ValueError):
                schedule.plan(_walker(1, 2), policy=lacking)

    def test_policy(self):
        """A deployment has the policy it is planned with, whose spares in
        orbit its planes include, whose spares on the ground the history
        without failures produces (after the planes that are not staged, and
        before a stage, which the time it is deployed and its costs take),
        and with which it restores failures."""
        self.assertEqual(
            DeploymentSchedule().plan(_walker()).policy, RestorationPolicy()
        )
        policy = RestorationPolicy(ground_spares=2)
        schedule = DeploymentSchedule(years=5, production_rate=1.0)
        # the second plane is staged, and deployed at the first launch
        deployment = schedule.plan(_walker(2, 2), policy=policy, stages=[Stage(1, 0)])
        self.assertIs(deployment.policy, policy)
        planned = deployment.planned()
        spares = [b for b in planned.production if b.purpose == "spare"]
        self.assertEqual([(b.begin, b.end) for b in spares], [(2, 4)])
        self.assertEqual(planned.deployed, 6)
        self.assertEqual(deployment.deployed, 6)
        self.assertEqual(deployment.units, {None: 2})  # of the plan alone
        model = CostModel(SatelliteCost(first_unit=10))
        self.assertEqual(model.estimate(deployment).production, 60)
        self.assertEqual(model.estimate(deployment).units, {None: 6})
        # its simulations restore failures with its spares in orbit
        spared = DeploymentSchedule(years=5).plan(
            _walker(1, 2), policy=RestorationPolicy(orbit_spares=1)
        )
        history = spared.simulate(FailureModel(life=ExponentialLifetime(0.5)), seed=1)
        self.assertEqual(history.restorations[0].source, "orbit")

    def test_types_and_order(self):
        """Types are developed over their own durations, planes in an order."""
        schedule = DeploymentSchedule(development_years={"new": 5, "heritage": 2})
        sso = DesignSpace(
            layout=sso_planes_space(crossing=Real(9, 12, step=3), per_plane=1, planes=2)
        )
        layout = sso.enumerate()[0].layout
        deployment = schedule.plan({"new": _walker(1, 2), "heritage": layout})
        self.assertEqual(
            sorted((l.time, l.kind) for l in deployment.launches),
            [(2.0, "heritage"), (2.0, "heritage"), (5.0, "new")],
        )
        ordered = DeploymentSchedule(
            production_rate=1, order=lambda index, plane: -plane.crossing
        ).plan(layout)
        crossings = [plane.crossing for plane in layout.planes]
        latest = int(np.argmax(crossings))
        self.assertEqual(ordered.launches[0].plane, latest)
        with self.assertRaises(ValueError):
            DeploymentSchedule(development_years={"new": 5}).plan(
                _walker(), kind="heritage"
            )

    def test_design_life_by_type(self):
        """Each type of satellite has its own design life (or none)."""
        schedule = DeploymentSchedule(
            years=6, design_life={"short": 2, "long": None}, development_years=1
        )
        deployment = schedule.plan({"short": _walker(1, 2), "long": _walker(1, 2)})
        replacements = [
            (l.kind, l.time) for l in deployment.launches if l.purpose == "replacement"
        ]
        self.assertEqual(replacements, [("short", 3), ("short", 5)])
        self.assertEqual(deployment.units, {"short": 6, "long": 2})
        with self.assertRaises(ValueError):
            DeploymentSchedule(design_life={"short": 2}).plan(_walker(), kind="long")

    def test_sustained(self):
        """A sustained constellation's replacements are produced after the end
        of the mission (from within its development years after the end), but
        not launched in it."""
        terms = {
            "years": 5,
            "design_life": 2,
            "development_years": 3,
            "production_rate": 0.5,
        }
        ending = DeploymentSchedule(**terms).plan(_walker(1, 1))
        sustained = DeploymentSchedule(**terms, sustained=True).plan(_walker(1, 1))
        self.assertEqual(sustained.end, 10)
        self.assertEqual(
            [(b.begin, b.end) for b in ending.production], [(3, 5), (5, 7), (7, 9)]
        )
        self.assertEqual(
            [(b.begin, b.end) for b in sustained.production],
            [(3, 5), (5, 7), (7, 9), (9, 11), (11, 13)],
        )
        self.assertEqual([l.time for l in sustained.launches], [5, 7, 9])
        self.assertEqual(sustained.launches, ending.launches)
        # those in production at the end, not those begun after it
        self.assertEqual(sustained.units, {None: 4})
        self.assertEqual(ending.units, {None: 3})

    def test_mass_capacity(self):
        """A launch carries as many satellites as its mass capacity allows."""
        schedule = DeploymentSchedule(launch_mass_capacity=120)
        deployment = schedule.plan(_walker(2, 4), masses=50)
        self.assertEqual(len(deployment.launches), 4)
        with self.assertRaises(ValueError):
            schedule.plan(_walker(2, 4))
        # a design whose satellite exceeds the capacity is infeasible
        with self.assertRaises(Infeasible) as raised:
            schedule.plan(_walker(2, 4), masses=200)
        self.assertAlmostEqual(raised.exception.violation, 200 / 120 - 1)

    def test_validation(self):
        """Schedules are validated."""
        for invalid in (
            {"years": 0},
            {"design_life": 0},
            {"design_life": {"a": 2, "b": 0}},
            {"production_rate": 0},
            {"launch_interval": -1},
            {"launch_capacity": 0},
            {"development_years": -1},
        ):
            with self.assertRaises(ValueError):
                DeploymentSchedule(**invalid)

    def test_reconfiguration_of_failed_satellites(self):
        """A satellite that failed before its plane is reconfigured leaves its new
        position to be restored by the policy, or empty, and spares in orbit of
        the plane are retired with it."""
        failures = FailureModel(life=ExponentialLifetime(0.5))
        for policy in (
            RestorationPolicy(restore=False),
            RestorationPolicy(orbit_spares=1),
        ):
            deployment = DeploymentSchedule(years=6).plan(
                _walker(2, 3),
                policy=policy,
                stages=[Stage([1], 3.0, reconfigure=0, transfer_years=0.25)],
            )
            emptied = restored = 0
            for seed in range(30):
                history = deployment.simulate(failures, seed)
                moved = {m.position for m in history.moves}
                for position in range(3):
                    periods = history.operating.get((1, position), [])
                    # nothing operates in plane 0 once retired, or in plane 1 before
                    old = history.operating[0, position]
                    self.assertLessEqual(old[-1][1], 3.0)
                    self.assertTrue(all(3.0 <= a < b <= 6 for a, b in periods))
                    self.assertEqual(position in moved, old[-1][1] == 3.0)
                    if position in moved:
                        continue
                    emptied += 1
                    if policy.restore:
                        # restored after a delay, unless too late
                        self.assertTrue(all(a > 3.0 for a, _ in periods))
                        restored += len(periods) > 0
                    else:
                        self.assertEqual(periods, [])
            self.assertGreater(emptied, 0)
            self.assertEqual(restored > 0, policy.restore)


class TestPhases(unittest.TestCase):
    """
    Unit tests for phases of a mission.
    """

    def setUp(self):
        self.schedule = DeploymentSchedule(
            years=4, design_life=2, development_years=1, production_rate=2
        )
        self.deployment = self.schedule.plan(_walker(2, 2))
        self.names = _names(2, 2)

    def test_deployment(self):
        """Phases begin as planes are launched."""
        phases = self.deployment.phases(self.names)
        self.assertEqual([(p.start, p.end) for p in phases], [(2, 3), (3, 6)])
        self.assertEqual(phases[0].satellites, tuple(self.names[:2]))
        self.assertEqual(phases[1].satellites, tuple(self.names))
        with self.assertRaises(ValueError):
            self.deployment.phases(self.names[:3])

    def test_evaluate_and_summarize(self):
        """Phases are evaluated with their satellites' observations, and summarized."""
        observations = pd.DataFrame({"satellite": self.names * 3, "target": range(12)})
        calls = []

        def metric(obs):
            calls.append(len(obs))
            return {"targets": 25.0 * obs["satellite"].nunique()}

        # the first satellite fails at 2.5 and is replaced at 4
        names = tuple(self.names)
        phases = [
            Phase(2, 2.5, names[:2]),
            Phase(2.5, 3, names[1:2]),
            Phase(3, 4, names[1:]),
            Phase(4, 6, names),
        ]
        capability = evaluate_phases(phases, observations, metric)
        self.assertEqual(list(capability.targets), [50, 25, 75, 100])
        self.assertEqual(list(capability.satellites), [2, 1, 3, 4])
        summary = summarize_phases(
            capability, requirements=[Requirement("targets", ">=", 200)]
        )
        expected = (50 * 0.5 + 25 * 0.5 + 75 * 1 + 100 * 2) / 4
        self.assertAlmostEqual(summary["targets mission"], expected)
        self.assertEqual(summary["targets time"], math.inf)  # never met
        first = summarize_phases(
            capability, requirements=[Requirement("targets", ">=", 75)]
        )
        self.assertEqual(first["targets time"], 3)
        # two requirements of a metric would name the same time
        with self.assertRaisesRegex(ValueError, "same metric"):
            summarize_phases(
                capability,
                requirements=[
                    Requirement("targets", ">=", 75),
                    Requirement("targets", ">=", 200),
                ],
            )
        # phases of the same satellites are evaluated once
        repeated = evaluate_phases(phases + phases, observations, metric)
        self.assertEqual(len(repeated), 8)
        self.assertEqual(len(calls), 4 + 4)
