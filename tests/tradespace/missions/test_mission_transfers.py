"""
Unit tests for the transfers of the satellites of missions between orbits.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import dataclasses
import math
import unittest
from datetime import datetime, timedelta, timezone

import pandas as pd

from tatc.analysis import collect_observations
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import CircularOrbit, Instrument, Satellite, SpacecraftResources
from tatc.sizing import SpacecraftSizing
from tatc.tradespace import (
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    Failures,
    Fixed,
    Infeasible,
    MissionPlan,
    MissionTransfers,
    Observations,
    ObservationStudy,
    OperationsCost,
    RestorationPolicy,
    SatelliteCost,
    Stage,
    Targets,
    Uncertain,
    walker_space,
)
from tatc.tradespace.missions.expectations import (
    ExactExpectationsError,
    exact_expectations,
)
from tatc.tradespace.missions.mission import Capability, MissionWindows

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
YEAR = timedelta(days=365.25)
INJECTION = MissionTransfers(injection_altitude=516e3)
DEGRADE = RestorationPolicy(restore=False)


def _layout(planes, per_plane=1):
    return (
        DesignSpace(
            layout=walker_space(inclination=72, planes=planes, per_plane=per_plane)
        )
        .enumerate()[0]
        .layout
    )


def _satellites(planes, per_plane=1, spacing=30, altitude=800e3):
    """Planes a spacing (degrees) apart, of satellites spread along each."""
    return [
        Satellite(
            name=f"{plane}-{k}",
            orbit=CircularOrbit(
                mean_altitude=altitude,
                inclination=72,
                right_ascension_ascending_node=spacing * plane,
                true_anomaly=360 * k / per_plane,
                epoch=START,
            ),
            instruments=[Instrument(field_of_regard=60)],
        )
        for plane in range(planes)
        for k in range(per_plane)
    ]


def _count(observations):
    return {"count": float(len(observations))}


def _capability(satellites, window_years=None, years=5, seen=None):
    """A capability that counts satellites, and notes those observed in transfer."""
    names = [satellite.name for satellite in satellites]

    def observe(after, moving=None):
        if seen is not None:
            seen.append((after, dict(moving or {})))
        return pd.DataFrame({"satellite": names})

    windows = (
        None if window_years is None else MissionWindows(years, window_years, observe)
    )
    return Capability(
        satellites,
        observe(timedelta(0)),
        _count,
        period=(START, START + timedelta(days=1)),
        windows=windows,
    )


def _plan(planes=3, per_plane=1, transfers=INJECTION, schedule=None, **options):
    """Plans planes on one launch."""
    schedule = schedule or DeploymentSchedule(years=5, planes_per_launch=None)
    satellites = _satellites(planes, per_plane)
    options.setdefault("capability", _capability(satellites, years=schedule.years))
    options.setdefault("policy", DEGRADE)
    return schedule.plan(_layout(planes, per_plane), transfers=transfers, **options)


class TestLaunchTransfers(unittest.TestCase):
    """Test cases for satellites that drift to their planes after launch."""

    def test_arrivals(self):
        """Satellites operate from their arrival, one plane after another."""
        deployment = _plan()
        arrivals = {l.plane: l.arrivals[0] for l in deployment.launches}
        # COSMIC's design: about 96.8 days for every 30 degrees, the
        # westernmost plane last
        self.assertLess(arrivals[2], 0.001)
        self.assertAlmostEqual(arrivals[1] * 365.25, 97, delta=1)
        self.assertAlmostEqual(arrivals[0] * 365.25, 194, delta=2)
        self.assertEqual({l.time for l in deployment.launches}, {0})
        self.assertAlmostEqual(deployment.deployed, arrivals[0])
        phases = deployment.phases(["0", "1", "2"])
        self.assertEqual(
            [p.satellites for p in phases], [(), ("2",), ("1", "2"), ("0", "1", "2")]
        )
        self.assertAlmostEqual(phases[2].end, arrivals[0])
        self.assertAlmostEqual(phases[-1].end, 5)
        self.assertAlmostEqual(deployment.planned().metrics()["availability"], 1)

    def test_without_transfers(self):
        """Without transfers, satellites operate from their launch."""
        deployment = _plan(transfers=None)
        self.assertEqual(deployment.deployed, 0)
        self.assertEqual(deployment.launches[0].arrivals, (0.0,))
        # ... as with transfers that have no injection orbit
        moved = _plan(transfers=MissionTransfers(delta_v=10))
        self.assertEqual(moved.launches, deployment.launches)

    def test_velocity(self):
        """More velocity brings satellites to their planes sooner."""
        waiting = _plan()
        fast = _plan(transfers=dataclasses.replace(INJECTION, launch_delta_v=300))
        self.assertLess(fast.deployed, 0.7 * waiting.deployed)
        for launch in fast.launches:
            self.assertLessEqual(launch.transfers[0].delta_v, 300 + 1e-3)

    def test_direct_launches(self):
        """A plane that has its own launch is reached by the raise alone."""
        deployment = _plan(schedule=DeploymentSchedule(years=5))
        self.assertLess(deployment.deployed, 0.001)
        # ... in weeks by low thrust (152 m/s at 1e-4 m/s^2 takes 18 days)
        slow = _plan(
            schedule=DeploymentSchedule(years=5),
            transfers=dataclasses.replace(INJECTION, acceleration=1e-4),
        )
        self.assertAlmostEqual(slow.deployed * 365.25, 17.6, delta=0.5)

    def test_operations(self):
        """Satellites cost their operations from their launch."""
        model = CostModel(
            SatelliteCost(0.0), operations=OperationsCost(per_satellite_year=1.0)
        )
        estimate = model.estimate(_plan())
        self.assertAlmostEqual(estimate.total, 3 * 5)

    def test_replacement(self):
        """A planned replacement takes over when it arrives."""
        schedule = DeploymentSchedule(years=5, planes_per_launch=None, design_life=3)
        deployment = _plan(schedule=schedule)
        drift = deployment.deployed
        history = deployment.planned()
        spans = history.operating[0, 0]
        self.assertEqual(len(spans), 2)
        self.assertAlmostEqual(spans[0][0], drift, places=3)
        self.assertAlmostEqual(spans[0][1], 3 + drift, places=2)
        self.assertEqual(spans[1], (spans[0][1], 5))

    def test_failures(self):
        """The life of a satellite is from its launch, and may end on the way."""
        model = FailureModel(ExponentialLifetime(1.0))
        moved = _plan()
        direct = _plan(transfers=None)
        lost = 0
        for seed in range(12):
            history = moved.simulate(model, seed)
            failures = {(f.plane, f.position): f.time for f in history.failures}
            expected = {
                (f.plane, f.position): f.time
                for f in direct.simulate(model, seed).failures
            }
            self.assertEqual(failures, expected)
            for place, time in failures.items():
                arrival = next(
                    l.arrivals[0] for l in moved.launches if l.plane == place[0]
                )
                if time < arrival:
                    lost += 1
                    self.assertNotIn(place, history.operating)
                else:
                    self.assertAlmostEqual(history.operating[place][0][0], arrival)
                    self.assertEqual(history.operating[place][0][1], time)
        self.assertGreater(lost, 0)

    def test_restoration(self):
        """A satellite that restores another also raises its orbit."""
        slow = dataclasses.replace(INJECTION, acceleration=1e-4)
        policy = RestorationPolicy(detection_years=0.1)
        model = FailureModel(ExponentialLifetime(2.0))
        schedule = DeploymentSchedule(years=5)
        history = _plan(transfers=slow, policy=policy, schedule=schedule).simulate(
            model, 1
        )
        self.assertGreater(len(history.restorations), 2)
        for item in history.restorations:
            self.assertGreaterEqual(item.restored - item.failed, 0.1 + 0.047)
        # each satellite in orbit is counted once at any time
        for spans in history.operating.values():
            for (_, stop), (start, _) in zip(spans[:-1], spans[1:]):
                self.assertLess(stop, start)

    def test_spares(self):
        """Spares wait in orbit once they arrive, and cross their plane."""
        transfers = dataclasses.replace(INJECTION, delta_v=10)
        policy = RestorationPolicy(orbit_spares=1, drift_years=None)
        deployment = _plan(transfers=transfers, policy=policy)
        parked = deployment.planned().parked
        self.assertEqual(len(parked), 3)
        self.assertAlmostEqual(max(p[0] for p in parked), deployment.deployed)
        # half a revolution at 10 m/s: 5 m/s lowers the orbit by about 9.6 km,
        # which gains about 10.6 degrees a day
        self.assertAlmostEqual(deployment.planner.spare(0) * 365.25, 17, delta=1)
        model = FailureModel(ExponentialLifetime(4.0))
        restored = [
            r
            for seed in range(5)
            for r in deployment.simulate(model, seed).restorations
            if r.source == "orbit"
        ]
        self.assertTrue(restored)
        for item in restored:
            self.assertGreaterEqual(
                item.restored - item.failed, 0.1 + deployment.planner.spare(0) - 1e-9
            )

    def test_infeasible(self):
        """A design whose satellites cannot reach their places is infeasible."""
        with self.assertRaises(Infeasible):
            _plan(transfers=dataclasses.replace(INJECTION, launch_delta_v=50))

    def test_exact_expectations(self):
        """Exact expectations do not apply to satellites that arrive in turn."""
        deployment = _plan()
        with self.assertRaises(ExactExpectationsError):
            exact_expectations(deployment, FailureModel(), deployment.capability)

    def test_validation(self):
        """Transfers without what they need raise errors."""
        for options in (
            {"injection_altitude": -1},
            {"delta_v": 0},
            {"launch_delta_v": 100},
            {"observe": True},
            {"min_altitude": -1},
        ):
            with self.subTest(options), self.assertRaises(ValueError):
                MissionTransfers(**options)
        with self.assertRaisesRegex(ValueError, "capability"):
            _plan(capability=None)
        with self.assertRaisesRegex(ValueError, "names"):
            _plan(capability=Capability(["a", "b", "c"], pd.DataFrame(), _count))
        with self.assertRaisesRegex(ValueError, "delta_v"):
            _plan(policy=RestorationPolicy(orbit_spares=1, drift_years=None))
        with self.assertRaisesRegex(ValueError, "windows"):
            _plan(transfers=dataclasses.replace(INJECTION, observe=True))


class TestStageTransfers(unittest.TestCase):
    """Test cases for computed times of reconfigurations."""

    @staticmethod
    def _plan(transfers, stage, schedule=None, inclination=72):
        satellites = _satellites(1, 2) + [
            Satellite(
                name=f"new-{k}",
                orbit=CircularOrbit(
                    mean_altitude=700e3,
                    inclination=inclination,
                    right_ascension_ascending_node=60,
                    true_anomaly=180 * k,
                    epoch=START,
                ),
            )
            for k in range(2)
        ]
        schedule = schedule or DeploymentSchedule(years=5)
        return schedule.plan(
            _layout(2, 2),
            stages=[stage],
            policy=DEGRADE,
            capability=_capability(satellites),
            transfers=transfers,
        )

    def test_reconfiguration(self):
        """Each satellite moves in its own time, which depends on the date."""
        times = []
        for decided in (1.0, 1.5):
            stage = Stage([1], decided, reconfigure=[0], transfer_years=None)
            history = self._plan(MissionTransfers(delta_v=80), stage).planned()
            self.assertEqual([m.to_plane for m in history.moves], [1, 1])
            for move in history.moves:
                self.assertGreater(move.arrival, move.time)
                span = history.operating[1, move.to_position][0]
                self.assertAlmostEqual(span[0], move.arrival)
            times.append([m.arrival - m.time for m in history.moves])
        self.assertNotAlmostEqual(times[0][0], times[1][0], places=2)

    def test_on_the_way(self):
        """Satellites reconfigured before they arrive go on to their new
        positions."""
        slow = MissionTransfers(injection_altitude=516e3, delta_v=80, acceleration=2e-5)
        stage = Stage([1], 0.1, reconfigure=[0], transfer_years=0.5)
        deployment = self._plan(slow, stage)
        arrival = deployment.launches[0].arrivals[0]
        self.assertGreater(arrival, 0.1)
        history = deployment.planned()
        self.assertEqual(len(history.moves), 2)
        for move in history.moves:
            self.assertAlmostEqual(move.time, arrival, places=2)
            self.assertAlmostEqual(move.arrival, move.time + 0.5)
        self.assertNotIn((0, 0), history.operating)
        self.assertAlmostEqual(
            history.operating[1, 0][0][0], history.moves[0].arrival, places=6
        )

    def test_infeasible(self):
        """A stage that needs more velocity is infeasible."""
        stage = Stage([1], 1.0, reconfigure=[0], transfer_years=None)
        with self.assertRaises(Infeasible):
            self._plan(MissionTransfers(delta_v=20), stage).planned()
        with self.assertRaisesRegex(ValueError, "delta_v"):
            self._plan(None, stage)


class TestObservingTransfers(unittest.TestCase):
    """Test cases for satellites that observe on the way to their places."""

    TRANSFERS = dataclasses.replace(INJECTION, observe=True)

    def test_phases(self):
        """Satellites operate from their launch, in transfer until they arrive."""
        seen = []
        capability = _capability(_satellites(3), 0.25, seen=seen)
        deployment = _plan(transfers=self.TRANSFERS, capability=capability)
        phases = deployment.phases(capability.satellites)
        self.assertEqual({len(p.satellites) for p in phases}, {3})
        self.assertEqual(
            [sorted(p.transfers) for p in phases],
            [["0-0", "1-0", "2-0"], ["0-0", "1-0"], ["0-0"], []],
        )
        self.assertAlmostEqual(deployment.planned().metrics()["availability"], 1)
        rows = capability.evaluate(phases)
        self.assertEqual(set(rows["satellites"]), {3})
        # those in transfer are observed in their transfer orbits
        moving = [set(names) for _, names in seen if names]
        self.assertIn({"0-0"}, moving)
        launch = next(l for l in deployment.launches if l.plane == 0)
        for _, satellites in seen:
            for name, satellite in satellites.items():
                self.assertEqual(satellite.name, name)
                if name == "0-0":
                    self.assertEqual(satellite.orbit, launch.transfers[0].orbit)

    def test_failures(self):
        """A satellite that fails on the way stops observing."""
        capability = _capability(_satellites(3), 0.25)
        deployment = _plan(transfers=self.TRANSFERS, capability=capability)
        model = FailureModel(ExponentialLifetime(0.3))
        for seed in range(5):
            history = deployment.simulate(model, seed)
            for phase in history.phases(capability.satellites):
                self.assertLessEqual(set(phase.transfers), set(phase.satellites))

    def test_decision(self):
        """A rule reads the capability of satellites in transfer orbits."""
        seen, read = [], []

        def rule(decision):
            read.append(decision.capability["count"])
            return False

        capability = _capability(_satellites(3), 0.25, seen=seen)
        _plan(
            transfers=self.TRANSFERS,
            capability=capability,
            stages=[Stage([0], 0.1, rule)],
        ).planned()
        self.assertEqual(read, [2.0])
        self.assertEqual(sorted(seen[-1][1]), ["1-0"])

    def test_study(self):
        """A study evaluates the coverage of the orbits of its satellites on
        their way, as an analysis of these orbits does."""
        points = generate_points_fibonacci_lattice(3e6)
        observations = Observations(
            Targets(lambda seed: points, seed=0), START, timedelta(hours=12)
        )
        study = ObservationStudy(
            DesignSpace(layout=walker_space(inclination=72, planes=3, per_plane=1)),
            lambda design: _satellites(3),
            observations,
            _count,
            layout="layout",
            plan=MissionPlan(
                DeploymentSchedule(years=0.6, planes_per_launch=None),
                None,
                transfers=self.TRANSFERS,
                window_years=0.2,
            ),
            phases=(),
        )
        mission = study.mission_of(study.space.enumerate()[0])
        rows = mission.phases()
        capability = mission.capability
        launches = {l.plane: l.transfers[0] for l in mission.deployment.launches}
        # the second interval, whose middle is 110 days after launch
        start = START + capability.windows.shift(1)
        end = start + timedelta(hours=12)
        # ... after the second plane arrives, before the first does
        satellites = _satellites(3)
        satellites[0] = satellites[0].model_copy(update={"orbit": launches[0].orbit})
        expected = sum(
            len(collect_observations(points, s, start, end)) for s in satellites
        )
        found = rows[(rows["start"] > 0.25) & (rows["end"] <= 0.4 + 1e-9)]
        self.assertEqual(set(found["count"]), {float(expected)})
        placed = sum(
            len(collect_observations(points, s, start, end)) for s in _satellites(3)
        )
        self.assertNotEqual(expected, placed)


class TestTransferSizing(unittest.TestCase):
    """Test cases for the velocity of transfers in the sizing of satellites."""

    SIZING = SpacecraftSizing(
        dry_mass=70, drag_area=1.0, specific_impulse=220, disposal=None
    )

    def _delta_v(self, transfers, policy=DEGRADE, sizing=None):
        plan = MissionPlan(
            DeploymentSchedule(years=5, design_life=5, planes_per_launch=None),
            sizing=sizing or self.SIZING,
            transfers=transfers,
            policy=policy,
            window_years=0.5,
        )
        design = DesignSpace(layout=Fixed(1)).enumerate()[0]
        mission = plan.plan_mission(
            design, _layout(2), _capability(_satellites(2), 0.5)
        )
        return mission.sizing["delta-v"]

    def test_budget(self):
        """The velocity of the transfers adds to the budget."""
        base = self._delta_v(None)
        self.assertAlmostEqual(self._delta_v(INJECTION) - base, 152.2, delta=0.2)
        fast = dataclasses.replace(INJECTION, launch_delta_v=300, delta_v=10)
        self.assertAlmostEqual(self._delta_v(fast) - base, 300, delta=0.01)
        spares = RestorationPolicy(orbit_spares=1, drift_years=None)
        self.assertAlmostEqual(self._delta_v(fast, spares) - base, 310, delta=0.01)
        # the injection altitude replaces that of the sizing
        given = self.SIZING.model_copy(update={"injection_altitude": 300e3})
        self.assertAlmostEqual(
            self._delta_v(INJECTION, sizing=given), self._delta_v(INJECTION)
        )

    def test_reference(self):
        """The transfers may be a value of the design."""
        space = DesignSpace(
            layout=walker_space(inclination=72, planes=2, per_plane=1),
            transfers=Fixed(INJECTION),
            wrong=Fixed(1),
        )
        design = space.enumerate()[0]
        schedule = DeploymentSchedule(years=5, planes_per_launch=None)
        capability = _capability(_satellites(2))
        plan = MissionPlan(schedule, transfers="transfers")
        mission = plan.plan_mission(design, design.layout, capability)
        self.assertGreater(mission.deployment.deployed, 0.2)
        plan = MissionPlan(schedule, transfers="wrong")
        with self.assertRaises(TypeError):
            plan.plan_mission(design, design.layout, capability)


if __name__ == "__main__":
    unittest.main()
