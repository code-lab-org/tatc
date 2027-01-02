"""
Unit tests for the transfers of the satellites of missions between orbits.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import dataclasses
import math
import unittest
import unittest.mock
import warnings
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
    OrderPolicy,
    RecordedDelay,
    RestorationPolicy,
    SatelliteCost,
    Stage,
    Targets,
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
    evaluate_phases,
)
from tatc.tradespace.missions.simulation._lives import Lives
from tatc.tradespace.missions.transfers import check_transfers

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

    def test_delta_v(self):
        """More delta-v brings satellites to their planes sooner."""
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

    def test_expected_spares(self):
        """The rule of a plane expects its first spares when they arrive, and does not
        know the ages of satellites on their way."""
        states = {0: [], 1: [], 2: []}

        def rule(state):
            states[state.plane].append(state)
            return 0

        policy = RestorationPolicy(resupply=OrderPolicy(rule, 2, 0.1), drift_years=0)
        deployment = _plan(policy=policy)
        deployment.simulate(FailureModel(), 1)
        arrivals = {l.plane: l.arrivals for l in deployment.launches}
        self.assertGreater(arrivals[0][-1], 0.5)
        for plane, items in states.items():
            for state in items:
                coming = [a - state.time for a in arrivals[plane][1:] if a > state.time]
                with self.subTest(plane=plane, time=state.time):
                    self.assertEqual(len(state.ordered), len(coming))
                    for when, expected in zip(state.ordered, coming):
                        self.assertAlmostEqual(when, expected)
                    self.assertEqual(state.spares, 2 - len(coming))
                    there = arrivals[plane][0] <= state.time
                    self.assertEqual(len(state.ages), int(there))

    def test_infeasible_spares(self):
        """A design whose spares cannot cross their planes is infeasible when it is
        planned, whether or not any satellite fails, unless the time is given or
        satellites are not restored."""
        options = {
            "transfers": MissionTransfers(delta_v=20),
            "capability": _capability(_satellites(3, altitude=8e6)),
        }
        for spares in (0, 1):  # (a restoration that is not needed is a spare)
            policy = RestorationPolicy(orbit_spares=spares, drift_years=None)
            with self.subTest(spares=spares):
                with self.assertRaisesRegex(Infeasible, "225 minutes"):
                    _plan(policy=policy, **options)
                _plan(policy=dataclasses.replace(policy, drift_years=0.1), **options)
                _plan(policy=dataclasses.replace(policy, restore=False), **options)

    def test_exact_expectations(self):
        """Exact expectations do not apply to satellites that arrive in turn."""
        deployment = _plan()
        with self.assertRaises(ExactExpectationsError):
            exact_expectations(deployment, FailureModel(), deployment.capability)

    def test_start(self):
        """Without the period of a capability, the first launch is at the epoch of
        the satellites."""
        satellites = _satellites(3)
        names = pd.DataFrame({"satellite": [s.name for s in satellites]})
        deployment = _plan(capability=Capability(satellites, names, _count))
        self.assertEqual(deployment.launches, _plan().launches)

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
        """A stage that needs more delta-v is infeasible."""
        stage = Stage([1], 1.0, reconfigure=[0], transfer_years=None)
        with self.assertRaises(Infeasible):
            self._plan(MissionTransfers(delta_v=20), stage).planned()
        with self.assertRaisesRegex(ValueError, "delta_v"):
            self._plan(None, stage)


class TestTransfersMeetFailures(unittest.TestCase):
    """Test cases for satellites that fail, or are moved or replaced, while others
    are on their way."""

    OBSERVING = dataclasses.replace(INJECTION, observe=True)
    SLOW = MissionTransfers(injection_altitude=516e3, delta_v=80, acceleration=2e-5)
    SPARES = RestorationPolicy(detection_years=0.02, ground_spares=2)

    @staticmethod
    def _reconfigured(transfers, stage, policy=DEGRADE, planes=2, **schedule):
        """Plans planes, the last of which is that of a stage, at 700 km."""
        satellites = _satellites(planes)
        satellites[-1] = _satellites(planes, altitude=700e3)[-1]
        return DeploymentSchedule(**{"years": 5, **schedule}).plan(
            _layout(planes),
            stages=[stage],
            policy=policy,
            capability=_capability(satellites, 0.25),
            transfers=transfers,
        )

    def test_replaced_before_launch(self):
        """A satellite that flies after its own replacement is a spare, and does not
        cut the time for which the replacement operates."""
        satellites = _satellites(3)
        deployment = _plan(
            transfers=self.OBSERVING,
            schedule=DeploymentSchedule(
                years=10, design_life=3, planes_per_launch=None
            ),
            capability=_capability(satellites, 0.25, years=10),
        )
        model = FailureModel(launch_delay_years=RecordedDelay([0.0, 4.0]))
        history = next(
            history
            for history in (deployment.simulate(model, seed) for seed in range(100))
            if [l.late for l in history.launches[:6]] == [0, 0, 0, 4, 4, 4]
            and history.launches[0].purpose == "replacement"
        )
        replacements, late = history.launches[:3], history.launches[3:6]
        self.assertEqual({l.purpose for l in replacements}, {"replacement"})
        self.assertEqual({l.purpose for l in late}, {"deployment"})
        for launch in replacements:
            spans = history.operating[launch.plane, 0]
            self.assertAlmostEqual(spans[0][0], launch.arrivals[0])
            self.assertAlmostEqual(
                sum(stop - start for start, stop in spans), 10 - launch.arrivals[0]
            )
        self.assertEqual(
            sorted(since for since, _, _ in history.parked),
            sorted(launch.arrivals[0] for launch in late),
        )

    def test_replacement_lost(self):
        """A planned replacement that fails on its way decides a stage."""
        asked = []
        stage = Stage([2], rule=lambda d: asked.append(d.time), on_failure=True)
        deployment = _plan(
            schedule=DeploymentSchedule(years=5, design_life=3, planes_per_launch=None),
            policy=dataclasses.replace(DEGRADE, detection_years=0.1),
            stages=[stage],
        )

        def live(_, plane, __, generation, start=0.0):
            # (the replacement in plane 0, which takes months to arrive, fails)
            return 0.01 if (plane, generation) == (0, 1) and start > 0 else math.inf

        with unittest.mock.patch.object(Lives, "draw", live):
            history = deployment.simulate(FailureModel(ExponentialLifetime(1)), 0)
        self.assertEqual(history.failures, [])
        (lost,) = {l.time for l in history.launches if l.purpose == "replacement"}
        self.assertEqual(len(asked), 1)
        self.assertAlmostEqual(asked[0], lost + 0.11)

    def test_unplanned_spares(self):
        """A restoration that is not needed waits in orbit, so that computing the
        time of spares needs a delta-v without any planned."""
        policy = RestorationPolicy(drift_years=None, procurement_years=0.4)
        schedule = DeploymentSchedule(years=10, design_life=1)
        for transfers in (None, INJECTION):
            with self.assertRaisesRegex(ValueError, "delta_v"):
                _plan(policy=policy, transfers=transfers, schedule=schedule)
        # (not to degrade)
        _plan(policy=dataclasses.replace(policy, restore=False))
        deployment = _plan(
            policy=policy,
            transfers=dataclasses.replace(INJECTION, delta_v=10),
            schedule=schedule,
        )
        model = FailureModel(ExponentialLifetime(3.0))
        sources = {
            item.source
            for seed in range(10)
            for item in deployment.simulate(model, seed).restorations
        }
        self.assertIn("orbit", sources)

    def test_restored_before_arrival(self):
        """A satellite launched straight to a plane to restore one that failed on
        its way there does not observe from the transfer orbit of the other."""
        capability = _capability(_satellites(3), 0.25)
        deployment = _plan(
            transfers=self.OBSERVING, capability=capability, policy=self.SPARES
        )
        model = FailureModel(ExponentialLifetime(3.0))
        restored = 0
        for seed in range(20):
            history = deployment.simulate(model, seed)
            arrivals = {item.plane: item for item in history.transfers}
            for item in history.restorations:
                arrival = arrivals.get(item.plane)
                if arrival is None or item.restored >= arrival.arrival:
                    continue
                restored += 1
                self.assertLess(arrival.end, item.restored)
                self.assertNotIn((item.plane, 0), history.in_transfer(item.restored))
                for phase in history.phases(capability.satellites):
                    if phase.start >= item.restored:
                        self.assertNotIn(f"{item.plane}-0", phase.transfers)
        self.assertGreater(restored, 0)

    def test_availability(self):
        """Satellites restored before the others would arrive are not available
        for longer than is possible."""
        deployment = _plan(
            policy=self.SPARES,
            schedule=DeploymentSchedule(years=1, planes_per_launch=None),
        )
        model = FailureModel(launch=0.5)
        failed = 0
        for seed in range(10):
            history = deployment.simulate(model, seed)
            early = [r for r in history.restorations if r.restored < 0.2]
            failed += len(early) == 3
            self.assertLessEqual(history.metrics()["availability"], 1 + 1e-9)
        self.assertGreater(failed, 0)

    def test_replacement_on_the_way(self):
        """A planned replacement on its way to a plane that is reconfigured goes on
        to take over from the satellite moved from there."""
        stage = Stage([1], 2.1, reconfigure=[0], transfer_years=0.01)
        history = self._reconfigured(self.SLOW, stage, design_life=2).planned()
        launch = next(l for l in history.launches if l.purpose == "replacement")
        self.assertAlmostEqual(launch.time, 2)
        arrival = launch.arrivals[0]
        self.assertGreater(arrival, 2.1)
        spans = history.operating[1, 0]
        self.assertAlmostEqual(spans[0][0], 2.11)
        self.assertAlmostEqual(spans[0][1], arrival + 0.01)
        self.assertAlmostEqual(spans[1][0], arrival + 0.01)
        # ... which does not deploy the plane again
        self.assertAlmostEqual(history.deployed, 2.11)

    def test_replacement_after_reconfiguration(self):
        """Replacements of satellites moved to another plane are launched to it."""
        stage = Stage([1], 1.0, reconfigure=[0], transfer_years=0.01)
        history = self._reconfigured(self.SLOW, stage, design_life=2).planned()
        first, second, *_ = history.launches
        self.assertEqual(second.purpose, "replacement")
        raises = [launch.transfers[0] for launch in (first, second)]
        self.assertAlmostEqual(
            raises[0].maneuvers[-1].final_altitude
            - raises[1].maneuvers[-1].final_altitude,
            100e3,
            delta=1,
        )
        self.assertLess(raises[1].duration, 0.8 * raises[0].duration)
        self.assertAlmostEqual(history.operating[1, 0][1][0], second.arrivals[0])
        # ... with the others of a shared launch, for their places
        history = self._reconfigured(
            INJECTION,
            Stage([2], 1.0, reconfigure=[0], transfer_years=0.01),
            planes=3,
            design_life=2,
            planes_per_launch=None,
        ).planned()
        launches = {
            launch.plane: launch
            for launch in history.launches
            if launch.generation == 1
        }
        planned = history.deployment.planner.inject([(2, 0), (1, 0)], 2.0)
        self.assertEqual(launches[0].transfers + launches[1].transfers, planned)
        self.assertNotEqual(launches[1].transfers[0].duration, timedelta(0))

    def test_lost_restorations(self):
        """A restoration lost on its way to a plane that is reconfigured is made
        again, from the failure of the position."""
        stage = Stage([1], 2.1, reconfigure=[0], transfer_years=0.1)
        policy = RestorationPolicy(detection_years=0.02)
        deployment = self._reconfigured(self.SLOW, stage, policy)
        model = FailureModel(ExponentialLifetime(3.0))
        moved = 0
        for seed in range(60):
            history = deployment.simulate(model, seed)
            history.metrics()
            for item in history.restorations:
                self.assertGreater(item.restored, item.failed)
            arrivals = {move.arrival for move in history.moves}
            moved += any(item.restored in arrivals for item in history.restorations)
        self.assertGreater(moved, 0)

    def test_restoration_not_needed(self):
        """A restoration that a planned replacement precedes is not of a failure
        of the new plane, to which a satellite is moving."""
        deployment = self._reconfigured(
            self.SLOW,
            Stage([1], 0.95, reconfigure=[0], transfer_years=None),
            RestorationPolicy(detection_years=0.02),
            design_life=0.7,
        )
        model = FailureModel(ExponentialLifetime(3.0))
        for seed in range(30):
            history = deployment.simulate(model, seed)
            for item in history.restorations:
                self.assertIsNotNone(item.failed)

    def test_observing_until_moved(self):
        """A satellite reconfigured on its way first arrives, whether or not it
        observes until then."""
        moves = []
        for observe in (False, True):
            history = self._reconfigured(
                dataclasses.replace(INJECTION, observe=observe),
                Stage([2], 0.1, reconfigure=[0], transfer_years=0.01),
                planes=3,
                planes_per_launch=None,
            ).planned()
            moves.append([(m.plane, m.time, m.arrival) for m in history.moves])
            arrival = max(history.launches[0].arrivals)
            self.assertAlmostEqual(history.operating[2, 0][0][0], arrival + 0.01)
        self.assertGreater(arrival, 0.2)
        self.assertEqual(history.operating[0, 0], [(0, arrival)])
        self.assertEqual(history.transfers[0].end, arrival)
        self.assertEqual(moves[0], moves[1])

    def test_observing_until_lost(self):
        """One that fails on its way to a plane that is reconfigured is restored
        in its new position."""
        deployment = self._reconfigured(
            self.OBSERVING,
            Stage([2], 0.05, reconfigure=[0], transfer_years=0.01),
            self.SPARES,
            planes=3,
            planes_per_launch=None,
        )
        arrival = max(deployment.launches[0].arrivals)
        model = FailureModel(ExponentialLifetime(3.0))
        lost = 0
        for seed in range(20):
            history = deployment.simulate(model, seed)
            stop = history.operating[0, 0][0][1]
            if 0.05 < stop < arrival:
                lost += 1
                self.assertIn((stop, 2), [(f.time, f.plane) for f in history.failures])
                self.assertIn(
                    (stop, 2), [(r.failed, r.plane) for r in history.restorations]
                )
            self.assertLessEqual(history.metrics()["availability"], 1 + 1e-9)
        self.assertGreater(lost, 0)

    def test_stages_in_turn(self):
        """A satellite on its way to a plane that a later stage reconfigures goes
        on to that of the later stage, for which none is built."""
        for observe in (False, True):
            with self.subTest(observe=observe):
                deployment = _plan(
                    transfers=dataclasses.replace(self.SLOW, observe=observe),
                    schedule=DeploymentSchedule(years=8),
                    capability=_capability(_satellites(3), 0.25, years=8),
                    stages=[
                        Stage([1], 0.05, reconfigure=[0], transfer_years=0.1),
                        Stage([2], 0.1, reconfigure=[1], transfer_years=0.1),
                    ],
                )
                history = deployment.planned()
                self.assertEqual(len(history.launches), 1)
                arrival = history.launches[0].arrivals[0]
                self.assertGreater(arrival, 0.1)
                self.assertNotIn((1, 0), history.operating)
                ((start, stop),) = history.operating[2, 0]
                self.assertAlmostEqual(start, arrival + 0.2)
                self.assertEqual(stop, 8)
                self.assertAlmostEqual(history.deployed, start)
                self.assertLessEqual(history.metrics()["availability"], 1)

    def test_replacements_in_turn(self):
        """Planned replacements of a plane that stages reconfigured in turn fly to
        the last, where alone they fail, also without transfers."""
        deployment = _plan(
            4,
            transfers=None,
            policy=RestorationPolicy(detection_years=0.02),
            schedule=DeploymentSchedule(years=5, design_life=1),
            stages=[
                Stage([2], 0.5, reconfigure=[0]),
                Stage([3], 1.98, reconfigure=[2], transfer_years=0.4),
            ],
        )
        history = deployment.planned()
        self.assertEqual(history.operating[2, 0], [(0.5, 1), (1, 1.98)])
        self.assertEqual(history.operating[3, 0], [(2, 3), (3, 4), (4, 5)])
        model = FailureModel(ExponentialLifetime(2.0))
        for seed in range(20):
            history = deployment.simulate(model, seed)
            for _, stop in history.operating.get((2, 0), ()):
                self.assertLessEqual(stop, 1.98)
            ends = [stop for _, stop in history.operating.get((3, 0), ())]
            for failure in history.failures:
                if failure.plane == 3 and failure.time > 2:
                    # (or of the satellite on its way there)
                    self.assertTrue(failure.time in ends or failure.time < 2.38)

    def test_late_replacement(self):
        """A replacement that would arrive after the mission is not launched."""
        for years, launches in ((5, 1), (5.5, 2)):
            for sustained in (False, True):
                schedule = DeploymentSchedule(
                    years=years, design_life=4.9, sustained=sustained
                )
                deployment = _plan(1, transfers=self.SLOW, schedule=schedule)
                expected = 2 if sustained else launches
                self.assertEqual(len(deployment.launches), expected)
                if not sustained:
                    self.assertEqual(len(deployment.production), launches)

    def test_late_restoration(self):
        """A spare on the ground is not launched if it would arrive after the
        mission."""
        deployment = _plan(
            1,
            transfers=self.SLOW,
            policy=self.SPARES,
            schedule=DeploymentSchedule(years=2),
        )
        model = FailureModel(ExponentialLifetime(1.0))
        late = 0
        for seed in range(40):
            history = deployment.simulate(model, seed)
            late += any(1.8 < failure.time for failure in history.failures)
            for launch in history.launches:
                self.assertLess(launch.time + deployment.planner.restore(0, [0])[0], 2)
        self.assertGreater(late, 0)

    def test_inclinations(self):
        """Planes of different inclinations do not share a launch from an injection
        orbit."""
        satellites = _satellites(4)
        for k in (1, 3):
            orbit = satellites[k].orbit.model_copy(update={"inclination": 60})
            satellites[k] = satellites[k].model_copy(update={"orbit": orbit})
        capability = _capability(satellites)
        deployment = _plan(4, capability=capability)
        vehicles = {}
        for launch in deployment.launches:
            vehicles.setdefault(launch.vehicle, set()).add(launch.plane)
        self.assertEqual(sorted(map(sorted, vehicles.values())), [[0, 2], [1, 3]])
        self.assertLess(deployment.deployed, 1)
        # ... but do without
        for transfers in (None, MissionTransfers(delta_v=10)):
            deployment = _plan(4, capability=capability, transfers=transfers)
            self.assertEqual(len({l.vehicle for l in deployment.launches}), 1)

    def test_unfinished(self):
        """A deployment whose satellites arrive after the mission is not done."""
        schedule = DeploymentSchedule(years=0.3, planes_per_launch=None)
        self.assertEqual(_plan(schedule=schedule).deployed, math.inf)
        self.assertLess(_plan(2, schedule=schedule).deployed, 0.3)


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

    def test_windows(self):
        """Windows further apart than the transfers take are warned of."""
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            for years in (0.1, 0.5):  # (the last arrives after 0.53 years)
                _plan(
                    transfers=self.TRANSFERS,
                    capability=_capability(_satellites(3), years),
                )
            # satellites that do not observe on the way need no windows then
            _plan(capability=_capability(_satellites(3), 2.5))
        with self.assertWarnsRegex(UserWarning, "shorter window_years"):
            _plan(transfers=self.TRANSFERS, capability=_capability(_satellites(3), 2.5))

    def test_one_window(self):
        """Phases with satellites in transfer are not evaluated from observations of
        their places."""
        capability = _capability(_satellites(3), 0.25)
        deployment = _plan(transfers=self.TRANSFERS, capability=capability)
        phases = deployment.phases(capability.satellites)
        with self.assertRaisesRegex(ValueError, "Capability.evaluate"):
            evaluate_phases(phases, capability.observations, _count)
        rows = evaluate_phases(phases[-1:], capability.observations, _count)
        self.assertEqual(list(rows["count"]), [3])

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

    def test_income(self):
        """Income that depends on a metric reads that of the phases, in which
        satellites are in their transfer orbits."""
        names = [satellite.name for satellite in _satellites(3)]

        def observe(_, moving=None):
            placed = [name not in (moving or {}) for name in names]
            return pd.DataFrame({"satellite": names, "placed": placed})

        capability = Capability(
            _satellites(3),
            observe(None),
            lambda observations: {"placed": float(observations["placed"].sum())},
            windows=MissionWindows(5, 0.25, observe),
        )
        deployment = _plan(transfers=self.TRANSFERS, capability=capability)
        history = deployment.planned()
        periods = _periods(history)
        values = periods.metric("placed")
        self.assertEqual(sorted(set(values.ravel())), [0, 1, 2, 3])
        phases = capability.evaluate(history.phases(capability.satellites))
        self.assertAlmostEqual(
            float((values * periods.duration).sum()),
            float((phases["placed"] * phases["duration"]).sum()),
        )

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
    """Test cases for the delta-v of transfers in the sizing of satellites."""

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
        """The delta-v of the transfers adds to the budget."""
        base = self._delta_v(None)
        self.assertAlmostEqual(self._delta_v(INJECTION) - base, 152.2, delta=0.2)
        fast = dataclasses.replace(INJECTION, launch_delta_v=300, delta_v=10)
        self.assertAlmostEqual(self._delta_v(fast) - base, 300, delta=0.01)
        spares = RestorationPolicy(orbit_spares=1, drift_years=None)
        self.assertAlmostEqual(self._delta_v(fast, spares) - base, 310, delta=0.01)
        # ... for each time that a satellite may move: as a spare, and by stages in
        # turn, but not by those that are not, or whose times are given
        chain = [
            Stage([1], 1.0, reconfigure=[0], transfer_years=None),
            Stage([2], 4.0, reconfigure=[1], transfer_years=None),
        ]
        given = dataclasses.replace(chain[1], transfer_years=0.1)
        early = dataclasses.replace(chain[1], times=0.5)
        apart = dataclasses.replace(chain[1], reconfigure=[3])
        for stages, policy, moves in (
            (chain, DEGRADE, 2),
            (chain[::-1], DEGRADE, 2),
            (chain, spares, 3),
            ([chain[0], given], DEGRADE, 1),
            ([chain[0], early], DEGRADE, 1),
            ([chain[0], apart], DEGRADE, 1),
        ):
            with self.subTest(stages=stages):
                found = check_transfers(fast, policy, stages, None)
                self.assertEqual(found, moves)
                sized = fast.size(self.SIZING, _satellites(1)[0], found)
                once = fast.size(self.SIZING, _satellites(1)[0])
                self.assertAlmostEqual(
                    sized.other_delta_v - once.other_delta_v, 10 * moves
                )
        # the injection altitude replaces that of the sizing
        given = self.SIZING.model_copy(update={"injection_altitude": 300e3})
        self.assertAlmostEqual(
            self._delta_v(INJECTION, sizing=given), self._delta_v(INJECTION)
        )
        # ... with its apogee and inclination
        for apogee in (400e3, 800e3):
            given = SpacecraftSizing(
                **{
                    **self.SIZING.model_dump(),
                    "injection_altitude": 300e3,
                    "injection_apogee_altitude": apogee,
                    "injection_inclination": 70,
                }
            )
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
