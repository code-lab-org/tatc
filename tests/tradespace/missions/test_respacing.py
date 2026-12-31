"""
Unit tests for the moves of the satellites left in a plane after others fail.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import math
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.analysis import collect_observations
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.sizing import SpacecraftSizing, get_argument_of_latitude, plan_transfer
from tatc.tradespace import (
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    Failures,
    MissionPlan,
    MissionTransfers,
    Observations,
    ObservationStudy,
    RestorationPolicy,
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
from tatc.tradespace.missions.mission import Capability, MissionWindows, evaluate_phases
from tatc.tradespace.missions.simulation import _Simulation
from tatc.tradespace.nodes import Infeasible

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
LEAVE = RestorationPolicy(restore=False, respacings=9, respace_years=0.05)


def _satellites(planes=1, per_plane=6, order=None):
    """Evenly spaced satellites, by position in an order along each plane."""
    order = order or range(per_plane)
    return [
        Satellite(
            name=f"{plane}-{position}",
            orbit=CircularOrbit(
                mean_altitude=550e3,
                inclination=60,
                right_ascension_ascending_node=30 * plane,
                true_anomaly=360 * slot / per_plane,
                epoch=START,
            ),
            instruments=[Instrument(field_of_regard=90)],
        )
        for plane in range(planes)
        for position, slot in enumerate(order)
    ]


def _layout(planes=1, per_plane=6):
    space = walker_space(inclination=60, planes=planes, per_plane=per_plane)
    return DesignSpace(layout=space).enumerate()[0].layout


def _widest(observations):
    """The widest gap between the satellites, whose positions are observed."""
    if observations.empty:
        return {"gap": 360.0}
    places = np.sort(observations["latitude"].to_numpy())
    return {"gap": float(np.diff(np.append(places, places[0] + 360)).max())}


def _capability(satellites, window_years=None, years=5):
    """A capability that observes the arguments of latitude of satellites."""

    def observe(moving, shift=timedelta(0)):
        orbits = [moving.get(s.name, s).orbit for s in satellites]
        return pd.DataFrame(
            {
                "satellite": [s.name for s in satellites],
                "latitude": [
                    get_argument_of_latitude(orbit, START + shift) for orbit in orbits
                ],
            }
        )

    windows = None
    if window_years is not None:
        windows = MissionWindows(
            years, window_years, lambda after, moving=None: observe(moving or {}, after)
        )
    return Capability(
        satellites,
        observe({}),
        _widest,
        windows=windows,
        observe=None if windows is not None else observe,
    )


def _plan(policy=LEAVE, planes=1, per_plane=6, schedule=None, **options):
    schedule = schedule or DeploymentSchedule(years=5)
    options.setdefault("capability", _capability(_satellites(planes, per_plane)))
    return schedule.plan(_layout(planes, per_plane), policy=policy, **options)


def _simulate(deployment, lives):
    """Simulates a mission of given lives (years) of the satellites of positions of
    planes, by generation (the others do not fail)."""

    def uniforms(key, dimensions):
        life = lives.get(key[1:], 30.0) if key[0] == 0 else 30.0
        return np.full(dimensions, -math.expm1(-life))

    # (of a rate of 1, in which no uniform number is 1)
    model = FailureModel(ExponentialLifetime(1.0))
    return _Simulation(deployment, model, 0, uniforms).run()


class TestRespacing(unittest.TestCase):
    """Test cases for the moves of satellites along their planes."""

    def _check_phases(self, deployment, history, expected):
        """Checks the start, satellites, and widest gap of each phase."""
        phases = history.phases(deployment.capability.satellites)
        rows = deployment.capability.evaluate(phases)
        found = rows[["start", "satellites", "gap"]].to_numpy()
        np.testing.assert_allclose(found, expected, atol=1e-3)
        return phases

    def test_left(self):
        """The satellites left spread evenly, each by the least that it can."""
        deployment = _plan()
        history = _simulate(deployment, {(0, 2, 0): 1.0})
        phases = self._check_phases(
            deployment, history, [[0, 6, 60], [1, 5, 120], [1.15, 5, 72]]
        )
        shifts = {"0-3": -24, "0-4": -12, "0-0": 12, "0-1": 24}
        self.assertEqual(phases[-1].shifts, shifts)
        self.assertEqual(phases[0].shifts, {})
        self.assertEqual(history.metrics()["respacings"], 4)
        self.assertEqual(
            deployment.planned().phases(deployment.capability.satellites)[0].shifts, {}
        )

    def test_order(self):
        """Satellites are spread in their order along the plane, whatever that of
        their positions."""
        order = [3, 0, 5, 2, 4, 1]
        deployment = _plan(capability=_capability(_satellites(order=order)))
        history = _simulate(deployment, {(0, 3, 0): 1.0})
        self._check_phases(
            deployment, history, [[0, 6, 60], [1, 5, 120], [1.15, 5, 72]]
        )

    def test_in_turn(self):
        """Satellites move again after others fail, until one is left."""
        deployment = _plan()
        lives = {(0, 2, 0): 1.0, (0, 5, 0): 2.0, (0, 0, 0): 2.0, (0, 1, 0): 3.0}
        history = _simulate(deployment, {**lives, (0, 3, 0): 4.0})
        rows = deployment.capability.evaluate(
            history.phases(deployment.capability.satellites)
        )
        settled = rows[rows["start"].round(2).isin([1.15, 2.15, 3.15])]
        np.testing.assert_allclose(settled["gap"], [72, 120, 180], atol=1e-3)
        self.assertEqual(rows["satellites"].iloc[-1], 1)
        self.assertEqual(rows["gap"].iloc[-1], 360)

    def test_interrupted(self):
        """A failure on the way changes where the satellites go."""
        policy = RestorationPolicy(
            restore=False, respacings=9, respace_years=0.5, detection_years=0.1
        )
        deployment = _plan(policy)
        history = _simulate(deployment, {(0, 2, 0): 1.0, (0, 5, 0): 1.2})
        self._check_phases(
            deployment,
            history,
            [[0, 6, 60], [1, 5, 120], [1.2, 4, 120], [1.8, 4, 90]],
        )

    def test_restored(self):
        """Satellites move back once the one that failed is restored."""
        policy = RestorationPolicy(
            procurement_years=0.9, respacings=2, respace_years=0.05
        )
        deployment = _plan(policy)
        history = _simulate(deployment, {(0, 2, 0): 1.0})
        self._check_phases(
            deployment,
            history,
            [[0, 6, 60], [1, 5, 120], [1.15, 5, 72], [2, 6, 72], [2.05, 6, 60]],
        )
        self.assertEqual(history.respacings, 8)
        # ... and stay where they are if they could not move back
        for respacings in (0, 1):
            policy = RestorationPolicy(
                procurement_years=0.9, respacings=respacings, respace_years=0.05
            )
            history = _simulate(_plan(policy), {(0, 2, 0): 1.0})
            self.assertEqual(history.respacings, 0)
            self.assertEqual(history.respaced, [])

    def test_restored_at_once(self):
        """Satellites stay, and keep their moves, if the one that failed is restored
        as soon as it is known."""
        for options in (
            {"ground_spares": 1},
            {"orbit_spares": 1, "drift_years": 0},
            {},
        ):
            with self.subTest(**options):
                policy = RestorationPolicy(respacings=2, respace_years=0.05, **options)
                history = _simulate(_plan(policy), {(0, 2, 0): 1.0})
                self.assertEqual([r.restored for r in history.restorations], [1.1])
                self.assertEqual(history.respacings, 0)
                self.assertEqual(history.respaced, [])
        # ... so that they can move after another fails, restored later
        policy = RestorationPolicy(
            respacings=2, respace_years=0.05, ground_spares=1, procurement_years=1
        )
        history = _simulate(_plan(policy), {(0, 2, 0): 1.0, (0, 5, 0): 3.0})
        self.assertEqual({r.time for r in history.respaced}, {3.15})
        self.assertEqual(history.respacings, 8)

    def test_moves_left(self):
        """A plane stays as it is once a satellite has no moves left, which one
        that replaces it has again, in its place."""
        policy = RestorationPolicy(restore=False, respacings=1, respace_years=0.05)
        lives = {(0, 2, 0): 1.0, (0, 5, 0): 2.5, (0, 0, 1): 0.5}
        history = _simulate(_plan(policy), lives)
        self.assertEqual(history.respacings, 4)
        self.assertEqual(history.shifted(4)[0, 0], 12)
        schedule = DeploymentSchedule(years=5, design_life=2)
        deployment = _plan(policy, schedule=schedule)
        history = _simulate(deployment, {(0, 2, 0): 1.95, (0, 2, 1): 0.5})
        # replaced before it is known that the first failed, and after the other did
        self.assertEqual({r.time for r in history.respaced}, {2.65, 4.0})
        self.assertEqual(history.shifted(2.7)[0, 3], -24)
        # (the replacement of the one that failed goes to its place)
        self.assertEqual(history.shifted(4.2), {})
        # those that replace the others while they are away take over there, and
        # then move back
        history = _simulate(deployment, {(0, 2, 0): 1.0})
        self.assertEqual(history.shifted(1.9)[0, 3], -24)
        self.assertEqual(history.shifted(2.02)[0, 3], -24)
        self.assertEqual(history.shifted(2.1), {})
        self.assertEqual(history.respacings, 8)

    def test_computed_time(self):
        """The time of a move is that of a transfer along the plane."""
        policy = RestorationPolicy(restore=False, respacings=1)
        deployment = _plan(policy, transfers=MissionTransfers(delta_v=5))
        history = _simulate(deployment, {(0, 2, 0): 1.0})
        days = (history.respaced[0].time - 1.1) * 365.25
        orbit = deployment.capability.satellites[0].orbit
        expected = max(
            plan_transfer(orbit, START, phase_change=change, delta_v=5).duration
            / timedelta(days=1)
            for change in (-24, 24)
        )
        self.assertAlmostEqual(days, expected, places=3)
        self.assertLess(days, 10)

    def test_infeasible(self):
        """A plane along which satellites cannot move is infeasible when it is
        planned, whether or not any fails, unless the time is given."""
        satellites = [
            satellite.model_copy(
                update={
                    "orbit": satellite.orbit.model_copy(update={"mean_altitude": 8e6})
                }
            )
            for satellite in _satellites()
        ]
        options = {
            "capability": _capability(satellites),
            "transfers": MissionTransfers(delta_v=20),
        }
        with self.assertRaisesRegex(Infeasible, "225 minutes"):
            _plan(RestorationPolicy(restore=False, respacings=1), **options)
        _plan(LEAVE, **options)

    def test_other_planes(self):
        """Only the satellites of the plane of one that failed move."""
        deployment = _plan(planes=2)
        history = _simulate(deployment, {(1, 2, 0): 1.0})
        self.assertEqual({r.plane for r in history.respaced}, {1})

    def test_reconfigured(self):
        """Satellites moved to another plane arrive in its places, with the moves
        that they have left."""
        stage = Stage([1], 2.0, reconfigure=[0], transfer_years=0.1)
        policy = RestorationPolicy(restore=False, respacings=1, respace_years=0.05)
        for respacings, moves in ((1, 4), (2, 8)):
            policy = RestorationPolicy(
                restore=False, respacings=respacings, respace_years=0.05
            )
            deployment = _plan(policy, planes=2, stages=[stage])
            history = _simulate(deployment, {(0, 2, 0): 1.0})
            self.assertEqual(history.shifted(1.9)[0, 3], -24)
            self.assertTrue(all(r.end == 2 for r in history.respaced if r.plane == 0))
            self.assertEqual(history.respacings, moves)

    def test_reconfigured_in_turn(self):
        """Satellites keep count of their moves through a plane that is reconfigured
        while they are on their way to it."""
        policy = RestorationPolicy(restore=False, respacings=1, respace_years=0.05)
        for second in (2.5, 2.05):
            with self.subTest(second=second):
                stages = [
                    Stage([1], 2.0, reconfigure=[0], transfer_years=0.1),
                    Stage([2], second, reconfigure=[1], transfer_years=0.1),
                ]
                deployment = _plan(policy, planes=3, stages=stages)
                history = _simulate(deployment, {(0, 2, 0): 1.0})
                self.assertEqual(len(history.moves), 10)
                self.assertEqual(history.respacings, 4)
                self.assertEqual({r.plane for r in history.respaced}, {0})

    def test_launch(self):
        """Satellites lost in a launch are missing from their plane."""
        schedule = DeploymentSchedule(years=5, launch_capacity=3, launch_interval=0.5)
        policy = RestorationPolicy(restore=False, respacings=3, respace_years=0.05)
        deployment = _plan(policy, schedule=schedule)
        history = next(
            history
            for history in (
                deployment.simulate(FailureModel(launch=0.5), seed) for seed in range(9)
            )
            if [launch.failed for launch in history.launches] == [False, True]
        )
        rows = deployment.capability.evaluate(
            history.phases(deployment.capability.satellites)
        )
        self.assertAlmostEqual(rows["start"].iloc[-1], 0.65)
        self.assertAlmostEqual(rows["gap"].iloc[-1], 120, places=3)

    def test_windows(self):
        """The places of satellites are those of the dates of the windows."""
        capability = _capability(_satellites(), 0.5)
        deployment = _plan(capability=capability)
        history = _simulate(deployment, {(0, 2, 0): 1.0})
        rows = capability.evaluate(history.phases(capability.satellites))
        self.assertGreater(len(rows), 9)
        after = rows[rows["start"] > 1.149]
        np.testing.assert_allclose(after["gap"], 72, atol=1e-3)

    def test_periods(self):
        """The periods of cash flows follow the moves of satellites."""
        deployment = _plan()
        history = _simulate(deployment, {(0, 2, 0): 1.0})
        periods = _periods(history)
        values = periods.metric("gap")
        np.testing.assert_allclose(values.ravel(), [60, 120, 72], atol=1e-3)

    def test_decision(self):
        """The rule of a stage reads the capability of satellites where they are."""
        seen = []

        def rule(decision):
            seen.append(decision.capability["gap"])
            return False

        deployment = _plan(planes=2, stages=[Stage([1], [1.12, 1.5], rule)])
        _simulate(deployment, {(0, 2, 0): 1.0})
        np.testing.assert_allclose(seen, [120, 72], atol=1e-3)

    def test_validation(self):
        """Arguments that cannot be respaced raise errors."""
        with self.assertRaisesRegex(ValueError, "respacings"):
            RestorationPolicy(respacings=-1)
        with self.assertRaisesRegex(ValueError, "respace_years"):
            RestorationPolicy(respacings=1, respace_years=-1)
        with self.assertRaisesRegex(ValueError, "respace_years"):
            _plan(RestorationPolicy(restore=False, respacings=1))
        with self.assertRaisesRegex(ValueError, "satellites of a capability"):
            _plan(capability=None)
        satellites = _satellites()
        still = Capability(satellites, pd.DataFrame({"satellite": []}), _widest)
        with self.assertRaisesRegex(ValueError, "in other places"):
            _plan(capability=still)
        with self.assertRaisesRegex(ValueError, "windows, or a function"):
            still(["0-0"], shifts={"0-0": 1.0})
        orbit = satellites[1].orbit.model_copy(update={"true_anomaly": 50})
        satellites[1] = satellites[1].model_copy(update={"orbit": orbit})
        with self.assertRaisesRegex(ValueError, "evenly spaced"):
            _plan(capability=_capability(satellites))
        deployment = _plan()
        with self.assertRaisesRegex(ExactExpectationsError, "keep their places"):
            exact_expectations(deployment, FailureModel(), deployment.capability)
        history = _simulate(deployment, {(0, 2, 0): 1.0})
        phases = history.phases(deployment.capability.satellites)
        with self.assertRaisesRegex(ValueError, "away from their places"):
            evaluate_phases(phases, pd.DataFrame({"satellite": []}), _widest)


class TestRespacingStudy(unittest.TestCase):
    """Test cases for studies of satellites that move after others fail."""

    POINTS = generate_points_fibonacci_lattice(4e6)

    def _study(self, policy, **options):
        observations = Observations(
            Targets(lambda seed: self.POINTS, seed=0), START, timedelta(hours=6)
        )
        return ObservationStudy(
            DesignSpace(
                layout=walker_space(inclination=60, planes=1, per_plane=6),
                failure_seed=Uncertain.seed(),
            ),
            lambda design: _satellites(),
            observations,
            lambda found: {"count": float(len(found))},
            layout="layout",
            plan=MissionPlan(DeploymentSchedule(years=5), policy=policy, **options),
            failures=Failures(
                FailureModel(ExponentialLifetime(0.1)), seed="failure_seed", histories=4
            ),
        )

    def test_observations(self):
        """A study observes satellites where they moved, as an analysis does."""
        study = self._study(LEAVE)
        design = study.space.sample(1, seed=0)[0]
        mission = study.mission_of(design)
        found = 0
        for seed in range(3):
            history = mission.deployment.simulate(
                FailureModel(ExponentialLifetime(0.1)), seed
            )
            phases = history.phases(mission.capability.satellites)
            rows = mission.capability.evaluate(phases)
            index = next((i for i, phase in enumerate(phases) if phase.shifts), None)
            if index is None:
                continue
            found += 1
            phase, count = phases[index], 0
            for satellite in _satellites():
                if satellite.name not in phase.satellites:
                    continue
                orbit = satellite.orbit
                anomaly = orbit.true_anomaly + phase.shifts.get(satellite.name, 0)
                moved = orbit.model_copy(update={"true_anomaly": anomaly % 360})
                count += len(
                    collect_observations(
                        self.POINTS,
                        satellite.model_copy(update={"orbit": moved}),
                        START,
                        START + timedelta(hours=6),
                    )
                )
            self.assertEqual(rows["count"].iloc[index], count)
        self.assertGreater(found, 0)

    def test_sizing(self):
        """Satellites are sized for the velocity of the moves computed."""
        found = []
        for respacings, years in ((0, None), (3, None), (3, 0.1)):
            policy = RestorationPolicy(
                restore=False, respacings=respacings, respace_years=years
            )
            study = self._study(
                policy,
                transfers=MissionTransfers(delta_v=10),
                sizing=SpacecraftSizing(
                    dry_mass=50,
                    design_life=5,
                    drag_area=0.5,
                    specific_impulse=220,
                    disposal=None,
                ),
            )
            found.append(
                study.mission_of(study.space.sample(1, seed=0)[0]).sizing["delta-v"]
            )
        self.assertAlmostEqual(found[1] - found[0], 30, places=6)
        self.assertAlmostEqual(found[2], found[0], places=6)

    def test_histories(self):
        """The evaluation of a study with failures counts the moves."""
        study = self._study(LEAVE)
        record = study.mission_of(study.space.sample(1, seed=1)[0]).histories()
        self.assertIn("respacings", " ".join(record.columns))


if __name__ == "__main__":
    unittest.main()
