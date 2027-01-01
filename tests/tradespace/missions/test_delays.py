"""
Unit tests for the delays of launches and satellites, stand-downs after launches
that fail, and stages decided when a failure is known.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import unittest
import unittest.mock
import warnings

import numpy as np

from tatc.tradespace import (
    DeploymentSchedule,
    DesignSpace,
    ExponentialDelay,
    ExponentialLifetime,
    FailureModel,
    RecordedDelay,
    RestorationPolicy,
    Stage,
    TriangularDelay,
    walker_space,
)
from tatc.tradespace.missions.events import count_launches
from tatc.tradespace.missions.expectations import (
    ExactExpectationsError,
    exact_expectations,
)
from tatc.tradespace.missions.simulation import Simulation
from tatc.tradespace.missions.simulation._launches import Launches

FLY_ON = RestorationPolicy(restore=False, detection_years=0.1)


def _layout(planes=1, per_plane=1):
    (design,) = DesignSpace(
        layout=walker_space(
            inclination=55.0, planes=planes, per_plane=per_plane, relative_spacing=0
        )
    ).enumerate()
    return design.layout


def _seed(deployment, model, failed):
    """The first seed with which the launches that fail are those given."""
    return next(
        seed
        for seed in range(10_000)
        if [
            k
            for k, launch in enumerate(deployment.simulate(model, seed).launches)
            if launch.failed
        ]
        == failed
    )


class TestDelays(unittest.TestCase):
    """
    Tests the distributions of delays.
    """

    def test_by_type(self):
        """Launches and satellites of one type may be late."""
        deployment = DeploymentSchedule(years=5).plan(
            {"old": _layout(), "new": _layout()}, policy=FLY_ON
        )
        model = FailureModel(launch_delay_years={"old": 0.0, "new": 1.5})
        self.assertTrue(model.holds_launches and model.is_random)
        history = deployment.simulate(model, 0)
        self.assertEqual(
            {launch.kind: launch.late for launch in history.launches},
            {"old": 0.0, "new": 1.5},
        )
        none = FailureModel(
            launch_delay_years={"old": 0.0}, production_delay_years={"old": 0.0}
        )
        self.assertFalse(none.holds_launches or none.is_random)
        with self.assertRaises(ValueError):
            none.launch_delay_of("new")
        with self.assertRaises(ValueError):
            FailureModel(launch_delay_years={"old": -1.0})
        # a satellite of each type fails at once, and another is produced
        policy = RestorationPolicy(detection_years=0.0)
        deployment = DeploymentSchedule(years=5).plan(
            {"old": _layout(), "new": _layout()}, policy=policy
        )
        model = FailureModel(
            ExponentialLifetime(0.5), production_delay_years={"old": 0.0, "new": 0.25}
        )
        history = deployment.simulate(model, 1)
        years = {"old": 0.0, "new": 0.25}
        made = [b for b in history.production if b.purpose == "restoration"]
        self.assertEqual({batch.kind for batch in made}, {"old", "new"})
        for batch in made:
            self.assertAlmostEqual(batch.end - batch.begin, years[batch.kind])

    def test_distributions(self):
        """Delays follow their distributions, whose means they give."""
        uniform = (np.arange(20_000) + 0.5) / 20_000
        for delay, least, most, median in (
            (ExponentialDelay(0.5, least=0.2), 0.2, np.inf, 0.2 + 0.5 * np.log(2)),
            (TriangularDelay(0.5, 1.0, 2.5), 0.5, 2.5, 2.5 - 1.5**0.5),
            (TriangularDelay(0.0, 0.0, 1.0), 0.0, 1.0, 1 - 0.5**0.5),
            (TriangularDelay(0.0, 1.0, 1.0), 0.0, 1.0, 0.5**0.5),
            (RecordedDelay([0.3, 0.1, 0.8]), 0.1, 0.8, 0.3),
        ):
            with self.subTest(delay=delay):
                years = np.array([delay.from_uniform(u) for u in uniform])
                self.assertTrue(np.all(np.diff(years) >= 0))
                self.assertGreaterEqual(years.min(), least)
                self.assertLessEqual(years.max(), most)
                self.assertAlmostEqual(years.mean(), delay.mean, places=3)
                self.assertAlmostEqual(delay.from_uniform(0.5), median)

    def test_validation(self):
        """Delays are not negative, and are numbers or distributions."""
        for make in (
            lambda: ExponentialDelay(-1),
            lambda: ExponentialDelay(1, least=-1),
            lambda: TriangularDelay(1, 1, 1),
            lambda: TriangularDelay(-1, 0, 1),
            lambda: TriangularDelay(0, 2, 1),
            lambda: RecordedDelay([]),
            lambda: RecordedDelay([0.1, -0.1]),
            lambda: RecordedDelay([float("nan")]),
            lambda: FailureModel(launch_delay_years=-1),
            lambda: FailureModel(stand_down_years=float("inf")),
        ):
            with self.assertRaises(ValueError):
                make()
        with self.assertRaises(TypeError):
            FailureModel(production_delay_years="late")


class TestLateLaunches(unittest.TestCase):
    """
    Tests launches that are late or stand down.
    """

    def setUp(self):
        self.queue = DeploymentSchedule(years=6, launch_interval=0.5).plan(
            _layout(4), policy=FLY_ON
        )

    def test_every_launch_late(self):
        """Launches that are all as late keep their interval."""
        history = self.queue.simulate(FailureModel(launch_delay_years=0.25), 0)
        for k, launch in enumerate(history.launches):
            self.assertEqual(launch.plane, k)
            self.assertAlmostEqual(launch.time, 0.5 * k + 0.25)
            self.assertAlmostEqual(launch.late, 0.25)
        self.assertAlmostEqual(history.operating[0, 0][0][0], 0.25)
        self.assertEqual(history.begin, 0)
        self.assertEqual(history.end, 6)

    def test_stand_down(self):
        """Launches wait after one that fails, then fly in turn."""
        model = FailureModel(launch=0.2, stand_down_years=1.2)
        seed = _seed(self.queue, model, [0])
        history = self.queue.simulate(model, seed)
        np.testing.assert_allclose(
            [launch.time for launch in history.launches], [0, 1.2, 1.7, 2.2]
        )
        np.testing.assert_allclose(
            [launch.late for launch in history.launches], [0, 0.7, 0.7, 0.7]
        )
        # a short one holds up none
        short = dataclasses.replace(model, stand_down_years=0.4)
        history = self.queue.simulate(short, seed)
        self.assertEqual([launch.late for launch in history.launches], [0] * 4)
        # those after a stand-down catch up if the mission launches less often
        slack = DeploymentSchedule(years=6, launch_interval=0.25).plan(
            _layout(4),
            policy=FLY_ON,
            stages=[Stage([k], 0.5 * k) for k in range(1, 4)],
        )
        history = slack.simulate(model, seed)
        np.testing.assert_allclose(
            [launch.time for launch in history.launches], [0, 1.2, 1.45, 1.7]
        )

    def test_shared_launch(self):
        """The planes of a shared launch fly late together, once, and stand down."""
        schedule = DeploymentSchedule(
            years=6, launch_interval=0.5, planes_per_launch=2, launch_capacity=2
        )
        deployment = schedule.plan(_layout(6), policy=FLY_ON)
        model = FailureModel(
            launch=0.2, launch_delay_years=0.25, stand_down_years=RecordedDelay([2])
        )
        seed = next(
            seed
            for seed in range(1000)
            if [launch.failed for launch in deployment.simulate(model, seed).launches]
            == [True, True, False, False, False, False]
        )
        history = deployment.simulate(model, seed)
        np.testing.assert_allclose(
            [launch.time for launch in history.launches],
            [0.25, 0.25, 2.25, 2.25, 2.75, 2.75],
        )
        self.assertEqual(count_launches(history.launches), 3)

    def test_after_the_end(self):
        """A launch later than the end of the mission does not fly."""
        history = self.queue.simulate(FailureModel(launch_delay_years=5.0), 0)
        self.assertEqual([launch.plane for launch in history.launches], [0, 1])
        self.assertEqual(history.deployed, float("inf"))
        self.assertEqual([launch.plane for launch in history.unflown], [2, 3])
        # (also those that wait for a stand-down until then)
        model = FailureModel(launch=0.2, stand_down_years=5.2)
        history = self.queue.simulate(model, _seed(self.queue, model, [0]))
        self.assertEqual([launch.plane for launch in history.launches], [0, 1, 2])
        self.assertEqual([launch.plane for launch in history.unflown], [3])

    def test_in_turn(self):
        """Launches fly in the order booked, also if a stand-down ends at the time
        of one of them."""
        queue = DeploymentSchedule(years=12, launch_interval=0.5).plan(
            _layout(8), policy=FLY_ON
        )
        for years in (1.0, 1.2, 2.0):
            with self.subTest(years=years):
                model = FailureModel(launch=0.2, stand_down_years=years)
                history = queue.simulate(model, _seed(queue, model, [0]))
                self.assertEqual([l.plane for l in history.launches], [*range(8)])
                np.testing.assert_allclose(
                    [launch.time for launch in history.launches],
                    [0, *(years + 0.5 * np.arange(7))],
                )

    def test_many_waiting(self):
        """The events of a simulation grow with the launches that wait, and not with
        their square."""
        queue = DeploymentSchedule(years=10, launch_interval=0.01).plan(
            _layout(300), policy=FLY_ON
        )
        model = FailureModel(launch=0.002, stand_down_years=3.0013)
        patch = unittest.mock.patch.object
        with (
            patch(Launches, "fails", lambda _, *key: key[1] == 0),
            patch(
                Simulation, "schedule", autospec=True, side_effect=Simulation.schedule
            ) as push,
        ):
            history = queue.simulate(model, 0)
        self.assertEqual([l.plane for l in history.launches], [*range(300)])
        self.assertLess(push.call_count, 1000)

    def test_restoration_waits(self):
        """A launch of a restoration flies after those that wait already, and takes
        more satellites until then."""
        deployment = DeploymentSchedule(years=20, launch_interval=0.25).plan(
            _layout(4, 2), policy=RestorationPolicy(detection_years=0)
        )
        model = FailureModel(ExponentialLifetime(0.4), 0.2, 0.0, 1.5)
        shared = 0
        for seed in range(20):
            launches = deployment.simulate(model, seed).launches
            times = np.array([launch.time for launch in launches])
            self.assertTrue((np.diff(times) >= 0.25 - 1e-9).all())
            for launch in launches:
                self.assertGreaterEqual(launch.late, -1e-12)
                if launch.failed:
                    after = (times > launch.time) & (times < launch.time + 1.5 - 1e-9)
                    self.assertFalse(after.any())
            shared += sum(
                launch.purpose == "restoration" and launch.satellites > 1
                for launch in launches
            )
        self.assertGreater(shared, 0)

    def test_late_availability(self):
        """Satellites that are late, or never fly, are missing from when they were
        to be launched."""
        for years, operating in ((0.25, 21 - 4 * 0.25), (5.0, 1.5), (7.0, 0)):
            with self.subTest(years=years):
                history = self.queue.simulate(FailureModel(launch_delay_years=years), 0)
                self.assertAlmostEqual(
                    history.metrics()["availability"], operating / 21
                )

    def test_late_to_retired_plane(self):
        """A satellite later than the reconfiguration of its plane is launched to
        its new position, which its replacements then hold."""
        deployment = DeploymentSchedule(
            years=8, design_life=2, launch_interval=0.5
        ).plan(_layout(3), policy=FLY_ON, stages=[Stage([2], 1.0, reconfigure=[1])])
        history = deployment.simulate(FailureModel(launch_delay_years=0.75), 0)
        self.assertEqual({launch.plane for launch in history.launches}, {0, 1})
        np.testing.assert_allclose(
            history.operating[2, 0],
            [(1.25, 3.25), (3.25, 5.25), (5.25, 7.25), (7.25, 8)],
        )
        self.assertNotIn((1, 0), history.operating)
        self.assertEqual(history.deployed, 1.25)
        self.assertEqual(history.unflown, [])
        self.assertEqual(len(history.production), len(deployment.planned().production))
        self.assertAlmostEqual(
            history.metrics()["availability"], (7.25 + 6.75) / (8 + 7.5)
        )

    def test_no_launch_to_retired_plane(self):
        """Launches of satellites without a place to go to do not fly."""
        deployment = DeploymentSchedule(
            years=8, design_life=2, launch_interval=0.5
        ).plan(_layout(4), policy=FLY_ON, stages=[Stage([3], 1.0, reconfigure=[1, 2])])
        history = deployment.planned()
        # (plane 2 is launched at the decision, and has no position to move to)
        self.assertEqual(history.retired, {(2, 0): 1.0})
        later = [launch.plane for launch in history.launches if launch.time > 1]
        self.assertEqual(set(later), {0, 1})
        self.assertEqual({launch.plane for launch in history.unflown}, {2})
        late = deployment.simulate(FailureModel(launch_delay_years=0.75), 0)
        self.assertEqual({launch.plane for launch in late.launches}, {0, 1})
        self.assertTrue(np.isfinite(late.deployed))

    def test_availability(self):
        """The availability of a satellite launched on need is that of theory, with
        launches that are late, fail, and stand down."""
        rate, known = 0.5, 0.1
        deployment = DeploymentSchedule(years=1000).plan(
            _layout(), policy=RestorationPolicy(detection_years=known)
        )
        late = ExponentialDelay(0.3, least=0.2)
        wait = TriangularDelay(0.3, 0.6, 1.2)
        model = FailureModel(ExponentialLifetime(rate), 0.2, late, wait)
        down = known + late.mean + 0.25 * (wait.mean + late.mean)
        simulated = [
            history.metrics()["availability"]
            for history in deployment.simulate_many(model, 1, histories=8)
        ]
        self.assertAlmostEqual(np.mean(simulated), 1 / (1 + rate * down), delta=0.015)

    def test_late_production(self):
        """Satellites ordered in the mission are late, and hold up the line."""
        deployment = DeploymentSchedule(years=6, production_rate=4).plan(
            _layout(2), policy=RestorationPolicy(ground_spares=1, detection_years=0)
        )
        model = FailureModel(ExponentialLifetime(0.3))
        late = dataclasses.replace(model, production_delay_years=0.5)
        on_time, delayed = (deployment.simulate(m, 3) for m in (model, late))
        spares = [
            next(p for p in history.production if p.purpose == "spare")
            for history in (on_time, delayed)
        ]
        self.assertAlmostEqual(spares[1].end, spares[0].end + 0.5)
        restored = [p for p in delayed.production if p.purpose == "restoration"]
        self.assertGreater(len(restored), 0)
        for batch in restored:
            self.assertAlmostEqual(batch.end - batch.begin, 0.75)
        # the satellites of the plan are not
        planned = [p for p in delayed.production if p.purpose == "deployment"]
        self.assertEqual([p.end - p.begin for p in planned], [0.25, 0.25])

    def test_without_delays(self):
        """Delays of no time change no mission, and nothing is late without a seed."""
        policy = RestorationPolicy(orbit_spares=1, replenish=True)
        deployment = DeploymentSchedule(
            years=8, design_life=3, launch_interval=0.1, launch_capacity=2
        ).plan(_layout(3, 2), policy=policy)
        model = FailureModel(ExponentialLifetime(0.4), launch=0.2)
        none = RecordedDelay([0.0])
        for seed in range(10):
            first, second = (
                deployment.simulate(m, seed)
                for m in (
                    model,
                    dataclasses.replace(
                        model,
                        launch_delay_years=none,
                        stand_down_years=none,
                        production_delay_years=none,
                    ),
                )
            )
            self.assertEqual(first.launches, second.launches)
            self.assertEqual(first.operating, second.operating)
            self.assertEqual(first.production, second.production)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            history = self.queue.simulate(FailureModel(launch_delay_years=1.0))
        self.assertEqual(len(caught), 1)
        self.assertEqual(history.launches, self.queue.launches)

    def test_no_exact_expectations(self):
        """Exact expectations do not apply to launches that may be late."""
        for model in (
            FailureModel(launch_delay_years=0.1),
            FailureModel(launch=0.1, stand_down_years=0.1),
        ):
            with self.assertRaises(ExactExpectationsError):
                exact_expectations(self.queue, model, None)


class TestStagesOnFailure(unittest.TestCase):
    """
    Tests stages that are decided when a failure is known.
    """

    def _plan(self, *args, **options):
        return DeploymentSchedule(years=10).plan(
            _layout(3, 2),
            policy=FLY_ON,
            stages=[Stage([2], *args, on_failure=True, **options)],
        )

    def test_first_failure(self):
        """The first failure deploys a stage without a rule, once it is known."""
        deployment = self._plan((), lead_years=0.5)
        self.assertEqual(deployment.planned().decided, [None])
        history = deployment.simulate(FailureModel(ExponentialLifetime(0.2)), 1)
        known = history.failures[0].time + 0.1
        self.assertAlmostEqual(history.decided[0], known)
        (launch,) = [launch for launch in history.launches if launch.plane == 2]
        self.assertAlmostEqual(launch.time, known + 0.5)

    def test_rule(self):
        """A rule waits for fewer satellites, and is asked once for each failure."""
        asked = []

        def rule(decision):
            asked.append(decision.time)
            return decision.satellites_operating < 3

        history = self._plan((), rule).simulate(
            FailureModel(ExponentialLifetime(0.2)), 1
        )
        known = [failure.time + 0.1 for failure in history.failures]
        np.testing.assert_allclose(asked, known[: len(asked)])
        self.assertEqual(len(asked), 2)
        self.assertEqual(history.decided, [asked[-1]])

    def test_launch_failure(self):
        """A launch that fails decides a stage once, whatever it carries."""
        asked = []
        deployment = self._plan((), lambda decision: asked.append(decision.time))
        model = FailureModel(launch=0.3)
        seed = _seed(deployment, model, [0])
        asked.clear()
        history = deployment.simulate(model, seed)
        self.assertEqual(len(history.failures), 2)
        np.testing.assert_allclose(asked, [0.1])

    def test_default_times(self):
        """A stage decided on failures is not decided at the first launch too."""
        deployment = self._plan()
        self.assertEqual(deployment.stages[0].times, ())
        self.assertEqual(deployment.planned().decided, [None])
        self.assertEqual(Stage([2]).times, (0.0,))

    def test_replacement_failure(self):
        """A planned replacement that fails at its launch decides a stage."""
        asked = []
        deployment = DeploymentSchedule(years=10, design_life=4).plan(
            _layout(2),
            policy=FLY_ON,
            stages=[
                Stage([1], rule=lambda d: asked.append(d.time), on_failure=True),
            ],
        )
        model = FailureModel(launch=0.3)
        seed = _seed(deployment, model, [2])
        asked.clear()
        history = deployment.simulate(model, seed)
        self.assertEqual(history.failures, [])
        np.testing.assert_allclose(asked, [8.1])

    def test_times(self):
        """A stage may be decided at times too, and needs them without failures."""
        self.assertEqual(self._plan(1.0).planned().decided, [1.0])
        with self.assertRaises(ValueError):
            Stage([2], ())
        with self.assertRaises(ValueError):
            Stage([2], -1, on_failure=True)


if __name__ == "__main__":
    unittest.main()
