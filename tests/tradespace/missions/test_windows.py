"""
Unit tests for missions evaluated over several windows, at their own dates.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import dataclasses
import unittest
from datetime import datetime, timedelta, timezone
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd

from tatc.analysis import collect_observations, compute_revisit_statistics
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.tradespace import (
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    Failures,
    Fixed,
    MissionPlan,
    Observations,
    ObservationStudy,
    Requirement,
    RestorationPolicy,
    Revenue,
    SatelliteCost,
    Stage,
    Targets,
    Uncertain,
    walker_space,
)
from tatc.tradespace.fingerprint import get_fingerprint
from tatc.tradespace.missions.expectations import (
    ExactExpectationsError,
    exact_expectations,
)
from tatc.tradespace.missions.histories import evaluate_histories
from tatc.tradespace.missions.mission import (
    Capability,
    MissionWindows,
    PhaseCache,
    summarize_phases,
)

START = datetime(2026, 7, 1, tzinfo=timezone.utc)
DAY = timedelta(days=1)
YEAR = 365.25
NAMES = ["a", "b"]
LAYOUT = (
    DesignSpace(layout=walker_space(inclination=60, planes=2, per_plane=1))
    .enumerate()[0]
    .layout
)
DEGRADE = RestorationPolicy(restore=False)


def _observe(after):
    """An observation by each satellite, that grows with the days after the
    first launch."""
    return pd.DataFrame({"satellite": NAMES, "value": 1.0 + after / DAY})


def _total(observations):
    """The total value of the observations."""
    return {"total": float(observations.value.sum()) if len(observations) else 0.0}


def _capability(years, window_years, observe=_observe, metric=_total, **options):
    windows = MissionWindows(years, window_years, observe)
    return Capability(NAMES, observe(0 * DAY), metric, windows=windows, **options)


class TestMissionWindows(unittest.TestCase):
    """
    Unit tests for the windows of missions.
    """

    def test_intervals(self):
        """The mission divides into equal intervals, each with a window of
        whole days at its middle."""
        windows = MissionWindows(5, 2, _observe)
        self.assertEqual(windows.count, 3)
        np.testing.assert_allclose(windows.bounds, [0, 5 / 3, 10 / 3, 5])
        self.assertEqual(
            [windows.index(t) for t in (-1, 0, 1.6, 1.7, 5, 9)][:4], [0, 0, 0, 1]
        )
        self.assertEqual([windows.index(t) for t in (5, 9)], [2, 2])
        self.assertEqual(
            [windows.shift(k) / DAY for k in range(3)],
            [round(YEAR * middle) for middle in (5 / 6, 2.5, 25 / 6)],
        )
        # the bounds belong to the later interval, whatever their rounding
        tenths = MissionWindows(1, 0.1, _observe)
        self.assertEqual(tenths.count, 10)
        self.assertEqual([tenths.index(b) for b in tenths.bounds[:-1]], list(range(10)))
        self.assertEqual(MissionWindows(1, 3, _observe).count, 1)
        for years, window_years in ((0, 1), (1, 0), (1, -1), (1, float("nan"))):
            with self.subTest(years=years, window_years=window_years):
                with self.assertRaises(ValueError):
                    MissionWindows(years, window_years, _observe)

    def test_phases(self):
        """Phases are split at the bounds of the intervals, and each part is
        evaluated over the window of its date."""
        schedule = DeploymentSchedule(years=4, development_years=1, launch_interval=1.5)
        deployment = schedule.plan(LAYOUT)
        capability = _capability(4, 1)
        phases = capability.evaluate(deployment.phases(NAMES))
        np.testing.assert_allclose(phases.start - deployment.begin, [0, 1, 1.5, 2, 3])
        np.testing.assert_allclose(phases.duration, [1, 0.5, 0.5, 1, 1])
        self.assertEqual(phases.satellites.tolist(), [1, 1, 2, 2, 2])
        days = [round(YEAR * middle) for middle in (0.5, 1.5, 1.5, 2.5, 3.5)]
        expected = phases.satellites * (1.0 + np.array(days))
        np.testing.assert_allclose(phases.total, expected)
        # a requirement is first met in the part that meets it
        summary = summarize_phases(
            phases, requirements=[Requirement("total", ">=", 1500)]
        )
        self.assertAlmostEqual(summary["total time"], deployment.begin + 2)
        self.assertAlmostEqual(
            summary["total mission"], np.sum(expected * phases.duration) / 4
        )
        # without windows, the one of the first launch
        one = Capability(NAMES, _observe(0 * DAY), _total)
        self.assertEqual(one.evaluate(deployment.phases(NAMES)).total.tolist(), [1, 2])
        self.assertEqual(capability.evaluate([]).shape, (0, 0))

    def test_observed_once(self):
        """Each window is observed once, when first needed, and each set of
        satellites evaluated once in it, over histories."""
        observed = []

        def observe(after):
            observed.append(after)
            return _observe(after)

        capability = _capability(4, 1, observe, PhaseCache(_total), context="r")
        observed.clear()
        self.assertEqual(capability(NAMES), {"total": 2.0})  # the first launch's
        self.assertEqual(observed, [])
        deployment = DeploymentSchedule(years=4).plan(LAYOUT, policy=DEGRADE)
        model = FailureModel(life=ExponentialLifetime(0.3))
        histories = deployment.simulate_many(model, 1, histories=30)
        evaluate_histories(histories, capability)
        windows = capability.windows
        self.assertEqual(sorted(observed), [windows.shift(k) for k in range(4)])
        # at most every set of the two satellites in each window, and the first
        self.assertLessEqual(capability.metric.misses, 4 * 4 + 1)

    def test_exact_expectations(self):
        """Exact expectations over the windows agree with a fine integral, and
        with the mean of many histories."""
        deployment = DeploymentSchedule(years=4).plan(LAYOUT, policy=DEGRADE)
        model = FailureModel(life=ExponentialLifetime(0.3))
        capability = _capability(4, 1)
        exact = exact_expectations(deployment, model, capability, tolerance=0)
        times = (np.arange(4000) + 0.5) / 1000
        values = [
            1.0 + capability.windows.shift(capability.windows.index(t)) / DAY
            for t in times
        ]
        expected = np.mean(2 * np.exp(-0.3 * times) * values)
        self.assertAlmostEqual(exact["total mission"] / expected, 1, delta=1e-4)
        self.assertAlmostEqual(
            exact["availability"], np.mean(np.exp(-0.3 * times)), delta=1e-4
        )
        self.assertEqual(exact["sets"], 4 * 4)
        self.assertAlmostEqual(exact["coverage"], 1)
        histories = deployment.simulate_many(model, 1, histories=2000)
        sampled = evaluate_histories(histories, capability)["total mission"].mean()
        self.assertAlmostEqual(sampled / expected, 1, delta=0.02)
        # the most sets are of each window, on average: as many as of one
        exact_expectations(deployment, model, capability, tolerance=0, max_sets=4)
        with self.assertRaisesRegex(ExactExpectationsError, "too many sets"):
            exact_expectations(deployment, model, capability, tolerance=0, max_sets=3)
        # one window gives the same as none
        for windows in (_capability(4, 4, lambda _: _observe(0 * DAY)), None):
            one = windows or Capability(NAMES, _observe(0 * DAY), _total)
            result = exact_expectations(deployment, model, one)
            self.assertAlmostEqual(
                result["total mission"], np.mean(2 * np.exp(-0.3 * times)), delta=2e-3
            )

    def test_most_sets(self):
        """A mission whose expectations are exact over one window is exact
        over any number of them, within the same limit of sets."""
        layout = (
            DesignSpace(layout=walker_space(inclination=60, planes=2, per_plane=3))
            .enumerate()[0]
            .layout
        )
        names = [f"s{k}" for k in range(6)]
        deployment = DeploymentSchedule(years=5).plan(layout, policy=DEGRADE)
        model = FailureModel(life=ExponentialLifetime(0.05))
        observations = pd.DataFrame({"satellite": names, "value": 1.0})
        results = []
        for window_years in (None, 1, 0.5, 0.25):
            windows = window_years and MissionWindows(
                5, window_years, lambda _: observations
            )
            capability = Capability(names, observations, _total, windows=windows)
            # (the limit is of every set of the six satellites)
            results.append(
                exact_expectations(deployment, model, capability, max_sets=2**6)
            )
        for result in results[1:]:
            self.assertAlmostEqual(
                result["total mission"], results[0]["total mission"], delta=5e-3
            )
        self.assertGreater(results[-1]["sets"], 64)  # (more than all sets of one)

    def test_period(self):
        """A metric is given the period of the window that it is evaluated
        over, once for each, in the time zone of the first."""
        zone = ZoneInfo("America/New_York")
        start = START.astimezone(zone)

        def period_of(observations, start, end):
            del observations
            return {"start": start, "hours": (end - start) / timedelta(hours=1)}

        capability = _capability(
            4,
            1,
            metric=period_of,
            period=(start, start + timedelta(hours=6)),
        )
        self.assertEqual(capability(NAMES), {"start": start, "hours": 6.0})
        for k, since_launch in enumerate((0.5, 1.5, 2.5, 3.5)):
            found = capability(NAMES, since_launch)
            shifted = START + capability.windows.shift(k)
            self.assertEqual(found, {"start": shifted, "hours": 6.0})
            self.assertEqual(found["start"].tzinfo, zone)
        # without a period, a metric that needs one is an error
        with self.assertRaises(TypeError):
            _capability(4, 1, metric=period_of)(NAMES)

    def test_decision(self):
        """The rule of a stage reads the capability at its decision."""
        read = []

        def rule(decision):
            read.append(decision.capability["total"])
            return False

        schedule = DeploymentSchedule(years=4, development_years=1)
        stage = Stage(1, [0.2, 2.2], rule)
        capability = _capability(4, 1)
        schedule.plan(LAYOUT, stages=[stage], capability=capability).simulate()
        self.assertEqual(read, [1.0 + round(YEAR / 2), 1.0 + round(2.5 * YEAR)])

    def test_income(self):
        """Income by the capability in orbit follows the windows."""
        plan = MissionPlan(
            DeploymentSchedule(years=4, development_years=1),
            CostModel(SatelliteCost(first_unit=1)),
            income=[Revenue(lambda periods: periods.metric("total"))],
        )
        design = DesignSpace(layout=Fixed(LAYOUT)).enumerate()[0]
        mission = plan.plan_mission(design, LAYOUT, _capability(4, 1))
        flows = mission.economics.estimate(mission.deployment)
        expected = sum(
            2 * (1.0 + round(YEAR * middle)) for middle in (0.5, 1.5, 2.5, 3.5)
        )
        self.assertAlmostEqual(flows.income_present, expected)


SPACE = DesignSpace(
    layout=walker_space(inclination=60, planes=2, per_plane=1),
    interval=Fixed(1.0),
    points_seed=Uncertain.seed(),
    failure_seed=Uncertain.seed(),
)
PERIOD = timedelta(hours=6)


def _build(design):
    """Two satellites of different inclinations, whose planes drift apart."""
    del design
    imager = Instrument(name="imager", field_of_regard=90)
    return [
        Satellite(
            name=name,
            orbit=CircularOrbit(
                mean_altitude=600e3, inclination=inclination, epoch=START
            ),
            instruments=[imager],
        )
        for name, inclination in (("a", 40), ("b", 97))
    ]


def _both(observations):
    """The number of points that both satellites observe."""
    if len(observations) == 0:
        return {"both": 0.0}
    counts = observations.groupby("target_hash").satellite.nunique()
    return {"both": float((counts == 2).sum())}


def _gaps(observations, start, end):
    """The samples in the period, and the observations."""
    table = compute_revisit_statistics(observations, start, end)
    return {
        "samples": float(table["samples"].sum()),
        "observed": float(len(observations)),
    }


def _study(window_years, metrics=_both, **options):
    return ObservationStudy(
        SPACE,
        _build,
        Observations(
            Targets(
                generate_points_fibonacci_lattice,
                count=60,
                rotate=True,
                seed="points_seed",
            ),
            START,
            PERIOD,
        ),
        metrics,
        plan=MissionPlan(
            DeploymentSchedule(years=3),
            policy=DEGRADE,
            window_years=window_years,
        ),
        **options,
    )


class TestStudyOfWindows(unittest.TestCase):
    """
    Unit tests for studies of missions over several windows.
    """

    def test_dates(self):
        """The phases of a study are those of observations at their dates."""
        study = _study("interval", phases=True)
        design = SPACE.enumerate()[0]
        mission = study.mission_of(design)
        phases = mission.phases()
        satellites = study.satellites_of(design)
        points = study.targets_of(design)
        expected = []
        for middle in (0.5, 1.5, 2.5):
            start = START + round(middle * YEAR) * DAY
            observed = pd.concat(
                [
                    collect_observations(points, satellite, start, start + PERIOD)
                    for satellite in satellites
                ]
            )
            expected.append(_both(observed)["both"])
        self.assertEqual(phases.both.tolist(), expected)
        self.assertGreater(len(set(expected)), 1)  # (the planes drifted)
        record = study.run().iloc[0]
        self.assertAlmostEqual(record["both mission"], np.mean(expected))
        # every satellite over the window of the first launch, as without windows
        one = _study(None, phases=True).run().iloc[0]
        self.assertEqual(record["both"], one["both"])
        self.assertEqual(one["both mission"], one["both"])

    def test_metrics_of_periods(self):
        """Metrics that analyze a period are given that of each window."""
        design = SPACE.enumerate()[0]
        for window_years in (None, 1.0):
            with self.subTest(window_years=window_years):
                study = _study(window_years, _gaps, phases=True)
                phases = study.mission_of(design).phases()
                self.assertGreater(phases.samples.min(), 0)
                self.assertEqual(phases.samples.tolist(), phases.observed.tolist())
                record = study.run().iloc[0]
                self.assertGreater(record["samples"], 0)
                self.assertAlmostEqual(record["samples mission"], phases.samples.mean())
        # and those of a study without a plan, and of its evaluations
        plain = ObservationStudy(SPACE, _build, study.observations, _gaps)
        self.assertEqual(plain.run().iloc[0]["samples"], record["samples"])
        evaluation = plain.evaluation_of(design)
        self.assertEqual(evaluation.metrics["samples"], record["samples"])
        realized = plain.realize(design)
        later = plain.observations.evaluate(
            _build(design), realized, _gaps, after=100 * DAY
        )
        self.assertGreater(later.metrics["samples"], 0)
        self.assertEqual(later.metrics["samples"], later.metrics["observed"])

    def test_failures(self):
        """The failures of a study are evaluated over the windows."""
        failures = Failures(
            FailureModel(life=ExponentialLifetime(0.2)),
            seed="failure_seed",
            histories=3,
        )
        study = _study(1.0, failures=failures)
        design = SPACE.enumerate()[0]
        mission = study.mission_of(design)
        exact = exact_expectations(
            mission.deployment, failures.model, mission.capability
        )
        record = study.run().iloc[0]
        self.assertAlmostEqual(record["both mission"], exact["both mission"])

    def test_definition(self):
        """The windows are part of a study's definition, which its run keeps."""
        study = _study(0.08, phases=True)
        before = get_fingerprint(study)
        study.run()
        self.assertEqual(get_fingerprint(study), before)
        self.assertGreater(len(study.observations._caches), 32)  # (all kept)
        self.assertNotEqual(get_fingerprint(_study(0.1, phases=True)), before)
        for wrong in ("missing", 0.0):
            with self.subTest(window_years=wrong):
                with self.assertRaises(ValueError):
                    _study(wrong, phases=True).mission_of(SPACE.enumerate()[0])

    def test_after(self):
        """Observations of a later period are those of a later start."""
        study = _study(None)
        design = SPACE.enumerate()[0]
        realized = study.realize(design)
        satellites = _build(design)
        later = study.observations(satellites, realized, after=100 * DAY)
        moved = dataclasses.replace(study.observations, start=START + 100 * DAY)
        pd.testing.assert_frame_equal(later, moved(satellites, realized))
        self.assertGreaterEqual(later.start.min(), START + 100 * DAY)


if __name__ == "__main__":
    unittest.main()
