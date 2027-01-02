"""
Unit tests for the spares in orbit of missions that age as they wait.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import math
import unittest
from datetime import datetime, timezone
from unittest import mock

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import betainc
from scipy.stats import binom

from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.tradespace import (
    DeploymentSchedule,
    DesignSpace,
    ExponentialLifetime,
    FailureModel,
    OrderPolicy,
    PropellantSupply,
    ReplenishmentModel,
    RestorationPolicy,
    ServicingPolicy,
    SparesPolicy,
    Stage,
    WeibullLifetime,
    walker_space,
)
from tatc.tradespace.missions.mission import Capability
from tatc.tradespace.missions.simulation._bookings import Bookings
from tatc.tradespace.missions.simulation._draws import Draws

LIFE = ExponentialLifetime(0.2)
MODEL = FailureModel(LIFE, spare_aging=0.5)


def _get_satellites(planes, per_plane, instruments):
    """Satellites with the instruments given, which may be by plane (a dictionary)."""
    if not isinstance(instruments, dict):
        instruments = dict.fromkeys(range(planes), instruments)
    return [
        Satellite(
            name=f"{plane}-{k}",
            orbit=CircularOrbit(
                mean_altitude=600e3,
                inclination=60,
                right_ascension_ascending_node=60 * plane,
                true_anomaly=360 * k / per_plane,
                epoch=datetime(2026, 1, 1, tzinfo=timezone.utc),
            ),
            instruments=[Instrument(name=name) for name in instruments[plane]],
        )
        for plane in range(planes)
        for k in range(per_plane)
    ]


def _plan(planes=1, per_plane=1, *, years=10.0, rate=None, design_life=None, **options):
    """The deployment of a mission, whose spares take a fifth of a year to arrive."""
    policy = {"detection_years": 0, "drift_years": 0, "procurement_years": 0.2}
    names = ("propellant", "stages", "transfers")
    given = {name: options.pop(name) for name in names if name in options}
    satellites = _get_satellites(planes, per_plane, options.pop("instruments", ("A",)))
    names = pd.DataFrame({"satellite": [item.name for item in satellites]})
    space = DesignSpace(
        layout=walker_space(inclination=60, planes=planes, per_plane=per_plane)
    )
    schedule = DeploymentSchedule(
        years=years, design_life=design_life, production_rate=rate
    )
    return schedule.plan(
        space.enumerate()[0].layout,
        policy=RestorationPolicy(**(policy | options)),
        capability=Capability(satellites, names, len),
        **given,
    )


def _simulate(deployment, lives, model=MODEL, drawn=None):
    """A history in which the lives given (by the keys of their draws) are not
    infinite: `(0, plane, position, generation)` of satellites, `(11, plane, number)` of
    spares, and `(6, plane, position, generation, instrument)` and `(12, plane, number,
    instrument)` of their instruments. Also gets the times until the end of the mission
    for which each was drawn."""

    def draw(_, life, key, remaining):
        del life
        if drawn is not None:
            drawn[key] = remaining
        return lives.get(key, math.inf)

    with mock.patch.object(Draws, "life", draw):
        return deployment.simulate(model, 1)


class TestSpareAging(unittest.TestCase):
    """Test cases for how much spares age."""

    def test_values(self):
        """Spares age at a share of the rate of satellites, maybe by type."""
        for value in (-0.1, 1.1, {"a": 0.5, "b": 2}):
            with self.subTest(value=value), self.assertRaises(ValueError):
                FailureModel(LIFE, spare_aging=value)
        model = FailureModel(LIFE, spare_aging={"a": 0.5, "b": 0})
        self.assertEqual(model.spare_aging_of("a"), 0.5)
        self.assertEqual(model.spare_aging_of("b"), 0)

    def test_ages_spares(self):
        """Spares age only if satellites or instruments do."""
        self.assertFalse(FailureModel(LIFE).ages_spares)
        self.assertFalse(FailureModel(launch=0.1, spare_aging=0.5).ages_spares)
        self.assertTrue(MODEL.ages_spares)
        self.assertTrue(
            FailureModel(instruments={"A": LIFE}, spare_aging=1).ages_spares
        )

    def test_metric(self):
        """The failures of spares are a metric if they age."""
        deployment = _plan(orbit_spares=1)
        self.assertNotIn("spare failures", deployment.planned().metrics())
        history = deployment.simulate(FailureModel(LIFE), 1)
        self.assertNotIn("spare failures", history.metrics())
        self.assertIn("spare failures", deployment.simulate(MODEL, 1).metrics())


class TestStorage(unittest.TestCase):
    """Test cases for the spares of planes."""

    def assert_spans(self, history, expected, place=(0, 0)):
        """Asserts when the satellites of a position operate (after the launch)."""
        spans = np.array(history.operating[place]) - history.begin
        np.testing.assert_allclose(spans, expected, atol=1e-9)

    def test_rest(self):
        """A spare operates for the rest of its life."""
        history = _simulate(_plan(orbit_spares=1), {(0, 0, 0, 0): 4, (11, 0, 1): 5})
        # (it aged by 2 years in 4)
        self.assert_spans(history, [(0, 4), (4, 7), (7.2, 10)])
        self.assertEqual(history.spare_failures, [])
        self.assertEqual([r.source for r in history.restorations][0], "orbit")

    def test_ages(self):
        """A rule knows the age of a spare that operates."""
        ages = []
        rule = lambda state: ages.append(state.ages) or 0
        deployment = _plan(resupply=OrderPolicy(rule, spares=1, review_years=6))
        _simulate(deployment, {(0, 0, 0, 0): 4, (11, 0, 1): 50})
        np.testing.assert_allclose(ages, [(0,), (2 + 2,)], atol=1e-9)

    def test_failure(self):
        """A spare that fails is replaced once it is known, if the policy does."""
        lives = {(11, 0, 1): 1.5}
        for replenish in (False, True):
            deployment = _plan(orbit_spares=1, replenish=replenish, detection_years=0.3)
            history = _simulate(deployment, lives)
            with self.subTest(replenish=replenish):
                expected = [(0, 3, 1)] + [(3.5, 10, 1)] * replenish
                np.testing.assert_allclose(
                    np.array(history.parked) - [history.begin, history.begin, 0],
                    expected,
                )
                self.assertEqual(history.metrics()["spare failures"], 1)
                self.assertEqual(history.metrics()["failures"], 0)
                self.assertEqual(history.metrics()["availability"], 1)

    def test_unknown(self):
        """A failure is known before it is detected if the plane needs the spare."""
        lives = {(11, 0, 1): 1.5, (0, 0, 0, 0): 3.1}
        options = {"detection_years": 1, "procurement_years": 0.5}
        for policy in (
            {"orbit_spares": 1, "replenish": True},
            {"resupply": SparesPolicy(1, 0)},
            {"resupply": OrderPolicy(lambda s: max(1 - s.position, 0), spares=1)},
        ):
            history = _simulate(_plan(**options, **policy), lives)
            with self.subTest(policy=policy):
                # (known at 4, and the failure of the satellite at 4.1, which waits for
                # its own replacement, or takes the first spare that arrives)
                restored = 4.5 if "resupply" in policy else 4.6
                self.assert_spans(history, [(0, 3.1), (restored, 10)])
                lives_ = lives | {(0, 0, 0, 0): 2.5}
                history = _simulate(_plan(**options, **policy), lives_)
                # (both known at 3.5, and produced from 4)
                self.assert_spans(history, [(0, 2.5), (4, 10)])
                made = [
                    (round(p.begin - history.begin, 9), p.satellites)
                    for p in history.production
                    if p.begin > history.begin
                ]
                self.assertIn(made, ([(4, 1), (4, 1)], [(4, 2)]))

    def test_state(self):
        """A rule decides with the spares that are not known to have failed."""
        states = []
        rule = lambda state: states.append(state) or 0
        policy = OrderPolicy(rule, spares=2)
        deployment = _plan(resupply=policy, detection_years=0.5)
        history = _simulate(deployment, {(11, 0, 1): 1, (11, 0, 2): 1.1})
        np.testing.assert_allclose([s.time for s in states], [0, 2.5, 2.7])
        self.assertEqual([s.spares for s in states], [2, 1, 0])
        self.assertEqual([s.planes[0].spares for s in states], [2, 1, 0])
        self.assertEqual(len(history.spare_failures), 2)

    def test_drift(self):
        """A spare may fail on its way to the place of a satellite."""
        lives = {(0, 0, 0, 0): 4, (11, 0, 1): 2.1}
        history = _simulate(_plan(orbit_spares=1, drift_years=1), lives)
        # (4 years, and 0.2 of its way, and then from production)
        self.assert_spans(history, [(0, 4), (4.4, 10)])
        times = [f.time - history.begin for f in history.failures]
        np.testing.assert_allclose(times, [4, 4.2])
        self.assertEqual(history.spare_failures, [])
        self.assertAlmostEqual(history.restorations[0].failed - history.begin, 4)

    def test_order(self):
        """The spares that waited the longest are used first."""
        lives = {(0, 0, 0, 0): 1, (0, 0, 1, 0): 2, (11, 0, 1): 2, (11, 0, 2): 9}
        history = _simulate(_plan(per_plane=2, orbit_spares=2), lives)
        self.assert_spans(history, [(0, 1), (1, 2.5), (2.7, 10)])
        self.assert_spans(history, [(0, 2), (2, 10)], (0, 1))

    def test_reorder(self):
        """Orders count the spares that are not known to have failed."""
        lives = {(0, 0, 0, 0): 2.5, (11, 0, 1): 99, (11, 0, 2): 1.5}
        policy = SparesPolicy(1, 1)
        history = _simulate(_plan(resupply=policy, detection_years=1), lives)
        made = [
            (round(p.begin - history.begin, 9), p.satellites)
            for p in history.production
            if p.begin > history.begin
        ]
        # (the satellite is known to have failed at 3.5, and the spare at 4)
        self.assertEqual(made, [(3.7, 1), (4.2, 1)])

    def test_not_needed(self):
        """A spare whose place is taken on its way waits again, and aged on it."""
        deployment = _plan(orbit_spares=1, drift_years=1, design_life=5)
        for life, failures in ((3, [6]), (2.6, []), (4, [8])):
            lives = {(0, 0, 0, 0): 4.5, (11, 0, 1): life}
            history = _simulate(deployment, lives)
            with self.subTest(life=life):
                # (one fails on its way at 5.2, as it is not needed any longer)
                self.assert_spans(history, [(0, 4.5), (5, 10)])
                times = [time - history.begin for time, _ in history.spare_failures]
                np.testing.assert_allclose(times, failures)
        # (one that is used after that has aged since it was launched)
        lives = {(0, 0, 0, 0): 4.5, (11, 0, 1): 5, (0, 0, 0, 1): 2}
        history = _simulate(deployment, lives)
        self.assert_spans(history, [(0, 4.5), (5, 7), (8, 9), (9.2, 10)])

    def test_refueled(self):
        """A refueled satellite that becomes a spare goes on with its life."""
        supply = PropellantSupply(delta_v=100, annual_delta_v=20, reserve=0)
        servicing = ServicingPolicy(travel_years=1, service_years=0)
        deployment = _plan(
            orbit_spares=1, replenish=False, servicing=servicing, propellant=supply
        )
        history = _simulate(deployment, {(0, 0, 0, 0): 7.5})
        # (one runs out after 5 years, is a spare after 6, and would be used at 10)
        self.assertEqual(history.spare_failures, [])
        history = _simulate(deployment, {(0, 0, 0, 0): 6.5})
        # (1.5 years of its life are left, or 3 as a spare)
        np.testing.assert_allclose(
            np.array(history.spare_failures) - [history.begin, 0], [(9, 0)]
        )
        history = _simulate(deployment, {(0, 0, 0, 0): 7.5, (11, 0, 1): 5.5})
        # (the spare aged by 2.5 years, and fails at 8, when the other takes its place
        # with 1.5 years of its life left)
        self.assert_spans(history, [(0, 5), (5, 8), (8, 9.5), (9.7, 10)])

    def test_instruments(self):
        """The instruments of a spare age as it does."""
        model = FailureModel(instruments={"A": LIFE, "B": LIFE}, spare_aging=0.5)
        lives = {(0, 0, 0, 0): 4, (12, 0, 1, 0): 3, (12, 0, 1, 1): 5}
        deployment = _plan(orbit_spares=1, replenish=False, instruments=("A", "B"))
        drawn = {}
        history = _simulate(deployment, lives, model, drawn)
        self.assert_spans(history, [(0, 4), (4, 7), (7.2, 10)])
        # (used after 4 years, in which it aged by 2)
        self.assertAlmostEqual(drawn[12, 0, 1, 0], 10)
        lost = [(i.time - history.begin, i.instrument) for i in history.impairments]
        self.assertAlmostEqual(lost[0][0], 5)
        self.assertEqual(lost[0][1], "A")
        # one whose instruments all failed as it waited is not used
        lives |= {(12, 0, 1, 0): 1, (12, 0, 1, 1): 1.5}
        history = _simulate(deployment, lives, model)
        self.assert_spans(history, [(0, 4), (4.2, 10)])
        self.assertEqual([f.cause for f in history.failures], ["life"])
        failed = [time - history.begin for time, _ in history.spare_failures]
        np.testing.assert_allclose(failed, [3])

    def test_instruments_used(self):
        """A spare without instruments is not used while another has any."""
        model = FailureModel(instruments={"A": LIFE}, spare_aging=1)
        lives = {(0, 0, 0, 0): 4, (12, 0, 1, 0): 1}
        deployment = _plan(orbit_spares=2, replenish=False, detection_years=0.5)
        history = _simulate(deployment, lives, model)
        self.assert_spans(history, [(0, 4), (4.5, 10)])
        metrics = history.metrics()
        self.assertEqual(metrics["spare failures"], 1)
        self.assertEqual(metrics["restorations"], 1)
        # one may also lose them on its way to the place of a satellite
        deployment = _plan(orbit_spares=1, replenish=False, drift_years=1)
        history = _simulate(deployment, lives | {(12, 0, 1, 0): 4.5}, model)
        self.assertEqual([f.cause for f in history.failures], ["life", "instruments"])
        self.assert_spans(history, [(0, 4), (4.7, 10)])

    def test_instruments_by_position(self):
        """A spare is of use while it would be in any position of its plane."""
        model = FailureModel(instruments={"A": LIFE, "B": LIFE}, spare_aging=1)
        names = {(0, 0): ("A",), (0, 1): ("A", "B")}
        deployment = _plan(per_plane=2, orbit_spares=1, replenish=False)
        with mock.patch.object(type(deployment), "instrument_names", lambda _: names):
            history = _simulate(deployment, {(12, 0, 1, 0): 1, (12, 0, 1, 1): 3}, model)
        failed = [time - history.begin for time, _ in history.spare_failures]
        np.testing.assert_allclose(failed, [3])

    def test_restored_first(self):
        """A satellite is restored before the spares that failed are replaced."""
        lives = {(0, 0, 0, 0): 2.5, (11, 0, 1): 3}
        model = FailureModel(LIFE, spare_aging=1)
        for replenish in (False, True):
            deployment = _plan(
                orbit_spares=1,
                replenish=replenish,
                detection_years=1,
                rate=1,
                drift_years=1,
            )
            history = _simulate(deployment, lives, model)
            with self.subTest(replenish=replenish):
                # (produced for a year from 3.7)
                self.assert_spans(history, [(0, 2.5), (4.7, 10)])

    def test_replenished(self):
        """A plane with more spares than its policy has does not replace one that
        fails."""
        deployment = _plan(orbit_spares=1, replenish=True, drift_years=1, design_life=5)
        # (the first spare is not needed after all, as another was ordered)
        lives = {(0, 0, 0, 0): 4.5, (11, 0, 1): 4}
        history = _simulate(deployment, lives)
        failed = [time - history.begin for time, _ in history.spare_failures]
        np.testing.assert_allclose(failed, [8])
        spares = [l for l in history.launches if l.purpose == "spare"]
        self.assertEqual(len(spares), 1)
        self.assertEqual(history.parked[-1][1:], (history.end, 1))
        # (the next that fails is replaced)
        history = _simulate(deployment, lives | {(11, 0, 2): 2})
        spares = [l for l in history.launches if l.purpose == "spare"]
        self.assertEqual(len(spares), 2)

    def test_stray_ages(self):
        """A rule does not know the age of a satellite that is known to have failed, if
        a spare that would replace it fails on the way."""
        found = {}
        rule = lambda state: found.update({round(state.time, 6): state.ages}) or 0
        policy = OrderPolicy(rule, spares=1, review_years=0.5)
        deployment = _plan(resupply=policy, detection_years=1, drift_years=1)
        model = FailureModel(LIFE, spare_aging=1)
        _simulate(deployment, {(0, 0, 0, 0): 4, (11, 0, 1): 5.5}, model)
        np.testing.assert_allclose(found[4.5], (4.5,))
        for time in (5, 5.5, 6, 6.5):
            self.assertEqual(found[time], (), time)


class TestTransfers(unittest.TestCase):
    """Test cases for the spares that age on the way to their planes, which take half
    a year after the first."""

    MODEL = FailureModel(LIFE, spare_aging=1)

    def setUp(self):
        years = mock.patch.object(
            Bookings, "_get_transfer_years", lambda _, plane, items: [0.5] * len(items)
        )
        years.start()
        self.addCleanup(years.stop)

    def test_not_needed(self):
        """A satellite that is not needed once it arrives is a spare for the rest of
        its life."""
        deployment = _plan(orbit_spares=0, design_life=5, replenish=False)
        # (launched at 4.8, and there at 5.3, after the planned replacement)
        lives = {(0, 0, 0, 0): 4.6, (0, 0, 0, 1): 0.6, (0, 0, 0, 2): 0.6}
        history = _simulate(deployment, lives, self.MODEL)
        self.assertEqual(len(history.parked), 1)
        np.testing.assert_allclose(
            np.array(history.parked[0]) - [history.begin, history.begin, 0],
            (5.3, 5.4, 1),
        )
        self.assertEqual(history.metrics()["spare failures"], 1)

    def test_arrives(self):
        """A spare is as old as since its launch."""
        lives = {(11, 0, 1): 1, (11, 0, 2): 3}
        history = _simulate(_plan(orbit_spares=1, replenish=True), lives, self.MODEL)
        # (launched at 1.2)
        expected = [(0, 1, 1), (1.7, 4.2, 1), (4.9, 10, 1)]
        np.testing.assert_allclose(
            np.array(history.parked) - [history.begin, history.begin, 0], expected
        )

    def test_lost(self):
        """A spare that fails on its way is replaced once that is known, before or
        after it would arrive."""
        policies = (
            {"orbit_spares": 1, "replenish": True},
            {"resupply": SparesPolicy(1, 0)},
            {
                "resupply": OrderPolicy(
                    lambda s: max(1 - s.position, 0), spares=1, review_years=0.1
                )
            },
        )
        lives = {(11, 0, 1): 1, (11, 0, 2): 0.2}
        # (launched at 1.2 + the time to detect the first, and failed 0.2 later)
        for detected, arrives in ((0.1, 2.3), (0.7, 3.5)):
            for policy in policies:
                deployment = _plan(**policy, detection_years=detected)
                history = _simulate(deployment, lives, self.MODEL)
                with self.subTest(detected=detected, policy=policy):
                    parked = np.array(history.parked) - [
                        history.begin,
                        history.begin,
                        0,
                    ]
                    np.testing.assert_allclose(
                        parked, [(0, 1, 1), (arrives, 10, 1)], atol=1e-6
                    )
                    self.assertEqual(history.metrics()["spare failures"], 2)
                    spares = [l for l in history.launches if l.purpose == "spare"]
                    self.assertEqual(len(spares), 2)
                    self.assertAlmostEqual(
                        sum((b - a) * n for a, b, n in history.transits), 0.2 + 0.5
                    )

    def test_expected(self):
        """A rule expects the spares on their way but those known to be lost."""
        found = {}
        rule = lambda s: found.update({round(s.time, 6): s.ordered}) or int(
            s.time < 0.3
        )
        policy = OrderPolicy(rule, spares=0, review_years=0.2)
        history = _simulate(_plan(resupply=policy), {(11, 0, 2): 0.1}, self.MODEL)
        # (ordered at 0 and 0.2, and launched 0.2 later: the second fails at 0.5)
        np.testing.assert_allclose(found[0.4], (0.3, 0.5))
        np.testing.assert_allclose(found[0.6], (0.1,))
        self.assertEqual(found[0.8], ())
        self.assertEqual(len(history.spare_failures), 1)

    def test_retired(self):
        """The spares of a plane that is retired do not fail after."""
        stage = Stage([1], [2], reconfigure=(0,), transfer_years=0)
        deployment = _plan(2, orbit_spares=1, replenish=False, stages=[stage])
        history = _simulate(deployment, {(11, 0, 1): 1.5, (11, 1, 1): 1.5})
        self.assertNotIn(0, [plane for _, plane in history.spare_failures])

    def test_stages(self):
        """A stage may wait for the failure of a spare."""
        stage = Stage([1], on_failure=True)
        deployment = _plan(2, orbit_spares=1, replenish=False, stages=[stage])
        history = _simulate(deployment, {(11, 0, 1): 1.5})
        self.assertAlmostEqual(history.decided[0] - history.begin, 3)


class TestStandby(unittest.TestCase):
    """Test cases for the expected results of spares that fail as they wait."""

    def test_reliability(self):
        """A plane without orders keeps all of its satellites with the probability of
        a system with warm standby."""
        policy = OrderPolicy(lambda state: 0, spares=2)
        deployment = _plan(per_plane=3, years=4.0, resupply=policy)
        histories = deployment.simulate_many(MODEL, 1, histories=800)
        full = [h.metrics()["availability"] > 1 - 1e-9 for h in histories]
        # (the sum of exponential times at rates 3 + 0.5 k times that of a satellite)
        expected = 1 - betainc(3, 3 / 0.5, 1 - math.exp(-0.5 * 0.2 * 4.0))
        error = math.sqrt(expected * (1 - expected) / len(full))
        self.assertAlmostEqual(np.mean(full), expected, delta=4 * error)

    def test_as_satellites(self):
        """Spares that age as satellites do last as long, whatever their use."""
        life = WeibullLifetime(scale=5, shape=3)
        policy = OrderPolicy(lambda state: 0, spares=2)
        deployment = _plan(per_plane=3, years=6.0, resupply=policy)
        histories = deployment.simulate_many(
            FailureModel(life, spare_aging=1), 1, histories=400
        )
        values = np.array([h.metrics()["availability"] for h in histories])
        times = np.linspace(0, 6, 1201)
        survival = life.survival(times)
        operating = sum(min(n, 3) * binom.pmf(n, 5, survival) for n in range(6))
        error = values.std() / len(values) ** 0.5
        self.assertAlmostEqual(
            values.mean(), trapezoid(operating, times) / 18, delta=4 * error
        )


class TestReplenishmentModel(unittest.TestCase):
    """Test cases for the orders of planes whose spares fail."""

    MODEL = ReplenishmentModel(
        satellites=3,
        failure_rate=0.2,
        years=6,
        lead_years=1,
        satellite_cost=20,
        launch_cost=15,
        shortage_cost=40,
        review_years=0.5,
        max_spares=5,
    )

    def test_rate(self):
        """The rate is not negative, and by default 0."""
        with self.assertRaises(ValueError):
            dataclasses.replace(self.MODEL, spare_failure_rate=-0.1)
        self.assertEqual(self.MODEL.spare_failure_rate, 0)

    def test_as_satellites(self):
        """Without orders, spares that fail as satellites do leave as many as
        independent satellites would."""
        model = dataclasses.replace(self.MODEL, spare_failure_rate=0.2)
        metrics = model.evaluate(OrderPolicy(lambda state: 0, spares=2)).metrics()
        times = np.linspace(0, 6, 6001)
        survival = np.exp(-0.2 * times)
        chances = [binom.pmf(n, 5, survival) for n in range(6)]
        for name, count in (
            ("missing", lambda n: max(3 - n, 0)),
            ("spares", lambda n: max(n - 3, 0)),
        ):
            values = sum(count(n) * chance for n, chance in enumerate(chances))
            expected = trapezoid(values, times) / 6
            self.assertAlmostEqual(metrics[name], expected, places=5)

    def test_cost(self):
        """Spares that fail cost more, with others on the ground or not."""
        costs = []
        for rate in (0, 0.1, 0.2):
            model = dataclasses.replace(self.MODEL, spare_failure_rate=rate)
            ground = dataclasses.replace(model, max_ground=4, launch_years=0.5)
            costs.append(
                [item.optimize().metrics()["cost"] for item in (model, ground)]
            )
        self.assertTrue((np.diff(np.array(costs), axis=0) > 0).all())

    def test_missions(self):
        """Missions that follow the orders have the expected results."""
        model = dataclasses.replace(self.MODEL, spare_failure_rate=0.1)
        plan = model.optimize()
        deployment = _plan(
            per_plane=3, years=6.0, resupply=plan.policy(2), procurement_years=1
        )
        rows = []
        for history in deployment.simulate_many(MODEL, 1, histories=800):
            flown = [l.satellites for l in history.launches if l.purpose == "spare"]
            operated = sum(b - a for s in history.operating.values() for a, b in s)
            held = sum((b - a) * n for a, b, n in history.parked)
            rows.append([sum(flown), 3 - operated / 6, held / 6])
        found = plan.metrics(2)
        for name, values in zip(("satellites", "missing", "spares"), np.array(rows).T):
            with self.subTest(name=name):
                error = values.std() / len(values) ** 0.5
                self.assertAlmostEqual(found[name], values.mean(), delta=4 * error)


class TestParkedSpares(unittest.TestCase):
    """Test cases for spares that age in parking orbits. The parking orbit of a mission
    of one plane is its second place, so that its spares are drawn by `(11, 1, number)`.
    Its plane of two satellites orders a spare once one fails.
    """

    def _simulate(self, lives, *, policy=None, **options):
        policy = {"order": 1, "reorder": -1, "flight_years": 0.1} | (policy or {})
        deployment = _plan(
            1,
            2,
            resupply=SparesPolicy(parking_orbits=1, parking_altitude=400e3, **policy),
            **options,
        )
        history = _simulate(deployment, lives)
        begin = history.begin
        failed = [(time - begin, plane) for time, plane in history.spare_failures]
        flown = [l.time - begin for l in history.launches if l.parking is not None]
        return history, failed, flown

    def test_replaced(self):
        """A spare that fails as it waits is replaced once that is known."""
        # (launched at 0.2, it ages half as fast as a satellite)
        history, failed, flown = self._simulate(
            {(11, 1, 1): 1.0}, years=5, detection_years=0.5
        )
        np.testing.assert_allclose([time for time, _ in failed], [2.2])
        self.assertIsNone(failed[0][1])
        np.testing.assert_allclose(flown, [0.2, 2.9])
        stocks = [
            (a - history.begin, b - history.begin, n) for a, b, _, n in history.stocks
        ]
        np.testing.assert_allclose(
            stocks, [(0, 0.2, 0), (0.2, 2.2, 1), (2.2, 2.9, 0), (2.9, 5, 1)]
        )
        self.assertEqual(
            sum(n * (b - a) for a, b, n in history.parked),
            sum(n * (b - a) for a, b, _, n in history.stocks),
        )
        metrics = history.metrics()
        self.assertEqual(metrics["spare failures"], 1)
        self.assertAlmostEqual(metrics["parking outage"], 0.9 / 5)

    def test_known_once_needed(self):
        """A spare that failed is known once a plane needs it."""
        for reserve in (True, False):
            with self.subTest(reserve=reserve):
                history, failed, flown = self._simulate(
                    {(11, 1, 1): 1.0, (0, 0, 0, 0): 3.0},
                    policy={"reserve": reserve},
                    years=10,
                    detection_years=4.0,
                )
                np.testing.assert_allclose([time for time, _ in failed], [2.2])
                # the failure at 3 is known at 7, and that of the spare at 6.2
                self.assertAlmostEqual(flown[1], 6.4)
                history, _, flown = self._simulate(
                    {(11, 1, 1): 6.0, (0, 0, 0, 0): 8.0},
                    policy={"reserve": reserve},
                    years=20,
                    detection_years=5.0,
                )
                # the spare failed at 12.2, which is known as it is needed
                needed = 13.0
                if not reserve:
                    parking = history.deployment.parking[0]
                    needed += parking.wait(0, needed)
                self.assertAlmostEqual(flown[1], needed + 0.2)

    def test_known_later(self):
        """A parking orbit counts on a spare that failed until that is known, as when it
        sends another."""
        history, failed, flown = self._simulate(
            {(11, 1, 1): 1.25, (0, 0, 0, 0): 2.0},
            policy={"parking_order": 2},
            years=6,
            detection_years=1.0,
        )
        np.testing.assert_allclose([time for time, _ in failed], [2.7])
        self.assertAlmostEqual(history.resupplies[0].time - history.begin, 3.0)
        np.testing.assert_allclose(flown, [0.2, 3.9])

    def test_fails_on_the_way(self):
        """A spare keeps aging as it drifts to a plane, which orders another if it fails
        on the way."""
        history, failed, _ = self._simulate({(0, 0, 0, 0): 1.0}, years=10)
        (sent,) = history.resupplies
        self.assertGreater(sent.arrival - sent.time, 0.15)
        self.assertEqual(failed, [])
        # (it fails just before it arrives, and then just after)
        arrival = sent.arrival - history.begin
        for early in (0.01, -0.01):
            with self.subTest(early=early):
                later, failed, _ = self._simulate(
                    {
                        (0, 0, 0, 0): 1.0,
                        (11, 1, 1): (arrival - early - 0.2) / 2,
                    },
                    years=10,
                )
                if early < 0:
                    self.assertEqual((failed, len(later.resupplies)), ([], 2))
                    # it operated for the rest of its life
                    _, second, *_ = later.operating[0, 0]
                    self.assertAlmostEqual(second[1] - second[0], 0.005)
                    continue
                np.testing.assert_allclose(failed, [(arrival - early, 0)])
                self.assertEqual(len(later.resupplies), 2)
                self.assertAlmostEqual(
                    later.resupplies[1].time, later.begin + arrival - early
                )
                transit = [b - a for a, b, _ in later.transits]
                self.assertAlmostEqual(transit[0], arrival - early - 1)

    def test_accounts(self):
        """Every spare launched to parking orbits goes to a plane, fails, or is left."""
        policy = SparesPolicy(2, 0, 1, 400e3, 1, 0)
        waited = 0
        for seed in range(6):
            deployment = _plan(6, 4, resupply=policy, years=12)
            model = FailureModel(ExponentialLifetime(0.5), spare_aging=1)
            history = deployment.simulate(model, seed)
            flown = [l for l in history.launches if l.parking is not None]
            launched = sum(launch.satellites for launch in flown)
            sent = sum(item.satellites for item in history.resupplies)
            failed = sum(plane is None for _, plane in history.spare_failures)
            left = {parking: n for _, _, parking, n in history.stocks}
            self.assertEqual(launched, sent + failed + sum(left.values()))
            self.assertTrue(all(n >= 0 for *_, n in history.stocks))
            # (orders that waited for spares are sent as these are launched)
            times = {launch.time for launch in flown}
            waited += sum(item.time in times for item in history.resupplies)
        self.assertGreater(waited, 20)

    def test_whole_orders(self):
        """Spares fill an order of a plane only if they are as many, and those left are
        of use with others."""
        policy = {"order": 2, "parking_order": 2}
        lives = {(11, 1, 1): 0.5, (11, 1, 2): 0.75, (11, 1, 3): 1.0}
        history, failed, flown = self._simulate(lives, policy=policy, years=4)
        np.testing.assert_allclose([time for time, _ in failed], [1.2, 1.7, 2.2])
        # four are launched at 0.2, of which one is left at 2.2, too few for an order
        np.testing.assert_allclose(flown, [0.2, 2.4])
        self.assertEqual([n for *_, n in history.stocks], [0, 4, 3, 2, 1, 5])
        self.assertAlmostEqual(history.metrics()["parking outage"], 0.4 / 4)

    def test_instruments(self):
        """A spare that loses all of its instruments has failed."""
        deployment = _plan(
            1, 2, resupply=SparesPolicy(1, -1, 1, 400e3), years=5, instruments=("A",)
        )
        model = dataclasses.replace(MODEL, instruments={"A": LIFE})
        history = _simulate(deployment, {(12, 1, 1, 0): 1.0}, model)
        np.testing.assert_allclose(
            [time - history.begin for time, _ in history.spare_failures], [2.2]
        )

    def test_instruments_by_plane(self):
        """A spare is of use to a plane only if the instruments of its satellites work,
        which may be others than those of other planes."""
        deployment = _plan(
            2,
            2,
            resupply=SparesPolicy(1, -1, 1, 400e3, flight_years=0.1),
            years=10,
            instruments={0: ("A",), 1: ("B",)},
        )
        model = dataclasses.replace(MODEL, instruments={"A": LIFE, "B": LIFE})
        # (launched at 0.2 to the third place, B would fail at 2.2 or 4.1)
        for plane, life, expected in (
            (0, 1.0, []),
            (1, 1.0, [4.0]),
            (1, 1.95, [4.1]),
            (1, 50.0, []),
        ):
            with self.subTest(plane=plane, life=life):
                lives = {(0, plane, 0, 0): 4.0, (12, 2, 1, 1): life}
                history = _simulate(deployment, lives, model)
                failed = [
                    (time - history.begin, lost)
                    for time, lost in history.spare_failures
                ]
                np.testing.assert_allclose([time for time, _ in failed], expected)
                self.assertTrue(all(lost == plane for _, lost in failed))
                # (which sends for another, and no satellite starts without instruments)
                self.assertEqual(len(history.resupplies), 1 + len(expected))
                self.assertEqual(len(history.failures), 1)
                self.assertEqual(len(history.operating[plane, 0]), 2)
                self.assertTrue(all(end > start for start, end, _ in history.transits))
