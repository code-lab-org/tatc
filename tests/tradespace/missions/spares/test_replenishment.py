"""
Unit tests for the spares of missions ordered by a rule (`OrderPolicy`), and the orders
of least expected cost (`ReplenishmentModel`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import itertools
import math
import unittest
import warnings

import numpy as np
import pytest
from scipy.stats import binom, poisson

from tatc.tradespace import (
    Categorical,
    DeploymentSchedule,
    DesignSpace,
    ExponentialDelay,
    ExponentialLifetime,
    FailureModel,
    OrderPlan,
    OrderPolicy,
    OrderState,
    OrderTable,
    PlaneOrder,
    ReorderRule,
    ReplenishmentModel,
    RestorationPolicy,
    ServicingPolicy,
    SparesPolicy,
    Stage,
    WeibullLifetime,
    configure,
    policy_space,
)
from tatc.tradespace.missions.spares.replenishment import solve_orders
from tatc.tradespace.missions.spares.stocking import compute_full_chance, solve_stocks
from tests.tradespace.missions.test_failures import _walker

# (most models here have few spares, to be solved sooner)
pytestmark = pytest.mark.filterwarnings("ignore:the best policy has max_")

MODEL = FailureModel(ExponentialLifetime(0.2))
PLANE = ReplenishmentModel(
    satellites=3,
    failure_rate=0.2,
    years=6,
    lead_years=1,
    satellite_cost=20,
    launch_cost=15,
    shortage_cost=40,
    holding_cost=2,
    review_years=0.5,
    max_spares=2,
)
GROUND = dataclasses.replace(
    PLANE, max_spares=1, max_ground=2, launch_years=0.5, ground_cost=1
)


def _keep(count):
    """A rule that keeps satellites on the ground, launched to replace others."""

    def rule(state):
        launch = min(state.ground, max(-state.position, 0))
        return PlaneOrder(launch, max(count - state.supply, 0))

    return rule


def _plan(resupply, years=10.0, planes=2, per_plane=3, **fields):
    """The deployment of a mission with a policy of spares."""
    schedule = {
        name: fields.pop(name)
        for name in ("launch_capacity", "sustained", "production_rate", "lot_years")
        if name in fields
    }
    stages = fields.pop("stages", ())
    options = {"detection_years": 0.0, "drift_years": 0.0, "procurement_years": 1.0}
    return DeploymentSchedule(years=years, **schedule).plan(
        _walker(planes, per_plane),
        policy=RestorationPolicy(resupply=resupply, **(options | fields)),
        stages=stages,
    )


class TestOrderRules(unittest.TestCase):
    """Test the rules and states of orders."""

    def test_reorder(self):
        """A rule with a reorder point orders as a policy of spares does."""
        rule = ReorderRule(order=2, reorder=1, stop_years=1.0)
        for position in range(-4, 5):
            ordered = 0
            while position + ordered <= 1:
                ordered += 2
            state = OrderState(0.0, 5.0, 0, 4, 4 - min(position, 0), 0)
            self.assertEqual(rule.get_count(position), ordered)
            state = dataclasses.replace(
                state, missing=max(-position, 0), spares=max(position, 0)
            )
            self.assertEqual(state.position, position)
            self.assertEqual(rule(state), ordered)
            self.assertEqual(rule(dataclasses.replace(state, remaining=1.0)), 0)

    def test_state(self):
        """The position counts spares, satellites missing, and orders."""
        state = OrderState(1.0, 2.0, 0, 6, 2, 1, (0.0, 0.5))
        self.assertEqual(state.position, 1)
        self.assertEqual(state.operating, 4)

    def test_table(self):
        """A table finds the orders of a state."""
        # (8 reviews; 2 satellites and 2 spares; at most 2 a slot, two slots)
        orders = np.zeros((8, 5, 3, 3), dtype=int)
        orders[7, 1, 0, 0] = 1
        orders[5, 1, 1, 0] = 2
        orders[0, 1, 0, 2] = 1
        table = OrderTable(orders, satellites=2, review_years=0.25)
        self.assertEqual(table.most, 4)

        def order(remaining, *ordered):
            return table(OrderState(0.0, remaining, 0, 2, 1, 0, ordered))

        self.assertEqual(order(0.25), 1)
        self.assertEqual(order(0.0), 0)
        self.assertEqual(order(0.75, 0.0), 2)  # (late)
        self.assertEqual(order(0.75, 0.2), 2)
        self.assertEqual(order(0.75, 0.3), 0)
        self.assertEqual(order(9.0, 0.5, 3.0), 1)  # (more time and later than it has)
        # a slot that is full, or a stock that is, orders none
        self.assertEqual(order(9.0, *[0.5] * 3), 0)
        self.assertEqual(order(9.0, *[0.5] * 9), 0)
        # without slots, those on order are as good as there
        table = OrderTable(orders[:, :, 0, 0], satellites=2, review_years=0.25)
        self.assertEqual(table(OrderState(0.0, 0.25, 0, 2, 1, 0)), 1)
        self.assertEqual(table(OrderState(0.0, 0.25, 0, 2, 1, 0, (0.0,))), 0)
        # planes of other numbers of satellites are not those of the table
        with self.assertRaisesRegex(ValueError, "planes of 2 satellites, not 3"):
            table(OrderState(0.0, 0.25, 0, 3, 1, 0))

    def test_compare(self):
        """Tables, and the policies and plans with them, compare by all their orders."""
        orders = np.zeros((40, 5, 3, 3), dtype=np.int8)
        other = orders.copy()
        other[20, 1, 1, 1] = 1  # (which numpy leaves out of its text)
        first, same, changed = (
            OrderTable(item, 2, 0.25) for item in (orders, orders.astype(int), other)
        )
        for wrap in (
            lambda table: table,
            lambda table: RestorationPolicy(resupply=OrderPolicy(table, 1, 0.25)),
            lambda table: OrderPlan(table, np.zeros((5, 5)), 10.0, 10.0),
        ):
            self.assertEqual(wrap(first), wrap(same))
            self.assertNotEqual(wrap(first), wrap(changed))
            self.assertEqual(str(wrap(first)), str(wrap(same)))
            self.assertNotEqual(str(wrap(first)), str(wrap(changed)))
        self.assertEqual(hash(OrderPolicy(first)), hash(OrderPolicy(same)))
        self.assertEqual(len({first, same, changed}), 2)
        whole = [OrderTable(orders, 2, years) for years in (1, 1.0)]
        self.assertEqual(len(set(whole)), 1)
        self.assertNotEqual(first, orders.shape)
        plan = OrderPlan(first, np.zeros((5, 5)), 10.0, 10.0)
        self.assertEqual(len({plan, dataclasses.replace(plan, table=same)}), 1)
        self.assertNotEqual(plan, dataclasses.replace(plan, values=np.ones((5, 5))))
        self.assertNotEqual(plan, 10.0)
        space = DesignSpace(
            policy=Categorical([OrderPolicy(first), OrderPolicy(changed)])
        )
        self.assertEqual(len(list(space.enumerate())), 2)

    def test_invalid(self):
        """Policies and rules that are not possible raise errors."""
        with self.assertRaises(TypeError):
            OrderPolicy(2)
        for options in ({"spares": -1}, {"spares": 0.5}, {"review_years": 0.0}):
            with self.subTest(**options), self.assertRaises(ValueError):
                OrderPolicy(ReorderRule(), **options)
        for options in ({"order": 0}, {"order": 1.5}, {"reorder": 0.5}):
            with self.subTest(**options), self.assertRaises(ValueError):
                ReorderRule(**options)
        state = OrderState(0.0, 1.0, 0, 1, 1, 0)
        for value in (None, -1, 0.5):
            with self.subTest(value=value), self.assertRaises(ValueError):
                OrderPolicy(lambda _, v=value: v).decide(state)
        with self.assertRaises(TypeError):
            RestorationPolicy(resupply=ReorderRule())


class TestOrderPolicy(unittest.TestCase):
    """Test missions whose planes order spares by a rule."""

    def _history(self, resupply, seed=1, model=MODEL, **options):
        return _plan(resupply, **options).simulate(model, seed)

    def _events(self, history):
        return (
            [dataclasses.replace(l, vehicle=None) for l in history.launches],
            history.failures,
            history.restorations,
            history.operating,
        )

    def test_reorder_points(self):
        """A rule that decides at failures has the missions of a policy of spares."""
        late = FailureModel(
            ExponentialLifetime(0.2),
            launch=0.2,
            launch_delay_years=ExponentialDelay(0.3),
        )
        for order, reorder in ((1, 0), (2, -1), (3, 0)):
            rule = OrderPolicy(ReorderRule(order, reorder), max(order + reorder, 0))
            for model, seed in itertools.product((MODEL, late), range(8)):
                with self.subTest(order=order, reorder=reorder, seed=seed):
                    options = {"seed": seed, "model": model, "detection_years": 0.1}
                    self.assertEqual(
                        self._events(self._history(rule, **options)),
                        self._events(
                            self._history(SparesPolicy(order, reorder), **options)
                        ),
                    )

    def test_serviced(self):
        """A rule works with satellites that are repaired, which become spares."""
        servicing = ServicingPolicy(repairable=0.5, servicers=1, travel_years=0.2)
        options = {"servicing": servicing, "detection_years": 0.1}
        for seed in range(8):
            history = self._history(OrderPolicy(ReorderRule(1, 0), 1), seed, **options)
            expected = self._history(SparesPolicy(1, 0), seed, **options)
            with self.subTest(seed=seed):
                self.assertEqual(self._events(history), self._events(expected))
                self.assertEqual(history.servicings, expected.servicings)

    def test_state(self):
        """A rule knows the state of the plane and of the others."""
        states = []

        def rule(state):
            states.append(state)
            return 1 if state.position < 0 else 0

        history = self._history(OrderPolicy(rule, 1, 0.5), detection_years=0.0)
        self.assertEqual(len(states), 2 * 20)
        begin = history.begin
        for state in states:
            with self.subTest(time=state.time, plane=state.plane):
                self.assertAlmostEqual(state.time % 0.5, 0.0)
                self.assertAlmostEqual(state.time + state.remaining, 10.0)
                time = begin + state.time
                operating = sum(
                    1
                    for (plane, _), spans in history.operating.items()
                    for a, b in spans
                    if plane == state.plane and a <= time < b
                )
                self.assertEqual(state.operating, operating)
                self.assertEqual(len(state.ages), operating)
                self.assertTrue(all(0 <= age <= state.time for age in state.ages))
                coming = [
                    l.time - time
                    for l in history.launches
                    if l.purpose == "spare" and l.plane == state.plane
                    if time < l.time < time + 1.0
                ]
                np.testing.assert_allclose(state.ordered, coming)
                own = state.planes[state.plane]
                self.assertEqual(
                    own[:4], (state.operating, state.spares, len(state.ordered), 0)
                )
                self.assertEqual((own.shared, own.expected), (False, state.ordered))
                self.assertEqual(len(state.planes), 2)

    def test_orders(self):
        """The satellites of an order share as few launches as have room for them."""
        placed = []

        def rule(state):
            first = state.plane == 0 and state.time == 0
            placed.append(first)
            return 5 if first else 0

        history = self._history(OrderPolicy(rule), launch_capacity=3)
        self.assertEqual(sum(placed), 1)
        spares = [l.satellites for l in history.launches if l.purpose == "spare"]
        self.assertEqual(sorted(spares), [2, 3])

    def test_end(self):
        """None are ordered that would be launched after the mission."""
        history = self._history(OrderPolicy(lambda state: 1, review_years=1.0))
        times = [l.time - history.begin for l in history.launches if l.satellites == 1]
        self.assertEqual(max(times), 9.0)
        self.assertEqual(len(times), 2 * 9)

    def test_lost_launches(self):
        """Satellites lost in a launch are not on order once that is known."""
        seen = []

        def rule(state):
            seen.append((state.plane, state.time, state.position))
            return max(1 - state.position, 0)

        model = FailureModel(ExponentialLifetime(1e-9), launch=0.5)
        self._history(OrderPolicy(rule), seed=3, model=model, years=8.0)
        self.assertTrue(any(time > 0 for _, time, _ in seen))
        self.assertTrue(all(position <= 1 for *_, position in seen))

    def test_stage(self):
        """Planes launched by a stage decide from their launch on."""
        times = {0: [], 1: []}

        def rule(state):
            times[state.plane].append(state.time)
            return 0

        self._history(
            OrderPolicy(rule, review_years=2.0), stages=[Stage([1], 3.0)], years=10.0
        )
        np.testing.assert_allclose(times[0], [0, 2, 4, 6, 8])
        self.assertGreaterEqual(min(times[1]), 3.0)
        np.testing.assert_allclose(np.diff(times[1]), 2.0)

    def test_reconfigured(self):
        """Planes filled by satellites of others decide from then on."""
        for review_years, expected in ((0.5, np.arange(2.0, 10.0, 0.5)), (None, [2.0])):
            times = {0: [], 1: []}

            def rule(state, times=times):
                times[state.plane].append(state.time)
                return max(-state.position, 0)

            history = self._history(
                OrderPolicy(rule, 0, review_years),
                stages=[Stage([1], 2.0, reconfigure=[0], transfer_years=0.1)],
            )
            spares = [
                l for l in history.launches if l.purpose == "spare" and l.plane == 1
            ]
            with self.subTest(review_years=review_years):
                self.assertTrue(spares)
                self.assertLess(max(times[0]), 2.0)
                np.testing.assert_allclose(times[1][: len(expected)], expected)

    def test_reviews_after_losses(self):
        """A review knows of a launch that fails then, if failures are known at once."""
        # (with times that are not exact, such as 3 * 0.1)
        for review, lead in ((0.5, 1.0), (0.1, 0.3), (0.7, 2.1)):
            lost = 0
            for seed in range(4):
                states = []

                def rule(state, states=states):
                    states.append(state)
                    return max(1 - state.position, 0)

                history = self._history(
                    OrderPolicy(rule, 0, review),
                    seed,
                    FailureModel(ExponentialLifetime(0.2), launch=0.5),
                    planes=1,
                    procurement_years=lead,
                )
                lost += sum(l.failed and l.purpose == "spare" for l in history.launches)
                for state in states:
                    with self.subTest(review=review, seed=seed, time=state.time):
                        # (neither late, nor arriving now)
                        self.assertTrue(all(when > 1e-6 for when in state.ordered))
            self.assertGreater(lost, 0)

    def test_ages(self):
        """Satellites have ages until their failures are known."""
        states = []

        def rule(state):
            states.append(state)
            return max(-state.position, 0)

        for model in (MODEL, FailureModel(ExponentialLifetime(0.2), launch=0.4)):
            for seed in range(6):
                states.clear()
                history = self._history(
                    OrderPolicy(rule, 1, 0.25), seed, model, detection_years=0.4
                )
                hidden = 0
                for state in states:
                    self.assertEqual(len(state.ages), state.operating)
                    time = history.begin + state.time
                    up = sum(
                        a <= time < b
                        for (plane, _), spans in history.operating.items()
                        for a, b in spans
                        if plane == state.plane
                    )
                    hidden += len(state.ages) - up
                self.assertGreater(hidden, 0)

    def test_design_space(self):
        """Designs choose policies, or configure the fields of one."""
        policies = [OrderPolicy(ReorderRule(1, 0)), SparesPolicy(2, 0)]
        space = DesignSpace(
            policy=policy_space(restore=True, resupply=Categorical(policies))
        )
        found = [
            configure(RestorationPolicy(), design.policy).resupply
            for design in space.enumerate()
        ]
        self.assertEqual(found, policies)
        base = RestorationPolicy(resupply=policies[0])
        space = DesignSpace(
            policy=policy_space(
                restore=True, resupply=DesignSpace(spares=Categorical([0, 2]))
            )
        )
        found = [configure(base, d.policy).resupply for d in space.enumerate()]
        self.assertEqual([item.spares for item in found], [0, 2])
        self.assertEqual({item.rule for item in found}, {ReorderRule(1, 0)})
        # and those of each type of satellite
        for other in (OrderPolicy(ReorderRule(2, 0)), None):
            base = RestorationPolicy(resupply={"a": policies[0], "b": policies[0]})
            bases = base.resupply if other is None else {"a": policies[0], "b": other}
            base = dataclasses.replace(base, resupply=bases)
            found = [configure(base, d.policy).resupply for d in space.enumerate()]
            for spares, item in zip((0, 2), found):
                self.assertEqual(
                    item,
                    {
                        k: dataclasses.replace(v, spares=spares)
                        for k, v in bases.items()
                    },
                )
        mixed = {"a": OrderPolicy(ReorderRule(1, 0)), "b": SparesPolicy(1, 0)}
        kinds = DesignSpace(
            a=DesignSpace(spares=Categorical([3])),
            b=DesignSpace(order=Categorical([2])),
        )
        space = DesignSpace(policy=policy_space(restore=True, resupply=kinds))
        (design,) = space.enumerate()
        found = configure(RestorationPolicy(resupply=mixed), design.policy).resupply
        self.assertEqual((found["a"].spares, found["b"].order), (3, 2))


class TestSolveOrders(unittest.TestCase):
    """Test the dynamic program of orders."""

    def test_published(self):
        """
        Long problems have the optimal policies and costs of Table I of Zheng and
        Federgruen (1991, "Finding Optimal (s, S) Policies Is About As Simple As
        Evaluating a Single Policy").
        """
        for mean, reorder, upto, cost in (
            (10, 6, 40, 35.022),
            (21, 15, 65, 50.406),
            (64, 55, 74, 78.402),
        ):
            with self.subTest(mean=mean):
                levels = np.arange(-60, 131)
                fall = levels[:, None] - levels
                falls = np.where(fall >= 0, poisson.pmf(np.maximum(fall, 0), mean), 0.0)
                falls[:, 0] += 1 - falls.sum(axis=1)
                demand = np.arange(6 * mean)
                left = levels[:, None] - demand
                costs = np.where(left > 0, left, -9 * left) @ poisson.pmf(demand, mean)
                prices = 64.0 * (np.arange(len(levels)) > 0)
                shorter, _ = solve_orders(falls, costs, prices, 100)
                longer, orders = solve_orders(falls, costs, prices, 200)
                point = levels[orders[0] > 0].max()
                self.assertEqual(point, reorder)
                self.assertEqual(point + orders[0, point + 60], upto)
                self.assertAlmostEqual(
                    (longer - shorter)[0, 100] / 100, cost, delta=6e-4
                )

    def test_published_satellite(self):
        """The costs of a satellite are those of Sumter (2003), without ground spares."""
        # a mean life of 40 quarters, 95% of launches succeed, and a satellite bought in
        # one quarter is launched in the next (see section 4.2 of the study)
        fails = 1 - np.exp(-1 / 40)
        for penalty, launches, lost in ((4, 0, 156), (5, 61.792, 65.354)):
            values, _ = solve_orders(
                np.array([[1, 0], [fails, 1 - fails]]),
                np.array([[penalty, 0], [0, 0], [penalty, 0]]),
                np.array([[0, 105], [0, 55], [0, 0]]),
                39,
                lead=2,
                arrivals=np.array([[1, 0], [0.05, 0.95]]),
            )
            np.testing.assert_allclose(values[1:, 0, 0], [launches, lost], atol=6e-4)

    def test_exhaustive(self):
        """The orders are those of the best of all policies of a small problem."""
        falls = np.array([[1, 0, 0], [0.5, 0.5, 0], [0.2, 0.3, 0.5]])
        costs, prices = np.array([9.0, 3.0, 0.5]), np.array([0.0, 2.5, 4.0])
        arrivals = np.array([[1, 0, 0], [0.1, 0.9, 0], [0.1, 0, 0.9]])
        for lead, periods in ((0, 3), (1, 3), (2, 2)):
            options = {"lead": lead, "arrivals": arrivals, "discount": 0.9}
            values, _ = solve_orders(falls, costs, prices, periods, **options)
            shape = (3, *[3] * max(lead - 1, 0))
            held = np.indices(shape).sum(axis=0)
            choices = [range(max(3 - int(n), 1)) for n in held.ravel()]
            best = np.full(shape, np.inf)
            # (all policies that are the same at each review, and change at the last)
            for first in itertools.product(*choices):
                for last in itertools.product(*choices):
                    orders = np.array([first] * (periods - 1) + [last])
                    orders = orders.reshape(periods, *shape)
                    found, same = solve_orders(
                        falls, costs, prices, periods, orders=orders, **options
                    )
                    np.testing.assert_array_equal(same, orders)
                    best = np.minimum(best, found[0])
            with self.subTest(lead=lead):
                self.assertTrue(np.all(values[0] <= best + 1e-9))
                if periods == 2:
                    np.testing.assert_allclose(values[0], best)

    def test_too_many(self):
        """Problems with too many states raise an error."""
        with self.assertRaisesRegex(ValueError, "too many"):
            solve_orders(np.eye(50), np.zeros(50), np.zeros(50), 4, lead=9)


class TestSolveStocks(unittest.TestCase):
    """Test the launches and purchases of least expected cost."""

    def _solve(self, size, satellite, penalty, **options):
        """The problem of Sumter (2003), by quarter: satellites last 40 on average, a
        launch costs 55 and succeeds with a probability of 0.95, and a satellite on the
        ground costs 0.05."""
        levels = np.arange(size + 1)
        return solve_stocks(
            binom.pmf(levels, levels[:, None], np.exp(-1 / 40)),
            penalty * (size - levels),
            55.0 * levels,
            satellite * levels,
            0.05 * levels,
            39,
            arrivals=binom.pmf(levels, levels[:, None], 0.95),
            **options,
        )

    def test_published(self):
        """The costs are those of Sumter (2003), by satellites and ground spares."""
        values, *_ = self._solve(3, 50.0, 50.0)
        np.testing.assert_allclose(
            values[0],
            [
                [1085.443, 989.309, 893.265, 797.356],
                [880.282, 784.181, 688.217, 638.267],
                [675.126, 579.107, 529.157, 483.708],
                [470.025, 420.075, 374.805, 341.602],
            ],
            atol=6e-4,
        )
        # (Table 4.10 has these costs, not the 50 and 50 of its text)
        values, *_ = self._solve(1, 55.0, 100.0)
        np.testing.assert_allclose(
            values[0], [[553.442, 403.810], [243.358, 188.408]], atol=6e-4
        )

    def test_decisions(self):
        """The decisions found cost the least, and others more."""
        values, *tables = self._solve(3, 50.0, 50.0)
        again, *_ = self._solve(3, 50.0, 50.0, decisions=tables)
        np.testing.assert_allclose(again, values)
        level, ground = np.indices((4, 4))
        rng = np.random.default_rng(0)
        for _ in range(10):
            launches, purchases = (table.copy() for table in tables)
            changed = rng.random(launches.shape) < 0.05
            launches[changed] = 0
            purchases = np.minimum(purchases, 3 - ground + launches)
            other, *_ = self._solve(3, 50.0, 50.0, decisions=(launches, purchases))
            self.assertTrue(np.all(other >= values - 1e-9))
        self.assertTrue(np.all(tables[0] <= np.minimum(ground, 3 - level)))

    def test_end(self):
        """None are launched or bought that arrive at the end, whatever it saves."""
        for flight, production in ((0, 1), (1, 1), (2, 1), (1, 3)):
            levels = np.arange(3)
            _, launches, purchases = solve_stocks(
                binom.pmf(levels, levels[:, None], 0.9),
                5.0 * (2 - levels),
                0.0 * levels,
                0.0 * levels,
                3.0 * levels,
                8,
                flight=flight,
                production=production,
            )
            with self.subTest(flight=flight, production=production):
                self.assertEqual(launches[8 - flight :].max(initial=0), 0)
                self.assertEqual(purchases[8 - flight - production :].max(), 0)
                self.assertGreater(launches[7 - flight].max(), 0)
                self.assertGreater(purchases[7 - flight - production].max(), 0)

    def test_full_chance(self):
        """The chance of a full stock on the ground is that of stocks drawn at random."""
        rng = np.random.default_rng(0)
        levels = np.arange(4)
        falls = binom.pmf(levels, levels[:, None], 0.8)
        for flight, production, lost in (
            (0, 1, 0.0),
            (1, 2, 0.3),
            (2, 1, 0.3),
            (2, 3, 0),
        ):
            arrivals = binom.pmf(levels, levels[:, None], 1 - lost)
            # (launches and purchases at random, as many as possible or fewer)
            slots = max(flight - 1, 0)
            grids = np.indices((10, *[4] * (slots + production + 1)))[1:]
            above, ground = grids[: slots + 1].sum(axis=0), grids[slots + 1]
            launches = np.minimum(ground, np.maximum(3 - above, 0))
            launches = np.minimum(launches, rng.integers(0, 4, launches.shape))
            room = np.maximum(3 - grids[slots + 1 :].sum(axis=0) + launches, 0)
            tables = launches, np.minimum(room, rng.random(room.shape) < 0.4)
            found = compute_full_chance(falls, tables, (2, 0), flight, arrivals)
            full = 0
            for _ in range(4000):
                level, ground, reached = 2, 0, False
                flying, building = [0] * max(flight - 1, 0), [0] * (production - 1)
                for review in range(10):
                    index = (review, level, *flying, ground, *building)
                    launch, buy = (int(table[index]) for table in tables)
                    flying, building = [*flying, launch], [*building, buy]
                    ground -= launch
                    reached |= ground + sum(building) == 3
                    if flight == 0:
                        level += rng.binomial(flying.pop(0), 1 - lost)
                    level = rng.binomial(level, 0.8)
                    if flight > 0:
                        level += rng.binomial(flying.pop(0), 1 - lost)
                    ground += building.pop(0)
                full += reached
            error = (found * (1 - found) / 4000) ** 0.5
            with self.subTest(flight=flight, production=production):
                self.assertTrue(0.01 < found < 0.99)
                self.assertAlmostEqual(found, full / 4000, delta=4 * error)
        full = np.zeros((3, 4, 4), dtype=int)
        self.assertEqual(compute_full_chance(falls, (full, full), (3, 3)), 1.0)
        self.assertEqual(compute_full_chance(falls, (full, full), (3, 2)), 0.0)

    def test_invalid(self):
        """Problems that are too large, or without production, raise errors."""
        with self.assertRaises(ValueError):
            self._solve(3, 50.0, 50.0, production=0)
        with self.assertRaises(ValueError):
            self._solve(3, 50.0, 50.0, production=8, flight=8)


class TestGroundSpares(unittest.TestCase):
    """Test planes that keep satellites on the ground."""

    def _draw(self, model, plan, spares, ground, runs=3000):
        """Results of planes drawn at random that follow a plan."""
        # pylint: disable=too-many-locals
        rng = np.random.default_rng(0)
        step, rule, found = model.review_years, plan.table, []
        lives = np.exp(-model.failure_rate * step)
        for _ in range(runs):
            level, stock, flying, building = model.satellites + spares, ground, {}, {}
            bought = flown = stored = 0
            for review in range(model.periods):
                stock += building.pop(review, 0)
                level += flying.pop(review, 0)
                time = review * step
                order = rule(
                    OrderState(
                        time,
                        model.years - time,
                        0,
                        model.satellites,
                        max(model.satellites - level, 0),
                        max(level - model.satellites, 0),
                        tuple((w - review) * step for w, n in flying.items() if n),
                        ground=stock,
                        building=tuple(
                            (w - review) * step
                            for w, n in sorted(building.items())
                            for _ in range(n)
                        ),
                    )
                )
                self.assertLessEqual(order.launch, 1)
                lost = rng.random() < model.launch_failure
                flying[review + model.flight] = 0 if lost else order.launch
                if model.flight == 0:
                    level += flying.pop(review)
                building[review + model.lead - model.flight] = order.buy
                stock -= order.launch
                bought, flown = bought + order.buy, flown + order.launch
                stored += stock * step
                # (one at a time, as spares take the places of those that fail)
                now = rng.exponential()
                while level > 0:
                    rate = model.failure_rate * min(level, model.satellites)
                    if now > rate * step:
                        break
                    now += rng.exponential()
                    level -= 1
            found.append((bought, flown, stored / model.years))
        del lives
        return np.mean(found, axis=0), np.std(found, axis=0) / runs**0.5

    def test_expected(self):
        """Expected results are those of planes drawn at random."""
        for changes in (
            {"launch_years": 0.0},
            {"launch_years": 1.0, "lead_years": 2.0, "launch_failure": 0.2},
        ):
            # (few failures in a review, which are drawn at the rate of its start)
            model = dataclasses.replace(
                GROUND, launch_capacity=1, failure_rate=0.05, **changes
            )
            plan = model.optimize()
            means, errors = self._draw(model, plan, 1, 1)
            found = plan.metrics(1, 1)
            for name, mean, error in zip(
                ("satellites", "launches", "ground"), means, errors
            ):
                with self.subTest(name=name, **changes):
                    self.assertAlmostEqual(
                        found[name], mean, delta=4 * error + 0.01 * mean
                    )

    def test_missions(self):
        """Missions that follow the plan have the expected results."""
        plan = GROUND.optimize()
        mission = _plan(plan.policy(0, 1), years=6.0, procurement_years=0.5)
        rows = []
        for history in mission.simulate_many(MODEL, 1, histories=400):
            operating = sum(b - a for s in history.operating.values() for a, b in s)
            made = sum(p.satellites for p in history.production if p.purpose == "spare")
            rows.append(
                (
                    made / 2 - 1,
                    sum(l.purpose == "spare" for l in history.launches) / 2,
                    3 - operating / 12,
                    sum((b - a) * count for a, b, count in history.parked) / 12,
                    sum((b - a) * count for a, b, count in history.stored) / 12,
                )
            )
        found = plan.metrics(0, 1)
        for name, values in zip(
            ("satellites", "launches", "missing", "spares", "ground"),
            np.transpose(rows),
        ):
            with self.subTest(name=name):
                error = values.std() / len(values) ** 0.5
                self.assertAlmostEqual(found[name], values.mean(), delta=4 * error)

    def test_saving(self):
        """Keeping satellites on the ground never costs more, if it is free."""
        for changes in ({}, {"max_spares": 0}, {"launch_years": 0.0}):
            model = dataclasses.replace(GROUND, ground_cost=0, max_ground=4, **changes)
            without = dataclasses.replace(model, max_ground=0).optimize()
            with self.subTest(**changes):
                cost = model.optimize().metrics()["cost"]
                self.assertLessEqual(cost, without.metrics()["cost"] + 1e-9)
        self.assertEqual(without.metrics()["ground"], 0)

    def test_evaluate(self):
        """The plan is the same once evaluated, and better than simple rules."""
        plan = GROUND.optimize()
        np.testing.assert_allclose(GROUND.evaluate(plan.policy()).values, plan.values)
        model = dataclasses.replace(GROUND, max_ground=4)
        simple = model.evaluate(_keep(1)).metrics()["cost"]
        self.assertGreater(simple, model.optimize().metrics()["cost"])
        # (a reorder point launches satellites once built)
        fixed = GROUND.evaluate(ReorderRule(1, 0))
        expected = dataclasses.replace(GROUND, max_ground=0).evaluate(ReorderRule(1, 0))
        self.assertEqual(fixed.metrics(), expected.metrics())
        for rule in (lambda state: 1, _keep(9)):
            with self.assertRaises(ValueError):
                GROUND.evaluate(rule)

    def test_start(self):
        """The spares at the start are those of least cost, unless given."""
        plan = GROUND.optimize()
        costs = {
            (spares, ground): plan.metrics(spares, ground)["cost"]
            for spares in range(2)
            for ground in range(3)
        }
        self.assertEqual(
            (plan.spares, plan.ground_spares), min(costs, key=costs.__getitem__)
        )
        policy = plan.policy(ground_spares=2)
        self.assertEqual((policy.ground_spares, policy.launch_years), (2, 0.5))
        with self.assertRaises(ValueError):
            plan.metrics(0, 3)

    def test_ground_spares(self):
        """One plane has the missions of a policy with as many ground spares."""
        late = FailureModel(
            ExponentialLifetime(0.2), launch=0.2, launch_delay_years=0.3
        )
        for model, seed in itertools.product((MODEL, late), range(6)):
            options = {"planes": 1, "detection_years": 0.1}
            found = _plan(OrderPolicy(_keep(9), ground_spares=9), **options)
            expected = _plan(None, ground_spares=9, replenish=True, **options)
            found, expected = (m.simulate(model, seed) for m in (found, expected))
            with self.subTest(seed=seed):
                self.assertTrue(found.failures)
                self.assertEqual(found.operating, expected.operating)
                self.assertEqual(
                    [l.time for l in found.launches],
                    [l.time for l in expected.launches],
                )

    def test_state(self):
        """A rule knows the satellites on the ground and in production."""
        states = []

        def rule(state):
            states.append(state)
            return PlaneOrder(buy=2 if state.time == 0 else 0)

        policy = OrderPolicy(rule, ground_spares=1, launch_years=0.25)
        model = FailureModel(ExponentialLifetime(1e-9))
        history = _plan(policy, planes=1, procurement_years=1.5).simulate(model, 1)
        self.assertEqual([state.time for state in states], [0.0, 1.5])
        self.assertEqual([state.ground for state in states], [1, 3])
        self.assertEqual([state.building for state in states], [(), ()])
        self.assertEqual([state.supply for state in states], [1, 3])
        self.assertEqual(states[1].planes[0].ground, 3)
        begin = history.begin
        self.assertEqual(
            history.stored[-2:],
            [(begin, begin + 1.5, 1), (begin + 1.5, history.end, 3)],
        )

    def test_end(self):
        """None are launched or bought that would arrive after the mission."""

        def rule(state):
            return PlaneOrder(state.ground, 1)

        policy = OrderPolicy(rule, review_years=0.5, launch_years=0.5)
        history = _plan(policy, years=5.0).simulate(MODEL, 1)
        times = [l.time - history.begin for l in history.launches]
        self.assertLess(max(times), 5.0)
        made = [p for p in history.production if p.purpose == "spare"]
        self.assertEqual(len(made), 2 * 7)
        self.assertEqual(sum(l.purpose == "spare" for l in history.launches), 2 * 7)

    def test_stage(self):
        """The planes of a stage have their own satellites on the ground."""
        policy = OrderPolicy(_keep(1), ground_spares=1)
        options = {"stages": [Stage([1], 3.0)], "procurement_years": 0.5}
        history = _plan(policy, **options).simulate(MODEL, 2)
        self.assertEqual(history.stored[0][0], history.begin)
        first = [p for p in history.production if p.purpose == "spare"]
        self.assertTrue(any(p.begin >= history.begin + 3.0 for p in first))

    def test_invalid(self):
        """Rules and models that are not possible raise errors."""
        state = OrderState(0.0, 1.0, 0, 3, 0, 0, ground=1)
        for order in (PlaneOrder(2, 0), PlaneOrder(-1, 0), PlaneOrder(0, 0.5)):
            with self.subTest(order=order), self.assertRaises(ValueError):
                OrderPolicy(lambda _, order=order: order).decide(state)
        for name, value in (("ground_spares", -1), ("launch_years", -1)):
            with self.subTest(name=name), self.assertRaises(ValueError):
                OrderPolicy(ReorderRule(), **{name: value})
        for changes in ({"max_ground": -1}, {"launch_years": 1.0}):
            with self.subTest(**changes), self.assertRaises(ValueError):
                dataclasses.replace(GROUND, **changes)

    def test_ready_together(self):
        """Each plane decides once its satellites are ready, also if those of others are
        then."""
        decided = []

        def rule(state):
            decided.append((state.time, state.plane, state.missing, state.ground))
            return _keep(1)(state)

        seen = 0
        for seed in range(30):
            decided.clear()
            deployment = _plan(OrderPolicy(rule), procurement_years=1.5, planes=3)
            history = deployment.simulate(MODEL, seed)
            # (each plane buys one at the start)
            again = [item for item in decided if item[0] == 1.5]
            self.assertEqual(len(again), len({plane for _, plane, *_ in again}))
            bought = [p for p in history.production if p.begin == history.begin + 1.5]
            self.assertLessEqual(len(bought), 3)
            for _, plane, missing, ground in again:
                self.assertEqual(ground, 1)
                seen += missing > 0 and plane > 0
            self.assertEqual({plane for _, plane, *_ in again}, {0, 1, 2})
        self.assertGreater(seen, 5)

    def test_stage_production(self):
        """The satellites on the ground for the planes of a stage are produced after
        those that it launches, and not before its lead time."""
        rule = _keep(0)
        for stage, fields, launched in (
            # (one of the plane's four satellites and spares is not moved there)
            (
                {"reconfigure": [0], "transfer_years": 0.1},
                {"production_rate": 3},
                2 + 1 / 3,
            ),
            ({"reconfigure": [0], "transfer_years": 0.1, "lead_years": 3}, {}, 5.0),
            ({"lead_years": 3.0}, {}, 5.0),
            ({"lead_years": 3.0}, {"lot_years": 0.5}, 5.5),
        ):
            policy = OrderPolicy(rule, spares=1, ground_spares=3)
            history = _plan(policy, stages=[Stage([1], 2.0, **stage)], **fields)
            history = history.simulate(FailureModel(), 1)
            begin = history.begin
            start = 2.0 + stage.get("lead_years", 0.0)
            (flown,) = (l for l in history.launches if l.plane == 1)
            made = [p for p in history.production if p.begin >= begin + 1.0]
            with self.subTest(stage=stage, **fields):
                self.assertAlmostEqual(flown.time - begin, launched)
                self.assertEqual([p.purpose for p in made], ["deployment", "spare"])
                for item in made:
                    self.assertGreaterEqual(item.begin, begin + start - 1e-9)
                if "lot_years" not in fields:
                    self.assertGreaterEqual(made[1].begin, made[0].end)

    def test_launches_at_end(self):
        """The plan has no launches that missions would not fly."""
        for changes in (
            {"launch_cost": 0, "ground_cost": 1, "max_ground": 3},
            {"launch_cost": 1, "ground_cost": 3},
        ):
            model = dataclasses.replace(GROUND, **changes)
            plan = model.optimize()
            found = model.evaluate(plan.policy())
            with self.subTest(**changes):
                self.assertEqual(plan.metrics(), found.metrics())
                self.assertEqual(
                    plan,
                    dataclasses.replace(found, first_spares=None, first_ground=None),
                )

    def test_launch_years(self):
        """A policy is evaluated only with the time of launches of the model."""
        model = dataclasses.replace(GROUND, max_ground=4)
        for years in (0.5, 0.6):  # (the same number of reviews)
            policy = OrderPolicy(_keep(1), launch_years=years)
            self.assertEqual(
                model.evaluate(policy).values.tolist(),
                model.evaluate(_keep(1)).values.tolist(),
            )
        for years in (0.0, 3.0):
            with self.assertRaisesRegex(ValueError, "see launch_years"):
                model.evaluate(OrderPolicy(_keep(1), launch_years=years))

    def test_limit(self):
        """A plan warns if the limit on the ground binds during the mission."""
        model = ReplenishmentModel(
            satellites=6,
            failure_rate=0.2,
            years=12,
            lead_years=1,
            satellite_cost=5,
            launch_cost=40,
            shortage_cost=30,
            max_spares=8,
            launch_years=0.5,
            review_years=0.5,
        )
        costly = dataclasses.replace(
            model, launch_cost=400, shortage_cost=60, max_ground=1
        )
        for item, expected in (
            (dataclasses.replace(model, max_ground=1), "reaches max_ground (1)"),
            (dataclasses.replace(model, max_ground=2), "reaches max_ground (2)"),
            (dataclasses.replace(model, max_ground=14), None),
            # (it buys none, as they would be launched one at a time)
            (costly, "costs more with max_ground (1)"),
        ):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                plan = item.optimize()
            texts = [str(w.message) for w in caught if "max_ground" in str(w.message)]
            with self.subTest(max_ground=item.max_ground, launch=item.launch_cost):
                self.assertEqual(plan.ground_spares, 0)
                self.assertEqual(len(texts), int(expected is not None))
                self.assertTrue(all(expected in text for text in texts))
                self.assertTrue(all(w.filename == __file__ for w in caught))

    def test_warning(self):
        """A plan that starts with the most satellites on the ground warns."""
        for ground in (1, 6):
            model = dataclasses.replace(
                GROUND, max_spares=0, lead_years=2, max_ground=ground
            )
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                model.optimize()
            texts = [str(w.message) for w in caught if "max_ground" in str(w.message)]
            with self.subTest(ground=ground):
                self.assertEqual(len(texts), int(ground == 1))
                self.assertTrue(all(w.filename == __file__ for w in caught))

    def test_compare(self):
        """Tables and plans compare by all their launches and purchases."""
        plan, again = GROUND.optimize(), GROUND.optimize()
        self.assertEqual(plan, again)
        self.assertEqual(hash(plan), hash(again))
        self.assertEqual(str(plan.policy()), str(again.policy()))
        for name in ("launches", "purchases"):
            other = getattr(plan.table, name).copy()
            other[3, 2, 1] += 1
            table = dataclasses.replace(plan.table, **{name: other})
            self.assertNotEqual(table, plan.table)
            self.assertNotEqual(str(table), str(plan.table))
        self.assertNotEqual(plan.table, 1)
        with self.assertRaisesRegex(ValueError, "planes of 3 satellites, not 4"):
            plan.table(OrderState(0.0, 1.0, 0, 4, 0, 0))

    def test_spares_of_policy(self):
        """A policy is evaluated with the spares that it starts with."""
        plan = GROUND.optimize()
        found = GROUND.evaluate(plan.policy(1, 2))
        self.assertEqual((found.spares, found.ground_spares), (1, 2))
        self.assertEqual(found.metrics(), plan.metrics(1, 2))
        for policy in (
            OrderPolicy(plan.table, ground_spares=3),
            OrderPolicy(ReorderRule(1, 0), ground_spares=1),
        ):
            with self.assertRaisesRegex(ValueError, "more satellites"):
                GROUND.evaluate(policy)

    def test_reconfigured(self):
        """Planes filled by satellites of others have satellites on the ground."""
        policy = OrderPolicy(lambda state: PlaneOrder(), ground_spares=1)
        stages = [Stage([1], 2.0, reconfigure=[0], transfer_years=0.1)]
        history = _plan(policy, stages=stages).simulate(MODEL, 1)
        made = [p.begin for p in history.production if p.purpose == "spare"]
        self.assertEqual(made, [history.begin, history.begin + 2.0])


class TestReplenishmentModel(unittest.TestCase):
    """Test the model of a plane that orders satellites."""

    def _draw(self, model, decide, spares, runs=4000):
        """The mean results of a plane drawn at random, one satellite at a time."""
        rng = np.random.default_rng(0)
        step, found = model.review_years, []
        for _ in range(runs):
            level, coming = model.satellites + spares, []
            cost = missing = held = ordered = 0.0
            for review in range(model.periods):
                due = [n for when, n in coming if when == review]
                coming = [item for item in coming if item[0] != review]
                level += sum(n for n in due if rng.random() >= model.launch_failure)
                time = review * step
                count = decide(
                    OrderState(
                        time,
                        model.years - time,
                        0,
                        model.satellites,
                        max(model.satellites - level, 0),
                        max(level - model.satellites, 0),
                        tuple(
                            (when - review) * step
                            for when, n in coming
                            for _ in range(n)
                        ),
                    )
                )
                if count and review + model.lead < model.periods:
                    coming.append((review + model.lead, count))
                    ordered += count
                    cost += model.satellite_cost * count + model.launch_cost
                now = 0.0
                while now < step:
                    up = min(level, model.satellites)
                    wait = rng.exponential(1 / (model.failure_rate * up)) if up else 9e9
                    span = min(wait, step - now)
                    missing += (model.satellites - up) * span
                    held += (level - up) * span
                    now += wait
                    level -= now < step
            cost += model.shortage_cost * missing + model.holding_cost * held
            cost += model.satellite_cost * spares
            found.append((cost, ordered, missing / model.years, held / model.years))
        found = np.array(found)
        return found.mean(axis=0), found.std(axis=0) / runs**0.5

    def test_expected(self):
        """Expected results are those of planes drawn at random."""
        for changes in ({}, {"launch_failure": 0.3, "lead_years": 0.5}):
            model = dataclasses.replace(PLANE, **changes)
            plan = model.optimize()
            means, errors = self._draw(model, plan.table, 1)
            found = plan.metrics(1)
            for name, mean, error in zip(
                ("cost", "satellites", "missing", "spares"), means, errors
            ):
                with self.subTest(name=name, **changes):
                    self.assertAlmostEqual(found[name], mean, delta=4 * error)

    def test_missions(self):
        """Missions that follow the orders have the expected results."""
        plan = PLANE.optimize()
        mission = _plan(plan.policy(1), years=6.0)
        rows = []
        for history in mission.simulate_many(MODEL, 1, histories=400):
            launches = [l for l in history.launches if l.purpose == "spare"]
            operating = sum(b - a for s in history.operating.values() for a, b in s)
            held = sum((b - a) * count for a, b, count in history.parked)
            rows.append(
                (
                    sum(l.satellites for l in launches) / 2,
                    len(launches) / 2,
                    3 - operating / 12,
                    held / 12,
                )
            )
        found = plan.metrics(1)
        for name, values in zip(
            ("satellites", "launches", "missing", "spares"), np.transpose(rows)
        ):
            with self.subTest(name=name):
                error = values.std() / len(values) ** 0.5
                self.assertAlmostEqual(found[name], values.mean(), delta=4 * error)

    def test_lost_missions(self):
        """Missions whose launches may fail have the expected results."""
        model = dataclasses.replace(PLANE, launch_failure=0.3, lead_years=0.5)
        plan = model.optimize()
        mission = _plan(plan.policy(1), years=6.0, planes=1, procurement_years=0.5)
        # (after the first launch, which the model takes to succeed)
        missing = [
            3 - sum(b - a for s in history.operating.values() for a, b in s) / 6
            for history in mission.simulate_many(
                FailureModel(ExponentialLifetime(0.2), launch=0.3), 1, histories=2000
            )
            if not history.launches[0].failed
        ]
        error = np.std(missing) / len(missing) ** 0.5
        self.assertAlmostEqual(
            plan.metrics(1)["missing"], np.mean(missing), delta=4 * error
        )

    def test_lead(self):
        """The lead time is in the reviews that a mission has."""
        model = dataclasses.replace(PLANE, years=5, review_years=2, lead_years=3)
        self.assertEqual((model.periods, model.lead), (2, 1))
        self.assertGreater(model.optimize().table.orders.max(), 0)
        self.assertEqual(PLANE.lead, 2)

    def test_long_lead(self):
        """Nothing is ordered that arrives after the end, however long it takes."""
        for lead in (1.0, 1.5, 2.0):
            model = dataclasses.replace(PLANE, years=1.0, lead_years=lead)
            expected = model.optimize().metrics()
            self.assertEqual(expected["satellites"], 0)
            for stop in (False, True):
                with self.subTest(lead=lead, stop=stop):
                    _, plan = model.optimize_reorder(stop=stop)
                    self.assertEqual(plan.metrics(), expected)

    def test_too_many(self):
        """Models with too many states raise an error before they are solved."""
        for changes in (
            {"satellites": 6, "max_spares": 4, "review_years": 0.25, "lead_years": 2},
            {"lead_years": 6, "review_years": 0.25},
        ):
            model = dataclasses.replace(PLANE, **changes)
            for solve in (
                model.optimize,
                model.optimize_reorder,
                lambda model=model: model.evaluate(ReorderRule()),
                lambda model=model: model.evaluate(lambda state: 0),
            ):
                with self.assertRaisesRegex(ValueError, "too many"):
                    solve()

    def test_most_spares(self):
        """A warning tells if the best policy has the most spares of the model."""
        for spares in (2, 8):
            model = dataclasses.replace(PLANE, max_spares=spares)
            for solve in (model.optimize, model.optimize_reorder):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    solve()
                texts = [str(item.message) for item in caught]
                with self.subTest(spares=spares):
                    self.assertEqual(len(texts), int(spares == 2))
                    self.assertTrue(all("max_spares (2)" in text for text in texts))
                    self.assertTrue(all(w.filename == __file__ for w in caught))

    def test_most_spares_on_order(self):
        """The warning also tells if a policy reaches the most spares in the mission,
        as with this one, which costs less with more."""
        model = ReplenishmentModel(
            satellites=4,
            failure_rate=0.5,
            years=8,
            lead_years=1,
            satellite_cost=5,
            launch_cost=0,
            shortage_cost=100,
            review_years=0.5,
            spare_failure_rate=0.5,
        )
        with self.assertWarnsRegex(UserWarning, r"max_spares \(4\)"):
            plan = model.optimize()
        self.assertLess(plan.spares, 4)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            more = dataclasses.replace(model, max_spares=10).optimize()
        self.assertLess(more.metrics()["cost"], 0.8 * plan.metrics()["cost"])

    def test_spares_chance(self):
        """A plane of one satellite that orders two once it fails reaches a limit of one
        spare if it fails before the last review."""
        for lead, options in itertools.product(
            (0, 1, 2), ({}, {"launch_failure": 0.3})
        ):
            model = dataclasses.replace(
                PLANE, satellites=1, max_spares=1, lead_years=lead * 0.5, **options
            )
            orders = np.zeros((model.periods, 3, *[3] * max(lead - 1, 0)), dtype=int)
            orders[(slice(None), 0, *[0] * max(lead - 1, 0))] = 2
            table = OrderTable(orders, 1, 0.5)
            # pylint: disable-next=protected-access
            chance = model._get_spares_chance(table, 0)
            years = model.years - 0.5
            self.assertAlmostEqual(chance, -math.expm1(-model.failure_rate * years))

    def test_counts(self):
        """Counts may be floats, as those of designs, that are whole."""
        model = dataclasses.replace(
            PLANE, satellites=3.0, max_spares=2.0, launch_capacity=2.0, max_order=2.0
        )
        whole = dataclasses.replace(PLANE, launch_capacity=2, max_order=2)
        self.assertEqual(model, whole)
        self.assertEqual(model.optimize(), whole.optimize())
        for name in ("satellites", "max_spares", "max_ground", "max_order"):
            with self.subTest(name), self.assertRaisesRegex(ValueError, name):
                dataclasses.replace(PLANE, **{name: 2.5})

    def test_reviews_of_policy(self):
        """A policy is evaluated at its own reviews, and not at others."""
        rule = ReorderRule(1, 0)
        expected = PLANE.evaluate(rule).metrics(1)
        for years in (None, PLANE.review_years):
            plan = PLANE.evaluate(OrderPolicy(rule, spares=1, review_years=years))
            self.assertEqual(plan.metrics(), expected)
        with self.assertRaisesRegex(ValueError, "reviewed every 1 years"):
            PLANE.evaluate(OrderPolicy(rule, spares=1, review_years=1))

    def test_spares_of_policy(self):
        """A policy is evaluated with the spares that it launches with each plane."""
        rule = ReorderRule(1, -1)
        free = PLANE.evaluate(rule)
        for policy, spares in (
            (OrderPolicy(rule, spares=0), 0),
            (OrderPolicy(rule, spares=1), 1),
            (OrderPolicy(lambda state: rule(state), spares=1), 1),
            (SparesPolicy(1, -1), 0),
            (SparesPolicy(1, 1), 2),
        ):
            plan = PLANE.evaluate(policy)
            with self.subTest(policy=policy):
                self.assertEqual(plan.spares, spares)
                self.assertEqual(plan.metrics(), plan.metrics(spares))
                self.assertEqual(plan.policy().spares, spares)
                if not isinstance(policy, SparesPolicy):
                    self.assertEqual(plan.metrics(), free.metrics(spares))
        self.assertLess(free.metrics()["cost"], free.metrics(0)["cost"])
        with self.assertRaisesRegex(ValueError, "more satellites"):
            PLANE.evaluate(OrderPolicy(rule, spares=3))

    def test_optimal(self):
        """No other orders cost less, and fewer satellites are ordered near the end."""
        plan = PLANE.optimize()
        least = plan.metrics()["cost"]
        rng = np.random.default_rng(1)
        held = np.indices(plan.table.orders.shape[1:]).sum(axis=0)
        for _ in range(20):
            orders = plan.table.orders.astype(int)
            changed = rng.random(orders.shape) < 0.1
            orders[changed] = rng.integers(0, 3, changed.sum())
            orders = np.minimum(orders, np.maximum(5 - held, 0))
            other = PLANE.evaluate(OrderTable(orders, 3, 0.5))
            self.assertGreaterEqual(other.metrics()["cost"], least - 1e-9)
        self.assertEqual(plan.table.orders[-2:].max(), 0)
        again = PLANE.evaluate(plan.policy())
        np.testing.assert_array_equal(again.table.orders, plan.table.orders)
        self.assertEqual(again.metrics(), plan.metrics())

    def test_reorder(self):
        """The best reorder points are the best of all of them."""
        for changes in (
            {},
            {"lead_years": 0.0},
            {"lead_years": 0.5, "launch_failure": 0.2, "discount_rate": 0.1},
            {"lead_years": 1.5, "launch_capacity": 2, "launch_failure": 0.2},
        ):
            model = dataclasses.replace(PLANE, **changes)
            for stop in (False, True):
                costs = [
                    model.evaluate(ReorderRule(order, reorder, years)).metrics()["cost"]
                    for order in range(1, model.largest + 1)
                    for reorder in range(-3, 2 - order + 1)
                    for years in (np.arange(0, 6, 0.5) if stop else [0.0])
                ]
                policy, plan = model.optimize_reorder(stop=stop)
                with self.subTest(stop=stop, **changes):
                    cost = plan.metrics()["cost"]
                    self.assertAlmostEqual(cost, min(costs))
                    self.assertEqual(policy.spares, plan.spares)
                    self.assertEqual(model.evaluate(policy).metrics(), plan.metrics())
                    self.assertLessEqual(model.optimize().metrics()["cost"], cost)

    def test_evaluate_policies(self):
        """The forms of a policy have the same results."""
        plans = [
            PLANE.evaluate(policy)
            for policy in (
                SparesPolicy(1, 0),
                ReorderRule(1, 0),
                OrderPolicy(ReorderRule(1, 0)),
                lambda state: min(ReorderRule(1, 0)(state), 5 - state.position - 3),
            )
        ]
        for plan in plans[1:]:
            np.testing.assert_allclose(plan.values, plans[0].values)
        for policy in (
            SparesPolicy(1, 5),
            SparesPolicy(1, 0, parking_orbits=1, parking_altitude=5e5),
            lambda state: 9,
        ):
            with self.subTest(policy=policy), self.assertRaises(ValueError):
                PLANE.evaluate(policy)

    def test_shortages(self):
        """The cost of satellites missing is of each, by number, or a function."""
        expected = PLANE.optimize().metrics()
        for cost in ([0, 40, 80, 120], lambda missing: 40 * missing):
            model = dataclasses.replace(PLANE, shortage_cost=cost)
            self.assertEqual(model.optimize().metrics(), expected)
        with self.assertRaises(ValueError):
            dataclasses.replace(PLANE, shortage_cost=[0, 1])

    def test_invalid(self):
        """Models that are not possible raise errors."""
        for name, value in (
            ("failure_rate", -1),
            ("years", 0),
            ("review_years", 0),
            ("satellites", 0),
            ("max_spares", -1),
            ("launch_failure", 1),
            ("discount_rate", -1),
            ("max_order", 0),
            ("launch_capacity", 0),
        ):
            with self.subTest(name=name), self.assertRaises(ValueError):
                dataclasses.replace(PLANE, **{name: value})

    def test_other_missions(self):
        """Missions unlike the model follow its orders too."""
        plan = PLANE.optimize()
        model = FailureModel(
            WeibullLifetime(scale=5, shape=3),
            launch=0.1,
            launch_delay_years=ExponentialDelay(0.5),
        )
        for years in (3.0, 9.0):
            mission = _plan(plan.policy(), years=years, detection_years=0.1)
            for history in mission.simulate_many(model, 1, histories=5):
                self.assertLessEqual(history.launches[-1].time, history.begin + years)


if __name__ == "__main__":
    unittest.main()
