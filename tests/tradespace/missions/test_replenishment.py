"""
Unit tests for the spares of missions ordered by a rule (`OrderPolicy`), and the orders
of least expected cost (`ReplenishmentModel`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import itertools
import unittest
import warnings

import numpy as np
import pytest
from scipy.stats import poisson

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
from tatc.tradespace.missions.replenishment import solve_orders
from tests.tradespace.missions.test_failures import _walker

# (most models here have few spares, to be solved sooner)
pytestmark = pytest.mark.filterwarnings("ignore:the best policy has max_spares")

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


def _plan(resupply, years=10.0, planes=2, per_plane=3, **fields):
    """The deployment of a mission with a policy of spares."""
    schedule = {
        name: fields.pop(name)
        for name in ("launch_capacity", "sustained")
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
                    own, (state.operating, state.spares, len(state.ordered))
                )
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
