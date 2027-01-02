"""
Unit tests for satellites on the ground that planes share (`OrderPolicy.shared_ground` and
`SharedStockModel`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import itertools
import unittest

import numpy as np
import pytest

from tatc.tradespace import (
    DeploymentSchedule,
    ExponentialLifetime,
    FailureModel,
    OrderPolicy,
    OrderState,
    PlaneOrder,
    ReplenishmentModel,
    RestorationPolicy,
    SharedStockModel,
    Stage,
)
from tatc.tradespace.missions.ordering import PlaneStock
from tatc.tradespace.missions.spares.replenishment import solve_orders
from tatc.tradespace.missions.spares.sharing import _Search
from tests.tradespace.missions.test_failures import _walker
from tests.tradespace.missions.spares.test_replenishment import _keep, _plan
from tests.tradespace.missions.test_resupply import _capability

# (most models here have few spares, to be solved sooner)
pytestmark = pytest.mark.filterwarnings("ignore:the best policy has max_")

MODEL = FailureModel(ExponentialLifetime(0.2))
PLANE = ReplenishmentModel(
    satellites=2,
    failure_rate=0.2,
    years=6,
    lead_years=1.5,
    satellite_cost=20,
    launch_cost=10,
    shortage_cost=40,
    review_years=0.5,
    max_spares=1,
    launch_capacity=2,
    launch_years=0.5,
    ground_cost=1,
)


def _share(count, satellites=3):
    """A rule of planes that replace each satellite that fails from the same stock on the
    ground, for which another is bought."""

    def rule(state):
        launch = min(state.ground, max(-state.position, 0))
        needed = sum(
            satellites - plane.operating - plane.spares - plane.ordered
            for plane in state.planes
            if plane.shared
        )
        supply = state.ground + len(state.building) - needed
        return PlaneOrder(launch, max(count - supply, 0))

    return rule


def _stock(operating, *expected, spares=0, shared=True):
    """What a rule knows of a plane."""
    return PlaneStock(operating, spares, len(expected), 0, shared, expected)


def _solve_two(model, most, largest):
    """The least cost of two planes that share the satellites on the ground, which are
    launched in one review, in every state of both."""
    # pylint: disable=too-many-locals
    plane = dataclasses.replace(model, lead_years=model.launch_years, max_ground=0)
    problem = plane._get_problem()  # pylint: disable=protected-access
    falls, costs = problem["transitions"], problem["period_costs"][0]
    launches = problem["order_costs"][2] * model.launch_cost
    periods, levels, later = problem["periods"], len(falls), model.lead - 1
    shape = (levels, levels, most + 1, *[largest + 1] * (later - 1))
    grids = np.indices(shape)
    ground, building = grids[2], [*grids[3:]]
    values = np.zeros(shape)
    ends = [1] * (len(shape) - 2)
    spent = costs.reshape(-1, 1, *ends) + costs.reshape(1, -1, *ends)
    for review in reversed(range(periods)):
        best = np.full(shape, np.inf)
        for first, second in itertools.product(range(len(launches)), repeat=2):
            if first + second > 0 and review + 1 >= periods:
                continue
            arrive = [
                np.minimum(np.arange(levels) + n, levels - 1) for n in (first, second)
            ]
            after = values[arrive[0]][:, arrive[1]]
            after = np.einsum("ij,kl,jl...->ik...", falls, falls, after)
            for buy in range(largest + 1):
                if buy > 0 and review + 1 + later >= periods:
                    continue
                left = ground - first - second
                possible = (left >= 0) & (left + sum(building) + buy <= most)
                for count, level in ((first, grids[0]), (second, grids[1])):
                    possible &= (count == 0) | (level + count < levels)
                coming = [*building, np.full(shape, buy)]
                stock = np.clip(left + coming[0], 0, most)
                found = after[(grids[0], grids[1], stock, *coming[1:])]
                found = found + launches[first] + launches[second]
                found = found + model.satellite_cost * buy
                found = found + model.ground_cost * model.review_years * left
                best = np.where(possible, np.minimum(best, found), best)
        # (those with too many on the ground are never reached)
        values = np.where(np.isfinite(best), best, 0) + spent
    start = values[(..., *[0] * (later - 1))][model.satellites :, model.satellites :]
    held = np.indices(start.shape).sum(axis=0)
    return float((start + model.satellite_cost * held).min())


class TestSharedGround(unittest.TestCase):
    def test_one_plane(self):
        """One plane has the same missions, whether or not it shares its stock."""
        for seed in range(5):
            found, expected = (
                _plan(policy, planes=1).simulate(MODEL, seed)
                for shared in (True, False)
                for policy in [
                    OrderPolicy(_keep(2), ground_spares=1, shared_ground=shared)
                ]
            )
            self.assertTrue(found.stored)
            self.assertEqual(found.launches, expected.launches)
            self.assertEqual(found.stored, expected.stored)

    def test_ground_spares(self):
        """Planes that share many satellites have the missions of a policy with as many
        ground spares, which planes share."""
        late = FailureModel(ExponentialLifetime(0.2), launch_delay_years=0.3)
        for model, seed in itertools.product((MODEL, late), range(6)):
            options = {"planes": 3, "detection_years": 0.1}
            policy = OrderPolicy(_share(30), ground_spares=30, shared_ground=True)
            found = _plan(policy, **options).simulate(model, seed)
            expected = _plan(None, ground_spares=30, replenish=True, **options)
            expected = expected.simulate(model, seed)
            with self.subTest(seed=seed):
                self.assertTrue(found.failures)
                self.assertEqual(found.operating, expected.operating)
                made = [
                    sum(p.satellites for p in history.production if p.begin <= begin)
                    for history in (found, expected)
                    for begin in [history.begin]
                ]
                self.assertEqual(*made)

    def test_state(self):
        """Planes know the same stock, which one may buy for another to launch."""
        states = []

        def rule(state):
            states.append(state)
            if state.time == 0:
                return PlaneOrder(buy=2 * (state.plane == 0))
            return PlaneOrder(launch=state.ground * (state.plane == 1))

        policy = OrderPolicy(rule, 0, 1.0, 1, 0.25, shared_ground=True)
        model = FailureModel(ExponentialLifetime(1e-9))
        history = _plan(policy, years=4.0).simulate(model, 1)
        found = [(s.time, s.plane, s.ground, len(s.building)) for s in states[:6]]
        self.assertEqual(
            found,
            [
                (0.0, 0, 1, 0),
                (0.0, 1, 1, 2),
                (1.0, 0, 3, 0),
                (1.0, 1, 3, 0),
                (2.0, 0, 0, 0),
                (2.0, 1, 0, 0),
            ],
        )
        for state in states:
            self.assertEqual([plane.shared for plane in state.planes], [True, True])
            self.assertEqual(state.planes[state.plane].expected, state.ordered)
            for plane in state.planes:
                self.assertEqual(plane.ground, state.ground + len(state.building))
        begin = history.begin
        self.assertEqual(history.stored, [(begin, begin + 1.0, 1)])
        spares = [l for l in history.launches if l.purpose == "spare"]
        self.assertEqual({l.plane for l in spares}, {1})
        made = [p for p in history.production if p.purpose == "spare"]
        self.assertEqual(sum(p.satellites for p in made), 3)

    def test_all_decide(self):
        """Every plane decides once satellites for the stock are ready, and the last of
        them goes to one plane."""
        launched = 0
        for seed in range(20):
            decided = []

            def rule(state, decided=decided):
                decided.append(state)
                return _share(1)(state)

            policy = OrderPolicy(rule, shared_ground=True)
            history = _plan(policy, planes=3, years=5.0).simulate(MODEL, seed)
            again = [s.plane for s in decided if s.time == 1.0]
            self.assertEqual(again, [0, 1, 2])
            self.assertLessEqual(max(state.ground for state in decided), 4)
            launched += sum(l.purpose == "spare" for l in history.launches)
        self.assertGreater(launched, 20)

    def test_types(self):
        """Each type of satellite has its own stock."""
        states = []

        def rule(state):
            states.append(state)
            return PlaneOrder()

        kinds = ("a", "a", "b", "b")
        policy = OrderPolicy(rule, 0, 1.0, 2, shared_ground=True)
        plan = DeploymentSchedule(years=2).plan(
            {"a": _walker(2, 2), "b": _walker(2, 2)},
            policy=RestorationPolicy(resupply=policy),
            capability=_capability(4, 2),
        )
        history = plan.simulate(MODEL, 1)
        self.assertEqual(sum(p.purpose == "spare" for p in history.production), 2)
        for state in states:
            shared = [kind == kinds[state.plane] for kind in kinds]
            self.assertEqual([plane.shared for plane in state.planes], shared)
            self.assertEqual(state.ground, 2)

    def test_stage(self):
        """The planes of a stage share the stock once they are decided, and others keep
        that of planes that it retires."""
        for reconfigure, planes in (((), {0, 1}), ((0,), {1})):
            states = []

            def rule(state, states=states):
                states.append(state)
                return _share(1)(state)

            policy = OrderPolicy(rule, 0, 0.5, 2, shared_ground=True)
            stages = [Stage([1], 3.0, reconfigure=reconfigure, transfer_years=0.1)]
            history = _plan(policy, stages=stages, years=8.0).simulate(MODEL, 2)
            first = [s for s in states if s.time < 3.0]
            last = [s for s in states if s.time > 3.5]
            with self.subTest(reconfigure=reconfigure):
                self.assertEqual({state.plane for state in first}, {0})
                self.assertEqual({state.plane for state in last}, planes)
                for state in last:
                    found = {k for k, plane in enumerate(state.planes) if plane.shared}
                    self.assertEqual(found, planes)
                begin = history.begin
                made = [p for p in history.production if p.purpose == "spare"]
                self.assertEqual((made[0].begin, made[0].satellites), (begin, 2))
                self.assertFalse(any(p.begin == begin + 3.0 for p in made))

    def test_pooled(self):
        """The satellites missing are those of a closed queue with as many in production,
        whose probabilities do not depend on how long each takes."""
        rate, lead, spares, count = 0.2, 1.0, 2, 9
        chances = [1.0]
        for made in range(1, count + spares + 1):
            left = min(count, count + spares - made + 1)
            chances.append(chances[-1] * left * rate * lead / made)
        chances = np.array(chances) / sum(chances)
        missing = np.maximum(np.arange(len(chances)) - spares, 0) @ chances
        policy = OrderPolicy(_share(spares), ground_spares=spares, shared_ground=True)
        mission = _plan(policy, planes=3, years=44.0)
        found = []
        for history in mission.simulate_many(MODEL, 1, histories=150):
            start, end = history.begin + 4.0, history.begin + 42.0
            spans = [
                min(b, end) - max(a, start)
                for spans in history.operating.values()
                for a, b in spans
                if b > start and a < end
            ]
            found.append(count - sum(spans) / (end - start))
        error = np.std(found) / len(found) ** 0.5
        self.assertLess(error, 0.03 * missing)
        self.assertAlmostEqual(np.mean(found), missing, delta=3.5 * error)


class TestSupply(unittest.TestCase):
    def _solve(self, lead, supply):
        """Orders of a small plane with a supply."""
        model = dataclasses.replace(PLANE, lead_years=lead, years=4)
        problem = model._get_problem()  # pylint: disable=protected-access
        return solve_orders(**problem, supply=supply)

    def test_always(self):
        """Orders with enough there are those without a supply, and none are placed with
        none there."""
        for lead in (0.0, 0.5, 1.5):
            always, never = np.zeros((2, 8, 3))
            always[:, -1] = never[:, 0] = 1.0
            values, orders = self._solve(lead, None)
            found, tables = self._solve(lead, always)
            np.testing.assert_allclose(found, values)
            np.testing.assert_array_equal(tables[..., -1], orders)
            self.assertTrue(np.all(tables <= np.arange(3)))
            self.assertTrue(np.all(tables[..., 0] == 0))
            found, _ = self._solve(lead, never)
            self.assertEqual(found[1].max(), 0.0)
            self.assertTrue(np.all(found[0] >= values[0] - 1e-9))

    def test_best(self):
        """No other orders cost less, of those that the supply allows."""
        model = ReplenishmentModel(
            1, 0.5, 3, 0, 10, 5, 30, review_years=1, max_spares=1
        )
        problem = model._get_problem()  # pylint: disable=protected-access
        problem = problem | {
            name: problem[name][:1]
            for name in ("period_costs", "order_costs", "discount")
        }
        supply = np.array([[0.5, 0.3, 0.2], [0.2, 0.8, 0.0], [0.6, 0.0, 0.4]])
        values, tables = solve_orders(**problem, supply=supply)
        falls, costs = problem["transitions"], problem["period_costs"][0]
        prices = problem["order_costs"][0]
        later = np.zeros(3)
        for review in reversed(range(3)):
            after = costs + falls @ later
            later = np.zeros(3)
            for level, there in itertools.product(range(3), range(3)):
                options = [
                    prices[n] + after[level + n]
                    for n in range(min(there, 2 - level) + 1)
                ]
                later[level] += supply[review, there] * min(options)
                found = tables[review, level, there]
                self.assertAlmostEqual(options[found], min(options))
        np.testing.assert_allclose(values[0], later)

    def test_invalid(self):
        """Given orders have no supply."""
        problem = PLANE._get_problem()  # pylint: disable=protected-access
        with self.assertRaisesRegex(ValueError, "without a supply"):
            solve_orders(**problem, orders=np.zeros(3), supply=np.ones((12, 3)))


class TestSharedStockModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = SharedStockModel(PLANE, 3)
        cls.plan = cls.model.optimize(runs=1000)

    def test_one_plane(self):
        """The simulations of one plane give the exact results of its policy, also with
        launches that fail or take other times, and costs discounted."""
        for changes in (
            {},
            {"launch_years": 0.0, "launch_failure": 0.2},
            {"launch_years": 1.0, "discount_rate": 0.1, "holding_cost": 2},
            {"spare_failure_rate": 0.1, "max_spares": 2, "launch_capacity": 1},
            # (losses are not known until the launches arrive, in two reviews)
            {"launch_years": 1.0, "launch_failure": 0.4},
            {"max_order": 1, "failure_rate": 0.5},
        ):
            plane = dataclasses.replace(PLANE, **changes)
            plan = SharedStockModel(plane, 1).optimize(runs=6000)

            def rule(state, table=plan.table):
                held = _stock(state.operating, *state.ordered, spares=state.spares)
                return table(dataclasses.replace(state, planes=(held,)))

            exact = dataclasses.replace(plane, max_ground=5).evaluate(rule)
            exact = exact.metrics(plan.spares, plan.ground_spares)
            found = plan.metrics()
            self.assertEqual(list(found), list(exact))
            with self.subTest(**changes):
                self.assertAlmostEqual(
                    found["cost"], exact["cost"], delta=3.5 * plan.error
                )
                for name, value in exact.items():
                    self.assertAlmostEqual(
                        found[name], value, delta=0.05 * abs(value) + 0.01, msg=name
                    )

    def test_targets(self):
        """If what planes want is known, each satellite is bought to be ready as it is
        wanted, or not if it costs more than the wait for it."""
        search = _Search(SharedStockModel(PLANE, 2))  # (ready in 2 reviews)
        wanted = np.array([[1, 0, 2, 0, 0, 3, 1, 0, 0, 0, 1, 0]]).T
        targets, start = search.solve_ground(np.repeat(wanted, 2, axis=1), 1e4)
        self.assertEqual(start, 1)
        self.assertEqual(targets[:9].tolist(), [2, 2, 0, 3, 4, 1, 0, 0, 1])
        self.assertTrue(np.all(targets[9:] < -1000))
        # (20 for a satellite, and 2.5 for each of the reviews left without it)
        targets, start = search.solve_ground(np.repeat(wanted, 2, axis=1), 5.0)
        self.assertEqual(start, 1)
        supply, bought = start, 0
        for target, count in zip(targets, wanted[:, 0]):
            supply -= count
            bought += max(target - supply, 0)
            supply = max(supply, target)
        self.assertEqual(bought, 2)

    def test_largest_order(self):
        """Planes buy no more at a review than the most of an order, and sooner if they
        cannot buy all at once."""
        wanted = np.repeat([[0], [0], [0], [0], [0], [8], *[[0]] * 6], 2, axis=1)
        bought = []
        for most in (None, 2):
            plane = dataclasses.replace(PLANE, max_order=most)
            targets, supply = _Search(SharedStockModel(plane, 2)).solve_ground(
                wanted, 1e4
            )
            self.assertEqual(supply, 0)
            bought.append([])
            for target, count in zip(targets, wanted[:, 0]):
                supply -= count
                buy = min(max(int(target) - supply, 0), 2 * (most or 100))
                bought[-1].append(buy)
                supply += buy
        # (ready in two reviews, and four at most for both planes)
        self.assertEqual(bought[0][:6], [0, 0, 0, 8, 0, 0])
        self.assertEqual(bought[1][:6], [0, 0, 4, 4, 0, 0])

    def test_largest_order_in_missions(self):
        """Missions buy no more than the most of an order for each plane, as expected."""
        plane = dataclasses.replace(PLANE, failure_rate=0.5, max_order=1)
        plan = SharedStockModel(plane, 3).optimize(runs=2000)
        policy, rule, orders = plan.policy(), plan.table, []

        def watch(state):
            orders.append((state.time, rule(state)))
            return orders[-1][1]

        mission = _plan(
            dataclasses.replace(policy, rule=watch),
            years=6.0,
            planes=3,
            per_plane=2,
            launch_capacity=2,
        )
        model, made, most = FailureModel(ExponentialLifetime(0.5)), [], 0
        for seed in range(300):
            orders.clear()
            mission.simulate(model, seed)
            made.append(sum(order.buy for _, order in orders))
            self.assertLessEqual(max(order.buy for _, order in orders), 1)
            times = {time for time, _ in orders}
            most = max(
                most, *(sum(o.buy for at, o in orders if at == time) for time in times)
            )
        self.assertEqual(most, 3)
        error = np.std(made) / len(made) ** 0.5
        self.assertAlmostEqual(
            plan.metrics()["satellites"], np.mean(made), delta=5 * error
        )

    def test_two_planes(self):
        """The cost is close to the least of all policies, and neither is below the
        bound."""
        for changes in ({}, {"failure_rate": 0.1, "satellite_cost": 50}):
            plane = dataclasses.replace(PLANE, **changes)
            model = SharedStockModel(plane, 2)
            plan, bound = model.optimize(runs=6000), model.compute_bound()
            least = _solve_two(plane, 4, 2)
            cost = plan.metrics()["cost"]
            with self.subTest(**changes):
                self.assertLess(bound, least)
                self.assertLess(cost, 1.06 * least + 3 * plan.error)
                self.assertGreater(cost, least - 3 * plan.error)

    def test_saving(self):
        """Planes that share save more the more they are, but never below the bound."""
        separate = dataclasses.replace(PLANE, max_ground=3).optimize()
        costs = [separate.metrics()["cost"]]
        for planes in (3, 12):
            model = SharedStockModel(PLANE, planes)
            plan = model.optimize(runs=1000)
            costs.append(plan.metrics()["cost"] / planes)
            bound = model.compute_bound() / planes
            self.assertGreater(costs[-1], bound)
        self.assertLess(costs[2], costs[1])
        self.assertLess(costs[2], costs[0])
        self.assertLess(costs[2] - bound, 0.5 * (costs[0] - bound))

    def test_missions(self):
        """Missions that follow the plan have the expected results."""
        plan = self.plan
        mission = _plan(
            plan.policy(), years=6.0, planes=3, per_plane=2, launch_capacity=2
        )
        rows = []
        for history in mission.simulate_many(MODEL, 1, histories=400):
            operating = sum(b - a for s in history.operating.values() for a, b in s)
            made = sum(p.satellites for p in history.production if p.purpose == "spare")
            rows.append(
                (
                    made - plan.ground_spares,
                    sum(l.purpose == "spare" for l in history.launches),
                    6 - operating / 6,
                    sum((b - a) * count for a, b, count in history.parked) / 6,
                    sum((b - a) * count for a, b, count in history.stored) / 6,
                )
            )
        found = plan.metrics()
        for name, values in zip(list(found)[1:], np.transpose(rows)):
            with self.subTest(name=name):
                error = values.std() / len(values) ** 0.5
                self.assertAlmostEqual(found[name], values.mean(), delta=5 * error)

    def test_rule(self):
        """The planes with the fewest satellites have the first on the ground, and those
        bought do not count those that planes wait for."""
        plan = self.plan
        launches = np.zeros_like(plan.table.launches)
        launches[:, :2, 1:] = 1  # (one, of planes with fewer than two)
        targets = np.full(len(plan.table.targets), 3)
        table = dataclasses.replace(plan.table, launches=launches, targets=targets)

        def decide(plane, ground, *planes, building=()):
            own = planes[plane]
            state = OrderState(
                0.0,
                6.0,
                plane,
                2,
                2 - own.operating,
                own.spares,
                own.expected,
                planes=planes,
                ground=ground,
                building=building,
            )
            return tuple(table(state))

        full, one, none = _stock(2), _stock(1), _stock(0)
        self.assertEqual(decide(0, 1, one, one), (1, 4))
        self.assertEqual(decide(1, 1, one, one), (0, 4))
        self.assertEqual(decide(0, 1, one, none), (0, 4))
        self.assertEqual(decide(1, 1, one, none), (1, 4))
        self.assertEqual(decide(0, 2, one, none), (1, 3))
        self.assertEqual(decide(0, 1, one, full, building=(0.5, 1.0)), (1, 1))
        self.assertEqual(decide(0, 1, one, _stock(0, shared=False)), (1, 3))
        # (a satellite on its way counts)
        self.assertEqual(decide(0, 1, _stock(1, 0.5), one), (0, 3))
        self.assertEqual(decide(0, 5, full, full), (0, 0))

    def test_compare(self):
        """Plans are the same for the same seed, and compare by all of their numbers."""
        again = self.model.optimize(runs=1000)
        self.assertEqual(again, self.plan)
        self.assertEqual(hash(again), hash(self.plan))
        self.assertEqual(str(again.policy()), str(self.plan.policy()))
        for name in ("launches", "targets"):
            other = getattr(self.plan.table, name).copy()
            other[1] += 1
            table = dataclasses.replace(self.plan.table, **{name: other})
            self.assertNotEqual(table, self.plan.table)
            self.assertNotEqual(str(table), str(self.plan.table))
        self.assertNotEqual(self.plan.table, 1)
        table = dataclasses.replace(self.plan.table, max_order=1)
        self.assertNotEqual(table, self.plan.table)
        self.assertNotEqual(str(table), str(self.plan.table))
        other = self.model.optimize(runs=1000, seed=1)
        self.assertNotEqual(other.metrics(), self.plan.metrics())

    def test_planes_as_float(self):
        """A whole number of planes may be a float, as of a row of a table."""
        model = SharedStockModel(PLANE, np.float64(3.0))
        self.assertIsInstance(model.planes, int)
        self.assertEqual(model, self.model)
        self.assertEqual(model.optimize(runs=1000), self.plan)

    def test_invalid(self):
        """Models, and planes that do not share, raise errors."""
        for planes in (0, 1.5):
            with self.assertRaisesRegex(ValueError, "planes must be"):
                SharedStockModel(PLANE, planes)
        for changes in ({"launch_years": 1.5}, {"discount_rate": -0.1}):
            with self.assertRaises(ValueError):
                SharedStockModel(dataclasses.replace(PLANE, **changes), 2)
        with self.assertRaisesRegex(ValueError, "runs"):
            self.model.optimize(runs=1)
        with self.assertRaisesRegex(ValueError, "planes of 2 satellites, not 3"):
            self.plan.table(OrderState(0.0, 1.0, 0, 3, 0, 0))
        planes = (_stock(2, shared=False),)
        with self.assertRaisesRegex(ValueError, "share the satellites"):
            self.plan.table(OrderState(0.0, 1.0, 0, 2, 0, 0, planes=planes))

    def test_warning(self):
        """A plan with as many spares in orbit as the model allows warns."""
        with self.assertWarnsRegex(UserWarning, "max_spares"):
            self.model.optimize(runs=10)
        with self.assertWarnsRegex(UserWarning, "max_spares"):
            self.model.compute_bound()


if __name__ == "__main__":
    unittest.main()
