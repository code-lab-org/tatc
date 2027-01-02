import math
import unittest
import warnings

import numpy as np
from scipy import stats

from tatc.tradespace import (
    Infeasible,
    LaunchCost,
    ServicingPolicy,
    SparesCost,
    SparesPolicy,
    SupplyChain,
    configure,
    evaluate_spares,
    get_parking_transfers,
    simulate_spares,
    spares_space,
)
from tatc.sizing import compute_transfer_delta_v
from tatc.tradespace.missions.spares._aging import AgingStock, find_fixed_point
from tatc.tradespace.missions.spares._simulation import get_warmup
from tatc.tradespace.missions.spares._steady_state import get_shortage

# the case study of Jakob et al. (2019): 40 planes of 40 satellites at 1,200 km
CHAIN = SupplyChain(
    planes=40,
    satellites_per_plane=40,
    altitude=1200e3,
    inclination=50,
    failure_rate=0.05,
    procurement_years=90 / 365,
    launch_wait_years=66.7 / 365,
    launch_capacity=34,
    dry_mass=150,
    specific_impulse=2160 / 9.80665,
)
COSTS = SparesCost(
    satellite=0.5,
    holding=0.5,
    launches=[LaunchCost(per_launch=47.6), LaunchCost(per_satellite=10)],
    maneuvering=0.001,
)
IN_PLANE = SparesPolicy(order=20, reorder=4)
PARKING = SparesPolicy(
    order=4,
    reorder=3,
    parking_orbits=3,
    parking_altitude=792.3e3,
    parking_order=8,
    parking_reorder=8,
)


class TestEvaluateSpares(unittest.TestCase):
    def test_shortage(self):
        mean = np.array([0.0, 0.5, 3.0, 800.0])
        for reorder in [0, 3, 900]:
            k = np.arange(reorder + 1, reorder + 2000)
            expected = [np.sum((k - reorder) * stats.poisson.pmf(k, m)) for m in mean]
            np.testing.assert_allclose(
                get_shortage(reorder, mean), expected, atol=1e-9, err_msg=reorder
            )

    def test_in_plane_case_study(self):
        # the study's optimum without parking orbits: 503.2 M$ a year
        metrics = evaluate_spares(CHAIN, IN_PLANE, COSTS)
        self.assertAlmostEqual(metrics.cost, 503.2, delta=0.05)
        self.assertEqual(metrics.manufacturing, 0.5 * 80)
        self.assertAlmostEqual(metrics.launch, 47.6 * 80 / 20)
        self.assertEqual(metrics.maneuvering, 0)
        self.assertEqual(metrics.parking_fill_rate, 1)
        lead = (90 + 66.7) / 365
        self.assertAlmostEqual(metrics.lead_time, lead)
        self.assertAlmostEqual(metrics.plane_stock, 20 / 2 + 4 - 2 * lead + 0.5)
        self.assertEqual(metrics.drifting_stock, 0)

    def test_parking_case_study(self):
        # the study's optimum with parking orbits: 319.1 M$ a year (319.2 with
        # altitudes above the mean radius of the Earth rather than equatorial,
        # and Julian years rather than years of 365 days)
        metrics = evaluate_spares(CHAIN, PARKING, COSTS)
        self.assertAlmostEqual(metrics.cost, 319.1, delta=0.1)
        self.assertAlmostEqual(metrics.launch, 47.6 * 80 / 32)  # 32 a launch
        self.assertGreater(metrics.total_fill_rate, 0.95)
        self.assertGreater(metrics.maneuvering, 0)
        self.assertEqual(metrics.metrics()["cost"], metrics.cost)
        # the spares drifting to their planes, by Little's law
        self.assertAlmostEqual(metrics.drifting_stock, 80 * metrics.lead_time)

    def test_hold_drifting(self):
        held = evaluate_spares(CHAIN, PARKING, configure(COSTS, hold_drifting=True))
        metrics = evaluate_spares(CHAIN, PARKING, COSTS)
        self.assertEqual(held.drifting_stock, metrics.drifting_stock)
        self.assertAlmostEqual(
            held.holding - metrics.holding, 0.5 * metrics.drifting_stock
        )
        in_plane = evaluate_spares(
            CHAIN, IN_PLANE, configure(COSTS, hold_drifting=True)
        )
        self.assertEqual(in_plane.cost, evaluate_spares(CHAIN, IN_PLANE, COSTS).cost)

    def test_more_parking_spares_fill_more(self):
        fills = [
            evaluate_spares(
                CHAIN, configure(PARKING, parking_reorder=k), COSTS
            ).parking_fill_rate
            for k in range(2, 9)
        ]
        self.assertTrue(np.all(np.diff(fills) > 0))

    def test_parking_transfers(self):
        transfers = get_parking_transfers(CHAIN, PARKING)
        self.assertLess(transfers.drift, 0)  # the lower orbits regress faster
        self.assertAlmostEqual(transfers.cycle, 2 * math.pi / abs(transfers.drift))
        self.assertEqual(transfers.delta_v, compute_transfer_delta_v(792.3e3, 1200e3))
        self.assertAlmostEqual(transfers.flight * 365.25 * 1440, 52, delta=1)
        self.assertGreater(transfers.propellant, 0)
        # the lead time of the parking orbits' orders: within a third of a cycle
        lead = evaluate_spares(CHAIN, PARKING, COSTS).lead_time
        self.assertTrue(transfers.flight < lead < transfers.cycle / 3)
        with self.assertRaises(ValueError):
            get_parking_transfers(CHAIN, IN_PLANE)

    def test_infeasible(self):
        with self.assertRaises(Infeasible):  # 40 satellites a launch
            evaluate_spares(CHAIN, configure(PARKING, parking_order=10), COSTS)
        with self.assertRaises(Infeasible):  # no drift
            evaluate_spares(CHAIN, configure(PARKING, parking_altitude=1200e3), COSTS)

    def test_invalid(self):
        for fields in [
            {"altitude": -1},
            {"inclination": 200},
            {"dry_mass": -1},
            {"specific_impulse": 0},
        ]:
            with self.assertRaises(ValueError, msg=fields):
                configure(CHAIN, **fields)
        with self.assertRaises(ValueError):
            configure(PARKING, parking_altitude=-1)
        with self.assertRaises(ValueError):
            configure(COSTS, holding=-1)
        with self.assertRaises(ValueError):
            SparesPolicy(order=0)
        with self.assertRaises(ValueError):
            SparesPolicy(parking_orbits=2)
        with self.assertRaises(ValueError):
            SparesCost(1, 1, launches=[])
        with self.assertRaises(ValueError):
            SparesPolicy(order=2.5)
        policy = SparesPolicy(
            order=3.0, parking_orbits=np.int64(2), parking_altitude=8e5
        )
        self.assertIsInstance(policy.order, int)
        self.assertIsInstance(policy.parking_orbits, int)

    def test_price_launch(self):
        costs = SparesCost(
            1, 1, [LaunchCost(per_launch=50), LaunchCost(per_satellite=2, per_kg=0.1)]
        )
        self.assertEqual(costs.price_launch(4, 100), 4 * (2 + 10))
        self.assertEqual(costs.price_launch(5, 100), 50)


class TestShortage(unittest.TestCase):
    """The satellites missing, and policies that order only once failures wait."""

    # the constellation and policies of Han et al. (2025, 2026), and the satellites
    # missing from each plane that they give
    DIRECT = SparesPolicy(order=2, reorder=-1)
    INDIRECT = SparesPolicy(4, 0, 1, 735e3, 23, 2)

    def _chain(self, days):
        return configure(
            CHAIN,
            procurement_years=days / 365.25,
            launch_wait_years=days / 365.25,
            launch_capacity=92,
        )

    def test_most_spares(self):
        self.assertEqual(self.DIRECT.most_spares, 1)
        self.assertEqual(SparesPolicy(order=2, reorder=-3).most_spares, 0)
        self.assertEqual(PARKING.most_spares, 7)

    def test_published_direct(self):
        chain = self._chain(10)
        expected = evaluate_spares(chain, self.DIRECT, COSTS)
        self.assertAlmostEqual(expected.plane_shortage / 0.0591, 1, delta=0.02)
        self.assertAlmostEqual(expected.availability, 1 - expected.plane_shortage / 40)
        self.assertEqual(expected.parking_outage, 0)
        runs = simulate_spares(chain, self.DIRECT, COSTS, runs=20, years=30)
        self.assertAlmostEqual(
            runs.plane_shortage.mean() / expected.plane_shortage, 1, delta=0.05
        )

    def test_published_indirect(self):
        chain = self._chain(20)
        expected = evaluate_spares(chain, self.INDIRECT, COSTS)
        runs = simulate_spares(chain, self.INDIRECT, COSTS, runs=10, years=50)
        self.assertAlmostEqual(
            runs.plane_shortage.mean() / expected.plane_shortage, 1, delta=0.05
        )
        self.assertAlmostEqual(
            runs.parking_outage.mean(), expected.parking_outage, delta=0.01
        )
        # the study takes spares once in line with the plane, which are then missing
        # for longer (it also has fewer failures of planes that are not full)
        later = configure(self.INDIRECT, reserve=False)
        runs = simulate_spares(chain, later, COSTS, runs=10, years=50)
        self.assertAlmostEqual(runs.plane_shortage.mean() / 0.2387, 1, delta=0.08)
        self.assertGreater(runs.plane_shortage.mean(), expected.plane_shortage)
        with self.assertRaises(ValueError):
            evaluate_spares(chain, later, COSTS)

    def test_orders_of_one(self):
        """Orders of one leave the spares of an infinite-server queue, whatever the
        distribution of their lead times, as simulated."""
        policy, wait = SparesPolicy(order=1, reorder=4), 0.2
        mean = 2.16
        demands = np.arange(100)
        shares = stats.poisson.pmf(demands, mean)
        fill = shares[:5].sum()
        missing = (shares * np.maximum(demands - 5, 0)).sum()
        stock = (shares * np.maximum(5 - demands, 0)).sum()
        for launch in (0.0, 0.5, 1.0):
            chain = configure(
                CHAIN,
                satellites_per_plane=36,
                failure_rate=0.3,
                procurement_years=(1 - launch) * wait,
                launch_wait_years=launch * wait,
            )
            found = evaluate_spares(chain, policy, COSTS)
            # (also if spares hardly fail)
            aging = configure(chain, spare_failure_rate=1e-9)
            for metrics in (found, evaluate_spares(aging, policy, COSTS)):
                with self.subTest(launch=launch):
                    self.assertAlmostEqual(metrics.plane_fill_rate, fill, places=5)
                    self.assertAlmostEqual(metrics.plane_shortage, missing, places=5)
                    self.assertAlmostEqual(metrics.plane_stock, stock, places=5)
        runs = simulate_spares(chain, policy, COSTS, runs=10, years=40, seed=1).mean()
        self.assertAlmostEqual(runs.plane_fill_rate, fill, delta=0.01)
        self.assertAlmostEqual(runs.plane_shortage, missing, delta=0.01)

    def test_orders_of_one_in_parking_orbits(self):
        """Orders of one of a parking orbit also arrive whenever they are launched."""
        chain = configure(
            CHAIN, satellites_per_plane=20, procurement_years=0.1, launch_wait_years=0.4
        )
        policy = SparesPolicy(2, 1, 3, 800e3, 1, 2)
        found = evaluate_spares(chain, policy, COSTS)
        # the orders of planes of each parking orbit in a mean lead time
        mean = chain.planes * chain.plane_failures / 2 / 3 * 0.5
        demands = np.arange(100)
        shares = stats.poisson.pmf(demands, mean)
        self.assertAlmostEqual(found.parking_fill_rate, shares[:3].sum())
        self.assertAlmostEqual(
            found.parking_stock, 2 * (shares * np.maximum(3 - demands, 0)).sum()
        )

    def test_stock_of_late_orders(self):
        """Planes that order once failures wait have the spares that are left of their
        orders, and the cost of holding them."""
        chain = configure(CHAIN, procurement_years=0.5, launch_wait_years=0.0)
        for order, reorder in ((2, -1), (4, -2)):
            policy = SparesPolicy(order, reorder)
            found = evaluate_spares(chain, policy, COSTS)
            runs = simulate_spares(chain, policy, COSTS, runs=10, years=40, seed=1)
            with self.subTest(order=order):
                self.assertAlmostEqual(
                    runs.plane_stock.mean() / found.plane_stock, 1, delta=0.08
                )
                self.assertAlmostEqual(
                    found.holding, 0.5 * chain.planes * found.plane_stock
                )

    def test_reorder_of_an_empty_plane(self):
        with self.assertRaises(ValueError):
            evaluate_spares(CHAIN, SparesPolicy(order=41, reorder=-40), COSTS)


class TestSimulateSpares(unittest.TestCase):
    def test_few_satellites(self):
        # no more satellites fail than operate, however long spares take to arrive
        chain = configure(
            CHAIN,
            planes=2,
            satellites_per_plane=2,
            failure_rate=2.0,
            procurement_years=3.0,
            launch_wait_years=1.0,
        )
        runs = simulate_spares(chain, SparesPolicy(1, 0), COSTS, runs=10)
        self.assertTrue(runs.plane_shortage.between(0, 2).all())
        self.assertTrue(runs.availability.between(0, 1).all())
        self.assertGreater(runs.plane_shortage.mean(), 1)

    def test_agrees_with_analytic(self):
        for policy in [IN_PLANE, PARKING]:
            expected = evaluate_spares(CHAIN, policy, COSTS)
            runs = simulate_spares(CHAIN, policy, COSTS, runs=20, seed=1)
            self.assertEqual(len(runs), 20)
            means = runs.mean()
            for name in ["plane_stock", "lead_time", "cost"]:
                self.assertAlmostEqual(
                    means[name] / getattr(expected, name), 1, delta=0.03, msg=name
                )
            self.assertAlmostEqual(
                means.drifting_stock,
                expected.drifting_stock,
                delta=0.03 * expected.drifting_stock,
            )
            for name in ["plane_fill_rate", "parking_fill_rate"]:
                self.assertAlmostEqual(
                    means[name], getattr(expected, name), delta=0.005, msg=name
                )

    def test_drifting_east(self):
        # parking orbits above the planes, and retrograde planes, drift east
        # relative to the planes
        for chain, policy in [
            (
                configure(CHAIN, altitude=800e3),
                configure(PARKING, parking_altitude=1e6),
            ),
            (configure(CHAIN, inclination=130), PARKING),
        ]:
            self.assertGreater(get_parking_transfers(chain, policy).drift, 0)
            expected = evaluate_spares(chain, policy, COSTS)
            means = simulate_spares(chain, policy, COSTS, runs=20, seed=1).mean()
            self.assertAlmostEqual(means.lead_time / expected.lead_time, 1, delta=0.03)
            self.assertAlmostEqual(
                means.drifting_stock / expected.drifting_stock, 1, delta=0.03
            )
            self.assertAlmostEqual(
                means.plane_fill_rate, expected.plane_fill_rate, delta=0.005
            )

    def test_hold_drifting(self):
        held = simulate_spares(
            CHAIN, PARKING, configure(COSTS, hold_drifting=True), runs=2, seed=3
        )
        runs = simulate_spares(CHAIN, PARKING, COSTS, runs=2, seed=3)
        np.testing.assert_allclose(
            held.holding - runs.holding, 0.5 * runs.drifting_stock
        )

    def test_warmup(self):
        lead = CHAIN.procurement_years + CHAIN.launch_wait_years
        self.assertAlmostEqual(get_warmup(CHAIN, IN_PLANE, 15), 2 * lead)
        transfers = get_parking_transfers(CHAIN, PARKING)
        self.assertAlmostEqual(
            get_warmup(CHAIN, PARKING, 15),
            2 * (lead + transfers.cycle + transfers.flight),
        )
        self.assertEqual(get_warmup(CHAIN, PARKING, 0.5), 0.5)
        # the default warm-up is that of a simulation given it
        default = simulate_spares(CHAIN, PARKING, COSTS, years=2, runs=2, seed=3)
        given = simulate_spares(
            CHAIN,
            PARKING,
            COSTS,
            years=2,
            warmup_years=get_warmup(CHAIN, PARKING, 2),
            runs=2,
            seed=3,
        )
        self.assertTrue(default.equals(given))
        # without one, the stocks start higher than in steady state
        cold = simulate_spares(
            CHAIN, PARKING, COSTS, years=2, warmup_years=0, runs=20, seed=3
        )
        warm = simulate_spares(CHAIN, PARKING, COSTS, years=2, runs=20, seed=3)
        self.assertGreater(cold.parking_stock.mean(), warm.parking_stock.mean())

    def test_seed(self):
        first = simulate_spares(CHAIN, PARKING, COSTS, runs=2, seed=3)
        second = simulate_spares(CHAIN, PARKING, COSTS, runs=2, seed=3)
        self.assertTrue(first.equals(second))

    def test_shortage_waits(self):
        # a scarce policy: failures wait for spares, and orders for parking orbits
        policy = SparesPolicy(1, 0, 1, 700e3, 1, 0)
        runs = simulate_spares(CHAIN, policy, COSTS, years=3, runs=3, seed=0)
        self.assertTrue((runs.plane_fill_rate < 0.5).all())
        self.assertTrue((runs.parking_fill_rate < 1).all())
        self.assertTrue(np.isfinite(runs.cost).all())

    def test_invalid(self):
        with self.assertRaises(ValueError):
            simulate_spares(CHAIN, PARKING, COSTS, years=0)
        with self.assertRaises(Infeasible):
            simulate_spares(CHAIN, configure(PARKING, parking_order=10), COSTS)


def _solve_exactly(chain, stock):
    """The spares of a plane, its failures that wait, and how often it has spares, if it
    orders one in place of each, which waits for a launch independently of the others:
    a birth-death process."""
    levels = np.arange(stock, -chain.satellites_per_plane - 1, -1)
    falls = chain.plane_failures + chain.spare_failure_rate * np.maximum(levels, 0)
    rises = (stock - levels) / chain.launch_wait_years
    shares = np.cumprod(np.append(1.0, falls[:-1] / rises[1:]))
    shares /= shares.sum()
    return (
        shares @ np.maximum(levels, 0),
        shares @ np.maximum(-levels, 0),
        shares[levels > 0].sum(),
    )


class TestFailingSpares(unittest.TestCase):
    """Test cases for spares that fail in orbit as they wait."""

    def test_invalid(self):
        """Spares fail at a rate that is not negative."""
        with self.assertRaisesRegex(ValueError, "of spares must not be negative"):
            configure(CHAIN, spare_failure_rate=-0.1)

    def test_positions(self):
        """Without failures of spares, an inventory position is as often at each level."""
        # pylint: disable=protected-access
        stock = AgingStock(lowest=3, order=4, demand=2.0, aging=0.0)
        np.testing.assert_allclose(stock._get_positions(0.0), 0.25)
        # or else longer at each at which fewer fail
        stock = AgingStock(lowest=3, order=4, demand=2.0, aging=1.0)
        expected = 1 / (2.0 + np.arange(3, 7))
        np.testing.assert_allclose(stock._get_positions(0.0), expected / expected.sum())

    def test_repaired_positions(self):
        """Repaired spares raise the position above those that orders reach."""
        # pylint: disable=protected-access
        for lowest, order, ground in ((1, 3, 0.0), (-1, 4, 0.5), (2, 1, 0.0)):
            stock = AgingStock(lowest, order, 2.0, 0.3, repaired=1.9, extra=60)
            count = order + 60
            on_hand = np.maximum(lowest + np.arange(count), 0)
            falls = 2.0 + 0.3 * np.where(on_hand, np.maximum(on_hand - ground, 1e-3), 0)
            # (the rates of a Markov chain, whose flows balance)
            rates = np.diag(np.full(count - 1, 1.9), 1) + np.diag(falls[1:], -1)
            rates[0, order - 1] += falls[0]
            rates -= np.diag(rates.sum(axis=1))
            equations = np.vstack([rates.T, np.ones(count)])
            expected = np.linalg.lstsq(equations, np.eye(count + 1)[-1], rcond=None)[0]
            with self.subTest(lowest=lowest):
                np.testing.assert_allclose(
                    stock._get_positions(ground), expected, atol=1e-10
                )

    def test_fixed_point(self):
        """Updates that alternate between two values are damped, and there is a warning
        if they do not settle."""
        for factor in (1.0, 20.0, 1000.0):
            (found,) = find_fixed_point(lambda x: factor * np.exp(-x), np.zeros(1))
            self.assertAlmostEqual(found / (factor * math.exp(-found)), 1, 4)
        with self.assertWarnsRegex(UserWarning, "were not found"):
            find_fixed_point(lambda x: x + 1, np.zeros(1))

    def test_levels(self):
        """Spares that fail independently are left with a binomial distribution, after
        each lead time."""
        stock = AgingStock(lowest=5, order=1, demand=0.0, aging=0.7)
        levels, shares = stock.get_levels(np.array([0.5, 2.0]), np.array([0.25, 0.75]))
        expected = 0.25 * stats.binom.pmf(levels, 5, math.exp(-0.35))
        expected += 0.75 * stats.binom.pmf(levels, 5, math.exp(-1.4))
        np.testing.assert_allclose(shares, expected, atol=1e-10)

    def test_ground(self):
        """The spares on the ground at each position are those of the orders that were
        made within a lead time."""
        # pylint: disable=protected-access
        rng = np.random.default_rng(0)
        for order, fixed, wait in ((4, 0.3, 0.2), (1, 0.5, 0.0), (2, 0.0, 1.5)):
            stock = AgingStock(lowest=3, order=order, demand=2.0, aging=0.0)
            ground, left = stock._get_ground(fixed, wait, 0.0)
            expected = np.zeros((2, order))
            for position in range(order):
                # (the time since the last order, and others before it)
                since = rng.gamma(order - position, 0.5, 40000)
                for _ in range(60):
                    lead = fixed + rng.exponential(wait, len(since))
                    expected[0, position] += order * np.mean(lead > since)
                    rest = np.maximum(lead - since, 0)
                    expected[1, position] += order * rest.mean() / (fixed + wait)
                    since = since + rng.gamma(order, 0.5, len(since))
            np.testing.assert_allclose(ground, expected[0], atol=0.03)
            np.testing.assert_allclose(left, expected[1], atol=0.03)

    def test_exact(self):
        """The simulation has the spares of a plane that can be solved exactly."""
        for satellites, stock, rate in ((6, 2, 0.5), (10, 4, 0.2)):
            chain = SupplyChain(
                1, satellites, 1200e3, 50, 0.2, 0, 0.5, 1, spare_failure_rate=rate
            )
            policy = SparesPolicy(1, stock - 1)
            runs = simulate_spares(chain, policy, COSTS, years=100, runs=30, seed=1)
            names = ["plane_stock", "plane_shortage", "plane_fill_rate"]
            errors = runs[names].std() / 30**0.5
            for name, exact in zip(names, _solve_exactly(chain, stock)):
                with self.subTest(name=name, satellites=satellites):
                    self.assertLess(abs(runs[name].mean() - exact), 3.5 * errors[name])
            # (each fails at its rate, and is replaced, as satellites that fail are)
            means = runs.mean()
            self.assertAlmostEqual(
                means.spare_failures / (rate * means.plane_stock), 1, delta=0.05
            )
            self.assertAlmostEqual(
                means.manufacturing
                / (0.5 * (chain.plane_failures + means.spare_failures)),
                1,
                delta=0.05,
            )

    def test_agrees_with_analytic(self):
        """The analytic model agrees with the simulation."""
        chain = configure(CHAIN, spare_failure_rate=0.05)
        servicing = ServicingPolicy(repairable=0.4, travel_years=0.1, refuel=False)
        costs = configure(COSTS, hold_drifting=True)
        for policy, repairs in (
            (IN_PLANE, None),
            (PARKING, None),
            (PARKING, servicing),
        ):
            expected = evaluate_spares(chain, policy, costs, repairs)
            runs = simulate_spares(
                chain, policy, costs, runs=16, seed=1, servicing=repairs
            )
            means = runs.mean()
            for name in (
                "plane_stock",
                "parking_stock",
                "drifting_stock",
                "spare_failures",
                "maneuvering",
                "cost",
            ):
                with self.subTest(name=name, policy=policy, repairs=repairs):
                    value = getattr(expected, name)
                    self.assertAlmostEqual(means[name], value, delta=0.05 * value)
            for name in ("plane_fill_rate", "parking_fill_rate"):
                with self.subTest(name=name, policy=policy, repairs=repairs):
                    value = getattr(expected, name)
                    self.assertAlmostEqual(means[name], value, delta=0.01)

    def test_agrees_if_many_fail(self):
        """The models agree if many spares fail, also on the way to their planes."""
        chain = configure(
            CHAIN,
            planes=10,
            satellites_per_plane=10,
            failure_rate=0.2,
            spare_failure_rate=0.2,
        )
        costs = configure(COSTS, hold_drifting=True)
        for policy in (
            SparesPolicy(3, 4),
            SparesPolicy(20, 4),
            configure(PARKING, order=2, reorder=3, parking_reorder=12),
            configure(PARKING, order=10, parking_order=3, parking_reorder=5),
        ):
            expected = evaluate_spares(chain, policy, costs)
            means = simulate_spares(
                chain, policy, costs, years=40, runs=16, seed=1
            ).mean()
            names = ["plane_stock", "spare_failures", "launch"]
            if policy.parking_orbits:
                names += ["parking_stock", "drifting_stock", "maneuvering"]
                self.assertAlmostEqual(
                    means.parking_fill_rate, expected.parking_fill_rate, delta=0.02
                )
            for name in names:
                with self.subTest(name=name, policy=policy):
                    value = getattr(expected, name)
                    self.assertAlmostEqual(means[name], value, delta=0.03 * value)

    def test_spares_on_the_ground(self):
        """Large orders that take long to arrive do not age before they do."""
        chain = configure(
            CHAIN,
            planes=10,
            satellites_per_plane=10,
            failure_rate=0.2,
            spare_failure_rate=0.2,
            procurement_years=0.6,
            launch_wait_years=0.6,
        )
        policy = SparesPolicy(20, 4)
        expected = evaluate_spares(chain, policy, COSTS).plane_stock
        runs = simulate_spares(chain, policy, COSTS, years=60, runs=16, seed=1)
        self.assertAlmostEqual(runs.plane_stock.mean() / expected, 1, delta=0.032)

    def test_long_lead_times(self):
        """Spares that fail fast and take long to arrive have one solution, which is
        near that of the simulation."""
        # pylint: disable=protected-access
        stock = AgingStock(lowest=21, order=5, demand=5.0, aging=0.5)
        # (more on the ground leave fewer to fail, and so to order)
        few, many = (stock._get_ground(2, 0.1, n)[0].mean() for n in (0.0, 20.0))
        self.assertGreater(few, 2 * many)
        chain = SupplyChain(
            10, 10, 1200e3, 50, 0.5, 2, 0.1, 400, spare_failure_rate=0.5
        )
        policy = SparesPolicy(5, 20)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            expected = evaluate_spares(chain, policy, COSTS).plane_stock
        runs = simulate_spares(chain, policy, COSTS, years=40, runs=10, seed=1)
        self.assertAlmostEqual(expected / runs.plane_stock.mean(), 1, delta=0.15)

    def test_most_repaired(self):
        """Policies are evaluated also if almost all satellites are repaired."""
        chain = configure(CHAIN, spare_failure_rate=0.02)
        for policy in (IN_PLANE, PARKING):
            stocks = [
                evaluate_spares(
                    chain,
                    policy,
                    COSTS,
                    ServicingPolicy(repairable=share, refuel=False),
                ).plane_stock
                for share in (0.99, 0.999)
            ]
            # (which spares that fail limit)
            self.assertLess(stocks[0], stocks[1])
            self.assertAlmostEqual(stocks[1] / stocks[0], 1, delta=0.05)

    def test_few_failures_in_parking_orbits(self):
        """If spares hardly fail, parking orbits have them for whole orders, as if they
        do not."""
        chain = configure(CHAIN, planes=10, spare_failure_rate=1e-6)
        for policy in (
            SparesPolicy(5, 1, 3, 800e3, 2, 1),
            SparesPolicy(4, 1, 3, 800e3, 2, 2),
        ):
            expected = evaluate_spares(chain, policy, COSTS)
            runs = simulate_spares(chain, policy, COSTS, years=60, runs=20, seed=1)
            for name in ("parking_stock", "cost"):
                with self.subTest(name=name, policy=policy):
                    value = getattr(expected, name)
                    self.assertAlmostEqual(runs[name].mean() / value, 1, delta=0.05)

    def test_outage(self):
        """A parking orbit with fewer spares than an order of a plane is out of them."""
        chain = configure(
            CHAIN,
            planes=10,
            satellites_per_plane=10,
            failure_rate=0.2,
            spare_failure_rate=0.2,
        )
        policy = configure(PARKING, order=10, parking_order=3, parking_reorder=1)
        expected = evaluate_spares(chain, policy, COSTS).parking_outage
        runs = simulate_spares(chain, policy, COSTS, years=40, runs=16, seed=1)
        self.assertAlmostEqual(runs.parking_outage.mean(), expected, delta=0.01)

    def test_balance(self):
        """As many satellites are made as fail, with the spares, and pay for launches
        and, but for those lost on the way, for transfers."""
        chain = configure(CHAIN, spare_failure_rate=0.05)
        metrics = evaluate_spares(chain, PARKING, COSTS)
        held = 40 * metrics.plane_stock + 3 * metrics.parking_stock
        self.assertAlmostEqual(
            metrics.spare_failures, 0.05 * (held + metrics.drifting_stock)
        )
        replaced = chain.failures + metrics.spare_failures
        self.assertAlmostEqual(metrics.manufacturing, 0.5 * replaced)
        self.assertAlmostEqual(metrics.launch, 47.6 * replaced / 32)
        propellant = get_parking_transfers(chain, PARKING).propellant
        self.assertAlmostEqual(
            metrics.maneuvering,
            0.001 * propellant * (chain.failures + 0.05 * 40 * metrics.plane_stock),
        )
        self.assertEqual(evaluate_spares(CHAIN, PARKING, COSTS).spare_failures, 0)

    def test_few_failures(self):
        """If spares hardly fail, the results are those of spares that do not."""
        chain = configure(CHAIN, spare_failure_rate=1e-9)
        servicing = ServicingPolicy(repairable=0.4, refuel=False)
        for policy, repairs in ((IN_PLANE, None), (IN_PLANE, servicing)):
            with self.subTest(repairs=repairs):
                few = evaluate_spares(chain, policy, COSTS, repairs).metrics()
                none = evaluate_spares(CHAIN, policy, COSTS, repairs).metrics()
                # (repaired spares are found from the same distribution)
                digits = 2 if repairs is None else 5
                for name, value in none.items():
                    self.assertAlmostEqual(few[name], value, digits, msg=name)

    def test_parking_orbits_of_few(self):
        """Spares that fail leave parking orbits without enough for an order, which may
        be that of a plane which waits for the next in line."""
        chain = configure(CHAIN, planes=5, spare_failure_rate=1.0)
        policy = SparesPolicy(3, 0, 2, 700e3, 2, 0, reserve=False)
        runs = simulate_spares(chain, policy, COSTS, years=10, runs=10, seed=0)
        means = runs.mean()
        self.assertGreater(means.parking_outage, 0.2)
        # (two left are an outage, but are held)
        self.assertGreater(means.parking_stock, 0)
        self.assertTrue((runs.parking_fill_rate < 1).all())
        self.assertTrue((runs.drifting_stock >= 0).all())


class TestSparesSpace(unittest.TestCase):
    def test_defaults(self):
        space = spares_space()
        designs = space.sample(20, seed=0)
        for design in designs:
            policy = configure(SparesPolicy(), design)
            self.assertTrue(1 <= policy.parking_orbits <= 20)
            self.assertTrue(700e3 <= policy.parking_altitude <= 1000e3)

    def test_in_plane(self):
        space = spares_space(
            parking_orbits=0, parking_altitude=None, parking_order=1, parking_reorder=0
        )
        for design in space.sample(5, seed=0):
            policy = configure(SparesPolicy(), design)
            self.assertEqual(policy.parking_orbits, 0)
            self.assertFalse(math.isnan(evaluate_spares(CHAIN, policy, COSTS).cost))


if __name__ == "__main__":
    unittest.main()
