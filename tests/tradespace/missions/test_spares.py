import math
import unittest

import numpy as np
from scipy import stats

from tatc.tradespace import (
    Infeasible,
    LaunchCost,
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
from tatc.tradespace.missions.spares import _get_shortage, _get_warmup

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
                _get_shortage(reorder, mean), expected, atol=1e-9, err_msg=reorder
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
        self.assertAlmostEqual(_get_warmup(CHAIN, IN_PLANE, 15), 2 * lead)
        transfers = get_parking_transfers(CHAIN, PARKING)
        self.assertAlmostEqual(
            _get_warmup(CHAIN, PARKING, 15),
            2 * (lead + transfers.cycle + transfers.flight),
        )
        self.assertEqual(_get_warmup(CHAIN, PARKING, 0.5), 0.5)
        # the default warm-up is that of a simulation given it
        default = simulate_spares(CHAIN, PARKING, COSTS, years=2, runs=2, seed=3)
        given = simulate_spares(
            CHAIN,
            PARKING,
            COSTS,
            years=2,
            warmup_years=_get_warmup(CHAIN, PARKING, 2),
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
