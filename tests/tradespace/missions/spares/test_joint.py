import itertools
import math
import unittest

import numpy as np

from tatc.tradespace import (
    Infeasible,
    JointSparesPolicy,
    JointSupplyChain,
    LaunchCost,
    SparesCost,
    SparesPolicy,
    SupplyChain,
    configure,
    evaluate_joint_spares,
    evaluate_spares,
    simulate_joint_spares,
)
from tatc.tradespace.missions.spares.joint import (
    _count_orders,
    _get_orders,
    _JointSimulation,
)

# the case study of Kim et al. (2025): three constellations, whose satellites take 1, 2,
# and 2 of the 250 slots of a launch of 200 M$
CHAINS = [
    SupplyChain(
        planes=planes,
        satellites_per_plane=satellites,
        altitude=altitude,
        inclination=60,
        failure_rate=rate,
        procurement_years=12 / 52,
        launch_wait_years=8 / 52,
        launch_capacity=40,
        dry_mass=mass,
        specific_impulse=1200,
    )
    for planes, satellites, altitude, rate, mass in [
        (24, 20, 1100e3, 0.1, 200),
        (26, 22, 1300e3, 0.11, 280),
        (20, 24, 1200e3, 0.12, 350),
    ]
]
SUPPLY = JointSupplyChain(
    CHAINS,
    procurement_years=32 / 52,
    launch_wait_years=20 / 52,
    launch_capacity=250,
    sizes=[1, 2, 2],
)
POLICY = JointSparesPolicy(
    orders=[5, 5, 10],
    reorders=[3, 3, 3],
    parking_levels=[30, 32, 16],
    launch_slots=244,
    parking_altitude=500e3,
    flight_years=[0.1001, 0.1302, 0.1149],
)
COSTS = [
    SparesCost(satellite=cost, holding=0.5, maneuvering=0.01) for cost in (0.5, 1, 1)
]
LAUNCH = LaunchCost(per_launch=200)


def count_orders(slots, shares, trigger, capacity, orders=200_000, seed=0):
    """Counts the launches of random orders of planes, and what each constellation lacks
    between them, by the rule of the policy."""
    rng = np.random.default_rng(seed)
    lacking = np.zeros(len(slots), dtype=int)
    loads, means = [], np.zeros(len(slots))
    for index in rng.choice(len(slots), size=orders, p=shares):
        lacking[index] += 1
        if lacking @ slots >= trigger:
            kept = np.zeros_like(lacking)
            if lacking @ slots > capacity:
                kept[index] = 1
            loads.append((lacking - kept) @ slots)
            lacking = kept
        means += lacking
    return loads, means / orders


class TestJointSupplyChain(unittest.TestCase):
    def test_invalid(self):
        for kwargs in [
            {"chains": []},
            {"sizes": [1, 2]},
            {"sizes": [1, 2, 0]},
            {"sizes": [1, 2, 1.5]},
            {"launch_capacity": 0},
            {"launch_capacity": 2.5},
            {"procurement_years": -1},
            {"launch_wait_years": -1},
            {"chains": [*CHAINS[:2], configure(CHAINS[2], inclination=61)]},
        ]:
            with self.subTest(kwargs), self.assertRaises(ValueError):
                configure(SUPPLY, **kwargs)

    def test_default_sizes(self):
        self.assertEqual(configure(SUPPLY, sizes=None).sizes, (1, 1, 1))

    def test_get_chain(self):
        chain = SUPPLY.get_chain(1)
        self.assertEqual(chain.altitude, 1300e3)
        self.assertEqual(chain.procurement_years, 32 / 52)
        self.assertEqual(chain.launch_wait_years, 20 / 52)


class TestJointSparesPolicy(unittest.TestCase):
    def test_invalid(self):
        for kwargs in [
            {"orders": [5, 5]},
            {"orders": [5, 5, 0]},
            {"orders": [5, 5, 2.5]},
            {"reorders": [3]},
            {"parking_levels": [30, 32]},
            {"parking_levels": [30, 32, 0]},
            {"launch_slots": 0},
            {"launch_slots": 1.5},
            {"parking_orbits": 0},
            {"parking_altitude": -1},
            {"flight_years": [0.1]},
            {"flight_years": [0.1, 0.1, -1]},
        ]:
            with self.subTest(kwargs), self.assertRaises(ValueError):
                configure(POLICY, **kwargs)

    def test_get_policies(self):
        policies = POLICY.get_policies()
        self.assertEqual([p.order for p in policies], [5, 5, 10])
        self.assertEqual([p.reorder for p in policies], [3, 3, 3])
        self.assertEqual([p.flight_years for p in policies], [*POLICY.flight_years])
        self.assertEqual({p.parking_altitude for p in policies}, {500e3})

    def test_does_not_suit_constellations(self):
        for evaluate in evaluate_joint_spares, simulate_joint_spares:
            for supply, policy, costs, error in [
                (configure(SUPPLY, chains=CHAINS[:2], sizes=None), POLICY, COSTS, 0),
                (SUPPLY, POLICY, COSTS[:2], 0),
                (SUPPLY, configure(POLICY, reorders=[3, -22, 3]), COSTS, 0),
                (SUPPLY, configure(POLICY, launch_slots=251), COSTS, 1),
                (SUPPLY, configure(POLICY, launch_slots=20), COSTS, 1),
                (SUPPLY, configure(POLICY, parking_levels=[4, 10, 6]), COSTS, 1),
                (SUPPLY, configure(POLICY, parking_altitude=1200e3), COSTS, 1),
            ]:
                with self.subTest(evaluate.__name__, policy=policy):
                    with self.assertRaises(Infeasible if error else ValueError):
                        evaluate(supply, policy, costs, LAUNCH)


class TestGetOrders(unittest.TestCase):
    def test_simple(self):
        # one constellation, of launches of 3 orders, which lacks 0, 1, or 2
        orders = _get_orders([2], np.array([4.0]), 5, 6)
        self.assertAlmostEqual(orders.launches, 1 / 3)
        np.testing.assert_allclose(orders.lacking[0], [1 / 3] * 3)

    def test_last_order_waits(self):
        # a launch of 2 orders, as the third does not fit
        orders = _get_orders([2], np.array([4.0]), 5, 5)
        self.assertAlmostEqual(orders.launches, 1 / 2)
        np.testing.assert_allclose(orders.lacking[0], [0, 1 / 2, 1 / 2], atol=1e-12)

    def test_random_orders(self):
        for slots, shares, trigger, capacity in [
            ((5, 10, 20), (0.34, 0.45, 0.21), 244, 250),
            ((3, 7), (0.7, 0.3), 20, 22),
            ((4, 1, 9, 2), (0.1, 0.2, 0.3, 0.4), 30, 30),
        ]:
            with self.subTest(slots):
                loads, lacking = count_orders(
                    np.array(slots), shares, trigger, capacity
                )
                orders = _get_orders(slots, 7 * np.array(shares), trigger, capacity)
                self.assertAlmostEqual(
                    orders.launches, len(loads) / 200_000, delta=0.02 * orders.launches
                )
                for probabilities, mean in zip(orders.lacking, lacking):
                    self.assertAlmostEqual(probabilities.sum(), 1)
                    self.assertAlmostEqual(
                        probabilities @ np.arange(len(probabilities)),
                        mean,
                        delta=0.02 * mean,
                    )


class TestCountOrders(unittest.TestCase):
    def test_random_failures(self):
        rng = np.random.default_rng(0)
        for order, parking_orbits, times in [(3, 1, [1.5]), (4, 2, [0.5, 2.0])]:
            chain = configure(CHAINS[0], planes=5, failure_rate=0.15)  # 3 a year
            weights = np.full(len(times), 1 / len(times))
            found = _count_orders(
                chain, order, parking_orbits, np.array(times), weights
            )
            # the failures of each plane before the time, and since its last order then
            size = (100_000, 5)
            failures = rng.poisson(3.0 * rng.choice(times, (size[0], 1)), size)
            since = rng.integers(0, order, size)
            for probabilities, last in zip(found, (since[:, 0], 0)):
                since[:, 0] = last
                sent = rng.binomial((failures + since) // order, 1 / parking_orbits)
                counted = np.bincount(sent.sum(axis=1), minlength=len(probabilities))
                np.testing.assert_allclose(
                    probabilities[: len(counted)],
                    counted[: len(probabilities)] / size[0],
                    atol=0.006,
                )
                self.assertAlmostEqual(probabilities.sum(), 1)

    def test_orders_of_one(self):
        # random ones
        counts, before = _count_orders(
            CHAINS[0], 1, 2, np.array([0.25]), np.array([1.0])
        )
        mean = 48 * 0.25 / 2
        expected = [
            math.exp(-mean) * mean**k / math.factorial(k) for k in range(len(counts))
        ]
        np.testing.assert_allclose(counts, expected, atol=1e-9)
        np.testing.assert_allclose(before, expected, atol=1e-9)


class TestEvaluateJointSpares(unittest.TestCase):
    def test_parking_levels_of_a_launch(self):
        """Parking orbits hold what a launch takes, or else run out of spares before
        they order one."""
        for levels, violation in ([4, 10, 6], 4), ([4, 10, 5], 24), ([8, 10, 6], 0):
            policy = configure(POLICY, parking_levels=levels)
            with self.subTest(levels):
                if not violation:
                    evaluate_joint_spares(SUPPLY, policy, COSTS, LAUNCH)
                    continue
                with self.assertRaisesRegex(Infeasible, "run out") as caught:
                    evaluate_joint_spares(SUPPLY, policy, COSTS, LAUNCH)
                self.assertEqual(caught.exception.violation, violation)

    def test_case_study(self):
        metrics = evaluate_joint_spares(SUPPLY, POLICY, COSTS, LAUNCH)
        # the study's fill rates of the planes, and costs of satellites and transfers
        for constellation, fill in zip(metrics.constellations, [0.984, 0.982, 0.982]):
            self.assertAlmostEqual(constellation.plane_fill_rate, fill, delta=0.001)
        values = metrics.metrics()
        other = values["manufacturing"] + values["maneuvering"]
        self.assertAlmostEqual(other, 718.2 - 258.5 - 96.1 - 96.4 - 107.5, delta=0.2)
        # no launch of its rule has less than 235 slots, or more than 250, although its
        # cost of launches (258.5 M$) is that of 224
        slots = sum(c.failures * n for c, n in zip(CHAINS, SUPPLY.sizes))
        self.assertAlmostEqual(metrics.launch_fill * 250 * metrics.launches, slots)
        self.assertGreater(metrics.launch_fill, 235 / 250)
        self.assertLess(metrics.launch_fill, 1)
        self.assertAlmostEqual(values["launch"], 200 * metrics.launches)

    def test_one_constellation(self):
        # launches of 30 orders, once 20 are left: the same policy
        chain = configure(SUPPLY.get_chain(0), launch_capacity=250)
        flight = 0.1
        alone = evaluate_spares(
            chain,
            SparesPolicy(
                order=5,
                reorder=3,
                parking_orbits=2,
                parking_altitude=500e3,
                parking_order=30,
                parking_reorder=20,
                flight_years=flight,
            ),
            configure(COSTS[0], launches=[LAUNCH]),
        )
        joint = evaluate_joint_spares(
            configure(SUPPLY, chains=CHAINS[:1], sizes=None),
            JointSparesPolicy(
                orders=[5],
                reorders=[3],
                parking_levels=[50],
                launch_slots=150,
                parking_altitude=500e3,
                parking_orbits=2,
                flight_years=[flight],
            ),
            COSTS[:1],
            LAUNCH,
        )
        self.assertAlmostEqual(joint.launches, chain.failures / 150)
        self.assertAlmostEqual(joint.launch_fill, 150 / 250)
        # (the joint model counts the orders of each plane, for a lower outage)
        self.assertLess(joint.metrics()["parking_outage_0"], 1e-4)
        for name, value in alone.metrics().items():
            if name == "parking_outage":
                continue
            with self.subTest(name):
                self.assertAlmostEqual(
                    joint.metrics()[f"{name}_0"], value, delta=2e-3 * abs(value) + 1e-9
                )

    def test_alike_constellations_share_equally(self):
        supply = configure(SUPPLY, chains=[CHAINS[0]] * 2, sizes=[2, 2])
        policy = configure(
            POLICY,
            orders=[5, 5],
            reorders=[3, 3],
            parking_levels=[30, 30],
            flight_years=None,
        )
        first, second = evaluate_joint_spares(
            supply, policy, [COSTS[0]] * 2, LAUNCH
        ).constellations
        self.assertEqual(first, second)

    def test_order_of_constellations(self):
        metrics = evaluate_joint_spares(SUPPLY, POLICY, COSTS, LAUNCH)
        for order in itertools.permutations(range(3)):

            def pick(values):
                return [values[index] for index in order]

            other = evaluate_joint_spares(
                configure(SUPPLY, chains=pick(CHAINS), sizes=pick(SUPPLY.sizes)),
                configure(
                    POLICY,
                    orders=pick(POLICY.orders),
                    parking_levels=pick(POLICY.parking_levels),
                    flight_years=pick(POLICY.flight_years),
                ),
                pick(COSTS),
                LAUNCH,
            )
            self.assertAlmostEqual(other.cost, metrics.cost)
            self.assertAlmostEqual(other.launches, metrics.launches)
            self.assertAlmostEqual(
                other.constellations[0].cost, metrics.constellations[order[0]].cost
            )

    def test_launch_costs(self):
        metrics = evaluate_joint_spares(SUPPLY, POLICY, COSTS, LAUNCH)
        each = evaluate_joint_spares(
            SUPPLY, POLICY, COSTS, LaunchCost(per_satellite=3, per_kg=0.01)
        )
        for chain, shared, own, size in zip(
            CHAINS, metrics.constellations, each.constellations, SUPPLY.sizes
        ):
            slots = metrics.launch_fill * 250 * metrics.launches
            self.assertAlmostEqual(
                shared.launch, 200 * metrics.launches * size * chain.failures / slots
            )
            mass = own.launch / chain.failures - 3
            self.assertGreater(mass, 0.01 * chain.dry_mass)  # (with its propellant)
            self.assertLess(mass, 0.011 * chain.dry_mass)

    def test_own_launches_are_not_used(self):
        metrics = evaluate_joint_spares(SUPPLY, POLICY, COSTS, LAUNCH)
        costs = [configure(c, launches=[LaunchCost(per_launch=1e6)]) for c in COSTS]
        chains = [configure(c, procurement_years=9, launch_capacity=1) for c in CHAINS]
        self.assertEqual(
            evaluate_joint_spares(
                configure(SUPPLY, chains=chains), POLICY, costs, LAUNCH
            ),
            metrics,
        )

    def test_metrics(self):
        metrics = evaluate_joint_spares(SUPPLY, POLICY, COSTS, LAUNCH)
        values = metrics.metrics()
        self.assertAlmostEqual(values["cost"], metrics.cost)
        self.assertAlmostEqual(
            values["cost"],
            sum(values[k] for k in ("manufacturing", "holding", "launch"))
            + values["maneuvering"],
        )
        self.assertEqual(values["cost_2"], metrics.constellations[2].cost)
        self.assertEqual(
            values["parking_fill_rate"],
            min(values[f"parking_fill_rate_{index}"] for index in range(3)),
        )

    def test_spares_that_fail(self):
        chains = [*CHAINS[:2], configure(CHAINS[2], spare_failure_rate=0.01)]
        with self.assertRaisesRegex(ValueError, "simulate_joint_spares"):
            evaluate_joint_spares(
                configure(SUPPLY, chains=chains), POLICY, COSTS, LAUNCH
            )


class TestSimulateJointSpares(unittest.TestCase):
    def test_case_study(self):
        policy = configure(POLICY, parking_orbits=2, parking_levels=[22, 24, 12])
        metrics = evaluate_joint_spares(SUPPLY, policy, COSTS, LAUNCH).metrics()
        runs = simulate_joint_spares(
            SUPPLY, policy, COSTS, LAUNCH, years=30, runs=12, seed=1
        )
        self.assertEqual(len(runs), 12)
        self.assertEqual(set(runs), set(metrics))
        for name, tolerance in [
            ("cost", 0.02),
            ("launches", 0.02),
            ("launch_fill", 0.01),
            ("holding", 0.03),
            ("maneuvering", 0.02),
            *((f"plane_stock_{k}", 0.02) for k in range(3)),
            *((f"parking_stock_{k}", 0.05) for k in range(3)),
            *((f"drifting_stock_{k}", 0.04) for k in range(3)),
            *((f"launch_{k}", 0.04) for k in range(3)),
        ]:
            with self.subTest(name):
                self.assertAlmostEqual(
                    runs[name].mean(), metrics[name], delta=tolerance * metrics[name]
                )

    def test_large_launches(self):
        # a launch of 124 orders, each 5 years, of a parking orbit that often runs out
        # (the study's formula of the fill rate has 98%)
        supply = configure(SUPPLY, chains=CHAINS[:1], sizes=None)
        policy = JointSparesPolicy([2], [4], [125], 248, 550e3)
        metrics = evaluate_joint_spares(supply, policy, COSTS[:1], LAUNCH).metrics()
        runs = simulate_joint_spares(
            supply, policy, COSTS[:1], LAUNCH, years=60, runs=25, seed=4
        )
        self.assertLess(metrics["parking_fill_rate"], 0.85)
        for name in "parking_fill_rate", "parking_outage_0":
            self.assertAlmostEqual(runs[name].mean(), metrics[name], delta=0.03)

    def test_launches(self):
        loads = []

        class Simulation(_JointSimulation):
            def fly(self, parking, orders):
                loads.append(np.dot(orders, self.slots))
                lacking = [
                    level - member.get_position(parking) - count
                    for level, member, count in zip(
                        self.policy.parking_levels, self.members, orders
                    )
                ]
                # all that it lacks, but for the last order
                assert sum(lacking) == (np.dot(lacking, self.slots) > 0)
                super().fly(parking, orders)

        rng = np.random.default_rng(2)
        Simulation(SUPPLY, POLICY, COSTS, LAUNCH, rng, 1.0).run(30.0)
        self.assertGreater(len(loads), 20)
        self.assertGreaterEqual(min(loads), 235)  # (240 and an order of 20)
        self.assertLessEqual(max(loads), 250)

    def test_accounts_for_all_spares(self):
        for aging in 0.0, 0.1:
            chains = [configure(c, spare_failure_rate=aging) for c in CHAINS]
            rng = np.random.default_rng(3)
            simulation = _JointSimulation(
                configure(SUPPLY, chains=chains), POLICY, COSTS, LAUNCH, rng, 0.0
            )
            before = [
                int(m.on_hand.sum() - m.waiting.sum() + m.parked.sum())
                for m in simulation.members
            ]
            simulation.run(20.0)
            for start, member in zip(before, simulation.members):
                coming = int(member.parking_ordered.sum()) * member.policy.order
                self.assertEqual(
                    start + member.launched - member.failures - member.spare_failures,
                    member.on_hand.sum()
                    - member.waiting.sum()
                    + member.parked.sum()
                    + member.drifting
                    + coming,
                )

    def test_spares_that_fail(self):
        chains = [configure(c, spare_failure_rate=0.05) for c in CHAINS]
        runs, aging = (
            simulate_joint_spares(
                configure(SUPPLY, chains=each), POLICY, COSTS, LAUNCH, years=20, runs=6
            ).mean()
            for each in (CHAINS, chains)
        )
        self.assertEqual(runs["spare_failures_0"], 0)
        for k in range(3):
            stocks = (
                aging[f"plane_stock_{k}"] * CHAINS[k].planes
                + aging[f"parking_stock_{k}"]
                + aging[f"drifting_stock_{k}"]
            )
            expected = 0.05 * stocks
            self.assertAlmostEqual(
                aging[f"spare_failures_{k}"], expected, delta=0.15 * expected
            )
        self.assertGreater(aging["launches"], runs["launches"])

    def test_seed(self):
        runs = [
            simulate_joint_spares(
                SUPPLY, POLICY, COSTS, LAUNCH, years=3, runs=2, seed=seed
            )
            for seed in (5, np.random.default_rng(5), 6)
        ]
        self.assertTrue(runs[0].equals(runs[1]))
        self.assertFalse(runs[0].equals(runs[2]))

    def test_lowest_of_known(self):
        """The lowest fill rates leave out constellations without failures, in whatever
        order they are given."""
        small = configure(
            CHAINS[0], planes=1, satellites_per_plane=1, failure_rate=1e-6
        )
        for place in 0, 1:
            chains = [CHAINS[0]]
            chains.insert(place, small)
            runs = simulate_joint_spares(
                configure(SUPPLY, chains=chains, sizes=None),
                JointSparesPolicy([5, 5], [3, 3], [50, 50], 244, 500e3),
                COSTS[:2],
                LAUNCH,
                years=5,
                runs=2,
            )
            for name in "plane_fill_rate", "parking_fill_rate":
                with self.subTest(name, place=place):
                    self.assertTrue(runs[f"{name}_{place}"].isna().all())
                    known = runs[f"{name}_{1 - place}"]
                    self.assertTrue(known.notna().all())
                    self.assertEqual(list(runs[name]), list(known))

    def test_no_launch(self):
        metrics = simulate_joint_spares(
            SUPPLY, POLICY, COSTS, LAUNCH, years=1e-6, warmup_years=0, runs=1
        )
        self.assertEqual(metrics.launches[0], 0)
        self.assertEqual(metrics.launch[0], 0)
        self.assertTrue(math.isnan(metrics.launch_fill[0]))
        self.assertTrue(math.isnan(metrics.plane_fill_rate[0]))

    def test_invalid(self):
        for kwargs in {"years": 0}, {"runs": 0}, {"warmup_years": -1}:
            with self.subTest(kwargs), self.assertRaises(ValueError):
                simulate_joint_spares(SUPPLY, POLICY, COSTS, LAUNCH, **kwargs)
