"""
Unit tests for the cash flows of missions and the values of flexibility.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import Instrument
from tatc.tradespace import (
    CostModel,
    DeploymentSchedule,
    DesignSpace,
    Economics,
    GeometricBrownianMotion,
    LaunchCost,
    MissionPlan,
    Observations,
    ObservationStudy,
    OperationsCost,
    Paths,
    Payment,
    PoissonProcess,
    Probability,
    Quantile,
    Requirement,
    Revenue,
    SatelliteCost,
    Stage,
    Targets,
    Threshold,
    Uncertain,
    build_constellation,
    integrate,
    summarize_scenarios,
    target_curves,
    value_of_flexibility,
    walker_space,
)
from tatc.tradespace.processes import get_times

# four planes of three satellites, a year of development, ten of mission
LAYOUT = DesignSpace(layout=walker_space(inclination=60, planes=4, per_plane=3))
SCHEDULE = DeploymentSchedule(
    years=10, development_years=1, production_rate=6, launch_interval=0.25
)
COSTS = CostModel(
    SatelliteCost(development=10, first_unit=2, learning_rate=0.9),
    LaunchCost(per_launch=5),
    OperationsCost(per_satellite_year=0.1),
    discount_rate=0.1,
)
DEMAND = Paths(
    GeometricBrownianMotion.from_growth(1.0, 10.0, 10, 0.3),
    get_times(10, 1 / 12),
    300,
    7,
)
PARTNER = Paths(PoissonProcess(0.2), get_times(10, 1 / 12), 300, 3)
DECISIONS = np.arange(1, 120) / 12


def _layout():
    return LAYOUT.enumerate()[0].layout


def _capacity(periods):
    """The capacity in orbit: a share of a unit for each satellite operating."""
    return periods.operating / 3


def _annuity(rate, a, b):
    """The present value of 1 a year paid continuously from a to b (years)."""
    log = math.log(1 + rate)
    return (math.exp(-log * a) - math.exp(-log * b)) / log


class TestIncome(unittest.TestCase):
    """
    Unit tests for revenue and payments.
    """

    def setUp(self):
        self.deployment = SCHEDULE.plan(_layout())

    def test_constant_revenue(self):
        """A constant rate earns its amount a year over the mission, discounted
        nearly as a continuous annuity (by parts within each year, dated at
        their middles, as costs are)."""
        flows = Economics(income=[Revenue(2.0)]).estimate(self.deployment)
        self.assertAlmostEqual(flows.npv, 20.0)
        self.assertAlmostEqual(sum(amount for _, _, amount in flows.flows), 20.0)
        begin, end = self.deployment.begin, self.deployment.end
        economics = Economics(income=[Revenue(2.0)], discount_rate=0.1)
        flows = economics.estimate(self.deployment)
        exact = 2.0 * _annuity(0.1, begin, end)
        self.assertAlmostEqual(flows.npv, exact, delta=1e-3 * exact)
        dated = sum(
            amount * economics.discount(time) for time, _, amount in flows.flows
        )
        self.assertAlmostEqual(dated, flows.npv)

    def test_satellites_of_periods(self):
        """Rates read the names of the satellites operating in each period, as
        the phases of the mission name them."""
        names = [f"sat {k}" for k in range(12)]
        seen = []

        def rate(periods):
            seen.extend(zip(periods.start[:, 0], periods.satellites(names)))
            return [[len(s)] for s in periods.satellites(names)]

        flows = Economics(income=[Revenue(rate, step=0.5)]).estimate(self.deployment)
        phases = self.deployment.phases(names)
        expected = sum(len(p.satellites) * (p.end - p.start) for p in phases)
        self.assertAlmostEqual(flows.npv, expected)
        self.assertGreater(len(seen), len(phases))  # (split at the step)
        for start, satellites in seen:
            phase = next(p for p in phases if p.start <= start < p.end)
            self.assertEqual(satellites, phase.satellites)
        with self.assertRaises(ValueError):
            Economics(
                income=[Revenue(lambda p: len(p.satellites(names[:3])))]
            ).estimate(self.deployment)

    def test_after_and_until(self):
        """Income starts and stops at times after the first launch, and grows
        with escalation."""
        revenue = Revenue(1.0, after=2.0, until=5.0)
        flows = Economics(income=[revenue]).estimate(self.deployment)
        self.assertAlmostEqual(flows.income_present, 3.0)
        begin = self.deployment.begin
        self.assertLessEqual(self.deployment.deployed, begin + 2)
        escalated = Revenue(1.0, after=2.0, until=5.0, escalation_rate=0.05)
        flows = Economics(income=[escalated]).estimate(self.deployment)
        # the parts within each year (from the start of development), escalated
        # at their middles
        a, b = begin + 2, begin + 5
        edges = sorted({a, b, *range(math.ceil(a), math.floor(b) + 1)})
        expected = sum(
            (e - s) * 1.05 ** ((s + e) / 2) for s, e in zip(edges[:-1], edges[1:])
        )
        self.assertAlmostEqual(flows.income_present, expected)

    def test_events(self):
        """A fee stops when a partner defects, which pays a refund then, in
        every scenario."""
        defects = Threshold(PARTNER, ">=", 1)
        economics = Economics(
            income=[
                Revenue(-12.0, name="fee", until=defects),
                Payment(100.0, at=defects, name="refund"),
            ]
        )
        self.assertEqual(economics.scenario_count(self.deployment), len(PARTNER))
        rows = economics.scenarios(self.deployment)
        first = np.array(
            [
                next((t for t in PARTNER.times if PARTNER.at(t, k) >= 1), math.inf)
                for k in range(len(PARTNER))
            ]
        )
        np.testing.assert_allclose(rows["fee present"], -12.0 * np.minimum(first, 10.0))
        np.testing.assert_array_equal(
            rows["refund present"], np.where(first < 10, 100, 0)
        )
        for k in (0, 7, 42):
            flows = economics.estimate(self.deployment, scenario=k).metrics()
            self.assertAlmostEqual(flows["fee present"], rows.loc[k, "fee present"])
            self.assertAlmostEqual(flows["npv"], rows.loc[k, "npv"])

    def test_payment(self):
        """A payment is discounted from its time, and not paid after the end."""
        economics = Economics(
            income=[Payment(10.0, at=1.0), Payment(5.0, at=10.0, name="late")],
            discount_rate=0.1,
        )
        flows = economics.estimate(self.deployment)
        begin = self.deployment.begin
        self.assertAlmostEqual(flows.present["payment"], 10.0 * 1.1 ** -(begin + 1))
        self.assertEqual(flows.present["late"], 0.0)
        share = Payment(lambda history: 0.5 * len(history.launches), name="share")
        flows = Economics(income=[share]).estimate(self.deployment)
        self.assertAlmostEqual(flows.npv, 0.5 * len(self.deployment.launches))

    def test_validation(self):
        """Income has names other than those of the metrics of cash flows, and
        rates broadcast to the periods and scenarios."""
        with self.assertRaises(ValueError):
            Economics(income=[Revenue(1.0, name="npv")])
        with self.assertRaises(TypeError):
            Economics(income=[1.0])
        bad = Economics(income=[Revenue(lambda p: np.ones(3))])
        with self.assertRaises(ValueError):
            bad.estimate(self.deployment)


class TestEconomics(unittest.TestCase):
    """
    Unit tests for the net present values of staged deployments.
    """

    def setUp(self):
        stages = [
            Stage([k], DECISIONS, Threshold(DEMAND, ">", 0.8 * k)) for k in (1, 2, 3)
        ]
        self.deployment = SCHEDULE.plan(_layout(), stages=stages)
        served = Revenue(
            lambda p: 3.0 * np.minimum(p.value(DEMAND), _capacity(p)),
            name="service",
            step=DEMAND,
        )
        self.economics = Economics(COSTS, income=[served])

    def test_scenarios_match_estimates(self):
        """The cash flows of every scenario at once equal those of each."""
        rows = self.economics.scenarios(self.deployment)
        self.assertEqual(len(rows), len(DEMAND))
        histories = self.deployment.planned_scenarios()
        for k in (0, 5, 123):
            flows = self.economics.estimate(self.deployment, scenario=k)
            metrics = flows.metrics()
            for column in ("npv", "service present", "cost present", "cost"):
                self.assertAlmostEqual(metrics[column], rows.loc[k, column])
            cost = COSTS.estimate(histories[k])
            self.assertAlmostEqual(metrics["cost present"], cost.present_value)
            self.assertAlmostEqual(
                metrics["npv"], metrics["service present"] - cost.present_value
            )
            annual = flows.annual()
            self.assertAlmostEqual(annual["cost"].sum(), cost.total)
            self.assertAlmostEqual(
                annual["service"].sum(), sum(a for _, _, a in flows.flows)
            )

    def test_served_demand(self):
        """The demand served by the capacity in orbit is integrated over the
        mission, as a sum over the grid of the paths."""
        totals = integrate(
            self.deployment,
            {
                "demand": lambda p: p.value(DEMAND),
                "unserved": lambda p: np.maximum(p.value(DEMAND) - _capacity(p), 0),
            },
            step=DEMAND,
            scenarios=len(DEMAND),
        )
        histories = self.deployment.planned_scenarios()
        for k in (0, 99):
            history = histories[k]
            months = np.arange(120) / 12
            # the satellites operating at each month, from their intervals
            operating = [
                sum(
                    any(a <= history.begin + t + 1e-9 < b for a, b in spans)
                    for spans in history.operating.values()
                )
                for t in months
            ]
            demand = DEMAND.values[k, :120]
            unserved = np.maximum(demand - np.array(operating) / 3, 0)
            self.assertAlmostEqual(totals.loc[k, "demand"], demand.sum() / 12)
            self.assertAlmostEqual(totals.loc[k, "unserved"], unserved.sum() / 12)

    def test_escalation(self):
        """Escalated costs grow from the present's amounts to those paid."""
        escalated = CostModel(
            SatelliteCost(development=10), discount_rate=0.1, escalation_rate=0.03
        )
        estimate = escalated.estimate(SCHEDULE.plan(_layout()))
        # development over the first year, dated at its middle
        self.assertAlmostEqual(estimate.development, 10 * 1.03**0.5)
        self.assertAlmostEqual(estimate.present_value, 10 * (1.03 / 1.1) ** 0.5)
        with self.assertRaises(ValueError):
            CostModel(SatelliteCost(), escalation_rate=-1)

    def test_summary(self):
        """Scenarios are summarized by their means, standard errors, values at
        risk and gain, and probabilities."""
        rows = self.economics.scenarios(self.deployment)
        statistics = [
            Quantile("npv", 0.05),
            Quantile("npv", 0.95),
            Probability("npv", ">", 0),
        ]
        summary = summarize_scenarios(rows, statistics=statistics)
        self.assertAlmostEqual(summary["npv"], rows.npv.mean())
        self.assertAlmostEqual(
            summary["npv scenarios se"], rows.npv.std() / math.sqrt(len(rows))
        )
        self.assertAlmostEqual(summary["npv scenarios p5"], rows.npv.quantile(0.05))
        self.assertAlmostEqual(summary["P(npv > 0) scenarios"], (rows.npv > 0).mean())
        self.assertEqual(
            self.economics.summary(self.deployment, statistics=statistics), summary
        )


class TestFlexibility(unittest.TestCase):
    """
    Unit tests for values of flexibility and target curves.
    """

    def setUp(self):
        rng = np.random.default_rng(1)
        shared = rng.normal(100, 20, 500)
        self.records = pd.DataFrame(
            {
                "design": ["rigid"] * 500 + ["flexible"] * 500,
                "scenario": list(range(500)) * 2,
                "cost": np.concatenate([shared, 0.7 * shared + rng.normal(0, 2, 500)]),
            }
        )

    def test_paired_value(self):
        """The value of flexibility is the paired saving, as a share of the
        baseline, with a standard error of the paired differences."""
        rigid = self.records.cost[:500].to_numpy()
        flexible = self.records.cost[500:].to_numpy()
        found = value_of_flexibility(
            self.records, "cost", "rigid", pair_on="scenario"
        ).set_index("design")
        saving = rigid - flexible
        ratio = saving.mean() / rigid.mean()
        self.assertAlmostEqual(found.loc["flexible", "value of flexibility"], ratio)
        self.assertEqual(found.loc["rigid", "value of flexibility"], 0.0)
        linear = (saving - ratio * rigid) / rigid.mean()
        self.assertAlmostEqual(
            found.loc["flexible", "value of flexibility se"],
            np.std(linear, ddof=1) / math.sqrt(500),
        )
        # the paired error is far smaller than that of independent means
        self.assertLess(
            found.loc["flexible", "value of flexibility se"],
            0.2 * np.std(flexible) / math.sqrt(500) / rigid.mean(),
        )
        absolute = value_of_flexibility(
            self.records,
            "cost",
            "rigid",
            ["flexible"],
            relative=False,
            pair_on="scenario",
        )
        self.assertAlmostEqual(absolute["value of flexibility"][0], saving.mean())
        gain = value_of_flexibility(
            self.records, "cost", "rigid", ["flexible"], sense="max", pair_on="scenario"
        )
        self.assertAlmostEqual(gain["value of flexibility"][0], -ratio)
        with self.assertRaises(ValueError):
            value_of_flexibility(self.records, "cost", "none", pair_on="scenario")

    def test_target_curves(self):
        """Target curves are the cumulative distributions of each design."""
        curves = target_curves(self.records, "cost")
        rigid = curves[curves.design == "rigid"]
        np.testing.assert_array_equal(rigid.cost, np.sort(self.records.cost[:500]))
        np.testing.assert_allclose(rigid.probability, np.arange(1, 501) / 500)


START = datetime(2026, 7, 1, tzinfo=timezone.utc)
N_POINTS = 20


def _build(d):
    imager = Instrument(name="imager", field_of_regard=60)
    return build_constellation(d.layout, imager, epoch=START, altitude=650e3)


def _observed(observations):
    """The share (%) of the points observed."""
    if len(observations) == 0:
        return {"observed": 0.0}
    return {"observed": 100 * observations.target_hash.nunique() / N_POINTS}


class TestMissionPlans(unittest.TestCase):
    """
    Unit tests for the income of the missions of observation studies.
    """

    def setUp(self):
        self.space = DesignSpace(
            layout=walker_space(inclination=60, planes=2, per_plane=1),
            points_seed=Uncertain.seed(),
            demand=Uncertain.process(DEMAND.process, 3, 1 / 12, paths=50),
        )
        targets = Targets(
            generate_points_fibonacci_lattice,
            count=N_POINTS,
            rotate=True,
            seed="points_seed",
        )
        self.observations = Observations(targets, START, timedelta(hours=3))
        self.schedule = DeploymentSchedule(
            years=3, production_rate=4, launch_interval=0.5
        )

    def test_revenue_of_capability(self):
        """Revenue from the capability of the satellites operating earns the
        mean capability over the mission, recorded with the costs."""
        plan = MissionPlan(
            self.schedule,
            CostModel(SatelliteCost(development=10, first_unit=2)),
            income=[Revenue(lambda p: p.metric("observed"), name="data")],
        )
        study = ObservationStudy(
            self.space,
            _build,
            self.observations,
            _observed,
            plan=plan,
            phases=[Requirement("observed", ">=", 50)],
        )
        row = study.run(self.space.enumerate()).iloc[0]
        self.assertAlmostEqual(row["data present"], 3 * row["observed mission"])
        self.assertAlmostEqual(row["npv"], row["data present"] - row["cost present"])

    def test_scenarios_of_stages(self):
        """A mission whose stages read a process records the summary of its
        cash flows over the scenarios."""
        plan = MissionPlan(
            self.schedule,
            CostModel(SatelliteCost(development=10, first_unit=2), discount_rate=0.1),
            stages=lambda d: [
                Stage([1], DECISIONS[:30], Threshold(d.demand, ">", 1.5))
            ],
        )
        study = ObservationStudy(
            self.space, _build, self.observations, _observed, plan=plan
        )
        row = study.run(self.space.enumerate()).iloc[0]
        self.assertTrue(row.feasible)
        self.assertIn("cost present scenarios se", row.index)
        self.assertGreater(row["stages deployed"], 0)
        self.assertLess(row["stages deployed"], 1)


if __name__ == "__main__":
    unittest.main()
