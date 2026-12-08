"""
Unit tests for games between the actors of collaborative systems.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import pickle
import unittest

import numpy as np
import pandas as pd

from tatc.tradespace import (
    Across,
    Categorical,
    Criteria,
    DesignSpace,
    Fixed,
    Game,
    Infeasible,
    Integer,
    Payoffs,
    Quantile,
    Study,
    Uncertain,
    deviation_loss,
    pareto_front,
    risk_dominance,
    robustness,
    strategic_outcomes,
    summarize,
)
from tatc.tradespace.fingerprint import get_fingerprint

# Tables 7 and 8 of Stern and Grogan (2022): a hunter's payoffs, hunting hare
# with dogs (independent) or stag with a spear or a bow (collaborative)
SPEAR = Payoffs(independent=2, alone=0, defecting=4, collaborative=5)
BOW = Payoffs(independent=2, alone=1.75, defecting=4, collaborative=4.5)
# Table 9: the EO and SATCOM systems' NPVs (millions of USD)
EO = Payoffs(independent=346.75, alone=-689.11, defecting=346.75, collaborative=704.38)
SATCOM = Payoffs(
    independent=9035.61, alone=9024.36, defecting=9035.61, collaborative=9332.78
)


def _results():
    """Two designs of an EO system in three replicates of its payoffs, with
    SATCOM's payoffs (its NPV if both collaborate depends on a fee)."""
    rows = []
    for design, (alone, together, fee) in {
        "stations": ([500.0, 520.0, 540.0], [1090.0, 1100.0, 1110.0], 10.0),
        "none": ([-2100.0, -2000.0, -1900.0], [1340.0, 1350.0, 1360.0], 12.0),
    }.items():
        for r in range(3):
            rows.append(
                {
                    "design": design,
                    "replicate": r,
                    "feasible": True,
                    "NPV EO alone": alone[r],
                    "NPV EO": together[r],
                    "NPV SATCOM": 9332.78 + 35.0 * (fee - 10.0),
                }
            )
    return pd.DataFrame(rows)


FSS = Game(
    {
        "EO": Payoffs(819.0, "NPV EO alone", 819.0, "NPV EO"),
        "SATCOM": Payoffs(9035.61, 9024.36, 9035.61, "NPV SATCOM"),
    }
)


def _by_hand(eo_alone, eo_together, satcom_together):
    """Risk dominance from the payoffs (written out, eqs. 10 and 11)."""
    u_eo = (819.0 - eo_alone) / ((819.0 - eo_alone) + (eo_together - 819.0))
    u_satcom = (9035.61 - 9024.36) / ((9035.61 - 9024.36) + (satcom_together - 9035.61))
    return 0.5 * math.log(u_eo / (1 - u_eo)) + 0.5 * math.log(u_satcom / (1 - u_satcom))


class TestMeasures(unittest.TestCase):
    """
    Unit tests for deviation losses and risk dominance.
    """

    def test_stag_hunt(self):
        """The stag hunt with a spear has deviation losses of 2/3 and risk
        dominance ln 2 (0.69 published), and with a bow 1/3 and -ln 2."""
        for payoffs, u in ((SPEAR, 2 / 3), (BOW, 1 / 3)):
            loss = deviation_loss(
                payoffs.independent,
                payoffs.alone,
                payoffs.defecting,
                payoffs.collaborative,
            )
            self.assertAlmostEqual(loss, u)
            self.assertAlmostEqual(risk_dominance([loss, loss]), math.log(u / (1 - u)))
        game = Game({"one": SPEAR, "other": SPEAR})
        self.assertAlmostEqual(game.evaluate()["risk dominance"][0], math.log(2))

    def test_table_9(self):
        """The game of Table 9 has deviation losses of 0.743 and 0.036, and risk
        dominance of -1.11."""
        measures = Game({"EO": EO, "SATCOM": SATCOM}).evaluate()
        self.assertAlmostEqual(measures["deviation loss EO"][0], 0.743, places=3)
        self.assertAlmostEqual(measures["deviation loss SATCOM"][0], 0.036, places=3)
        self.assertAlmostEqual(measures["risk dominance"][0], -1.11, places=2)
        self.assertAlmostEqual(measures["gain EO"][0], 704.38 - 346.75)

    def test_threshold_probability(self):
        """With two actors, collaborating pays the same in expectation as staying
        independent if the partner collaborates with the deviation loss's
        probability."""
        p = deviation_loss(346.75, -689.11, 346.75, 704.38)
        collaborate = p * 704.38 + (1 - p) * -689.11
        independent = p * 346.75 + (1 - p) * 346.75
        self.assertAlmostEqual(collaborate, independent)

    def test_undefined(self):
        """Risk dominance is defined only for games of coordination, whose
        deviation losses are in (0, 1)."""
        losses = np.array([[0.5, 0.5, 1.2, 0.0], [0.25, -0.1, 0.5, 0.5]])
        measure = risk_dominance(losses)
        self.assertAlmostEqual(measure[0], 0.5 * math.log(1 / 3))
        self.assertTrue(np.all(np.isnan(measure[1:])))
        # a dominant strategy: collaborating pays more whatever the partner does
        self.assertLess(deviation_loss(1.0, 2.0, 0.0, 3.0), 0)

    def test_weights(self):
        """Influence weights are normalized, and weigh each actor's log odds."""
        u = [0.2, 0.6]
        expected = 0.25 * math.log(0.25) + 0.75 * math.log(1.5)
        self.assertAlmostEqual(risk_dominance(u, [1, 3]), expected)
        game = Game({"a": SPEAR, "b": BOW}, weights={"a": 1, "b": 3})
        measured = game.evaluate()["risk dominance"][0]
        self.assertAlmostEqual(measured, 0.25 * math.log(2) + 0.75 * math.log(0.5))
        for weights in ([1], [1, -1], [1, np.nan]):
            with self.assertRaises(ValueError):
                risk_dominance(u, weights)

    def test_many_actors(self):
        """Symmetric actors have the risk dominance of one, however many."""
        game = Game({name: SPEAR for name in "abcd"})
        self.assertAlmostEqual(game.evaluate()["risk dominance"][0], math.log(2))

    def test_validation(self):
        """Games need two named actors of payoffs that are numbers, metrics, or
        statistics, and weights of every actor."""
        with self.assertRaises(ValueError):
            Game({"a": SPEAR})
        with self.assertRaises(TypeError):
            Game({"a": SPEAR, "b": (2, 0, 4, 5)})
        with self.assertRaises(TypeError):
            Payoffs(True, 0, 4, 5)
        with self.assertRaises(TypeError):
            Payoffs([1], 0, 4, 5)
        with self.assertRaises(ValueError):
            Game({"a": SPEAR, "b": BOW}, weights={"a": 1})
        with self.assertRaises(ValueError):
            FSS.gain("GPS")


class TestStatistics(unittest.TestCase):
    """
    Unit tests for the measures of games as statistics of designs.
    """

    def test_summary(self):
        """Summaries compute the measures of the expected payoffs of each
        design, and the viability of each actor."""
        criteria = Criteria(
            {"NPV EO": "max", FSS.risk_dominance(): "min"},
            statistics=[FSS.deviation_loss("EO")],
            requirements=FSS.viability(),
        )
        summary = summarize(_results(), criteria).set_index("design")
        self.assertAlmostEqual(
            summary.loc["stations", "risk dominance"], _by_hand(520, 1100, 9332.78)
        )
        self.assertAlmostEqual(
            summary.loc["none", "risk dominance"], _by_hand(-2000, 1350, 9402.78)
        )
        self.assertAlmostEqual(
            summary.loc["none", "deviation loss EO"],
            (819 + 2000) / ((819 + 2000) + (1350 - 819)),
        )
        self.assertAlmostEqual(
            summary.loc["stations", "gain SATCOM"], 9332.78 - 9035.61
        )
        self.assertTrue(summary.meets_requirements.all())
        # the measures of the expected payoffs, not the expected measures
        means = np.mean(
            [
                _by_hand(a, b, 9332.78)
                for a, b in zip([500, 520, 540], [1090, 1100, 1110])
            ]
        )
        self.assertNotAlmostEqual(summary.loc["stations", "risk dominance"], means)

    def test_viability(self):
        """A collaboration is viable if every actor gains by at least a margin."""
        criteria = Criteria({"NPV EO": "max"}, requirements=FSS.viability(400.0))
        summary = summarize(_results(), criteria).set_index("design")
        # EO gains 281 with stations and 531 without, and SATCOM 297 and 367
        self.assertFalse(summary.loc["stations", "meets_requirements"])
        self.assertFalse(summary.loc["none", "meets_requirements"])
        criteria = Criteria({"NPV EO": "max"}, requirements=FSS.viability(290.0))
        summary = summarize(_results(), criteria).set_index("design")
        self.assertEqual(
            summary.meets_requirements.to_dict(), {"stations": False, "none": True}
        )

    def test_front(self):
        """The front of NPV and risk dominance keeps both designs: one pays more,
        and the other is more robust."""
        criteria = Criteria({"NPV EO": "max", FSS.risk_dominance(): "min"})
        summary = summarize(_results(), criteria)
        self.assertTrue(summary.pareto.all())
        self.assertLess(*summary.set_index("design")["risk dominance"])
        np.testing.assert_array_equal(pareto_front(summary, criteria), summary.pareto)
        # robustness alone: the design with stations
        robust = summarize(_results(), Criteria({FSS.risk_dominance(): "min"}))
        self.assertEqual(list(robust[robust.pareto].design), ["stations"])

    def test_statistic_payoffs(self):
        """Payoffs may be statistics of metrics, such as a pessimistic quantile."""
        game = Game(
            {
                "EO": Payoffs(819.0, Quantile("NPV EO alone", 0.0), 819.0, "NPV EO"),
                "SATCOM": FSS.payoffs["SATCOM"],
            }
        )
        summary = summarize(
            _results(), Criteria({game.deviation_loss("EO"): "min"})
        ).set_index("design")
        self.assertAlmostEqual(
            summary.loc["stations", "deviation loss EO"],
            (819 - 500) / ((819 - 500) + (1100 - 819)),
        )

    def test_across_scenarios(self):
        """Across scenarios, the worst risk dominance is the largest."""
        results = pd.concat(
            [_results().assign(scenario="high"), _results().assign(scenario="low")]
        )
        low = results.scenario == "low"
        results.loc[low, "NPV EO"] = results.loc[low, "NPV EO"] - 200
        criteria = Criteria({FSS.risk_dominance(): "min"}, across=Across("scenario"))
        worst = summarize(results, criteria).set_index("design")
        self.assertAlmostEqual(
            worst.loc["stations", "risk dominance"], _by_hand(520, 900, 9332.78)
        )

    def test_evaluate_matches_summary(self):
        """The measures of rows of a frame are those of designs of one
        replicate."""
        results = _results()[_results().replicate == 1]
        measures = FSS.evaluate(results).set_index(results.design)
        summary = summarize(
            results,
            Criteria({FSS.risk_dominance(): "min"}, statistics=[FSS.gain("EO")]),
        ).set_index("design")
        for column in ("risk dominance", "gain EO"):
            np.testing.assert_allclose(
                measures.loc[summary.index, column], summary[column]
            )
        game = Game({"EO": Payoffs(1, Quantile("x", 0.5), 1, 2), "b": SPEAR})
        with self.assertRaises(TypeError):
            game.evaluate(results)

    def test_identity(self):
        """The statistics of a game are named, equal those of an equal game,
        pickle, and fingerprint."""
        statistic = FSS.risk_dominance()
        self.assertEqual(statistic.name, "risk dominance")
        self.assertEqual(FSS.deviation_loss("EO").name, "deviation loss EO")
        self.assertEqual(statistic, Game(dict(FSS.payoffs)).risk_dominance())
        self.assertEqual(
            hash(statistic), hash(Game(dict(FSS.payoffs)).risk_dominance())
        )
        self.assertNotEqual(statistic, FSS.deviation_loss("EO"))
        self.assertEqual(pickle.loads(pickle.dumps(statistic)), statistic)
        self.assertEqual(
            set(FSS.risk_dominance().columns), {"NPV EO alone", "NPV EO", "NPV SATCOM"}
        )
        self.assertEqual(
            get_fingerprint(statistic),
            get_fingerprint(pickle.loads(pickle.dumps(statistic))),
        )
        self.assertNotEqual(
            get_fingerprint(statistic), get_fingerprint(FSS.deviation_loss("EO"))
        )


# a system of 1 or 2 satellites, independent or collaborative, whose partner
# collaborates or not (the scenarios), with a value of the replicate
SPACE = DesignSpace(
    satellites=Integer(1, 2),
    strategy=Categorical(["independent", "collaborative"]),
    partner=Fixed("collaborative"),
    noise=Uncertain(lambda rng: rng.normal()),
)
SCENARIOS = {
    "partner collaborates": {"partner": "collaborative"},
    "partner defects": {"partner": "independent"},
}
LABELS = {
    "scenario": {
        "partner collaborates": "collaborative",
        "partner defects": "independent",
    }
}


def _npv(satellites, strategy, partner, noise):
    """The NPV of a design in a strategic outcome: collaborating costs 4 and
    earns 9 with a collaborating partner."""
    together = strategy == "collaborative" and partner == "collaborative"
    return 10 * satellites - 4 * (strategy == "collaborative") + 9 * together + noise


def _evaluate(_, design):
    if design.satellites == 2 and design.strategy == "independent":
        if design.partner == "independent":
            raise Infeasible("two satellites need a partner")
    return {
        "npv": _npv(design.satellites, design.strategy, design.partner, design.noise),
        "satellites built": float(design.satellites),
    }


def _study_results():
    return Study(
        SPACE, lambda d: None, _evaluate, replicates=3, scenarios=SCENARIOS
    ).run()


class TestStrategicOutcomes(unittest.TestCase):
    """
    Unit tests for the payoffs of strategic outcomes from studies.
    """

    def test_outcomes(self):
        """Each technical design and replicate has its payoff in each outcome,
        from the designs of both strategies in both scenarios."""
        results = _study_results()
        outcomes = strategic_outcomes(results, "npv", labels=LABELS)
        self.assertEqual(len(outcomes), 2 * 3)
        noise = results.groupby("replicate").noise.first()
        for _, row in outcomes.iterrows():
            n, e = row.satellites, noise[row.replicate]
            for outcome, own, partner in [
                ("independent", "independent", "independent"),
                ("alone", "collaborative", "independent"),
                ("defecting", "independent", "collaborative"),
                ("collaborative", "collaborative", "collaborative"),
            ]:
                if n == 2 and outcome == "independent":
                    self.assertTrue(np.isnan(row["npv independent"]))
                    self.assertFalse(row["feasible independent"])
                    continue
                self.assertAlmostEqual(row[f"npv {outcome}"], _npv(n, own, partner, e))
                self.assertTrue(row[f"feasible {outcome}"])
        self.assertTrue(outcomes.feasible.all())
        # the key of the collaborative design
        collaborative = results[results.strategy == "collaborative"]
        self.assertEqual(set(outcomes.design), set(collaborative.design))

    def test_game_of_outcomes(self):
        """A game of the outcomes has the measures of the expected payoffs, and
        the same results measure robustness across the scenarios."""
        results = _study_results()
        outcomes = strategic_outcomes(results, "npv", labels=LABELS)
        partner = Payoffs(independent=0, alone=-2, defecting=0, collaborative=6)
        game = Game({"system": Payoffs.of("npv"), "partner": partner})
        summary = summarize(outcomes, Criteria({game.risk_dominance(): "min"}))
        one = summary.set_index("satellites").loc[1]
        # deviation losses: (4) / (4 + 5) for the system, 2 / (2 + 6) its partner's
        expected = 0.5 * math.log((4 / 9) / (5 / 9)) + 0.5 * math.log(0.25 / 0.75)
        self.assertAlmostEqual(one["risk dominance"], expected)
        self.assertTrue(
            np.isnan(summary.set_index("satellites").loc[2, "risk dominance"])
        )
        regret = robustness(results, {"npv": "max"})
        self.assertIn("partner defects regret", regret.columns)

    def test_partner_column(self):
        """The partners' strategy may be a value of the designs, with scenarios
        of other conditions."""
        space = SPACE.extend(
            partner=Categorical(["independent", "collaborative"]), noise=Fixed(0.0)
        )
        results = Study(
            space,
            lambda d: None,
            _evaluate,
            scenarios={"low": {"noise": -1.0}, "high": {"noise": 1.0}},
        ).run()
        outcomes = strategic_outcomes(results, "npv", partners="partner")
        self.assertEqual(len(outcomes), 2 * 2)
        low = outcomes[(outcomes.scenario == "low") & (outcomes.satellites == 1)]
        self.assertAlmostEqual(low["npv collaborative"].iloc[0], 10 - 4 + 9 - 1)

    def test_pairing(self):
        """Designs of the strategies pair by their values, not by metrics that
        differ between them, which design columns leave out."""
        results = _study_results()
        results["built"] = np.where(results.strategy == "collaborative", 1.0, 0.0)
        with self.assertRaises(ValueError):
            strategic_outcomes(results, "npv", labels=LABELS)
        outcomes = strategic_outcomes(
            results, "npv", labels=LABELS, design_columns=["satellites"]
        )
        self.assertEqual(len(outcomes), 6)
        with self.assertRaises(ValueError):
            strategic_outcomes(results, "npv")  # the scenarios are not labeled
        with self.assertRaises(ValueError):
            strategic_outcomes(results, "missing", labels=LABELS)
        doubled = pd.concat([results, results])
        with self.assertRaises(ValueError):
            strategic_outcomes(doubled, "npv", labels=LABELS)


if __name__ == "__main__":
    unittest.main()
