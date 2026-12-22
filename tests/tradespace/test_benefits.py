"""
Unit tests for the benefits of observing systems to applications.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np
import pandas as pd

from tatc.tradespace import (
    Application,
    PiecewiseUtility,
    PowerLawTransfer,
    UsefulRange,
    compare_cost_effectiveness,
    efficient_frontier,
    evaluate_portfolios,
    pareto_front,
)


def _application(**options) -> Application:
    """An application of two variables: temperature (coverage, resolution,
    and latency) and humidity (coverage and resolution)."""
    return Application(
        {
            "T": {"D": (0, 1), "dx": (50, 10, 2), "T_L": (12, 0)},
            "RH": {"D": (0, 1), "dx": (50, 2)},
        },
        {"T": {"D": 2, "dx": 1, "T_L": 1}, "RH": {"D": 2, "dx": 2}},
        **options,
    )


class TestUsefulRange(unittest.TestCase):
    """
    Unit tests for the scores of useful ranges.
    """

    def test_scores(self):
        """Scores are linear between the least and most useful values, and
        clipped beyond them, for attributes better larger or smaller."""
        np.testing.assert_allclose(
            UsefulRange(0.25, 4)([0, 0.25, 2.125, 4, 10, np.nan]),
            [0, 0, 0.5, 1, 1, np.nan],
        )
        # (smaller is better, as of resolution and latency; the middle value
        # is not used)
        np.testing.assert_allclose(
            UsefulRange(50, 2, 10)([60, 50, 26, 2, 1]), [0, 0, 0.5, 1, 1]
        )

    def test_invalid(self):
        """Ranges need distinct ends and a middle between them."""
        with self.assertRaises(ValueError):
            UsefulRange(1, 1)
        with self.assertRaises(ValueError):
            UsefulRange(50, 2, 60)


class TestApplication(unittest.TestCase):
    """
    Unit tests for the requirements of applications.
    """

    def test_benefit(self):
        """
        The benefit is the sum of the scores weighted by the priorities
        rescaled to sum to 1, with requirements not performed scoring 0 and
        performance not required ignored.
        """
        application = _application()
        performance = {
            "T": {"D": 1, "dx": 26, "T_L": 3, "N_v": 8},
            "RH": {"D": 0.5},
            "SST": {"D": 1, "dx": 10},
        }
        scores = application.scores(performance)
        self.assertEqual(list(scores.index), ["T", "RH"])
        np.testing.assert_allclose(
            scores.loc["T", ["D", "dx", "T_L"]].to_numpy(dtype=float), [1, 0.5, 0.75]
        )
        # humidity's resolution is not performed, and its latency not required
        np.testing.assert_allclose(scores.loc["RH", ["D", "dx"]], [0.5, 0])
        self.assertTrue(np.isnan(scores.at["RH", "T_L"]))
        weights = application.weights
        self.assertAlmostEqual(np.nansum(weights.to_numpy()), 1)
        expected = (2 * 1 + 1 * 0.5 + 1 * 0.75 + 2 * 0.5 + 2 * 0) / 8
        self.assertAlmostEqual(application.benefit(performance), expected)
        np.testing.assert_allclose(
            application.variable_benefits(performance),
            [(2 + 0.5 + 0.75) / 8, 1 / 8],
        )
        # data frames serve as well as mappings
        frame = pd.DataFrame(performance).T
        self.assertAlmostEqual(application.benefit(frame), expected)
        # nothing performed is no benefit
        self.assertEqual(application.benefit({}), 0)

    def test_fundamental(self):
        """A variable not covered at all is of no use however well observed."""
        performance = {"T": {"D": 0, "dx": 2, "T_L": 0}, "RH": {"D": 1, "dx": 2}}
        self.assertAlmostEqual(_application().benefit(performance), (2 + 4) / 8)
        gated = _application(fundamental=["D"])
        np.testing.assert_allclose(
            gated.scores(performance).loc["T", ["D", "dx", "T_L"]], [0, 0, 0]
        )
        self.assertAlmostEqual(gated.benefit(performance), 4 / 8)

    def test_functions(self):
        """Requirements may be scored by any function of performance."""
        application = Application(
            {"T": {"dx": PiecewiseUtility([(50, 0), (10, 0.8), (2, 1)])}},
            {"T": {"dx": 1}},
        )
        self.assertAlmostEqual(application.benefit({"T": {"dx": 30}}), 0.4)
        # ranges as arrays, and scores of one value in an array
        arrays = Application(
            {"T": {"dx": np.array([50, 2]), "D": lambda x: np.array([x])}},
            {"T": {"dx": 1, "D": 1}},
        )
        self.assertAlmostEqual(arrays.benefit({"T": {"dx": 26, "D": 0.5}}), 0.5)
        with self.assertRaises(ValueError):
            Application(
                {"T": {"dx": lambda x: np.array([x, x])}}, {"T": {"dx": 1}}
            ).scores({"T": {"dx": 1}})
        # scores must be from 0 to 1
        identity = Application({"T": {"dx": lambda x: x}}, {"T": {"dx": 1}})
        self.assertEqual(identity.benefit({"T": {"dx": 1}}), 1)
        for value in (1.5, -0.1):
            with self.assertRaisesRegex(ValueError, "'T' 'dx' must be from 0 to 1"):
                identity.scores({"T": {"dx": value}})

    def test_best_by_variable(self):
        """Each variable is supplied by the system that gives the most benefit
        from it."""
        application = _application()
        best = application.best_by_variable(
            {
                "sounder": {"T": {"D": 1, "dx": 50, "T_L": 0}},
                "imager": {"T": {"D": 1, "dx": 2, "T_L": 6}, "RH": {"D": 1, "dx": 2}},
            }
        )
        self.assertEqual(list(best["system"]), ["imager", "imager"])
        np.testing.assert_allclose(best["benefit"], [3.5 / 8, 4 / 8])
        # (a system of no benefit from a variable supplies none of it)
        alone = application.best_by_variable({"sounder": {"T": {"D": 1}}})
        self.assertIsNone(alone.at["RH", "system"])

    def test_invalid(self):
        """Requirements need priorities, and only they, not negative or all
        0, and fundamental attributes must be required."""
        for ranges, priorities in (
            ({"T": {"dx": (50, 2)}}, {"T": {"dx": 1, "D": 1}}),
            ({"T": {"dx": (50, 2)}}, {"T": {"dx": 1}, "RH": {"dx": 1}}),
            ({"T": {"dx": (50, 2), "D": (0, 1)}}, {"T": {"dx": 1}}),
        ):
            with self.assertRaisesRegex(ValueError, "needs a priority"):
                Application(ranges, priorities)
        with self.assertRaises(ValueError):
            Application({"T": {"dx": (50, 2)}}, {"T": {"dx": -1}})
        with self.assertRaises(ValueError):
            Application({"T": {"dx": (50, 2)}}, {"T": {"dx": 0}})
        with self.assertRaises(ValueError):
            Application({"T": {"dx": (50,)}}, {"T": {"dx": 1}})
        with self.assertRaises(ValueError):
            _application(fundamental=["N_v"])

    def test_missing_performance(self):
        """Requirements whose performance is missing (`None` or `NaN`) score 0."""
        application = _application()
        performance = {
            "T": {"D": 1, "dx": 2, "T_L": 0},
            "RH": {"D": 1, "dx": 2},
        }
        self.assertAlmostEqual(application.benefit(performance), 1.0)
        for missing in (None, np.nan):
            performance["RH"]["dx"] = missing
            self.assertAlmostEqual(application.benefit(performance), 0.75)


class TestPortfolios(unittest.TestCase):
    """
    Unit tests for the evaluation of portfolios of systems.
    """

    def setUp(self):
        self.performances = {
            "sounder": {"T": {"D": 1, "dx": 50, "T_L": 0}},
            "imager": {"T": {"D": 1, "dx": 2, "T_L": 6}, "RH": {"D": 1, "dx": 2}},
            "probe": {"RH": {"D": 0.5, "dx": 2}},
        }
        self.costs = {"sounder": 1, "imager": 3, "probe": 0.5}

    def test_combinations(self):
        """
        Every combination has the cost of its systems and the benefit of the
        best system for each variable.
        """
        frame = evaluate_portfolios(_application(), self.performances, self.costs)
        self.assertEqual(len(frame), 7)
        row = frame.iloc[list(frame["systems"]).index(("sounder", "imager"))]
        self.assertEqual(row["cost"], 4)
        self.assertAlmostEqual(row["benefit"], 7.5 / 8)
        self.assertAlmostEqual(row["benefit_per_cost"], 7.5 / 32)
        # the benefit of each portfolio is that of its systems by best_by_variable
        for systems, benefit in zip(frame["systems"], frame["benefit"]):
            best = _application().best_by_variable(
                {name: self.performances[name] for name in systems}
            )
            self.assertAlmostEqual(benefit, best["benefit"].sum())
        # with a baseline, of some sizes
        frame = evaluate_portfolios(
            _application(),
            self.performances,
            self.costs,
            include=["imager"],
            sizes=[2],
        )
        self.assertEqual(
            list(frame["systems"]), [("imager", "sounder"), ("imager", "probe")]
        )
        # the efficient frontier of benefit against cost
        frame = evaluate_portfolios(_application(), self.performances, self.costs)
        front = frame[pareto_front(frame, {"benefit": "max", "cost": "min"})]
        self.assertEqual(
            sorted(front["systems"]),
            sorted([("probe",), ("sounder", "probe"), ("imager",)]),
        )

    def test_applications(self):
        """The benefit to several applications is their weighted mean."""
        other = Application({"RH": {"D": (0, 1)}}, {"RH": {"D": 1}})
        frame = evaluate_portfolios(
            {"nwp": _application(), "nowcasting": other},
            self.performances,
            self.costs,
            portfolios=[["probe"], ["probe", "probe"]],
            weights={"nwp": 3, "nowcasting": 1},
        )
        np.testing.assert_allclose(frame["nwp"], [3 / 8, 3 / 8])
        np.testing.assert_allclose(frame["nowcasting"], [0.5, 0.5])
        np.testing.assert_allclose(frame["benefit"], [(3 * 3 / 8 + 0.5) / 4] * 2)
        self.assertEqual(list(frame["size"]), [1, 1])

    def test_invalid(self):
        """Systems need costs, and portfolios known systems."""
        with self.assertRaises(ValueError):
            evaluate_portfolios(_application(), self.performances, {"sounder": 1})
        with self.assertRaises(ValueError):
            evaluate_portfolios(
                _application(), self.performances, self.costs, portfolios=[["radar"]]
            )
        with self.assertRaises(ValueError):
            evaluate_portfolios(
                _application(), self.performances, self.costs, include=["radar"]
            )
        # names of systems, not strings of them
        for options in ({"portfolios": ["imager"]}, {"include": "imager"}):
            with self.assertRaisesRegex(ValueError, "not a string|not strings"):
                evaluate_portfolios(
                    _application(), self.performances, self.costs, **options
                )
        # include and sizes are only of combinations
        for options in ({"include": ["sounder"]}, {"sizes": [1]}):
            with self.assertRaisesRegex(ValueError, "not with portfolios"):
                evaluate_portfolios(
                    _application(),
                    self.performances,
                    self.costs,
                    portfolios=[["imager"]],
                    **options,
                )
        with self.assertRaises(ValueError):
            evaluate_portfolios(
                {"nwp": _application()},
                self.performances,
                self.costs,
                weights={"nwp": 0},
            )
        # applications named as columns of the result
        for name in ("cost", "size", "systems", "benefit_per_cost"):
            with self.assertRaises(ValueError):
                evaluate_portfolios(
                    _application(name=name), self.performances, self.costs
                )
        with self.assertRaises(ValueError):
            evaluate_portfolios(
                {"benefit": _application(), "nwp": _application()},
                self.performances,
                self.costs,
            )


class TestTransfer(unittest.TestCase):
    """
    Unit tests for power-law transfer functions and cost effectiveness.
    """

    def test_power_law(self):
        """
        The transfer function passes through the current and future points,
        with a slope at the current benefit of the order times that of the
        line through them, and the future outcome beyond the future benefit.
        """
        transfer = PowerLawTransfer(0.5, 100, 10, order=2)
        np.testing.assert_allclose(transfer([0.5, 1, 1.2]), [100, 10, 10])
        np.testing.assert_allclose(transfer(0), 10 + 90 * 4)
        self.assertAlmostEqual(float(transfer.slope(0.5)), 2 * -180)
        self.assertAlmostEqual(float(transfer.slope(1)), 0)
        # flat beyond the future benefit, whatever the order
        for order in (0.5, 1, 2):
            beyond = PowerLawTransfer(0.5, 100, 10, order=order)
            self.assertEqual(float(beyond.slope(1.2)), 0)
        self.assertAlmostEqual(float(PowerLawTransfer(0.5, 100, 10).slope(1)), -180)
        np.testing.assert_allclose(transfer.linearized([0.5, 0.6]), [100, 64])
        linear = PowerLawTransfer(0.5, 100, 0)
        np.testing.assert_allclose(linear([0, 0.25, 1]), [200, 150, 0])
        with self.assertRaises(ValueError):
            PowerLawTransfer(1, 100, 0)
        with self.assertRaises(ValueError):
            PowerLawTransfer(0.5, 100, 0, order=0)

    def test_cost_effectiveness(self):
        """The increments, ratio, and net benefit against a reference."""
        frame = pd.DataFrame(
            {"effect": [100, 80, 110, 100], "cost": [10, 7, 15, 12]},
            index=["current", "cheap", "better", "same"],
        )
        result = compare_cost_effectiveness(frame, "current", threshold=0.2)
        np.testing.assert_allclose(result["delta_effect"], [0, -20, 10, 0])
        np.testing.assert_allclose(result["delta_cost"], [0, -3, 5, 2])
        np.testing.assert_allclose(result["icer"], [np.nan, 0.75, 2.5, np.nan])
        np.testing.assert_allclose(result["net_benefit"], [0, -1, -3, -2])
        with self.assertRaises(ValueError):
            compare_cost_effectiveness(frame, "future")
        with self.assertRaises(ValueError):
            compare_cost_effectiveness(frame, "current", threshold=0)
        with self.assertRaisesRegex(ValueError, "several rows"):
            compare_cost_effectiveness(
                frame.rename(index={"same": "current"}), "current"
            )

    def test_frontier(self):
        """
        The frontier excludes alternatives that another dominates, and with
        extended dominance those below a line between two others.
        """
        frame = pd.DataFrame(
            {
                "benefit": [-183, -94, -76, -133, 0, 43, -16, -27, 0],
                "cost": [-2.22, -0.94, -1.34, -1.37, 0, 2.39, 0.95, 0.01, 0],
            },
            index=[
                "BL",
                "LEO",
                "GEO",
                "BL-MC",
                "ALL",
                "ALL-MC",
                "LEO-MC",
                "GEO-MC",
                "copy",
            ],
        )
        # BL-MC is not dominated, but a mix of BL and GEO dominates it
        pareto = pareto_front(frame, {"benefit": "max", "cost": "min"}, ties="first")
        self.assertEqual(
            list(frame.index[pareto]), ["BL", "GEO", "BL-MC", "ALL", "ALL-MC"]
        )
        hull = efficient_frontier(frame)
        self.assertEqual(list(frame.index[hull]), ["BL", "GEO", "ALL", "ALL-MC"])
        # alternatives of the same ratio (on a line) are efficient
        line = pd.DataFrame({"benefit": [0, 1, 2, 2.5], "cost": [0, 1, 2, 4]})
        self.assertEqual(efficient_frontier(line).tolist(), [True, True, True, True])
        line.loc[1, "benefit"] = 0.9
        self.assertEqual(efficient_frontier(line).tolist(), [True, False, True, True])
        # also where rounding puts the middle of a line just below it
        rounded = pd.DataFrame({"benefit": [0.09, 0.15, 0.21], "cost": [0.3, 0.5, 0.7]})
        self.assertEqual(efficient_frontier(rounded).tolist(), [True, True, True])
        rounded.loc[1, "benefit"] = 0.149999
        self.assertEqual(efficient_frontier(rounded).tolist(), [True, False, True])
