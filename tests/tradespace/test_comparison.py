"""
Unit tests for comparisons of designs by the replicates of a metric.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np
import pandas as pd

from tatc.tradespace import exceedance, target_curves, value_of_flexibility


def _results(values, feasible=None, **columns):
    """Results of designs (by key) in replicates, from a mapping of keys to
    the metric of each replicate."""
    rows = []
    for design, metrics in values.items():
        for replicate, value in enumerate(metrics):
            rows.append({"design": design, "replicate": replicate, "cost": value})
    frame = pd.DataFrame(rows)
    frame["feasible"] = True if feasible is None else feasible
    for name, value in columns.items():
        frame[name] = value
    return frame


class TestExceedance(unittest.TestCase):
    """
    Unit tests for the probability that the metric of a design exceeds that
    of another.
    """

    def test_pairs(self):
        """Shares of the replicates in which a design's metric is greater, ties
        counting as half."""
        results = _results(
            {"a": [1.0, 2.0, 3.0, 4.0], "b": [2.0, 2.0, 1.0, 5.0], "c": [9.0] * 4}
        )
        compared = exceedance(results, "cost").set_index(["design", "other"])
        # designs in the order of their means: a (2.5), b (2.5), c (9)
        self.assertEqual(
            list(compared.index.get_level_values(0).unique()), ["a", "b", "c"]
        )
        self.assertAlmostEqual(compared.loc[("a", "b"), "exceedance"], 1.5 / 4)
        self.assertAlmostEqual(compared.loc[("b", "a"), "exceedance"], 2.5 / 4)
        self.assertEqual(compared.loc[("a", "a"), "exceedance"], 0.5)
        self.assertEqual(compared.loc[("c", "a"), "exceedance"], 1.0)
        self.assertAlmostEqual(compared.loc[("a", "b"), "cost difference"], 0.0)
        self.assertAlmostEqual(compared.loc[("c", "a"), "cost difference"], 6.5)
        self.assertTrue((compared["shared_replicates"] == 4).all())
        self.assertEqual(len(compared), 9)

    def test_order_and_infeasible(self):
        """Given designs keep their order, and only replicates in which both
        designs are feasible count."""
        results = _results(
            {"a": [1.0, 5.0, 1.0], "b": [2.0, 2.0, 2.0]},
            feasible=[True, False, True, True, True, True],
        )
        compared = exceedance(results, "cost", ["b", "a"])
        self.assertEqual(list(compared["design"]), ["b", "b", "a", "a"])
        pair = compared[(compared.design == "b") & (compared.other == "a")].iloc[0]
        self.assertEqual(pair["shared_replicates"], 2)
        self.assertEqual(pair["exceedance"], 1.0)
        missing = _results({"a": [np.nan, np.nan], "b": [1.0, 2.0]})
        pair = exceedance(missing, "cost").set_index(["design", "other"])
        self.assertTrue(np.isnan(pair.loc[("a", "b"), "exceedance"]))
        self.assertEqual(pair.loc[("a", "b"), "shared_replicates"], 0)

    def test_groups(self):
        """Designs are compared in each group of `by`, which several records of
        an evaluation need."""
        hot = _results({"a": [1.0, 2.0], "b": [3.0, 4.0]}, scenario="hot")
        cold = _results({"a": [5.0, 6.0], "b": [3.0, 4.0]}, scenario="cold")
        results = pd.concat([hot, cold], ignore_index=True)
        with self.assertRaisesRegex(ValueError, "as `by`") as context:
            exceedance(results, "cost")
        # exceedance has its own `by`, and no criteria to combine groups across
        self.assertNotIn("across", str(context.exception))
        self.assertNotIn("criteria", str(context.exception))
        compared = exceedance(results, "cost", by="scenario").set_index(
            ["scenario", "design", "other"]
        )
        self.assertEqual(compared.loc[("hot", "a", "b"), "exceedance"], 0.0)
        self.assertEqual(compared.loc[("cold", "a", "b"), "exceedance"], 1.0)

    def test_infinite_and_infeasible(self):
        """Infinite values are ordered (equal ones tie), designs infeasible in
        every replicate come last, and results without feasible ones give
        pairs of no replicates."""
        results = _results({"a": [np.inf, 2.0], "b": [np.inf, 1.0]})
        compared = exceedance(results, "cost").set_index(["design", "other"])
        self.assertEqual(compared.loc[("a", "a"), "exceedance"], 0.5)
        self.assertEqual(compared.loc[("a", "b"), "exceedance"], 0.75)
        self.assertEqual(compared.loc[("b", "a"), "exceedance"], 0.25)
        results = _results(
            {"a": [3.0, 4.0], "b": [1.0, 2.0]}, feasible=[False, False, True, True]
        )
        compared = exceedance(results, "cost")
        self.assertEqual(list(compared["design"].unique()), ["b", "a"])
        self.assertTrue(compared[compared.design == "a"]["exceedance"].isna().all())
        results["feasible"] = False
        compared = exceedance(results, "cost")
        self.assertEqual(len(compared), 4)
        self.assertTrue((compared["shared_replicates"] == 0).all())
        empty = exceedance(results.iloc[:0], "cost")
        self.assertTrue(empty.empty)
        self.assertIn("exceedance", empty.columns)

    def test_invalid(self):
        """The metric and the designs must be in the results."""
        results = _results({"a": [1.0], "b": [2.0]})
        with self.assertRaises(ValueError):
            exceedance(results, "mass")
        with self.assertRaises(ValueError):
            exceedance(results, "cost", ["a", "z"])
        with self.assertRaises(TypeError):
            exceedance(results, "cost", [1, 2])


if __name__ == "__main__":
    unittest.main()


def _records(values, **columns):
    """Records of a metric of designs in each replicate."""
    return pd.DataFrame(
        [
            {"design": design, "replicate": r, "npv": value, **columns}
            for design, series in values.items()
            for r, value in enumerate(series)
        ]
    )


class TestInfeasibleGroups(unittest.TestCase):
    """
    Unit tests for infeasible records without a group.
    """

    def test_every_group(self):
        """An infeasible record without a group is of every group."""
        frames = [
            _results({"a": [1.0, 2.0], "b": [3.0, 4.0]}, sensor=sensor)
            for sensor in ("x", "y")
        ]
        failed = pd.DataFrame([{"design": "c", "replicate": 0, "feasible": False}])
        results = pd.concat([*frames, failed], ignore_index=True)
        results["feasible"] = results["feasible"].fillna(True).astype(bool)
        compared = exceedance(results, "cost", by="sensor")
        self.assertEqual(list(compared["sensor"].unique()), ["x", "y"])
        for _, group in compared.groupby("sensor"):
            self.assertEqual(list(group["design"].unique()), ["a", "b", "c"])


class TestValueOfFlexibility(unittest.TestCase):
    """
    Unit tests for the value of flexibility and target curves of records.
    """

    def test_value(self):
        """The value is the mean improvement of the pairs, and its standard
        error that of their differences."""
        records = _records({"rigid": [10.0, 20.0, 30.0], "staged": [8.0, 15.0, 28.0]})
        found = value_of_flexibility(records, "npv", "rigid").set_index("design")
        self.assertAlmostEqual(found.loc["staged", "value of flexibility"], 0.15)
        self.assertEqual(found.loc["rigid", "value of flexibility"], 0.0)
        found = value_of_flexibility(
            records, "npv", "rigid", ["staged"], sense="max", relative=False
        ).iloc[0]
        self.assertAlmostEqual(found["value of flexibility"], -3.0)
        self.assertAlmostEqual(found["value of flexibility se"], 1.0)
        self.assertEqual(found["pairs"], 3)

    def test_groups(self):
        """The values of groups keep their types, and records without a group
        are a group of their own."""
        records = pd.concat(
            [
                _records({"a": [1.0, 2.0], "b": [2.0, 3.0]}, region="x", year=1),
                _records({"a": [1.0, 2.0], "b": [3.0, 4.0]}, region=None, year=2),
            ],
            ignore_index=True,
        )
        for frame in (
            value_of_flexibility(records, "npv", "a", by=["region", "year"]),
            target_curves(records, "npv", by=["region", "year"]),
        ):
            self.assertEqual(sorted(frame["year"].unique()), [1, 2])
            self.assertTrue(pd.api.types.is_integer_dtype(frame["year"]))
            self.assertEqual(frame["region"].isna().sum(), (frame["year"] == 2).sum())

    def test_zero_baseline(self):
        """The value relative to a mean of zero is missing."""
        records = _records({"a": [0.0, 0.0], "b": [1.0, 2.0]})
        found = value_of_flexibility(records, "npv", "a", ["b"]).iloc[0]
        self.assertTrue(np.isnan(found["value of flexibility"]))
        self.assertEqual(found["npv"], 1.5)

    def test_invalid(self):
        """Pairs have one record of each design."""
        records = _records({"a": [1.0, 2.0], "b": [2.0, 3.0]})
        twice = pd.concat([records, records[records["design"] == "b"]])
        with self.assertRaisesRegex(ValueError, "several records of design 'b'"):
            value_of_flexibility(twice, "npv", "a")
        with self.assertRaisesRegex(ValueError, "pair_on"):
            value_of_flexibility(records, "npv", "a", pair_on=())
        with self.assertRaisesRegex(ValueError, "lack the columns"):
            target_curves(records, "cost")

    def test_undefined(self):
        """The value is unknown relative to a mean of 0 or without pairs, and its
        standard error with one pair."""
        records = _records({"rigid": [-1.0, 1.0], "staged": [0.0, 1.0]})
        found = value_of_flexibility(records, "npv", "rigid", ["staged"]).iloc[0]
        self.assertTrue(np.isnan(found["value of flexibility"]))
        records = _records({"rigid": [2.0], "staged": [1.0]})
        found = value_of_flexibility(records, "npv", "rigid", ["staged"]).iloc[0]
        self.assertAlmostEqual(found["value of flexibility"], 0.5)
        self.assertTrue(np.isnan(found["value of flexibility se"]))

    def test_curves_of_no_records(self):
        """The curves of no records have their columns."""
        records = _records({"a": [1.0, 2.0]})
        curves = target_curves(records, "npv")
        empty = target_curves(records.iloc[:0], "npv")
        self.assertEqual(list(empty.columns), list(curves.columns))
        self.assertEqual(len(empty), 0)
