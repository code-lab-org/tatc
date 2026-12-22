"""
Unit tests for summarizing the observations of features by their lineages.
"""

import unittest

import numpy as np
import pandas as pd

from tatc.analysis import summarize_lineage_observations

T = pd.Timestamp("2005-07-18 20:30", tz="UTC")


def _features():
    """Two lineages: one of three features over two hours, one of one."""
    return pd.DataFrame(
        {
            "lineage": [1, 1, 1, 2],
            "time": [T, T + pd.Timedelta(hours=1), T + pd.Timedelta(hours=2), T],
            "age": pd.to_timedelta([0, 1, 2, 0], unit="h"),
            "relative_age": [0.0, 0.5, 1.0, 0.0],
        },
        index=[10, 11, 12, 20],
    )


class TestSummarizeLineageObservations(unittest.TestCase):
    """
    Unit tests for `summarize_lineage_observations`.
    """

    def test_first_observed_feature_and_fraction(self):
        """A lineage's first observed feature is its earliest observed; every
        lineage is summarized, observed or not."""
        observations = pd.DataFrame(
            {
                "feature": [12, 11, 11],
                "satellite": ["a", "a", "b"],
                "time": [
                    T + pd.Timedelta(hours=2, minutes=5),
                    T + pd.Timedelta(hours=1, minutes=20),
                    T + pd.Timedelta(hours=1, minutes=10),
                ],
            }
        )
        summary = summarize_lineage_observations(observations, _features()).set_index(
            "lineage"
        )
        self.assertEqual(summary.loc[1, "features"], 3)
        self.assertEqual(summary.loc[1, "observed_features"], 2)
        self.assertAlmostEqual(summary.loc[1, "observed_fraction"], 2 / 3)
        self.assertEqual(
            summary.loc[1, "first_time"], T + pd.Timedelta(hours=1, minutes=10)
        )
        self.assertEqual(summary.loc[1, "first_age"], pd.Timedelta(hours=1))
        self.assertEqual(summary.loc[1, "first_relative_age"], 0.5)
        self.assertEqual(summary.loc[2, "observed_features"], 0)
        self.assertTrue(pd.isna(summary.loc[2, "first_time"]))
        self.assertTrue(np.isnan(summary.loc[2, "first_relative_age"]))

    def test_by_satellite(self):
        """Each satellite's observations are summarized separately."""
        observations = pd.DataFrame(
            {"feature": [12, 20], "satellite": ["a", "b"], "time": [T, T]}
        )
        summary = summarize_lineage_observations(
            observations, _features(), by="satellite"
        ).set_index(["lineage", "satellite"])
        self.assertEqual(len(summary), 4)
        self.assertEqual(summary.loc[(1, "a"), "first_relative_age"], 1.0)
        self.assertEqual(summary.loc[(1, "b"), "observed_features"], 0)
        self.assertEqual(summary.loc[(2, "b"), "observed_fraction"], 1.0)

    def test_first_observation_is_of_one_feature(self):
        """The first observed feature's time and ages are of one observation,
        even if its time is missing."""
        observations = pd.DataFrame(
            {"feature": [10, 11], "time": [pd.NaT, T + pd.Timedelta(hours=1)]}
        )
        summary = summarize_lineage_observations(observations, _features()).set_index(
            "lineage"
        )
        self.assertTrue(pd.isna(summary.loc[1, "first_time"]))
        self.assertEqual(summary.loc[1, "first_age"], pd.Timedelta(0))
        self.assertEqual(summary.loc[1, "first_relative_age"], 0.0)

    def test_by_satellite_without_observations(self):
        """Without observations, each lineage is summarized in a group of
        missing values."""
        observations = pd.DataFrame(
            {
                "feature": pd.Series([], dtype=int),
                "satellite": pd.Series([], dtype=object),
                "time": pd.Series([], dtype="datetime64[ns, UTC]"),
            }
        )
        summary = summarize_lineage_observations(
            observations, _features(), by="satellite"
        )
        self.assertEqual(list(summary["lineage"]), [1, 2])
        self.assertTrue(summary["satellite"].isna().all())
        self.assertEqual(list(summary["observed_features"]), [0, 0])

    def test_censoring_of_lineages(self):
        """The censoring of lineages, if any, is in their summaries."""
        features = _features().assign(
            censored_start=[True, True, True, False],
            censored_end=[False, False, False, True],
        )
        observations = pd.DataFrame({"feature": [12], "time": [T]})
        summary = summarize_lineage_observations(observations, features).set_index(
            "lineage"
        )
        self.assertEqual(list(summary["censored_start"]), [True, False])
        self.assertEqual(list(summary["censored_end"]), [False, True])
        summary = summarize_lineage_observations(observations, _features())
        self.assertNotIn("censored_start", summary.columns)

    def test_unknown_features_raise(self):
        """Observations of features that are not given raise."""
        observations = pd.DataFrame({"feature": [99], "time": [T]})
        with self.assertRaises(ValueError):
            summarize_lineage_observations(observations, _features())


if __name__ == "__main__":
    unittest.main()
