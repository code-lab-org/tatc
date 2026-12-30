import unittest

import pandas as pd

from tatc.analysis._frames import build_empty_frame


class TestEmptyFrame(unittest.TestCase):
    def test_copies(self):
        """
        Tests that each empty data frame has the columns, types, and
        coordinates asked for, whatever was done to one before.
        """
        columns = {"time": "datetime64[ns, UTC]", "geometry": "object"}
        first = build_empty_frame(columns)
        first["other"] = 1.0
        first.loc[0, "time"] = pd.Timestamp("2025-01-01", tz="UTC")
        first.attrs["name"] = "first"
        second = build_empty_frame(columns)
        self.assertEqual(list(second.columns), ["time", "geometry"])
        self.assertEqual(second["time"].dtype, "datetime64[ns, UTC]")
        self.assertEqual(len(second), 0)
        self.assertEqual(second.crs, "EPSG:4326")
        self.assertEqual(second.attrs, {})
        # those of other types are of their own
        other = build_empty_frame({**columns, "time": "float64"})
        self.assertEqual(other["time"].dtype, "float64")


if __name__ == "__main__":
    unittest.main()
