"""
Unit tests for the tatc.analysis.communications.commanding module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import pandas as pd

from tatc.analysis import compute_command_times

START = datetime(2026, 1, 1, tzinfo=timezone.utc)


def _at(minutes):
    return pd.Timestamp(START) + pd.Timedelta(minutes=minutes)


# contacts of satellite a with two stations (overlapping), and of satellite b
UPLINKS = pd.DataFrame(
    {
        "satellite": ["a", "a", "a", "b"],
        "ground_station": ["one", "two", "one", "one"],
        "start": [_at(0), _at(5), _at(30), _at(10)],
        "end": [_at(20), _at(8), _at(40), _at(15)],
    }
)


class TestCommandTimes(unittest.TestCase):
    """
    Tests the times satellites receive commands.
    """

    def test_contacts(self):
        """A command is received at once during a contact (of any station,
        even one that began before an overlapping contact that ended), and
        otherwise at the start of the next (never, without one)."""
        found = compute_command_times(
            ["a", "a", "a", "a", "b", "b", "c"],
            [_at(m) for m in (-5, 10, 25, 50, 12, 16, 0)],
            UPLINKS,
        )
        expected = [_at(0), _at(10), _at(30), pd.NaT, _at(12), pd.NaT, pd.NaT]
        self.assertEqual(len(found), len(expected))
        for value, wanted in zip(found, expected):
            if wanted is pd.NaT:
                self.assertTrue(pd.isna(value))
            else:
                self.assertEqual(value, wanted)

    def test_delay(self):
        """A command sent after a delay waits for the contact after it."""
        found = compute_command_times(
            ["a", "a"], [_at(15), _at(15)], UPLINKS, delay=timedelta(minutes=10)
        )
        self.assertEqual(list(found), [_at(30), _at(30)])

    def test_times_without_time_zones(self):
        """Times without time zones are UTC."""
        found = compute_command_times(["b"], [datetime(2026, 1, 1, 0, 11)], UPLINKS)
        self.assertEqual(found.iloc[0], _at(11))

    def test_without_uplinks(self):
        """No command is received without contacts, whatever the type of the
        names of the (empty) contacts."""
        for uplinks in (
            UPLINKS[:0],
            UPLINKS[:0].astype({"satellite": object}),
            UPLINKS[UPLINKS["satellite"] == "c"],
        ):
            found = compute_command_times(["a", "b"], [_at(0), _at(10)], uplinks)
            self.assertEqual(len(found), 2)
            self.assertTrue(found.isna().all())
            self.assertEqual(found.dtype, "datetime64[ns, UTC]")

    def test_without_commands(self):
        """No commands have no times, with or without contacts."""
        for uplinks in (UPLINKS, UPLINKS[:0]):
            found = compute_command_times([], [], uplinks)
            self.assertEqual(len(found), 0)
            self.assertEqual(found.dtype, "datetime64[ns, UTC]")

    def test_validation(self):
        """The uplinks need satellites and times."""
        with self.assertRaises(ValueError):
            compute_command_times(["a"], [_at(0)], UPLINKS.drop(columns="end"))
        with self.assertRaises(ValueError):
            compute_command_times(["a", "b"], [_at(0)], UPLINKS)


if __name__ == "__main__":
    unittest.main()
