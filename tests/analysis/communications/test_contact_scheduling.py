import itertools
import unittest
from datetime import timedelta
from unittest import mock

import numpy as np
import pandas as pd

from tatc.analysis import schedule_contacts

START = pd.Timestamp("2025-01-01", tz="UTC")


def _contacts(rows):
    """Contacts of (satellite, station, start, end) in minutes."""
    frame = pd.DataFrame(rows, columns=["satellite", "ground_station", "t0", "t1"])
    frame["start"] = START + pd.to_timedelta(frame.pop("t0"), unit="min")
    frame["end"] = START + pd.to_timedelta(frame.pop("t1"), unit="min")
    return frame


def _minutes(frame):
    return ((frame["end"] - frame["start"]).dt.total_seconds() / 60).sum()


def _feasible(frame, antennas, turnaround=0):
    """Whether contacts are one at a time for each satellite, and at most
    the antennas of each station at a time."""
    starts = frame["start"].dt.as_unit("ns").astype("int64").to_numpy()
    ends = frame["end"].dt.as_unit("ns").astype("int64").to_numpy()
    ends = ends + turnaround * 60e9
    limits = [("satellite", 1)] + ([("ground_station", antennas)] if antennas else [])
    for column, capacity in limits:
        for name in frame[column].unique():
            mine = (frame[column] == name).to_numpy()
            for time in starts[mine]:
                if ((starts[mine] <= time) & (ends[mine] > time)).sum() > capacity:
                    return False
    return True


class TestScheduleContacts(unittest.TestCase):
    """
    Unit tests for the schedules of contacts.
    """

    def test_satellite(self):
        """A satellite's schedule has the most minutes of contacts that do
        not overlap, at any station."""
        contacts = _contacts(
            [
                ("a", "x", 0, 10),
                ("a", "y", 5, 30),  # (overlaps both others)
                ("a", "x", 12, 20),
                ("b", "x", 0, 10),  # (another satellite at the same time)
            ]
        )
        scheduled = schedule_contacts(contacts)
        self.assertEqual(list(scheduled.index), [3, 1])  # (by start)
        self.assertEqual(_minutes(scheduled), 35)
        # by the value of each contact (such as data)
        contacts["data"] = [3.0, 2.0, 3.0, 1.0]
        self.assertEqual(
            list(schedule_contacts(contacts, value="data").index), [0, 3, 2]
        )
        # a turnaround between contacts
        contacts["data"] = [3.0, 2.0, 3.0, 0.0]
        scheduled = schedule_contacts(
            contacts, value="data", turnaround=timedelta(minutes=3)
        )
        # (a's first contact of the two that are 2 minutes apart, without
        # b's contact of no value)
        self.assertEqual(list(scheduled.index), [0])
        # the order of the input is kept as index, the schedule is by start
        shuffled = contacts.iloc[[2, 0, 3, 1]]
        self.assertEqual(list(schedule_contacts(shuffled, value="data").index), [0, 2])
        self.assertEqual(len(schedule_contacts(contacts.iloc[:0])), 0)

    def test_antennas(self):
        """With limits of antennas, a station serves as many satellites at a
        time; stations without limits serve any."""
        contacts = _contacts(
            [
                ("a", "x", 0, 10),
                ("b", "x", 2, 13),
                ("c", "x", 4, 9),
                ("b", "y", 15, 25),
            ]
        )
        self.assertEqual(len(schedule_contacts(contacts)), 4)
        one = schedule_contacts(contacts, 1)
        self.assertEqual(list(one.index), [1, 3])
        two = schedule_contacts(contacts, {"x": 2})
        self.assertEqual(list(two.index), [0, 1, 3])
        self.assertEqual(len(schedule_contacts(contacts, {"y": 0})), 3)
        # (antennas enough for every contact do not need a program)
        with mock.patch(
            "tatc.analysis.communications.contact_scheduling._schedule_program"
        ) as program:
            self.assertEqual(len(schedule_contacts(contacts, 3)), 4)
            program.assert_not_called()

    def test_optimal(self):
        """Schedules are those of the most value, of every feasible set of
        contacts."""
        rng = np.random.default_rng(1)
        for trial in range(30):
            count = int(rng.integers(2, 9))
            starts = rng.integers(0, 60, count)
            contacts = _contacts(
                list(
                    zip(
                        rng.choice(["a", "b", "c"], count),
                        rng.choice(["x", "y"], count),
                        starts,
                        starts + rng.integers(1, 20, count),
                    )
                )
            )
            contacts["data"] = rng.uniform(0, 3, count)
            antennas, turnaround = [None, 1, 2][trial % 3], [0, 3][trial % 2]
            scheduled = schedule_contacts(
                contacts,
                antennas,
                value="data",
                turnaround=timedelta(minutes=turnaround),
            )
            self.assertTrue(_feasible(scheduled, antennas, turnaround))
            best = max(
                contacts.iloc[list(chosen)]["data"].sum()
                for size in range(count + 1)
                for chosen in itertools.combinations(range(count), size)
                if _feasible(contacts.iloc[list(chosen)], antennas, turnaround)
            )
            self.assertAlmostEqual(scheduled["data"].sum(), best)

    def test_without_duration(self):
        """A contact without duration takes an antenna at its time."""
        contacts = _contacts([("a", "x", 0, 10), ("b", "x", 5, 5)])
        contacts["data"] = [1.0, 2.0]
        scheduled = schedule_contacts(contacts, 1, value="data")
        self.assertEqual(scheduled["satellite"].tolist(), ["b"])
        self.assertEqual(len(schedule_contacts(contacts, 2, value="data")), 2)
        # one at the start of another precedes it, whatever the order of the
        # rows (of a satellite, and of an antenna)
        rows = [("a", "x", 0, 10), ("a", "y", 0, 0), ("b", "x", 0, 0)]
        for order in itertools.permutations(rows):
            contacts = _contacts(list(order)).assign(data=1.0)
            for antennas in [None, 1]:
                scheduled = schedule_contacts(contacts, antennas, value="data")
                self.assertEqual(len(scheduled), 3)

    def test_errors(self):
        """Invalid contacts and limits raise errors."""
        contacts = _contacts([("a", "x", 0, 10)])
        with self.assertRaises(ValueError):
            schedule_contacts(contacts.drop(columns="satellite"))
        with self.assertRaises(ValueError):
            schedule_contacts(contacts.drop(columns="ground_station"), 1)
        with self.assertRaises(ValueError):
            schedule_contacts(contacts, value="data")
        with self.assertRaises(ValueError):
            schedule_contacts(contacts, -1)
        with self.assertRaises(ValueError):
            schedule_contacts(contacts, turnaround=timedelta(minutes=-1))
        with self.assertRaises(ValueError):
            schedule_contacts(contacts.assign(end=contacts["start"] - timedelta(1)))

    def test_contacts_without_station(self):
        """Contacts without a station (of relays) share no antenna."""
        contacts = _contacts([(name, None, 0, 10) for name in "abc"])
        for missing in (None, np.nan):
            with self.subTest(missing=missing):
                contacts["ground_station"] = pd.Series([missing] * 3, dtype=object)
                self.assertEqual(len(schedule_contacts(contacts, 1)), 3)
