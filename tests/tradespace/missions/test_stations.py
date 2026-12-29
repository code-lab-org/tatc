import itertools
import unittest
from datetime import timedelta
from unittest import mock

import numpy as np
import pandas as pd

from tatc.analysis import schedule_contacts
from tatc.tradespace import (
    GroundServicePrices,
    price_ground_services,
    select_ground_stations,
)

START = pd.Timestamp("2025-01-01", tz="UTC")


def _random_contacts(seed, satellites=3, stations=5, count=24, hours=12):
    """Random contacts of satellites with stations in a period."""
    rng = np.random.default_rng(seed)
    starts = rng.uniform(0, hours * 60 - 20, count)
    return pd.DataFrame(
        {
            "satellite": rng.choice([f"s{i}" for i in range(satellites)], count),
            "ground_station": rng.choice([f"g{i}" for i in range(stations)], count),
            "start": START + pd.to_timedelta(starts, unit="min"),
            "end": START
            + pd.to_timedelta(starts + rng.uniform(4, 15, count), unit="min"),
            "data": rng.uniform(1, 5, count),
        }
    )


def _brute_gap(contacts, end, satellites):
    """The maximum over satellites of the least maximum gap (s) of a chain of
    contacts that do not overlap, of every chain (the period, without
    contacts)."""
    worst = 0.0
    for satellite in satellites:
        group = contacts[contacts["satellite"] == satellite].sort_values("start")
        best = (end - START).total_seconds()
        rows = list(group.itertuples())
        for size in range(1, len(rows) + 1):
            for chain in itertools.combinations(rows, size):
                if any(b.start < a.end for a, b in zip(chain, chain[1:])):
                    continue
                times = [START] + [t for c in chain for t in (c.start, c.end)] + [end]
                gaps = [
                    (b - a).total_seconds() for a, b in zip(times[::2], times[1::2])
                ]
                best = min(best, max(gaps))
        worst = max(worst, best)
    return worst


def _schedule_everything(program, objective, time_limit, mip_gap):
    """A solution of every variable selected (as a solver may select those
    of no value or cost), whatever the constraints."""
    del objective, time_limit, mip_gap
    return mock.Mock(
        x=np.ones(program.size), fun=0.0, mip_dual_bound=0.0, status=0, message=""
    )


class TestSelectGroundStations(unittest.TestCase):
    """
    Unit tests for the selection of ground stations.
    """

    def test_value(self):
        """The stations of the most value are those of the best schedule of
        any set of as many stations."""
        end = START + pd.Timedelta(hours=12)
        for seed in range(4):
            contacts = _random_contacts(seed)
            names = sorted(contacts["ground_station"].unique())
            for antennas in [None, 1]:
                selection = select_ground_stations(
                    contacts,
                    START,
                    end,
                    max_stations=2,
                    value="data",
                    antennas=antennas,
                )
                best = max(
                    schedule_contacts(
                        contacts[contacts["ground_station"].isin(chosen)],
                        antennas,
                        value="data",
                    )["data"].sum()
                    for chosen in itertools.combinations(names, 2)
                )
                self.assertTrue(selection.optimal)
                self.assertLessEqual(len(selection.stations), 2)
                self.assertAlmostEqual(selection.objective, best, places=6)
                self.assertAlmostEqual(selection.contacts["data"].sum(), best)
                self.assertTrue(
                    selection.contacts["ground_station"].isin(selection.stations).all()
                )
                self.assertGreaterEqual(selection.bound, selection.objective - 1e-6)
        # (minutes, without a limit of stations: every contact that fits)
        every = select_ground_stations(contacts, START, end)
        minutes = schedule_contacts(contacts)
        self.assertAlmostEqual(
            every.objective,
            ((minutes["end"] - minutes["start"]).dt.total_seconds() / 60).sum(),
        )

    def test_gap(self):
        """The stations of the least maximum gap are those of the least gap
        of any set of as many stations, by chains that do not overlap."""
        end = START + pd.Timedelta(hours=12)
        for seed in range(3):
            contacts = _random_contacts(seed, satellites=2, stations=4, count=14)
            names = sorted(contacts["ground_station"].unique())
            selection = select_ground_stations(
                contacts, START, end, objective="gap", max_stations=2
            )
            best = min(
                _brute_gap(
                    contacts[contacts["ground_station"].isin(chosen)],
                    end,
                    contacts["satellite"].unique(),
                )
                for chosen in itertools.combinations(names, 2)
            )
            self.assertEqual(len(selection.stations), 2)
            self.assertAlmostEqual(selection.objective.total_seconds(), best, delta=1)
            self.assertLessEqual(selection.bound, selection.objective)
            # the chains are scheduled: one contact at a time
            for _, group in selection.contacts.groupby("satellite"):
                group = group.sort_values("start")
                self.assertTrue(
                    (
                        group["start"].iloc[1:].to_numpy()
                        >= group["end"].iloc[:-1].to_numpy()
                    ).all()
                )
        # every satellite counts: one without contacts at the stations has
        # the period as its gap
        away = contacts.assign(
            ground_station=np.where(
                contacts["satellite"] == "s0", "far", contacts["ground_station"]
            )
        )
        lonely = select_ground_stations(
            away,
            START,
            end,
            objective="gap",
            stations=names,
        )
        self.assertEqual(lonely.objective, end - START)
        limited = select_ground_stations(
            away, START, end, objective="gap", stations=names, max_stations=2
        )
        self.assertEqual(limited.objective, end - START)
        self.assertEqual(len(limited.stations), 2)
        self.assertTrue(limited.optimal)
        # with providers: every station of the providers selected
        providers = {"g0": "P", "g1": "P", "g2": "Q", "g3": "R"}
        selection = select_ground_stations(
            contacts, START, end, objective="gap", stations=providers, max_providers=1
        )
        self.assertEqual(len(selection.providers), 1)
        best = min(
            _brute_gap(
                contacts[contacts["ground_station"].map(providers) == provider],
                end,
                contacts["satellite"].unique(),
            )
            for provider in "PQR"
        )
        self.assertAlmostEqual(selection.objective.total_seconds(), best, delta=1)

    def test_gap_time_limit(self):
        """The least maximum gap stops at its time limit with the best
        stations found, or raises an error without any."""
        end = START + pd.Timedelta(hours=12)
        contacts = _random_contacts(0, satellites=2, stations=4, count=14)
        clock = mock.Mock()
        clock.perf_counter.side_effect = itertools.count()  # (a second a call)
        with mock.patch("tatc.tradespace.missions.stations.time", clock):
            selection = select_ground_stations(
                contacts, START, end, objective="gap", max_stations=2, time_limit=3
            )
        self.assertEqual(len(selection.stations), 2)
        self.assertFalse(selection.optimal)
        self.assertLess(selection.bound, selection.objective)
        with self.assertRaises(RuntimeError):
            select_ground_stations(
                contacts, START, end, objective="gap", max_stations=2, time_limit=1e-9
            )

    def test_cost(self):
        """The least cost of services meets the daily value of each
        satellite, with integration, setup, fees, licenses, and contacts."""
        end = START + pd.Timedelta(days=2)
        hours = [1, 13, 25, 37]  # (a contact every 12 hours)
        contacts = pd.DataFrame(
            {
                "satellite": "a",
                "ground_station": ["x"] * 4 + ["y"] * 4 + ["z"] * 2,
                "start": [START + pd.Timedelta(hours=h) for h in hours * 2 + [1, 25]],
            }
        )
        contacts["end"] = contacts["start"] + pd.Timedelta(minutes=10)
        contacts["data"] = 1.0
        stations = {"x": "P", "y": "Q", "z": "Q"}
        prices = {
            "P": GroundServicePrices(integration=100, per_month=10, per_minute=1),
            "Q": GroundServicePrices(integration=50, setup=5, license=2, per_pass=3),
            "y": GroundServicePrices(integration=50, setup=8, license=2, per_pass=3),
        }
        selection = select_ground_stations(
            contacts,
            START,
            end,
            objective="cost",
            stations=stations,
            prices=prices,
            min_value_per_day=1,
            years=1,
        )
        # (z alone has a contact every day: one, a day, at Q's prices, as y
        # does at a higher setup)
        self.assertEqual(selection.stations, ["z"])
        self.assertEqual(selection.providers, ["Q"])
        self.assertEqual(len(selection.contacts), 2)
        cost = 50 + 5 + 2 + 2 * 3 * 365.25 / 2
        self.assertAlmostEqual(selection.objective, cost, places=4)
        costs = selection.costs
        self.assertAlmostEqual(costs["once"].sum() + costs["per_year"].sum(), cost)
        # a cap on monthly costs (fees and contacts) for the most value
        capped = select_ground_stations(
            contacts,
            START,
            end,
            stations=stations,
            value="data",
            prices=prices,
            max_cost_per_month=12 * 3 * 365.25 / 12 / 2,
        )
        self.assertEqual(capped.objective, 4)  # (of y's passes, or z's and two of y's)
        self.assertLessEqual(
            capped.costs["per_year"].sum() / 12, 12 * 3 * 365.25 / 12 / 2 + 1e-6
        )

    def test_unused_stations(self):
        """The stations of the most value are those of its scheduled
        contacts, not others a solver may select at no cost to the value."""
        rng = np.random.default_rng(1)
        rows = []
        for k in range(20):  # (passes seen by every station at once)
            begin = START + pd.Timedelta(minutes=100 * k)
            for s in range(8):
                offset = rng.uniform(0, 3)
                rows.append(
                    {
                        "satellite": "a",
                        "ground_station": f"g{s}",
                        "start": begin + pd.Timedelta(minutes=offset),
                        "end": begin + pd.Timedelta(minutes=offset + 8),
                        "data": 1.0 + 0.01 * s,
                    }
                )
        contacts = pd.DataFrame(rows)
        end = START + pd.Timedelta(days=2)
        selection = select_ground_stations(
            contacts,
            START,
            end,
            stations={f"g{s}": "P" if s < 4 else "Q" for s in range(8)},
            value="data",
            antennas=1,
            prices=GroundServicePrices(integration=50, setup=10, per_month=1),
            max_cost_per_month=1e6,
        )
        self.assertEqual(selection.stations, ["g7"])
        self.assertEqual(selection.providers, ["Q"])
        self.assertAlmostEqual(selection.costs["setup"].sum(), 10)
        self.assertAlmostEqual(selection.costs["integration"].sum(), 50)
        # contacts of no value do not select their stations
        idle = pd.concat(
            [contacts, contacts.iloc[[0]].assign(ground_station="g9", data=0.0)]
        )
        for objective in ["value", "cost"]:
            with mock.patch(
                "tatc.tradespace.missions.stations._Program.solve", _schedule_everything
            ):
                chosen = select_ground_stations(
                    idle,
                    START,
                    end,
                    objective=objective,
                    value="data",
                    prices=GroundServicePrices(per_pass=1),
                    min_value_per_day=1 if objective == "cost" else None,
                )
            self.assertNotIn("g9", chosen.stations)

    def test_period(self):
        """Contacts count for their parts within the period, as they are
        priced, and those outside it do not count."""
        end = START + pd.Timedelta(hours=2)
        contacts = pd.DataFrame(
            {
                "satellite": ["a", "a", "a"],
                "ground_station": ["x", "x", "x"],
                "start": [
                    START - pd.Timedelta(minutes=10),
                    START + pd.Timedelta(hours=1),
                    end + pd.Timedelta(minutes=5),
                ],
                "end": [
                    START + pd.Timedelta(minutes=10),
                    end + pd.Timedelta(minutes=30),
                    end + pd.Timedelta(minutes=15),
                ],
                "data": [4.0, 9.0, 100.0],
            }
        )
        minutes = select_ground_stations(contacts, START, end)
        self.assertAlmostEqual(minutes.objective, 10 + 60)
        self.assertEqual(len(minutes.contacts), 2)
        data = select_ground_stations(contacts, START, end, value="data")
        self.assertAlmostEqual(data.objective, 4 / 2 + 9 * 60 / 90)
        # the gap from the start of the period is not negative
        gap = select_ground_stations(contacts, START, end, objective="gap")
        self.assertEqual(gap.objective, pd.Timedelta(minutes=50))
        costs = price_ground_services(
            contacts, START, end, ["x"], GroundServicePrices(per_minute=1)
        )
        self.assertEqual(list(costs.index), [None])  # (stations without providers)
        self.assertEqual(costs["contacts"].sum(), 2)
        self.assertAlmostEqual(costs["minutes"].sum(), 70)
        priced = select_ground_stations(
            contacts, START, end, prices=GroundServicePrices(per_minute=1)
        )
        self.assertAlmostEqual(priced.costs["minutes"].sum(), 70)

    def test_integration_without_providers(self):
        """Stations without providers share one integration in the least
        cost, as they are priced."""
        end = START + pd.Timedelta(days=2)
        contacts = pd.DataFrame(
            {
                "satellite": "a",
                "ground_station": ["x", "x", "y", "y", "z", "z"],
                "start": [START + pd.Timedelta(hours=h) for h in [1, 25] * 3],
            }
        )
        contacts["end"] = contacts["start"] + pd.Timedelta(minutes=10)
        prices = GroundServicePrices(integration=1000, setup=10, per_minute=1)
        selection = select_ground_stations(
            contacts,
            START,
            end,
            objective="cost",
            prices=prices,
            min_value_per_day=10,
            years=1,
        )
        costs = selection.costs
        self.assertEqual(len(selection.stations), 1)
        self.assertAlmostEqual(costs["integration"].sum(), 1000)
        self.assertAlmostEqual(
            selection.objective, costs["once"].sum() + costs["per_year"].sum()
        )

    def test_last_day(self):
        """The daily value holds in the last day of a period that is not a
        whole number of hours past a day."""
        end = START + pd.Timedelta(hours=36, minutes=30)
        contacts = pd.DataFrame(
            {
                "satellite": "a",
                "ground_station": ["x", "y", "y", "y", "y"],
                "start": [START + pd.Timedelta(hours=h) for h in [12.4, 1, 12, 24, 30]],
            }
        )
        contacts["end"] = contacts["start"] + pd.Timedelta(minutes=5)
        prices = {"x": GroundServicePrices(setup=1), "y": GroundServicePrices(setup=5)}
        selection = select_ground_stations(
            contacts, START, end, objective="cost", prices=prices, min_value_per_day=1
        )
        # (x's one contact, at 12.4 h, is before the last day, from 12.5 h)
        self.assertEqual(selection.stations, ["y"])
        with self.assertRaises(ValueError):
            select_ground_stations(
                contacts,
                START,
                START + pd.Timedelta(hours=20),
                objective="cost",
                prices=prices,
                min_value_per_day=1,
            )

    def test_without_contacts(self):
        """No stations are selected without contacts, whether or not the
        candidates are named."""
        contacts = _random_contacts(0).iloc[:0]
        end = START + pd.Timedelta(days=1)
        prices = GroundServicePrices(per_minute=1)
        for options in (
            {"max_stations": 1},
            {"max_stations": 1, "antennas": 1},
            {"max_stations": 1, "prices": prices},
            {"objective": "cost", "prices": prices, "min_value_per_day": 1},
        ):
            for stations in (None, [], ["g0", "g1"]):
                with self.subTest(options=options, stations=stations):
                    selection = select_ground_stations(
                        contacts, START, end, stations=stations, **options
                    )
                    self.assertEqual(selection.stations, [])
                    self.assertEqual(len(selection.contacts), 0)
                    self.assertEqual(selection.objective, 0)
                    self.assertTrue(selection.optimal)
        selection = select_ground_stations(
            contacts, START, end, objective="gap", max_stations=1
        )
        self.assertEqual(selection.stations, [])

    def test_errors(self):
        """Options that do not fit the objective raise errors."""
        contacts = _random_contacts(0)
        end = START + pd.Timedelta(hours=12)
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, objective="other")
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, objective="cost")
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, objective="gap", antennas=1)
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, max_providers=1)
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, max_stations=0)
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, START)
        with self.assertRaises(ValueError):
            select_ground_stations(contacts.drop(columns="satellite"), START, end)
        for antennas in [-1, 1.5, {"g0": -2}]:
            with self.assertRaises(ValueError):
                select_ground_stations(contacts, START, end, antennas=antennas)
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, time_limit=0)
        with self.assertRaises(ValueError):
            select_ground_stations(
                contacts, START, end, prices=GroundServicePrices(), objective="cost"
            )
        for tolerance in [timedelta(0), timedelta(seconds=-1)]:
            with self.assertRaises(ValueError):
                select_ground_stations(
                    contacts, START, end, objective="gap", gap_tolerance=tolerance
                )
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, years=-1)
        with self.assertRaises(ValueError):
            select_ground_stations(
                contacts.assign(data=np.nan), START, end, value="data"
            )
        with self.assertRaises(ValueError):
            select_ground_stations(contacts, START, end, value="other")
