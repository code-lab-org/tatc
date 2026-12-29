"""
Unit tests for latency analysis functions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
import unittest.mock
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point as ShapelyPoint
from shapely.geometry import box

from tatc.analysis import (
    collect_crosslinks,
    collect_downlinks,
    collect_observations,
    compute_latencies,
    get_grid_links,
    grid_latencies,
    reduce_latencies,
    summarize_contacts,
    collect_contact_gaps,
)
from tatc.analysis.communications import _downlinks as downlinks_module
from tatc.analysis.communications import _routes as routes_module
from tatc.analysis.communications._routes import get_crosslink_windows
from tatc.schemas import (
    CircularOrbit,
    GroundStation,
    Point,
    WalkerConfiguration,
    WalkerConstellation,
)
from tatc.utils import hash_geometry

from ..common import IssConstellationTestCase


class TestLatencyAnalysis(IssConstellationTestCase):
    """
    Unit tests for latency analysis functions.
    """

    def setUp(self):
        super().setUp()
        self.point = Point(id=0, latitude=0, longitude=0)
        self.station = GroundStation(
            name="Station 1", latitude=0, longitude=180, min_elevation_angle=10
        )
        self.stations = [
            self.station,
            GroundStation(
                name="Station 2", latitude=50, longitude=0, min_elevation_angle=10
            ),
            GroundStation(
                name="Station 3", latitude=50, longitude=90, min_elevation_angle=10
            ),
            GroundStation(
                name="Station 4", latitude=50, longitude=-90, min_elevation_angle=10
            ),
        ]

    def test_collect_multi_downlinks_empty(self):
        """
        Test that downlink collection returns an empty DataFrame when no downlinks are available.
        """
        results = collect_downlinks(
            self.stations,
            self.satellite,
            datetime(2022, 6, 1, tzinfo=timezone.utc),
            datetime(2022, 6, 1, 0, 10, tzinfo=timezone.utc),
        )
        self.assertTrue(results.empty)

    def test_compute_latency_of_regions_and_features(self):
        """
        Test that the latencies of observations without angles (of regions,
        at their epochs) and of observations without ends (of features, at
        their times) are computed, with the columns that they have, and that
        aggregated observations raise a `ValueError`.
        """
        from tatc.analysis import aggregate_observations, collect_region_observations

        start = datetime(2022, 6, 1, tzinfo=timezone.utc)
        end = datetime(2022, 6, 4, tzinfo=timezone.utc)
        downlinks = collect_downlinks(self.stations, self.satellite, start, end)
        regions = collect_region_observations(
            box(-10, -10, 10, 10), self.satellite, start, end
        )
        latencies = compute_latencies(regions, downlinks)
        self.assertEqual(len(latencies), len(regions))
        self.assertNotIn("platform_alt", latencies.columns)
        self.assertListEqual(
            sorted(latencies.observed), sorted(regions.epoch.dt.as_unit("ns"))
        )
        # those observed before the last downlink are downlinked after them
        downlinked = latencies.latency.dropna()
        self.assertGreater(len(downlinked), 0)
        self.assertTrue((downlinked >= timedelta(0)).all())
        features = regions.drop(columns=["start", "epoch", "end"]).assign(
            time=regions.epoch
        )
        pd.testing.assert_series_equal(
            compute_latencies(features, downlinks).latency,
            compute_latencies(regions.assign(end=regions.epoch), downlinks).latency,
        )
        with self.assertRaisesRegex(ValueError, "not aggregated"):
            compute_latencies(aggregate_observations(regions), downlinks)

    def test_compute_latency_no_downlinks(self):
        """
        Test that, without downlinks, every observation is kept without a
        downlink (`NaT` latency), as an observation without a matching
        downlink is.
        """
        observations = collect_observations(
            self.point,
            self.satellite,
            datetime(2022, 6, 1, tzinfo=timezone.utc),
            datetime(2022, 6, 10, tzinfo=timezone.utc),
            instrument_index=0,
        )
        results = compute_latencies(
            observations,
            collect_downlinks(
                self.station,
                self.satellite,
                datetime(2022, 6, 1, tzinfo=timezone.utc),
                datetime(2022, 6, 1, 1, tzinfo=timezone.utc),
            ),
        )
        self.assertEqual(len(results), len(observations))
        self.assertGreater(len(results), 0)
        self.assertTrue(results.latency.isna().all())
        self.assertTrue(results.ground_station.isna().all())

    def test_reduce_latency_empty(self):
        """
        Test that latency reduction returns an empty DataFrame when no latencies are available.
        """
        results = reduce_latencies(
            compute_latencies(
                collect_observations(
                    self.point,
                    self.satellite,
                    datetime(2022, 6, 1, tzinfo=timezone.utc),
                    datetime(2022, 6, 1, 0, 30, tzinfo=timezone.utc),
                    instrument_index=0,
                ),
                collect_downlinks(
                    self.stations,
                    self.satellite,
                    datetime(2022, 6, 1, tzinfo=timezone.utc),
                    datetime(2022, 6, 10, tzinfo=timezone.utc),
                ),
            )
        )
        self.assertTrue(results.empty)

    def test_compute_latency_columns_present_and_correct(self):
        """
        Regression test: `platform_alt`/`platform_az`/`ground_station` must survive
        `compute_latencies` with their real values -- these columns are
        never suffixed by the underlying `merge_asof` (each exists in only
        one of `observations`/`downlinks`), unlike `epoch`/`geometry`
        (which exist in both, and are suffixed and explicitly renamed).
        """
        observations = collect_observations(
            self.point,
            self.satellite,
            datetime(2022, 6, 1, tzinfo=timezone.utc),
            datetime(2022, 6, 10, tzinfo=timezone.utc),
            instrument_index=0,
        )
        downlinks = collect_downlinks(
            self.station,
            self.satellite,
            datetime(2022, 6, 1, tzinfo=timezone.utc),
            datetime(2022, 6, 10, tzinfo=timezone.utc),
        )
        results = compute_latencies(observations, downlinks)
        self.assertIn("platform_alt", results.columns)
        self.assertIn("platform_az", results.columns)
        self.assertIn("ground_station", results.columns)
        for column in ("platform_alt", "platform_az"):
            self.assertTrue((results[column] == observations[column]).all())
        matched = results.ground_station.notna()
        self.assertTrue(matched.any())
        self.assertTrue((results.ground_station[matched] == self.station.name).all())

    def test_reduce_latencies_separates_points(self):
        """
        Test that latencies of distinct points are reduced separately for
        each point, by its hash.
        """
        latencies = gpd.GeoDataFrame(
            [
                {
                    "target_hash": hash_geometry(ShapelyPoint(lon, 0)),
                    "geometry": ShapelyPoint(lon, 0),
                    "latency": pd.Timedelta(minutes=minutes),
                }
                for lon, minutes in [(0, 10), (0, 20), (90, 60)]
            ],
            crs="EPSG:4326",
        )
        reduced = reduce_latencies(latencies).sort_values("samples")
        self.assertEqual(list(reduced.samples), [1, 2])
        self.assertEqual(
            list(reduced.latency), [pd.Timedelta(minutes=60), pd.Timedelta(minutes=15)]
        )
        self.assertEqual([g.x for g in reduced.geometry], [90, 0])

    def test_reduce_latencies_all_unmatched(self):
        """
        Test that observations with no matching downlink (NaT latency)
        still count toward `samples`, but are excluded from the mean
        latency (which stays undefined/NaT), rather than being treated as
        a zero-latency sample or crashing.
        """
        observations = gpd.GeoDataFrame(
            [
                {
                    "target_hash": 0,
                    "geometry": ShapelyPoint(0, 0),
                    "satellite": "A",
                    "instrument": "I",
                    "start": pd.Timestamp("2022-06-01T10:00", tz="UTC"),
                    "epoch": pd.Timestamp("2022-06-01T10:01", tz="UTC"),
                    "end": pd.Timestamp("2022-06-01T10:02", tz="UTC"),
                    "platform_alt": 45.0,
                    "platform_az": 90.0,
                },
                {
                    "target_hash": 0,
                    "geometry": ShapelyPoint(0, 0),
                    "satellite": "A",
                    "instrument": "I",
                    "start": pd.Timestamp("2022-06-01T20:00", tz="UTC"),
                    "epoch": pd.Timestamp("2022-06-01T20:01", tz="UTC"),
                    "end": pd.Timestamp("2022-06-01T20:02", tz="UTC"),
                    "platform_alt": 30.0,
                    "platform_az": 100.0,
                },
            ],
            crs="EPSG:4326",
        )
        downlinks = gpd.GeoDataFrame(
            [
                {
                    "ground_station": "S1",
                    "geometry": ShapelyPoint(1, 1),
                    "satellite": "A",
                    "start": pd.Timestamp("2022-06-01T00:00", tz="UTC"),
                    "epoch": pd.Timestamp("2022-06-01T00:01", tz="UTC"),
                    "end": pd.Timestamp("2022-06-01T00:02", tz="UTC"),
                }
            ],
            crs="EPSG:4326",
        )
        latencies = compute_latencies(observations, downlinks)
        self.assertTrue(latencies.latency.isna().all())
        result = reduce_latencies(latencies)
        self.assertEqual(len(result.index), 1)
        self.assertEqual(result.iloc[0].samples, 2)
        self.assertTrue(pd.isna(result.iloc[0].latency))

    @staticmethod
    def _make_observation(target_hash, start, epoch, end):
        """
        Build a synthetic observation record for satellite "A" (times are
        minutes after 2022-06-01T00:00Z).
        """
        t_0 = pd.Timestamp("2022-06-01T00:00", tz="UTC")
        return {
            "target_hash": target_hash,
            "geometry": ShapelyPoint(0, 0),
            "satellite": "A",
            "instrument": "I",
            "start": t_0 + pd.Timedelta(minutes=start),
            "epoch": t_0 + pd.Timedelta(minutes=epoch),
            "end": t_0 + pd.Timedelta(minutes=end),
            "platform_alt": 45.0,
            "platform_az": 90.0,
        }

    @staticmethod
    def _make_downlink(station, start, end):
        """
        Build a synthetic downlink record for satellite "A" (times are
        minutes after 2022-06-01T00:00Z).
        """
        t_0 = pd.Timestamp("2022-06-01T00:00", tz="UTC")
        return {
            "ground_station": station,
            "geometry": ShapelyPoint(1, 1),
            "satellite": "A",
            "start": t_0 + pd.Timedelta(minutes=start),
            "epoch": t_0 + pd.Timedelta(minutes=(start + end) / 2),
            "end": t_0 + pd.Timedelta(minutes=end),
        }

    def _synthetic_latencies(self, during_contact, downlinks=None, **options):
        """
        Compute latencies (in minutes, by target_hash) of three synthetic
        observations: one before, one during, and one partly during a
        downlink from 10 to 20 minutes, which is followed by a downlink from
        100 to 110 minutes.
        """
        observations = gpd.GeoDataFrame(
            [
                self._make_observation(0, 2, 3, 4),
                self._make_observation(1, 12, 13, 14),
                self._make_observation(2, 6, 8, 11),
            ],
            crs="EPSG:4326",
        )
        if downlinks is None:
            downlinks = [
                self._make_downlink("S1", 10, 20),
                self._make_downlink("S2", 100, 110),
            ]
        latencies = compute_latencies(
            observations,
            gpd.GeoDataFrame(downlinks, crs="EPSG:4326"),
            during_contact=during_contact,
            **options,
        ).set_index("target_hash")
        return latencies.latency.dt.total_seconds() / 60, latencies.ground_station

    def test_compute_latencies_of_other_platforms(self):
        """
        Test that the observations of other platforms than satellites are kept
        without a downlink, named in the columns of their kinds, whatever the
        dtypes of the satellite columns.
        """
        satellite = self._make_observation("0", 0, 1, 2)
        aircraft = {**self._make_observation("1", 0, 1, 2), "aircraft": "P-3"}
        del aircraft["satellite"]
        downlinks = gpd.GeoDataFrame(
            [self._make_downlink("G", 10, 20)], crs="EPSG:4326"
        )
        downlinks["satellite"] = downlinks["satellite"].astype("str")
        mixed = gpd.GeoDataFrame([satellite, aircraft], crs="EPSG:4326")
        latencies = compute_latencies(mixed, downlinks)
        self.assertIn("aircraft", latencies.columns)
        flown = latencies[latencies["aircraft"].notna()].iloc[0]
        self.assertEqual(flown["aircraft"], "P-3")
        self.assertTrue(pd.isna(flown["latency"]))
        self.assertTrue(pd.isna(flown["ground_station"]))
        orbited = latencies[latencies["satellite"].notna()].iloc[0]
        self.assertEqual(orbited["latency"], pd.Timedelta(minutes=14))
        # without a satellite column, or with one of only missing names
        alone = compute_latencies(
            gpd.GeoDataFrame([aircraft], crs="EPSG:4326"), downlinks
        )
        self.assertListEqual(list(alone["aircraft"]), ["P-3"])
        self.assertNotIn("satellite", alone.columns)
        self.assertTrue(alone["latency"].isna().all())
        missing = mixed.assign(satellite=pd.Series([None, None], dtype=object))
        self.assertTrue(compute_latencies(missing, downlinks)["latency"].isna().all())
        # without any downlinks, and with the columns of the observations
        # whether empty or not (here, without the platform's angles)
        aircraft = {
            key: value
            for key, value in aircraft.items()
            if key not in ("platform_alt", "platform_az")
        }
        none = compute_latencies(
            gpd.GeoDataFrame([aircraft], crs="EPSG:4326"), downlinks.iloc[:0]
        )
        self.assertListEqual(list(none["aircraft"]), ["P-3"])
        empty = compute_latencies(
            gpd.GeoDataFrame([aircraft], crs="EPSG:4326").iloc[:0], downlinks
        )
        self.assertListEqual(list(empty.columns), list(none.columns))
        self.assertNotIn("platform_alt", empty.columns)

    def test_compute_latencies_during_contact_next(self):
        """
        Test that an observation that ends during a downlink waits for the
        midpoint of the next downlink with the "next" option.
        """
        latency, station = self._synthetic_latencies("next")
        self.assertEqual(latency[0], 15 - 3)
        self.assertEqual(latency[1], 105 - 13)
        self.assertEqual(latency[2], 105 - 8)
        self.assertEqual(list(station), ["S1", "S2", "S2"])

    def test_compute_latencies_during_contact_end(self):
        """
        Test that an observation that ends during a downlink is downlinked
        at its end with the "end" option (the default).
        """
        latency, station = self._synthetic_latencies("end")
        self.assertEqual(latency[0], 15 - 3)
        self.assertEqual(latency[1], 20 - 13)
        self.assertEqual(latency[2], 20 - 8)
        self.assertEqual(list(station), ["S1", "S1", "S1"])

    def test_compute_latencies_during_contact_immediate(self):
        """
        Test that an observation that ends during a downlink is downlinked
        at the later of its epoch and the downlink start with the
        "immediate" option.
        """
        latency, station = self._synthetic_latencies("immediate")
        self.assertEqual(latency[0], 15 - 3)
        self.assertEqual(latency[1], 0)
        self.assertEqual(latency[2], 10 - 8)
        self.assertEqual(list(station), ["S1", "S1", "S1"])

    def test_compute_latencies_during_contact_earliest_downlink(self):
        """
        Test that an observation that ends during a long downlink is
        downlinked at the midpoint of a shorter downlink at another station
        that starts after it and ends first.
        """
        latency, station = self._synthetic_latencies(
            "end",
            [
                self._make_downlink("S1", 10, 60),
                self._make_downlink("S2", 15, 25),
                self._make_downlink("S3", 100, 110),
            ],
        )
        self.assertEqual(latency[1], 20 - 13)
        self.assertEqual(station[1], "S2")
        self.assertEqual(latency[2], 20 - 8)
        self.assertEqual(station[2], "S2")

    def test_compute_latencies_overlapping_contacts(self):
        """
        Test that an observation that ends during a long contact (such as with
        a relay) is downlinked by it when another contact that has not started
        ends first, with the relay of the contact.
        """
        observations = gpd.GeoDataFrame(
            [self._make_observation(1, 12, 12, 13)], crs="EPSG:4326"
        )
        relay = {**self._make_downlink(None, 10, 60), "relay": "R"}
        station = {**self._make_downlink("S2", 15, 25), "relay": None}
        downlinks = gpd.GeoDataFrame([relay, station], crs="EPSG:4326")
        immediate = compute_latencies(observations, downlinks, "immediate")
        self.assertEqual(immediate.latency.iloc[0], pd.Timedelta(0))
        self.assertEqual(immediate.relay.iloc[0], "R")
        # at the end of the contact, the station's midpoint is earlier
        end = compute_latencies(observations, downlinks, "end")
        self.assertEqual(end.latency.iloc[0], pd.Timedelta(minutes=20 - 12))
        self.assertEqual(end.ground_station.iloc[0], "S2")
        self.assertTrue(pd.isna(end.relay.iloc[0]))

    def test_compute_latencies_keep(self):
        """
        Test that the observations' other columns are kept, as named or
        every one, with their observations.
        """
        observations = gpd.GeoDataFrame(
            [
                {**self._make_observation(0, 2, 3, 4), "request": "a"},
                {**self._make_observation(1, 12, 13, 14), "request": "b"},
                {**self._make_observation(2, 6, 8, 11), "request": "c"},
            ],
            crs="EPSG:4326",
        )
        downlinks = gpd.GeoDataFrame(
            [self._make_downlink("S1", 10, 20)], crs="EPSG:4326"
        )
        plain = compute_latencies(observations, downlinks)
        kept = compute_latencies(observations, downlinks, keep=["request", "end"])
        self.assertListEqual(list(kept.columns), [*plain.columns, "request", "end"])
        pd.testing.assert_frame_equal(kept[plain.columns], plain)
        by_target = kept.set_index("target_hash")
        self.assertListEqual(list(by_target.loc[[0, 1, 2], "request"]), ["a", "b", "c"])
        pd.testing.assert_series_equal(
            by_target.loc[[0, 1, 2], "end"],
            observations.set_index("target_hash")["end"],
            check_freq=False,
        )
        every = compute_latencies(observations, downlinks, keep=True)
        self.assertListEqual(
            list(every.columns), [*plain.columns, "start", "end", "request"]
        )
        empty = compute_latencies(observations.iloc[:0], downlinks, keep="request")
        self.assertListEqual(list(empty.columns), [*plain.columns, "request"])
        with self.assertRaises(ValueError):
            compute_latencies(observations, downlinks, keep=["missing"])
        with self.assertRaises(ValueError):
            compute_latencies(observations, downlinks, keep=["latency"])

    def test_summarize_contacts(self):
        """
        Test the number, minutes, and longest gaps of contacts by station,
        by satellite (whose contacts overlap), and in all.
        """
        t_0 = pd.Timestamp("2022-06-01T00:00", tz="UTC")
        rows = [
            ("S1", "A", 10, 20),
            ("S2", "A", 15, 25),
            ("S1", "B", 100, 130),
            ("S2", "A", 1430, 1450),  # (partly after the end of the day)
        ]
        contacts = pd.DataFrame(
            {
                "ground_station": [r[0] for r in rows],
                "satellite": [r[1] for r in rows],
                "start": [t_0 + pd.Timedelta(minutes=r[2]) for r in rows],
                "end": [t_0 + pd.Timedelta(minutes=r[3]) for r in rows],
            }
        )
        end = t_0 + pd.Timedelta(days=1)
        stations = summarize_contacts(contacts, t_0, end)
        self.assertListEqual(list(stations.index), ["S1", "S2"])
        self.assertListEqual(list(stations.contacts), [2, 2])
        self.assertListEqual(list(stations.minutes), [40.0, 20.0])
        self.assertEqual(stations.loc["S1", "mean_minutes"], 20.0)
        self.assertEqual(stations.loc["S1", "longest_gap"], pd.Timedelta(minutes=1310))
        self.assertEqual(stations.loc["S2", "longest_gap"], pd.Timedelta(minutes=1405))
        satellites = summarize_contacts(contacts, t_0, end, by="satellite")
        # A's overlapping contacts leave gaps of 10, 1405, and 0 minutes
        self.assertEqual(satellites.loc["A", "minutes"], 30.0)
        self.assertEqual(satellites.loc["A", "longest_gap"], pd.Timedelta(minutes=1405))
        # the mean gap is of the gaps between contacts (not at the edges)
        self.assertEqual(stations.loc["S1", "mean_gap"], pd.Timedelta(minutes=80))
        self.assertEqual(satellites.loc["A", "mean_gap"], pd.Timedelta(minutes=1405))
        self.assertTrue(pd.isna(satellites.loc["B", "mean_gap"]))
        pairs = summarize_contacts(
            contacts, t_0, end, by=["ground_station", "satellite"]
        )
        self.assertEqual(pairs.loc[("S2", "A"), "contacts"], 2)
        overall = summarize_contacts(
            contacts, t_0, t_0 + pd.Timedelta(hours=12), by=None
        )
        self.assertEqual(overall.loc[0, "contacts"], 3)
        self.assertEqual(overall.loc[0, "contacts_per_day"], 6)
        self.assertEqual(overall.loc[0, "minutes_per_day"], 2 * 50)
        self.assertEqual(overall.loc[0, "longest_gap"], pd.Timedelta(minutes=590))
        self.assertTrue(summarize_contacts(contacts.iloc[:0], t_0, end).empty)
        with self.assertRaises(ValueError):
            summarize_contacts(contacts, end, t_0)
        with self.assertRaises(ValueError):
            summarize_contacts(contacts, t_0, end, by="relay")

    def test_summarize_contacts_types(self):
        """
        Test that the gaps are durations whatever the contacts: with a
        single one of each group (without gaps between them), or none.
        """
        t_0 = pd.Timestamp("2022-06-01T00:00", tz="UTC")
        end = t_0 + pd.Timedelta(days=1)
        starts = [t_0 + pd.Timedelta(hours=k) for k in (1, 5, 9)]
        contacts = pd.DataFrame(
            {
                "ground_station": ["S1", "S2", "S1"],
                "satellite": ["A", "A", "A"],
                "start": starts,
                "end": [start + pd.Timedelta(minutes=10) for start in starts],
            }
        )
        several = summarize_contacts(contacts, t_0, end)
        for by in ("ground_station", ["ground_station", "satellite"], None):
            for count in (0, 1, 2):
                with self.subTest(by=by, count=count):
                    summary = summarize_contacts(contacts[:count], t_0, end, by=by)
                    self.assertListEqual(list(summary.dtypes), list(several.dtypes))
        single = summarize_contacts(contacts[:2], t_0, end)
        self.assertEqual(len(single), 2)
        self.assertTrue(single["mean_gap"].isna().all())
        self.assertFalse((single["mean_gap"] > pd.Timedelta(hours=1)).any())

    def test_collect_contact_gaps(self):
        """
        Test the gaps of contacts by group, which may overlap, with those at
        the edges of the period marked.
        """
        t_0 = pd.Timestamp("2022-06-01T00:00", tz="UTC")
        rows = [("S1", "A", 10, 20), ("S2", "A", 15, 25), ("S2", "A", 60, 90)]
        contacts = pd.DataFrame(
            {
                "ground_station": [r[0] for r in rows],
                "satellite": [r[1] for r in rows],
                "start": [t_0 + pd.Timedelta(minutes=r[2]) for r in rows],
                "end": [t_0 + pd.Timedelta(minutes=r[3]) for r in rows],
            }
        )
        end = t_0 + pd.Timedelta(hours=2)
        gaps = collect_contact_gaps(contacts, t_0, end, by="satellite")
        self.assertListEqual(
            list(gaps.columns), ["satellite", "start", "end", "duration", "edge"]
        )
        self.assertListEqual(
            list(gaps.duration), [pd.Timedelta(minutes=m) for m in (10, 35, 30)]
        )
        self.assertListEqual(list(gaps.edge), [True, False, True])
        stations = collect_contact_gaps(contacts, t_0, end)
        self.assertListEqual(
            list(stations.ground_station), ["S1", "S1", "S2", "S2", "S2"]
        )
        # a contact to the end of the period leaves no gap there
        whole = collect_contact_gaps(
            contacts, t_0, t_0 + pd.Timedelta(minutes=90), by=None
        )
        self.assertListEqual(list(whole.edge), [True, False])
        # without contacts, the period is a gap (of no group, if grouped)
        none = collect_contact_gaps(contacts.iloc[:0], t_0, end, by=None)
        self.assertEqual(none.duration.iloc[0], pd.Timedelta(hours=2))
        self.assertTrue(collect_contact_gaps(contacts.iloc[:0], t_0, end).empty)

    def test_compute_latencies_processing(self):
        """
        Test that a processing time is added to every latency (whatever the
        downlink), that an observation without a downlink keeps an undefined
        latency, and that a negative processing time raises a ValueError.
        """
        for during_contact in ["next", "end", "immediate"]:
            latency, station = self._synthetic_latencies(during_contact)
            processed, processed_station = self._synthetic_latencies(
                during_contact, processing=timedelta(minutes=5)
            )
            self.assertTrue((processed - latency == 5).all())
            self.assertEqual(list(processed_station), list(station))
        observations = gpd.GeoDataFrame(
            [
                self._make_observation(0, 2, 3, 4),
                self._make_observation(1, 200, 201, 202),
            ],
            crs="EPSG:4326",
        )
        downlinks = gpd.GeoDataFrame(
            [self._make_downlink("S1", 10, 20)], crs="EPSG:4326"
        )
        latencies = compute_latencies(
            observations, downlinks, processing=timedelta(minutes=5)
        ).set_index("target_hash")
        self.assertEqual(latencies.latency[0], pd.Timedelta(minutes=15 - 3 + 5))
        # (the downlink's time, without the processing)
        self.assertEqual(
            latencies.downlinked[0], pd.Timestamp("2022-06-01T00:15", tz="UTC")
        )
        self.assertTrue(pd.isna(latencies.latency[1]))
        with self.assertRaisesRegex(ValueError, "processing"):
            compute_latencies(observations, downlinks, processing=timedelta(minutes=-1))

    def test_compute_latencies_during_contact_by_satellite(self):
        """
        Test that each satellite's observations are downlinked by its own
        during_contact option, as with that option alone, that the
        observations of other platforms need none, and that a satellite
        without an option, or an unknown option, raises a ValueError.
        """
        observations = [
            self._make_observation(0, 2, 3, 4),
            self._make_observation(1, 12, 13, 14),
            self._make_observation(2, 6, 8, 11),
        ]
        downlinks = [
            self._make_downlink("S1", 10, 20),
            self._make_downlink("S2", 100, 110),
        ]
        both = gpd.GeoDataFrame(
            [
                *observations,
                *(
                    {**o, "target_hash": o["target_hash"] + 3, "satellite": "B"}
                    for o in observations
                ),
            ],
            crs="EPSG:4326",
        )
        contacts = gpd.GeoDataFrame(
            [*downlinks, *({**d, "satellite": "B"} for d in downlinks)],
            crs="EPSG:4326",
        )
        latencies = compute_latencies(
            both, contacts, {"A": "next", "B": "immediate", "C": "end"}
        ).set_index("target_hash")
        minutes = latencies.latency.dt.total_seconds() / 60
        for satellite, option, offset in [("A", "next", 0), ("B", "immediate", 3)]:
            latency, station = self._synthetic_latencies(option)
            for target in range(3):
                self.assertEqual(minutes[target + offset], latency[target])
                self.assertEqual(
                    latencies.ground_station[target + offset], station[target]
                )
                self.assertEqual(latencies.satellite[target + offset], satellite)
        # (the observations of other platforms are kept without a downlink)
        aircraft = {**observations[0], "target_hash": 9, "aircraft": "P-3"}
        del aircraft["satellite"]
        mixed = gpd.GeoDataFrame([observations[1], aircraft], crs="EPSG:4326")
        latencies = compute_latencies(mixed, contacts, {"A": "immediate"}).set_index(
            "target_hash"
        )
        self.assertEqual(latencies.latency[1], pd.Timedelta(0))
        self.assertTrue(pd.isna(latencies.latency[9]))
        alone = gpd.GeoDataFrame([aircraft], crs="EPSG:4326")
        self.assertTrue(compute_latencies(alone, contacts, {})["latency"].isna().all())
        with self.assertRaisesRegex(ValueError, "no option.*'B'"):
            compute_latencies(both, contacts, {"A": "next"})
        with self.assertRaisesRegex(ValueError, "of 'B'"):
            compute_latencies(both, contacts, {"A": "next", "B": "later"})

    def test_compute_latencies_during_contact_invalid(self):
        """
        Test that an unknown during_contact option raises a ValueError.
        """
        with self.assertRaises(ValueError):
            self._synthetic_latencies("later")

    def test_compute_latencies_during_contact_never_later(self):
        """
        Test that the "end" and "immediate" options never give a longer
        latency than the default for a realistic scenario.
        """
        start = datetime(2022, 6, 1, tzinfo=timezone.utc)
        end = datetime(2022, 6, 10, tzinfo=timezone.utc)
        observations = collect_observations(
            self.point, self.satellite, start, end, instrument_index=0
        )
        downlinks = collect_downlinks(self.stations, self.satellite, start, end)
        latency = {
            option: compute_latencies(observations, downlinks, option).latency
            for option in ("next", "end", "immediate")
        }
        self.assertTrue((latency["end"] <= latency["next"]).all())
        self.assertTrue((latency["immediate"] <= latency["end"]).all())
        self.assertTrue((latency["immediate"] >= pd.Timedelta(0)).all())

    @staticmethod
    def _make_cell(cell_id, min_lon, min_lat, max_lon, max_lat):
        """
        Build a synthetic cell record matching the schema expected by
        `grid_latencies` (a `cell_id` plus a polygon `geometry`).
        """
        return {"cell_id": cell_id, "geometry": box(min_lon, min_lat, max_lon, max_lat)}

    @staticmethod
    def _make_reduced_latency(target_hash, lon, lat, latency_seconds, samples):
        """
        Build a synthetic reduced-latency record (matching
        `reduce_latencies`'s output schema) for direct, deterministic
        control over `grid_latencies` inputs.
        """
        return {
            "target_hash": target_hash,
            "geometry": ShapelyPoint(lon, lat),
            "latency": pd.Timedelta(seconds=latency_seconds),
            "samples": samples,
        }

    def test_reduce_latencies_targets(self):
        """
        Test that, with targets, every target is reduced in their order: an
        unobserved target with no samples and an undefined latency.
        """
        latencies = gpd.GeoDataFrame(
            [
                {
                    "target_hash": hash_geometry(ShapelyPoint(0, 0)),
                    "geometry": ShapelyPoint(0, 0),
                    "latency": pd.Timedelta(minutes=10),
                }
            ],
            crs="EPSG:4326",
        )
        targets = gpd.GeoSeries([ShapelyPoint(5, 5), ShapelyPoint(0, 0)])
        reduced = reduce_latencies(latencies, targets=targets)
        self.assertListEqual(list(reduced.samples), [0, 1])
        self.assertTrue(pd.isna(reduced.latency.iloc[0]))
        self.assertEqual(reduced.latency.iloc[1], pd.Timedelta(minutes=10))

    def test_grid_latencies_cell_without_points(self):
        """
        Test that a cell with no points inside it is gridded with no samples
        and an undefined latency, and that points without a latency do not
        weigh on the mean of their cell.
        """
        cells = gpd.GeoDataFrame(
            [self._make_cell(0, 0, 0, 1, 1), self._make_cell(1, 2, 2, 3, 3)],
            crs="EPSG:4326",
        )
        reduced = gpd.GeoDataFrame(
            [
                self._make_reduced_latency("a", 0.5, 0.5, 600, 2),
                {**self._make_reduced_latency("b", 0.6, 0.6, 0, 3), "latency": pd.NaT},
            ],
            crs="EPSG:4326",
        )
        result = grid_latencies(reduced, cells)
        self.assertListEqual(list(result.cell_id), [0, 1])
        self.assertListEqual(list(result.samples), [5, 0])
        self.assertEqual(result.latency.iloc[0], pd.Timedelta(seconds=600))
        self.assertTrue(pd.isna(result.latency.iloc[1]))

    def test_grid_latencies_empty_reduced_latencies(self):
        """
        Test that an empty `reduced_latencies` yields every cell with zero
        samples and undefined latency, rather than an empty result.
        """
        cells = gpd.GeoDataFrame(
            [self._make_cell(0, 0, 0, 1, 1), self._make_cell(1, 2, 2, 3, 3)],
            crs="EPSG:4326",
        )
        reduced = gpd.GeoDataFrame(
            columns=["target_hash", "geometry", "latency", "samples"], crs="EPSG:4326"
        )
        result = grid_latencies(reduced, cells)
        self.assertEqual(len(result.index), 2)
        self.assertTrue((result.samples == 0).all())
        self.assertTrue(result.latency.isna().all())

    def test_grid_latencies_uses_weighted_arithmetic_mean(self):
        """
        Test that latency is combined across points in the same cell using
        a sample-weighted arithmetic mean (latency is a per-observation
        duration, unlike revisit, so no harmonic-mean treatment applies).
        """
        cells = gpd.GeoDataFrame([self._make_cell(0, 0, 0, 1, 1)], crs="EPSG:4326")
        reduced = gpd.GeoDataFrame(
            [
                self._make_reduced_latency(0, 0.4, 0.4, 5, 100),
                self._make_reduced_latency(1, 0.6, 0.6, 50, 10),
            ],
            crs="EPSG:4326",
        )
        result = grid_latencies(reduced, cells)
        self.assertEqual(len(result.index), 1)
        self.assertEqual(result.iloc[0].samples, 110)
        expected_latency = (5 * 100 + 50 * 10) / 110
        self.assertAlmostEqual(
            result.iloc[0].latency.total_seconds(), expected_latency, places=6
        )


class TestDownlinksOfSatellites(IssConstellationTestCase):
    """
    Unit tests for the downlinks of several satellites.
    """

    def test_satellites_equal_each_satellite(self):
        """
        Test that the downlinks of several satellites, computed together,
        equal those of each satellite, concatenated and sorted by start.
        """
        station = GroundStation(name="Wallops", latitude=37.9, longitude=-75.5)
        members = self.constellation.generate_members()
        start = datetime(2022, 6, 1, tzinfo=timezone.utc)
        end = start + timedelta(days=1)
        downlinks = collect_downlinks(station, members, start, end)
        expected = (
            pd.concat([collect_downlinks(station, m, start, end) for m in members])
            .sort_values("start")
            .reset_index(drop=True)
        )
        self.assertGreater(len(downlinks.index), 0)
        pd.testing.assert_frame_equal(downlinks, expected)


def _minutes(value: float) -> pd.Timestamp:
    """A time (minutes after 2022-06-01T00:00Z)."""
    return pd.Timestamp("2022-06-01T00:00", tz="UTC") + pd.Timedelta(minutes=value)


class TestCrosslinkLatencies(unittest.TestCase):
    """
    Unit tests for the latencies of data routed through crosslinks.
    """

    @staticmethod
    def _observation(satellite: str, epoch: float, end: float | None = None) -> dict:
        """An observation of a satellite (times in minutes)."""
        return {
            "target_hash": "0",
            "geometry": ShapelyPoint(0, 0),
            "satellite": satellite,
            "instrument": "I",
            "epoch": _minutes(epoch),
            "end": _minutes(epoch if end is None else end),
        }

    @staticmethod
    def _crosslinks(rows: list[tuple[str, str, float, float]]) -> pd.DataFrame:
        """Crosslinks of pairs of satellites (times in minutes)."""
        return pd.DataFrame(
            {
                "satellite": [row[0] for row in rows],
                "crosslink_satellite": [row[1] for row in rows],
                "start": [_minutes(row[2]) for row in rows],
                "end": [_minutes(row[3]) for row in rows],
            }
        )

    def setUp(self):
        # only satellite C downlinks, from 30 to 40 minutes (at its start)
        self.downlinks = gpd.GeoDataFrame(
            [
                {
                    "ground_station": "G",
                    "geometry": ShapelyPoint(1, 1),
                    "satellite": "C",
                    "start": _minutes(30),
                    "epoch": _minutes(30),
                    "end": _minutes(40),
                },
                {
                    "ground_station": "G",
                    "geometry": ShapelyPoint(1, 1),
                    "satellite": "A",
                    "start": _minutes(100),
                    "epoch": _minutes(100),
                    "end": _minutes(110),
                },
            ],
            crs="EPSG:4326",
        )
        self.observations = gpd.GeoDataFrame(
            [self._observation("A", 0)], crs="EPSG:4326"
        )

    def _latency(self, crosslinks, during_contact="immediate", **times):
        """The latency (minutes), downlink satellite, and hops of satellite A's observation."""
        latencies = compute_latencies(
            self.observations,
            self.downlinks,
            during_contact,
            crosslinks=crosslinks,
            **{key: timedelta(minutes=value) for key, value in times.items()},
        )
        row = latencies.iloc[0]
        return row.latency.total_seconds() / 60, row.downlink_satellite, row.hops

    def test_routes_through_crosslinks(self):
        """
        Test that data waits for each crosslink, which takes the crosslink
        and buffer times, and is downlinked by the satellite it reaches.
        """
        crosslinks = self._crosslinks([("B", "A", 0, 10), ("B", "C", 15, 25)])
        self.assertEqual(self._latency(crosslinks), (30, "C", 2))
        # A sends at 2 (after processing), B receives it at 5 (ready at 6)
        # and sends it at 15 (when its crosslink with C starts), so C has it
        # ready at 19, and downlinks it at 30 (when its contact starts)
        self.assertEqual(
            self._latency(
                crosslinks, onboard_processing=2, crosslink_time=3, buffer_time=1
            ),
            (30, "C", 2),
        )
        # a crosslink shorter than the crosslink time is not used
        self.assertEqual(self._latency(crosslinks, crosslink_time=11), (100, "A", 0))
        # data that reaches C during its contact is downlinked as it is ready
        late = self._crosslinks([("A", "B", 0, 10), ("B", "C", 32, 35)])
        self.assertEqual(self._latency(late, crosslink_time=1), (33, "C", 2))
        # or at the end of the contact (stored data is played back first)
        self.assertEqual(self._latency(late, "end", crosslink_time=1), (40, "C", 2))

    def test_earliest_route_with_fewest_hops(self):
        """
        Test that data takes the earliest route, and of routes that arrive
        together, the one of the fewest crosslinks.
        """
        crosslinks = self._crosslinks(
            [("A", "B", 0, 50), ("B", "C", 0, 50), ("A", "C", 0, 50)]
        )
        self.assertEqual(self._latency(crosslinks), (30, "C", 1))
        # a route that reaches C later, by fewer crosslinks, downlinks as early
        later = self._crosslinks(
            [("A", "B", 0, 50), ("B", "C", 0, 50), ("A", "C", 3, 50)]
        )
        self.assertEqual(self._latency(later), (30, "C", 1))
        # as does one that reaches a satellite D later, by fewer crosslinks,
        # before D's crosslink with C
        relayed = self._crosslinks(
            [
                ("A", "B", 0, 50),
                ("B", "D", 0, 50),
                ("A", "D", 3, 50),
                ("D", "C", 20, 25),
            ]
        )
        self.assertEqual(self._latency(relayed), (30, "C", 2))
        # (without the crosslinks of satellite C, directly)
        self.assertEqual(
            self._latency(crosslinks[crosslinks.satellite == "B"]), (100, "A", 0)
        )

    def test_options_of_satellites(self):
        """
        Test that each satellite's option downlinks the data that reaches it,
        that a mapping need not name a satellite without downlinks (which only
        forwards the data), and that it must name those with downlinks.
        """
        late = self._crosslinks([("A", "B", 0, 10), ("B", "C", 32, 35)])
        for options, expected in [
            ({"A": "end", "C": "immediate"}, 33),
            ({"A": "immediate", "C": "end"}, 40),
        ]:
            self.assertEqual(
                self._latency(late, options, crosslink_time=1), (expected, "C", 2)
            )
        with self.assertRaisesRegex(ValueError, "'C'"):
            self._latency(late, {"A": "end"}, crosslink_time=1)

    def test_options_of_sources(self):
        """
        Test that a mapping need not name an observing satellite without
        downlinks, which only routes its data.
        """
        self.observations = gpd.GeoDataFrame(
            [self._observation("B", 0)], crs="EPSG:4326"
        )
        latencies = compute_latencies(
            self.observations,
            self.downlinks,
            {"A": "end", "C": "immediate"},
            crosslinks=self._crosslinks([("B", "C", 0, 10)]),
        )
        self.assertEqual(
            (latencies.latency.iloc[0], latencies.downlink_satellite.iloc[0]),
            (pd.Timedelta(minutes=30), "C"),
        )

    def test_routing_in_chunks(self):
        """
        Test that data routed in chunks (to bound memory) is routed as at
        once.
        """
        self.observations = gpd.GeoDataFrame(
            [self._observation(name, t) for name in "AB" for t in (0, 5, 20, 31)],
            crs="EPSG:4326",
        )
        crosslinks = self._crosslinks(
            [("A", "B", 0, 10), ("B", "C", 15, 25), ("A", "C", 32, 36)]
        )
        whole = compute_latencies(
            self.observations, self.downlinks, "immediate", crosslinks=crosslinks
        )
        with unittest.mock.patch.object(routes_module, "_ROUTED_CELLS", 3):
            chunked = compute_latencies(
                self.observations, self.downlinks, "immediate", crosslinks=crosslinks
            )
        pd.testing.assert_frame_equal(chunked, whole)

    def test_pruned_routes(self):
        """
        Test that routes skipped (as they could not deliver data sooner than
        a downlink found) do not change the latencies, by any option.
        """
        self.observations = gpd.GeoDataFrame(
            [self._observation(name, t) for name in "AB" for t in (0, 5, 20, 31, 95)],
            crs="EPSG:4326",
        )
        crosslinks = self._crosslinks(
            [("A", "B", 0, 10), ("B", "C", 15, 25), ("A", "C", 32, 36)]
        )
        never = np.iinfo(np.int64).min
        route = downlinks_module.route_data
        for option in ["end", "next", "immediate", {"A": "next", "C": "end"}]:
            pruned = compute_latencies(
                self.observations, self.downlinks, option, crosslinks=crosslinks
            )
            with (
                unittest.mock.patch.object(
                    downlinks_module,
                    "_get_contact_bounds",
                    lambda names, downlinks: lambda h, t: np.full(len(t), never),
                ),
                unittest.mock.patch.object(
                    downlinks_module,
                    "route_data",
                    lambda *a, deadline=None, **k: route(*a, **k),
                ),
            ):
                full = compute_latencies(
                    self.observations, self.downlinks, option, crosslinks=crosslinks
                )
            pd.testing.assert_frame_equal(pruned, full)

    def test_shared_routes(self):
        """
        Test that observations of a satellite at the same time (such as of
        several targets) share their route, and others take their own.
        """
        self.observations = gpd.GeoDataFrame(
            [
                self._observation("A", 0),
                self._observation("A", 0),
                self._observation("A", 20),
            ],
            crs="EPSG:4326",
        )
        latencies = compute_latencies(
            self.observations,
            self.downlinks,
            "immediate",
            crosslinks=self._crosslinks([("A", "B", 0, 10), ("B", "C", 15, 25)]),
        )
        self.assertListEqual(
            list(latencies.latency.dt.total_seconds() / 60), [30, 30, 80]
        )
        self.assertListEqual(list(latencies.downlink_satellite), ["C", "C", "A"])
        self.assertListEqual(list(latencies.hops), [2, 2, 0])

    def test_onboard_processing(self):
        """
        Test that the processing time delays the downlink of data, without
        crosslinks, and that the latencies have no columns of routes.
        """
        latencies = compute_latencies(
            self.observations,
            self.downlinks,
            "immediate",
            onboard_processing=timedelta(minutes=105),
        )
        self.assertEqual(latencies.latency.iloc[0], pd.Timedelta(minutes=105))
        self.assertNotIn("hops", latencies.columns)
        unchanged = compute_latencies(self.observations, self.downlinks, "immediate")
        self.assertEqual(unchanged.latency.iloc[0], pd.Timedelta(minutes=100))

    def test_windows(self):
        """
        Test that crosslink windows long enough for the crosslink time are
        kept in both directions, with overlapping windows of a pair merged
        before those too short are dropped.
        """
        windows = get_crosslink_windows(
            self._crosslinks(
                [
                    ("A", "B", 20, 30),
                    ("B", "A", 0, 10),
                    ("A", "B", 5, 12),
                    ("A", "C", 0, 1),
                    # (each shorter than the crosslink time, together not)
                    ("A", "C", 40, 41),
                    ("C", "A", 40.5, 42),
                ]
            ),
            timedelta(minutes=2),
        )
        links = {
            (u, v): [(int(a), int(b)) for a, b in zip(starts, ends)]
            for u, v, starts, ends in windows.links
        }
        expected = [
            tuple(pd.Timestamp(_minutes(m)).value for m in window)
            for window in [(0, 12), (20, 30)]
        ]
        a, b, c = windows.index["A"], windows.index["B"], windows.index["C"]
        joined = [(_minutes(40).value, _minutes(42).value)]
        self.assertEqual(
            links,
            {(a, b): expected, (b, a): expected, (a, c): joined, (c, a): joined},
        )

    def test_without_downlink(self):
        """
        Test that an observation without a downlink, or of a satellite
        without crosslinks, has no downlink satellite or hops, and that
        empty observations have the columns of routes.
        """
        crosslinks = self._crosslinks([("B", "C", 0, 10)])
        observations = gpd.GeoDataFrame(
            [self._observation("A", 0), self._observation("C", 50)],
            crs="EPSG:4326",
        )
        latencies = compute_latencies(
            observations, self.downlinks, crosslinks=crosslinks
        )
        self.assertEqual(latencies.downlink_satellite.iloc[0], "A")
        self.assertEqual(latencies.hops.iloc[0], 0)
        self.assertTrue(pd.isna(latencies.downlink_satellite.iloc[1]))
        self.assertTrue(pd.isna(latencies.hops.iloc[1]))
        self.assertTrue(pd.isna(latencies.latency.iloc[1]))
        empty = compute_latencies(
            observations.iloc[:0], self.downlinks, crosslinks=crosslinks
        )
        self.assertListEqual(list(empty.columns), list(latencies.columns))
        self.assertIn("downlink_satellite", empty.columns)

    def test_invalid_times(self):
        """
        Test that negative times raise errors, as do crosslinks without
        their columns.
        """
        with self.assertRaises(ValueError):
            compute_latencies(
                self.observations,
                self.downlinks,
                onboard_processing=timedelta(minutes=-1),
            )
        with self.assertRaises(ValueError):
            compute_latencies(
                self.observations,
                self.downlinks,
                crosslinks=pd.DataFrame({"satellite": ["A"]}),
            )


class TestCollectCrosslinks(unittest.TestCase):
    """
    Unit tests for collecting crosslinks.
    """

    @classmethod
    def setUpClass(cls):
        cls.start = datetime(2023, 1, 1, tzinfo=timezone.utc)
        cls.end = cls.start + timedelta(hours=2)
        cls.constellation = WalkerConstellation(
            name="W",
            orbit=CircularOrbit(altitude=700e3, inclination=98, epoch=cls.start),
            number_satellites=24,
            number_planes=3,
            relative_spacing=1,
            configuration=WalkerConfiguration.DELTA,
        )
        cls.satellites = cls.constellation.generate_members()

    def test_planes(self):
        """
        Test that each satellite of a ring of eight in a plane has a
        crosslink with its two neighbors (above 50 km) through the period,
        and that crosslinks between planes are those of other pairs.
        """
        kwargs = {"min_grazing_altitude": 50e3}
        intra = collect_crosslinks(
            self.satellites, self.start, self.end, links="intra-plane", **kwargs
        )
        self.assertEqual(len(intra), 24)
        self.assertTrue((intra.start == self.start).all())
        self.assertTrue((intra.end == self.end).all())
        names = [satellite.name for satellite in self.satellites]
        for u, v in zip(intra.satellite, intra.crosslink_satellite):
            i, j = names.index(u), names.index(v)
            self.assertEqual(i // 8, j // 8)
            self.assertIn((j - i) % 8, (1, 7))
        inter = collect_crosslinks(
            self.satellites, self.start, self.end, links="inter-plane", **kwargs
        )
        every = collect_crosslinks(self.satellites, self.start, self.end, **kwargs)
        self.assertEqual(len(intra) + len(inter), len(every))
        for u, v in zip(inter.satellite, inter.crosslink_satellite):
            self.assertNotEqual(names.index(u) // 8, names.index(v) // 8)
        self.assertListEqual(
            list(every.columns),
            ["satellite", "crosslink_satellite", "geometry", "start", "epoch", "end"],
        )
        # (none of a ring of eight at 700 km grazes above 200 km)
        self.assertEqual(
            len(
                collect_crosslinks(
                    self.satellites,
                    self.start,
                    self.end,
                    links="intra-plane",
                    min_grazing_altitude=200e3,
                )
            ),
            0,
        )

    def test_pairs(self):
        """
        Test that crosslinks are limited to given pairs (in either order), such
        as those of a Walker constellation's grid, of which those within
        planes are the ring of each plane's neighbors.
        """
        kwargs = {"min_grazing_altitude": 50e3}
        grid = get_grid_links(self.constellation)
        names = [satellite.name for satellite in self.satellites]
        linked = collect_crosslinks(
            self.satellites, self.start, self.end, pairs=grid[:, ::-1], **kwargs
        )
        found = {
            tuple(sorted((names.index(u), names.index(v))))
            for u, v in zip(linked.satellite, linked.crosslink_satellite)
        }
        self.assertTrue(found <= {tuple(pair) for pair in grid})
        # (the rings of the planes, and links between them)
        self.assertGreater(len(found), 24)
        within = collect_crosslinks(
            self.satellites,
            self.start,
            self.end,
            links="intra-plane",
            pairs=get_grid_links(self.constellation, cross_plane=False),
            **kwargs,
        )
        ring = collect_crosslinks(
            self.satellites, self.start, self.end, links="intra-plane", **kwargs
        )
        pd.testing.assert_frame_equal(within, ring)
        self.assertEqual(
            len(collect_crosslinks(self.satellites, self.start, self.end, pairs=[])),
            0,
        )
        for pairs in ([[0, 0]], [[0, 24]], [[0, 1], [1, 0]]):
            with self.assertRaises(ValueError):
                collect_crosslinks(self.satellites, self.start, self.end, pairs=pairs)

    def test_invalid(self):
        """
        Test that invalid links, tolerances, and repeated names raise errors.
        """
        with self.assertRaises(ValueError):
            collect_crosslinks(self.satellites, self.start, self.end, links="ring")
        with self.assertRaises(ValueError):
            collect_crosslinks(
                self.satellites, self.start, self.end, plane_tolerance=-1
            )
        with self.assertRaises(ValueError):
            collect_crosslinks(
                [self.satellites[0], self.satellites[0]], self.start, self.end
            )


class TestMissingEnds(IssConstellationTestCase):
    """
    Unit tests for the latencies of observations without an end.
    """

    def test_missing_end(self):
        """
        Test that an observation without an end has no downlink, and that the
        others have theirs.
        """
        start = pd.Timestamp("2022-06-01", tz="UTC")
        hour = pd.Timedelta(hours=1)
        downlinks = gpd.GeoDataFrame(
            {
                "ground_station": ["g"],
                "satellite": ["A"],
                "start": [start + 2 * hour],
                "epoch": [start + 2.1 * hour],
                "end": [start + 2.2 * hour],
            },
            geometry=[ShapelyPoint(0, 0)],
            crs="EPSG:4326",
        )
        observations = gpd.GeoDataFrame(
            {
                "target_hash": ["a", "b", "c"],
                "satellite": ["A", "A", "A"],
                "instrument": ["i", "i", "i"],
                "epoch": [start, pd.NaT, start + hour],
                "end": [start, pd.NaT, start + hour],
            },
            geometry=[ShapelyPoint(0, 0)] * 3,
            crs="EPSG:4326",
        )
        latencies = compute_latencies(observations, downlinks).set_index("target_hash")
        self.assertTrue(pd.isna(latencies.latency["b"]))
        self.assertGreater(latencies.latency["a"], latencies.latency["c"])
        self.assertGreater(latencies.latency["c"], pd.Timedelta(0))

    def test_time_alone(self):
        """
        Test that observations of a time alone are downlinked whether or not
        others, concatenated with them, have an end, which is kept as given.
        """
        start = pd.Timestamp("2022-06-01", tz="UTC")
        hour = pd.Timedelta(hours=1)
        downlinks = gpd.GeoDataFrame(
            {
                "ground_station": ["g"],
                "satellite": ["A"],
                "start": [start + 2 * hour],
                "epoch": [start + 2.1 * hour],
                "end": [start + 2.2 * hour],
            },
            geometry=[ShapelyPoint(0, 0)],
            crs="EPSG:4326",
        )
        crosslinks = pd.DataFrame(
            {
                "satellite": ["B"],
                "crosslink_satellite": ["A"],
                "start": [start + hour],
                "end": [start + 2 * hour],
            }
        )
        observations = gpd.GeoDataFrame(
            {
                "target_hash": ["a", "b"],
                "satellite": ["A", "B"],
                "instrument": ["i", "i"],
                "epoch": [start, start + hour],
            },
            geometry=[ShapelyPoint(0, 0)] * 2,
            crs="EPSG:4326",
        )
        combined = pd.concat(
            [
                observations.iloc[:1],
                observations.iloc[1:].assign(end=start + 1.5 * hour),
            ]
        )
        for options, delivered in (({}, 1), ({"crosslinks": crosslinks}, 2)):
            with self.subTest(**options):
                alone, latencies = (
                    compute_latencies(frame, downlinks, **options)
                    for frame in (observations, combined)
                )
                self.assertEqual(alone.latency.notna().sum(), delivered)
                self.assertEqual(
                    list(latencies.latency.dropna()), list(alone.latency.dropna())
                )
        kept = compute_latencies(combined, downlinks, keep=["end"])
        self.assertEqual(kept.end.isna().tolist(), [True, False])

    def test_no_downlinks(self):
        """
        Test that a data frame of downlinks without columns downlinks no
        observations.
        """
        observations = gpd.GeoDataFrame(
            {
                "target_hash": ["a"],
                "satellite": ["A"],
                "epoch": [pd.Timestamp("2022-06-01", tz="UTC")],
            },
            geometry=[ShapelyPoint(0, 0)],
            crs="EPSG:4326",
        )
        crosslinks = pd.DataFrame(
            {
                "satellite": ["A"],
                "crosslink_satellite": ["B"],
                "start": [pd.Timestamp("2022-06-01", tz="UTC")],
                "end": [pd.Timestamp("2022-06-02", tz="UTC")],
            }
        )
        for options in ({}, {"crosslinks": crosslinks}):
            with self.subTest(**options):
                latencies = compute_latencies(observations, pd.DataFrame(), **options)
                self.assertEqual(len(latencies), 1)
                self.assertTrue(latencies.latency.isna().all())
