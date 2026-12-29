"""
Unit tests for tatc.export.plain: results as JSON data.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import unittest
from datetime import date, datetime, timedelta, timezone, tzinfo
from zoneinfo import ZoneInfo

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from dateutil.tz import tzoffset, tzutc
from shapely.geometry import GeometryCollection, LineString, MultiPolygon, Point, box

from tatc.analysis import (
    OrbitOutput,
    analyze_data_flow,
    collect_downlinks,
    collect_limb_soundings,
    collect_observations,
    collect_occultations,
    collect_orbit_track,
    compute_data_flow,
    compute_energy_balance,
    compute_observation_quality,
    schedule_tasks,
)
from tatc.export import from_dict, to_dict
from tatc.export.plain import _write_zone
from tatc.schemas import (
    Agility,
    CircularOrbit,
    DataFlow,
    GroundStation,
    Instrument,
    InstrumentResources,
    LimbSounder,
    OccultationReceiver,
    PointedInstrument,
    PowerLoads,
    PowerSupply,
    Satellite,
    SpacecraftCommunications,
    SpacecraftResources,
    Transmitter,
)

START = datetime(2026, 7, 1, tzinfo=timezone.utc)
END = START + timedelta(hours=8)


def send(result):
    """Sends results as text, as a service does, and reads them again."""
    return from_dict(json.loads(json.dumps(to_dict(result), allow_nan=False)))


def assert_same(before, after):
    if isinstance(before, gpd.GeoDataFrame):
        assert isinstance(after, gpd.GeoDataFrame)
        assert before.crs == after.crs
        assert list(before.geometry.to_wkb()) == list(after.geometry.to_wkb())
        before, after = (
            pd.DataFrame(frame.drop(columns=frame.geometry.name))
            for frame in (before, after)
        )
    pd.testing.assert_frame_equal(before, after, check_index_type=False)


class TestTables(unittest.TestCase):
    """Tables of results."""

    def test_columns(self):
        times = pd.Series(
            pd.to_datetime(["2026-01-01T00:00:00.123456789", None], format="ISO8601")
        )
        frame = pd.DataFrame(
            {
                "float": [0.1 + 0.2, np.nan],
                "infinite": [np.inf, -np.inf],
                "integer": [2**60, -1],
                "nullable": pd.array([1, None], dtype="Int64"),
                "truth": [True, False],
                "maybe": pd.array([True, None], dtype="boolean"),
                "text": ["a", "b"],
                "missing": ["a", None],
                "time": times,
                "aware": times.dt.tz_localize("UTC"),
                "local": times.dt.tz_localize("America/New_York"),
                "duration": pd.to_timedelta([123456789, None], unit="ns"),
                "list": pd.Series([[1, 2.5], {"a": [None]}], dtype=object),
                "mixed": pd.Series([1, "1"], dtype=object),
                "none": pd.Series([None, None], dtype=object),
                "kind": pd.Categorical(["x", "y"]),
            }
        )
        assert_same(frame, send(frame))
        row = to_dict(frame)["rows"][0]
        self.assertEqual(row["aware"], "2026-01-01T00:00:00.123456789+00:00")
        self.assertEqual(row["duration"], 0.123456789)
        self.assertEqual(row["infinite"], "Infinity")
        self.assertIsNone(to_dict(frame)["rows"][1]["float"])

    def test_empty(self):
        frame = pd.DataFrame(
            {
                "a": pd.Series([], dtype="datetime64[ns, UTC]"),
                "b": pd.Series([], dtype="timedelta64[ns]"),
                "c": pd.Series([], dtype=float),
            }
        )
        assert_same(frame, send(frame))
        self.assertEqual(len(send(pd.DataFrame(index=range(3)))), 3)

    def test_index(self):
        frame = pd.DataFrame({"a": [1, 2]}, index=pd.Index(["x", "y"], name="label"))
        after = send(frame)
        assert_same(frame, after)
        self.assertEqual(after.index.name, "label")
        frame = pd.DataFrame({"a": [1, 2]}, index=[5, 3])
        self.assertEqual(list(send(frame).index), [5, 3])
        self.assertIsNone(to_dict(frame.reset_index(drop=True))["index"])
        self.assertEqual(
            send(frame.reset_index(drop=True).rename_axis("row")).index.name, "row"
        )
        times = pd.DataFrame({"a": [1]}, index=pd.DatetimeIndex([START]))
        assert_same(times, send(times))

    def test_geometries(self):
        frame = gpd.GeoDataFrame(
            {"n": range(7)},
            geometry=[
                Point(1.1, 2.2, 3.3),
                None,
                MultiPolygon([box(0, 0, 1, 1)]),
                LineString([(0, 0), (1, 1)]),
                GeometryCollection([Point(0, 0)]),
                Point(),
                box(0, 0, 9, 9).difference(box(1, 1, 2, 2)),
            ],
            crs="EPSG:4326",
        )
        assert_same(frame, send(frame))
        self.assertEqual(
            to_dict(frame)["rows"][0]["geometry"],
            {"type": "Point", "coordinates": [1.1, 2.2, 3.3]},
        )
        renamed = frame.rename_geometry("place").to_crs("EPSG:3857")
        after = send(renamed)
        self.assertEqual(after.geometry.name, "place")
        self.assertEqual(after.crs, renamed.crs)

    def test_geometry_columns(self):
        """Any columns of geometries are kept, each with its reference system."""
        places = gpd.GeoDataFrame(
            {"n": [1, 2]}, geometry=[Point(0, 0), Point(1, 2)], crs="EPSG:4326"
        )
        places["other"] = places.geometry.to_crs("EPSG:3857")
        places["local"] = gpd.GeoSeries([Point(5, 5), None])
        after = send(places)
        assert_same(places, after)
        self.assertEqual(after["other"].crs, "EPSG:3857")
        self.assertIsNone(after["local"].crs)
        for frame in (
            # without an active column, and a plain data frame
            places.rename(columns={"geometry": "place"}),
            places.drop(columns="geometry"),
            pd.DataFrame(places),
        ):
            after = send(frame)
            self.assertIsInstance(after, gpd.GeoDataFrame)
            self.assertIsNone(to_dict(frame)["geometry"])
            pd.testing.assert_frame_equal(pd.DataFrame(frame), pd.DataFrame(after))
            self.assertEqual(after["other"].crs, "EPSG:3857")

    def test_missing_coordinates(self):
        """What is written can be read: GeoJSON has no missing coordinates."""
        frame = gpd.GeoDataFrame(
            geometry=gpd.points_from_xy([1, 2], [3, 4], [np.nan, 5]), crs="EPSG:4326"
        )
        rows = to_dict(frame)["rows"]
        self.assertEqual(rows[0]["geometry"]["coordinates"], [1, 3])
        self.assertEqual(rows[1]["geometry"]["coordinates"], [2, 4, 5])
        after = send(frame)
        self.assertEqual(list(after.geometry), [Point(1, 3), Point(2, 4, 5)])
        for bad in (
            LineString([(0, 0, 1), (1, 1, np.nan)]),
            LineString([(0, 0), (np.nan, 1)]),
            Point(np.inf, 0),
        ):
            with self.assertRaisesRegex(ValueError, "'geometry'.*coordinates"):
                to_dict(gpd.GeoDataFrame(geometry=[bad]))

    @unittest.skipIf(
        shapely.geos_version < (3, 12, 0) or not hasattr(Point, "has_m"),
        "GEOS or shapely has no measures",
    )
    def test_measures(self):
        """Measures are not written as elevations."""
        for text in (
            "POINT M (1 2 3)",
            "POINT ZM (1 2 3 4)",
            "LINESTRING M (0 0 1, 1 1 nan)",
        ):
            with self.subTest(text=text):
                bad = shapely.from_wkt(text)
                with self.assertRaisesRegex(ValueError, "'geometry'.*no measures"):
                    to_dict(gpd.GeoDataFrame(geometry=[bad]))
                with self.assertRaisesRegex(ValueError, "'a'.*no measures"):
                    to_dict(pd.DataFrame({"a": pd.Series([[bad]], dtype=object)}))

    def test_time_zones(self):
        """Time zones are kept by their name in the IANA database or offset."""
        times = pd.Series(pd.to_datetime(["2026-01-01", None, "2026-07-01"]))
        hours = timedelta(hours=9)
        for zone, written in (
            (timezone.utc, "UTC"),
            (ZoneInfo("UTC"), "UTC"),
            (ZoneInfo("America/New_York"), "America/New_York"),
            (timezone(hours), "+09:00"),
            (timezone(hours, "JST"), "+09:00"),
            # (the name of a zone of another offset)
            (timezone(hours, "EST"), "+09:00"),
            (timezone(-timedelta(hours=3, minutes=30)), "-03:30"),
            (timezone(timedelta(hours=5, seconds=15)), "+05:00:15"),
            (tzutc(), "UTC"),
            (tzoffset("X", 3600), "+01:00"),
        ):
            with self.subTest(zone=repr(zone)):
                frame = pd.DataFrame({"a": times.dt.tz_localize(zone)})
                kind = to_dict(frame)["columns"]["a"]
                self.assertEqual(kind.partition(", ")[2], f"{written}]")
                after = send(frame)["a"]
                self.assertEqual(list(after.dropna()), list(frame["a"].dropna()))
                self.assertEqual(
                    [time.utcoffset() for time in after.dropna()],
                    [time.utcoffset() for time in frame["a"].dropna()],
                )
                labeled = pd.DataFrame({"n": [1]}, index=pd.DatetimeIndex(after[:1]))
                self.assertEqual(send(labeled).index[0], after[0])

        class Unnamed(tzinfo):
            """A zone without a name whose offset varies, as those of dateutil
            before version 3."""

            def utcoffset(self, dt):
                return None if dt is None else timedelta(hours=dt.month > 6)

        with self.assertRaisesRegex(ValueError, "'a'.*time zone.*tz_convert"):
            _write_zone("a", Unnamed())

    def test_offsets_with_seconds(self):
        """Local times before time zones, whose offsets have seconds."""
        time = pd.Timestamp("1880-01-01 12:00", tz="America/New_York")
        frame = pd.DataFrame(
            {"a": pd.Series([time]), "b": pd.Series([time], dtype=object)}
        )
        after = send(frame)
        self.assertEqual(after["a"][0], time)
        self.assertEqual(after["a"].dtype, frame["a"].dtype)
        self.assertEqual(after["b"][0], time)

    def test_long_durations(self):
        """Durations are exact in any unit, however long."""
        rng = np.random.default_rng(1)
        for unit, per in {"s": 1, "ms": 10**3, "us": 10**6, "ns": 10**9}.items():
            for days in (1, 104, 1000, 50_000):
                with self.subTest(unit=unit, days=days):
                    counts = days * 86400 * per + rng.integers(0, 10**9, 500)
                    counts = np.concatenate([counts, -counts])
                    values = pd.Series(counts.view(f"timedelta64[{unit}]"))
                    frame = pd.DataFrame({"a": values})
                    after = send(frame)["a"]
                    self.assertEqual(after.dtype, frame["a"].dtype)
                    np.testing.assert_array_equal(after.astype("int64"), counts)
        # as numbers, unless they do not hold the duration
        long = pd.to_timedelta([10**16 + 1000, 10**16 + 1], unit="ns")
        rows = to_dict(pd.DataFrame({"a": long.as_unit("ns")}))["rows"]
        self.assertEqual(rows[0]["a"], 10000000.000001)
        self.assertEqual(rows[1]["a"], "10000000.000000001")

    def test_categories(self):
        """Categories keep their order, those not used, and their type."""
        sizes = pd.CategoricalDtype(["low", "mid", "high"], ordered=True)
        frame = pd.DataFrame(
            {
                "size": pd.Series(["low", "high", None], dtype=sizes),
                "number": pd.Categorical([3, None, 1], categories=[3, 2, 1]),
                "infinite": pd.Categorical([1.5, np.inf, None]),
                "time": pd.Categorical([pd.Timestamp(START), None, pd.Timestamp(END)]),
                "mixed": pd.Categorical(["a", np.inf, None], categories=["a", np.inf]),
                "none": pd.Categorical([None, None, None], categories=["x"]),
            }
        )
        after = send(frame)
        assert_same(frame, after)
        self.assertEqual(list(after["size"] < "high"), [True, False, False])
        labeled = frame.set_index("size")
        assert_same(labeled, send(labeled))
        with self.assertRaisesRegex(TypeError, "'pair'.*tuple"):
            to_dict(pd.DataFrame({"pair": pd.Categorical([(1, 2), (3, 4)])}))

    def test_objects(self):
        """Columns of objects hold what JSON does not have."""
        aware = datetime(2026, 1, 1, tzinfo=ZoneInfo("America/New_York"))
        columns = {
            "time": [aware, pd.Timestamp(START), None],
            "numpy": [np.datetime64("2026-01-01T00:00:00.123456789", "ns"), None, None],
            "duration": [timedelta(days=200_000, microseconds=1), None, pd.NaT],
            "geometry": [None, Point(1, 2, 3), box(0, 0, 1, 1)],
            "infinite": [np.inf, "a", "Infinity"],
            "mixed": [aware, timedelta(seconds=5), Point(1, 2)],
            "within": [
                {"at": [START, np.timedelta64(5, "ns")], "in": {"p": Point(0, 1)}},
                [-np.inf, "Infinity", {}],
                {"$time": "text", "a": [{"$number": 1}]},
            ],
        }
        frame = pd.DataFrame(
            {k: pd.Series(v, dtype=object) for k, v in columns.items()}
        )
        data = to_dict(frame)
        self.assertEqual(data["columns"]["time"], "object[time]")
        self.assertEqual(data["columns"]["geometry"], "object[geometry]")
        self.assertEqual(data["columns"]["mixed"], "object")
        self.assertEqual(data["rows"][0]["time"], "2026-01-01T00:00:00-05:00")
        self.assertEqual(
            data["rows"][1]["geometry"], {"type": "Point", "coordinates": [1, 2, 3]}
        )
        self.assertEqual(data["rows"][1]["mixed"], {"$duration": 5})
        after = send(frame)
        self.assertNotIsInstance(after, gpd.GeoDataFrame)
        for name, values in columns.items():
            with self.subTest(column=name):
                expected = [None if v is pd.NaT else v for v in values]
                self.assertEqual(after[name].dtype, object)
                self.assertEqual(list(after[name]), expected)
        self.assertEqual(after["numpy"][0].nanosecond, 789)

    def test_arrays_of_times(self):
        """Times of numpy within arrays are not written as integers."""
        times = np.array(["2026-01-01", "NaT"], dtype="datetime64[ns]")
        frame = pd.DataFrame({"a": pd.Series([times, times - times], dtype=object)})
        after = send(frame)["a"]
        self.assertEqual(after[0], [pd.Timestamp("2026-01-01"), None])
        self.assertEqual(after[1], [pd.Timedelta(0), None])

    def test_positions(self):
        """The results whose positions are in columns of objects."""
        orbit = CircularOrbit(altitude=700e3, inclination=98, epoch=START)
        sounder, receiver = (
            Satellite(name=instrument.name, orbit=orbit, instruments=[instrument])
            for instrument in (
                LimbSounder(
                    name="limb",
                    scan_azimuth=180,
                    scan_elevations=[10e3, 50e3],
                    scan_duration=timedelta(seconds=30),
                ),
                OccultationReceiver(name="occultations"),
            )
        )
        transmitters = [
            Satellite(
                name=f"T{i}",
                orbit=CircularOrbit(
                    altitude=20200e3, inclination=55, true_anomaly=90 * i, epoch=START
                ),
            )
            for i in range(4)
        ]
        end = START + timedelta(hours=2)
        soundings = collect_limb_soundings(sounder, START, START + timedelta(minutes=3))
        wide = SATELLITE.model_copy(
            update={"instruments": [Instrument(name="wide", field_of_regard=60)]}
        )
        images = collect_observations(
            [Point(x, y) for x in range(-180, 180, 20) for y in (0, 55)],
            wide,
            START,
            END,
        )
        for name, table in {
            "soundings": soundings,
            "occultations": collect_occultations(receiver, transmitters, START, end),
            "quality": compute_observation_quality(images, wide),
            "track": collect_orbit_track(
                sounder, [START, end], orbit_output=OrbitOutput.POSITION_VELOCITY
            ),
        }.items():
            with self.subTest(table=name):
                self.assertGreater(len(table), 0)
                assert_same(table, send(table))

    def test_observations(self):
        observations = collect_observations(
            [Point(x, y) for x in range(-180, 180, 20) for y in (0, 55)],
            SATELLITE.model_copy(
                update={"instruments": [Instrument(name="wide", field_of_regard=60)]}
            ),
            START,
            END,
        )
        self.assertGreater(len(observations), 0)
        assert_same(observations, send(observations))

    def test_errors(self):
        with self.assertRaisesRegex(TypeError, "column 'day'.*date"):
            to_dict(pd.DataFrame({"day": [date(2026, 1, 1)]}))
        with self.assertRaisesRegex(ValueError, "each once"):
            to_dict(pd.DataFrame([[1, 2]], columns=["a", "a"]))
        with self.assertRaisesRegex(ValueError, "one level"):
            to_dict(pd.DataFrame({"a": [1], "b": [2]}).set_index(["a", "b"]))
        with self.assertRaisesRegex(TypeError, "not list"):
            to_dict([1, 2])
        with self.assertRaisesRegex(ValueError, "not of results"):
            from_dict({"rows": []})
        data = to_dict(pd.DataFrame({"a": [1]}))
        with self.assertRaisesRegex(ValueError, "a later version of TAT-C"):
            from_dict({**data, "format": 99})


SATELLITE = Satellite(
    name="imager",
    orbit=CircularOrbit(altitude=500e3, inclination=60, epoch=START),
    instruments=[
        PointedInstrument(
            name="camera",
            field_of_regard=60,
            cross_track_field_of_view=1,
            along_track_field_of_view=1,
            resources=InstrumentResources(data_rate=800e6, power=60),
        )
    ],
    resources=SpacecraftResources(storage=100e9),
    communications=SpacecraftCommunications(
        transmitters=[Transmitter(band="X", max_data_rate=100e6)]
    ),
)
STATION = GroundStation(name="north", latitude=58, longitude=20)


class TestResults(unittest.TestCase):
    """Plans, data flows, and energy balances."""

    @classmethod
    def setUpClass(cls):
        rng = np.random.default_rng(2)
        requests = gpd.GeoDataFrame(
            {"priority": rng.integers(1, 4, 60), "customer": "a"},
            geometry=gpd.points_from_xy(
                rng.uniform(-180, 180, 60), rng.uniform(-50, 50, 60)
            ),
            index=[f"r{i}" for i in range(60)],
            crs="EPSG:4326",
        )
        cls.plan = schedule_tasks(
            SATELLITE,
            requests,
            START,
            END,
            Agility(max_rate=1, max_acceleration=0.2, settle_time=5),
            dwell=timedelta(seconds=10),
        )
        cls.contacts = collect_downlinks([STATION], SATELLITE, START, END)

    def test_plan(self):
        after = send(self.plan)
        self.assertGreater(len(self.plan.observations), 5)
        self.assertGreater(len(self.plan.unscheduled), 0)
        assert_same(self.plan.observations, after.observations)
        assert_same(self.plan.unscheduled, after.unscheduled)
        self.assertEqual(self.plan.attitudes, after.attitudes)
        self.assertEqual(self.plan.members, after.members)
        targets = list(self.plan.observations.geometry.iloc[:3])
        before = collect_observations(targets, self.plan.satellites(), START, END)
        self.assertEqual(len(before), 3)
        assert_same(
            before, collect_observations(targets, after.satellites(), START, END)
        )

    def test_plan_of_other_requests(self):
        """Requests may have times and durations in columns of objects, and
        points without an elevation."""
        requests = gpd.GeoDataFrame(
            {
                "expires": pd.Series(
                    [END, END.astimezone(ZoneInfo("Asia/Tokyo")), None] * 10,
                    dtype=object,
                ),
                "dwell": pd.Series([timedelta(seconds=5)] * 30, dtype=object),
            },
            geometry=gpd.points_from_xy(
                np.linspace(-180, 170, 30), [0, 80, 20] * 10, [np.nan, 0, 100] * 10
            ),
            crs="EPSG:4326",
        )
        plan = schedule_tasks(
            SATELLITE,
            requests,
            START,
            END,
            Agility(max_rate=1, max_acceleration=0.2, settle_time=5),
        )
        after = send(plan)
        self.assertGreater(len(plan.unscheduled), 0)
        for name in ("observations", "unscheduled"):
            before, table = getattr(plan, name), getattr(after, name)
            self.assertEqual(list(before), list(table))
            self.assertEqual(len(before), len(table))
            for column in {"expires", "dwell"} & set(before):
                self.assertTrue(
                    before[column].dropna().eq(table[column].dropna()).all()
                )
            np.testing.assert_array_equal(
                shapely.get_coordinates(before.geometry),
                shapely.get_coordinates(table.geometry),
            )

    def test_data_flow_of_nanoseconds(self):
        """The grid of time of a data flow is kept exactly, and is of Python's
        types unless it has nanoseconds."""
        for start in (pd.Timestamp("2026-07-01T00:10:00.123456789Z"), START):
            flow = compute_data_flow(
                self.plan.observations,
                self.contacts,
                [SATELLITE],
                [STATION],
                start=start,
                end=END,
            )[1]
            after = send(flow)
            self.assertEqual((after.start, after.step), (flow.start, flow.step))
            self.assertEqual(type(after.start), type(start))
            self.assertIs(type(after.step), timedelta)

    def test_data_flows(self):
        images = self.plan.observations
        for model in (
            DataFlow(),
            DataFlow(generation="observations"),
            DataFlow(generation="observations", initial_backlog=20e9),
        ):
            with self.subTest(model=model):
                latencies, flow = compute_data_flow(
                    images,
                    self.contacts,
                    [SATELLITE],
                    [STATION],
                    start=START,
                    end=END,
                    model=model,
                )
                after = send(flow)
                for name in ("schedule", "links", "storage", "summary", "utilization"):
                    assert_same(getattr(flow, name), getattr(after, name))
                self.assertEqual((after.start, after.step), (flow.start, flow.step))
                self.assertEqual(after.satellites, flow.satellites)
                if model.generation == "observations":
                    self.assertGreater(latencies["downlinked"].notna().sum(), 0)
                    self.assertGreater(len(flow.schedule), 0)
                pd.testing.assert_frame_equal(flow.find(images), after.find(images))

    def test_links_schedule_the_same_plan(self):
        links = analyze_data_flow(
            self.contacts,
            [SATELLITE],
            [STATION],
            start=START,
            end=END,
            model=DataFlow(generation="observations", release="end"),
            observations=pd.DataFrame(),
        ).links
        assert_same(links, send(links))

    def test_energy_balance(self):
        balance = compute_energy_balance(
            SATELLITE,
            START,
            END,
            PowerSupply(
                array_power=120,
                battery_capacity=100,
                depth_of_discharge=0.3,
            ),
            PowerLoads(idle=30, slewing=15, transmitting=60),
            observations=self.plan.observations,
        )
        after = send(balance)
        for name in ("states", "activities", "summary"):
            assert_same(getattr(balance, name), getattr(after, name))

    def test_layout(self):
        data = to_dict(self.plan)
        self.assertEqual((data["type"], data["format"]), ("TaskingPlan", 1))
        self.assertEqual(set(data["attitudes"]), {"imager"})
        row = data["observations"]["rows"][0]
        self.assertEqual(
            datetime.fromisoformat(row["end"]) - datetime.fromisoformat(row["start"]),
            timedelta(seconds=10),
        )


if __name__ == "__main__":
    unittest.main()
