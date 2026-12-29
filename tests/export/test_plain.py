"""
Unit tests for tatc.export.plain: results as JSON data.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import unittest
from datetime import date, datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import GeometryCollection, LineString, MultiPolygon, Point, box

from tatc.analysis import (
    analyze_data_flow,
    collect_downlinks,
    collect_observations,
    compute_data_flow,
    compute_energy_balance,
    schedule_tasks,
)
from tatc.export import from_dict, to_dict
from tatc.schemas import (
    Agility,
    CircularOrbit,
    DataFlow,
    GroundStation,
    Instrument,
    InstrumentResources,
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
            {"n": range(6)},
            geometry=[
                Point(1.1, 2.2, 3.3),
                None,
                MultiPolygon([box(0, 0, 1, 1)]),
                LineString([(0, 0), (1, 1)]),
                GeometryCollection([Point(0, 0)]),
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
        places = gpd.GeoDataFrame(geometry=[Point(0, 0)], crs="EPSG:4326")
        places["other"] = places.geometry.to_crs("EPSG:3857")
        with self.assertRaisesRegex(ValueError, "'other'.*another coordinate"):
            to_dict(places)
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
