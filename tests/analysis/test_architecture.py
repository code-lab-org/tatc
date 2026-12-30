"""
Unit tests for the evaluation of architectures.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
from pyproj import Geod
from shapely.geometry import Point as ShapelyPoint
from shapely.geometry import box
from skyfield.api import wgs84
from skyfield.framelib import itrs

from tatc.analysis import (
    collect_downlinks,
    collect_footprint_observations,
    collect_footprints,
    collect_observations,
    collect_platform_observations,
    collect_region_observations,
    collect_crosslinks,
    collect_relay_contacts,
    collect_space_observations,
    compute_latencies,
    evaluate_architecture,
)
from tatc.constants import timescale
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import (
    ActiveWindow,
    Aircraft,
    Architecture,
    Crosslinks,
    DataFlow,
    DataGeneration,
    GeosynchronousOrbit,
    GroundStation,
    Instrument,
    RadarStation,
    Relay,
    RelayCommunications,
    Satellite,
    SpacecraftCommunications,
    SpacecraftResources,
    StationCommunications,
    SunSynchronousOrbit,
    SurfacePlatform,
    Trajectory,
    Transmitter,
)

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
END = START + timedelta(hours=12)
HOUR = timedelta(hours=1)


def _satellite(name, crossing="10:30"):
    return Satellite(
        name=name,
        orbit=SunSynchronousOrbit(altitude=600e3, equator_crossing_time=crossing),
        instruments=[Instrument(name="imager", field_of_regard=90)],
    )


def _metrics(observations):
    return {
        "observations": len(observations),
        "targets": observations["target_hash"].nunique(),
        "latency": (
            observations["latency"].mean() if "latency" in observations else None
        ),
        "label": "x",
    }


def _sorted(frame):
    """A frame's rows in a canonical order, for comparisons."""
    columns = [c for c in ["start", "target_hash", "satellite"] if c in frame]
    return frame.sort_values(columns).reset_index(drop=True)


def _in_field_of_regard(satellite, times, longitudes, latitudes, half_angle):
    """
    Whether each target (on the WGS 84 ellipsoid) is above the horizon and
    within an angle of a satellite's geodetic nadir at each time: an array
    with one row per target and one column per time.
    """
    track = satellite.get_track(timescale.from_datetimes(list(times)))
    position = track.frame_xyz(itrs).m
    sub = wgs84.geographic_position_of(track)
    lat, lon = np.radians(sub.latitude.degrees), np.radians(sub.longitude.degrees)
    nadir = -np.array(
        [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
    )
    target = wgs84.latlon(np.asarray(latitudes), np.asarray(longitudes))
    xyz = target.itrs_xyz.m
    lat, lon = np.radians(target.latitude.degrees), np.radians(target.longitude.degrees)
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    view = xyz[:, :, np.newaxis] - position[:, np.newaxis, :]
    view /= np.linalg.norm(view, axis=0)
    off_nadir = np.degrees(
        np.arccos(np.clip(np.sum(view * nadir[:, np.newaxis, :], axis=0), -1, 1))
    )
    above = np.sum(-view * up[:, :, np.newaxis], axis=0) > 0
    return (off_nadir <= half_angle) & above


def _windows(visible, times):
    """The first and last times of each run of times at which visible."""
    edges = np.flatnonzero(np.diff(np.r_[0, np.asarray(visible, dtype=int), 0]))
    return [(times[a], times[b - 1]) for a, b in zip(edges[::2], edges[1::2])]


class TestPlatformObservations(unittest.TestCase):
    """Tests the observations of one platform of any kind."""

    def setUp(self):
        self.points = generate_points_fibonacci_lattice(count=100)
        self.satellite = _satellite("s")

    def test_satellite(self):
        observed = collect_platform_observations(
            self.points, self.satellite, START, END
        )
        expected = collect_observations(self.points, self.satellite, START, END)
        pd.testing.assert_frame_equal(
            _sorted(observed), _sorted(expected), check_like=True
        )

    def test_satellite_regions(self):
        """
        Tests that the observations of points and a region are those of
        each, with the windows of each target found independently: the runs
        of 5 s samples of the orbit at which a target (or, for the region,
        any of points along its edges and on a 2 degree grid inside it) lies
        above the horizon within 45 degrees of geodetic nadir (half the
        field of regard).
        """
        region = box(-20, -20, 20, 20)
        targets = [*self.points.geometry[:5], region]
        observed = collect_platform_observations(targets, self.satellite, START, END)
        regions = collect_region_observations([region], self.satellite, START, END)
        points = collect_observations(
            list(self.points.geometry[:5]), self.satellite, START, END
        )
        self.assertEqual(len(observed), len(regions) + len(points))
        self.assertTrue(observed["start"].is_monotonic_increasing)
        times = list(pd.date_range(START, END, freq=timedelta(seconds=5)))
        point_targets = list(self.points.geometry[:5])
        visible = _in_field_of_regard(
            self.satellite,
            times,
            [p.x for p in point_targets],
            [p.y for p in point_targets],
            half_angle=45,
        )
        expected = {
            (p.x, p.y): _windows(v, times) for p, v in zip(point_targets, visible)
        }
        # the region: points along its edges and on a grid inside it
        edge = np.linspace(-20, 20, 161)
        side = np.full(161, 20.0)
        grid_x, grid_y = np.meshgrid(np.arange(-20, 21, 2.0), np.arange(-20, 21, 2.0))
        expected["region"] = _windows(
            _in_field_of_regard(
                self.satellite,
                times,
                np.r_[edge, edge, -side, side, grid_x.ravel()],
                np.r_[-side, side, edge, edge, grid_y.ravel()],
                half_angle=45,
            ).any(axis=0),
            times,
        )
        # (the southernmost point is not in view over the period)
        self.assertEqual(expected[(point_targets[0].x, point_targets[0].y)], [])
        self.assertEqual(len(expected["region"]), 3)
        is_point = (observed.geometry.geom_type == "Point").to_numpy()
        actual = {
            (p.x, p.y): [
                (row.start, row.end)
                for row in observed[is_point].itertuples()
                if (row.geometry.x, row.geometry.y) == (p.x, p.y)
            ]
            for p in point_targets
        }
        actual["region"] = [
            (row.start, row.end) for row in observed[~is_point].itertuples()
        ]
        for target, windows in expected.items():
            with self.subTest(target=target):
                self.assertEqual(len(actual[target]), len(windows))
                for (start, end), (first, last) in zip(actual[target], windows):
                    self.assertLess(abs(start - first), timedelta(seconds=10))
                    self.assertLess(abs(end - last), timedelta(seconds=10))
        # the observed parts of the region lie within it
        self.assertTrue(observed[~is_point].geometry.within(region.buffer(1e-9)).all())
        self.assertTrue((observed["satellite"] == "s").all())

    def test_fixed_platform(self):
        tower = SurfacePlatform(
            name="t",
            latitude=35,
            longitude=-110,
            height=500,
            instruments=[Instrument(name="i", field_of_regard=170)],
        )
        point = ShapelyPoint(-110.001, 35.001)
        observed = collect_platform_observations([point], tower, START, END)
        # a fixed platform observes a target in view throughout the period
        self.assertEqual(len(observed), 1)
        self.assertEqual(observed["start"].iloc[0], pd.Timestamp(START))
        self.assertEqual(observed["end"].iloc[0], pd.Timestamp(END))
        stepped = collect_platform_observations(
            [point], tower, START, END, time_step=HOUR
        )
        times = list(pd.date_range(START, END, freq=HOUR).to_pydatetime())
        expected = collect_footprint_observations(
            [point], collect_footprints(tower, times, time_step=HOUR), platforms=tower
        )
        pd.testing.assert_frame_equal(stepped, expected)

    def test_radar_station(self):
        radar = RadarStation(name="r", latitude=35, longitude=-97)
        point = ShapelyPoint(-97.5, 35.5, 3000)
        with self.assertRaises(ValueError):
            collect_platform_observations([point], radar, START, END)
        observed = collect_platform_observations(
            [point], radar, START, END, elevation=3000
        )
        self.assertEqual(list(observed["radar_station"]), ["r"])

    def test_aircraft(self):
        """
        Tests that an aircraft flying over a point observes it from the first
        to the last of its samples within the footprint's radius of the point
        (8 km x tan(30 deg), about 4.6 km, for a 60 degree field of regard at
        8 km), where the aircraft flies 150 m/s from its first waypoint, and
        the point lies a geodesic distance (from pyproj) along its path.
        """
        trajectory = Trajectory.from_waypoints(
            [(-110, 35), (-109, 35)],
            START + HOUR,
            speed=150,
            altitude=8000,
            time_step=timedelta(seconds=10),
        )
        aircraft = Aircraft(
            name="a",
            trajectory=trajectory,
            instruments=[Instrument(name="i", field_of_regard=60)],
        )
        point = ShapelyPoint(-109.5, 35)
        observed = collect_platform_observations([point], aircraft, START, END)
        self.assertEqual(len(observed), 1)
        radius = 8000 * np.tan(np.radians(30))
        distance = Geod(ellps="WGS84").inv(-110, 35, -109.5, 35)[2]
        overhead = START + HOUR + timedelta(seconds=distance / 150)

        def in_view(times):
            return [
                t
                for t in times
                if abs((t - (START + HOUR)).total_seconds() * 150 - distance) < radius
            ]

        # (10 s samples of the trajectory, from its start)
        sampled = in_view([START + HOUR + timedelta(seconds=10 * k) for k in range(60)])
        self.assertEqual(len(sampled), 6)
        row = observed.iloc[0]
        self.assertEqual(row["aircraft"], "a")
        self.assertEqual(row["instrument"], "i")
        self.assertEqual((row.geometry.x, row.geometry.y), (point.x, point.y))
        self.assertEqual(row["start"], pd.Timestamp(sampled[0]))
        self.assertEqual(row["end"], pd.Timestamp(sampled[-1]))
        self.assertLessEqual(abs(row["epoch"] - overhead), timedelta(seconds=5))
        # nearly overhead at the epoch
        self.assertGreater(row["platform_alt"], 88)
        # (outside the period, none)
        self.assertEqual(
            len(
                collect_platform_observations(
                    [point], aircraft, START, START + HOUR / 2
                )
            ),
            0,
        )
        # sampled at time steps within the trajectory
        stepped = collect_platform_observations(
            [point], aircraft, START, END, time_step=timedelta(seconds=30)
        )
        self.assertEqual(len(stepped), 1)
        # (30 s steps from the start of the period)
        steps = in_view(list(pd.date_range(START, END, freq=timedelta(seconds=30))))
        self.assertEqual(len(steps), 2)
        self.assertEqual(stepped["start"].iloc[0], steps[0])
        self.assertEqual(stepped["end"].iloc[0], steps[-1])

    def test_invalid(self):
        with self.assertRaises(TypeError):
            collect_platform_observations(
                self.points,
                GroundStation(name="g", latitude=0, longitude=0),
                START,
                END,
            )

    def test_no_sample_times(self):
        """
        Tests that an aircraft that does not fly in the period observes nothing,
        in a frame with the columns of its observations.
        """
        aircraft = Aircraft(
            name="a",
            trajectory=Trajectory.from_waypoints(
                [(-110, 35), (-109, 35)], END + HOUR, speed=150, altitude=8000
            ),
            instruments=[Instrument(name="i", field_of_regard=90)],
        )
        observed = collect_platform_observations(self.points, aircraft, START, END)
        self.assertEqual(len(observed), 0)
        self.assertIn("aircraft", observed.columns)
        self.assertIn("target_hash", observed.columns)


class TestRelayContacts(unittest.TestCase):
    """Tests the contacts of satellites with relays."""

    def setUp(self):
        self.satellite = _satellite("s")
        self.geo = [
            Satellite(name="east", orbit=GeosynchronousOrbit(longitude=-41)),
            Satellite(name="west", orbit=GeosynchronousOrbit(longitude=-174)),
        ]

    def test_line_of_sight(self):
        relay = Relay(name="r", satellites=self.geo, min_grazing_altitude=100e3)
        contacts = collect_relay_contacts(relay, self.satellite, START, END)
        sight = collect_space_observations(
            self.satellite,
            START,
            END,
            to_satellites=self.geo,
            min_grazing_altitude=100e3,
        )
        self.assertEqual(len(contacts), len(sight))
        self.assertTrue((contacts["relay"] == "r").all())
        self.assertTrue(contacts["ground_station"].isna().all())
        self.assertTrue(
            (
                contacts["epoch"]
                == contacts["start"] + (contacts["end"] - contacts["start"]) / 2
            ).all()
        )

    def test_ground_stations(self):
        # a station in view of one relay satellite only
        station = GroundStation(
            name="wsc", latitude=0, longitude=-10, min_elevation_angle=10
        )
        relay = Relay(
            name="r",
            satellites=self.geo,
            ground_stations=[station],
            min_grazing_altitude=100e3,
        )
        contacts = collect_relay_contacts(relay, self.satellite, START, END)
        self.assertGreater(len(contacts), 0)
        self.assertEqual(set(contacts["relay_satellite"]), {"east"})
        self.assertTrue((contacts["ground_station"] == "wsc").all())

    def test_min_access_time(self):
        relay = Relay(
            name="r", satellites=self.geo, min_access_time=timedelta(minutes=30)
        )
        contacts = collect_relay_contacts(relay, self.satellite, START, END)
        self.assertTrue(
            (contacts["end"] - contacts["start"] >= timedelta(minutes=30)).all()
        )

    def test_empty(self):
        relay = Relay(name="r", satellites=self.geo, max_range=1)
        contacts = collect_relay_contacts(relay, self.satellite, START, END)
        self.assertEqual(len(contacts), 0)
        self.assertIn("relay", contacts.columns)


class TestEvaluateArchitecture(unittest.TestCase):
    """Tests the evaluation of architectures."""

    evaluation = None

    def setUp(self):
        self.points = generate_points_fibonacci_lattice(count=100)
        self.satellites = [_satellite("s1"), _satellite("s2", "13:30")]
        self.stations = [
            GroundStation(name="svalbard", latitude=78.2, longitude=15.4),
            GroundStation(name="mcmurdo", latitude=-77.8, longitude=166.7),
        ]
        self.relay = Relay(
            name="relay",
            satellites=[
                Satellite(name="geo", orbit=GeosynchronousOrbit(longitude=-41))
            ],
            min_grazing_altitude=100e3,
        )
        self.architecture = Architecture(
            satellites=self.satellites,
            ground_stations=self.stations,
            relays=[self.relay],
            windows={
                "s2": ActiveWindow(start=START + 4 * HOUR),
                "mcmurdo": ActiveWindow(end=START + 6 * HOUR),
            },
        )

    @classmethod
    def _evaluate(cls):
        """Evaluates the architecture, once for the tests that only read it."""
        if cls.evaluation is None:
            test = cls("test_observations")
            test.setUp()
            cls.evaluation = test.architecture.evaluate(
                test.points, START, END, _metrics
            )
        return cls.evaluation

    def test_observations(self):
        evaluation = evaluate_architecture(
            Architecture(satellites=self.satellites), self.points, START, END
        )
        expected = collect_observations(self.points, self.satellites, START, END)
        pd.testing.assert_frame_equal(
            _sorted(evaluation.observations), _sorted(expected), check_like=True
        )
        self.assertIsNone(evaluation.metrics)
        for column in ["ground_station", "latency"]:
            self.assertNotIn(column, evaluation.observations.columns)

    def test_windows(self):
        evaluation = self._evaluate()
        observations = evaluation.observations
        # a satellite observes over the part of the period in its window
        expected = collect_observations(
            self.points, self.satellites[1], START + 4 * HOUR, END
        )
        pd.testing.assert_frame_equal(
            _sorted(observations[observations["satellite"] == "s2"][expected.columns]),
            _sorted(expected),
            check_like=True,
        )
        # a ground station contacts satellites only in its window
        downlinks = evaluation.downlinks
        mcmurdo = downlinks[downlinks["ground_station"] == "mcmurdo"]
        self.assertGreater(len(mcmurdo), 0)
        self.assertTrue((mcmurdo["end"] <= pd.Timestamp(START + 6 * HOUR)).all())
        self.assertTrue(
            (
                downlinks[downlinks["satellite"] == "s2"]["start"]
                >= pd.Timestamp(START + 4 * HOUR)
            ).all()
        )

    def test_latencies(self):
        evaluation = self._evaluate()
        observations = evaluation.observations
        latencies = compute_latencies(
            observations.drop(
                columns=["ground_station", "relay", "downlinked", "latency"]
            ),
            evaluation.downlinks,
        )
        expected = latencies.sort_values(
            ["observed", "target_hash", "satellite"]
        ).reset_index(drop=True)
        actual = observations.sort_values(
            ["epoch", "target_hash", "satellite"]
        ).reset_index(drop=True)
        pd.testing.assert_series_equal(
            actual["latency"], expected["latency"], check_names=False
        )
        pd.testing.assert_series_equal(
            actual["relay"].astype(object),
            expected["relay"].astype(object),
            check_names=False,
        )
        self.assertEqual(set(observations["relay"].dropna()), {"relay"})
        self.assertEqual(evaluation.metrics["latency"], observations["latency"].mean())
        # the downlinks are those of the ground stations and the relay
        direct = collect_downlinks(self.stations[:1], self.satellites[0], START, END)
        self.assertEqual(
            len(
                evaluation.downlinks.query(
                    "satellite == 's1' and ground_station == 'svalbard'"
                )
            ),
            len(direct),
        )

    def test_latencies_by_satellite(self):
        """
        Tests that each satellite's observations are downlinked by the
        during_contact option of its communications (as by that option for
        every satellite), also with members left out or added, unless an
        option is given for every satellite.
        """
        options = {"s1": "next", "s2": "immediate"}
        architecture = self.architecture.model_copy(
            update={
                "satellites": [
                    satellite.model_copy(
                        update={
                            "communications": SpacecraftCommunications(
                                during_contact=options[satellite.name]
                            )
                        }
                    )
                    for satellite in self.satellites
                ]
            }
        )
        evaluation = architecture.evaluate(self.points, START, END, _metrics)
        self.assertIsNone(evaluation.during_contact)

        def latency(observations, satellite):
            return (
                observations[observations["satellite"] == satellite]
                .sort_values(["epoch", "target_hash"])["latency"]
                .reset_index(drop=True)
            )

        for satellite, option in options.items():
            alone = self.architecture.evaluate(
                self.points, START, END, during_contact=option
            )
            pd.testing.assert_series_equal(
                latency(evaluation.observations, satellite),
                latency(alone.observations, satellite),
            )
        # (an option given for every satellite, and the default without
        # communications)
        given = architecture.evaluate(self.points, START, END, during_contact="end")
        default = self.architecture.evaluate(self.points, START, END)
        for satellite in options:
            pd.testing.assert_series_equal(
                latency(given.observations, satellite),
                latency(default.observations, satellite),
            )
        # members left out and added keep their own options
        without = evaluation.without_members("mcmurdo")
        expected = evaluate_architecture(
            architecture.without_members("mcmurdo"), self.points, START, END
        )
        for satellite in options:
            pd.testing.assert_series_equal(
                latency(without.observations, satellite),
                latency(expected.observations, satellite),
            )
        candidate = _satellite("s3", "06:00").model_copy(
            update={"communications": SpacecraftCommunications(during_contact="next")}
        )
        added = evaluation.add_one([candidate])
        alone = evaluate_architecture(
            architecture.with_members(candidate), self.points, START, END, _metrics
        )
        self.assertEqual(added.loc["s3", "latency"], alone.metrics["latency"])
        with self.assertRaises(ValueError):
            architecture.evaluate(self.points, START, END, during_contact="later")

    def test_leave_one_out(self):
        evaluation = self._evaluate()
        values = evaluation.leave_one_out()
        self.assertEqual(
            list(values.index), ["s1", "s2", "svalbard", "mcmurdo", "relay"]
        )
        self.assertEqual(
            list(values["kind"]),
            ["satellite", "satellite", "ground_station", "ground_station", "relay"],
        )
        for name in values.index:
            alone = evaluate_architecture(
                self.architecture.without_members(name),
                self.points,
                START,
                END,
                _metrics,
            )
            for metric in ["observations", "targets", "latency"]:
                self.assertEqual(
                    values.loc[name, metric], alone.metrics[metric], (name, metric)
                )
            self.assertEqual(
                values.loc[name, "observations contribution"],
                evaluation.metrics["observations"] - alone.metrics["observations"],
            )
        # the observations are those of the other members' analyses
        without = evaluation.without_members("s1")
        alone = evaluate_architecture(
            self.architecture.without_members("s1"), self.points, START, END
        )
        pd.testing.assert_frame_equal(without.observations, alone.observations)
        # (not numbers: no contribution)
        self.assertTrue(values["label contribution"].isna().all())
        # groups
        grouped = evaluation.leave_one_out(
            {"stations": ["svalbard", "mcmurdo"], "s1": "s1"}
        )
        self.assertEqual(list(grouped["kind"]), ["group", "satellite"])
        self.assertTrue(
            pd.isna(grouped.loc["stations", "latency"])
            or grouped.loc["stations", "latency"] >= timedelta(0)
        )

    def test_add_one(self):
        evaluation = self._evaluate()
        station = GroundStation(name="fairbanks", latitude=64.8, longitude=-147.7)
        satellite = _satellite("s3", "06:00")
        values = evaluation.add_one([station, satellite])
        self.assertEqual(list(values.index), ["fairbanks", "s3"])
        for member in [station, satellite]:
            alone = evaluate_architecture(
                self.architecture.with_members(member),
                self.points,
                START,
                END,
                _metrics,
            )
            self.assertEqual(
                values.loc[member.name, "observations"], alone.metrics["observations"]
            )
            self.assertEqual(
                values.loc[member.name, "latency"], alone.metrics["latency"]
            )
        self.assertEqual(values.loc["fairbanks", "observations contribution"], 0)
        self.assertGreater(values.loc["s3", "observations contribution"], 0)
        # with a window
        windowed = evaluation.add_one(
            {"late": (satellite, ActiveWindow(start=END - HOUR))}
        )
        self.assertLess(
            windowed.loc["late", "observations"], values.loc["s3", "observations"]
        )

    def test_without_data_path(self):
        architecture = Architecture(
            satellites=self.satellites, ground_stations=self.stations
        )
        evaluation = architecture.evaluate(self.points, START, END, _metrics)
        # the columns of downlinks remain without ground stations
        without = evaluation.without_members("svalbard", "mcmurdo")
        self.assertTrue(without.observations["latency"].isna().all())
        self.assertTrue(pd.isna(without.metrics["latency"]))

    def test_invalid(self):
        with self.assertRaises(ValueError):
            self.architecture.evaluate(self.points, START, END).leave_one_out()
        with self.assertRaises(TypeError):
            evaluate_architecture(self.satellites, self.points, START, END)
        with self.assertRaises(ValueError):
            self.architecture.evaluate(self.points, START, END, during_contact="later")

    def test_empty(self):
        evaluation = Architecture().evaluate(self.points, START, END, _metrics)
        self.assertEqual(evaluation.metrics["observations"], 0)

    def test_window_of_station(self):
        """
        Tests that the contacts of a ground station are clipped to its window,
        at both ends, with each epoch at the middle of the part kept.
        """
        architecture = Architecture(
            satellites=self.satellites[:1], ground_stations=self.stations[:1]
        )
        contacts = architecture.evaluate(self.points, START, END).downlinks
        # a window from the middle of one contact to the middle of a later one
        first, last = contacts.iloc[1], contacts.iloc[4]
        window = ActiveWindow(
            start=first.epoch.floor("us").to_pydatetime(),
            end=last.epoch.floor("us").to_pydatetime(),
        )
        clipped = (
            architecture.model_copy(update={"windows": {"svalbard": window}})
            .evaluate(self.points, START, END)
            .downlinks
        )
        self.assertEqual(
            list(clipped.start), [first.epoch.floor("us"), *contacts.start[2:5]]
        )
        self.assertEqual(
            list(clipped.end), [*contacts.end[1:4], last.epoch.floor("us")]
        )
        self.assertEqual(
            list(clipped.epoch), list(clipped.start + (clipped.end - clipped.start) / 2)
        )

    def test_window_outside_period(self):
        """
        Tests that a satellite whose window is outside the period neither
        observes nor contacts ground stations.
        """
        for update in ({}, {"relays": []}):
            architecture = self.architecture.model_copy(
                update={**update, "windows": {"s2": ActiveWindow(start=END + HOUR)}}
            )
            evaluation = architecture.evaluate(self.points, START, END)
            self.assertEqual(set(evaluation.observations["satellite"]), {"s1"})
            self.assertEqual(set(evaluation.downlinks["satellite"]), {"s1"})

    def test_metrics_without_contributions(self):
        """
        Tests that the values of metrics that are not numbers, or are missing,
        have no contributions, and that members may be given in lists.
        """

        def metrics(observations):
            names = set(observations["satellite"])
            return {
                "both": len(names) == 2,
                "names": ", ".join(sorted(names)),
                "second": 1.0 if "s2" in names else None,
                "mixed": timedelta(hours=1) if "s2" in names else 1.0,
                "count": len(names),
            }

        evaluation = Architecture(satellites=self.satellites).evaluate(
            self.points, START, END, metrics
        )
        without = evaluation.leave_one_out()
        self.assertEqual(list(without["both"]), [False, False])
        self.assertEqual(list(without["names"]), ["s2", "s1"])
        self.assertEqual(list(without["count contribution"]), [1, 1])
        for name in ("both", "names"):
            self.assertTrue(without[f"{name} contribution"].isna().all())
        self.assertTrue(pd.isna(without.loc["s2", "second contribution"]))
        self.assertTrue(pd.isna(without.loc["s2", "mixed contribution"]))
        stations = evaluation.with_members(self.stations, [_satellite("s3")])
        self.assertEqual(
            [member.name for member in stations.architecture.members],
            ["s1", "s2", "s3", "svalbard", "mcmurdo"],
        )


def _flow_satellite(name, crossing="10:30", rate=20e6, crosslink=False):
    """A satellite that generates data at a rate and downlinks it at 150 Mbps."""
    transmitters = [Transmitter(band="X", max_data_rate=150e6)]
    if crosslink:
        transmitters.append(
            Transmitter(band="Ka", link="crosslink", max_data_rate=300e6)
        )
    return _satellite(name, crossing).model_copy(
        update={
            "resources": SpacecraftResources(storage=100e9),
            "communications": SpacecraftCommunications(
                transmitters=transmitters, generation=DataGeneration(rate=rate)
            ),
        }
    )


def _flow_metrics(observations):
    return {
        "latency": observations["latency"].mean(),
        "lost": int(observations["lost"].sum()) if "lost" in observations else 0,
    }


class TestCrosslinkArchitecture(unittest.TestCase):
    """Tests the evaluation of architectures with crosslinks."""

    def setUp(self):
        self.points = generate_points_fibonacci_lattice(count=100)
        self.satellites = [
            _satellite("s1"),
            _satellite("s2", "13:30"),
            _satellite("s3", "16:30"),
        ]
        self.crosslinks = Crosslinks(
            min_grazing_altitude=100e3, crosslink_time=timedelta(minutes=1)
        )
        self.architecture = Architecture(
            satellites=self.satellites,
            ground_stations=[
                GroundStation(name="svalbard", latitude=78.2, longitude=15.4)
            ],
            crosslinks=self.crosslinks,
        )

    def _check_latencies(self, evaluation, satellites, start=START):
        """
        Checks that an evaluation's downlinks are the latencies of its
        observations routed through the crosslinks of satellites.
        """
        observations = evaluation.observations
        latencies = compute_latencies(
            observations.drop(
                columns=[
                    "ground_station",
                    "relay",
                    "downlink_satellite",
                    "hops",
                    "downlinked",
                    "latency",
                ]
            ),
            evaluation.downlinks,
            crosslinks=collect_crosslinks(
                satellites, start, END, min_grazing_altitude=100e3
            ),
            crosslink_time=timedelta(minutes=1),
        )
        keys = ["observed", "target_hash", "satellite"]
        expected = latencies.sort_values(keys).reset_index(drop=True)
        actual = (
            observations.rename(columns={"epoch": "observed"})
            .sort_values(keys)
            .reset_index(drop=True)
        )
        for column in ["latency", "downlink_satellite", "hops"]:
            pd.testing.assert_series_equal(
                actual[column].astype(object),
                expected[column].astype(object),
                check_names=False,
            )

    def test_latencies(self):
        evaluation = self.architecture.evaluate(self.points, START, END, _metrics)
        observations = evaluation.observations
        columns = list(observations.columns)
        self.assertEqual(
            columns[columns.index("relay") :],
            ["relay", "downlink_satellite", "hops", "downlinked", "latency"],
        )
        self._check_latencies(evaluation, self.satellites)
        self.assertGreater((observations["hops"] > 0).sum(), 0)
        plain = evaluate_architecture(
            self.architecture.model_copy(update={"crosslinks": None}),
            self.points,
            START,
            END,
            _metrics,
        )
        self.assertNotIn("hops", plain.observations.columns)
        self.assertLess(evaluation.metrics["latency"], plain.metrics["latency"])
        # without pairs, the data of each satellite is downlinked by it
        alone = evaluate_architecture(
            self.architecture.model_copy(
                update={"crosslinks": self.crosslinks.model_copy(update={"pairs": []})}
            ),
            self.points,
            START,
            END,
            _metrics,
        )
        self.assertEqual(alone.metrics["latency"], plain.metrics["latency"])
        self.assertTrue((alone.observations["hops"].dropna() == 0).all())

    def test_windows(self):
        """Tests that crosslinks are clipped to when both satellites are active."""
        architecture = self.architecture.model_copy(
            update={"windows": {"s2": ActiveWindow(start=START + 4 * HOUR)}}
        )
        evaluation = architecture.evaluate(self.points, START, END)
        parts = evaluation._parts  # pylint: disable=protected-access
        crosslinks = parts.crosslinks_of(architecture)
        of_s2 = crosslinks[
            (crosslinks["satellite"] == "s2")
            | (crosslinks["crosslink_satellite"] == "s2")
        ]
        self.assertGreater(len(of_s2), 0)
        self.assertTrue((of_s2["start"] >= pd.Timestamp(START + 4 * HOUR)).all())
        self.assertGreater(len(crosslinks), len(of_s2))

    def test_leave_one_out(self):
        evaluation = self.architecture.evaluate(self.points, START, END, _metrics)
        values = evaluation.leave_one_out(["s1", "s2", "s3"])
        for name in values.index:
            alone = evaluate_architecture(
                self.architecture.without_members(name),
                self.points,
                START,
                END,
                _metrics,
            )
            self.assertEqual(values.loc[name, "latency"], alone.metrics["latency"])
        # a satellite added links with the others
        added = evaluation.add_one([_satellite("s4", "07:30")])
        alone = evaluate_architecture(
            self.architecture.with_members(_satellite("s4", "07:30")),
            self.points,
            START,
            END,
            _metrics,
        )
        self.assertEqual(added.loc["s4", "latency"], alone.metrics["latency"])
        # (each pair's crosslinks analyzed once)
        parts = evaluation._parts  # pylint: disable=protected-access
        self.assertEqual(len(parts.crosslinks), 6)

    def test_data_flow_warning(self):
        with self.assertWarnsRegex(UserWarning, "crosslinks are ignored"):
            evaluation = evaluate_architecture(
                self.architecture,
                self.points,
                START,
                START + HOUR,
                data_flow=DataFlow(),
            )
        self.assertNotIn("hops", evaluation.observations.columns)


class TestDataFlowArchitecture(unittest.TestCase):
    """Tests the evaluation of architectures with a data flow model."""

    def setUp(self):
        self.points = generate_points_fibonacci_lattice(count=60)
        self.station = GroundStation(
            name="svalbard",
            latitude=78.2,
            longitude=15.4,
            min_elevation_angle=5,
            communications=StationCommunications(antennas=1),
        )
        self.satellites = [_flow_satellite("s1"), _flow_satellite("s2", "10:35")]
        self.architecture = Architecture(
            satellites=self.satellites, ground_stations=[self.station]
        )

    def test_default_unchanged(self):
        """
        Tests that communications do not change an evaluation by timing alone.
        """
        plain = Architecture(
            satellites=[_satellite("s1"), _satellite("s2", "10:35")],
            ground_stations=[self.station.model_copy(update={"communications": None})],
        )
        expected = evaluate_architecture(plain, self.points, START, END)
        evaluation = evaluate_architecture(self.architecture, self.points, START, END)
        pd.testing.assert_frame_equal(evaluation.observations, expected.observations)
        self.assertIsNone(evaluation.flow)
        self.assertNotIn("lost", evaluation.observations.columns)

    def test_data_flow(self):
        """
        Tests the downlinks of observations through the flow of data.
        """
        evaluation = evaluate_architecture(
            self.architecture,
            self.points,
            START,
            END,
            _flow_metrics,
            data_flow=DataFlow(),
        )
        observations = evaluation.observations
        self.assertIn("lost", observations.columns)
        self.assertIsNotNone(evaluation.flow)
        self.assertEqual(set(evaluation.flow.summary["satellite"]), {"s1", "s2"})
        delivered = observations["downlinked"].notna()
        self.assertTrue(delivered.any())
        self.assertTrue(
            (observations.loc[delivered, "ground_station"] == "svalbard").all()
        )
        # one antenna serves one satellite at a time
        schedule = evaluation.flow.schedule
        for _, run in schedule.iterrows():
            overlapping = schedule[
                (schedule["start"] < run["end"]) & (schedule["end"] > run["start"])
            ]
            self.assertEqual(len(overlapping), 1)

    def test_leave_one_out(self):
        """
        Tests that leaving out a satellite that competes for an antenna
        reduces the other's loss and latency.
        """
        evaluation = evaluate_architecture(
            self.architecture,
            self.points,
            START,
            END,
            _flow_metrics,
            data_flow=DataFlow(),
        )
        both = evaluation.flow.summary.set_index("satellite")
        alone = evaluation.without_members("s2")
        self.assertIsNotNone(alone.flow)
        one = alone.flow.summary.set_index("satellite")
        self.assertLessEqual(one.loc["s1", "lost"], both.loc["s1", "lost"])
        self.assertGreater(one.loc["s1", "delivered"], both.loc["s1", "delivered"])
        table = evaluation.leave_one_out(["s2"])
        self.assertIn("latency contribution", table.columns)

    def test_add_relay(self):
        """
        Tests that adding a relay with a crosslink reduces latency.
        """
        satellites = [
            _flow_satellite("s1", crosslink=True),
            _flow_satellite("s2", "10:35", crosslink=True),
        ]
        architecture = Architecture(
            satellites=satellites, ground_stations=[self.station]
        )
        relay = Relay(
            name="relay",
            satellites=[
                Satellite(name=f"geo{i}", orbit=GeosynchronousOrbit(longitude=lon))
                for i, lon in enumerate([-41, 174, 62])
            ],
            communications=RelayCommunications(antennas=1, feeder_rate=300e6),
        )
        evaluation = evaluate_architecture(
            architecture,
            self.points,
            START,
            END,
            _flow_metrics,
            data_flow=DataFlow(),
        )
        table = evaluation.add_one([relay])
        self.assertLess(table.loc["relay", "latency"], evaluation.metrics["latency"])
        self.assertLessEqual(table.loc["relay", "lost"], evaluation.metrics["lost"])

    def test_window(self):
        """
        Tests that a satellite generates data only in its window.
        """
        architecture = self.architecture.model_copy(
            update={"windows": {"s2": ActiveWindow(start=START + 6 * HOUR)}}
        )
        evaluation = evaluate_architecture(
            architecture, self.points, START, END, data_flow=DataFlow()
        )
        storage = evaluation.flow.storage
        s2 = storage[storage["satellite"] == "s2"]
        early = s2[s2["time"] <= pd.Timestamp(START + 6 * HOUR)]
        self.assertEqual(early["generated"].max(), 0)
        self.assertAlmostEqual(s2["generated"].iloc[-1], 20e6 * 6 * 3600)

    def test_during_contact_warning(self):
        """
        Tests a warning that during_contact is ignored with a data flow model.
        """
        with self.assertWarns(UserWarning):
            evaluate_architecture(
                self.architecture,
                self.points,
                START,
                START + HOUR,
                data_flow=DataFlow(),
                during_contact="next",
            )
        # (that of a satellite's communications, unless every satellite's is
        # the default)
        first, second = self.satellites
        playback = first.model_copy(
            update={
                "communications": first.communications.model_copy(
                    update={"during_contact": "next"}
                )
            }
        )
        with self.assertWarns(UserWarning):
            evaluate_architecture(
                self.architecture.model_copy(update={"satellites": [playback, second]}),
                self.points,
                START,
                START + HOUR,
                data_flow=DataFlow(),
            )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            evaluate_architecture(
                self.architecture,
                self.points,
                START,
                START + HOUR,
                data_flow=DataFlow(),
            )
        self.assertFalse(any("during_contact" in str(w.message) for w in caught))


if __name__ == "__main__":
    unittest.main()
