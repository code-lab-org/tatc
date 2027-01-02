"""
Unit tests for tatc.tradespace.missions.responses.options.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib.util
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point as ShapelyPoint
from shapely.geometry import box

from tatc.analysis import collect_observations, compute_event_responses
from tatc.schemas import (
    Attitude,
    AttitudeSchedule,
    CircularOrbit,
    ConicalInstrument,
    GeneralPerturbationsOrbit,
    GeosynchronousOrbit,
    Instrument,
    Point,
    PointedInstrument,
    Satellite,
)
from tatc.sizing import find_flyovers
from tatc.sizing._ground_passes import SolarLimits
from tatc.sizing.launches import find_launches
from tatc.tradespace import (
    LaunchOnDemand,
    ManeuverOnDemand,
    ResponseOption,
    compare_responses,
)

HAS_JOBLIB = importlib.util.find_spec("joblib") is not None

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
HORIZON = timedelta(days=6)
CAPE = Point(latitude=28.56, longitude=-80.58)


def _satellite(name, node=0.0, **options):
    return Satellite(
        name=name,
        orbit=CircularOrbit(
            mean_altitude=500e3,
            inclination=60,
            right_ascension_ascending_node=node,
            epoch=START,
        ),
        instruments=[Instrument(name="Camera", field_of_regard=25, **options)],
    )


def _pointed(name, node=0.0, **options):
    """A satellite with an instrument whose field of regard is not its swath."""
    return _satellite(name, node).model_copy(
        update={
            "instruments": [
                PointedInstrument(
                    name="Camera",
                    **{
                        "cross_track_field_of_view": 8,
                        "along_track_field_of_view": 2,
                        **options,
                    },
                )
            ]
        }
    )


SATELLITES = [_satellite("A"), _satellite("B", 120)]
MORE = [*SATELLITES, _satellite("C", 200)]
MANEUVER = ManeuverOnDemand(delta_v=25, notice=timedelta(hours=3))
LAUNCH = LaunchOnDemand(
    _satellite("New"),
    CAPE,
    notice=timedelta(hours=12),
    checkout=timedelta(hours=6),
    inclinations=(40, 60, 80),
    cost=30,
)


def _events(**columns):
    return gpd.GeoDataFrame(
        {
            "name": ["Los Angeles", "Lima", "Oslo", "Tokyo"],
            "onset": [START + timedelta(hours=40 * k) for k in range(4)],
            **columns,
        },
        geometry=[
            ShapelyPoint(-118.2, 34.1),
            ShapelyPoint(-77.0, -12.0),
            ShapelyPoint(10.8, 59.9),
            ShapelyPoint(139.7, 35.7),
        ],
        index=["a", "b", "c", "d"],
        crs="EPSG:4326",
    )


class TestCompareResponses(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.events = _events()
        cls.options = {
            "alone": ResponseOption(SATELLITES, annual_cost=10),
            "more": ResponseOption(MORE, annual_cost=15),
            "maneuver": ResponseOption(SATELLITES, maneuver=MANEUVER, annual_cost=11),
            "launch": ResponseOption(SATELLITES, launch=LAUNCH, annual_cost=12),
            "both": ResponseOption(SATELLITES, maneuver=MANEUVER, launch=LAUNCH),
            "ground": ResponseOption(launch=LAUNCH),
        }
        cls.comparison = compare_responses(cls.events, cls.options, HORIZON)
        cls.responses = cls.comparison.responses.set_index(["option", "event"])

    def test_alone(self):
        # those of the observations of the satellites
        expected = compute_event_responses(
            collect_observations(
                list(self.events.geometry),
                SATELLITES,
                START,
                self.events.onset.max() + HORIZON,
            ),
            self.events.assign(expires=self.events.onset + HORIZON),
        )
        found = self.responses.loc["alone"]
        self.assertEqual(list(found.index), list("abcd"))
        self.assertEqual(list(found.looks), list(expected.looks))
        difference = (found.first_look - expected.first_look).abs()
        self.assertLess(difference.max(), timedelta(seconds=1))
        self.assertTrue(found.maneuvered.isna().all())
        self.assertTrue(found.liftoff.isna().all())
        self.assertEqual(found.delta_v.sum(), 0)
        self.assertEqual(list(found.name), list(self.events.name))

    def test_no_later(self):
        # no option is later than the satellites alone
        alone = self.responses.loc["alone"].response.fillna(HORIZON)
        for name in ("more", "maneuver", "launch", "both"):
            with self.subTest(name):
                waits = self.responses.loc[name].response.fillna(HORIZON)
                self.assertTrue((waits <= alone).all())
        for name in ("maneuver", "launch"):
            self.assertTrue(
                (
                    self.responses.loc["both"].response
                    <= self.responses.loc[name].response
                ).all()
            )

    def test_maneuver(self):
        found = self.responses.loc["maneuver"]
        moved = found[found.maneuvered.notna()]
        alone = self.responses.loc["alone"].loc[moved.index]
        self.assertGreater(len(moved), 0)
        self.assertTrue((moved.delta_v > 0).all())
        self.assertTrue((moved.delta_v <= MANEUVER.delta_v + 0.1).all())
        self.assertTrue((moved.response > MANEUVER.notice).all())
        self.assertTrue((moved.response < alone.response.fillna(HORIZON)).all())
        self.assertEqual(list(moved.satellite), list(moved.maneuvered))
        self.assertTrue((found.delta_v[found.maneuvered.isna()] == 0).all())

    def test_tolerance(self):
        # a longer tolerance saves delta-v, and a zero one is the soonest
        found = [
            compare_responses(
                self.events,
                {
                    "maneuver": ResponseOption(
                        SATELLITES,
                        maneuver=ManeuverOnDemand(
                            delta_v=25, tolerance=timedelta(hours=hours)
                        ),
                    )
                },
                HORIZON,
            ).responses
            for hours in (0, 30)
        ]
        self.assertGreater(found[0].delta_v.sum(), found[1].delta_v.sum())
        self.assertTrue((found[0].response <= found[1].response).all())

    def test_launch(self):
        for name in ("launch", "ground"):
            found = self.responses.loc[name]
            launched = found[found.liftoff.notna()]
            self.assertGreater(len(launched), 0)
            self.assertTrue((launched.liftoff >= launched.onset + LAUNCH.notice).all())
            self.assertTrue((launched.satellite == "New").all())
            self.assertTrue(
                (launched.first_look >= launched.liftoff + LAUNCH.checkout).all()
            )
        self.assertTrue(self.responses.loc["ground"].liftoff.notna().all())

    def test_launch_without_observation(self):
        # no launch of a satellite that would not observe the event as it passes
        option = ResponseOption(
            launch=LaunchOnDemand(
                _satellite("New", min_access_time=timedelta(hours=1)),
                CAPE,
                notice=LAUNCH.notice,
            )
        )
        found = compare_responses(self.events, {"launch": option}, HORIZON).responses
        self.assertTrue(found.liftoff.isna().all())
        self.assertTrue(found.first_look.isna().all())

    def test_min_gain(self):
        option = ResponseOption(
            SATELLITES,
            launch=LaunchOnDemand(
                LAUNCH.satellite, CAPE, notice=LAUNCH.notice, min_gain=HORIZON
            ),
        )
        found = compare_responses(self.events, {"launch": option}, HORIZON).responses
        alone = self.responses.loc["alone"]
        self.assertTrue(found.liftoff[alone.looks.to_numpy() > 0].isna().all())

    def test_observations(self):
        # the responses follow from the observations of each option
        for name in self.options:
            made = self.comparison.observations
            made = made[made.option == name]
            answered = compute_event_responses(made, self.events, event_column="event")
            pd.testing.assert_series_equal(
                answered.response, self.responses.loc[name].response, check_names=False
            )

    def test_summarize(self):
        summary = self.comparison.summarize(
            quantiles=(0.5, 1), deadline=timedelta(days=1)
        )
        self.assertEqual(list(summary.index), list(self.options))
        waits = self.responses.loc["maneuver"].response.sort_values()
        row = summary.loc["maneuver"]
        self.assertEqual(row["response p50"], waits.iloc[1])
        self.assertEqual(row["response p100"], waits.iloc[3])
        self.assertEqual(row["within_deadline"], np.mean(waits <= timedelta(days=1)))
        self.assertEqual(row["observed"], 1)
        self.assertEqual(summary.loc["ground", "launched"], 1)
        with self.assertRaises(ValueError):
            self.comparison.summarize(quantiles=[2])

    def test_unobserved(self):
        # quantiles among the events not observed have no time
        comparison = compare_responses(
            _events(expires=[START + timedelta(hours=40 * k + 1) for k in range(4)]),
            {"ground": ResponseOption(launch=LAUNCH), "none": ResponseOption()},
            HORIZON,
        )
        summary = comparison.summarize()
        self.assertTrue((summary.observed == 0).all())
        self.assertTrue(summary["response p50"].isna().all())
        self.assertEqual(comparison.responses.looks.sum(), 0)
        self.assertEqual(len(comparison.observations), 0)
        self.assertIn("expires", comparison.responses.columns)

    def test_annual_costs(self):
        costs = self.comparison.compute_annual_costs([0, 2])
        launched = self.responses.loc["launch"].liftoff.notna().mean()
        self.assertEqual(list(costs.alone), [10, 10])
        self.assertAlmostEqual(costs.launch[2], 12 + 2 * 30 * launched)
        self.assertEqual(costs.ground[2], 60)
        with self.assertRaises(ValueError):
            self.comparison.compute_annual_costs([-1])

    @unittest.skipUnless(HAS_JOBLIB, "requires joblib")
    def test_parallel(self):
        other = compare_responses(self.events, self.options, HORIZON, n_jobs=2)
        pd.testing.assert_frame_equal(
            pd.DataFrame(other.responses.drop(columns="geometry")),
            pd.DataFrame(self.comparison.responses.drop(columns="geometry")),
        )

    def test_as_intervals(self):
        """An event that begins in a long view is observed at once, whatever the
        horizon, for which no satellite moves or is launched."""
        geostationary = Satellite(
            name="High",
            orbit=GeosynchronousOrbit(longitude=-75, epoch=START),
            instruments=[Instrument(name="Imager", field_of_regard=18)],
        )
        options = {
            "high": ResponseOption([geostationary]),
            "launch": ResponseOption([geostationary], launch=LAUNCH),
        }
        events = _events().loc[["b"]]
        for days in (2, 4):
            horizon = timedelta(days=days)
            middle = compare_responses(events, options, horizon).responses
            np.testing.assert_allclose(middle["response"][0] / horizon, 0.5, atol=1e-3)
            self.assertFalse(pd.isna(middle["liftoff"][1]))
            found = compare_responses(events, options, horizon, as_intervals=True)
            self.assertTrue((found.responses["response"] == timedelta(0)).all())
            self.assertTrue(found.responses["liftoff"].isna().all())
            self.assertEqual(list(found.responses["satellite"]), ["High"] * 2)

    def test_starts_of_views(self):
        """The responses by the starts of views are those of the observations, some of
        minutes sooner than by their middles."""
        options = {"alone": ResponseOption(SATELLITES), "none": ResponseOption([])}
        middle = compare_responses(_events(), options, HORIZON).responses
        found = compare_responses(_events(), options, HORIZON, as_intervals=True)
        made = found.observations
        answered = compute_event_responses(
            made, _events(), event_column="event", as_intervals=True
        )
        sooner = (middle["response"] - found.responses["response"]).dropna()
        self.assertEqual(
            list(found.responses["response"][:4]), list(answered["response"])
        )
        self.assertEqual(len(sooner), 3)
        self.assertTrue((sooner > timedelta(0)).all())
        self.assertTrue((sooner < timedelta(minutes=10)).all())
        self.assertTrue(found.responses["response"][4:].isna().all())

    def test_sunlit(self):
        # an optical instrument is flown over in daylight, at least most often
        lit = [
            _satellite(name, node, req_target_sunlit=True)
            for name, node in (("A", 0), ("B", 120))
        ]
        found = compare_responses(
            self.events,
            {
                "both": ResponseOption(
                    lit,
                    maneuver=MANEUVER,
                    launch=LaunchOnDemand(
                        _satellite("New", req_target_sunlit=True),
                        CAPE,
                        notice=timedelta(hours=12),
                        inclinations=(40, 60, 80),
                    ),
                )
            },
            HORIZON,
        ).responses
        self.assertTrue((found.looks > 0).all())

    def test_inclinations(self):
        # more inclinations are never later, and all give a launch that observes
        def launch(inclinations):
            satellite = _pointed("New", roll_angle=30, field_of_regard=68)
            return ResponseOption(
                launch=LaunchOnDemand(
                    satellite, CAPE, notice=LAUNCH.notice, inclinations=inclinations
                )
            )

        given = (40, 50, 60, 70, 80, 90)
        found = compare_responses(
            self.events,
            {
                "all": launch(np.array(given)),
                **{str(value): launch([value]) for value in given},
            },
            HORIZON,
        ).responses.set_index(["option", "event"])
        every = found.loc["all"]
        self.assertTrue(every.liftoff.notna().all())
        for value in given:
            alone = found.loc[str(value)].response.fillna(HORIZON)
            self.assertTrue((every.response <= alone).all())

    def test_pointed(self):
        # the swath is that of the field of view, at its roll angle
        for options in ({}, {"roll_angle": -25}, {"roll_angle": 25, "pitch_angle": 20}):
            satellites = [_pointed("A", **options), _pointed("B", 120, **options)]
            found = compare_responses(
                self.events,
                {
                    "alone": ResponseOption(satellites),
                    "maneuver": ResponseOption(satellites, maneuver=MANEUVER),
                },
                HORIZON,
            ).summarize()
            with self.subTest(**options):
                self.assertGreaterEqual(found.maneuvered["maneuver"], 0.5)
                self.assertGreater(found.observed["maneuver"], found.observed["alone"])

    def test_light(self):
        # limits of the sun's elevation, and darkness, as sunlight
        for options in (
            {"min_target_solar_elevation": 0},
            {"min_target_solar_elevation": 5},
            {"req_target_sunlit": True, "min_target_solar_elevation": 5},
            {"req_target_sunlit": False},
        ):
            launch = LaunchOnDemand(
                _satellite("New", **options),
                CAPE,
                notice=LAUNCH.notice,
                inclinations=LAUNCH.inclinations,
            )
            found = compare_responses(
                self.events, {"launch": ResponseOption(launch=launch)}, HORIZON
            ).responses
            with self.subTest(**options):
                self.assertTrue(found.liftoff.notna().all())

    def test_same_model(self):
        # a maneuver of almost no delta-v changes little, though maneuvers are planned
        # without the drag, or the repeat cycle, of the orbits
        events = self.events.assign(onset=self.events.onset + timedelta(days=60))
        for drag, options in (
            (3e-4, {}),
            (0, {"remove_drag": True, "repeat_cycle": timedelta(days=5)}),
        ):
            satellites = []
            for satellite in SATELLITES:
                element = satellite.orbit.to_gp_orbit().elements[0]
                orbit = GeneralPerturbationsOrbit(
                    elements=[element.model_copy(update={"bstar": drag})], **options
                )
                satellites.append(satellite.model_copy(update={"orbit": orbit}))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                found = compare_responses(
                    events,
                    {
                        "alone": ResponseOption(satellites),
                        "maneuver": ResponseOption(
                            satellites, maneuver=ManeuverOnDemand(delta_v=0.01)
                        ),
                    },
                    HORIZON,
                ).responses.set_index(["option", "event"])
                recorded = compute_event_responses(
                    collect_observations(
                        list(events.geometry),
                        satellites,
                        events.onset.min(),
                        events.onset.max() + HORIZON,
                    ),
                    events.assign(expires=events.onset + HORIZON),
                )
            self.assertTrue(found.maneuvered.isna().all())
            alone = found.loc["alone"]
            self.assertEqual(list(alone.looks), list(recorded.looks))
            difference = (alone.first_look - recorded.first_look).abs().max()
            self.assertLess(difference, timedelta(minutes=1))

    def test_decayed(self):
        # a satellite that has decayed by the event neither observes nor maneuvers
        orbit = CircularOrbit(mean_altitude=300e3, inclination=60, epoch=START)
        element = orbit.to_gp_orbit().elements[0].model_copy(update={"bstar": 1e-3})
        satellite = SATELLITES[0].model_copy(
            update={"orbit": GeneralPerturbationsOrbit(elements=[element])}
        )
        events = self.events.assign(onset=self.events.onset + timedelta(days=90))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            found = compare_responses(
                events,
                {"maneuver": ResponseOption([satellite], maneuver=MANEUVER)},
                HORIZON,
            ).responses
        self.assertEqual(found.looks.sum(), 0)
        self.assertTrue(found.maneuvered.isna().all())

    def test_min_access_time(self):
        # flyovers near the edge of a swath, which are too short, are not planned
        satellites = [
            _satellite(name, node, min_access_time=timedelta(seconds=25))
            for name, node in (("A", 0), ("B", 120))
        ]
        found = compare_responses(
            self.events,
            {
                "maneuver": ResponseOption(satellites, maneuver=MANEUVER),
                "launch": ResponseOption(
                    launch=LaunchOnDemand(
                        satellites[0].model_copy(update={"name": "New"}),
                        CAPE,
                        notice=LAUNCH.notice,
                    )
                ),
            },
            HORIZON,
        ).responses.set_index("option")
        self.assertTrue((found.loc["maneuver"].looks > 0).all())
        self.assertEqual(found.loc["maneuver"].maneuvered.notna().sum(), 3)
        self.assertEqual(found.loc["launch"].liftoff.notna().sum(), 3)

    def test_attitude_schedule(self):
        # the view of each attitude, and none as the satellite does not observe
        def launch(*segments):
            attitude = AttitudeSchedule(
                segments=[
                    {
                        "start": START + timedelta(hours=hours),
                        "attitude": Attitude(roll_angle=roll),
                        "observing": observing,
                    }
                    for hours, roll, observing in segments
                ]
            )
            satellite = _pointed("New").model_copy(update={"attitude": attitude})
            return ResponseOption(
                launch=LaunchOnDemand(
                    satellite, CAPE, notice=LAUNCH.notice, checkout=LAUNCH.checkout
                )
            )

        found = compare_responses(
            self.events.iloc[:1],
            {
                "right": launch((0, 30, True)),
                "left": launch((0, -30, True)),
                # (an attitude of the first hours, before the launch, does not matter)
                "turned": launch((0, -30, True), (6, 30, True)),
                "silent": launch((0, 30, True), (6, 30, False), (72, 30, True)),
            },
            HORIZON,
        ).responses.set_index("option")
        self.assertTrue(found.liftoff.notna().all())
        self.assertNotEqual(found.first_look["right"], found.first_look["left"])
        self.assertEqual(found.first_look["turned"], found.first_look["right"])
        self.assertGreaterEqual(found.first_look["silent"], START + timedelta(hours=72))

    def test_launch_of_old_elements(self):
        # the drag of an element set of long ago does not matter to a launch
        element = _satellite("New").orbit.to_gp_orbit().elements[0]
        found = []
        for drag in (0, 1e-3):
            orbit = GeneralPerturbationsOrbit(
                elements=[element.model_copy(update={"bstar": drag})]
            )
            satellite = _pointed("New", roll_angle=20).model_copy(
                update={"orbit": orbit}
            )
            launch = LaunchOnDemand(satellite, CAPE, notice=LAUNCH.notice)
            events = self.events.assign(onset=self.events.onset + timedelta(days=900))
            found.append(
                compare_responses(
                    events, {"launch": ResponseOption(launch=launch)}, HORIZON
                ).responses
            )
        self.assertGreaterEqual(found[0].liftoff.notna().sum(), 2)
        pd.testing.assert_series_equal(found[0].liftoff, found[1].liftoff)

    def test_launch_into_light(self):
        # the launch waits for its satellite to be in sunlight, or in the shadow
        def launch(**options):
            satellite = _satellite("New", **options)
            return ResponseOption(
                launch=LaunchOnDemand(
                    satellite, CAPE, notice=LAUNCH.notice, checkout=LAUNCH.checkout
                )
            )

        found = compare_responses(
            self.events,
            {
                "any": launch(),
                "lit": launch(req_self_sunlit=True),
                "shaded": launch(req_self_sunlit=False),
                # (a place in sunlight has the satellite above it in sunlight)
                "day": launch(req_self_sunlit=True, req_target_sunlit=True),
            },
            HORIZON,
        ).responses.set_index(["option", "event"])
        slack = timedelta(minutes=2)
        response = found.response.fillna(HORIZON)
        self.assertTrue((response["lit"] < HORIZON).sum() >= 3)
        self.assertTrue((response["lit"] <= response["day"] + slack).all())
        either = np.minimum(response["lit"], response["shaded"])
        self.assertTrue(((either - response["any"]).abs() <= slack).all())
        # (within the day for which the launch may wait)
        self.assertTrue(
            (response["shaded"] <= response["any"] + timedelta(days=1) + slack).all()
        )

    def test_name_of_geometry(self):
        options = {"maneuver": self.options["maneuver"]}
        found = compare_responses(
            self.events.rename_geometry("place"), options, HORIZON
        ).responses
        self.assertEqual(found.geometry.name, "place")
        self.assertEqual(list(found.geometry), list(self.events.geometry))
        self.assertEqual(list(found.looks), list(self.responses.loc["maneuver"].looks))

    def test_labels_of_tuples(self):
        labels = pd.MultiIndex.from_tuples([("x", 1), ("x", 2), ("y", 1), ("y", 2)])
        options = {"alone": ResponseOption(SATELLITES)}
        found = compare_responses(self.events.set_axis(labels), options, HORIZON)
        self.assertEqual(list(found.responses.event), list(labels))
        self.assertEqual(
            list(found.responses.looks), list(self.responses.loc["alone"].looks)
        )
        self.assertTrue(set(found.observations.event) <= set(labels))

    def test_invalid(self):
        option = {"alone": ResponseOption(SATELLITES)}
        for events in (
            self.events.iloc[:0],
            self.events.drop(columns="onset"),
            self.events.assign(onset=pd.NaT),
            self.events.assign(expires=START - timedelta(days=1)),
            self.events.assign(looks=1),
            self.events.set_axis(["a", "a", "b", "c"]),
            self.events.set_geometry([box(0, 0, 1, 1)] * 4),
        ):
            with self.assertRaises(ValueError):
                compare_responses(events, option, HORIZON)
        for arguments in (
            {"options": {}},
            {"horizon": timedelta(0)},
            {"n_jobs": 0},
        ):
            with self.assertRaises(ValueError):
                compare_responses(
                    **{
                        "events": self.events,
                        "options": option,
                        "horizon": HORIZON,
                        **arguments,
                    }
                )
        with self.assertRaises(ValueError):
            ResponseOption([SATELLITES[0], SATELLITES[0]])
        with self.assertRaises(ValueError):
            ResponseOption(maneuver=MANEUVER)
        with self.assertRaises(ValueError):
            ManeuverOnDemand(delta_v=-1)
        with self.assertRaises(ValueError):
            ManeuverOnDemand(delta_v=1, notice=timedelta(hours=-1))
        with self.assertRaises(ValueError):
            LaunchOnDemand(LAUNCH.satellite, CAPE, notice=timedelta(hours=-1))
        with self.assertRaises(ValueError):
            LaunchOnDemand(
                LAUNCH.satellite, CAPE, notice=timedelta(0), inclinations=np.array([])
            )
        with self.assertRaisesRegex(ValueError, "name of another"):
            compare_responses(
                self.events,
                {"launch": ResponseOption([_satellite("New", 77)], launch=LAUNCH)},
                HORIZON,
            )


def _draw_satellite(generator):
    """A satellite of a random orbit, with a random instrument and attitude."""

    def draw(low, high):
        return float(generator.uniform(low, high))

    options = {}
    if generator.random() < 0.3:
        options["min_access_time"] = timedelta(seconds=draw(10, 50))
    limits = generator.integers(6)
    if limits == 0:
        options["req_target_sunlit"] = bool(generator.integers(2))
    elif limits == 1:
        options["min_target_solar_elevation"] = draw(0, 25)
    elif limits == 2:
        options["req_self_sunlit"] = bool(generator.integers(2))
    kind = generator.integers(3)
    if kind == 0:
        instrument = Instrument(name="Any", field_of_regard=draw(20, 80), **options)
    elif kind == 1:
        instrument = ConicalInstrument(
            name="Conical",
            cone_angle=draw(20, 50),
            along_track_field_of_view=2,
            scan_center_azimuth=float(generator.choice([0, 60, 180])),
            scan_half_width=draw(30, 80),
            **options,
        )
    else:
        if generator.random() < 0.5:
            options["roll_angle_profile"] = [
                (float(angle), draw(-30, 30)) for angle in (0, 90, 180, 270)
            ]
        instrument = PointedInstrument(
            name="Pointed",
            cross_track_field_of_view=draw(8, 40),
            along_track_field_of_view=2,
            pitch_angle=draw(-40, 40),
            view_geometry=str(generator.choice(["frame", "scan"])),
            **options,
        )
    attitude = None
    if generator.random() < 0.3:
        attitude = AttitudeSchedule(
            segments=[
                {
                    "start": START + timedelta(hours=hours),
                    "attitude": Attitude(roll_angle=draw(-30, 30)),
                }
                for hours in (0, draw(4, 24), draw(25, 48))
            ]
        )
    return Satellite(
        name="Random",
        orbit=CircularOrbit(
            mean_altitude=draw(450e3, 900e3),
            inclination=float(generator.choice([45, 60, 75, 97.6])),
            right_ascension_ascending_node=draw(0, 360),
            true_anomaly=draw(0, 360),
            epoch=START,
        ),
        instruments=[instrument],
        attitude=attitude,
    )


class TestSoonest(unittest.TestCase):
    """
    Responses of random satellites to random events are no later than the soonest of a
    search that knows nothing of where and when their instruments see: of all flyovers
    within their fields of regard, by whether each is observed.
    """

    horizon = timedelta(days=3)
    slack = timedelta(minutes=30)
    """The most by which a response may be later, for a tolerance of maneuvers of a
    quarter of an hour and the difference of a flyover from its observation."""

    def _respond(self, generator, satellite, option):
        """Gets a place and the response to an event there (the horizon for none)."""
        place = Point(
            latitude=float(generator.uniform(-40, 40)),
            longitude=float(generator.uniform(-180, 180)),
        )
        event = gpd.GeoDataFrame(
            {"onset": [START]},
            geometry=[ShapelyPoint(place.longitude, place.latitude)],
            crs="EPSG:4326",
        )
        found = compare_responses(event, {"option": option}, self.horizon)
        return place, found.responses.iloc[0]

    def _get_soonest(self, place, satellite, flyovers, latest):
        """Gets the first of flyovers (orbits, times, and starts) that is observed."""
        for orbit, time, start in flyovers:
            if time >= latest:
                return None
            looks = collect_observations(
                ShapelyPoint(place.longitude, place.latitude),
                satellite.model_copy(update={"orbit": orbit()}),
                max(start, time - timedelta(minutes=30)),
                time + timedelta(minutes=30),
            )
            if ((looks.epoch - time).abs() <= timedelta(minutes=15)).any():
                return time
        return None

    def _check(self, satellite, place, response, flyovers):
        """Checks that no flyover is observed much sooner than a response."""
        latest = START + response.response if response.looks else START + self.horizon
        soonest = self._get_soonest(place, satellite, flyovers, latest - self.slack)
        self.assertIsNone(soonest, f"{satellite.instruments[0]} at {place} by {latest}")

    def test_maneuvers(self):
        generator = np.random.default_rng(0)
        maneuvered = 0
        for case in range(20):
            satellite = _draw_satellite(generator)
            orbit = satellite.orbit
            plan = ManeuverOnDemand(delta_v=40, tolerance=timedelta(minutes=15))
            place, found = self._respond(
                generator, satellite, ResponseOption([satellite], maneuver=plan)
            )
            maneuvered += found.maneuvered is not None
            self.assertLessEqual(found.delta_v, plan.delta_v * (1 + 1e-3))
            half = satellite.instruments[0].get_swath_width(orbit.mean_altitude) / 2
            # (but not those at the limits of the delta-v)
            flyovers = [
                flyover
                for offset in np.arange(-half + 50e3, half - 20e3, 100e3)
                for flyover in find_flyovers(
                    orbit,
                    place,
                    START,
                    START + self.horizon,
                    swath_width=30e3,
                    swath_offset=float(offset),
                    delta_v=0.9 * plan.delta_v,
                )
            ]
            flyovers.sort(key=lambda flyover: flyover.time)
            with self.subTest(case=case):
                self._check(
                    satellite,
                    place,
                    found,
                    (
                        (lambda item=item: item.get_transfer().orbit, item.time, START)
                        for item in flyovers
                    ),
                )
        self.assertGreater(maneuvered, 5)

    def test_launches(self):
        generator = np.random.default_rng(1)
        launched = 0
        for case in range(12):
            satellite = _draw_satellite(generator)
            plan = LaunchOnDemand(
                satellite,
                CAPE,
                notice=timedelta(hours=6),
                checkout=timedelta(hours=2),
                inclinations=(45, 97.6),
            )
            place, found = self._respond(
                generator, satellite, ResponseOption(launch=plan)
            )
            launched += pd.notna(found.liftoff)
            altitude = satellite.orbit.mean_altitude
            launches = find_launches(
                CAPE,
                place,
                START + plan.notice,
                altitude=altitude,
                inclination=plan.inclinations,
                swath_width=satellite.instruments[0].get_swath_width(altitude),
                window=plan.window,
                checkout=plan.checkout,
                horizon=self.horizon - plan.notice,
                light=SolarLimits.of(None, None, None),
                repeat=timedelta(hours=3),
            )
            with self.subTest(case=case):
                self._check(
                    satellite,
                    place,
                    found,
                    (
                        (lambda item=item: item.orbit, item.flyover, item.ready)
                        for item in launches
                    ),
                )
        self.assertGreater(launched, 8)
