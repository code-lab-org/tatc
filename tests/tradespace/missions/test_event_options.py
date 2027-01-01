"""
Unit tests for tatc.tradespace.missions.event_options.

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
    CircularOrbit,
    GeneralPerturbationsOrbit,
    Instrument,
    Point,
    PointedInstrument,
    Satellite,
)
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
