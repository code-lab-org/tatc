"""
Unit tests for tatc.sizing.launches.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np

from tatc.analysis import collect_observations
from tatc.schemas import Instrument, Point, Satellite
from tatc.sizing import compute_launch_orbit, plan_launch
from tatc.sizing._ground_passes import SolarLimits, get_solar_elevation
from tatc.sizing.launches import find_launches

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
CAPE = Point(latitude=28.56, longitude=-80.58)
VANDENBERG = Point(latitude=34.63, longitude=-120.61)
HOUSTON = Point(latitude=29.76, longitude=-95.37)


def _plan(place=HOUSTON, **options):
    return plan_launch(
        options.pop("site", CAPE),
        place,
        START,
        **{
            "altitude": 500e3,
            "inclination": [30, 45, 60],
            "swath_width": 150e3,
            **options,
        },
    )


def _observe(launch, place=HOUSTON, swath_width=160e3, end=None):
    satellite = Satellite(
        name="Imager",
        orbit=launch.orbit,
        instruments=[Instrument(name="Camera").with_swath_width(500e3, swath_width)],
    )
    end = launch.flyover + timedelta(minutes=5) if end is None else end
    return collect_observations(place, satellite, launch.ready, end)


class TestComputeLaunchOrbit(unittest.TestCase):
    def test_passes_site(self):
        # the satellite passes over the site, northward or southward, after the lag
        lag = timedelta(minutes=4)
        for site, inclination in ((CAPE, 51.6), (VANDENBERG, 97.4), (CAPE, 28.5)):
            for ascending in (True, False):
                orbit = compute_launch_orbit(
                    site,
                    START,
                    altitude=500e3,
                    inclination=inclination,
                    ascending=ascending,
                )
                track = orbit.to_gp_orbit().get_orbit_track(
                    [START + lag, START + lag + timedelta(seconds=10)]
                )
                latitudes = track.subpoint().latitude.degrees
                longitude = track.subpoint().longitude.degrees[0]
                self.assertAlmostEqual(latitudes[0], site.latitude, delta=0.25)
                self.assertAlmostEqual(longitude, site.longitude, delta=0.25)
                if inclination > 30:
                    self.assertEqual(latitudes[1] > latitudes[0], ascending)

    def test_dragon(self):
        # Crew-13 (1 October 2026, 15:10:06) to the ISS, whose node was at 133.3 degrees
        orbit = compute_launch_orbit(
            CAPE,
            datetime(2026, 10, 1, 15, 10, 6, tzinfo=timezone.utc),
            altitude=417e3,
            inclination=51.63,
        )
        self.assertAlmostEqual(orbit.right_ascension_ascending_node, 133.3, delta=0.5)

    def test_out_of_reach(self):
        for inclination in (20, 160):
            with self.assertRaisesRegex(ValueError, "without a change of plane"):
                compute_launch_orbit(
                    CAPE, START, altitude=500e3, inclination=inclination
                )
        with self.assertRaises(ValueError):
            compute_launch_orbit(
                CAPE, START.replace(tzinfo=None), altitude=500e3, inclination=60
            )


class TestPlanLaunch(unittest.TestCase):
    def test_observed(self):
        # the first observation is at the flyover planned
        for checkout in (timedelta(0), timedelta(hours=10)):
            launch = _plan(checkout=checkout)
            self.assertEqual(launch.liftoff, START)
            self.assertEqual(launch.ready, START + max(checkout, timedelta(minutes=4)))
            looks = _observe(launch)
            self.assertEqual(len(looks), 1)
            error = (looks.epoch[0] - launch.flyover).total_seconds()
            self.assertLess(abs(error), 20)
            self.assertLess(launch.distance, 75e3 + 1)

    def test_soonest(self):
        # none of the inclinations and directions passes sooner
        launch = _plan(checkout=timedelta(hours=5))
        for inclination in (30, 45, 60):
            for ascending in (True, False):
                other = _plan(
                    checkout=timedelta(hours=5),
                    inclination=inclination,
                    directions=[ascending],
                )
                if other is None:
                    continue
                self.assertEqual(other.orbit.inclination, inclination)
                self.assertEqual(other.ascending, ascending)
                self.assertGreaterEqual(other.flyover, launch.flyover)

    def test_any_time(self):
        # the ground track does not depend on the time of the liftoff
        waits = {
            round((launch.flyover - launch.liftoff).total_seconds())
            for launch in (
                plan_launch(
                    CAPE,
                    HOUSTON,
                    START + timedelta(hours=hours),
                    altitude=500e3,
                    inclination=45,
                    swath_width=150e3,
                )
                for hours in (0, 7, 100)
            )
        }
        self.assertEqual(len(waits), 1)

    def test_sunlit(self):
        launch = _plan(checkout=timedelta(hours=8), sunlit=True)
        self.assertGreaterEqual(
            launch.flyover, _plan(checkout=timedelta(hours=8)).flyover
        )
        # (Houston is about 6.4 hours behind)
        hour = (launch.flyover - timedelta(hours=6, minutes=21)).hour
        self.assertTrue(6 <= hour < 18, hour)
        self.assertEqual(len(_observe(launch)), 1)
        # without a wait, a later revolution may have to do
        self.assertGreaterEqual(
            _plan(
                checkout=timedelta(hours=8), sunlit=True, window=timedelta(0)
            ).flyover,
            launch.flyover,
        )

    def test_light(self):
        # the launch waits for the light, or the dark, that is required
        for options, low, high in (
            ({"sunlit": True}, 0, 90),
            ({"sunlit": False}, -90, 0),
            ({"min_solar_elevation": 20}, 20, 90),
            ({"max_solar_elevation": -12}, -90, -12),
            ({"min_solar_elevation": 5, "max_solar_elevation": 10}, 5, 10),
        ):
            with self.subTest(**options):
                launch = _plan(checkout=timedelta(hours=8), **options)
                seconds = (launch.flyover - START).total_seconds()
                elevation = float(get_solar_elevation(HOUSTON, START, seconds))
                self.assertGreater(elevation, low - 0.01)
                self.assertLess(elevation, high + 0.01)
        with self.assertRaises(ValueError):
            _plan(min_solar_elevation=10, max_solar_elevation=5)

    def test_every_launch(self):
        # all flyovers, in order, of which the first is that of the plan
        launches = list(
            find_launches(
                CAPE,
                HOUSTON,
                START,
                altitude=500e3,
                inclination=[30, 45, 60],
                swath_width=150e3,
                window=timedelta(days=1),
                checkout=timedelta(0),
                horizon=timedelta(days=7),
                light=SolarLimits.of(None, None, None),
            )
        )
        self.assertEqual(launches[0], _plan())
        times = [launch.flyover for launch in launches]
        self.assertEqual(times, sorted(times))
        self.assertEqual(
            {launch.orbit.inclination for launch in launches}, {30, 45, 60}
        )

    def test_swath_offset(self):
        launch = _plan(swath_width=100e3, swath_offset=-400e3)
        self.assertLess(abs(launch.distance - 400e3), 50e3 + 1)

    def test_numpy_inclinations(self):
        for inclination in (np.int64(45), np.float64(45), np.array([45, 20])):
            self.assertEqual(_plan(inclination=inclination), _plan(inclination=45))

    def test_reach(self):
        # inclinations out of reach of the site are left out, unless all are
        self.assertEqual(
            _plan(inclination=[10, 45]).orbit.inclination,
            45,
        )
        for inclination in (10, [10, 20], []):
            with self.assertRaises(ValueError):
                _plan(inclination=inclination)
        # a place too far north for the orbits
        self.assertIsNone(_plan(Point(latitude=75, longitude=0)))
        # or none in time
        self.assertIsNone(_plan(horizon=timedelta(minutes=5)))

    def test_invalid(self):
        for options in (
            {"swath_width": 0},
            {"checkout": timedelta(hours=-1)},
            {"window": timedelta(hours=-1)},
            {"horizon": timedelta(0)},
        ):
            with self.subTest(**options), self.assertRaises(ValueError):
                _plan(**options)

    def test_southern(self):
        # from and to the southern hemisphere, by a retrograde orbit
        mahia, sydney = (
            Point(latitude=-39.26, longitude=177.87),
            Point(latitude=-33.87, longitude=151.21),
        )
        launch = _plan(sydney, site=mahia, inclination=97.5)
        looks = _observe(launch, sydney)
        self.assertLess(
            (looks.epoch - launch.flyover).abs().min(), timedelta(seconds=20)
        )
        self.assertTrue(math.isfinite(launch.distance))
