"""
Unit tests for tatc.sizing.flyovers.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from dataclasses import replace
from datetime import datetime, timedelta, timezone

import numpy as np

from tatc.constants import EARTH_FLATTENING, EARTH_MEAN_RADIUS, de421
from tatc.analysis import collect_observations
from tatc.schemas import (
    CircularOrbit,
    GeneralPerturbationsOrbit,
    Instrument,
    MolniyaOrbit,
    Point,
    PointedInstrument,
    Satellite,
)
from tatc.sizing import OrbitError, find_flyovers, plan_transfer
from tatc.sizing._ground_passes import SolarLimits, get_solar_elevation
from tatc.sizing.flyovers import _get_drifts, search_flyovers

START = datetime(2026, 3, 1, tzinfo=timezone.utc)
PLACE = Point(latitude=34.05, longitude=-118.24)


def _orbit(**changes):
    return CircularOrbit(
        **{"mean_altitude": 500e3, "inclination": 60, "epoch": START, **changes}
    )


def _find(orbit=None, days=7, **options):
    return find_flyovers(
        _orbit() if orbit is None else orbit,
        options.pop("place", PLACE),
        START,
        START + timedelta(days=days),
        **{"swath_width": 150e3, **options},
    )


class TestFindFlyovers(unittest.TestCase):
    def test_los_angeles(self):
        # McGrath and Macdonald (2016): the passes of a satellite in the orbit of the
        # ISS over Los Angeles without a maneuver, and the soonest after the second by
        # drifts at lower altitudes, by 43, 55, and 63 meters per second
        start = datetime(1990, 1, 1, tzinfo=timezone.utc)
        latitude, inclination = math.radians(34.0522), math.radians(51.6431)
        j2, radius, sine = 1.0827e-3, 6371e3, math.sin(inclination) ** 2
        # the paper's semimajor axis is osculating, at the equator, and that of TAT-C is
        # of the mean motion with the effect of the oblateness
        axis = 6773e3 - 1.5 * j2 * radius**2 / 6773e3 * sine
        axis *= (1 + 1.5 * j2 * (radius / axis) ** 2 * (1 - 1.5 * sine)) ** (-2 / 3)
        orbit = CircularOrbit(
            mean_altitude=axis - EARTH_MEAN_RADIUS,
            inclination=math.degrees(inclination),
            epoch=start,
        )
        # the paper's latitude is geocentric, and its swath is along the parallel
        place = Point(
            latitude=math.degrees(
                math.atan(math.tan(latitude) / (1 - EARTH_FLATTENING) ** 2)
            ),
            longitude=-118.2437,
        )
        swath_width = 184e3 * math.sqrt(
            1 - (math.cos(inclination) / math.cos(latitude)) ** 2
        )
        passes = find_flyovers(
            orbit,
            place,
            start,
            start + timedelta(days=16),
            # (the third is 5 kilometers beyond the swath in the model of SGP4)
            swath_width=swath_width + 12e3,
            delta_v=0,
        )
        np.testing.assert_allclose(
            [(item.time - start).total_seconds() / 86400 for item in passes],
            [0.136, 1.43, 15.21],
            atol=0.01,
        )
        second = passes[1].time
        for delta_v, hours in ((43.5, 47.32), (55, 47.24), (63, 47.19)):
            flyovers = find_flyovers(
                orbit,
                place,
                second + timedelta(minutes=5),
                second + timedelta(days=3),
                swath_width=swath_width,
                delta_v=delta_v,
                acceleration=1e-3,
                min_altitude=200e3,
            )
            ahead = [item for item in flyovers if item.phase_change > 0]
            self.assertAlmostEqual(
                (ahead[0].time - second).total_seconds() / 3600, hours, delta=0.006
            )
            # a drift at a higher altitude, which the paper leaves out, is sooner
            self.assertLess(flyovers[0].phase_change, 0)
            self.assertLess(flyovers[0].delta_v, 7)

    def test_two_parks(self):
        # McGrath et al. (2020): four satellites pass over two parks in 2.5913 days by at
        # most 10 meters per second, and in less than 3 days by 2.045
        start = datetime(1991, 1, 1, tzinfo=timezone.utc)
        flyovers = [
            [
                flyover
                for k in range(4)
                for flyover in find_flyovers(
                    CircularOrbit(
                        mean_altitude=6371e3 + 542.857e3 - EARTH_MEAN_RADIUS,
                        inclination=60,
                        right_ascension_ascending_node=180 * (k // 2),
                        true_anomaly=180 * (k % 2),
                        epoch=start,
                    ),
                    place,
                    start,
                    start + timedelta(days=4),
                    swath_width=100e3,
                    delta_v=10,
                    acceleration=3.5e-4 / 3,
                )
            ]
            for place in (
                Point(latitude=57.120, longitude=-3.645),
                Point(latitude=37.835, longitude=-119.545),
            )
        ]
        first = [min(part, key=lambda item: item.time) for part in flyovers]
        self.assertEqual(first[0].delta_v, 0)
        self.assertAlmostEqual(
            (first[1].time - start).total_seconds() / 86400, 2.5913, 3
        )
        self.assertAlmostEqual(first[1].delta_v, 2.045, 1)
        alone = min(item.time for item in flyovers[1] if item.delta_v == 0)
        self.assertAlmostEqual((alone - start).total_seconds() / 86400, 3.09, 2)

    def test_observed(self):
        # each flyover is observed from the orbit of its transfer
        instrument = Instrument(name="Camera", field_of_regard=18).with_swath_width(
            500e3, 160e3
        )
        flyovers = _find(days=5)
        self.assertGreater(len(flyovers), 6)
        for flyover in flyovers:
            transfer = flyover.get_transfer()
            self.assertLessEqual(transfer.end, flyover.time + timedelta(seconds=2))
            self.assertAlmostEqual(transfer.delta_v, flyover.delta_v, delta=0.1)
            satellite = Satellite(
                name="Imager", orbit=transfer.orbit, instruments=[instrument]
            )
            looks = collect_observations(
                PLACE,
                satellite,
                flyover.time - timedelta(minutes=5),
                flyover.time + timedelta(minutes=5),
            )
            self.assertEqual(len(looks), 1)
            error = (looks.epoch[0] - flyover.time).total_seconds()
            self.assertLess(abs(error), 20)
            self.assertLess(flyover.distance, 75e3 + 1)

    def test_without_maneuver(self):
        # the passes of no maneuver are those that the satellite makes by itself
        satellite = Satellite(
            name="Imager",
            orbit=_orbit(),
            instruments=[
                Instrument(name="Camera").with_swath_width(500e3, 1000e3),
            ],
        )
        looks = collect_observations(PLACE, satellite, START, START + timedelta(days=7))
        flyovers = _find(swath_width=1000e3, delta_v=0)
        self.assertEqual(len(flyovers), len(looks))
        for flyover in flyovers:
            self.assertEqual(flyover.delta_v, 0)
            self.assertEqual(flyover.phase_change, 0)
            self.assertEqual(flyover.get_transfer().maneuvers, [])
            self.assertLess(
                (looks.epoch - flyover.time).abs().min(), timedelta(seconds=20)
            )

    def test_least_delta_v(self):
        # no other position along the orbit passes the place in the window for less
        flyovers = [item for item in _find(days=4) if item.delta_v > 0]
        self.assertGreater(len(flyovers), 2)
        for flyover in flyovers[:3]:
            transfer = plan_transfer(
                _orbit(),
                START,
                phase_change=(flyover.phase_change + 180) % 360 - 180,
                duration=flyover.time - START,
            )
            self.assertAlmostEqual(transfer.delta_v, flyover.delta_v, delta=0.1)
            # (less of a change does not reach the swath)
            self.assertGreater(flyover.distance, 74e3)

    def test_limit(self):
        every = _find()
        within = _find(delta_v=10)
        self.assertTrue(all(item.delta_v <= 10 for item in within))
        self.assertEqual(
            len({item.time.date() for item in within if item.delta_v < 9}),
            len({item.time.date() for item in every if item.delta_v < 9}),
        )
        # more delta-v is never later, and the soonest within a limit uses it
        soonest = [
            _find(delta_v=limit, swath_width=1000e3)[0].time for limit in (0, 5, 40)
        ]
        self.assertEqual(soonest, sorted(soonest, reverse=True))
        self.assertEqual(
            [item.time for item in within], sorted(item.time for item in within)
        )

    def test_limit_of_transfers(self):
        # the maneuvers of each flyover are within the limit, also those of satellites
        # that fall behind in orbits that are retrograde
        for inclination in (60, 130):
            for flyover in _find(
                _orbit(inclination=inclination), swath_width=1500e3, delta_v=400
            ):
                self.assertLess(flyover.get_transfer().delta_v, 400.1)
        # no flyover takes endless delta-v
        for flyover in _find(days=1, delta_v=math.inf):
            self.assertTrue(math.isfinite(flyover.delta_v))

    def test_soonest_transfers(self):
        # the maneuver of a flyover as soon as there is time for it, of which the time
        # is rounded to a microsecond less
        flyover = next(item for item in _find() if item.phase_change > 0)
        ahead, _ = _get_drifts(flyover._problem, flyover._lowest)
        planned = 0
        for seconds in ahead.durations[1:]:
            phase = 0.5 * float(ahead.gains[-1])
            if math.isinf(ahead.get_delta_v(phase, float(seconds))):
                continue
            soonest = replace(
                flyover,
                time=START + timedelta(seconds=math.floor(seconds * 1e6) / 1e6),
                phase_change=phase,
            )
            self.assertGreater(soonest.get_transfer().delta_v, 0)
            planned += 1
        self.assertGreater(planned, 0)

    def test_limit_low_thrust(self):
        # more delta-v is never later, also if there is no time to use all of it
        orbit = _orbit(inclination=97.4, right_ascension_ascending_node=10)
        for acceleration in (1e-4, 1e-3, None):
            soonest = []
            for limit in (0, 5, 10, 15, 20, 50, 100):
                flyovers = _find(
                    orbit,
                    days=2,
                    swath_width=1000e3,
                    acceleration=acceleration,
                    delta_v=limit,
                )
                # (of the second day)
                soonest.append(min(x.time for x in flyovers if x.time.day == 2))
                for flyover in flyovers:
                    self.assertLessEqual(flyover.delta_v, limit)
                    self.assertLess(
                        flyover.get_transfer().end, flyover.time + timedelta(seconds=3)
                    )
            self.assertEqual(soonest, sorted(soonest, reverse=True))
            self.assertLess(soonest[-1], soonest[0] - timedelta(minutes=4))

    def test_swath_offset(self):
        # the place is as far to the side of the ground track as the swath
        for offset, roll_angle in ((300e3, 30), (-300e3, -30)):
            instrument = PointedInstrument(
                name="Camera",
                cross_track_field_of_view=12,
                along_track_field_of_view=2,
                roll_angle=roll_angle,
            )
            flyovers = _find(days=3, swath_width=100e3, swath_offset=offset)
            self.assertGreater(len(flyovers), 2)
            for flyover in flyovers:
                self.assertLess(abs(flyover.distance - 300e3), 50e3 + 1)
                looks = collect_observations(
                    PLACE,
                    Satellite(
                        name="Imager",
                        orbit=flyover.get_transfer().orbit,
                        instruments=[instrument],
                    ),
                    flyover.time - timedelta(minutes=10),
                    flyover.time + timedelta(minutes=10),
                )
                self.assertEqual(len(looks), 1)

    def test_min_altitude(self):
        # a satellite that may not go lower can only fall behind
        for flyover in _find(min_altitude=500e3):
            self.assertLessEqual(flyover.phase_change, 0)
            self.assertGreaterEqual(flyover.get_transfer().drift_altitude, 499e3)

    def test_sunlit(self):
        flyovers = _find(sunlit=True)
        self.assertLess(len(flyovers), len(_find()))
        for flyover in flyovers:
            # (Los Angeles is about 8 hours behind)
            hour = (flyover.time - timedelta(hours=7, minutes=53)).hour
            self.assertTrue(6 <= hour < 18, hour)

    def test_light(self):
        # each flyover is in the light or the dark, and none is lost
        def elevate(flyovers):
            return get_solar_elevation(
                PLACE, START, [(x.time - START).total_seconds() for x in flyovers]
            )

        for node in range(0, 360, 30):
            orbit = _orbit(right_ascension_ascending_node=node)
            every = elevate(_find(orbit))
            lit = elevate(_find(orbit, sunlit=True))
            dark = elevate(_find(orbit, sunlit=False))
            self.assertTrue(np.all(lit > -0.6))
            self.assertTrue(np.all(dark < 0.6))
            self.assertGreaterEqual(len(lit), np.sum(every > 0))
            self.assertGreaterEqual(len(dark), np.sum(every < 0))
            some = elevate(_find(orbit, min_solar_elevation=10, max_solar_elevation=40))
            self.assertTrue(np.all((some > 9.4) & (some < 40.6)))
        self.assertEqual(_find(sunlit=True, max_solar_elevation=-5), [])

    def test_view(self):
        # the light is that of when an instrument sees the place, before the flyover, as
        # is that of the satellite, and flyovers are not before the earliest
        lag, earliest = 300.0, START + timedelta(days=2)
        for sunlit in (True, False):
            flyovers = search_flyovers(
                _orbit(),
                PLACE,
                START,
                START + timedelta(days=7),
                swath_width=150e3,
                swath_offset=0.0,
                delta_v=None,
                acceleration=None,
                min_altitude=200e3,
                light=SolarLimits.of(None, None, None),
                below=SolarLimits.of_satellite(sunlit, 500e3, 1.0),
                lag=lag,
                earliest=earliest,
            )
            self.assertGreater(len(flyovers), 3)
            for flyover in flyovers:
                self.assertGreaterEqual(flyover.time, earliest)
                seen = flyover.time - timedelta(seconds=lag)
                track = flyover.get_transfer().orbit.get_orbit_track([seen])
                self.assertEqual(bool(track.is_sunlit(de421)[0]), sunlit)

    def test_within_period(self):
        """Flyovers are not after the end, by which the node drifts meanwhile, and a
        later end leaves those before."""
        start = START + timedelta(hours=5)
        orbit = _orbit(
            inclination=30,
            right_ascension_ascending_node=348.9222750013516,
            true_anomaly=222.08495336096814,
            epoch=start,
        )
        place = Point(latitude=14.004034696456198, longitude=67.1865133356064)

        def find(end):
            return find_flyovers(orbit, place, start, end, swath_width=100e3)

        first, last = find(start + timedelta(hours=14))
        # (the plane passes the place some minutes before the satellite)
        for seconds in (-150, -120, -60, -1, 1, 60, 150):
            end = last.time + timedelta(seconds=seconds)
            found = find(end)
            self.assertEqual(found[0].time, first.time)
            self.assertEqual(len(found), 2 if seconds > 0 else 1)
            self.assertTrue(all(item.time <= end for item in found))

    def test_out_of_reach(self):
        self.assertEqual(_find(place=Point(latitude=80, longitude=0)), [])
        # a place near the highest latitude is passed once a day, for longer
        edge = _find(place=Point(latitude=60, longitude=0), days=3)
        self.assertEqual(len(edge), 3)
        # an equatorial orbit always passes over the equator, and nowhere else
        flyover = _find(_orbit(inclination=0), place=Point(latitude=0, longitude=5))[0]
        self.assertEqual(flyover.delta_v, 0)
        self.assertLess(flyover.time, START + timedelta(hours=2))
        self.assertEqual(_find(_orbit(inclination=0)), [])

    def test_later_start(self):
        # from the orbit of another transfer
        orbit = plan_transfer(_orbit(), START, phase_change=30, delta_v=10).orbit
        self.assertIsInstance(orbit, GeneralPerturbationsOrbit)
        start = START + timedelta(days=5)
        flyover = find_flyovers(
            orbit, PLACE, start, start + timedelta(days=4), swath_width=150e3
        )[0]
        self.assertGreaterEqual(flyover.time, start)
        self.assertGreater(len(flyover.get_transfer().orbit.elements), 1)

    def test_invalid(self):
        for options in (
            {"swath_width": 0},
            {"delta_v": -1},
            {"acceleration": 0},
            {"min_altitude": -1},
            {"min_solar_elevation": 10, "max_solar_elevation": 5},
            {"days": -1},
        ):
            with self.subTest(**options), self.assertRaises(ValueError):
                _find(**options)
        with self.assertRaises(OrbitError):
            _find(MolniyaOrbit(epoch=START, perigee_altitude=600e3))
        with self.assertRaises(ValueError):
            find_flyovers(
                _orbit(),
                PLACE,
                START.replace(tzinfo=None),
                START + timedelta(days=1),
                swath_width=1e5,
            )
