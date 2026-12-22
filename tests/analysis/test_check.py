"""
Unit tests for the input validation shared by tatc.analysis functions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import os
import warnings
from datetime import datetime, time, timedelta, timezone

import geopandas as gpd
import pandas as pd
from tatc.analysis import (
    DopMethod,
    collect_airborne_ground_track,
    collect_downlinks,
    collect_feature_observations,
    collect_ground_pixels,
    collect_ground_track,
    collect_limb_observations,
    collect_observations,
    collect_orbit_track,
    collect_ro_observations,
    compute_airborne_ground_track,
    compute_dop,
    collect_region_observations,
    compute_access_periods,
    compute_ground_track,
)
from shapely.geometry import Polygon

from tatc.analysis._inputs import (
    check_instrument_index,
    check_satellite,
    check_satellites,
)
from tatc._core.time import check_time_window, check_times
from tatc.schemas import (
    Aircraft,
    GroundStation,
    Instrument,
    Point,
    Satellite,
    SunSynchronousOrbit,
    Trajectory,
)

from .common import IssConstellationTestCase


class TestValidation(IssConstellationTestCase):
    """
    Unit tests for the input validation shared by tatc.analysis functions.
    """

    def setUp(self):
        super().setUp()
        self.point = Point(id=0, latitude=0, longitude=0)
        self.start = datetime(2022, 6, 1, tzinfo=timezone.utc)
        self.end = self.start + timedelta(hours=1)
        self.times = [self.start, self.end]

    def test_check_satellite(self):
        """
        Test that a satellite passes and a constellation raises a TypeError
        directing to its generate_members method.
        """
        self.assertIs(check_satellite(self.satellite), self.satellite)
        with self.assertRaisesRegex(TypeError, "generate_members"):
            check_satellite(self.constellation)
        with self.assertRaises(TypeError):
            check_satellite(self.point)

    def test_check_satellites(self):
        """
        Test that a satellite or list of satellites is returned as a list and
        that constellations (alone or as list members) raise a TypeError.
        """
        self.assertEqual(check_satellites(self.satellite), [self.satellite])
        members = self.constellation.generate_members()
        self.assertEqual(check_satellites(members), members)
        self.assertEqual(check_satellites(tuple(members)), members)
        with self.assertRaisesRegex(TypeError, "generate_members"):
            check_satellites(self.constellation)
        with self.assertRaisesRegex(TypeError, r"satellites\[1\]"):
            check_satellites([self.satellite, self.constellation])
        with self.assertRaisesRegex(TypeError, "list of Satellites"):
            check_satellites(self.satellite, allow_single=False)
        with self.assertRaisesRegex(TypeError, "generate_members"):
            check_satellites(self.constellation, allow_single=False)

    def test_analysis_functions_reject_constellations(self):
        """
        Test that analysis functions limited to satellites reject a
        constellation rather than silently analyzing its lead member.
        """
        calls = {
            "collect_observations": lambda c: collect_observations(
                self.point, c, self.start, self.end
            ),
            "collect_downlinks": lambda c: collect_downlinks(
                GroundStation(name="Test", latitude=0, longitude=0),
                c,
                self.start,
                self.end,
            ),
            "collect_limb_observations": lambda c: collect_limb_observations(
                c, self.times, 0, [10e3, 50e3], timedelta(seconds=10)
            ),
            "collect_ro_observations (receiver)": lambda c: collect_ro_observations(
                c, self.satellite, self.start, self.end
            ),
            "collect_ro_observations (transmitters)": lambda c: collect_ro_observations(
                self.satellite, c, self.start, self.end
            ),
            "collect_orbit_track": lambda c: collect_orbit_track(c, self.times),
            "collect_ground_track": lambda c: collect_ground_track(c, self.times),
            "compute_ground_track": lambda c: compute_ground_track(c, self.times),
            "collect_ground_pixels": lambda c: collect_ground_pixels(c, self.times),
            "compute_dop": lambda c: compute_dop(
                self.times, self.point, c, 0, DopMethod.PDOP
            ),
        }
        for name, call in calls.items():
            with self.subTest(name):
                with self.assertRaisesRegex(TypeError, "generate_members"):
                    call(self.constellation)

    def test_check_time_window(self):
        """
        Test that a time window requires timezone-aware datetimes and an end
        no earlier than its start (an empty window is allowed).
        """
        check_time_window(self.start, self.end)
        check_time_window(self.start, self.start)
        naive = self.start.replace(tzinfo=None)
        with self.assertRaisesRegex(ValueError, "start must be a timezone-aware"):
            check_time_window(naive, self.end)
        with self.assertRaisesRegex(ValueError, "end must be a timezone-aware"):
            check_time_window(self.start, self.end.replace(tzinfo=None))
        with self.assertRaisesRegex(ValueError, "is before start"):
            check_time_window(self.end, self.start)

    def test_analysis_functions_check_time_windows(self):
        """
        Test that analysis functions over a time window reject a reversed
        window rather than silently returning an empty result.
        """
        region = Polygon([(-10, -10), (10, -10), (10, 10), (-10, 10)])
        station = GroundStation(name="Test", latitude=0, longitude=0)
        calls = {
            "collect_observations": lambda s, e: collect_observations(
                self.point, self.satellite, s, e
            ),
            "compute_access_periods": lambda s, e: compute_access_periods(
                self.point, self.satellite, s, e
            ),
            "collect_region_observations": lambda s, e: collect_region_observations(
                region, self.satellite, s, e
            ),
            "collect_downlinks": lambda s, e: collect_downlinks(
                station, self.satellite, s, e
            ),
            "collect_ro_observations": lambda s, e: collect_ro_observations(
                self.satellite, self.satellite, s, e
            ),
        }
        for name, call in calls.items():
            with self.subTest(name):
                with self.assertRaisesRegex(ValueError, "is before start"):
                    call(self.end, self.start)
                with self.assertRaisesRegex(ValueError, "timezone-aware"):
                    call(self.start.replace(tzinfo=None), self.end)

    def test_check_times(self):
        """
        Test that analysis times (one, several, or none) must be
        timezone-aware datetimes, naming the first that is not.
        """
        check_times(self.times)
        check_times(self.start)
        check_times(None)
        check_times(pd.DatetimeIndex(self.times))
        with self.assertRaisesRegex(
            ValueError, "time 2022-06-01T01:00:00 must be a timezone-aware"
        ):
            check_times([self.start, self.end.replace(tzinfo=None)])
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            check_times(pd.Timestamp("2022-06-01"))

    def test_analysis_functions_check_times(self):
        """
        Test that analysis functions at times reject naive datetimes with a
        clear error rather than failing within Skyfield.
        """
        naive = [time.replace(tzinfo=None) for time in self.times]
        features = gpd.GeoDataFrame(
            {"start": [self.start], "end": [self.end]},
            geometry=[Polygon([(-10, -10), (10, -10), (10, 10), (-10, 10)])],
            crs="EPSG:4326",
        )
        aircraft = Aircraft(
            name="Test",
            trajectory=Trajectory(
                time=self.times,
                latitude=[0, 0],
                longitude=[0, 0],
                altitude=[1000, 1000],
                track=[0, 0],
                ground_speed=[0, 0],
            ),
        )
        calls = {
            "collect_orbit_track": lambda: collect_orbit_track(self.satellite, naive),
            "collect_ground_track": lambda: collect_ground_track(self.satellite, naive),
            "compute_ground_track": lambda: compute_ground_track(self.satellite, naive),
            "collect_ground_pixels": lambda: collect_ground_pixels(
                self.satellite, naive
            ),
            "collect_feature_observations": lambda: collect_feature_observations(
                features, self.satellite, naive
            ),
            "collect_limb_observations": lambda: collect_limb_observations(
                self.satellite, naive, 0, [10e3, 50e3], timedelta(seconds=10)
            ),
            "compute_dop": lambda: compute_dop(
                naive, self.point, [self.satellite], 0, DopMethod.PDOP
            ),
            "collect_airborne_ground_track": lambda: collect_airborne_ground_track(
                aircraft, naive
            ),
            "compute_airborne_ground_track": lambda: compute_airborne_ground_track(
                aircraft, naive
            ),
        }
        for name, call in calls.items():
            with self.subTest(name):
                with self.assertRaisesRegex(ValueError, "must be a timezone-aware"):
                    call()

    def test_check_instrument_index(self):
        """
        Test that an instrument index out of range raises an IndexError
        naming the satellite (negative indices count from the end).
        """
        self.assertEqual(check_instrument_index(self.satellite, 0), 0)
        self.assertEqual(check_instrument_index(self.satellite, -1), -1)
        for index in (1, -2):
            with self.subTest(index=index):
                with self.assertRaisesRegex(
                    IndexError, "'Test', which has 1 instrument$"
                ):
                    check_instrument_index(self.satellite, index)
        calls = {
            "collect_observations": lambda: collect_observations(
                self.point, self.satellite, self.start, self.end, instrument_index=1
            ),
            "collect_orbit_track": lambda: collect_orbit_track(
                self.satellite, self.times, instrument_index=1
            ),
            "collect_ground_track": lambda: collect_ground_track(
                self.satellite, self.times, instrument_index=1
            ),
        }
        for name, call in calls.items():
            with self.subTest(name):
                with self.assertRaisesRegex(IndexError, "out of range for satellite"):
                    call()

    def test_warn_low_perigees(self):
        """
        Test that an analysis warns once of satellites with a perigee below
        100 km, as from an altitude mistakenly specified in kilometers, but
        not of satellites in valid orbits.
        """
        low = Satellite(
            name="Low",
            orbit=SunSynchronousOrbit(
                altitude=700, equator_crossing_time=time(10, 30), epoch=self.start
            ),
            instruments=[Instrument(name="Test")],
        )
        with self.assertWarnsRegex(UserWarning, r"\('Low'\).*0\.7 km.*in meters"):
            collect_orbit_track([low, self.satellite], self.times)
        with self.assertWarnsRegex(UserWarning, "in meters"):
            compute_access_periods(self.point, low, self.start, self.end)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            check_satellites([self.satellite])

    def test_warnings_refer_to_caller(self):
        """
        Test that an analysis's warning refers to the line that called it,
        however deeply within TAT-C it is issued, and that an analysis that
        checks its satellites at several depths warns once (at that line).
        """
        low = Satellite(
            name="Low",
            orbit=SunSynchronousOrbit(
                altitude=700, equator_crossing_time=time(10, 30), epoch=self.start
            ),
            instruments=[Instrument(name="Test", field_of_regard=30)],
        )
        features = gpd.GeoDataFrame(
            {"start": [pd.Timestamp(self.start)], "end": [pd.Timestamp(self.end)]},
            geometry=[Polygon([(0, 0), (1, 0), (1, 1)])],
            crs="EPSG:4326",
        )
        calls = {
            "compute_ground_track": lambda: compute_ground_track(low, self.times),
            "collect_feature_observations": lambda: collect_feature_observations(
                features, low, self.times
            ),
            "collect_ground_track with sat_altaz": lambda: collect_ground_track(
                low, self.times, sat_altaz=True
            ),
        }
        for name, call in calls.items():
            with self.subTest(name):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("default")
                    call()
                messages = [w for w in caught if "perigee" in str(w.message)]
                self.assertEqual(len(messages), 1)
                self.assertEqual(
                    os.path.normcase(messages[0].filename), os.path.normcase(__file__)
                )
                deprecated = [w for w in caught if w.category is DeprecationWarning]
                for warning in deprecated:
                    self.assertEqual(
                        os.path.normcase(warning.filename), os.path.normcase(__file__)
                    )

    def test_warn_low_perigees_of_many(self):
        """
        Test that a warning of many satellites names the first three.
        """
        low = SunSynchronousOrbit(
            altitude=700, equator_crossing_time=time(10, 30), epoch=self.start
        )
        satellites = [Satellite(name=f"S{i}", orbit=low) for i in range(5)]
        with self.assertWarnsRegex(UserWarning, r"\('S0', 'S1', 'S2', and 2 more\)"):
            check_satellites(satellites)


class TestObservationTimes(IssConstellationTestCase):
    """
    Unit tests for the times of observations of different kinds.
    """

    def test_each_row(self):
        """
        Test that each observation has the time of its first time column that
        gives one, or else the midpoint of its period.
        """
        from tatc._core.results import get_observation_times

        start = pd.Timestamp("2026-01-01", tz="UTC")
        hour = pd.Timedelta(hours=1)
        observations = pd.DataFrame(
            {
                "epoch": [start, pd.NaT, pd.NaT],
                "time": [pd.NaT, start + hour, pd.NaT],
                "start": [start, start, start],
                "end": [start, start + hour, start + 4 * hour],
            }
        )
        times = get_observation_times(observations)
        self.assertListEqual(list(times), [start, start + hour, start + 2 * hour])
        self.assertTrue(
            get_observation_times(observations, "time").iloc[[0, 2]].isna().all()
        )
