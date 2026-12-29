"""
Unit tests for periods over which the clocks of a time zone change (as for
daylight saving time): those of a period in UTC are the same.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone
from zoneinfo import ZoneInfo

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from pandas.testing import assert_frame_equal

from tatc.analysis import (
    collect_downlinks,
    collect_ground_track,
    collect_limb_soundings,
    collect_observations,
    collect_reflections,
    collect_space_observations,
    compute_access_periods,
    compute_revisit_statistics,
    count_observations,
    estimate_sampling_error,
)
from tatc.schemas import (
    CircularOrbit,
    GeneralPerturbationsOrbit,
    GroundStation,
    Instrument,
    LimbSounder,
    MolniyaOrbit,
    Point,
    PointedInstrument,
    ReflectometryReceiver,
    RepeatGroundTrackOrbit,
    Satellite,
    Trajectory,
)
from tatc.schemas.orbit import AscendingNode

ZONE = ZoneInfo("America/New_York")
SPRING = datetime(2025, 3, 8, 12, tzinfo=ZONE), datetime(2025, 3, 9, 12, tzinfo=ZONE)
AUTUMN = datetime(2025, 11, 1, 12, tzinfo=ZONE), datetime(2025, 11, 2, 12, tzinfo=ZONE)
HOURS = ((SPRING, 23), (AUTUMN, 25))
"""The periods, and the hours that elapse in each."""
EPOCH = datetime(2025, 3, 8, 17, tzinfo=timezone.utc)
CHANGES = (
    datetime(2025, 3, 9, 7, tzinfo=timezone.utc),
    datetime(2025, 11, 2, 6, tzinfo=timezone.utc),
)
"""When the clocks change."""


def to_utc(times):
    """Gets times in UTC."""
    return [time.astimezone(timezone.utc) for time in times]


def make_satellite(name="a", altitude=500e3, **options):
    """Makes a satellite in a circular orbit."""
    orbit = CircularOrbit(altitude=altitude, inclination=50, epoch=EPOCH)
    return Satellite(name=name, orbit=orbit, **options)


class TestClockChanges(unittest.TestCase):
    """
    Unit tests for periods over which the clocks change.
    """

    def assert_same(self, analyze, periods=(SPRING, AUTUMN)):
        """Asserts that results over local and UTC periods are the same."""
        for period in periods:
            with self.subTest(start=period[0]):
                result, expected = analyze(*period), analyze(*to_utc(period))
                self.assertGreater(len(expected), 0)
                for frame in (result, expected):
                    for column in frame.select_dtypes("datetimetz"):
                        frame[column] = frame[column].dt.tz_convert("UTC")
                assert_frame_equal(
                    pd.DataFrame(result), pd.DataFrame(expected), check_dtype=False
                )

    def test_points(self):
        """
        Tests that observations of points, the periods of their access, and
        downlinks are those of the time that elapses.
        """
        satellite = make_satellite(
            instruments=[Instrument(name="i", field_of_regard=100)]
        )
        points = gpd.GeoSeries(
            shapely.points(np.linspace(-170, 170, 18), np.tile([0, 20, 40], 6)),
            crs=4326,
        )
        point = Point(id=0, latitude=30, longitude=0)
        stations = [
            GroundStation(name=str(x), latitude=30, longitude=x)
            for x in range(-160, 180, 40)
        ]
        self.assert_same(
            lambda start, end: collect_observations(points, satellite, start, end)
        )
        self.assert_same(
            lambda start, end: pd.DataFrame(
                [
                    (period.left.tz_convert("UTC"), period.right.tz_convert("UTC"))
                    for period in compute_access_periods(point, satellite, start, end)
                ]
            )
        )
        self.assert_same(
            lambda start, end: collect_downlinks(stations, satellite, start, end)
        )

    def test_space(self):
        """
        Tests that observations in space, reflections, and limb soundings are
        those of the time that elapses.
        """
        other = make_satellite("b", 700e3)
        receiver = make_satellite(instruments=[ReflectometryReceiver(name="r")])
        transmitter = make_satellite("t", 20200e3)
        sounder = make_satellite(
            instruments=[
                LimbSounder(
                    name="l",
                    scan_azimuth=180,
                    scan_elevations=(20e3, 50e3),
                    scan_duration=timedelta(minutes=20),
                )
            ]
        )
        self.assert_same(
            lambda start, end: collect_space_observations(
                make_satellite(), start, end, to_satellites=other, max_range=2e6
            )
        )
        self.assert_same(
            lambda start, end: collect_reflections(
                receiver, transmitter, start, end, time_step=timedelta(minutes=5)
            )
        )
        self.assert_same(lambda start, end: collect_limb_soundings(sounder, start, end))

    def test_statistics(self):
        """
        Tests that the revisit, sampling error, and counts of observations are
        those over the time that elapses.
        """
        point = shapely.Point(0, 0)
        for (start, end), hours in HOURS:
            begin = pd.Timestamp(start).tz_convert("UTC")
            time = begin + pd.to_timedelta([1, 2], unit="h")
            observations = gpd.GeoDataFrame(
                {"target_hash": "p", "satellite": "a", "start": time, "end": time}
                | {"epoch": time},
                geometry=[point, point],
                crs=4326,
            )
            with self.subTest(start=start):
                revisit = compute_revisit_statistics(observations, start, end)
                self.assertEqual(revisit.max_gap[0], pd.Timedelta(hours=hours - 2))
                counts = count_observations(
                    observations, start, end, timedelta(hours=1)
                )
                self.assertEqual(len(counts), hours)
                errors = [
                    estimate_sampling_error(
                        observations, *period, decorrelation_time=timedelta(hours=6)
                    ).relative_error[0]
                    for period in ((start, end), to_utc((start, end)))
                ]
                self.assertEqual(*errors)

    def test_scan_times(self):
        """
        Tests that a limb sounder scans throughout the period, at times in its
        time zone.
        """
        sounder = LimbSounder(
            name="l",
            scan_azimuth=180,
            scan_elevations=(20e3, 50e3),
            scan_duration=timedelta(hours=1),
        )
        for period, hours in HOURS:
            with self.subTest(start=period[0]):
                (times,) = sounder.get_scan_times(*period).values()
                (expected,) = sounder.get_scan_times(*to_utc(period)).values()
                self.assertEqual(len(times), hours)
                self.assertEqual(to_utc(times), expected)
                self.assertTrue(all(time.tzinfo is ZONE for time in times))

    def test_trajectory(self):
        """
        Tests that an aircraft flies through a change of the clocks, and that
        its times on either side are in order.
        """
        for change in CHANGES:
            with self.subTest(change=change):
                start = change - timedelta(minutes=30)
                flights = [
                    Trajectory.from_waypoints(
                        [(-75, 40), (-65, 40)],
                        time,
                        speed=150,
                        altitude=1e4,
                        time_step=timedelta(minutes=10),
                    )
                    for time in (start.astimezone(ZONE), start)
                ]
                self.assertEqual(to_utc(flights[0].time), flights[1].time)
                self.assertEqual(
                    len(flights[0].model_copy(update={"max_gap": None})._get_parts()),
                    1,
                )
                # gaps are of the time that elapses
                gapped = Trajectory(
                    **flights[0].model_dump(exclude={"max_gap"}),
                    max_gap=timedelta(minutes=11),
                )
                self.assertEqual(len(gapped._get_parts()), 1)

    def test_ground_tracks(self):
        """
        Tests that the footprints and pixels of times within a time step of a
        change of the clocks are those of times in UTC.
        """
        swept = make_satellite(
            instruments=[
                PointedInstrument(
                    name="i",
                    field_of_regard=20,
                    cross_track_field_of_view=20,
                    along_track_field_of_view=1,
                    is_swept=True,
                )
            ]
        )
        mask = shapely.box(-180, -90, 180, 90)
        for change in CHANGES:
            times = [change + timedelta(seconds=s) for s in (-90, -30, 30, 90)]
            for options in ({}, {"mask": mask}):
                with self.subTest(change=change, **options):
                    tracks = [
                        collect_ground_track(swept, t, **options)
                        for t in ([time.astimezone(ZONE) for time in times], times)
                    ]
                    self.assertEqual(len(tracks[0]), len(times))
                    np.testing.assert_allclose(
                        shapely.area(tracks[0].geometry.array),
                        shapely.area(tracks[1].geometry.array),
                    )

    def test_orbits(self):
        """
        Tests that orbits of an epoch in a time zone repeat, and pass their
        apogees and nodes, at the times of those of the epoch in UTC.
        """
        epoch = datetime(2025, 3, 8, 23, 30, tzinfo=ZONE)
        molniya = [
            MolniyaOrbit(perigee_altitude=600e3, epoch=time).get_apogee_longitude()
            for time in (epoch, *to_utc([epoch]))
        ]
        self.assertAlmostEqual(*molniya, places=6)
        change = CHANGES[0] - timedelta(minutes=10)
        repeats = [
            RepeatGroundTrackOrbit(
                revolutions=233,
                days=16,
                ascending_node=AscendingNode(time=time, longitude=10),
            ).to_gp_orbit()
            for time in (change.astimezone(ZONE), change)
        ]
        self.assertAlmostEqual(
            repeats[0].elements[0].mean_anomaly,
            repeats[1].elements[0].mean_anomaly,
            places=6,
        )
        point = Point(id=0, latitude=30, longitude=0)
        # repeat cycles of a day, over a change of the clocks after the first
        element = repeats[1].elements[0]
        orbits = [
            GeneralPerturbationsOrbit(
                elements=[element.model_copy(update={"epoch": time})],
                remove_drag=True,
                repeat_cycle=timedelta(days=16),
            )
            for time in (element.epoch.astimezone(ZONE), element.epoch)
        ]
        start = element.epoch + timedelta(days=16 * 14, hours=-12)
        end = start + timedelta(days=2)
        events = [
            orbit.get_observation_events(point, *times, 10)[0].utc_datetime()
            for orbit, times in zip(
                orbits, ([t.astimezone(ZONE) for t in (start, end)], (start, end))
            )
        ]
        self.assertGreater(len(events[1]), 0)
        self.assertEqual(list(events[0]), list(events[1]))


if __name__ == "__main__":
    unittest.main()
