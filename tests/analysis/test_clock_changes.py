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
    collect_ro_observations,
    collect_space_observations,
    compute_access_periods,
    compute_revisit_statistics,
    count_observations,
    estimate_sampling_error,
    evaluate_architecture,
)
from tatc.schemas import (
    ActiveWindow,
    Architecture,
    AttitudeSchedule,
    CircularOrbit,
    Crosslinks,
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
from tatc.schemas.attitude import Attitude
from tatc.schemas.orbit import AscendingNode

ZONE = ZoneInfo("America/New_York")
SPRING = datetime(2025, 3, 8, 12, tzinfo=ZONE), datetime(2025, 3, 9, 12, tzinfo=ZONE)
AUTUMN = datetime(2025, 11, 1, 12, tzinfo=ZONE), datetime(2025, 11, 2, 12, tzinfo=ZONE)
HOURS = ((SPRING, 23), (AUTUMN, 25))
"""The periods, and the hours that elapse in each."""
REPEATED = (
    datetime(2025, 11, 2, 1, 10, tzinfo=ZONE),
    datetime(2025, 11, 2, 1, 5, tzinfo=ZONE, fold=1),
)
"""A period of 55 minutes within the hour that the clocks repeat, whose end is
at an earlier time of day than its start."""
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

    def test_repeated_hour(self):
        """
        Tests that analyses over a period within the hour that the clocks
        repeat, and the windows of members in it, are those of the period in
        UTC.
        """
        instruments = [Instrument(name="i", field_of_regard=120)]
        satellite = make_satellite(instruments=instruments)
        other = make_satellite("b", 700e3, instruments=instruments)
        transmitters = [make_satellite(f"t{i}", 20200e3 + i * 500e3) for i in range(3)]
        points = gpd.GeoSeries(
            shapely.points(np.linspace(-175, 175, 71), np.resize([0, 20, 40], 71)),
            crs=4326,
        )
        architecture = Architecture(
            satellites=[satellite, other],
            ground_stations=[
                GroundStation(name=str(x), latitude=30, longitude=x)
                for x in range(-160, 180, 40)
            ],
            crosslinks=Crosslinks(),
        )
        half = REPEATED[0] + timedelta(minutes=30)
        windowed = architecture.model_copy(
            update={
                "windows": {
                    "a": ActiveWindow(start=half),
                    "b": ActiveWindow(end=REPEATED[1]),
                }
            }
        )
        same_time = REPEATED[0], REPEATED[0].replace(fold=1)
        for analyze in (
            lambda start, end: collect_observations(points, satellite, start, end),
            lambda start, end: collect_ro_observations(
                satellite, transmitters, start, end
            ),
            lambda start, end: collect_space_observations(
                satellite, start, end, to_satellites=other
            ),
            lambda start, end: evaluate_architecture(
                architecture, points, start, end
            ).observations,
            lambda start, end: evaluate_architecture(
                windowed, points, start, end
            ).observations,
        ):
            self.assert_same(analyze, periods=(REPEATED, same_time))

    def test_order_in_repeated_hour(self):
        """
        Tests that windows, attitudes, and elements within the hour that the
        clocks repeat are in the order of their times in UTC.
        """
        start, end = REPEATED
        window = ActiveWindow(start=start, end=end)
        self.assertEqual(to_utc(window.overlap(start, end)), to_utc(REPEATED))
        self.assertTrue(window.contains(start + timedelta(minutes=10)))
        # (sums of times and durations are of the first of the hours)
        later = end.replace(minute=15)
        self.assertFalse(window.contains(later))
        self.assertIsNone(window.overlap(end, later))
        with self.assertRaises(ValueError):
            ActiveWindow(start=end, end=start)
        attitudes = [Attitude(roll=10), Attitude(roll=20)]
        schedule = AttitudeSchedule.from_attitudes([end, start], attitudes[::-1])
        self.assertEqual(to_utc([s.start for s in schedule.segments]), to_utc(REPEATED))
        self.assertEqual(schedule.get_attitude(start), attitudes[0])
        self.assertEqual(schedule.get_attitude(end), attitudes[1])
        element = CircularOrbit(altitude=500e3, epoch=EPOCH).to_gp_orbit().elements[0]
        middle = datetime(2025, 11, 2, 1, 40, tzinfo=ZONE)
        orbit = GeneralPerturbationsOrbit(
            elements=[
                element.model_copy(update={"epoch": epoch}) for epoch in (end, start)
            ],
            element_switch_times=[middle],
        )
        self.assertEqual(to_utc(orbit.get_element_epochs()), to_utc(REPEATED))
        times, indices = orbit.partition_by_element_index(start, end)
        self.assertEqual(to_utc(times), to_utc([start, middle, end]))
        self.assertEqual(list(indices), [0, 1])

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
