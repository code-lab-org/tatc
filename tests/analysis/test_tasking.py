"""
Unit tests for the tatc.analysis.tasking module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point
from skyfield.api import wgs84

from tatc.analysis import collect_imaging_opportunities, schedule_tasks
from tatc.analysis.tasking import _fit, _get_direction, _get_order, _Pointing
from tatc.constants import timescale
from tatc.schemas import (
    Agility,
    CircularOrbit,
    LimbSounder,
    PointedInstrument,
    Satellite,
    WalkerConstellation,
)

START = datetime(2026, 6, 1, tzinfo=timezone.utc)
END = START + timedelta(days=1)
IMAGER = PointedInstrument(
    name="imager",
    field_of_regard=60,
    cross_track_field_of_view=1,
    along_track_field_of_view=1,
)
SATELLITE = Satellite(
    name="agile",
    orbit=CircularOrbit(altitude=500e3, inclination=97.4, epoch=START),
    instruments=[IMAGER],
)


def _requests(count=30, seed=1, **columns):
    """Requests at random points over the western United States."""
    rng = np.random.default_rng(seed)
    points = [
        Point(x, y)
        for x, y in zip(rng.uniform(-120, -80, count), rng.uniform(30, 48, count))
    ]
    return gpd.GeoDataFrame(columns, geometry=points, crs="EPSG:4326")


def _off_nadir(roll, pitch):
    return np.degrees(np.arccos(np.cos(np.radians(roll)) * np.cos(np.radians(pitch))))


class TestOpportunities(unittest.TestCase):
    """
    Tests the opportunities to image requests.
    """

    def test_within_field_of_regard(self):
        """
        Tests that opportunities are the periods in which the target is within
        the field of regard: at its edge at their ends, and within it between.
        """
        opportunities = collect_imaging_opportunities(
            SATELLITE, _requests(), START, END
        )
        self.assertGreater(len(opportunities), 0)
        self.assertTrue(opportunities["start"].is_monotonic_increasing)
        for row in opportunities.itertuples():
            pointing = _Pointing(
                SATELLITE,
                IMAGER,
                row.geometry,
                row.start,
                row.end,
                timedelta(seconds=1),
            )
            off_nadir = _off_nadir(pointing.roll, pointing.pitch)
            self.assertLessEqual(off_nadir.max(), 30 + 0.01)
            self.assertAlmostEqual(off_nadir[0], 30, delta=0.01)
            self.assertAlmostEqual(off_nadir[-1], 30, delta=0.01)

    def test_clipped_to_requests(self):
        """
        Tests that opportunities lie between the onsets and expiry of their
        requests.
        """
        rng = np.random.default_rng(2)
        onset = [START + timedelta(hours=h) for h in rng.uniform(0, 12, 30)]
        expires = [time + timedelta(hours=6) for time in onset]
        requests = _requests(onset=onset, expires=expires)
        everything = collect_imaging_opportunities(SATELLITE, _requests(), START, END)
        clipped = collect_imaging_opportunities(SATELLITE, requests, START, END)
        self.assertLess(len(clipped), len(everything))
        for row in clipped.itertuples():
            self.assertGreaterEqual(row.start, requests.onset[row.request])
            self.assertLessEqual(row.end, requests.expires[row.request])

    def test_commanded(self):
        """
        Tests that a satellite may image a request only once commanded, at
        its first uplink contact after the onset: opportunities are the parts
        of those without commands after the contact, and none without one.
        """
        requests = _requests()
        everything = collect_imaging_opportunities(SATELLITE, requests, START, END)
        contact = pd.Timestamp(START + timedelta(hours=8))
        uplinks = pd.DataFrame(
            {
                "satellite": [SATELLITE.name],
                "start": [contact],
                "end": [contact + pd.Timedelta(minutes=10)],
            }
        )
        commanded = collect_imaging_opportunities(
            SATELLITE, requests, START, END, uplinks=uplinks
        )
        later = everything[everything["end"] > contact]
        self.assertGreater(len(later), 0)
        self.assertLess(len(later), len(everything))
        self.assertEqual(len(commanded), len(later))
        expected = later.assign(start=later["start"].clip(lower=contact))
        pd.testing.assert_frame_equal(
            commanded.sort_values(["request", "start"]).reset_index(drop=True)[
                ["request", "satellite", "start", "end"]
            ],
            expected.sort_values(["request", "start"]).reset_index(drop=True)[
                ["request", "satellite", "start", "end"]
            ],
            check_dtype=False,
        )
        plan = schedule_tasks(
            SATELLITE,
            requests,
            START,
            END,
            Agility(max_rate=1e6),
            dwell=timedelta(seconds=1),
            uplinks=uplinks,
        )
        self.assertGreater(len(plan.observations), 0)
        self.assertTrue((plan.observations["start"] >= contact).all())
        never = uplinks.assign(start=contact + pd.Timedelta(days=2))
        self.assertEqual(
            len(
                collect_imaging_opportunities(
                    SATELLITE, requests, START, END, uplinks=never
                )
            ),
            0,
        )

    def test_constellations(self):
        """
        Tests that constellations are their members, and that requests
        without opportunities give an empty frame.
        """
        walker = WalkerConstellation(
            name="walker",
            orbit=SATELLITE.orbit,
            instruments=[IMAGER],
            number_satellites=2,
            number_planes=2,
        )
        opportunities = collect_imaging_opportunities(walker, _requests(), START, END)
        self.assertEqual(
            set(opportunities["satellite"]),
            {member.name for member in walker.generate_members()},
        )
        empty = collect_imaging_opportunities(
            SATELLITE, _requests(), START, START + timedelta(minutes=1)
        )
        self.assertEqual(len(empty), 0)
        self.assertEqual(list(empty.columns), list(opportunities.columns))

    def test_sounders_are_not_pointed(self):
        """
        Tests that a sounder, which views no targets, is not pointed at them,
        and that the opportunities of an imager carried with one are its own.
        """
        sounder = LimbSounder(
            name="limb",
            scan_azimuth=0,
            scan_elevations=[10e3, 50e3],
            scan_duration=timedelta(seconds=20),
        )
        satellite = SATELLITE.model_copy(update={"instruments": [sounder, IMAGER]})
        end = START + timedelta(hours=6)
        with self.assertRaisesRegex(ValueError, "collect_limb_soundings"):
            collect_imaging_opportunities(satellite, _requests(), START, end)
        with self.assertRaisesRegex(ValueError, "collect_limb_soundings"):
            schedule_tasks(
                satellite,
                _requests(),
                START,
                end,
                Agility(max_rate=1),
                dwell=timedelta(seconds=10),
            )
        imaged = collect_imaging_opportunities(
            satellite, _requests(), START, end, instrument_index=1
        )
        expected = collect_imaging_opportunities(SATELLITE, _requests(), START, end)
        self.assertEqual(len(imaged), len(expected))
        self.assertGreater(len(imaged), 0)
        self.assertTrue(
            (imaged["start"].to_numpy() == expected["start"].to_numpy()).all()
        )
        # None images with each satellite's first instrument that is not a
        # sounder, and skips satellites with only sounders
        skipped = collect_imaging_opportunities(
            satellite, _requests(), START, end, instrument_index=None
        )
        self.assertTrue(
            (skipped["start"].to_numpy() == imaged["start"].to_numpy()).all()
        )
        only = SATELLITE.model_copy(update={"name": "only", "instruments": [sounder]})
        self.assertEqual(
            len(
                collect_imaging_opportunities(
                    only, _requests(), START, end, instrument_index=None
                )
            ),
            0,
        )
        plan = schedule_tasks(
            [satellite, only],
            _requests(),
            START,
            end,
            Agility(max_rate=1),
            dwell=timedelta(seconds=10),
            instrument_index=None,
        )
        self.assertGreater(len(plan.observations), 0)
        self.assertEqual(set(plan.observations["satellite"]), {SATELLITE.name})
        self.assertEqual(set(plan.observations["instrument"]), {IMAGER.name})
        self.assertEqual(set(plan.attitudes), {SATELLITE.name, "only"})

    def test_no_requests(self):
        """
        Tests that no requests have no opportunities and an empty plan.
        """
        none = gpd.GeoDataFrame(geometry=gpd.GeoSeries([], crs="EPSG:4326"))
        end = START + timedelta(hours=6)
        opportunities = collect_imaging_opportunities(SATELLITE, none, START, end)
        self.assertEqual(len(opportunities), 0)
        plan = schedule_tasks(
            SATELLITE,
            none,
            START,
            end,
            Agility(max_rate=1),
            dwell=timedelta(seconds=10),
        )
        self.assertEqual(len(plan.observations), 0)
        self.assertEqual(len(plan.unscheduled), 0)
        for column in ("satellite", "instrument", "request"):
            self.assertFalse(
                pd.api.types.is_numeric_dtype(plan.observations[column]), column
            )


class TestPointing(unittest.TestCase):
    """
    Tests the pointing of views.
    """

    def test_directions(self):
        """
        Tests that the directions of views are unit vectors whose angle from
        nadir is the off-nadir angle of their roll and pitch.
        """
        roll, pitch = np.array([0, 20, -15, 10]), np.array([0, 0, 25, -30])
        directions = _get_direction(roll, pitch)
        np.testing.assert_allclose(np.linalg.norm(directions, axis=1), 1)
        np.testing.assert_allclose(
            np.degrees(np.arccos(directions[:, 2])), _off_nadir(roll, pitch)
        )


SLOW = Agility(max_rate=0.5, max_acceleration=0.1, settle_time=10)
DWELL = timedelta(seconds=5)
FAST = Agility(max_rate=3, max_acceleration=1, settle_time=5)


def _dense_requests(count=120, seed=3):
    """Requests crowded over a small region, which compete for time."""
    rng = np.random.default_rng(seed)
    points = [
        Point(x, y)
        for x, y in zip(rng.uniform(-115, -105, count), rng.uniform(33, 43, count))
    ]
    return gpd.GeoDataFrame(
        {"priority": rng.integers(1, 4, count)}, geometry=points, crs="EPSG:4326"
    )


class TestScheduleTasks(unittest.TestCase):
    """
    Tests the schedules of agile satellites.
    """

    def test_slews_fit(self):
        """
        Tests that each satellite has time to slew between its images, which
        lie within their opportunities and the field of regard, and that
        every request is either imaged or unscheduled.
        """
        requests = _dense_requests()
        dwell = timedelta(seconds=5)
        plan = schedule_tasks(SATELLITE, requests, START, END, SLOW, dwell=dwell)
        images = plan.observations
        self.assertGreater(len(images), 1)
        self.assertEqual(len(images) + len(plan.unscheduled), len(requests))
        self.assertFalse(set(images["request"]) & set(plan.unscheduled.index))
        self.assertTrue((images["end"] - images["start"] == dwell).all())
        self.assertLessEqual(images["off_nadir"].max(), 30 + 0.01)
        gaps = (images["start"].iloc[1:].array - images["end"].iloc[:-1].array) / (
            timedelta(seconds=1)
        )
        slews = images["slew_time"].iloc[1:] / timedelta(seconds=1)
        self.assertGreaterEqual(np.min(gaps - slews.to_numpy()), -1e-5)
        for column in ("target_hash", "satellite", "instrument", "epoch"):
            self.assertIn(column, images.columns)
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        for image in images.itertuples():
            windows = opportunities[opportunities["request"] == image.request]
            self.assertTrue(
                (
                    (windows["start"] <= image.start) & (image.end <= windows["end"])
                ).any()
            )

    def test_agility(self):
        """
        Tests that a more agile satellite images at least as many requests,
        and that agilities may be given by satellite.
        """
        requests = _dense_requests()
        slow = schedule_tasks(SATELLITE, requests, START, END, SLOW, dwell=DWELL)
        fast = schedule_tasks(SATELLITE, requests, START, END, FAST, dwell=DWELL)
        self.assertGreater(len(fast.observations), len(slow.observations))
        named = schedule_tasks(
            SATELLITE, requests, START, END, {"agile": FAST}, dwell=DWELL
        )
        self.assertEqual(
            list(named.observations["request"]), list(fast.observations["request"])
        )
        with self.assertRaises(ValueError):
            schedule_tasks(
                SATELLITE, requests, START, END, {"other": FAST}, dwell=DWELL
            )
        with self.assertRaises(ValueError):
            schedule_tasks(SATELLITE, requests, START, END, FAST, dwell=timedelta(0))
        # also of a satellite without opportunities
        with self.assertRaisesRegex(ValueError, "no agility"):
            schedule_tasks(
                SATELLITE, requests[:0], START, END, {"other": FAST}, dwell=DWELL
            )

    def test_priorities(self):
        """
        Tests that the higher priority of two requests that compete for an
        opportunity is imaged, whatever their order.
        """
        requests = _requests(count=2, seed=5)
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        # images as long as the opportunities, so that only one fits
        dwell = (opportunities["end"] - opportunities["start"]).min() * 0.9
        for favored in (0, 1):
            prioritized = requests.assign(
                priority=[2 if i == favored else 1 for i in range(2)]
            )
            plan = schedule_tasks(SATELLITE, prioritized, START, END, SLOW, dwell=dwell)
            self.assertIn(favored, list(plan.observations["request"]))

    def test_earliest_opportunities(self):
        """
        Tests that, with nearly instant slews and images, each request is
        imaged at the start of its earliest opportunity.
        """
        requests = _requests()
        instant = Agility(max_rate=1e6)
        plan = schedule_tasks(
            SATELLITE, requests, START, END, instant, dwell=timedelta(microseconds=1)
        )
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        earliest = opportunities.groupby("request")["start"].min()
        self.assertEqual(len(plan.observations), len(earliest))
        for image in plan.observations.itertuples():
            self.assertLess(
                abs((image.start - earliest[image.request]).total_seconds()), 1e-3
            )

    def test_earliest_on_any_satellite(self):
        """
        Tests that a request is imaged at its earliest time on any satellite:
        by a trailing satellite that is free, rather than after an image by
        a leading one whose opportunity starts first.
        """
        lead = SATELLITE.model_copy(update={"name": "lead"})
        trail = SATELLITE.model_copy(
            update={
                "name": "trail",
                "orbit": SATELLITE.orbit.model_copy(update={"true_anomaly": 358.5}),
            }
        )
        below = wgs84.subpoint_of(lead.get_track(START + timedelta(minutes=20)))
        place = Point(below.longitude.degrees, below.latitude.degrees)
        requests = gpd.GeoDataFrame(
            {"priority": [2, 1]}, geometry=[place, place], crs="EPSG:4326"
        )
        end = START + timedelta(hours=1)
        opportunities = collect_imaging_opportunities(
            [lead, trail], requests, START, end
        )
        first = opportunities.groupby("satellite")["start"].min()
        self.assertLess(first["lead"], first["trail"])
        # the trailing satellite starts within the leading one's image
        dwell = timedelta(seconds=30)
        self.assertLess(first["trail"], first["lead"] + dwell)
        plan = schedule_tasks([lead, trail], requests, START, end, FAST, dwell=dwell)
        images = plan.observations.set_index("request")
        self.assertEqual(images.loc[0, "satellite"], "lead")
        self.assertEqual(images.loc[1, "satellite"], "trail")
        self.assertLess(
            abs((images.loc[1, "start"] - first["trail"]).total_seconds()), 1e-3
        )

    def test_times_without_time_zones(self):
        """
        Tests that a period without time zones raises an error, as of other
        analyses.
        """
        naive = START.replace(tzinfo=None)
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            schedule_tasks(
                SATELLITE,
                _requests(count=5),
                naive,
                naive + timedelta(hours=6),
                FAST,
                dwell=DWELL,
            )

    def test_unique_labels(self):
        """
        Tests that requests whose labels repeat raise an error.
        """
        requests = pd.concat([_requests(count=2), _requests(count=2, seed=2)])
        with self.assertRaisesRegex(ValueError, "unique"):
            collect_imaging_opportunities(SATELLITE, requests, START, END)

    def test_order(self):
        """
        Tests that requests without a priority have priority 1, and that
        those without an onset come first among requests that tie.
        """
        requests = _requests(count=3, priority=[0, np.nan, 2])
        self.assertEqual(_get_order(requests), [2, 1, 0])
        requests = _requests(
            count=2, onset=pd.to_datetime([START + timedelta(hours=1), None], utc=True)
        )
        self.assertEqual(_get_order(requests), [1, 0])

    def test_slews_that_do_not_settle(self):
        """
        Tests that an image is not scheduled if the slew to its target does
        not settle: a target that recedes from nadir nearly as fast as the
        body slews.
        """
        start = pd.Timestamp(START)

        def direction(time):
            angle = np.radians(1 + 0.99 * (time - start).total_seconds())
            return np.array([np.sin(angle), 0.0, np.cos(angle)])

        opportunity = SimpleNamespace(start=start, end=start + timedelta(hours=1))
        fitted = _fit(
            [],
            opportunity,
            SimpleNamespace(direction=direction),
            Agility(max_rate=1),
            timedelta(seconds=1),
            start,
            180,
        )
        self.assertIsNone(fitted)

    def test_attitudes(self):
        """
        Tests that the attitude of a satellite points at each target during
        its image, and at nadir, without observing, between images.
        """
        plan = schedule_tasks(
            SATELLITE, _dense_requests(), START, END, FAST, dwell=timedelta(seconds=5)
        )
        schedule = plan.attitudes["agile"]
        self.assertEqual(len(schedule.segments), 1 + 2 * len(plan.observations))
        self.assertEqual(
            [segment.observing for segment in schedule.segments[:3]],
            [False, True, False],
        )
        (satellite,) = plan.satellites()
        self.assertEqual(satellite.attitude, schedule)
        first = plan.observations.iloc[0]
        target = schedule.get_attitude(first["epoch"].to_pydatetime()).targets[0]
        self.assertAlmostEqual(target.longitude, first.geometry.x)

    def test_attitudes_hold_the_view(self):
        """
        Tests that the attitudes of the plan hold each target in the narrow
        field of view, observing, at the epoch of its image, and do not
        observe while slewing to it.
        """
        plan = schedule_tasks(
            SATELLITE, _dense_requests(), START, END, FAST, dwell=DWELL
        )
        (tasked,) = plan.satellites()
        instrument = tasked.get_instrument(0)
        for image in plan.observations.itertuples():
            target = wgs84.latlon(image.geometry.y, image.geometry.x)
            times = [
                image.epoch.to_pydatetime(),
                (image.start - image.slew_time / 2).round("us").to_pydatetime(),
            ]
            track = tasked.get_track(timescale.from_datetimes(times))
            self.assertTrue(instrument.is_in_field_of_view(track, target)[0])
            self.assertEqual(list(instrument.is_observing(track)), [True, False])
