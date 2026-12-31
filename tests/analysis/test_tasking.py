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

from tatc._core.time import to_time
from tatc.analysis import (
    TaskingPlan,
    collect_imaging_opportunities,
    compute_tasking_metrics,
    schedule_tasks,
)
from tatc.analysis._pointing import _get_direction, get_slew_angle, Pointing, View
from tatc.analysis._timelines import Candidate, Image, OrbitLimit
from tatc.analysis.tasking import _get_order
from tatc.constants import timescale
from tatc.schemas import (
    Agility,
    CircularOrbit,
    GeneralPerturbationsOrbit,
    LimbSounder,
    PointedInstrument,
    Satellite,
    WalkerConstellation,
)
from tatc.utils import compute_view_angles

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
            pointing = Pointing(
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

    def test_never_commanded(self):
        """
        Tests that a satellite that receives no command has no opportunities:
        without uplinks, with only those of another satellite, or with only
        contacts before the onsets.
        """
        contact = pd.Timestamp(START + timedelta(hours=1))
        uplinks = pd.DataFrame(
            {
                "satellite": [SATELLITE.name],
                "start": [contact],
                "end": [contact + pd.Timedelta(minutes=10)],
            }
        )
        requests = _requests(onset=[START + timedelta(hours=2)] * 30)
        self.assertGreater(
            len(collect_imaging_opportunities(SATELLITE, requests, START, END)), 0
        )
        for case, contacts in (
            ("none", uplinks[:0]),
            ("another satellite", uplinks.assign(satellite="other")),
            ("before the onsets", uplinks),
        ):
            with self.subTest(case):
                found = collect_imaging_opportunities(
                    SATELLITE, requests, START, END, uplinks=contacts
                )
                self.assertEqual(len(found), 0)
        plan = schedule_tasks(
            SATELLITE,
            requests,
            START,
            END,
            Agility(max_rate=1),
            dwell=timedelta(seconds=1),
            uplinks=uplinks[:0],
        )
        self.assertEqual(len(plan.observations), 0)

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

    def _fit_receding(self, rate):
        """
        Fits an image of a target that recedes from nadir at a rate (degrees
        per second), from 1 degree, by a body that slews 1 degree per second.
        """
        start = pd.Timestamp(START)
        seconds = np.arange(151)
        pointing = Pointing.from_samples(
            start, timedelta(seconds=1), 0 * seconds, 1 + rate * seconds
        )
        return Candidate(
            [],
            SimpleNamespace(start=start, end=start + timedelta(seconds=150)),
            pointing,
            Agility(max_rate=1),
            timedelta(seconds=1),
            start,
            180,
        ).find_earliest()

    def test_receding_targets(self):
        """
        Tests that an image of a target that recedes nearly as fast as the
        body slews is scheduled when the slew catches up with it, and that of
        one that it does not catch up with is not scheduled.
        """
        for rate in (0.5, 0.9, 0.99):
            position, time = self._fit_receding(rate)
            self.assertEqual(position, 0)
            seconds = (time - pd.Timestamp(START)).total_seconds()
            self.assertAlmostEqual(seconds, 1 / (1 - rate), places=5)
        self.assertIsNone(self._fit_receding(1))

    def test_brief_fits(self):
        """
        Tests that an image that fits between two others for less than a
        second is scheduled between them, at the earliest such time, and that
        one that does not quite fit is not.
        """
        start = pd.Timestamp(START)

        def second(value):
            return start + pd.Timedelta(microseconds=round(value * 1e6))

        def image(begin, end):
            nadir = View(np.array([0.0, 0.0, 1.0]), np.zeros(3))
            return Image(0, "agile", 0, second(begin), second(end), nadir, nadir)

        # from nadir at 10 s: 10 s to slew, 1 s to image, and 10 s to slew back
        for spare in (0, 0.001, 0.25, 0.5, 0.9, -0.001):
            for opens in (0, 10.3, 12.71, 19.999, 20):
                with self.subTest(spare=spare, opens=opens):
                    fitted = Candidate(
                        [image(5, 10), image(31 + spare, 36 + spare)],
                        SimpleNamespace(start=second(opens), end=second(40)),
                        Pointing.from_samples(
                            second(opens), timedelta(seconds=1), [10] * 60, [0] * 60
                        ),
                        Agility(max_rate=1),
                        timedelta(seconds=1),
                        start,
                        None,
                    ).find_earliest()
                    if spare < 0:
                        self.assertIsNone(fitted)
                    else:
                        self.assertEqual(fitted, (1, second(20)))

    def test_earliest_feasible_times(self):
        """
        Tests that the second of two images is scheduled if it is feasible, at
        the earliest such time, by a scan of the times of its opportunity.
        """
        end = START + timedelta(minutes=12)
        orbit = SATELLITE.orbit.to_gp_orbit()
        track = orbit.get_geographic_position(START + timedelta(minutes=5))
        rng = np.random.default_rng(0)
        dwell, step = pd.Timedelta(seconds=10), pd.Timedelta(seconds=1)
        found = 0
        for rate in (1, 1.25, 1.5) * 8:
            offsets = rng.uniform(-3, 3, (2, 2))
            places = [
                Point(track.longitude.degrees + x, track.latitude.degrees + y)
                for x, y in offsets
            ]
            requests = gpd.GeoDataFrame(geometry=places, crs="EPSG:4326")
            agility = Agility(max_rate=rate, max_acceleration=rate / 2, settle_time=5)
            opportunities = collect_imaging_opportunities(
                SATELLITE, requests, START, end
            ).set_index("request")
            images = schedule_tasks(
                SATELLITE, requests, START, end, agility, dwell=dwell, order=[0, 1]
            ).observations.set_index("request")
            if 0 not in images.index or 1 not in opportunities.index:
                continue
            pointings = [
                Pointing(SATELLITE, IMAGER, o.geometry, o.start, o.end, step)
                for o in (opportunities.loc[0], opportunities.loc[1])
            ]
            first, window = images.loc[0], opportunities.loc[1]

            def fits(time):
                if time >= first.end:
                    views = pointings[0].view(first.end), pointings[1].view(time)
                    left = time - first.end
                elif time + dwell <= first.start:
                    nadir = View(np.array([0.0, 0.0, 1.0]), np.zeros(3))
                    slew = get_slew_angle(agility, nadir, pointings[1].view(time))
                    if (time - START).total_seconds() < agility.get_slew_time(slew):
                        return False
                    views = (
                        pointings[1].view(time + dwell),
                        pointings[0].view(first.start),
                    )
                    left = first.start - time - dwell
                else:
                    return False
                slew = agility.get_slew_time(get_slew_angle(agility, *views))
                return left.total_seconds() >= slew

            times = pd.date_range(window.start, window.end - dwell, freq="100ms")
            earliest = next((time for time in times if fits(time)), None)
            if earliest is None:
                continue
            found += 1
            self.assertIn(1, images.index)
            time = images.start[1]
            self.assertLessEqual(time, earliest + pd.Timedelta(microseconds=1))
            self.assertGreater(time, earliest - pd.Timedelta(milliseconds=101))
        self.assertGreater(found, 10)

    def test_repeated_names(self):
        """
        Tests that satellites of the same name, whose images would be merged,
        are rejected.
        """
        other = SATELLITE.model_copy(
            update={"orbit": CircularOrbit(altitude=600e3, inclination=60, epoch=START)}
        )
        for function in (
            lambda: schedule_tasks(
                [SATELLITE, other], _requests(), START, END, FAST, dwell=timedelta(1)
            ),
            lambda: collect_imaging_opportunities(
                [SATELLITE, other], _requests(), START, END
            ),
        ):
            with self.assertRaisesRegex(ValueError, "distinct names.*'agile'"):
                function()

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


class TestSchedulingOptions(unittest.TestCase):
    """
    Tests the orders, dwell times, limits, and given opportunities of
    schedules.
    """

    def test_orders(self):
        """
        Tests the orders of requests: by profit, by flexibility (fewest
        opportunities first, those without any last), and as listed, which
        must list each request once.
        """
        # a missing profit is 1
        requests = _requests(count=3, priority=[3, 2, 1], profit=[0.5, 5, np.nan])
        self.assertEqual(_get_order(requests, "profit"), [1, 2, 0])
        opportunities = pd.DataFrame(
            {
                "request": [0, 0, 1, 2, 2, 2],
                "start": pd.to_datetime([START] * 6, utc=True),
                "end": pd.to_datetime(
                    [START + timedelta(minutes=m) for m in (1, 2, 1, 1, 1, 1)], utc=True
                ),
            }
        )
        self.assertEqual(_get_order(requests, "flexibility", opportunities), [1, 0, 2])
        self.assertEqual(
            _get_order(
                requests, "flexibility", opportunities[opportunities.request > 0]
            ),
            [1, 2, 0],
        )
        # opportunities count only within their requests' bounds
        pair = _requests(count=3)
        single = pd.DataFrame(
            {
                "request": [0, 1, 2],
                "start": pd.to_datetime([START] * 3, utc=True),
                "end": pd.to_datetime(
                    [START + timedelta(minutes=m) for m in (10, 5, 1)], utc=True
                ),
            }
        )
        self.assertEqual(_get_order(pair, "flexibility", single), [2, 1, 0])
        first = pd.Series(pd.Timestamp(START), index=pair.index)
        last = first + pd.to_timedelta([2, 60, 60], unit="min")
        # request 2 may only be imaged after its opportunity closes
        first[2] = first[2] + timedelta(minutes=30)
        self.assertEqual(
            _get_order(pair, "flexibility", single, (first, last)), [0, 1, 2]
        )
        self.assertEqual(_get_order(requests, [2, 0, 1]), [2, 0, 1])
        with self.assertRaisesRegex(ValueError, "once"):
            _get_order(requests, [2, 0])
        with self.assertRaisesRegex(ValueError, "order must be"):
            _get_order(requests, "other")

    def test_dwell_times(self):
        """
        Tests that requests may have their own dwell times (in seconds or as
        times), that missing ones take the given dwell time, and that missing
        or nonpositive ones raise errors.
        """
        requests = _dense_requests(count=20)
        dwells = np.arange(20) % 3 + 2.0
        plan = schedule_tasks(
            SATELLITE, requests.assign(dwell=dwells), START, END, FAST
        )
        self.assertGreater(len(plan.observations), 0)
        for image in plan.observations.itertuples():
            self.assertEqual(
                image.end - image.start, timedelta(seconds=dwells[image.request])
            )
        timed = requests.assign(
            dwell=[timedelta(seconds=3) if i % 2 else pd.NaT for i in range(20)]
        )
        plan = schedule_tasks(SATELLITE, timed, START, END, FAST, dwell=DWELL)
        for image in plan.observations.itertuples():
            expected = 3 if image.request % 2 else DWELL.total_seconds()
            self.assertEqual(image.end - image.start, timedelta(seconds=expected))
        mixed = requests.assign(
            dwell=[timedelta(seconds=3) if i % 2 else 4 for i in range(20)]
        )
        plan = schedule_tasks(SATELLITE, mixed, START, END, FAST)
        for image in plan.observations.itertuples():
            expected = 3 if image.request % 2 else 4
            self.assertEqual(image.end - image.start, timedelta(seconds=expected))
        with self.assertRaisesRegex(ValueError, "dwell"):
            schedule_tasks(SATELLITE, requests, START, END, FAST)
        with self.assertRaisesRegex(ValueError, "positive"):
            schedule_tasks(SATELLITE, requests.assign(dwell=0), START, END, FAST)

    def test_images_per_orbit(self):
        """
        Tests that a limit of images by orbit leaves at most that many images
        in each orbit of a satellite, counted from the start of the period.
        """
        requests = _dense_requests()
        free = schedule_tasks(SATELLITE, requests, START, END, FAST, dwell=DWELL)
        limited = schedule_tasks(
            SATELLITE, requests, START, END, FAST, dwell=DWELL, max_images_per_orbit=2
        )
        period = SATELLITE.orbit.get_orbit_period()
        orbits = (limited.observations["start"] - pd.Timestamp(START)) // period
        self.assertLessEqual(orbits.value_counts().max(), 2)
        self.assertGreater(
            ((free.observations["start"] - pd.Timestamp(START)) // period)
            .value_counts()
            .max(),
            2,
        )
        self.assertLess(len(limited.observations), len(free.observations))
        # the period is that of the element in use, not of an earlier orbit, in
        # one of which (of about a day) the satellite passes twice
        used = SATELLITE.orbit.to_gp_orbit().elements[0]
        earlier = used.model_copy(
            update={
                "epoch": START - timedelta(days=30),
                "mean_motion": used.mean_motion / 15,
            }
        )
        moved = SATELLITE.model_copy(
            update={
                "orbit": GeneralPerturbationsOrbit(
                    elements=[earlier, used],
                    element_switch_times=[START - timedelta(days=1)],
                )
            }
        )
        starts, expected = (
            schedule_tasks(
                satellite,
                requests,
                START,
                START + timedelta(days=2),
                FAST,
                dwell=DWELL,
                max_images_per_orbit=2,
            ).observations["start"]
            for satellite in (moved, SATELLITE)
        )
        self.assertEqual(len(starts), len(expected))
        errors = starts - expected
        # (opportunities are found to within a millisecond)
        self.assertLess(errors.abs().max(), timedelta(milliseconds=2))
        with self.assertRaisesRegex(ValueError, "positive"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                max_images_per_orbit=0,
            )

    def test_given_opportunities(self):
        """
        Tests that given opportunities, as collected, give the same schedule,
        and that given ones are checked.
        """
        requests = _dense_requests()
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        plan = schedule_tasks(SATELLITE, requests, START, END, FAST, dwell=DWELL)
        given = schedule_tasks(
            SATELLITE,
            requests,
            START,
            END,
            FAST,
            dwell=DWELL,
            opportunities=opportunities.sample(frac=1, random_state=1),
        )
        pd.testing.assert_frame_equal(plan.observations, given.observations)
        with self.assertRaisesRegex(ValueError, "lack the columns"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=opportunities.drop(columns="target_hash"),
            )
        with self.assertRaisesRegex(ValueError, "unknown requests"):
            schedule_tasks(
                SATELLITE,
                requests[:10],
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=opportunities,
            )
        with self.assertRaisesRegex(ValueError, "unknown satellites"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=opportunities.assign(satellite="other"),
            )
        with self.assertRaisesRegex(ValueError, "uplinks"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=opportunities,
                uplinks=pd.DataFrame(),
            )

    def test_given_angles(self):
        """
        Tests that given angles point the views of opportunities: images lie
        within them, with slews between them as the agility measures them by
        their angles, even beyond the field of regard.
        """
        requests = _dense_requests()
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        rng = np.random.default_rng(4)
        samples = [
            int((row.end - row.start).total_seconds()) + 1
            for row in opportunities.itertuples()
        ]
        angled = opportunities.assign(
            roll=[
                np.full(n, a)
                for n, a in zip(samples, rng.uniform(-60, 60, len(samples)))
            ],
            pitch=[np.linspace(20, -20, n) for n in samples],
            yaw=[
                np.full(n, a)
                for n, a in zip(samples, rng.uniform(-10, 10, len(samples)))
            ],
        )
        axes = Agility(max_rate=5, slew_angle="axes")
        plan = schedule_tasks(
            SATELLITE, requests, START, END, axes, dwell=DWELL, opportunities=angled
        )
        images = plan.observations
        self.assertGreater(len(images), 1)
        rows = angled.set_index("request")
        # the given rolls, even beyond the reach of 30 degrees
        given = [rows.loc[[request]].iloc[0].roll[0] for request in images["request"]]
        np.testing.assert_allclose(images["roll"], given)
        self.assertGreater(images["roll"].abs().max(), 30)
        for previous, image in zip(
            images.iloc[:-1].itertuples(), images.iloc[1:].itertuples()
        ):
            before = rows.loc[[previous.request]].iloc[0]
            after = rows.loc[[image.request]].iloc[0]
            at_end = (previous.end - before.start).total_seconds()
            at_start = (image.start - after.start).total_seconds()
            angle = (
                abs(after.roll[0] - before.roll[0])
                + abs(
                    np.interp(at_start, np.arange(len(after.pitch)), after.pitch)
                    - np.interp(at_end, np.arange(len(before.pitch)), before.pitch)
                )
                + abs(after.yaw[0] - before.yaw[0])
            )
            self.assertAlmostEqual(image.slew_angle, angle, places=6)
            self.assertGreaterEqual(
                (image.start - previous.end).total_seconds() + 1e-6, angle / 5
            )
        with self.assertRaisesRegex(ValueError, "samples"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                axes,
                dwell=DWELL,
                opportunities=angled.assign(yaw=[[0.0]] * len(angled)),
            )

    def test_full_orbits(self):
        """
        Tests that an image whose earliest time falls in a full orbit fits at
        the start of the next orbit, within the same opportunity, and not
        beyond the opportunity.
        """
        start = pd.Timestamp(START)
        period = 600.0
        zeros = np.zeros(1201)
        pointing = Pointing.from_samples(start, timedelta(seconds=1), zeros, zeros)
        view = pointing.view(start)
        timeline = [
            Image(0, "agile", 0, start, start + pd.Timedelta(seconds=5), view, view)
        ]
        agility = Agility(max_rate=5, slew_angle="axes")
        opportunity = SimpleNamespace(
            start=start + pd.Timedelta(seconds=500),
            end=start + pd.Timedelta(seconds=700),
        )
        fitted = Candidate(
            timeline,
            opportunity,
            pointing,
            agility,
            timedelta(seconds=10),
            start,
            None,
            orbit_limit=OrbitLimit(period, 1, start),
        ).find_earliest()
        self.assertEqual(fitted, (1, start + pd.Timedelta(seconds=period)))
        short = SimpleNamespace(
            start=opportunity.start, end=start + pd.Timedelta(seconds=605)
        )
        self.assertIsNone(
            Candidate(
                timeline,
                short,
                pointing,
                agility,
                timedelta(seconds=10),
                start,
                None,
                orbit_limit=OrbitLimit(period, 1, start),
            ).find_earliest()
        )
        # a period that is not of whole seconds, to the microsecond (as those
        # of orbits are): the image is at the very start of the next orbit
        odd = 5606.569132
        crossing = SimpleNamespace(
            start=start + pd.Timedelta(seconds=odd - 100),
            end=start + pd.Timedelta(seconds=odd + 100),
        )
        position, time = Candidate(
            timeline,
            crossing,
            pointing,
            agility,
            timedelta(seconds=10),
            start,
            None,
            orbit_limit=OrbitLimit(odd, 1, start),
        ).find_earliest()
        self.assertEqual(position, 1)
        self.assertEqual(time - start, pd.Timedelta(seconds=odd))
        # bounds of the request narrow the opportunity
        bounded = Candidate(
            [],
            opportunity,
            pointing,
            agility,
            timedelta(seconds=10),
            start,
            None,
            bounds=(start + pd.Timedelta(seconds=650), start + pd.Timedelta(hours=1)),
        ).find_earliest()
        self.assertEqual(bounded, (0, start + pd.Timedelta(seconds=650)))

    def test_given_bounds(self):
        """
        Tests that requests are imaged within given opportunities only from
        their onsets to their expiry times, within the period.
        """
        requests = _dense_requests()
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        # bounds within the satellite's pass over the requests
        first, last = opportunities["start"].min(), opportunities["end"].max()
        onset, expires = first + (last - first) / 4, first + (last - first) * 3 / 4
        bounded = requests.assign(
            onset=[onset] * len(requests), expires=[expires] * len(requests)
        )
        plan = schedule_tasks(
            SATELLITE,
            bounded,
            START,
            END,
            FAST,
            dwell=DWELL,
            opportunities=opportunities,
        )
        images = plan.observations
        self.assertGreater(len(images), 0)
        self.assertGreaterEqual(images["start"].min(), onset)
        self.assertLessEqual(images["end"].max(), expires)
        ended = schedule_tasks(
            SATELLITE,
            requests,
            START,
            expires.to_pydatetime(),
            FAST,
            dwell=DWELL,
            opportunities=opportunities,
        )
        self.assertGreater(len(ended.observations), 0)
        self.assertLessEqual(ended.observations["end"].max(), expires)

    def test_given_beyond_reach(self):
        """
        Tests that requests are imaged within reach during given opportunities
        that start before their targets are within it and end after, even if
        so long before or after that the targets are beyond the horizon.
        """
        requests = _requests()
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        reach = IMAGER.field_of_regard / 2
        for seconds in (0, 0.1, 1, 30, 3600):
            margin = pd.Timedelta(seconds=seconds)
            plan = schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=opportunities.assign(
                    start=opportunities["start"] - margin,
                    end=opportunities["end"] + margin,
                ),
            )
            images = plan.observations
            self.assertEqual(set(images["request"]), set(opportunities["request"]))
            self.assertGreater(images["platform_alt"].min(), 0)
            for image in images.itertuples():
                times = pd.DatetimeIndex([image.start, image.end]).to_pydatetime()
                roll, pitch = compute_view_angles(
                    SATELLITE.get_track(to_time(times)),
                    wgs84.latlon(image.geometry.y, image.geometry.x),
                )
                self.assertLess(_off_nadir(roll, pitch).max(), reach + 0.02)

    def test_reach(self):
        """
        Tests that an image is at the earliest time at which its target is
        within reach at its start and end, if there is any, however brief.
        """
        start = pd.Timestamp(START)
        # a target that passes from 40 degrees ahead to 40 degrees behind
        pitch = np.arange(40.0, -41, -1)
        pointing = Pointing.from_samples(
            start, timedelta(seconds=1), np.zeros(len(pitch)), pitch
        )
        opportunity = SimpleNamespace(
            start=start + pd.Timedelta(seconds=0.5),
            end=start + pd.Timedelta(seconds=80),
        )
        # within 30 degrees (and a tolerance of 0.01) from 9.99 to 70.01 s
        for dwell, expected in ((10, 9.99), (60, 9.99), (60.1, None)):
            fitted = Candidate(
                [],
                opportunity,
                pointing,
                Agility(max_rate=10),
                timedelta(seconds=dwell),
                start,
                30.0,
            ).find_earliest()
            if expected is None:
                self.assertIsNone(fitted)
            else:
                self.assertIsNotNone(fitted)
                self.assertEqual(fitted[0], 0)
                self.assertAlmostEqual(
                    (fitted[1] - start).total_seconds(), expected, delta=2e-6
                )

    def test_given_angles_checked(self):
        """
        Tests that given angles need both roll and pitch, finite, and that
        unknown requests of labels of mixed types are reported.
        """
        requests = _dense_requests()
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        samples = [
            np.zeros(int((row.end - row.start).total_seconds()) + 1)
            for row in opportunities.itertuples()
        ]
        with self.assertRaisesRegex(ValueError, "both roll and pitch"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=opportunities.assign(roll=samples),
            )
        missing = [np.full(len(values), np.nan) for values in samples]
        with self.assertRaisesRegex(ValueError, "finite"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=opportunities.assign(roll=missing, pitch=samples),
            )
        mixed = opportunities.astype({"request": object})
        mixed.loc[mixed.index[:2], "request"] = ["x", 10**6]
        with self.assertRaisesRegex(ValueError, "unknown requests"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                FAST,
                dwell=DWELL,
                opportunities=mixed,
            )

    def test_slew_angles(self):
        """
        Tests the angles of slews: between directions, or the sum of the
        changes of the angles.
        """
        before = View(_get_direction(10, 0), np.array([10.0, 0.0, 5.0]))
        after = View(_get_direction(-10, 20), np.array([-10.0, 20.0, -5.0]))
        self.assertAlmostEqual(
            get_slew_angle(Agility(max_rate=1, slew_angle="axes"), before, after), 50
        )
        eigen = get_slew_angle(Agility(max_rate=1), before, after)
        self.assertLess(eigen, 50)
        self.assertGreater(eigen, 20)


class TestTaskingMetrics(unittest.TestCase):
    """
    Tests the metrics of schedules.
    """

    def test_metrics(self):
        """
        Tests the images, profit, completion, balance, and timeliness of a
        schedule.
        """
        requests = _requests(count=4, profit=[1, 2, 3, np.nan])
        start = pd.Timestamp(START)
        images = gpd.GeoDataFrame(
            {
                "request": [0, 1, 3],
                "satellite": ["a", "a", "b"],
                "start": [start + timedelta(hours=h) for h in (6, 12, 18)],
            },
            geometry=requests.geometry.iloc[[0, 1, 3]].to_numpy(),
        )
        metrics = compute_tasking_metrics(
            images, requests, START, END, satellites=["a", "b"]
        )
        self.assertEqual(metrics["images"], 3)
        self.assertEqual(metrics["profit"], 4)
        self.assertEqual(metrics["completion"], 0.75)
        # counts 2 and 1: mean 1.5, standard deviation 0.5
        self.assertAlmostEqual(metrics["balance"], 1 - 0.5 / 1.5)
        self.assertAlmostEqual(metrics["timeliness"], (0.25 + 0.5 + 0.75 + 1) / 4)
        # a satellite without images counts: 2, 1, and 0
        idle = compute_tasking_metrics(
            images, requests, START, END, satellites=["a", "b", "c"]
        )
        self.assertAlmostEqual(idle["balance"], 1 - np.sqrt(2 / 3))
        empty = compute_tasking_metrics(
            images[:0], requests, START, END, satellites=["a", "b"]
        )
        self.assertEqual(empty["completion"], 0)
        self.assertTrue(np.isnan(empty["balance"]))
        self.assertEqual(empty["timeliness"], 1)
        with self.assertRaisesRegex(ValueError, "not among the requests"):
            compute_tasking_metrics(images, requests[:2], START, END, satellites="ab")
        with self.assertRaisesRegex(ValueError, "not among the satellites"):
            compute_tasking_metrics(images, requests, START, END, satellites=["a"])
        with self.assertRaisesRegex(ValueError, "give the satellites"):
            compute_tasking_metrics(images, requests, START, END)
        # times without time zones (or as text) are UTC
        for starts in (
            images["start"].dt.tz_localize(None),
            images["start"].dt.tz_localize(None).astype(str),
        ):
            naive = compute_tasking_metrics(
                images.assign(start=starts), requests, START, END, satellites="ab"
            )
            pd.testing.assert_series_equal(naive, metrics)

    def test_schedule(self):
        """
        Tests the metrics of a schedule: images are its observations.
        """
        requests = _dense_requests()
        plan = schedule_tasks(SATELLITE, requests, START, END, FAST, dwell=DWELL)
        metrics = compute_tasking_metrics(plan, requests, START, END)
        self.assertEqual(metrics["images"], len(plan.observations))
        self.assertEqual(metrics["balance"], 1)
        # an idle satellite of the plan counts against its balance
        idle = SATELLITE.model_copy(update={"name": "idle"})
        both = TaskingPlan(
            plan.observations, plan.unscheduled, plan.attitudes, [SATELLITE, idle]
        )
        self.assertEqual(
            compute_tasking_metrics(both, requests, START, END)["balance"], 0
        )
        # a satellite with only sounders, which images no targets, does not
        sounder = LimbSounder(
            name="limb",
            scan_azimuth=0,
            scan_elevations=[10e3, 50e3],
            scan_duration=timedelta(seconds=20),
        )
        limb = SATELLITE.model_copy(update={"name": "limb", "instruments": [sounder]})
        with_limb = TaskingPlan(
            plan.observations, plan.unscheduled, plan.attitudes, [SATELLITE, limb]
        )
        self.assertEqual(
            compute_tasking_metrics(with_limb, requests, START, END)["balance"], 1
        )
        self.assertEqual(metrics["profit"], len(plan.observations))

    def test_requests_type(self):
        """
        Test that requests that are not a GeoDataFrame raise a `TypeError`.
        """
        satellite = Satellite(
            name="A", orbit=CircularOrbit(altitude=500e3, inclination=50, epoch=START)
        )
        with self.assertRaisesRegex(TypeError, "GeoDataFrame"):
            collect_imaging_opportunities(satellite, [Point(0, 0)], START, END)
