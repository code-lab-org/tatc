"""
Unit tests for the pointing limits, preferred times, and search of schedules
of the tatc.analysis.tasking module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import itertools
import unittest
from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from unittest import mock

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point
from skyfield.api import wgs84

from tatc._core.time import to_time
from tatc.analysis import (
    _pointing_limits,
    _scheduler,
    _timelines,
    collect_imaging_opportunities,
    compute_tasking_metrics,
    schedule_tasks,
)
from tatc.schemas import (
    Agility,
    CircularOrbit,
    PointedInstrument,
    PointingLimits,
    Satellite,
    WalkerConstellation,
)
from tatc.utils import compute_view_angles

START = datetime(2026, 6, 1, tzinfo=timezone.utc)
END = START + timedelta(days=1)
DWELL = timedelta(seconds=8)
AGILITY = Agility(max_rate=1, max_acceleration=0.5, settle_time=5)
IMAGER = PointedInstrument(
    name="imager",
    field_of_regard=80,
    cross_track_field_of_view=1,
    along_track_field_of_view=1,
)
SATELLITE = Satellite(
    name="agile",
    orbit=CircularOrbit(altitude=500e3, inclination=97.4, epoch=START),
    instruments=[IMAGER],
)


def _requests(count, seed=1, box=(-120, -80, 30, 48), **columns):
    """Requests at random points of a box, with random profits."""
    rng = np.random.default_rng(seed)
    points = [
        Point(x, y)
        for x, y in zip(rng.uniform(*box[:2], count), rng.uniform(*box[2:], count))
    ]
    columns.setdefault("profit", rng.integers(1, 6, count).astype(float))
    return gpd.GeoDataFrame(columns, geometry=points, crs="EPSG:4326")


def _crowd(count, seed=1):
    """Requests crowded beneath the satellite 10 minutes after the start."""
    place = wgs84.geographic_position_of(
        SATELLITE.get_track(to_time(START + timedelta(minutes=10)))
    )
    x, y = place.longitude.degrees, place.latitude.degrees
    width = 2 / np.cos(np.radians(y))
    return _requests(count, seed, box=(x - width, x + width, y - 2, y + 2))


def _view(satellite, target, times):
    """The roll, pitch, and incidence angles of views of a target at times."""
    track = satellite.get_track(to_time(times.to_pydatetime()))
    position = wgs84.latlon(target.y, target.x)
    roll, pitch = compute_view_angles(track, position)
    elevation = (track - position.at(track.t)).altaz()[0].degrees
    return roll, pitch, 90 - elevation


def _off_nadir(roll, pitch):
    return np.degrees(np.arccos(np.cos(np.radians(roll)) * np.cos(np.radians(pitch))))


def _profit(plan, requests):
    return requests.loc[plan.observations["request"], "profit"].sum()


class TestLimits(unittest.TestCase):
    """
    Tests the limits to the pointing at targets.
    """

    def _check(self, requests, limits, most=None):
        """
        Checks that the opportunities with limits are the parts of those
        without within the limits, at times sampled of each.
        """
        plain = gpd.GeoDataFrame(geometry=requests.geometry)
        everything = collect_imaging_opportunities(SATELLITE, plain, START, END)
        limited = collect_imaging_opportunities(
            SATELLITE, requests, START, END, limits=limits
        )
        inside = 0
        for row in everything.itertuples():
            times = pd.date_range(row.start, row.end, periods=500)
            angles = _view(SATELLITE, row.geometry, times)
            margins = (limits or PointingLimits()).compute_margins(*angles)
            if most is not None and np.isfinite(most[row.request]):
                off_nadir = most[row.request] - _off_nadir(*angles[:2])
                margins = np.vstack([margins, off_nadir])
            least = margins.min(axis=0, initial=90)
            covered = np.zeros(len(times), dtype=bool)
            for part in limited[limited["request"] == row.request].itertuples():
                covered |= (times >= part.start) & (times <= part.end)
            np.testing.assert_array_equal(covered[least > 0.005], True)
            np.testing.assert_array_equal(covered[least < -0.005], False)
            inside += np.count_nonzero(covered)
        self.assertGreater(inside, 0)
        self.assertTrue(limited["start"].is_monotonic_increasing)
        return everything, limited

    def test_side_looking(self):
        """
        Tests the opportunities of a side-looking radar.
        """
        limits = PointingLimits(max_pitch=3, min_incidence=20, max_incidence=42)
        self._check(_requests(40), limits)

    def test_blind_zone(self):
        """
        Tests that a pass over the angles beneath a satellite has two
        opportunities, before and after them.
        """
        limits = PointingLimits(min_incidence=20)
        everything, limited = self._check(_crowd(10), limits)
        self.assertGreater(len(limited), len(everything))

    def test_sides(self):
        """
        Tests that the opportunities to either side are those to each.
        """
        requests = _requests(40)
        counts = {}
        for side in ("either", "left", "right"):
            limits = PointingLimits(max_pitch=3, min_roll=10, side=side)
            _, limited = self._check(requests, limits)
            counts[side] = len(limited)
        self.assertGreater(min(counts.values()), 0)
        self.assertEqual(counts["either"], counts["left"] + counts["right"])

    def test_max_off_nadir(self):
        """
        Tests that requests are imaged within their maximum off-nadir angles,
        and those without one within the field of regard.
        """
        most = np.where(np.arange(40) % 3 == 0, np.nan, 15.0)
        requests = _requests(40, max_off_nadir=most)
        self._check(requests, None, most)
        plan = schedule_tasks(SATELLITE, requests, START, END, AGILITY, dwell=DWELL)
        images = plan.observations
        limited = images["request"] % 3 != 0
        self.assertTrue(limited.any() and (~limited).any())
        self.assertLessEqual(images.loc[limited, "off_nadir"].max(), 15.01)
        self.assertGreater(images.loc[~limited, "off_nadir"].max(), 15.01)

    def test_schedule(self):
        """
        Tests that images are within the limits throughout.
        """
        limits = PointingLimits(max_pitch=5, min_incidence=20, max_incidence=42)
        for prefer in ("earliest", "least_off_nadir"):
            plan = schedule_tasks(
                SATELLITE,
                _requests(40),
                START,
                END,
                AGILITY,
                dwell=DWELL,
                limits=limits,
                prefer=prefer,
            )
            self.assertGreater(len(plan.observations), 0)
            for image in plan.observations.itertuples():
                times = pd.date_range(image.start, image.end, periods=20)
                margins = limits.compute_margins(
                    *_view(SATELLITE, image.geometry, times)
                )
                self.assertGreater(margins.min(), -0.005)

    def test_by_satellite(self):
        """
        Tests that limits of a satellite do not limit others, and that those
        of unknown satellites are rejected.
        """
        walker = WalkerConstellation(
            name="walker",
            orbit=SATELLITE.orbit,
            instruments=[IMAGER],
            number_satellites=2,
            number_planes=2,
        )
        first, second = walker.generate_members()
        requests = _requests(30)
        limits = PointingLimits(max_pitch=3)
        everything = collect_imaging_opportunities(walker, requests, START, END)
        limited = collect_imaging_opportunities(
            walker, requests, START, END, limits={first.name: limits}
        )

        def get_length(frame, name):
            rows = frame[frame["satellite"] == name]
            return (rows["end"] - rows["start"]).sum()

        self.assertEqual(
            get_length(limited, second.name), get_length(everything, second.name)
        )
        self.assertLess(
            get_length(limited, first.name), get_length(everything, first.name) / 2
        )
        with self.assertRaisesRegex(ValueError, "unknown satellites"):
            collect_imaging_opportunities(
                walker, requests, START, END, limits={"other": limits}
            )

    def test_none_within(self):
        """
        Tests that no opportunities are an empty frame of the same columns.
        """
        requests = _requests(10, max_off_nadir=[1e-6] * 10)
        found = collect_imaging_opportunities(SATELLITE, requests, START, END)
        everything = collect_imaging_opportunities(SATELLITE, _requests(10), START, END)
        self.assertEqual(len(found), 0)
        self.assertEqual(list(found.columns), list(everything.columns))
        plan = schedule_tasks(
            SATELLITE,
            requests,
            START,
            END,
            AGILITY,
            dwell=DWELL,
            search_iterations=5,
        )
        self.assertEqual(len(plan.unscheduled), 10)

    def test_no_limits(self):
        """
        Tests that limits without any angle, or of `None` for a satellite,
        leave the opportunities as they are, alone or with a maximum off-nadir
        angle.
        """
        for requests in (_requests(20), _requests(20, max_off_nadir=[15.0] * 20)):
            everything = collect_imaging_opportunities(SATELLITE, requests, START, END)
            self.assertGreater(len(everything), 0)
            for limits in (
                PointingLimits(),
                {"agile": PointingLimits()},
                {"agile": None},
            ):
                found = collect_imaging_opportunities(
                    SATELLITE, requests, START, END, limits=limits
                )
                pd.testing.assert_frame_equal(found, everything)
        plans = [
            schedule_tasks(
                SATELLITE,
                _requests(20),
                START,
                END,
                AGILITY,
                dwell=DWELL,
                limits=limits,
            )
            for limits in (None, PointingLimits())
        ]
        pd.testing.assert_frame_equal(plans[0].observations, plans[1].observations)

    def test_tight_pitch(self):
        """
        Tests that every pass over broadside has an opportunity, however tight
        the limit to the pitch angle, for as long as the pitch is within it.
        """
        requests = _requests(40)
        everything = collect_imaging_opportunities(SATELLITE, requests, START, END)
        for most in (0.5, 0.1, 0.02):
            limited = collect_imaging_opportunities(
                SATELLITE, requests, START, END, limits=PointingLimits(max_pitch=most)
            )
            expected = []
            for row in everything.itertuples():
                times = pd.date_range(row.start, row.end, freq="1s")
                pitch = _view(SATELLITE, row.geometry, times)[1]
                crossed = np.flatnonzero((pitch[:-1] > 0) & (pitch[1:] <= 0))
                # from the pitch rate at broadside (degrees per second)
                expected.extend(2 * most / (pitch[crossed] - pitch[crossed + 1]))
            self.assertGreater(len(expected), 20)
            self.assertEqual(len(limited), len(expected))
            lengths = (limited["end"] - limited["start"]).dt.total_seconds()
            np.testing.assert_allclose(np.sort(lengths), np.sort(expected), rtol=0.01)

    def test_brief(self):
        """
        Tests that limits to the off-nadir and incidence angles that a pass
        overhead meets, or does not meet, for less than the time between
        samples bound its opportunities at the right times.
        """
        middle = pd.Timestamp(START + timedelta(minutes=10))
        place = wgs84.geographic_position_of(
            SATELLITE.get_track(to_time(middle.to_pydatetime()))
        )
        beneath = Point(place.longitude.degrees, place.latitude.degrees)
        # (sampled half a second before and after the middle)
        window = pd.DataFrame(
            {
                "request": [0],
                "geometry": [beneath],
                "satellite": ["agile"],
                "start": [middle - pd.Timedelta(seconds=20.5)],
                "end": [middle + pd.Timedelta(seconds=20.5)],
            }
        )
        times = pd.date_range(middle, periods=1001, freq="1ms")
        roll, pitch, incidence = _view(SATELLITE, beneath, times)
        for angle in (0.1, 0.3):
            for limits, most, angles, count in (
                ({}, pd.Series([angle]), _off_nadir(roll, pitch), 1),
                ({"max_incidence": angle}, None, incidence, 1),
                ({"min_incidence": angle}, None, incidence, 2),
            ):
                found = _pointing_limits.limit_opportunities(
                    window,
                    {"agile": (SATELLITE, IMAGER)},
                    {"agile": PointingLimits(**limits)} if limits else {},
                    most,
                )
                self.assertEqual(len(found), count)
                # the time after the middle at which the angle is the limit
                edge = times[np.argmax(angles >= angle)]
                self.assertGreater(edge, middle)
                bound = found["end"].iloc[0] if count == 1 else found["start"].iloc[1]
                self.assertAlmostEqual((bound - edge).total_seconds(), 0, delta=0.005)

    def test_invalid_max_off_nadir(self):
        """
        Tests that maximum off-nadir angles must be positive.
        """
        requests = _requests(2, max_off_nadir=[10, 0])
        with self.assertRaisesRegex(ValueError, "must be positive"):
            collect_imaging_opportunities(SATELLITE, requests, START, END)

    def test_given_opportunities(self):
        """
        Tests that limits apply to given opportunities, but not to those with
        angles, for which they are rejected.
        """
        requests = _requests(20)
        limits = PointingLimits(max_pitch=5)
        options = {"dwell": DWELL, "limits": limits}
        everything = collect_imaging_opportunities(SATELLITE, requests, START, END)
        given = schedule_tasks(
            SATELLITE,
            requests,
            START,
            END,
            AGILITY,
            opportunities=everything,
            **options,
        )
        collected = schedule_tasks(SATELLITE, requests, START, END, AGILITY, **options)
        self.assertGreater(len(given.observations), 0)
        self.assertEqual(
            list(given.observations["request"]), list(collected.observations["request"])
        )
        angles = everything.assign(roll=[[0.0]] * len(everything))
        angles["pitch"] = angles["roll"]
        with self.assertRaisesRegex(ValueError, "do not apply"):
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                AGILITY,
                opportunities=angles,
                **options,
            )


class TestPreference(unittest.TestCase):
    """
    Tests the preferred times of images.
    """

    def test_least_off_nadir(self):
        """
        Tests that an image alone is at the time closest to nadir of all its
        opportunities, as sampled.
        """
        for k in range(8):
            requests = _requests(1, seed=k)
            everything = collect_imaging_opportunities(SATELLITE, requests, START, END)
            if len(everything) == 0:
                continue
            plan = schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                AGILITY,
                dwell=DWELL,
                prefer="least_off_nadir",
            )
            expected = min(
                _off_nadir(
                    *_view(
                        SATELLITE,
                        row.geometry,
                        pd.date_range(
                            row.start + DWELL / 2, row.end - DWELL / 2, freq="100ms"
                        ),
                    )[:2]
                ).min()
                for row in everything.itertuples()
            )
            found = plan.observations["off_nadir"].iloc[0]
            self.assertAlmostEqual(found, expected, delta=0.005)

    def test_limit_by_orbit(self):
        """
        Tests that the images closest to nadir are within the limit of each
        orbit.
        """
        requests = _crowd(12)
        plan = schedule_tasks(
            SATELLITE,
            requests,
            START,
            START + timedelta(hours=12),
            Agility(max_rate=5),
            dwell=DWELL,
            prefer="least_off_nadir",
            max_images_per_orbit=2,
            search_iterations=20,
        )
        period = SATELLITE.orbit.get_orbit_period()
        orbits = (plan.observations["start"] - pd.Timestamp(START)) // period
        self.assertGreater(len(orbits), 0)
        self.assertEqual(orbits.value_counts().max(), 2)

    def test_beyond_reach(self):
        """
        Tests that images are at the same times during given opportunities
        that also have times at which their targets are out of reach, or on the
        other side of the Earth, where the angle from nadir is small as well.
        """
        requests = _requests(40)
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, END)
        images = [
            schedule_tasks(
                SATELLITE,
                requests,
                START,
                END,
                AGILITY,
                dwell=DWELL,
                opportunities=opportunities.assign(
                    start=opportunities["start"] - margin,
                    end=opportunities["end"] + margin,
                ),
                prefer="least_off_nadir",
            ).observations
            for margin in pd.to_timedelta([0, 1, 3600], unit="s")
        ]
        self.assertGreater(len(images[0]), 0)
        for found in images[1:]:
            self.assertGreater(found["platform_alt"].min(), 0)
            self.assertEqual(list(found["request"]), list(images[0]["request"]))
            shifts = (found["start"] - images[0]["start"]).dt.total_seconds()
            self.assertLess(shifts.abs().max(), 0.1)

    def test_least_between_samples(self):
        """
        Tests that an image is on the pass closest to nadir, if it is closest
        between the samples of its angles.
        """
        requests = _requests(1)
        starts = pd.to_datetime([START, START + timedelta(hours=2)], utc=True)
        for step, pitch, other in (
            (timedelta(seconds=10), [12.0, 4.0, -4.0, -12.0], 3.0),
            (timedelta(seconds=1), [1.2, 0.4, -0.4, -1.2], 0.3),
        ):
            # passes over the target and to its side, in either order
            for pitches, rolls in (
                ([pitch, [0.0] * 4], [[0.0] * 4, [other] * 4]),
                ([[0.0] * 4, pitch], [[other] * 4, [0.0] * 4]),
            ):
                opportunities = gpd.GeoDataFrame(
                    {
                        "request": [0, 0],
                        "target_hash": [0, 0],
                        "satellite": ["agile"] * 2,
                        "start": starts + timedelta(minutes=5),
                        "end": starts + timedelta(minutes=5) + 3 * step,
                        "roll": rolls,
                        "pitch": pitches,
                    },
                    geometry=[requests.geometry.iloc[0]] * 2,
                    crs="EPSG:4326",
                )
                plan = schedule_tasks(
                    SATELLITE,
                    requests,
                    START,
                    END,
                    AGILITY,
                    dwell=step / 10,
                    opportunities=opportunities,
                    pointing_step=step,
                    prefer="least_off_nadir",
                )
                self.assertAlmostEqual(
                    plan.observations["off_nadir"].iloc[0], 0, delta=1e-3
                )

    def test_orbit_boundaries(self):
        """
        Tests that the preferred times are not in full orbits, as images are
        counted in them, at the microseconds about the start of each orbit.
        """
        start = pd.Timestamp(START)
        pointing = SimpleNamespace(
            start=start,
            get_slew_angles=lambda _, __, seconds: np.zeros(len(seconds)),
            get_off_nadir=lambda seconds: np.zeros(len(seconds)),
        )
        near = np.arange(-2, 3)
        before = pd.Timedelta(seconds=9)
        for altitude in np.arange(400e3, 900e3, 50e3):
            period = CircularOrbit(altitude=altitude, epoch=START).get_orbit_period()
            seconds = period.total_seconds()
            for number in range(1, 40):
                origin = start + number * pd.Timedelta(period) - before
                limit = _timelines.OrbitLimit(seconds, 1, start)
                candidate = _timelines.Candidate(
                    timeline=[],
                    opportunity=None,
                    pointing=pointing,
                    agility=AGILITY,
                    dwell=DWELL,
                    start=start,
                    orbit_limit=limit,
                )
                gap = _timelines._Gap(0, None, None, origin, origin + before * 2)
                get_costs = candidate._get_costs(gap, origin, np.array([number - 1]))
                orbits = [
                    limit.get_orbit(origin + before + pd.Timedelta(microseconds=int(k)))
                    for k in near
                ]
                self.assertEqual(orbits, [number - 1] * 2 + [number] * 3)
                np.testing.assert_array_equal(
                    np.isfinite(get_costs(9_000_000 + near)), near >= 0
                )

    def test_unknown(self):
        """
        Tests that an unknown preference is rejected.
        """
        with self.assertRaisesRegex(ValueError, "prefer must be one of"):
            schedule_tasks(
                SATELLITE, _requests(2), START, END, AGILITY, dwell=DWELL, prefer="last"
            )


class TestSearch(unittest.TestCase):
    """
    Tests the search that improves schedules.
    """

    def _schedule(self, requests, **options):
        return schedule_tasks(
            SATELLITE,
            requests,
            START,
            START + timedelta(minutes=20),
            AGILITY,
            dwell=DWELL,
            order="profit",
            **options,
        )

    def _check_slews(self, plan):
        """
        Checks, from the angles at the start and end of each image, that each
        has time to slew from the one before (or from nadir).
        """
        images = plan.observations.sort_values("start")
        self.assertTrue(images["request"].is_unique)
        free, before = pd.Timestamp(START), np.array([0.0, 0.0, 1.0])
        for image in images.itertuples():
            times = pd.DatetimeIndex([image.start, image.end])
            roll, pitch, _ = _view(SATELLITE, image.geometry, times)
            r, p = np.radians(roll), np.radians(pitch)
            views = np.stack(
                [np.sin(p), -np.sin(r) * np.cos(p), np.cos(r) * np.cos(p)], axis=1
            )
            slew = np.degrees(np.arccos(np.clip(views[0] @ before, -1, 1)))
            self.assertGreaterEqual(
                (image.start - free).total_seconds() + 0.01, AGILITY.get_slew_time(slew)
            )
            free, before = image.end, views[1]

    def test_improves(self):
        """
        Tests that a search images more profit than the greedy schedule of
        crowded requests, with time for every slew.
        """
        for prefer, seed in itertools.product(("earliest", "least_off_nadir"), (1, 2)):
            requests = _crowd(12, seed)
            greedy = self._schedule(requests, prefer=prefer)
            found = self._schedule(requests, prefer=prefer, search_iterations=100)
            self.assertGreater(_profit(found, requests), _profit(greedy, requests))
            self._check_slews(greedy)
            self._check_slews(found)
            self.assertEqual(
                len(found.observations) + len(found.unscheduled), len(requests)
            )

    def test_optimum(self):
        """
        Tests that a search finds the most profit of any order in which to
        insert a few requests.
        """
        requests = _crowd(5, seed=4)
        end = START + timedelta(minutes=20)
        opportunities = collect_imaging_opportunities(SATELLITE, requests, START, end)
        most = max(
            _profit(
                schedule_tasks(
                    SATELLITE,
                    requests,
                    START,
                    end,
                    AGILITY,
                    dwell=DWELL,
                    order=order,
                    opportunities=opportunities,
                ),
                requests,
            )
            for order in itertools.permutations(requests.index)
        )
        found = self._schedule(requests, search_iterations=200)
        self.assertGreaterEqual(_profit(found, requests), most)

    def test_never_worse(self):
        """
        Tests that a search does not lower the profit, whatever its length,
        and with requests whose profits are missing, zero, or negative.
        """
        requests = _crowd(10, seed=5)
        requests["profit"] = [np.nan, 0, -1, 2, 3, 1, 0, 5, 2, 1]
        value = {"profit": 0.0}
        greedy = compute_tasking_metrics(self._schedule(requests), requests, START, END)
        for iterations in (1, 3, 10, 40):
            plan = self._schedule(requests, search_iterations=iterations)
            value = compute_tasking_metrics(plan, requests, START, END)
            self.assertGreaterEqual(value["profit"], greedy["profit"])

    def test_impossible_request(self):
        """
        Tests that a request of high profit that no satellite can image, as
        its opportunities are shorter than its dwell time, does not take the
        iterations of the search from the others.
        """
        requests = _crowd(12)
        # (another of the crowded places, for longer than any pass)
        impossible = requests.iloc[:1].set_axis([99]).assign(profit=1000.0)
        added = pd.concat([requests, impossible])
        added["dwell"] = [DWELL] * len(requests) + [timedelta(minutes=15)]
        for prefer in ("earliest", "least_off_nadir"):
            options = {"prefer": prefer, "search_iterations": 40}
            expected = self._schedule(requests, **options)
            found = self._schedule(added, **options)
            self.assertIn(99, found.unscheduled.index)
            pd.testing.assert_frame_equal(found.observations, expected.observations)

    def test_losses_do_not_add_up(self):
        """
        Tests that the search does not drift from the best schedule by many
        small losses: with steps that each lose a tenth of the mean profit of
        a request, it goes on only from those a few such profits below it.
        """
        window = SimpleNamespace(
            satellite="agile", start=pd.Timestamp(START), end=pd.Timestamp(END)
        )
        scheduler = SimpleNamespace(
            opportunities=SimpleNamespace(
                records={0: window}, by_request={"request": [0]}
            ),
            can_image=lambda _: True,
        )
        losses = []

        def lose(_, schedule):
            losses.append(schedule["loss"])
            return {"loss": schedule["loss"] + 0.1}

        with (
            mock.patch.object(_scheduler._Search, "step", lose),
            mock.patch.object(
                _scheduler, "_get_value", lambda schedule, _: (-schedule["loss"], 0, 0)
            ),
        ):
            best = _scheduler.improve_schedule(
                scheduler, {"loss": 0.0}, {"request": 1.0}, 1000
            )
        self.assertEqual(best, {"loss": 0.0})
        self.assertGreater(max(losses), 0)
        self.assertLess(max(losses), 10)

    def test_priority(self):
        """
        Tests that a search weighs requests by priority without profits.
        """
        requests = _crowd(10, seed=6)
        priorities = requests.rename(columns={"profit": "priority"})
        found = self._schedule(requests, search_iterations=30)
        same = schedule_tasks(
            SATELLITE,
            priorities,
            START,
            START + timedelta(minutes=20),
            AGILITY,
            dwell=DWELL,
            search_iterations=30,
        )
        self.assertEqual(
            list(found.observations["request"]), list(same.observations["request"])
        )

    def test_repeatable(self):
        """
        Tests that a search repeats with its seed.
        """
        requests = _crowd(12, seed=7)
        plans = [
            self._schedule(requests, search_iterations=30, seed=3) for _ in range(2)
        ]
        pd.testing.assert_frame_equal(plans[0].observations, plans[1].observations)

    def test_time_limit(self):
        """
        Tests that a search stops at its time limit: at once, if zero.
        """
        requests = _crowd(12)
        greedy = self._schedule(requests)
        stopped = self._schedule(requests, search_iterations=10**9, time_limit=0)
        pd.testing.assert_frame_equal(greedy.observations, stopped.observations)
        brief = self._schedule(requests, search_iterations=10**9, time_limit=0.5)
        self.assertGreaterEqual(_profit(brief, requests), _profit(greedy, requests))

    def test_invalid(self):
        """
        Tests that options that do not apply are rejected.
        """
        with self.assertRaisesRegex(ValueError, "must not be negative"):
            self._schedule(_crowd(2), search_iterations=-1)
        with self.assertRaisesRegex(ValueError, "time limit"):
            self._schedule(_crowd(2), time_limit=5)
        with self.assertRaisesRegex(ValueError, "time limit"):
            self._schedule(_crowd(2), search_iterations=5, time_limit=-1)


if __name__ == "__main__":
    unittest.main()
