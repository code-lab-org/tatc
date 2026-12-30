"""
Unit tests of plans that keep the committed images of earlier ones.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import unittest
from datetime import datetime, timedelta, timezone
from types import SimpleNamespace

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from tatc.analysis import (
    collect_imaging_opportunities,
    compute_energy_balance,
    compute_tasking_metrics,
    schedule_tasks,
    select_committed_images,
)
from tatc.analysis._pointing import NADIR_VIEW, _get_slew_angle, _Pointing
from tatc.analysis._tasking_committed import CommittedImages, check_resources
from tatc.analysis._tasking_energy import EnergyLimit
from tatc.export import from_dict, to_dict
from tatc.schemas import (
    Agility,
    CircularOrbit,
    Instrument,
    InstrumentResources,
    PowerLoads,
    PowerSupply,
    Satellite,
    SpacecraftResources,
)

START = datetime(2025, 3, 20, tzinfo=timezone.utc)
END = START + timedelta(days=1)
LATER = START + timedelta(hours=8)
AGILITY = Agility(max_rate=1, max_acceleration=0.5)
SUPPLY = PowerSupply(array_power=62, battery_capacity=60, depth_of_discharge=0.4)
LOADS = PowerLoads(idle=20, imaging=600, slewing=60, transmitting=30)
# pointing steps (seconds) and depths of discharge of plans that take all of the
# energy allowed
DEPTHS = ((10, 0.3154), (30, 0.3154))


def _satellite(name="a", storage=None, node=0):
    return Satellite(
        name=name,
        orbit=CircularOrbit(
            altitude=500e3,
            inclination=50,
            right_ascension_ascending_node=node,
            epoch=START,
        ),
        instruments=[
            Instrument(
                name="camera",
                field_of_regard=60,
                resources=InstrumentResources(data_rate=100e6),
            )
        ],
        resources=SpacecraftResources(storage=storage, downlink_rate=50e6),
    )


def _requests(count=60, seed=1, box=(-120, -80, 30, 48), **columns):
    rng = np.random.default_rng(seed)
    return gpd.GeoDataFrame(
        {
            "priority": rng.integers(1, 4, count),
            "profit": rng.uniform(1, 10, count),
            **columns,
        },
        geometry=shapely.points(
            rng.uniform(*box[:2], count), rng.uniform(*box[2:], count)
        ),
        crs="EPSG:4326",
    )


def _schedule(satellites, requests, **options):
    options = {"agility": AGILITY, "dwell": timedelta(seconds=10), **options}
    return schedule_tasks(satellites, requests, START, END, **options)


def _get_opportunities(requests, rolls):
    """Opportunities to image each request in the first 100 seconds, with the
    roll angles each second."""
    return gpd.GeoDataFrame(
        {
            "request": requests.index,
            "target_hash": [str(k) for k in requests.index],
            "satellite": "a",
            "start": pd.Timestamp(START),
            "end": pd.Timestamp(START) + timedelta(seconds=100),
            "roll": rolls,
            "pitch": [np.zeros(101) for _ in rolls],
        },
        geometry=requests.geometry.to_numpy(),
        crs="EPSG:4326",
    )


def _get_begins(images):
    """The start of the slew to each image."""
    return images["start"] - images["slew_time"]


class TestReplanning(unittest.TestCase):
    """
    Tests plans with committed images.
    """

    def assert_feasible(self, plan, satellites, agility=AGILITY):
        """Asserts that satellites have time to slew between images, by the
        views of their targets, computed apart from the schedule."""
        for satellite in satellites:
            images = plan.observations
            images = images[images["satellite"] == satellite.name]
            view, free = NADIR_VIEW, pd.Timestamp(START)
            for image in images.itertuples():
                pointing = _Pointing(
                    satellite,
                    satellite.instruments[0],
                    image.geometry,
                    image.start,
                    image.end,
                    timedelta(seconds=0.5),
                )
                angle = _get_slew_angle(agility, view, pointing.view(image.start))
                slew = float(agility.get_slew_time(angle))
                self.assertAlmostEqual(image.slew_angle, angle, delta=1e-3)
                self.assertAlmostEqual(
                    image.slew_time.total_seconds(), slew, delta=1e-3
                )
                self.assertGreaterEqual(
                    (image.start - free).total_seconds(), slew - 1e-3
                )
                view, free = pointing.view(image.end), image.end

    def assert_kept(self, plan, committed):
        """Asserts that a plan has the committed images as they were."""
        keys = ["satellite", "start"]
        found = plan.observations.merge(
            committed[keys], on=keys, how="inner", suffixes=("", "_")
        )
        self.assertEqual(len(found), len(committed))
        expected = committed.sort_values(["start", "satellite"])
        for column in committed.columns.intersection(found.columns):
            if column == "slew_time":
                gap = found[column].array - expected[column].array
                self.assertTrue((abs(gap) < timedelta(microseconds=1)).all())
            elif column in ("slew_angle", "roll", "pitch", "off_nadir"):
                np.testing.assert_allclose(found[column], expected[column], atol=1e-3)
            else:
                self.assertEqual(list(found[column]), list(expected[column]), column)

    def assert_same_slews(self, images, expected):
        """Asserts that slews to images take the same times, to rounding."""
        gaps = images["slew_time"].array - expected["slew_time"].array
        self.assertTrue((abs(gaps) < timedelta(microseconds=1)).all())

    def test_whole_plan(self):
        """
        A plan with all of the images of another is the same.
        """
        satellites = [_satellite("a"), _satellite("b", node=20)]
        requests = _requests()
        plan = _schedule(satellites, requests)
        self.assertGreater(len(plan.observations), 20)
        self.assertGreater(len(plan.unscheduled), 0)
        again = _schedule(satellites, requests, committed=plan, replan_time=END)
        self.assertEqual(
            list(again.observations.columns), list(plan.observations.columns)
        )
        self.assert_kept(again, plan.observations)
        self.assertEqual(len(again.observations), len(plan.observations))
        self.assertEqual(list(again.unscheduled.index), list(plan.unscheduled.index))
        self.assertEqual(again.attitudes, plan.attitudes)

    def test_released(self):
        """
        New images, and the slews to them, start after the time to replan and
        the committed images.
        """
        satellites = [_satellite("a"), _satellite("b", node=20)]
        requests = _requests()
        plan = _schedule(satellites, requests)
        # in the middle of a pass
        moment = plan.observations["start"].iloc[len(plan.observations) // 2]
        moment = (moment + timedelta(seconds=1)).floor("us").to_pydatetime()
        committed = select_committed_images(plan, moment)
        begins = _get_begins(plan.observations)
        self.assertEqual(len(committed), (begins < moment).sum())
        self.assertGreater(len(plan.observations), len(committed))
        # requests that another pass may image, of higher priority
        added = _requests(40, seed=2, priority=9)
        added.index = [f"new {k}" for k in range(len(added))]
        everything = pd.concat([requests, added])
        for options in ({}, {"prefer": "least_off_nadir"}, {"search_iterations": 40}):
            with self.subTest(options=options):
                again = _schedule(
                    satellites,
                    everything,
                    committed=committed,
                    replan_time=moment,
                    **options,
                )
                self.assert_kept(again, committed)
                self.assert_feasible(again, satellites)
                images = again.observations
                new = images[~images["request"].isin(committed["request"])]
                self.assertGreater(len(new), 10)
                self.assertTrue((_get_begins(new) >= moment).all())
                self.assertTrue(images["request"].is_unique)
                self.assertEqual(
                    set(again.unscheduled.index),
                    set(everything.index) - set(images["request"]),
                )

    def test_slew_after_release(self):
        """
        A satellite that waits after its last image does not slew to a new one
        until it is replanned.
        """
        requests = _requests(1)
        # nearest to nadir, at a roll of 10 degrees, after 60 seconds
        opportunities = _get_opportunities(
            requests, [10 + np.abs(np.arange(101) - 60) / 6]
        )
        moment = START + timedelta(seconds=45)
        for prefer in ("earliest", "least_off_nadir"):
            for wait in (None, moment):
                plan = _schedule(
                    _satellite(),
                    requests,
                    opportunities=opportunities,
                    replan_time=wait,
                    prefer=prefer,
                    agility=Agility(max_rate=0.4),
                )
                begins = _get_begins(plan.observations).iloc[0]
                with self.subTest(prefer=prefer, wait=wait):
                    if wait is None:
                        self.assertLess(begins, moment)
                    else:
                        self.assertGreaterEqual(begins, moment)

    def test_failed(self):
        """
        The requests of images that failed are imaged again, and no others.
        """
        satellites = [_satellite(), _satellite("b", node=60)]
        requests = _requests(80, box=(-180, 180, -45, 45))
        plan = _schedule(satellites, requests)
        committed = select_committed_images(plan, LATER)
        self.assertGreater(len(committed), 5)
        # those of requests in view again
        later = collect_imaging_opportunities(satellites, requests, LATER, END)
        failed = committed["request"][committed["request"].isin(later["request"])]
        failed = failed.iloc[:3].tolist()
        self.assertEqual(len(failed), 3)
        committed["failed"] = committed["request"].isin(failed)
        for iterations in (0, 60):
            with self.subTest(iterations=iterations):
                again = _schedule(
                    satellites,
                    requests,
                    committed=committed,
                    replan_time=LATER,
                    search_iterations=iterations,
                )
                self.assert_kept(again, committed)
                self.assert_feasible(again, satellites)
                images = again.observations
                self.assertEqual(images["failed"].dtype, bool)
                self.assertEqual(images["failed"].sum(), 3)
                succeeded = images[~images["failed"]]
                self.assertTrue(succeeded["request"].is_unique)
                retried = succeeded[succeeded["request"].isin(failed)]
                self.assertGreater(len(retried), 0)
                self.assertTrue((retried["start"] >= LATER).all())
                self.assertEqual(
                    set(again.unscheduled.index),
                    set(requests.index) - set(succeeded["request"]),
                )
                # an image that failed does not image its request
                metrics = compute_tasking_metrics(again, requests, START, END)
                expected = compute_tasking_metrics(
                    succeeded, requests, START, END, satellites=["a", "b"]
                )
                self.assertEqual(metrics["images"], len(images))
                for name in ("profit", "completion", "timeliness"):
                    self.assertAlmostEqual(metrics[name], expected[name])
                # and its record is kept
                read = from_dict(json.loads(json.dumps(to_dict(again))))
                self.assertEqual(
                    read.observations["failed"].tolist(), images["failed"].tolist()
                )
        # missing values are of images that did not fail
        committed["failed"] = pd.Series([None] * len(committed), dtype=object)
        again = _schedule(satellites, requests, committed=committed, replan_time=LATER)
        self.assertFalse(again.observations["failed"].any())

    def test_cancelled(self):
        """
        Images of requests that are no longer among them stay, if committed.
        """
        satellite = _satellite()
        requests = _requests()
        plan = _schedule(satellite, requests)
        committed = plan.observations.iloc[:3]
        left = requests.drop(index=committed["request"])
        again = _schedule(satellite, left, committed=committed)
        self.assert_kept(again, committed)
        self.assertFalse(set(committed["request"]) & set(again.unscheduled.index))
        self.assertEqual(
            len(again.unscheduled) + len(again.observations) - 3, len(left)
        )
        # without other requests
        only = _schedule(satellite, requests.iloc[:0], committed=committed)
        self.assertEqual(len(only.observations), 3)

    def test_fills_gaps(self):
        """
        Without a time to replan, images fit between committed ones, whose
        slews are then from them.
        """
        satellite = _satellite()
        requests = _requests()
        plan = _schedule(satellite, requests)
        committed = plan.observations.iloc[::4]
        again = _schedule(satellite, requests, committed=committed)
        self.assert_feasible(again, [satellite])
        keys = set(zip(again.observations["request"], again.observations["start"]))
        self.assertTrue(set(zip(committed["request"], committed["start"])) <= keys)
        self.assertGreater(len(again.observations), 2 * len(committed))
        between = again.observations["start"] < committed["start"].iloc[-1]
        self.assertGreater(between.sum(), len(committed))

    def test_uplinks(self):
        """
        A satellite carries out the earlier plan until it receives another.
        """
        satellites = [_satellite(name, node=k * 60) for k, name in enumerate("abc")]
        requests = _requests(120, box=(-180, 180, -45, 45))
        contact = pd.Timestamp(LATER + timedelta(hours=4))
        uplinks = pd.DataFrame(
            {
                "satellite": ["a", "b"],
                "start": [pd.Timestamp(START), contact],
                "end": [contact, contact + timedelta(minutes=5)],
            }
        )
        plan = _schedule(satellites, requests)
        delay = timedelta(minutes=30)
        options = {"uplinks": uplinks, "command_delay": delay}
        committed = select_committed_images(plan, LATER, **options)
        # (a is in contact throughout, and c never)
        released = {"a": LATER + delay, "b": contact, "c": END}
        images = plan.observations
        self.assertGreater(images["start"][images["satellite"] == "c"].max(), LATER)
        expected = _get_begins(images) < images["satellite"].map(released)
        self.assertEqual(sorted(committed["start"]), sorted(images["start"][expected]))
        again = _schedule(
            satellites, requests, committed=committed, replan_time=LATER, **options
        )
        self.assert_kept(again, committed)
        self.assert_feasible(again, satellites)
        new = again.observations
        new = new[~new["request"].isin(committed["request"])]
        self.assertEqual(set(new["satellite"]), {"a", "b"})
        self.assertTrue((_get_begins(new) >= new["satellite"].map(released)).all())

    def test_most_images_per_orbit(self):
        """
        Committed images count toward the most in each orbit.
        """
        satellite = _satellite()
        requests = _requests()
        plan = _schedule(satellite, requests, max_images_per_orbit=4)
        committed = plan.observations.iloc[:6]
        again = _schedule(
            satellite,
            requests,
            committed=committed,
            max_images_per_orbit=4,
            search_iterations=30,
        )
        period = satellite.orbit.get_orbit_period()
        orbits = (again.observations["start"] - pd.Timestamp(START)) // period
        self.assertEqual(orbits.value_counts().max(), 4)
        self.assert_kept(again, committed)

    def test_search_from_committed_view(self):
        """
        A request that a satellite can only image from the view of its last
        committed image, and not from nadir, is searched.
        """
        requests = _requests(2)
        options = {
            "agility": Agility(max_rate=0.1),
            "opportunities": _get_opportunities(requests, [np.full(101, 20.0)] * 2),
        }
        begin = pd.Timestamp(START) + timedelta(seconds=5)
        committed = gpd.GeoDataFrame(
            {
                "request": [0],
                "satellite": ["a"],
                "start": [begin],
                "end": [begin + timedelta(seconds=10)],
            },
            geometry=[requests.geometry.iloc[0]],
            crs="EPSG:4326",
        )
        for iterations in (0, 20):
            options["search_iterations"] = iterations
            plan = _schedule(_satellite(), requests, **options)
            self.assertEqual(len(plan.observations), 0)
            plan = _schedule(_satellite(), requests, committed=committed, **options)
            self.assertEqual(plan.observations["request"].tolist(), [0, 1])

    def test_search_swaps(self):
        """
        A search may take a failed image again in place of another, or another
        in place of it, which keeps the failed one.
        """
        requests = _requests(2)
        begin = pd.Timestamp(START) + timedelta(seconds=5)
        committed = gpd.GeoDataFrame(
            {
                "request": [0],
                "satellite": ["a"],
                "start": [begin],
                "end": [begin + timedelta(seconds=10)],
                "failed": [True],
            },
            geometry=[requests.geometry.iloc[0]],
            crs="EPSG:4326",
        )
        options = {
            # there is time for one, from the view of the committed image
            "agility": Agility(max_rate=0.1),
            "opportunities": _get_opportunities(requests, [np.full(101, 20.0)] * 2),
            "dwell": timedelta(seconds=60),
            "committed": committed,
        }
        for best in (0, 1):
            requests["profit"] = np.where(requests.index == best, 5.0, 1.0)
            requests["priority"] = np.where(requests.index == best, 1, 2)
            with self.subTest(best=best):
                plan = _schedule(_satellite(), requests, **options)
                self.assertEqual(plan.observations["request"].tolist(), [0, 1 - best])
                plan = _schedule(
                    _satellite(), requests, search_iterations=20, **options
                )
                self.assertEqual(plan.observations["request"].tolist(), [0, best])
                self.assertEqual(plan.observations["failed"].tolist(), [True, False])

    def test_energy_rounding(self):
        """
        A battery that is just enough allows what committed images take, to
        the rounding of their slews, and no less.
        """
        limit = EnergyLimit(100.0, *[np.zeros(1)] * 4, pd.Timestamp(START))
        committed = CommittedImages(timelines={"a": []})
        for taken, allowed in ((99.0, 100.0), (100.00001, 100.00001), (100.1, None)):
            scheduler = SimpleNamespace(
                storages={},
                batteries={"a": limit},
                get_charge=lambda timeline, name, taken=taken: SimpleNamespace(
                    discharged=np.array([0.0, taken])
                ),
            )
            with self.subTest(taken=taken):
                if allowed is None:
                    with self.assertRaisesRegex(ValueError, "does not power"):
                        check_resources(committed, scheduler)
                else:
                    check_resources(committed, scheduler)
                    self.assertEqual(scheduler.batteries["a"].allowed, allowed)

    def test_storage(self):
        """
        The data of committed images stay in the storage until sent.
        """
        satellite = _satellite(storage=5e9)
        requests = _requests(60, box=(-180, 180, -45, 45))
        contact = pd.Timestamp(START + timedelta(hours=16))
        downlinks = pd.DataFrame(
            {
                "satellite": ["a"],
                "start": [contact],
                "end": [contact + timedelta(minutes=5)],
            }
        )
        options = {"downlinks": downlinks}
        plan = _schedule(satellite, requests, **options)
        before = plan.observations["start"] < contact
        self.assertEqual(before.sum(), 5)
        committed = plan.observations.iloc[:3]
        for iterations in (0, 60):
            again = _schedule(
                satellite,
                requests,
                committed=committed,
                replan_time=START + timedelta(hours=4),
                search_iterations=iterations,
                **options,
            )
            self.assert_kept(again, committed)
            images = again.observations
            self.assertLessEqual((images["start"] < contact).sum(), 5)
            self.assertGreater(len(images), 5)
        # given volumes, or those of the instrument
        again = _schedule(
            satellite,
            requests,
            committed=committed.drop(columns=["volume", "slew_time"]),
            **options,
        )
        self.assertEqual(again.observations["volume"].tolist()[:3], [1e9] * 3)
        full = committed.assign(volume=[1e9, 1e9, 4e9])
        with self.assertRaisesRegex(ValueError, "do not fit the storage of sat.* 'a'"):
            _schedule(satellite, requests, committed=full, **options)
        # negative volumes would make room that is not there
        for wrong in (-1e10, np.inf):
            with self.assertRaisesRegex(ValueError, "finite and not negative"):
                _schedule(
                    satellite,
                    requests,
                    committed=committed.assign(volume=[1e9, wrong, np.nan]),
                    **options,
                )

    def test_storage_by_duration(self):
        """
        Without its volume, a committed image has the data of its instrument
        over its own duration, whatever the dwell time of its request (or if
        that is no longer among them), unless its request gives the volume.
        """
        satellite = _satellite(storage=5e9)
        requests = _requests(60, box=(-180, 180, -45, 45))
        contact = pd.Timestamp(START + timedelta(hours=16))
        options = {
            "downlinks": pd.DataFrame(
                {
                    "satellite": ["a"],
                    "start": [contact],
                    "end": [contact + timedelta(minutes=5)],
                }
            )
        }
        plan = _schedule(satellite, requests, dwell=timedelta(seconds=20), **options)
        committed = plan.observations.iloc[:2].drop(columns="volume")
        left = requests.drop(index=committed["request"])
        # (every other request has a volume)
        given = left.assign(volume=1e9)
        for name, among in (("all", requests), ("left", left), ("given", given)):
            with self.subTest(requests=name):
                again = _schedule(satellite, among, committed=committed, **options)
                images = again.observations
                kept = images["start"].isin(committed["start"])
                self.assertEqual(images["volume"][kept].tolist(), [2e9] * 2)
                before = images["start"] < contact
                self.assertEqual(images["volume"][before].sum(), 5e9)
        again = _schedule(
            satellite, requests.assign(volume=5e8), committed=committed, **options
        )
        images = again.observations
        kept = images["start"].isin(committed["start"])
        self.assertEqual(images["volume"][kept].tolist(), [5e8] * 2)
        # that of an instrument without a data rate is not known
        unknown = satellite.model_copy(
            update={
                "instruments": [
                    satellite.instruments[0].model_copy(update={"resources": None})
                ]
            }
        )
        with self.assertRaisesRegex(ValueError, "is not known"):
            _schedule(unknown, given, committed=committed, **options)

    def test_energy(self):
        """
        The battery powers committed images and those after them, also where it
        is just enough.
        """
        satellite = _satellite()
        requests = _requests(150, box=(-180, 180, -48, 48), dwell=30.0)
        options = {
            "supply": SUPPLY,
            "loads": LOADS,
            "agility": Agility(max_rate=2, max_acceleration=0.5),
        }
        plan = _schedule(satellite, requests, **options)
        unlimited = _schedule(satellite, requests, agility=options["agility"])
        self.assertLess(len(plan.observations), len(unlimited.observations))
        for hours in range(2, 22, 4):
            moment = START + timedelta(hours=hours)
            committed = select_committed_images(plan, moment)
            again = _schedule(
                satellite,
                requests,
                committed=committed,
                replan_time=moment,
                search_iterations=15,
                **options,
            )
            with self.subTest(hours=hours):
                self.assert_kept(again, committed)
                balance = compute_energy_balance(
                    satellite,
                    START,
                    END,
                    SUPPLY,
                    LOADS,
                    observations=again.observations,
                )
                self.assertTrue(balance.summary["sufficient"].all())
        with self.assertRaisesRegex(ValueError, "does not power its committed"):
            _schedule(satellite, requests, committed=unlimited, **options)

    def test_energy_by_pointing_step(self):
        """
        A battery that is just enough powers all of its plan, committed, also
        if pointings are sampled at a long step.
        """
        satellite = _satellite()
        requests = _requests(150, box=(-180, 180, -48, 48), dwell=30.0)
        for seconds, depth in DEPTHS:
            options = {
                "supply": SUPPLY.model_copy(update={"depth_of_discharge": depth}),
                "loads": LOADS,
                "agility": Agility(max_rate=2, max_acceleration=0.5),
                "pointing_step": timedelta(seconds=seconds),
            }
            with self.subTest(seconds=seconds, depth=depth):
                plan = _schedule(satellite, requests, **options)
                again = _schedule(
                    satellite, requests, committed=plan, replan_time=END, **options
                )
                self.assert_same_slews(again.observations, plan.observations)

    def test_slews_by_pointing_step(self):
        """
        Slews to committed images take the times given at any pointing step,
        but not if the image before them is no longer committed.
        """
        satellite = _satellite()
        requests = _requests()
        for seconds in (1, 3, 10, 30):
            for agility in (AGILITY, Agility(max_rate=1, slew_angle="axes")):
                options = {
                    "agility": agility,
                    "pointing_step": timedelta(seconds=seconds),
                }
                plan = _schedule(satellite, requests, **options)
                images = plan.observations
                self.assertGreater(len(images), 10)
                with self.subTest(seconds=seconds, slew_angle=agility.slew_angle):
                    again = _schedule(
                        satellite, requests, committed=plan, replan_time=END, **options
                    )
                    self.assert_same_slews(again.observations, images)
        few = images.iloc[::4]
        again = _schedule(satellite, requests, committed=few, replan_time=END)
        slews = again.observations["slew_time"].array - few["slew_time"].array
        self.assertGreater((abs(slews) > timedelta(seconds=1)).sum(), len(few) / 2)

    def test_given_angles(self):
        """
        Committed images of opportunities given with angles keep their views.
        """
        satellite = _satellite()
        requests = _requests(2)
        opportunities = _get_opportunities(
            requests, [np.linspace(0, 20, 101), np.full(101, 20.0)]
        )
        options = {"opportunities": opportunities, "agility": Agility(max_rate=1)}
        begin = pd.Timestamp(START) + timedelta(seconds=40)
        committed = gpd.GeoDataFrame(
            {
                "request": [0],
                "satellite": ["a"],
                "start": [begin],
                "end": [begin + timedelta(seconds=10)],
            },
            geometry=[requests.geometry.iloc[0]],
            crs="EPSG:4326",
        )
        plan = _schedule(satellite, requests, committed=committed, **options)
        images = plan.observations
        # from a roll of 10 degrees as it ends, to one of 20
        self.assertEqual(images["request"].tolist(), [0, 1])
        self.assertAlmostEqual(images["slew_angle"].iloc[1], 10, places=5)
        self.assertAlmostEqual(images["roll"].iloc[0], 9, places=5)
        # those over the image, if its opportunity is not among them, but not
        # those at its epoch, which are not those from which the next slews
        options["opportunities"] = opportunities.iloc[1:]
        for unknown in (committed, images.iloc[:1]):
            with self.assertRaisesRegex(ValueError, "sampled over the image"):
                _schedule(satellite, requests, committed=unknown, **options)

        def assign(**angles):
            return committed.assign(**{key: [angles[key]] for key in angles})

        roll = np.linspace(8, 10, 11)
        plan = _schedule(
            satellite, requests, committed=assign(roll=roll, pitch=0 * roll), **options
        )
        again = plan.observations
        self.assertEqual(again["start"].tolist(), images["start"].tolist())
        self.assertAlmostEqual(again["slew_angle"].iloc[1], 10, places=5)
        # one sample holds throughout
        plan = _schedule(
            satellite, requests, committed=assign(roll=[5.0], pitch=[0.0]), **options
        )
        self.assertAlmostEqual(plan.observations["slew_angle"].iloc[1], 15, places=5)
        # with its yaw, for slews by axes
        options["agility"] = Agility(max_rate=1, slew_angle="axes")
        turned = assign(roll=roll, pitch=0 * roll, yaw=0 * roll + 30)
        plan = _schedule(satellite, requests, committed=turned, **options)
        self.assertAlmostEqual(plan.observations["slew_angle"].iloc[1], 40, places=5)
        with self.assertRaisesRegex(ValueError, "must be finite"):
            _schedule(
                satellite,
                requests,
                committed=assign(roll=[np.nan], pitch=[0.0]),
                **options,
            )

    def test_rolling(self):
        """
        Plans may be replanned again and again, with new requests and clouds.
        """
        satellites = [_satellite("a"), _satellite("b", node=60)]
        rng = np.random.default_rng(0)
        requests = _requests(100, box=(-180, 180, -45, 45))
        requests["onset"] = [
            pd.Timestamp(START) + timedelta(hours=h) for h in rng.uniform(0, 20, 100)
        ]
        known = requests[requests["onset"] <= pd.Timestamp(START)]
        plan = _schedule(satellites, known)
        for hours in range(3, 24, 3):
            moment = START + timedelta(hours=hours)
            committed = select_committed_images(plan, moment)
            if "failed" not in committed.columns:
                committed["failed"] = False
            fresh = committed["start"] >= moment - timedelta(hours=3)
            committed.loc[fresh, "failed"] = rng.random(fresh.sum()) < 0.4
            plan = _schedule(
                satellites,
                requests[requests["onset"] <= moment],
                committed=committed,
                replan_time=moment,
            )
            self.assert_kept(plan, committed)
        self.assert_feasible(plan, satellites)
        images = plan.observations
        self.assertTrue(images[~images["failed"]]["request"].is_unique)
        self.assertGreater(images["failed"].sum(), 5)
        self.assertTrue(
            (images["start"] >= requests["onset"].loc[images["request"]].array).all()
        )

    def test_invalid(self):
        """
        Committed images that a plan cannot keep raise errors.
        """
        satellite = _satellite()
        requests = _requests(10)
        images = _schedule(satellite, requests).observations
        self.assertGreater(len(images), 1)
        shifted = images.assign(
            start=images["start"].iloc[0], end=images["end"].iloc[0]
        )
        for committed, message in (
            (images.drop(columns="end"), "lack the columns"),
            (images.assign(satellite="z"), "that are not given"),
            (images.assign(instrument="z"), "by instrument 'z'"),
            (images.assign(end=images["start"]), "must end after"),
            (images.assign(end=pd.NaT), "must end after"),
            (images.assign(start=pd.Timestamp(START) - timedelta(1)), "in the period"),
            (images.assign(end=pd.Timestamp(END) + timedelta(1)), "in the period"),
            (shifted, "'a' overlap"),
            (images.set_geometry(images.buffer(1)), "of points"),
        ):
            with self.subTest(message=message):
                with self.assertRaisesRegex(ValueError, message):
                    _schedule(satellite, requests, committed=committed)
        with self.assertRaisesRegex(TypeError, "TaskingPlan or a GeoDataFrame"):
            _schedule(satellite, requests, committed=pd.DataFrame(images))
        for moment, message in (
            (LATER.replace(tzinfo=None), "timezone-aware"),
            (END + timedelta(1), "in the period"),
            (START - timedelta(1), "in the period"),
        ):
            with self.assertRaisesRegex(ValueError, message):
                _schedule(satellite, requests, replan_time=moment)
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            select_committed_images(images, LATER.replace(tzinfo=None))
        with self.assertRaisesRegex(ValueError, "lack the columns"):
            select_committed_images(images.drop(columns="start"), LATER)

    def test_slew_times_in_seconds(self):
        """
        Times of slews that are numbers, whose unit is not known, raise errors
        rather than count as none.
        """
        satellite, requests = _satellite(), _requests()
        images = _schedule(satellite, requests).observations
        numbers = images.assign(slew_time=images["slew_time"].dt.total_seconds())
        for wrong in (numbers, numbers.astype({"slew_time": object})):
            with self.assertRaisesRegex(ValueError, "slew_time must be spans of time"):
                select_committed_images(wrong, LATER)
            with self.assertRaisesRegex(ValueError, "slew_time must be spans of time"):
                _schedule(satellite, requests, committed=wrong)
        # halfway through a slew, without the time of another
        begin = _get_begins(images).iloc[5]
        moment = begin + (images["start"].iloc[5] - begin) / 2
        partial = images.assign(slew_time=images["slew_time"].where(images.index != 2))
        for spans in (images, partial, partial.astype({"slew_time": object})):
            self.assertEqual(len(select_committed_images(spans, moment)), 6)
        none = images.assign(slew_time=None)
        self.assertEqual(len(select_committed_images(none, moment)), 5)

    def test_select_from_images(self):
        """
        Images without slews are committed once they start, and an empty plan
        has none.
        """
        images = _schedule(_satellite(), _requests()).observations
        moment = images["start"].iloc[2].to_pydatetime()
        bare = images.drop(columns="slew_time")
        self.assertEqual(len(select_committed_images(bare, moment)), 2)
        self.assertEqual(len(select_committed_images(images, moment)), 3)
        self.assertEqual(len(select_committed_images(images.iloc[:0], moment)), 0)
        empty = _schedule(
            _satellite(), _requests(), committed=images.iloc[:0], replan_time=START
        )
        self.assertEqual(len(empty.observations), len(images))


if __name__ == "__main__":
    unittest.main()
