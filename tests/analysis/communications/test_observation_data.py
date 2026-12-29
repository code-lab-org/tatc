import unittest
import warnings
from datetime import datetime, timedelta, timezone
from zoneinfo import ZoneInfo

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from tatc.analysis import (
    analyze_data_flow,
    collect_downlinks,
    compute_data_flow,
    compute_observation_volumes,
    evaluate_architecture,
    schedule_tasks,
)
from tatc.schemas import (
    Agility,
    Architecture,
    CircularOrbit,
    DataFlow,
    DataGeneration,
    GroundStation,
    Instrument,
    InstrumentResources,
    Satellite,
    SpacecraftCommunications,
    SpacecraftResources,
    Transmitter,
)

START = datetime(2025, 1, 1, tzinfo=timezone.utc)
STEP = timedelta(seconds=10)
STATION = GroundStation(name="g", latitude=0, longitude=0)


def _satellite(rate=None, storage=None, rates=(2e6, 5e6), downlink=10e6):
    return Satellite(
        name="a",
        orbit=CircularOrbit(altitude=500e3, inclination=50, epoch=START),
        instruments=[
            Instrument(
                name=f"i{index}",
                resources=InstrumentResources(data_rate=value),
            )
            for index, value in enumerate(rates)
        ],
        resources=SpacecraftResources(storage=storage),
        communications=SpacecraftCommunications(
            transmitters=[Transmitter(band="X", max_data_rate=downlink)],
            generation=DataGeneration(rate=rate),
        ),
    )


def _observations(rows, **columns):
    """Builds observations of the starts and ends (seconds) of each."""
    starts, ends = np.array(rows, dtype=float).reshape(-1, 2).T
    return pd.DataFrame(
        {
            "satellite": "a",
            "start": pd.Timestamp(START) + pd.to_timedelta(starts, unit="s"),
            "end": pd.Timestamp(START) + pd.to_timedelta(ends, unit="s"),
            **columns,
        }
    )


def _analyze(observations, contacts, satellite, cells=100, station=STATION, **model):
    """Analyzes contacts, each of a first and last cell (of 10 s)."""
    samples = pd.DataFrame(
        [
            {
                "contact": index,
                "satellite": "a",
                "ground_station": "g",
                "relay": None,
                "relay_satellite": None,
                "cell": cell,
                "time": START + STEP * (cell + 0.5),
                "fraction": 1.0,
                "distance": 1e6,
                "elevation": 45.0,
            }
            for index, (first, last) in enumerate(contacts)
            for cell in range(first, last + 1)
        ]
    )
    result = analyze_data_flow(
        pd.DataFrame(),
        [satellite],
        [station],
        start=START,
        end=START + STEP * cells,
        model=DataFlow(step=STEP, generation="observations", **model),
        samples=samples,
        observations=observations,
    )
    found = result.find(observations)
    seconds = (found["downlinked"] - pd.Timestamp(START)).dt.total_seconds()
    return result, seconds.to_numpy(), found["lost"].to_numpy()


class TestObservationVolumes(unittest.TestCase):
    def test_sources(self):
        """
        Tests that a volume is that given, or else follows from the rate of
        the spacecraft, the instrument, or all of the instruments.
        """
        observations = _observations(
            [(0, 10)] * 3, instrument=["i0", "i1", None], volume=[np.nan, np.nan, 3e6]
        )
        np.testing.assert_allclose(
            compute_observation_volumes(observations, [_satellite()]), [2e7, 5e7, 3e6]
        )
        np.testing.assert_allclose(
            compute_observation_volumes(observations, [_satellite(rate=1e6)]),
            [1e7, 1e7, 3e6],
        )
        np.testing.assert_allclose(
            compute_observation_volumes(
                observations.drop(columns=["instrument", "volume"]), [_satellite()]
            ),
            [7e7] * 3,
        )

    def test_not_known(self):
        """
        Tests that a volume without a rate is missing, and that volumes that
        are not possible are errors.
        """
        satellite = _satellite(rates=(None,))
        volumes = compute_observation_volumes(_observations([(0, 10)]), [satellite])
        self.assertTrue(np.isnan(volumes[0]))
        for volume in (-1.0, np.inf):
            with self.assertRaisesRegex(ValueError, "volumes of observations"):
                compute_observation_volumes(
                    _observations([(0, 10)], volume=volume), [satellite]
                )

    def test_instrument_without_rate(self):
        """
        Tests that the volume of an instrument without a rate is missing,
        rather than that of the other instruments, unless the spacecraft has
        a rate, and that the data flow of its satellite is not modeled.
        """
        observations = _observations([(0, 10)] * 2, instrument=["i0", "i1"])
        satellite = _satellite(rates=(2e6, None))
        np.testing.assert_allclose(
            compute_observation_volumes(observations, [satellite]), [2e7, np.nan]
        )
        np.testing.assert_allclose(
            compute_observation_volumes(
                observations, [_satellite(rate=1e6, rates=(2e6, None))]
            ),
            [1e7, 1e7],
        )
        with self.assertRaisesRegex(ValueError, "volumes or a data rate"):
            _analyze(observations, [(50, 59)], satellite, strict=True)
        # (a volume given for its observation is enough)
        result, *_ = _analyze(
            observations.assign(volume=[np.nan, 3e6]), [(50, 59)], satellite
        )
        self.assertAlmostEqual(result.summary["generated"].iloc[0], 2.3e7, places=3)

    def test_instruments_of_the_same_name(self):
        """
        Tests that observations by one of several instruments of the same name
        are an error, unless they need the rate of none.
        """
        satellite = _satellite()
        satellite = satellite.model_copy(
            update={
                "instruments": [
                    instrument.model_copy(update={"name": "Default"})
                    for instrument in satellite.instruments
                ]
            }
        )
        observations = _observations([(0, 10)], instrument="Default")
        message = "more than one instrument named 'Default'"
        with self.assertRaisesRegex(ValueError, message):
            compute_observation_volumes(observations, [satellite])
        with self.assertRaisesRegex(ValueError, message):
            _analyze(observations, [(50, 59)], satellite)
        for frame, volume in (
            (observations.assign(volume=1e6), 1e6),
            (observations.assign(instrument=None), 7e7),
        ):
            result, *_ = _analyze(frame, [(50, 59)], satellite)
            self.assertAlmostEqual(
                result.summary["generated"].iloc[0], volume, places=3
            )

    def test_no_period(self):
        """
        Tests that the volume of an observation with a time alone, over which
        a rate gives none, is missing, and that the data flow of its satellite
        is not modeled, rather than of no data.
        """
        satellite = _satellite()
        observations = _observations([(5, 5)], instrument="i0")
        for columns in ({"start": "epoch"}, {"end": "time"}):
            frame = observations.rename(columns=columns)
            with self.subTest(columns=list(frame.columns)):
                self.assertTrue(
                    np.isnan(compute_observation_volumes(frame, [satellite])).all()
                )
                with self.assertRaisesRegex(ValueError, "with a start and end"):
                    _analyze_no_contacts(satellite, frame, strict=True)
                flow = _analyze_no_contacts(satellite, frame.assign(volume=1e6))
                self.assertAlmostEqual(flow.summary["generated"].iloc[0], 1e6)

    def test_time_columns(self):
        """
        Tests that observations without an end are at their time, in any of
        the columns that give it.
        """
        satellite = _satellite()
        for column in ("epoch", "time", "closest_time"):
            with self.subTest(column=column):
                observations = gpd.GeoDataFrame(
                    {
                        "satellite": ["a"],
                        column: [pd.Timestamp(START) + pd.Timedelta(seconds=5)],
                        "volume": [1e6],
                    },
                    geometry=shapely.points([0], [0]),
                    crs="EPSG:4326",
                )
                latencies, flow = compute_data_flow(
                    observations,
                    collect_downlinks([STATION], satellite, START, START + STEP),
                    [satellite],
                    [STATION],
                    start=START,
                    end=START + STEP,
                    model=DataFlow(generation="observations"),
                )
                self.assertAlmostEqual(flow.summary["generated"].iloc[0], 1e6)
                self.assertEqual(latencies["volume"].tolist(), [1e6])


class TestObservationFlow(unittest.TestCase):
    def test_delivery_within_step(self):
        """
        Tests the delivery of images that are shorter than a step: each is
        delivered once its own volume is, first in, first out.
        """
        # 50 Mbit and 150 Mbit in the same cell, sent at 10 Mbit/s from 500 s
        observations = _observations([(1, 3), (6, 8)], volume=[5e7, 1.5e8])
        result, seconds, lost = _analyze(observations, [(50, 59)], _satellite())
        np.testing.assert_allclose(seconds, [505, 520])
        self.assertFalse(lost.any())
        summary = result.summary.iloc[0]
        for column in ("generated", "delivered", "peak_backlog"):
            self.assertAlmostEqual(summary[column], 2e8, places=3)

    def test_volume_follows_plan(self):
        """
        Tests that satellites generate the data of the images they take, even
        with no continuous generation, rather than the same for any plan.
        """
        for count in (0, 2, 9):
            observations = _observations(
                [(i * 40, i * 40 + 5) for i in range(count)], volume=1e7
            )
            result, seconds, _ = _analyze(
                observations, [(50, 59)], _satellite(rate=0.0)
            )
            self.assertAlmostEqual(result.summary["generated"].iloc[0], count * 1e7)
            self.assertEqual(np.isfinite(seconds).sum(), count)

    def test_overlapping_observations(self):
        """
        Tests that observations at once by an instrument generate its data
        once, and that those of other instruments add theirs.
        """
        observations = _observations(
            [(0, 20), (10, 30), (15, 25)], instrument=["i0", "i0", "i1"]
        )
        result, *_ = _analyze(observations, [(50, 59)], _satellite())
        self.assertAlmostEqual(
            result.summary["generated"].iloc[0], 30 * 2e6 + 10 * 5e6, places=3
        )

    def test_overlapping_unnamed_instrument(self):
        """
        Tests that observations that name no instrument, at once with others
        that do, do not generate the data of an instrument again.
        """
        # the only instrument observes for 25 s
        observations = _observations([(0, 10), (5, 25)], instrument=["i0", None])
        result, *_ = _analyze(observations, [(50, 59)], _satellite(rates=(1e6,)))
        self.assertAlmostEqual(result.summary["generated"].iloc[0], 2.5e7, places=3)
        # all instruments observe from 10 to 20 s and 30 to 40 s, and one of
        # them for 20 s more (5 to 10, 20 to 30, and 40 to 45 s)
        observations = _observations(
            [(5, 45), (10, 20), (30, 40), (12, 18)],
            instrument=["i0", None, None, "i1"],
        )
        result, *_ = _analyze(observations, [(50, 59)], _satellite())
        self.assertAlmostEqual(
            result.summary["generated"].iloc[0], 20 * 7e6 + 20 * 2e6, places=3
        )

    def test_lost(self):
        """
        Tests that an image is lost if the storage fills before all of its
        data is stored, though part of it is stored.
        """
        observations = _observations([(1, 3), (20, 22), (40, 42)], volume=6e7)
        result, seconds, lost = _analyze(
            observations, [(50, 59)], _satellite(storage=1e8)
        )
        self.assertEqual(lost.tolist(), [False, True, True])
        self.assertAlmostEqual(seconds[0], 506)
        self.assertTrue(np.isnan(seconds[1:]).all())
        self.assertAlmostEqual(result.summary["lost"].iloc[0], 8e7)

    def test_lost_within_step(self):
        """
        Tests that of images in the step in which the storage fills, only
        those stored by then are kept, and that later ones are kept again.
        """
        observations = _observations(
            [(1, 2), (4, 5), (900, 905)], volume=[6e7, 6e7, 1e8]
        )
        _, seconds, lost = _analyze(
            observations, [(50, 59), (95, 99)], _satellite(storage=1e8)
        )
        self.assertEqual(lost.tolist(), [False, True, False])
        self.assertAlmostEqual(seconds[2], 960)

    def test_contacts_that_empty_the_storage(self):
        """
        Tests that an image whose data a contact delivers last is delivered
        by it, not (by rounding) by the next contact.
        """
        rng = np.random.default_rng(0)
        for _ in range(20):
            starts = np.sort(rng.uniform(0, 5000, 30))
            observations = _observations(
                np.c_[starts, starts + rng.uniform(1, 15, 30)],
                volume=rng.uniform(1e6, 3e7, 30),
            )
            firsts = range(50, 600, 100)
            result, seconds, _ = _analyze(
                observations, [(c, c + 9) for c in firsts], _satellite(), cells=600
            )
            backlog = result.storage["backlog"].to_numpy()
            for end, time in zip(
                (observations["end"] - pd.Timestamp(START)).dt.total_seconds(), seconds
            ):
                emptied = [
                    (c + 10) * 10
                    for c in firsts
                    if (c + 10) * 10 >= end and backlog[c + 9] < 1
                ]
                self.assertLessEqual(time, emptied[0] + 1e-6)

    def test_contacts_that_empty_an_initial_backlog(self):
        """
        Tests that an image whose data a contact delivers last is delivered
        by it, though much more data was stored before it.
        """
        rng = np.random.default_rng(0)
        for _ in range(50):
            starts = np.sort(rng.uniform(0, 900, 10))
            _, seconds, _ = _analyze(
                _observations(
                    np.c_[starts, starts + rng.uniform(1, 15, 10)],
                    volume=rng.uniform(1e4, 1e5, 10),
                ),
                [(100, 109), (300, 309)],
                _satellite(downlink=1e9),
                cells=400,
                initial_backlog=rng.uniform(5e10, 9e10),
            )
            self.assertLessEqual(seconds.max(), 1100)

    def test_no_links_without_data(self):
        """
        Tests that a satellite takes no link between images, when it has no
        data to send: the rounding of the rates of images at once is not data.
        """
        rows = [(i * 0.7, 10 + i * 1.3) for i in range(8)] + [(900, 901)]
        observations = _observations(rows, volume=[*(np.arange(1, 9) * 1e9), 1e9])
        result, seconds, _ = _analyze(observations, [(0, 99)], _satellite(downlink=1e9))
        self.assertTrue(np.isfinite(seconds).all())
        schedule = result.schedule
        self.assertEqual(len(schedule), 2)
        self.assertGreater(schedule["volume"].min(), 1e8)
        busy = (schedule["end"] - schedule["start"]).dt.total_seconds().sum()
        self.assertLessEqual(busy, 37 + 4 * 10)
        # nor between images of which one has no data
        observations = _observations([*rows[:8], (0, 900)], volume=[*[0.1] * 8, 0])
        profile = _analyze(observations, [(0, 99)], _satellite())[0].storage
        self.assertEqual(len(profile["generated"].iloc[2:].unique()), 1)

    def test_recorded(self):
        """
        Tests that without streaming, an image taken during a contact is
        played back at its end, whatever the rate at which it is taken, if the
        rest of the contact can carry it.
        """
        for volume in (9e7, 1e8, 8e8):
            with self.subTest(volume=volume):
                _, seconds, _ = _analyze(
                    _observations([(520, 530)], volume=volume),
                    [(50, 99)],
                    _satellite(),
                    streaming=False,
                )
                self.assertAlmostEqual(seconds[0], 1000, places=5)
        # the images to come in the contact count: 3 Gbit, then 1.5 of 1.7
        _, seconds, _ = _analyze(
            _observations([(520, 530), (700, 710)], volume=[3e9, 1.5e9]),
            [(50, 99)],
            _satellite(),
            streaming=False,
        )
        self.assertAlmostEqual(seconds[0], 850, delta=30)
        self.assertAlmostEqual(seconds[1], 1000, places=5)

    def test_missing_time(self):
        """
        Tests that an observation without an end or a time is not delivered,
        and that the others of its satellite are.
        """
        for columns in ({}, {"volume": 2e7}):
            with self.subTest(**columns):
                observations = _observations(
                    [(0, 10), (20, 30)], instrument="i0", **columns
                )
                observations.loc[1, "end"] = pd.NaT
                result, seconds, lost = _analyze(observations, [(50, 59)], _satellite())
                np.testing.assert_allclose(seconds, [510, np.nan])
                self.assertFalse(lost.any())
                summary = result.summary.iloc[0]
                self.assertAlmostEqual(summary["generated"], 2e7, places=3)
                self.assertAlmostEqual(summary["delivered"], 2e7, places=3)

    def test_concatenated(self):
        """
        Tests that observations with a time or an end alone have the same data
        flow with others that have a start and end as without them.
        """
        satellite = _satellite()
        other = _observations([(0, 10), (40, 50)]).assign(satellite="b", volume=1e6)
        for columns in ({"end": "epoch"}, {"end": "time"}, {}):
            # (the index repeats, as of frames that are concatenated)
            alone = _observations([(5, 5), (30, 30)], volume=1e8, instrument="i0")
            alone = alone.drop(columns="start").rename(columns=columns)
            frame = pd.concat([other, alone])
            with self.subTest(columns=list(alone.columns)):
                result, seconds, _ = _analyze(frame, [(50, 59)], satellite)
                self.assertAlmostEqual(
                    result.summary["generated"].iloc[0], 2e8, places=3
                )
                np.testing.assert_allclose(seconds, [np.nan, np.nan, 510, 520])
                # and without a volume, they are not known
                frame.loc[(frame["satellite"] == "a").to_numpy(), "volume"] = np.nan
                volumes = compute_observation_volumes(frame, [satellite])
                np.testing.assert_allclose(volumes, [1e6, 1e6, np.nan, np.nan])
                with self.assertRaisesRegex(ValueError, "with a start and end"):
                    _analyze(frame, [(50, 59)], satellite, strict=True)

    def test_concatenated_by_timing(self):
        """
        Tests that the observations of a satellite whose data flow is not
        modeled are downlinked by timing at their time, with others or not.
        """
        satellite, end = _satellite(), START + timedelta(days=1)
        contacts = collect_downlinks([STATION], satellite, START, end)

        def get_frame(**columns):
            return gpd.GeoDataFrame(
                {"volume": [np.nan], **{key: [columns[key]] for key in columns}},
                geometry=shapely.points([0], [0]),
                crs="EPSG:4326",
            )

        time = pd.Timestamp(START)
        alone = get_frame(satellite="a", epoch=time)
        other = get_frame(satellite="b", epoch=time, start=time, end=time)
        downlinked = []
        for frame in (alone, pd.concat([other, alone])):
            with self.assertWarnsRegex(UserWarning, "cannot be modeled"):
                latencies, _ = compute_data_flow(
                    frame,
                    contacts,
                    [satellite],
                    [STATION],
                    start=START,
                    end=end,
                    model=DataFlow(generation="observations"),
                )
            row = latencies[latencies["satellite"] == "a"].iloc[0]
            downlinked.append(row["downlinked"])
        self.assertFalse(pd.isna(downlinked[0]))
        self.assertEqual(downlinked[0], downlinked[1])

    def test_missing_names(self):
        """
        Tests that observations that name no satellite or instrument, in
        columns of any type, do not change the data flow of others.
        """
        satellite = _satellite()
        observations = _observations(
            [(0, 10), (20, 30), (40, 50)], instrument=["i0", "i0", None]
        )
        observations["satellite"] = ["a", None, "a"]
        end = START + timedelta(days=1)
        contacts = collect_downlinks([STATION], satellite, START, end)
        for dtype in (object, "string"):
            frame = observations.astype({"satellite": dtype, "instrument": dtype})
            with self.subTest(dtype=dtype):
                np.testing.assert_allclose(
                    compute_observation_volumes(frame, [satellite]),
                    [2e7, np.nan, 7e7],
                )
                _, seconds, _ = _analyze(frame, [(50, 59)], satellite)
                # (sent in the same step: 20 and 70 Mbit)
                np.testing.assert_allclose(seconds, [500 + 20 / 9, np.nan, 510])
                frame = gpd.GeoDataFrame(
                    frame.assign(epoch=frame["start"]),
                    geometry=shapely.points([0] * 3, [0] * 3),
                    crs="EPSG:4326",
                )
                for generation in ("observations", "spacecraft"):
                    latencies, _ = compute_data_flow(
                        frame,
                        contacts,
                        [satellite],
                        [STATION],
                        start=START,
                        end=end,
                        model=DataFlow(generation=generation),
                    )
                    self.assertEqual(
                        latencies["downlinked"].notna().tolist(), [True, False, True]
                    )

    def test_no_duration(self):
        """
        Tests that observations of no duration without a volume generate no
        data, with a warning, and that the others of the satellite do.
        """
        satellite = _satellite()
        observations = _observations([(100, 100), (200, 210)], instrument="i0")
        np.testing.assert_allclose(
            compute_observation_volumes(observations, [satellite]), [np.nan, 2e7]
        )
        with self.assertWarnsRegex(UserWarning, r"\['a'\] .* no duration"):
            result, seconds, _ = _analyze(
                observations, [(50, 59)], satellite, strict=True
            )
        np.testing.assert_allclose(seconds, [np.nan, 510])
        self.assertAlmostEqual(result.summary["generated"].iloc[0], 2e7, places=3)
        with self.assertWarnsRegex(UserWarning, "no duration"):
            result, *_ = _analyze(observations.iloc[:1], [(50, 59)], satellite)
        self.assertEqual(result.summary["generated"].iloc[0], 0)
        # no warning with a volume, or if the satellite generates none
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            _analyze(observations.assign(volume=1e6), [(50, 59)], satellite)
            _analyze(observations, [(50, 59)], _satellite(rate=0.0))

    def test_held_between_images(self):
        """
        Tests that without streaming, a link is held between images while more
        are to come in its contact, and is released after the last.
        """
        station = STATION.model_copy(update={"min_access_time": timedelta(seconds=300)})
        observations = _observations([(100, 110), (800, 810)], volume=1e8)
        result, seconds, _ = _analyze(
            observations, [(50, 99)], _satellite(), station=station, streaming=False
        )
        np.testing.assert_allclose(seconds, [510, 1000])
        self.assertEqual(len(result.schedule), 1)
        self.assertEqual(result.schedule["transmit_time"][0], pd.Timedelta(seconds=20))
        # but not for one after the contact
        result, *_ = _analyze(
            observations, [(50, 79)], _satellite(), station=station, streaming=False
        )
        self.assertEqual(result.schedule["end"].tolist(), [START + STEP * 51])

    def test_transmit_time(self):
        """
        Tests that a link transmits only for the time its volume takes, rather
        than for whole cells.
        """
        observations = _observations([(1, 3), (700, 705)], volume=[3e7, 1.25e8])
        result, *_ = _analyze(observations, [(50, 59), (80, 89)], _satellite())
        schedule = result.schedule
        np.testing.assert_allclose(
            schedule["transmit_time"].dt.total_seconds(), [3, 12.5]
        )
        self.assertEqual(
            (schedule["end"] - schedule["start"]).tolist(), [STEP, 2 * STEP]
        )
        empty = _analyze(observations.iloc[:0], [(50, 59)], _satellite())[0].schedule
        self.assertEqual(empty["transmit_time"].dtype, schedule["transmit_time"].dtype)

    def test_instant(self):
        """
        Tests that an observation of an instant has the volume given.
        """
        result, seconds, _ = _analyze(
            _observations([(10, 10)], volume=1e8), [(50, 59)], _satellite()
        )
        self.assertAlmostEqual(result.summary["generated"].iloc[0], 1e8, places=3)
        self.assertAlmostEqual(seconds[0], 510)

    def test_instant_at_start(self):
        """
        Tests that an observation of an instant at the start of the analysis
        has the volume given, and that one before it has none.
        """
        result, seconds, lost = _analyze(
            _observations([(0, 0), (0, 5), (-5, -5)], volume=[1e8, 1e8, 1e8]),
            [(50, 59)],
            _satellite(),
        )
        self.assertAlmostEqual(result.summary["generated"].iloc[0], 2e8, places=3)
        np.testing.assert_allclose(seconds, [510, 520, np.nan])
        self.assertFalse(lost.any())

    def test_clock_change(self):
        """
        Tests that the data flow lasts the time between its start and end in a
        time zone whose clocks change between them.
        """
        zone = ZoneInfo("America/New_York")
        for month, day, hours in ((3, 8, 23), (11, 1, 25)):
            with self.subTest(month=month):
                start = datetime(2025, month, day, 12, tzinfo=zone)
                end = datetime(2025, month, day + 1, 12, tzinfo=zone)
                flow = analyze_data_flow(
                    pd.DataFrame(),
                    [_satellite()],
                    [STATION],
                    start=start,
                    end=end,
                    model=DataFlow(step=timedelta(minutes=30)),
                )
                self.assertEqual(len(flow.storage), hours * 2)
                self.assertEqual(flow.storage["time"].iloc[-1], pd.Timestamp(end))

    def test_architecture(self):
        """
        Tests that the evaluation of an architecture passes its observations
        to its data flow.
        """
        satellite = _satellite(rates=(2e6,))
        end = START + timedelta(days=1)
        points = gpd.GeoSeries(shapely.points([0, 1, 40], [0, 1, 20]), crs="EPSG:4326")
        model = DataFlow(generation="observations")
        evaluation = evaluate_architecture(
            Architecture(satellites=[satellite], ground_stations=[STATION]),
            points,
            START,
            end,
            data_flow=model,
        )
        observations = evaluation.observations
        self.assertGreater(len(observations), 0)
        _, flow = compute_data_flow(
            observations,
            collect_downlinks([STATION], satellite, START, end),
            [satellite],
            [STATION],
            start=START,
            end=end,
            model=model,
        )
        pd.testing.assert_frame_equal(evaluation.flow.summary, flow.summary)

    def test_not_modeled(self):
        """
        Tests the error (if strict) or warning for observations without
        volumes, and the error without observations.
        """
        satellite = _satellite(rates=(None,))
        observations = _observations([(0, 10)])
        with self.assertWarnsRegex(UserWarning, "volumes or a data rate"):
            _analyze_no_contacts(satellite, observations)
        with self.assertRaisesRegex(ValueError, "volumes or a data rate"):
            _analyze_no_contacts(satellite, observations, strict=True)
        with self.assertRaisesRegex(ValueError, "give the observations"):
            _analyze_no_contacts(satellite, None)


def _analyze_no_contacts(satellite, observations, **model):
    return analyze_data_flow(
        collect_downlinks([STATION], satellite, START, START + STEP),
        [satellite],
        [STATION],
        start=START,
        end=START + STEP,
        model=DataFlow(generation="observations", **model),
        observations=observations,
    )


class TestTaskingPlanFlow(unittest.TestCase):
    def test_plan(self):
        """
        Tests that the images of a tasking plan, each with a volume, are
        stored, downlinked, and reported.
        """
        satellite = Satellite(
            name="a",
            orbit=CircularOrbit(altitude=500e3, inclination=50, epoch=START),
            instruments=[Instrument(name="camera", field_of_regard=60)],
            communications=SpacecraftCommunications(
                transmitters=[Transmitter(band="X", max_data_rate=100e6)]
            ),
        )
        rng = np.random.default_rng(1)
        requests = gpd.GeoDataFrame(
            geometry=shapely.points(rng.uniform(-60, 60, 40), rng.uniform(-40, 40, 40)),
            crs="EPSG:4326",
        )
        end = START + timedelta(days=1)
        plan = schedule_tasks(
            satellite,
            requests,
            START,
            end,
            Agility(max_rate=2, max_acceleration=0.5),
            dwell=timedelta(seconds=10),
        )
        observations = plan.observations.assign(volume=1e9)
        self.assertGreater(len(observations), 5)
        station = GroundStation(name="g", latitude=40, longitude=-75)
        contacts = collect_downlinks([station], satellite, START, end)
        latencies, flow = compute_data_flow(
            observations,
            contacts,
            [satellite],
            [station],
            start=START,
            end=end,
            model=DataFlow(generation="observations"),
        )
        self.assertAlmostEqual(
            flow.summary["generated"].iloc[0] / len(observations), 1e9, delta=1
        )
        self.assertTrue((latencies["volume"] == 1e9).all())
        delivered = latencies["downlinked"].notna().sum()
        self.assertGreater(delivered, 0)
        self.assertEqual(delivered, int(flow.summary["delivered"].iloc[0] / 1e9 + 1e-6))


if __name__ == "__main__":
    unittest.main()
