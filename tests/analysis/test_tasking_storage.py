import unittest
from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from zoneinfo import ZoneInfo

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from tatc.analysis import (
    analyze_data_flow,
    collect_downlinks,
    compute_data_flow,
    schedule_tasks,
)
from tatc.analysis._tasking_storage import StorageLimit, _Drain, get_storage_limits
from tatc.schemas import (
    Agility,
    CircularOrbit,
    DataFlow,
    GroundStation,
    Instrument,
    InstrumentResources,
    Receiver,
    Satellite,
    ShannonModem,
    SpacecraftCommunications,
    SpacecraftResources,
    StationCommunications,
    Transmitter,
    WalkerConstellation,
)

START = datetime(2025, 1, 1, tzinfo=timezone.utc)
END = START + timedelta(days=1)
ORIGIN = pd.Timestamp(START)
AGILITY = Agility(max_rate=2, max_acceleration=0.5)
DWELL = timedelta(seconds=10)
ORBIT = CircularOrbit(altitude=500e3, inclination=50, epoch=START)
STATION = GroundStation(name="g", latitude=40, longitude=-75)


def _satellite(storage=10e9, data_rate=100e6, downlink_rate=50e6, **options):
    return Satellite(
        name="a",
        orbit=ORBIT,
        instruments=[
            Instrument(
                name="camera",
                field_of_regard=60,
                resources=InstrumentResources(data_rate=data_rate),
            )
        ],
        resources=SpacecraftResources(storage=storage, downlink_rate=downlink_rate),
        **options,
    )


def _requests(count=60, seed=1, **columns):
    rng = np.random.default_rng(seed)
    return gpd.GeoDataFrame(
        {
            "priority": rng.integers(1, 4, count),
            **{name: values(rng, count) for name, values in columns.items()},
        },
        geometry=shapely.points(
            rng.uniform(-180, 180, count), rng.uniform(-48, 48, count)
        ),
        crs="EPSG:4326",
    )


def _downlinks(rows, **columns):
    """Builds downlinks of the starts and ends (seconds) of each."""
    starts, ends = np.array(rows, dtype=float).reshape(-1, 2).T
    return pd.DataFrame(
        {
            "satellite": "a",
            "start": ORIGIN + pd.to_timedelta(starts, unit="s"),
            "end": ORIGIN + pd.to_timedelta(ends, unit="s"),
            **columns,
        }
    )


def _schedule(satellite, requests, downlinks, **options):
    return schedule_tasks(
        satellite,
        requests,
        START,
        END,
        AGILITY,
        dwell=DWELL,
        downlinks=downlinks,
        **options,
    )


def _analyze_links(contacts, satellites, stations):
    """Analyzes the links that a data flow takes, whatever the images."""
    return analyze_data_flow(
        contacts,
        satellites,
        stations,
        start=START,
        end=END,
        model=DataFlow(generation="observations", release="end"),
        observations=pd.DataFrame(),
    )


def _get_drain(downlinks, satellite=None, period=(START, END)):
    satellite = satellite or _satellite()
    return get_storage_limits([satellite], {"a", "b"}, downlinks, period)["a"].drain


def _image(start, volume, dwell=0.0):
    """Builds an image on a timeline, from a time (seconds)."""
    return SimpleNamespace(
        start=ORIGIN + pd.Timedelta(seconds=start),
        end=ORIGIN + pd.Timedelta(seconds=start + dwell),
        volume=volume,
    )


def _is_stored(images, drain, capacity):
    """
    Simulates whether a storage always has room for images (the start, volume,
    and dwell time of each), whose data may be sent from their ends.
    """
    level, last = 0.0, 0.0
    for start, volume, dwell in sorted(images):
        times = np.array([last, start, start + dwell])
        before, during = np.diff(drain.get_volume(times))
        level = max(0.0, level - before)
        if level + volume > capacity * (1 + 1e-7):
            return False
        level, last = max(0.0, level - during) + volume, times[-1]
    return True


class TestStorageLimit(unittest.TestCase):
    def test_spans(self):
        """
        Tests the spans in which an image fits in the storage against a
        simulation of the storage, with random downlinks and images.
        """
        rng = np.random.default_rng(0)
        fits = []
        for _ in range(150):
            edges = np.r_[0, np.sort(rng.uniform(0, 1000, 2 * rng.integers(1, 6)))]
            rates = rng.uniform(0.1, 1, len(edges) - 1) * (
                np.arange(len(edges) - 1) % 2
            )
            drain = _Drain(edges, np.r_[0.0, np.cumsum(rates * np.diff(edges))])
            capacity = float(rng.choice([30, 50, 100]))

            def is_free(time, dwell, images):
                return all(time + dwell < t or time > t + d for t, _, d in images)

            images = []
            for _ in range(rng.integers(0, 14)):
                image = (
                    rng.uniform(0, 1000),
                    float(rng.choice([10, 20])),
                    rng.uniform(0, 40),
                )
                if is_free(image[0], image[2], images) and _is_stored(
                    [*images, image], drain, capacity
                ):
                    images.append(image)
            images.sort()
            limit = StorageLimit(capacity, drain, ORIGIN)
            state = limit.get_state([_image(*image) for image in images])
            for volume in (10.0, 20.0, rng.uniform(1, 1.2 * capacity)):
                dwell = rng.uniform(0, 40)
                first, last = limit.get_spans(state, volume, dwell)
                for time in rng.uniform(0, 1100, 20):
                    k = int(np.searchsorted([image[0] for image in images], time))
                    if min(
                        abs(time - first[k]), abs(time - last[k])
                    ) < 1e-3 or not is_free(time, dwell, images):
                        continue
                    expected = _is_stored(
                        [*images, (time, volume, dwell)], drain, capacity
                    )
                    self.assertEqual(first[k] <= time <= last[k], expected)
                    fits.append(expected)
        self.assertGreater(len(fits), 1000)
        self.assertTrue(0.2 < np.mean(fits) < 0.8)

    def test_exact_fit(self):
        """
        Tests that images whose volumes exactly fill the storage fit, though
        they do not add up exactly.
        """
        limit = StorageLimit(0.3, _Drain(np.zeros(1), np.zeros(1)), ORIGIN)
        timeline = [_image(1, 0.1), _image(2, 0.1)]
        first, last = limit.get_spans(limit.get_state(timeline), 0.1, 0)
        self.assertTrue((first <= last).all())
        timeline.append(_image(3, 0.1))
        first, last = limit.get_spans(limit.get_state(timeline), 0.1, 0)
        self.assertTrue((first > last).all())

    def test_contact_ends_within_image(self):
        """
        Tests that a downlink that ends during an image does not make room of
        the data that the image has yet to generate.
        """
        # it could send 10 bits from the start of the image, which has only
        # generated 5 by its end
        drain = _Drain(np.array([0.0, 100, 105]), np.array([0.0, 0, 10]))
        limit = StorageLimit(15, drain, ORIGIN)
        state = limit.get_state([_image(100, 10, dwell=10)])
        first, last = limit.get_spans(state, 10, 10)
        self.assertGreater(first[1], last[1])
        first, last = limit.get_spans(state, 5, 10)
        self.assertLessEqual(first[1], last[1])


class TestDownlinks(unittest.TestCase):
    def test_capacity(self):
        """
        Tests that downlinks send their capacity, or else at the rate of the
        satellite, and that those before or after the period send none.
        """
        drain = _get_drain(
            _downlinks(
                [(-50, 50), (100, 200), (300, 400), (90000, 90100)],
                capacity=[2e9, np.nan, 0, 1e9],
            )
        )
        np.testing.assert_allclose(
            drain.get_volume(np.array([50, 150, 200, 400, 1e6])),
            [1e9, 1e9 + 2.5e9, 6e9, 6e9, 6e9],
        )

    def test_at_once(self):
        """
        Tests that downlinks at once by a satellite count once, by the
        fastest, but those of its other transmitters add theirs.
        """
        rows, capacity = [(0, 100), (50, 150)], [1e9, 2e9]
        once = _get_drain(_downlinks(rows, capacity=capacity))
        self.assertAlmostEqual(once.volumes[-1], 0.5e9 + 2e9)
        both = _get_drain(_downlinks(rows, capacity=capacity, transmitter=["x", "s"]))
        self.assertAlmostEqual(both.volumes[-1], 3e9)

    def test_unnamed_transmitters(self):
        """
        Tests that the links of transmitters of a satellite that share a name
        add theirs, as the data flow takes them.
        """
        transmitter = Transmitter(band="X", max_data_rate=50e6)
        satellite = _satellite(
            communications=SpacecraftCommunications(transmitters=[transmitter] * 2)
        )
        contacts = collect_downlinks([STATION], satellite, START, END)
        flow = _analyze_links(contacts, [satellite], [STATION])
        self.assertEqual(flow.links["transmitter"].nunique(), 1)
        seconds = (contacts["end"] - contacts["start"]).dt.total_seconds().sum()
        for links in (flow.links, flow.schedule):
            self.assertEqual(set(links["transmitter_index"]), {0, 1})
            drain = _get_drain(links, satellite)
            self.assertAlmostEqual(drain.volumes[-1] / (100e6 * seconds), 1, places=6)

    def test_missing_values(self):
        """
        Tests that downlinks without a time or a satellite send none, in
        columns of any type.
        """
        downlinks = _downlinks([(0, 100), (200, 300), (400, 500)])
        downlinks.loc[1, "end"] = pd.NaT
        for kind in ("string", object):
            names = pd.Series(["a", "a", None], dtype=kind)
            drain = _get_drain(downlinks.assign(satellite=names))
            self.assertAlmostEqual(drain.volumes[-1], 100 * 50e6)

    def test_time_zone(self):
        """
        Tests a period in a time zone whose clocks change during it.
        """
        zone = ZoneInfo("America/New_York")
        period = tuple(datetime(2025, 3, day, 12, tzinfo=zone) for day in (8, 9))
        hours = pd.Timestamp(period[0]).tz_convert("UTC") + pd.to_timedelta(
            [22, 24], unit="h"
        )
        drain = _get_drain(
            pd.DataFrame({"satellite": "a", "start": hours[:1], "end": hours[1:]}),
            period=period,
        )
        # (the period is 23 hours long)
        self.assertAlmostEqual(drain.volumes[-1], 3600 * 50e6)

    def test_errors(self):
        """
        Tests the errors of downlinks that are not possible or that have no
        effect.
        """
        rows = [(0, 100)]
        for downlinks, message in (
            (_downlinks(rows, capacity=-1.0), "finite and not negative"),
            (_downlinks(rows, satellite="c"), "unknown satellites"),
            (_downlinks(rows).drop(columns="end"), "without columns"),
        ):
            with self.assertRaisesRegex(ValueError, message):
                _get_drain(downlinks)
        with self.assertRaisesRegex(ValueError, "rate of the downlinks"):
            _get_drain(_downlinks(rows), _satellite(downlink_rate=None))
        with self.assertRaisesRegex(ValueError, "none has a storage"):
            _schedule(_satellite(storage=None), _requests(3), _downlinks(rows))


class TestScheduleStorage(unittest.TestCase):
    def test_no_downlinks(self):
        """
        Tests that images only fill the storage without contacts, those first
        in order, and that storage does not limit them by default.
        """
        requests = _requests()
        free = _schedule(_satellite(), requests, None)
        self.assertGreater(len(free.observations), 20)
        self.assertNotIn("volume", free.observations.columns)
        for downlinks in (pd.DataFrame(), _downlinks([])):
            # 1 Gbit each, in 10 Gbit
            plan = _schedule(_satellite(), requests, downlinks)
            self.assertEqual(len(plan.observations), 10)
            self.assertTrue((plan.observations["volume"] == 1e9).all())
            priority = requests["priority"].loc[plan.observations["request"]]
            self.assertEqual(priority.min(), 3)

    def test_volumes(self):
        """
        Tests that the volume of a request is that of its image, that of the
        instrument if missing, and that its images fit by volume.
        """
        requests = _requests()
        requests["volume"] = [4e9, np.nan] * 30
        plan = _schedule(_satellite(), requests, _downlinks([]))
        images = plan.observations
        self.assertLessEqual(images["volume"].sum(), 10e9)
        self.assertGreater(images["volume"].sum(), 9e9)
        expected = requests["volume"].fillna(1e9).loc[images["request"]]
        np.testing.assert_allclose(images["volume"], expected)
        # without downlinks, volumes are those of the plan, but do not limit it
        free = _schedule(_satellite(), requests, None).observations
        self.assertGreater(free["volume"].sum(), 10e9)
        # one larger than the storage is of no image
        plan = _schedule(_satellite(), requests.assign(volume=11e9), _downlinks([]))
        self.assertEqual(len(plan.observations), 0)
        self.assertIn("volume", plan.observations.columns)

    def test_volume_not_known(self):
        """
        Tests the errors of volumes that are not known or not possible.
        """
        unknown = _satellite(data_rate=None)
        with self.assertRaisesRegex(ValueError, "volume of images by satellite 'a'"):
            _schedule(unknown, _requests(3), _downlinks([]))
        requests = _requests(3).assign(volume=[1e9, 2e9, np.nan])
        with self.assertRaisesRegex(ValueError, "volume of images by satellite 'a'"):
            _schedule(unknown, requests, _downlinks([]))
        volumes = _schedule(unknown, requests, None).observations["volume"]
        self.assertEqual(len(volumes.dropna()), len(volumes) - volumes.isna().sum())
        plan = _schedule(unknown, requests.fillna({"volume": 1e9}), _downlinks([]))
        self.assertGreater(len(plan.observations), 0)
        with self.assertRaisesRegex(ValueError, "volumes of requests"):
            _schedule(_satellite(), _requests(3).assign(volume=-1.0), _downlinks([]))

    def test_volume_without_downlinks(self):
        """
        Tests that volumes that are not possible or not known are no error
        without downlinks, and those not known none for a satellite without a
        storage.
        """
        requests = _requests()
        expected = _schedule(_satellite(), requests, None).observations
        for volume in ("large", -1.0, np.inf):
            volumes = pd.Series([volume, 2e9, None] * 20, dtype=object)
            images = _schedule(
                _satellite(), requests.assign(volume=volumes), None
            ).observations
            self.assertListEqual(list(images["request"]), list(expected["request"]))
            kinds = images["request"].to_numpy() % 3
            np.testing.assert_array_equal(
                images["volume"], np.choose(kinds, [np.nan, 2e9, 1e9])
            )
        # the rate of one of two instruments of the same name is not known
        camera = _satellite().instruments[0]
        twins = _satellite().model_copy(update={"instruments": [camera, camera]})
        volumes = requests.assign(volume=[1e9, np.nan] * 30)
        images = _schedule(twins, volumes, None).observations
        self.assertListEqual(list(images["request"]), list(expected["request"]))
        self.assertTrue(images["volume"].isna().any())
        free = twins.model_copy(update={"name": "b", "resources": None})
        images = _schedule([_satellite(), free], volumes, _downlinks([])).observations
        self.assertTrue(images.loc[images["satellite"] == "b", "volume"].isna().any())
        with self.assertRaisesRegex(ValueError, "more than one instrument"):
            _schedule(twins, volumes, _downlinks([]))

    def test_data_flow(self):
        """
        Tests that the data flow of a plan within the storage loses no image,
        where that of a plan without its limit does, with each preference, a
        limit of images by orbit, and a search.
        """
        end = START + timedelta(hours=12)
        satellites = WalkerConstellation(
            name="w",
            orbit=ORBIT,
            instruments=_satellite().instruments,
            resources=SpacecraftResources(storage=6e9, downlink_rate=20e6),
            number_satellites=2,
            number_planes=2,
        ).generate_members()
        contacts = collect_downlinks([STATION], satellites, START, end)
        requests = _requests(
            150, volume=lambda rng, count: rng.uniform(0.2e9, 3e9, count)
        )

        def flow(**options):
            model = DataFlow(generation="observations", **options)
            return {"start": START, "end": end, "model": model}

        links = _analyze_links(contacts, satellites, [STATION]).links
        self.assertGreater(links["capacity"].min(), 0)
        lost = {}
        for name, options in {
            "none": {},
            "contacts": {"downlinks": contacts},
            "links": {"downlinks": links},
            "nadir": {"downlinks": links, "prefer": "least_off_nadir"},
            "orbit": {"downlinks": links, "max_images_per_orbit": 3},
            "search": {"downlinks": links, "search_iterations": 40},
        }.items():
            plan = schedule_tasks(
                satellites, requests, START, end, AGILITY, dwell=DWELL, **options
            )
            for release in ("end", "empty"):
                latencies, _ = compute_data_flow(
                    plan.observations,
                    contacts,
                    satellites,
                    [STATION],
                    **flow(release=release),
                )
                lost[name, release] = int(latencies["lost"].sum())
        self.assertGreater(lost.pop(("none", "end")), 10)
        self.assertGreater(lost.pop(("none", "empty")), 10)
        self.assertEqual(set(lost.values()), {0})

    def test_data_flow_dense(self):
        """
        Tests that the data flow of a plan loses no image where satellites
        fill their storage throughout contacts: of many targets near a
        station, by links whose rates change through each contact, and that
        share an antenna.
        """
        budget = SpacecraftCommunications(
            transmitters=[
                Transmitter(
                    band="X",
                    frequency=8.2e9,
                    eirp=14,
                    max_data_rate=400e6,
                    modem=ShannonModem(bandwidth=100e6),
                )
            ]
        )
        camera = _satellite().instruments[0].model_copy(update={"field_of_regard": 100})
        fixed, varying = (
            _satellite(storage=3e9, **options).model_copy(
                update={"instruments": [camera]}
            )
            for options in (
                {"downlink_rate": 100e6},
                {"downlink_rate": None, "communications": budget},
            )
        )
        orbit = ORBIT.model_copy(update={"true_anomaly": 8})
        behind = fixed.model_copy(update={"name": "b", "orbit": orbit})
        station = STATION.model_copy(
            update={
                "communications": StationCommunications(
                    receivers=[Receiver(band="X", g_over_t=25)], antennas=1
                )
            }
        )
        for satellites, seeds in (([varying], (0, 1)), ([fixed, behind], (0, 2))):
            contacts = collect_downlinks([station], satellites, START, END)
            links = _analyze_links(contacts, satellites, [station]).links
            for seed in seeds:
                rng = np.random.default_rng(seed)
                requests = _requests(250, seed).set_geometry(
                    shapely.points(
                        rng.uniform(-100, -50, 250), rng.uniform(20, 49, 250)
                    ),
                    crs="EPSG:4326",
                )
                plan = schedule_tasks(
                    satellites,
                    requests.assign(volume=1e9),
                    START,
                    END,
                    Agility(max_rate=3, max_acceleration=1),
                    dwell=timedelta(seconds=5),
                    downlinks=links,
                )
                self.assertGreater(len(plan.observations), 150)
                latencies, _ = compute_data_flow(
                    plan.observations,
                    contacts,
                    satellites,
                    [station],
                    start=START,
                    end=END,
                    model=DataFlow(generation="observations", release="end"),
                )
                self.assertEqual(latencies["lost"].sum(), 0)

    def test_search(self):
        """
        Tests that the search makes room for images of more profit for their
        volume, though they are far apart in time.
        """
        requests = _requests(
            120,
            volume=lambda rng, count: rng.uniform(0.1e9, 5e9, count),
            profit=lambda rng, count: rng.uniform(1, 10, count),
        )
        downlinks = _downlinks([(20000, 20100), (50000, 50100)])
        profits = [
            requests["profit"]
            .loc[
                _schedule(
                    _satellite(),
                    requests,
                    downlinks,
                    order="profit",
                    search_iterations=iterations,
                ).observations["request"]
            ]
            .sum()
            for iterations in (0, 200)
        ]
        # (without removing images that share the storage, it gains none)
        self.assertGreater(profits[1], 1.25 * profits[0])


if __name__ == "__main__":
    unittest.main()
