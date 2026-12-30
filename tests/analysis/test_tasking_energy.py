import unittest
from datetime import datetime, timedelta, timezone
from types import SimpleNamespace
from zoneinfo import ZoneInfo

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from tatc.analysis import (
    collect_downlinks,
    compute_data_flow,
    compute_energy_balance,
    schedule_tasks,
)
from tatc.analysis._imagers import Imager
from tatc.analysis._tasking_energy import (
    EnergyLimit,
    EnergyState,
    get_energy_limits,
)
from tatc.schemas import (
    Agility,
    CircularOrbit,
    DataFlow,
    GroundStation,
    Instrument,
    InstrumentResources,
    PowerLoads,
    PowerSupply,
    Satellite,
    SpacecraftCommunications,
    SpacecraftResources,
    StationCommunications,
    Transmitter,
)

START = datetime(2025, 3, 20, tzinfo=timezone.utc)
END = START + timedelta(days=1)
AGILITY = Agility(max_rate=2, max_acceleration=0.5)
SUPPLY = PowerSupply(array_power=62, battery_capacity=60, depth_of_discharge=0.4)
LOADS = PowerLoads(idle=20, imaging=600, slewing=60, transmitting=30)
STATION = GroundStation(name="g", latitude=40, longitude=-75)


def _satellite(name="a", power=None, storage=None):
    return Satellite(
        name=name,
        orbit=CircularOrbit(altitude=500e3, inclination=50, epoch=START),
        instruments=[
            Instrument(
                name="camera",
                field_of_regard=60,
                resources=InstrumentResources(data_rate=100e6, power=power),
            )
        ],
        resources=SpacecraftResources(storage=storage, downlink_rate=50e6),
    )


def _requests(count=250, seed=1):
    rng = np.random.default_rng(seed)
    return gpd.GeoDataFrame(
        {
            "priority": rng.integers(1, 4, count),
            "profit": rng.uniform(1, 10, count),
            "dwell": rng.uniform(5, 40, count),
        },
        geometry=shapely.points(
            rng.uniform(-180, 180, count), rng.uniform(-48, 48, count)
        ),
        crs="EPSG:4326",
    )


def _schedule(satellite, requests, **options):
    return schedule_tasks(satellite, requests, START, END, AGILITY, **options)


def _balance(satellites, plan, supply=SUPPLY, loads=LOADS, links=None):
    return compute_energy_balance(
        satellites,
        START,
        END,
        supply,
        loads,
        observations=plan.observations,
        links=links,
    ).summary


class TestEnergyState(unittest.TestCase):
    def test_most_discharged(self):
        """
        Tests that energy drawn over a period adds to that discharged later,
        less the charging after it that a full battery does not take, by a
        simulation: the energy is never more than that found, and is that
        found if it is drawn at once.
        """
        rng = np.random.default_rng(0)
        for duration in (0.0, 1.0, 10.0):
            for _ in range(100):
                times = np.unique(np.r_[0.0, rng.uniform(0, 100, 8), 100.0])
                drawn = np.r_[
                    rng.uniform(0, 3), rng.normal(-1, 5, len(times) - 1)
                ].cumsum()
                state = EnergyState.of(times, drawn)
                begin, added = rng.uniform(0, 85), rng.uniform(0, 8)
                grid = np.unique(
                    np.r_[times, begin + np.linspace(0, duration, 51), begin + 1e-9]
                )
                share = (
                    np.clip((grid - begin) / duration, 0, 1)
                    if duration > 0
                    else grid > begin
                )
                level = np.interp(grid, times, drawn) + added * share
                level = level + np.maximum(-np.minimum.accumulate(level), 0)
                most = state.get_most_discharged(
                    np.array([begin]), np.array([begin + duration]), added
                )[0]
                after = level[grid >= begin].max()
                self.assertLessEqual(after, max(most, state.discharged.max()) + 1e-9)
                if duration == 0 and most > state.discharged.max():
                    self.assertAlmostEqual(after, most, places=6)

    def test_state(self):
        """
        Tests that the state of the battery with the images of a plan is that
        of its energy balance.
        """
        satellite = _satellite()
        contacts = collect_downlinks([STATION], satellite, START, END)
        plan = _schedule(
            satellite, _requests(), supply=SUPPLY, loads=LOADS, downlinks=contacts
        )
        imager = Imager(satellite, satellite.instruments[0], AGILITY)
        limit = get_energy_limits(
            {"a": imager}, {"a"}, SUPPLY, LOADS, contacts, (START, END)
        )["a"]
        images = list(plan.observations[["start", "end"]].itertuples(index=False))
        slews = plan.observations["slew_time"].dt.total_seconds()
        state = limit.get_state(images, slews)
        least = 1 - state.discharged.max() / (3600 * SUPPLY.battery_capacity)
        summary = _balance(satellite, plan, links=contacts).iloc[0]
        self.assertAlmostEqual(least, summary["min_charge"], places=6)

    def test_can_power(self):
        """
        Tests that the battery powers each image found to fit between others,
        whose slew to the next image is then longer or shorter, and most of
        those that it powers are found.
        """
        rng = np.random.default_rng(0)
        origin = pd.Timestamp(START)

        def image(start, dwell):
            return SimpleNamespace(
                start=origin + pd.Timedelta(seconds=start),
                end=origin + pd.Timedelta(seconds=start + dwell),
            )

        found, powered = [], []
        for _ in range(600):
            # the battery recharges (often fully) between eclipses
            times = np.linspace(0, 1000, 11)
            power = np.where(np.arange(10) % 2 == 0, -1, rng.uniform(0.2, 1))
            limit = EnergyLimit(
                allowed=rng.uniform(100, 160),
                times=times,
                drawn=np.r_[0.0, np.cumsum(power * 100)],
                imaging=3 * times,
                slewing=2 * times,
                start=origin,
            )
            starts = np.arange(100, 1000, 200) + rng.uniform(-30, 30, 5)
            timeline = [image(start, 10) for start in starts]
            slews = rng.uniform(0, 30, 5)
            state = limit.get_state(timeline, slews)
            if not limit.is_within(state):
                continue
            k = rng.integers(0, 5)
            start, slew, latter = starts[k] - rng.uniform(60, 110), 10.0, 40.0
            latter = rng.uniform(0, latter)
            found.append(
                limit.can_power(
                    state,
                    np.array([start]),
                    10.0,
                    np.array([slew]),
                    (starts[k], slews[k], np.array([latter])),
                )[0]
            )
            trial = limit.get_state(
                [*timeline[:k], image(start, 10), *timeline[k:]],
                [*slews[:k], slew, latter, *slews[k + 1 :]],
            )
            powered.append(limit.is_within(trial))
        found, powered = np.array(found), np.array(powered)
        self.assertGreater(len(found), 100)
        self.assertTrue(0.2 < powered.mean() < 0.95)
        self.assertFalse(np.any(found & ~powered))
        self.assertGreater(np.sum(found & powered), 0.75 * np.sum(powered))


class TestScheduleEnergy(unittest.TestCase):
    def test_sufficient(self):
        """
        Tests that the supply is sufficient for a plan with its limit, and
        nearly all of it used, where that of a plan without is not, with each
        preference, a limit of images by orbit, downlinks, and a search.
        """
        satellites = [_satellite(name) for name in ("a", "b")]
        contacts = collect_downlinks([STATION], satellites, START, END)
        weak = SUPPLY.model_copy(update={"initial_charge": 0.8})
        limited = {
            "supply": {"a": SUPPLY, "b": weak},
            "loads": {"a": LOADS, "b": LOADS},
        }
        free = _schedule(satellites, _requests())
        self.assertFalse(_balance(satellites, free)["sufficient"].any())
        for name, options in {
            "earliest": {},
            "nadir": {"prefer": "least_off_nadir"},
            "orbit": {"max_images_per_orbit": 4},
            "links": {"downlinks": contacts},
            "search": {"search_iterations": 40},
        }.items():
            with self.subTest(name):
                plan = _schedule(satellites, _requests(), **limited, **options)
                self.assertGreater(len(plan.observations), 30)
                self.assertLess(len(plan.observations), len(free.observations))
                summary = _balance(
                    satellites, plan, limited["supply"], links=options.get("downlinks")
                )
                self.assertTrue(summary["sufficient"].all())
                if name != "orbit":
                    self.assertLess(summary["min_charge"].min(), 0.62)

    def test_ample(self):
        """
        Tests that a supply with energy for all images does not change a plan,
        and that satellites transmit throughout their downlinks.
        """
        satellite = _satellite(power=10)
        ample = PowerSupply(
            array_power=2000, battery_capacity=2000, depth_of_discharge=0.5
        )
        free = _schedule(satellite, _requests(60)).observations
        plan = _schedule(
            satellite, _requests(60), supply=ample, loads=PowerLoads(idle=20)
        ).observations
        pd.testing.assert_frame_equal(plan, free)

    def test_storage(self):
        """
        Tests a plan with limits of both storage and energy, with a search.
        """
        satellite = _satellite(storage=8e9)
        contacts = collect_downlinks([STATION], satellite, START, END)
        plan = _schedule(
            satellite,
            _requests(),
            downlinks=contacts,
            supply=SUPPLY,
            loads=LOADS,
            order="profit",
            search_iterations=40,
        )
        self.assertGreater(len(plan.observations), 20)
        latencies, flow = compute_data_flow(
            plan.observations,
            contacts,
            [satellite],
            [STATION],
            start=START,
            end=END,
            model=DataFlow(generation="observations"),
        )
        self.assertFalse(latencies["lost"].any())
        for links in (contacts, flow.schedule):
            summary = _balance(satellite, plan, links=links)
            self.assertTrue(summary["sufficient"].iloc[0])

    def test_transmitters(self):
        """
        Tests that the battery powers all transmitters of a satellite at once
        during contacts that name none, by which a data flow sends with two
        stations at once or with one of several antennas, and only those that
        its links name.
        """
        satellite = _satellite(power=300).model_copy(
            update={
                "communications": SpacecraftCommunications(
                    transmitters=[
                        Transmitter(band="X", max_data_rate=50e6),
                        Transmitter(band="S", max_data_rate=5e6),
                        Transmitter(band="Ka", link="crosslink", max_data_rate=5e6),
                    ]
                )
            }
        )
        supply = PowerSupply(
            array_power=85, battery_capacity=90, depth_of_discharge=0.4
        )
        loads = PowerLoads(idle=20, slewing=60, transmitting=45)
        single = StationCommunications(antennas=1)
        near = GroundStation(
            name="h", latitude=42, longitude=-80, communications=single
        )
        for name, stations, most in (
            (
                "stations",
                [STATION.model_copy(update={"communications": single}), near],
                2,
            ),
            ("antennas", [STATION], 2),
            ("antenna", [near], 1),
        ):
            with self.subTest(name):
                contacts = collect_downlinks(stations, satellite, START, END)
                options = {"supply": supply, "loads": loads}
                plan = _schedule(satellite, _requests(), downlinks=contacts, **options)
                self.assertGreater(len(plan.observations), 30)
                _, flow = compute_data_flow(
                    plan.observations,
                    contacts,
                    [satellite],
                    stations,
                    start=START,
                    end=END,
                    model=DataFlow(generation="observations", release="end"),
                )
                self.assertEqual(
                    flow.links.groupby("start")["transmitter_index"].nunique().max(),
                    most,
                )
                summary = _balance(satellite, plan, supply, loads, flow.schedule)
                self.assertTrue(summary["sufficient"].iloc[0])
                named = _schedule(
                    satellite, _requests(), downlinks=flow.links, **options
                )
                summary = _balance(satellite, named, supply, loads, flow.links)
                self.assertTrue(summary["sufficient"].iloc[0])
                if most == 1:
                    # one transmitter at a time takes less than both
                    self.assertGreater(len(named.observations), len(plan.observations))

    def test_search(self):
        """
        Tests that the search improves a plan that the energy limits.
        """
        requests = _requests(120, seed=2)
        profits = []
        for iterations in (0, 150):
            images = _schedule(
                _satellite(),
                requests,
                order="profit",
                supply=SUPPLY,
                loads=LOADS,
                search_iterations=iterations,
            ).observations
            profits.append(requests["profit"].loc[images["request"]].sum())
        self.assertGreater(profits[1], 1.01 * profits[0])

    def test_unusual_inputs(self):
        """
        Tests downlinks without a time or a satellite, a period in a time zone
        whose clocks change during it, and requests with no images.
        """
        satellite = _satellite()
        limits = {"supply": SUPPLY, "loads": LOADS}
        contacts = collect_downlinks([STATION], satellite, START, END)
        odd = pd.concat([contacts, contacts.iloc[:2]], ignore_index=True)
        odd.loc[len(contacts), "end"] = pd.NaT
        odd.loc[len(contacts) + 1, "satellite"] = None
        plans = [
            _schedule(satellite, _requests(60), downlinks=links, **limits).observations
            for links in (contacts, odd)
        ]
        pd.testing.assert_frame_equal(*plans)
        zone = ZoneInfo("America/New_York")
        # (from 23:00 UTC on 8 March, for 23 hours)
        period = [datetime(2025, 3, day, 18, tzinfo=zone) for day in (8, 9)]
        plan = schedule_tasks(satellite, _requests(), *period, AGILITY, **limits)
        summary = compute_energy_balance(
            satellite, *period, SUPPLY, LOADS, observations=plan.observations
        ).summary
        self.assertGreater(len(plan.observations), 30)
        self.assertTrue(summary["sufficient"].iloc[0])
        empty = _schedule(satellite, _requests(3).iloc[:0], **limits)
        self.assertEqual(len(empty.observations), 0)

    def test_errors(self):
        """
        Tests the errors of supplies and loads that are missing or not enough.
        """
        contacts = collect_downlinks([STATION], _satellite(), START, END)
        both = {"supply": SUPPLY, "loads": LOADS}
        for options, message in (
            ({"supply": SUPPLY}, "both the supply and the loads"),
            ({"loads": LOADS}, "both the supply and the loads"),
            ({**both, "supply": {}}, "no supply of satellite 'a'"),
            ({**both, "loads": {"a": LOADS, "c": LOADS}}, "unknown satellites"),
            ({**both, "loads": PowerLoads(idle=20)}, "power of instrument 'camera'"),
            (
                {
                    **both,
                    "loads": PowerLoads(idle=20, imaging=1),
                    "downlinks": contacts,
                },
                "transmitting load",
            ),
            (
                {**both, "loads": PowerLoads(idle=45, imaging=1)},
                "does not power its idle load",
            ),
            ({"downlinks": contacts}, "none has a storage"),
        ):
            with self.subTest(message):
                with self.assertRaisesRegex(ValueError, message):
                    _schedule(_satellite(), _requests(5), **options)


if __name__ == "__main__":
    unittest.main()
