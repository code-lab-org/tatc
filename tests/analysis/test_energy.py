import unittest
from datetime import datetime, timedelta, timezone
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd

from tatc.analysis import collect_orbit_track, compute_energy_balance
from tatc.constants import de421
from tatc.schemas import (
    CircularOrbit,
    Instrument,
    InstrumentResources,
    PowerLoads,
    PowerSupply,
    Satellite,
)
from tatc.sizing import PowerSystem, compute_eclipse_fraction, size_power_system

START = datetime(2025, 3, 20, tzinfo=timezone.utc)
ORBIT = CircularOrbit(altitude=500e3, inclination=0, epoch=START)
SATELLITE = Satellite(
    name="a",
    orbit=ORBIT,
    instruments=[
        Instrument(name="camera", resources=InstrumentResources(power=30)),
        Instrument(name="radar", resources=InstrumentResources(power=100)),
    ],
)
SUPPLY = PowerSupply(array_power=200, battery_capacity=100, depth_of_discharge=0.3)
LOADS = PowerLoads(idle=40, slewing=20, transmitting=50)
HOUR = timedelta(hours=1)


class TestBatteryPower(unittest.TestCase):
    """
    Unit tests for the power drawn from a battery.
    """

    def test_eclipse_and_daylight(self):
        """
        Tests a load in eclipse, one beyond the arrays while sunlit, one that
        they just power, and one that leaves power to charge the battery.
        """
        supply = PowerSupply(
            array_power=100,
            battery_capacity=50,
            depth_of_discharge=0.5,
            daylight_efficiency=0.8,
            eclipse_efficiency=0.6,
            discharge_efficiency=0.9,
        )
        power = supply.get_battery_power([90, 90, 80, 40], [False, True, True, True])
        np.testing.assert_allclose(
            power, [90 / 0.9, 10 / 0.9, 0, -(100 - 40 / 0.8) * 0.6 / 0.9], atol=1e-12
        )


def _periods(rows, **columns):
    """Builds a frame of the starts and ends (seconds) of periods."""
    starts, ends = np.array(rows, dtype=float).reshape(-1, 2).T
    return pd.DataFrame(
        {
            "satellite": "a",
            "start": pd.Timestamp(START) + pd.to_timedelta(starts, unit="s"),
            "end": pd.Timestamp(START) + pd.to_timedelta(ends, unit="s"),
            **columns,
        }
    )


def _get_activity(result, activity):
    rows = result.activities
    return rows[(rows["satellite"] == "a") & (rows["activity"] == activity)].iloc[0]


class TestLoads(unittest.TestCase):
    def test_activities(self):
        """
        Tests the time and energy of each activity: observations at once by an
        instrument count once, those of each instrument add, each link counts,
        and a slew comes before its observation.
        """
        observations = _periods(
            [(100, 160), (130, 190), (150, 210)],
            instrument=["camera", "camera", "radar"],
            slew_time=pd.to_timedelta([25, None, None], unit="s"),
        )
        links = _periods([(300, 400), (350, 450)])
        for step in (7, 30, 600):
            result = compute_energy_balance(
                SATELLITE,
                START,
                START + HOUR,
                SUPPLY,
                LOADS,
                observations=observations,
                links=links,
                step=timedelta(seconds=step),
            )
            expected = {
                "idle": (3600, 40 * 3600),
                "imaging": (90 + 60, 90 * 30 + 60 * 100),
                "slewing": (25, 25 * 20),
                "transmitting": (200, 200 * 50),
            }
            for activity, (duration, joules) in expected.items():
                with self.subTest(step=step, activity=activity):
                    row = _get_activity(result, activity)
                    self.assertAlmostEqual(
                        row["duration"].total_seconds(), duration, places=5
                    )
                    self.assertAlmostEqual(row["energy"], joules / 3600, places=6)
            total = sum(joules for _, joules in expected.values())
            self.assertAlmostEqual(result.summary["energy"].iloc[0], total / 3600)
            self.assertAlmostEqual(result.summary["mean_load"].iloc[0], total / 3600)

    def test_transmit_time(self):
        """
        Tests that a link transmits for its transmit time, if given, evenly
        over its period, of which only the part within the window counts.
        """
        links = _periods(
            [(300, 400), (350, 450), (500, 510), (3500, 3700), (700, 700)],
            transmit_time=pd.to_timedelta([25, None, 10, 100, 0], unit="s"),
        )
        for step in (7, 30, 600):
            with self.subTest(step=step):
                result = compute_energy_balance(
                    SATELLITE,
                    START,
                    START + HOUR,
                    SUPPLY,
                    LOADS,
                    links=links,
                    step=timedelta(seconds=step),
                )
                row = _get_activity(result, "transmitting")
                seconds = 25 + 100 + 10 + 50
                self.assertAlmostEqual(
                    row["duration"].total_seconds(), seconds, places=5
                )
                self.assertAlmostEqual(row["energy"], seconds * 50 / 3600, places=6)

    def test_missing_time(self):
        """
        Tests that observations and links without a start or end take no
        energy, and do not change that of the others.
        """
        observations = _periods(
            [(60, 70), (100, 110), (200, 210), (300, 310)],
            instrument="camera",
            slew_time=pd.Timedelta(seconds=5),
        )
        links = _periods([(60, 70), (100, 110), (200, 210), (300, 310)])
        for frame in (observations, links):
            frame.loc[[1, 3], "start"] = pd.NaT
            frame.loc[[2, 3], "end"] = pd.NaT
        result = compute_energy_balance(
            SATELLITE,
            START,
            START + HOUR,
            SUPPLY,
            LOADS,
            observations=observations,
            links=links,
        )
        for activity, seconds in (
            ("imaging", 10),
            ("slewing", 5),
            ("transmitting", 10),
        ):
            with self.subTest(activity=activity):
                duration = _get_activity(result, activity)["duration"]
                self.assertAlmostEqual(duration.total_seconds(), seconds, places=5)

    def test_other_platforms(self):
        """
        Tests that observations of platforms of other kinds, which name no
        satellite, are left out.
        """
        observations = _periods([(0, 10), (20, 30), (40, 50)], instrument="camera")
        for missing in (None, np.nan):
            observations["satellite"] = ["a", missing, missing]
            result = compute_energy_balance(
                SATELLITE,
                START,
                START + HOUR,
                SUPPLY,
                LOADS,
                observations=observations,
            )
            duration = _get_activity(result, "imaging")["duration"]
            self.assertAlmostEqual(duration.total_seconds(), 10, places=5)

    def test_clock_change(self):
        """
        Tests that the balance lasts the time between its start and end in a
        time zone whose clocks change between them.
        """
        zone = ZoneInfo("America/New_York")
        for month, day, hours in ((3, 8, 23), (11, 1, 25)):
            with self.subTest(month=month):
                start = datetime(2025, month, day, 12, tzinfo=zone)
                end = datetime(2025, month, day + 1, 12, tzinfo=zone)
                result = compute_energy_balance(
                    SATELLITE, start, end, SUPPLY, LOADS, step=timedelta(minutes=5)
                )
                self.assertEqual(len(result.states), hours * 12)
                self.assertEqual(result.states["time"].iloc[-1], pd.Timestamp(end))
                self.assertAlmostEqual(result.summary["energy"].iloc[0], 40 * hours)
        # and that it needs a time zone
        with self.assertRaisesRegex(ValueError, "timezone-aware"):
            compute_energy_balance(
                SATELLITE, datetime(2025, 1, 1), datetime(2025, 1, 2), SUPPLY, LOADS
            )

    def test_fractional_step(self):
        """
        Tests that a step that divides the window only up to rounding gives
        no cell without a length, whose load would be missing.
        """
        for step, duration, cells in (
            (0.29, 290, 1000),
            (0.35, 350, 1000),
            (0.58, 580, 1000),
            (0.7, 100, 143),
        ):
            with self.subTest(step=step):
                result = compute_energy_balance(
                    SATELLITE,
                    START,
                    START + timedelta(seconds=duration),
                    PowerSupply(
                        array_power=0, battery_capacity=1, depth_of_discharge=0.3
                    ),
                    LOADS,
                    step=timedelta(seconds=step),
                )
                self.assertEqual(len(result.states), cells)
                summary = result.summary.iloc[0]
                self.assertAlmostEqual(summary["mean_load"], 40)
                self.assertAlmostEqual(summary["energy"], 40 * duration / 3600)
                self.assertFalse(summary["sufficient"])

    def test_numbers(self):
        """
        Tests that spans of time that are numbers, whose unit is not known,
        are errors, and that those that are text or all missing are not.
        """

        def balance(**options):
            return compute_energy_balance(
                SATELLITE, START, START + HOUR, SUPPLY, LOADS, **options
            )

        images = _periods([(100, 110), (200, 210)], instrument="camera")
        links = _periods([(100, 200), (300, 400)])
        for values in ([25.0, np.nan], [25, 30], ["25.0", None], [np.int64(25), None]):
            with self.subTest(values=values):
                with self.assertRaisesRegex(ValueError, "slew_time must be spans"):
                    balance(observations=images.assign(slew_time=values))
                with self.assertRaisesRegex(ValueError, "transmit_time must be spans"):
                    balance(links=links.assign(transmit_time=values))
        for values, seconds in (
            (["0 days 00:00:25", None], 25),
            ([timedelta(seconds=25), np.timedelta64(5, "s")], 30),
            ([np.nan, np.nan], 0),
        ):
            with self.subTest(values=values):
                result = balance(
                    observations=images.assign(
                        slew_time=pd.Series(values, dtype=object)
                    )
                )
                duration = _get_activity(result, "slewing")["duration"]
                self.assertAlmostEqual(duration.total_seconds(), seconds, places=5)

    def test_empty_frames(self):
        """
        Tests that frames without rows (nor columns) are of no activities.
        """
        for frame in (pd.DataFrame(), _periods([]).iloc[:0]):
            result = compute_energy_balance(
                SATELLITE,
                START,
                START + HOUR,
                SUPPLY,
                LOADS,
                observations=frame,
                links=frame,
            )
            self.assertAlmostEqual(result.summary["energy"].iloc[0], 40)

    def test_outside_window(self):
        """
        Tests that only the parts of activities within the window count.
        """
        result = compute_energy_balance(
            SATELLITE,
            START,
            START + HOUR,
            SUPPLY,
            LOADS,
            links=_periods([(-100, 50), (3590, 4000), (5000, 6000)]),
        )
        duration = _get_activity(result, "transmitting")["duration"]
        self.assertAlmostEqual(duration.total_seconds(), 60, places=5)

    def test_not_known(self):
        """
        Tests that loads, supplies, and satellites that are not known are
        errors, rather than loads of nothing.
        """
        observations = _periods([(0, 10)], instrument="lidar")
        with self.assertRaisesRegex(ValueError, "power of instrument 'lidar'"):
            compute_energy_balance(
                SATELLITE,
                START,
                START + HOUR,
                SUPPLY,
                LOADS,
                observations=observations,
            )
        unnamed = SATELLITE.model_copy(
            update={
                "instruments": [
                    Instrument(resources=InstrumentResources(power=power))
                    for power in (30, 100)
                ]
            }
        )
        with self.assertRaisesRegex(ValueError, "more than one instrument named"):
            compute_energy_balance(
                unnamed,
                START,
                START + HOUR,
                SUPPLY,
                LOADS,
                observations=observations.assign(instrument="Default"),
            )
        with self.assertRaisesRegex(ValueError, "transmitting load"):
            compute_energy_balance(
                SATELLITE,
                START,
                START + HOUR,
                SUPPLY,
                PowerLoads(idle=40),
                links=_periods([(0, 10)]),
            )
        with self.assertRaisesRegex(ValueError, "links of unknown satellites"):
            compute_energy_balance(
                SATELLITE,
                START,
                START + HOUR,
                SUPPLY,
                LOADS,
                links=_periods([(0, 10)]).assign(satellite="b"),
            )
        with self.assertRaisesRegex(ValueError, "no supply"):
            compute_energy_balance(SATELLITE, START, START + HOUR, {}, LOADS)
        with self.assertRaisesRegex(ValueError, "different names"):
            compute_energy_balance(
                [SATELLITE, SATELLITE], START, START + HOUR, SUPPLY, LOADS
            )
        with self.assertRaisesRegex(ValueError, "after the start"):
            compute_energy_balance(SATELLITE, START, START, SUPPLY, LOADS)


class TestCharge(unittest.TestCase):
    def test_simulation(self):
        """
        Tests the charge against a simulation of each second, with random
        observations and links.
        """
        rng = np.random.default_rng(3)
        duration = 6 * 3600
        starts = np.sort(rng.uniform(0, duration, 60))
        observations = _periods(
            np.c_[starts, starts + rng.uniform(5, 300, 60)], instrument="radar"
        )
        begins = np.sort(rng.uniform(0, duration, 8))
        links = _periods(np.c_[begins, begins + 500])
        supply = PowerSupply(
            array_power=150,
            battery_capacity=60,
            depth_of_discharge=0.5,
            initial_charge=0.9,
        )
        result = compute_energy_balance(
            SATELLITE,
            START,
            START + timedelta(seconds=duration),
            supply,
            LOADS,
            observations=observations,
            links=links,
            step=timedelta(seconds=5),
        )
        middles = np.arange(duration) + 0.5
        track = collect_orbit_track(
            SATELLITE,
            [START + timedelta(seconds=float(s)) for s in middles],
            sat_sunlit=True,
        )
        load = np.full(duration, 40.0)
        ends = (observations["end"] - pd.Timestamp(START)).dt.total_seconds()
        imaging = np.zeros(duration, dtype=bool)
        for begin, finish in zip(starts, ends):
            imaging |= (middles >= begin) & (middles < finish)
        load += 100 * imaging
        for begin in begins:
            load += 50 * ((middles >= begin) & (middles < begin + 500))
        charge, unmet, charges = 0.9 * 60, 0.0, []
        for lit, watts in zip(track["sat_sunlit"].to_numpy(), load):
            if lit and watts <= 150 * 0.85:
                charge += (150 - watts / 0.85) * 0.65 / 0.9 / 3600
            else:
                charge -= (watts - (150 * 0.85 if lit else 0)) / 0.9 / 3600
            unmet += max(0, -charge) * 0.9
            charge = min(max(charge, 0), 60)
            charges.append(charge / 60)
        summary = result.summary.iloc[0]
        self.assertGreater(unmet, 0.1)
        self.assertAlmostEqual(summary["unmet_energy"], unmet, delta=0.15)
        np.testing.assert_allclose(
            result.states["charge"], np.array(charges)[4::5], atol=5e-3
        )
        self.assertFalse(summary["sufficient"])
        first = np.argmax(np.array(charges) < 0.5)
        self.assertAlmostEqual(
            (summary["first_below"] - pd.Timestamp(START)).total_seconds(),
            first,
            delta=10,
        )

    def test_sized_power_system(self):
        """
        Tests that a power system sized for a load powers it through each
        eclipse, discharging the battery by its depth in the first, and that it
        does not power a larger load without end.
        """
        assumptions = PowerSystem(
            efficiency=0.3,
            specific_power=60,
            specific_energy=125,
            depth_of_discharge=0.3,
            beta_angle=0,
        )
        sized = size_power_system(assumptions, 100, ORBIT, life=5)
        supply = assumptions.get_supply(sized, ORBIT)
        # the arrays also give the power that sizing requires of their area
        self.assertAlmostEqual(
            supply.array_power, sized.array_area * assumptions.irradiance * 0.3
        )

        def balance(load, orbits):
            return compute_energy_balance(
                SATELLITE,
                START,
                START + ORBIT.get_orbit_period() * orbits,
                supply,
                PowerLoads(idle=load),
                step=timedelta(seconds=10),
            ).summary.iloc[0]

        # (its eclipse is 0.5% longer than that of a sphere of the mean radius)
        self.assertAlmostEqual(balance(100, 1)["min_charge"], 0.7, delta=0.005)
        self.assertTrue(balance(98, 60)["sufficient"])
        self.assertFalse(balance(104, 60)["sufficient"])

    def test_empty_battery(self):
        """
        Tests that a supply whose battery may be discharged fully is not
        sufficient once it is empty and does not power its loads.
        """

        def balance(load):
            return compute_energy_balance(
                SATELLITE,
                START,
                START + 6 * HOUR,
                PowerSupply(array_power=200, battery_capacity=40, depth_of_discharge=1),
                PowerLoads(idle=load),
            )

        result = balance(100)
        summary = result.summary.iloc[0]
        self.assertGreater(summary["unmet_energy"], 1)
        self.assertFalse(summary["sufficient"])
        states = result.states
        # within the first step with energy that is not met
        first = states["time"][states["unmet_energy"] > 0].iloc[0]
        self.assertLess(summary["first_below"], first)
        self.assertGreater(summary["first_below"], first - pd.Timedelta(seconds=30))
        self.assertGreater(summary["time_below"], pd.Timedelta(0))
        summary = balance(40).summary.iloc[0]
        self.assertEqual(summary["unmet_energy"], 0)
        self.assertTrue(summary["sufficient"])

    def test_sized_arrays_along_the_flow(self):
        """
        Tests that a power system with arrays whose power varies with the beta
        angle powers the load for which it is sized, at the beta angle of the
        period analyzed, but not a much larger one.
        """
        orbit = CircularOrbit(altitude=500e3, inclination=50, epoch=START)
        satellite = Satellite(name="a", orbit=orbit)
        for orientation in ("horizontal", "rolling"):
            assumptions = PowerSystem(
                efficiency=0.3,
                specific_power=60,
                specific_energy=125,
                depth_of_discharge=0.3,
                orientation_factor=orientation,
            )
            sized = size_power_system(assumptions, 100, orbit, life=1)
            for days in (0, 25):
                start = START + timedelta(days=days)
                supply = assumptions.get_supply(sized, orbit, start=start)
                for load, sufficient in ((98, True), (400, False)):
                    with self.subTest(orientation=orientation, days=days, load=load):
                        result = compute_energy_balance(
                            satellite,
                            start,
                            start + timedelta(days=1),
                            supply,
                            PowerLoads(idle=load),
                        )
                        self.assertEqual(
                            result.summary["sufficient"].iloc[0], sufficient
                        )

    def test_full_battery_before_eclipse(self):
        """
        Tests that a battery that is full when an eclipse begins discharges by
        the load through all of it, whatever the step: that the power it
        cannot store just before does not count.
        """
        period = ORBIT.get_orbit_period()
        for step in (1, 7, 30, 60, 600, 7200):
            with self.subTest(step=step):
                summary = compute_energy_balance(
                    SATELLITE,
                    START,
                    START + period,
                    SUPPLY,
                    PowerLoads(idle=40),
                    step=timedelta(seconds=step),
                ).summary.iloc[0]
                eclipse = (1 - summary["sunlit_fraction"]) * period.total_seconds()
                self.assertAlmostEqual(
                    summary["min_charge"], 1 - 40 * eclipse / 3600 / 0.9 / 100
                )

    def test_threshold(self):
        """
        Tests that whether a supply is sufficient, when it is not, and for how
        long, do not depend on the step.
        """
        period = ORBIT.get_orbit_period()

        def balance(depth, step):
            return compute_energy_balance(
                SATELLITE,
                START,
                START + period,
                SUPPLY.model_copy(update={"depth_of_discharge": depth}),
                PowerLoads(idle=40),
                step=timedelta(seconds=step),
            ).summary.iloc[0]

        discharged = 1 - balance(1, 30)["min_charge"]
        self.assertGreater(discharged, 0.2)
        for step in (1, 30, 7200):
            with self.subTest(step=step):
                self.assertTrue(balance(discharged + 1e-6, step)["sufficient"])
                self.assertFalse(balance(discharged - 1e-6, step)["sufficient"])
                # half of the discharge is after half of the eclipse
                summary = balance(discharged / 2, step)
                eclipse = (1 - summary["sunlit_fraction"]) * period.total_seconds()
                below = summary["time_below"].total_seconds()
                charging = (200 - 40 / 0.85) * 0.65 / 0.9
                self.assertAlmostEqual(
                    below, eclipse / 2 * (1 + 40 / 0.9 / charging), places=1
                )
                self.assertEqual(
                    summary["first_below"].round("s"),
                    balance(discharged / 2, 10)["first_below"].round("s"),
                )

    def test_coarse_step(self):
        """
        Tests that a step that is longer than an eclipse does not miss it, nor
        the least charge of the battery through it.
        """
        observations = _periods([(1000, 1900), (9000, 9100)], instrument="camera")
        supply = PowerSupply(
            array_power=110, battery_capacity=60, depth_of_discharge=0.3
        )
        results = {
            step: compute_energy_balance(
                SATELLITE,
                START,
                START + 9 * HOUR,
                supply,
                PowerLoads(idle=40),
                observations=observations,
                step=timedelta(seconds=step),
            )
            for step in (60, 3600, 5400, 9 * 3600)
        }
        fine = results[60]
        expected = fine.summary.iloc[0]
        self.assertFalse(expected["sufficient"])
        for step, result in results.items():
            with self.subTest(step=step):
                self.assertEqual(len(result.states), 9 * 3600 // step)
                summary = result.summary.iloc[0]
                for column in ("sunlit_fraction", "min_charge", "energy"):
                    self.assertAlmostEqual(summary[column], expected[column])
                for column in ("sufficient", "first_below", "time_below"):
                    self.assertEqual(summary[column], expected[column])
                # the states are those of the fine steps, over each step
                per_step = step // 60
                for column in ("load", "sunlit"):
                    np.testing.assert_allclose(
                        result.states[column],
                        fine.states[column].to_numpy().reshape(-1, per_step).mean(1),
                    )
                ends = fine.states.iloc[per_step - 1 :: per_step]
                self.assertEqual(result.states["time"].tolist(), ends["time"].tolist())
                for column in ("charge", "unmet_energy"):
                    np.testing.assert_allclose(result.states[column], ends[column])

    def test_sunlit_fraction(self):
        """
        Tests that the time sunlit does not depend on the step.
        """
        fractions = [
            compute_energy_balance(
                SATELLITE,
                START,
                START + 5 * HOUR,
                SUPPLY,
                LOADS,
                step=timedelta(seconds=step),
            )
            .summary["sunlit_fraction"]
            .iloc[0]
            for step in (5, 60, 300)
        ]
        self.assertLess(np.ptp(fractions), 1e-4)

    def test_satellites(self):
        """
        Tests the balance of satellites with their own supplies and loads.
        """
        others = [SATELLITE, Satellite(name="b", orbit=ORBIT)]
        result = compute_energy_balance(
            others,
            START,
            START + 5 * HOUR,
            {"a": SUPPLY, "b": SUPPLY},
            {"a": LOADS, "b": PowerLoads(idle=170)},
        )
        self.assertEqual(result.summary["sufficient"].tolist(), [True, False])
        self.assertEqual(result.summary["satellite"].tolist(), ["a", "b"])
        self.assertTrue(pd.isna(result.summary["first_below"].iloc[0]))


class TestPowerSupply(unittest.TestCase):
    def test_efficiencies(self):
        """
        Tests that a battery cannot give more energy than it takes.
        """
        with self.assertRaisesRegex(ValueError, "must not exceed"):
            PowerSupply(
                array_power=1,
                battery_capacity=1,
                depth_of_discharge=1,
                eclipse_efficiency=0.95,
            )

    def test_array_power(self):
        """
        Tests that the supply gives the power of the area of its arrays at the
        end of life, at the beta angle given or that of the orbit.
        """
        orbit = CircularOrbit(altitude=500e3, inclination=50, epoch=START)
        for orientation in (0.8, "horizontal", "rolling"):
            assumptions = PowerSystem(
                efficiency=0.3,
                specific_power=60,
                specific_energy=125,
                depth_of_discharge=0.3,
                orientation_factor=orientation,
                degradation=0.02,
            )
            sized = size_power_system(assumptions, 100, orbit, life=3)

            def get_power(beta):
                factor = assumptions.get_orientation_factor(
                    beta, compute_eclipse_fraction(500e3, beta)
                )
                area = sized.array_area * assumptions.irradiance
                return area * 0.3 * factor * 0.98**3

            for beta in (0, -40, 40, 70):
                with self.subTest(orientation=orientation, beta=beta):
                    supply = assumptions.get_supply(sized, orbit, beta_angle=beta)
                    self.assertAlmostEqual(supply.array_power, get_power(beta))
            # by default, that of the orbit at its epoch, or at a start
            for days in (0, 25):
                time = START + timedelta(days=days)
                track = SATELLITE.model_copy(update={"orbit": orbit}).get_track(time)
                normal = np.cross(track.position.m, track.velocity.m_per_s)
                sun = de421["earth"].at(track.t).observe(de421["sun"]).position.m
                sine = normal @ sun / np.linalg.norm(normal) / np.linalg.norm(sun)
                supply = assumptions.get_supply(
                    sized, orbit, start=time if days else None
                )
                self.assertAlmostEqual(
                    supply.array_power / get_power(np.degrees(np.arcsin(sine))),
                    1,
                    delta=0.01,
                )

    def test_no_battery(self):
        """
        Tests that a power system sized for no load has no supply.
        """
        assumptions = PowerSystem(
            efficiency=0.3,
            specific_power=60,
            specific_energy=125,
            depth_of_discharge=0.3,
        )
        sized = size_power_system(assumptions, 0, ORBIT, life=1)
        with self.assertRaisesRegex(ValueError, "no battery"):
            assumptions.get_supply(sized, ORBIT)


if __name__ == "__main__":
    unittest.main()
