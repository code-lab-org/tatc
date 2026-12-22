"""
Unit tests for the tatc.utils.atmosphere module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import copy
import os
import tempfile
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.utils import (
    MAX_DENSITY_ALTITUDE,
    MIN_DENSITY_ALTITUDE,
    SolarActivityHistory,
    SolarCycle,
    altitude_to_pressure,
    compute_activity_index,
    compute_atmospheric_density,
    get_solar_activity,
    get_years_between,
    pressure_to_altitude,
    read_space_weather,
)
from tatc.utils.atmosphere import varies_over_time

SPACE_WEATHER_HEADER = (
    "DATE,BSRN,ND,KP1,KP2,KP3,KP4,KP5,KP6,KP7,KP8,KP_SUM,AP1,AP2,AP3,AP4,AP5,"
    + "AP6,AP7,AP8,AP_AVG,CP,C9,ISN,F10.7_OBS,F10.7_ADJ,F10.7_DATA_TYPE,"
    + "F10.7_OBS_CENTER81,F10.7_OBS_LAST81,F10.7_ADJ_CENTER81,F10.7_ADJ_LAST81"
)


def write_space_weather(path, rows):
    """
    Writes a space weather file of CelesTrak's columns with rows of the date,
    F10.7, its centered 81-day mean, Ap (or None), and the data type.
    """
    lines = [SPACE_WEATHER_HEADER]
    for date, f107, mean, ap, kind in rows:
        aps = ",".join([""] * 8 + [""]) if ap is None else ",".join([str(ap)] * 9)
        lines.append(
            f"{date},0,0,{','.join([''] * 9)},{aps},,,0,{f107},{f107},{kind},"
            + f"{mean},{mean},{mean},{mean}"
        )
    with open(path, "w", encoding="utf-8") as file:
        file.write("\n".join(lines) + "\n")


class TestAtmosphere(unittest.TestCase):
    """
    Unit tests for the tatc.utils.atmosphere module.
    """

    def test_altitude_to_pressure_at_sea_level(self):
        """
        Test that sea level (0 m) maps to standard atmospheric pressure.
        """
        self.assertAlmostEqual(altitude_to_pressure(0.0), 101325.0, delta=0.01)

    def test_altitude_to_pressure_decreases_with_altitude(self):
        """
        Test that pressure decreases monotonically with increasing
        altitude across the full valid range of the model.
        """
        altitudes = np.linspace(0, 86000, 200)
        pressures = [altitude_to_pressure(h) for h in altitudes]
        self.assertTrue(all(p1 > p2 for p1, p2 in zip(pressures, pressures[1:])))

    def test_altitude_to_pressure_matches_known_reference_values(self):
        """
        Test that pressure at several published U.S. Standard Atmosphere
        layer boundaries matches commonly cited reference values.
        """
        # (altitude in m, expected pressure in Pa, tolerance in Pa)
        references = [
            (11000.0, 22632.1, 1.0),  # tropopause
            (20000.0, 5474.9, 1.0),
            (32000.0, 868.0, 0.5),
        ]
        for altitude, expected, tolerance in references:
            with self.subTest(altitude=altitude):
                self.assertAlmostEqual(
                    altitude_to_pressure(altitude), expected, delta=tolerance
                )

    def test_altitude_to_pressure_saturates_below_sea_level(self):
        """
        Test that altitudes below sea level saturate to the sea-level
        pressure rather than extrapolating.
        """
        self.assertEqual(altitude_to_pressure(-5000.0), altitude_to_pressure(0.0))

    def test_altitude_to_pressure_saturates_above_model_top(self):
        """
        Test that altitudes above the model's 86 km upper bound saturate
        to the pressure at that bound rather than extrapolating.
        """
        self.assertEqual(altitude_to_pressure(200000.0), altitude_to_pressure(86000.0))

    def test_pressure_to_altitude_saturates_above_sea_level_pressure(self):
        """
        Test that pressures above the sea-level value saturate to sea
        level (0 m) rather than extrapolating to a negative altitude.
        """
        self.assertEqual(pressure_to_altitude(150000.0), pressure_to_altitude(101325.0))
        self.assertAlmostEqual(pressure_to_altitude(101325.0), 0.0, delta=0.01)

    def test_pressure_to_altitude_saturates_below_model_bottom_pressure(self):
        """
        Test that pressures below the model's minimum (the pressure at
        86 km) saturate to 86 km rather than extrapolating.
        """
        min_pressure = altitude_to_pressure(86000.0)
        self.assertEqual(
            pressure_to_altitude(min_pressure / 100), pressure_to_altitude(min_pressure)
        )
        self.assertAlmostEqual(pressure_to_altitude(min_pressure), 86000.0, delta=0.01)

    def test_pressure_to_altitude_inverts_altitude_to_pressure(self):
        """
        Test that pressure_to_altitude exactly inverts altitude_to_pressure
        across the full valid range, including every layer boundary.
        """
        altitudes = list(np.linspace(0, 86000, 50)) + [
            0.0,
            11000.0,
            20000.0,
            32000.0,
            47000.0,
            51000.0,
            71000.0,
            86000.0,
        ]
        for altitude in altitudes:
            with self.subTest(altitude=altitude):
                pressure = altitude_to_pressure(altitude)
                self.assertAlmostEqual(
                    pressure_to_altitude(pressure), altitude, delta=1e-6
                )

    def test_pressure_to_altitude_matches_common_science_reference_levels(self):
        """
        Test that standard atmospheric pressure levels (in hPa, converted
        to Pa) used throughout atmospheric science map to their commonly
        cited approximate altitudes.
        """
        # (pressure level in hPa, expected altitude in km, tolerance in km)
        references = [
            (100, 16.2, 0.5),  # near the tropopause
            (10, 31.1, 0.5),  # stratosphere
            (1, 47.8, 0.5),  # stratopause
        ]
        for hpa, expected_km, tolerance_km in references:
            with self.subTest(hpa=hpa):
                altitude_km = pressure_to_altitude(hpa * 100) / 1e3
                self.assertAlmostEqual(altitude_km, expected_km, delta=tolerance_km)


class TestAtmosphericDensity(unittest.TestCase):
    """
    Unit tests for the density of the thermosphere.
    """

    def test_rows_of_the_table(self):
        """
        Test that the density at an altitude of the table is its value.
        """
        self.assertAlmostEqual(compute_atmospheric_density(400e3) / 3.41451e-12, 1)
        self.assertAlmostEqual(
            compute_atmospheric_density(800e3, "low") / 2.49246e-15, 1
        )
        self.assertAlmostEqual(
            compute_atmospheric_density(200e3, "high") / 3.89472e-10, 1
        )

    def test_log_linear_interpolation(self):
        """
        Test that the density between rows (altitudes) and levels of activity
        is interpolated log-linearly: halfway, the geometric mean.
        """
        lower, upper = compute_atmospheric_density([400e3, 405e3])
        self.assertAlmostEqual(
            compute_atmospheric_density(402.5e3) / np.sqrt(lower * upper), 1
        )
        low, moderate = (
            compute_atmospheric_density(500e3, level) for level in ("low", "moderate")
        )
        self.assertAlmostEqual(
            compute_atmospheric_density(500e3, 0.25) / np.sqrt(low * moderate), 1
        )

    def test_levels_of_activity(self):
        """
        Test that the density decreases with altitude and grows with the
        activity, whose levels are indices 0, 0.5, and 1.
        """
        altitudes = np.arange(100e3, 1500e3 + 1, 25e3)
        by_level = {
            level: compute_atmospheric_density(altitudes, level)
            for level in ("low", "moderate", "high")
        }
        for level, index in (("low", 0), ("moderate", 0.5), ("high", 1)):
            np.testing.assert_allclose(
                compute_atmospheric_density(altitudes, index), by_level[level]
            )
            self.assertTrue(np.all(np.diff(by_level[level]) < 0))
        self.assertTrue(np.all(by_level["low"] < by_level["moderate"]))
        self.assertTrue(np.all(by_level["moderate"] < by_level["high"]))

    def test_outside_the_table(self):
        """
        Test that the density is NaN below the table and zero above it.
        """
        self.assertTrue(np.isnan(compute_atmospheric_density(MIN_DENSITY_ALTITUDE - 1)))
        self.assertEqual(compute_atmospheric_density(MAX_DENSITY_ALTITUDE + 1), 0)
        self.assertGreater(compute_atmospheric_density(MIN_DENSITY_ALTITUDE), 0)
        self.assertGreater(compute_atmospheric_density(MAX_DENSITY_ALTITUDE), 0)

    def test_invalid_activity(self):
        """
        Test that unknown levels, indices outside [0, 1], and solar cycles
        without times raise errors.
        """
        with self.assertRaises(ValueError):
            compute_atmospheric_density(400e3, "extreme")
        with self.assertRaises(ValueError):
            compute_atmospheric_density(400e3, 1.5)
        with self.assertRaises(ValueError):
            compute_atmospheric_density(400e3, SolarCycle())

    def test_solar_cycle(self):
        """
        Test that a solar cycle is low at its minima and high halfway
        between them, with times without time zones in UTC.
        """
        cycle = SolarCycle(minimum=datetime(2020, 1, 1, tzinfo=timezone.utc), period=10)
        year = timedelta(days=365.25)
        self.assertAlmostEqual(cycle.get_activity(cycle.minimum), 0)
        self.assertAlmostEqual(cycle.get_activity(cycle.minimum + 5 * year), 1)
        self.assertAlmostEqual(cycle.get_activity(cycle.minimum + 10 * year), 0)
        self.assertAlmostEqual(cycle.get_activity(datetime(2020, 1, 1) + 5 * year), 1)
        np.testing.assert_allclose(
            cycle.get_activity([cycle.minimum + k * 2.5 * year for k in range(3)]),
            [0, 0.5, 1],
            atol=1e-12,
        )
        self.assertEqual(
            compute_atmospheric_density(400e3, cycle, cycle.minimum + 5 * year),
            compute_atmospheric_density(400e3, "high"),
        )
        self.assertEqual(get_solar_activity(cycle, cycle.minimum), 0)

    def test_solar_cycle_strength(self):
        """
        Test that a solar cycle's strength is its index at its maxima, which
        scales its indices and its peak, and must be positive.
        """
        start = datetime(2020, 1, 1, tzinfo=timezone.utc)
        weak = SolarCycle(minimum=start, period=10, strength=0.6)
        year = timedelta(days=365.25)
        self.assertAlmostEqual(weak.get_activity(start + 5 * year), 0.6)
        self.assertAlmostEqual(
            weak.get_activity(start + 2.5 * year),
            0.6 * SolarCycle(minimum=start, period=10).get_activity(start + 2.5 * year),
        )
        self.assertAlmostEqual(weak.get_peak_activity(start, 6), 0.6)
        self.assertAlmostEqual(
            weak.get_peak_activity(start, 1), weak.get_activity(start + year)
        )
        self.assertGreater(
            compute_atmospheric_density(
                400e3, SolarCycle(strength=1.2), datetime(2025, 6, 1)
            ),
            compute_atmospheric_density(400e3, "high"),
        )
        with self.assertRaises(ValueError):
            SolarCycle(strength=0)

    def test_years_between(self):
        """
        Test that the years between times are Julian years.
        """
        start = datetime(2020, 1, 1, tzinfo=timezone.utc)
        self.assertAlmostEqual(
            get_years_between(start, start + timedelta(days=365.25)), 1
        )
        self.assertAlmostEqual(
            get_years_between(datetime(2020, 1, 1), start - timedelta(days=730.5)), -2
        )


class TestSolarActivityHistory(unittest.TestCase):
    """
    Unit tests for measured solar activity: the index of solar and
    geomagnetic indices, space weather files, and histories.
    """

    def test_activity_index(self):
        """
        Test that the index of measured indices is about those of the
        reference levels at their indices, grows with each, weighs the daily
        flux less than its mean, and is linear beyond its fit's range.
        """
        np.testing.assert_allclose(
            compute_activity_index([65, 140, 250], [65, 140, 250], [0, 15, 45]),
            [0, 0.5, 1],
            atol=0.03,
        )
        self.assertIsInstance(compute_activity_index(140, 140, 15), float)
        base = compute_activity_index(140, 140, 15)
        self.assertGreater(compute_activity_index(150, 140, 15), base)
        self.assertGreater(compute_activity_index(140, 140, 30), base)
        self.assertGreater(
            compute_activity_index(150, 150, 15) - base,
            compute_activity_index(150, 140, 15) - base,
        )
        # storms beyond the high level, a quieter Sun below the low level
        self.assertGreater(compute_activity_index(250, 250, 300), 1)
        self.assertLess(
            compute_activity_index(60, 60, 0), compute_activity_index(65, 65, 0)
        )
        beyond = compute_activity_index([450, 500, 550], [450, 500, 550], [0, 0, 0])
        self.assertAlmostEqual(beyond[2] - beyond[1], beyond[1] - beyond[0])
        self.assertGreater(beyond[1], beyond[0])

    def test_read_space_weather(self):
        """
        Test that the observed and interpolated days after the first are
        read, with the previous day's F10.7, with the daily forecasts if
        asked, and never the monthly forecasts.
        """
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "SW-All.csv")
            write_space_weather(
                path,
                [
                    ("2024-05-08", 195.0, 179.0, 5, "OBS"),
                    ("2024-05-09", 200.0, 180.0, 10, "OBS"),
                    ("2024-05-10", 210.0, 181.0, 200, "INT"),
                    ("2024-05-11", 205.0, 182.0, 150, "PRD"),
                    ("2024-06-01", 190.0, 183.0, None, "PRM"),
                ],
            )
            weather = read_space_weather(path)
            self.assertEqual(list(weather.data_type), ["OBS", "INT"])
            self.assertEqual(
                weather.index[0], datetime(2024, 5, 9, tzinfo=timezone.utc)
            )
            self.assertEqual(list(weather.ap), [10, 200])
            self.assertEqual(list(weather.f107_mean), [180, 181])
            self.assertEqual(list(weather.f107_previous), [195, 200])
            predicted = read_space_weather(path, predicted=True)
            self.assertEqual(list(predicted.data_type), ["OBS", "INT", "PRD"])
            self.assertEqual(predicted.f107_previous.iloc[-1], 210)
            history = SolarActivityHistory.from_space_weather(path)
        # from the second day, at noon, by the previous day's F10.7
        self.assertEqual(
            history.times,
            (
                datetime(2024, 5, 9, 12, tzinfo=timezone.utc),
                datetime(2024, 5, 10, 12, tzinfo=timezone.utc),
            ),
        )
        np.testing.assert_allclose(
            history.indices,
            compute_activity_index([195, 200], [180, 181], [10, 200]),
        )

    def test_space_weather_covers_start_and_end(self):
        """
        Test that a history of a space weather file runs from the noon at or
        before its start to the noon at or after its end, so that a decay
        may start at its start, and that its start and end must be aware.
        """
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "SW-All.csv")
            write_space_weather(
                path,
                [
                    (f"2024-05-{day:02d}", 150.0, 150.0, 15, "OBS")
                    for day in range(1, 11)
                ],
            )
            weather = read_space_weather(path)
        start = datetime(2024, 5, 4, tzinfo=timezone.utc)
        end = datetime(2024, 5, 7, 13, tzinfo=timezone.utc)
        history = SolarActivityHistory.from_space_weather(weather, start=start, end=end)
        self.assertEqual(
            history.times[0], datetime(2024, 5, 3, 12, tzinfo=timezone.utc)
        )
        self.assertEqual(
            history.times[-1], datetime(2024, 5, 8, 12, tzinfo=timezone.utc)
        )
        self.assertAlmostEqual(
            history.get_activity(start), compute_activity_index(150, 150, 15)
        )
        later = SolarActivityHistory.from_space_weather(
            weather, start=start + timedelta(hours=12)
        )
        self.assertEqual(later.times[0], start + timedelta(hours=12))
        with self.assertRaises(ValueError):
            SolarActivityHistory.from_space_weather(weather, start=datetime(2024, 5, 4))
        with self.assertRaises(ValueError):
            SolarActivityHistory.from_space_weather(weather, end=datetime(2024, 5, 7))
        # fewer than two days of the file
        with self.assertRaisesRegex(ValueError, "1 day"):
            SolarActivityHistory.from_space_weather(
                weather, start=datetime(2024, 5, 10, 12, tzinfo=timezone.utc)
            )

    def make_history(self, then=None):
        """
        Makes a history of four daily indices from 2024-01-01.
        """
        start = datetime(2024, 1, 1, tzinfo=timezone.utc)
        return SolarActivityHistory(
            times=[start + timedelta(days=k) for k in range(4)],
            indices=[0.2, 0.4, 1.3, 0.6],
            then=then,
        )

    def test_history(self):
        """
        Test that a history interpolates its indices, follows its activity
        after its last time, and rejects times outside it.
        """
        history = self.make_history()
        start = history.times[0]
        self.assertTrue(varies_over_time(history))
        self.assertFalse(varies_over_time("high"))
        self.assertAlmostEqual(history.get_activity(start + timedelta(hours=12)), 0.3)
        np.testing.assert_allclose(
            history.get_activity([start, start + timedelta(days=2)]), [0.2, 1.3]
        )
        np.testing.assert_allclose(history.years, np.arange(4) / 365.25)
        self.assertAlmostEqual(
            get_solar_activity(history, datetime(2024, 1, 2, tzinfo=timezone.utc)), 0.4
        )
        self.assertGreater(
            compute_atmospheric_density(400e3, history, start + timedelta(days=2)),
            compute_atmospheric_density(400e3, "high"),
        )
        with self.assertRaises(ValueError):
            history.get_activity(start - timedelta(days=1))
        with self.assertRaises(ValueError):
            history.get_activity(start + timedelta(days=4))
        with self.assertRaises(ValueError):
            get_solar_activity(history)
        later = start + timedelta(days=10)
        self.assertEqual(self.make_history("low").get_activity(later), 0)
        cycle = SolarCycle()
        self.assertAlmostEqual(
            self.make_history(cycle).get_activity(later), cycle.get_activity(later)
        )

    def test_history_equality_and_copies(self):
        """
        Test that histories of the same fields are equal and hash alike, and
        that a copy with new indices interpolates them.
        """
        first, second = self.make_history("moderate"), self.make_history("moderate")
        first.get_activity(first.times[1])  # caches its arrays
        self.assertEqual(first, second)
        self.assertEqual(hash(first), hash(second))
        self.assertNotEqual(first, self.make_history("low"))
        self.assertEqual(first, copy.deepcopy(first))
        self.assertEqual(first, SolarActivityHistory.model_validate(first.model_dump()))
        changed = first.model_copy(update={"indices": (0.5, 0.5, 0.5, 0.5)})
        self.assertAlmostEqual(changed.get_activity(first.times[1]), 0.5)
        self.assertAlmostEqual(first.get_activity(first.times[1]), 0.4)
        self.assertNotEqual(changed, first)
        self.assertEqual(hash(changed), hash(changed.model_copy(deep=True)))
        self.assertEqual(
            hash(changed),
            hash(
                self.make_history("moderate").model_copy(
                    update={"indices": (0.5, 0.5, 0.5, 0.5)}
                )
            ),
        )

    def test_history_rejects_naive_times(self):
        """
        Test that a history's times, and the times at which it is evaluated,
        must be timezone-aware.
        """
        naive = datetime(2024, 1, 2)
        with self.assertRaises(ValueError):
            SolarActivityHistory(times=[datetime(2024, 1, 1), naive], indices=[0, 1])
        history = self.make_history("moderate")
        with self.assertRaises(ValueError):
            history.get_activity(naive)
        with self.assertRaises(ValueError):
            history.get_activity([naive])
        with self.assertRaises(ValueError):
            history.get_activity(pd.date_range("2024-01-02", periods=2))
        with self.assertRaises(ValueError):
            history.get_activity(np.array([naive], dtype=object))
        with self.assertRaises(ValueError):
            history.get_activity(pd.Series([naive], dtype=object))
        np.testing.assert_allclose(
            history.get_activity(pd.date_range("2024-01-02", periods=2, tz="UTC")),
            [0.4, 1.3],
        )
        with self.assertRaises(ValueError):
            history.get_peak_activity(naive, 1)
        # numpy times are in UTC
        self.assertAlmostEqual(
            history.get_activity(np.datetime64("2024-01-02T00:00")), 0.4
        )

    def test_history_peak(self):
        """
        Test that the peak of a history is the largest of its indices within
        a duration and of the activity after it.
        """
        history = self.make_history()
        start = history.times[0]
        day = 1 / 365.25
        self.assertAlmostEqual(history.get_peak_activity(start, 1.5 * day), 0.85)
        self.assertAlmostEqual(history.get_peak_activity(start, 3 * day), 1.3)
        self.assertAlmostEqual(
            history.get_peak_activity(start + timedelta(days=2.5), 0.5 * day), 0.95
        )
        with self.assertRaises(ValueError):
            history.get_peak_activity(start, 10 * day)
        self.assertEqual(self.make_history("high").get_peak_activity(start, 1.0), 1.3)
        self.assertEqual(
            self.make_history(0.9).get_peak_activity(start + timedelta(days=5), 1.0),
            0.9,
        )
        cycle = SolarCycle()
        self.assertEqual(self.make_history(cycle).get_peak_activity(start, 6.0), 1.3)
        self.assertEqual(self.make_history(cycle).get_peak_activity(start, 12.0), 1.3)
        # durations must not be negative
        with self.assertRaises(ValueError):
            history.get_peak_activity(start + timedelta(days=2), -day)
        with self.assertRaises(ValueError):
            cycle.get_peak_activity(start, -1.0)

    def test_invalid_history(self):
        """
        Test that histories without increasing times, an index at each time,
        finite indices, or a valid activity after them raise errors.
        """
        start = datetime(2024, 1, 1, tzinfo=timezone.utc)
        with self.assertRaises(ValueError):
            SolarActivityHistory(times=[start, start], indices=[0, 1])
        with self.assertRaises(ValueError):
            SolarActivityHistory(times=[start, start + timedelta(days=1)], indices=[0])
        with self.assertRaises(ValueError):
            SolarActivityHistory(
                times=[start, start + timedelta(days=1)], indices=[0, np.nan]
            )
        with self.assertRaises(ValueError):
            SolarActivityHistory(
                times=[start, start + timedelta(days=1)], indices=[0, 1], then=1.5
            )

    def test_history_differs_from_others(self):
        """
        Test that a history equals itself but not an object of another type.
        """
        history = self.make_history("moderate")
        self.assertIn(history, [history])
        self.assertTrue(history == history)  # pylint: disable=comparison-with-itself
        self.assertNotEqual(history, "moderate")
