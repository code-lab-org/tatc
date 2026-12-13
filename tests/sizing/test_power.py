"""
Unit tests for the sizing of power systems of the tatc.sizing module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, time, timedelta, timezone

import numpy as np
from pydantic import ValidationError

from tatc.analysis import collect_orbit_track
from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import CircularOrbit, Satellite, SunSynchronousOrbit
from tatc.constants import de421, timescale
from tatc.sizing import (
    SOLAR_IRRADIANCE,
    PowerSystem,
    compute_eclipse_fraction,
    compute_flow_aligned_orientation,
    compute_longest_eclipse_fraction,
    size_power_system,
)
from tatc.sizing.power import _compute_beta_angles, _get_sun_directions

EPOCH = datetime(2027, 1, 1, tzinfo=timezone.utc)
POWER_SYSTEM = PowerSystem(
    efficiency=0.3, specific_power=60, specific_energy=125, depth_of_discharge=1
)


class TestEclipse(unittest.TestCase):
    """
    Tests the fractions of orbits in eclipse.
    """

    def test_eclipse_fraction(self):
        """
        Tests that the eclipse of an orbit at a beta angle of 0 is the arc
        of the Earth's shadow, which shrinks to none at the angle at which
        the orbit leaves the shadow.
        """
        altitude = 330e3
        radius = EARTH_MEAN_RADIUS + altitude
        self.assertAlmostEqual(
            compute_eclipse_fraction(altitude, 0),
            math.acos(math.sqrt(radius**2 - EARTH_MEAN_RADIUS**2) / radius) / math.pi,
        )
        limit = math.degrees(math.asin(EARTH_MEAN_RADIUS / radius))
        fractions = compute_eclipse_fraction(altitude, [-30, 30, limit - 1e-6, 80])
        self.assertAlmostEqual(fractions[0], fractions[1])
        self.assertLess(fractions[1], compute_eclipse_fraction(altitude, 0))
        self.assertAlmostEqual(fractions[2], 0, places=2)
        self.assertEqual(fractions[3], 0)
        self.assertGreater(
            compute_eclipse_fraction(220e3, 0), compute_eclipse_fraction(420e3, 0)
        )

    def test_beta_angles(self):
        """
        Tests that the beta angles of an orbit, whose node drifts by J2,
        agree with those of its propagated track.
        """
        orbit = CircularOrbit(
            altitude=500e3,
            inclination=51.6,
            right_ascension_ascending_node=40,
            epoch=EPOCH,
        )
        days = [0, 30, 90, 180]
        track = collect_orbit_track(
            Satellite(name="satellite", orbit=orbit),
            [EPOCH + timedelta(days=day) for day in days],
            solar_beta=True,
        )
        beta = _compute_beta_angles(
            float(orbit.get_semimajor_axis()),
            0.0,
            51.6,
            40.0,
            EPOCH,
            EPOCH,
            0.5,
        )
        np.testing.assert_allclose(beta[days], track.solar_beta, atol=1)

    def test_sun_directions(self):
        """
        Tests that the low-precision directions of the sun agree with those
        of the ephemeris within 0.01 degrees, plus the precession of the
        mean equinox of date from J2000 (about 0.014 degrees a year).
        """
        days = 400
        directions = _get_sun_directions(EPOCH, days)
        t = timescale.from_datetimes(
            [EPOCH + timedelta(days=day) for day in range(days + 1)]
        )
        sun = de421["earth"].at(t).observe(de421["sun"]).position.m
        sun = sun / np.linalg.norm(sun, axis=0)
        angles = np.degrees(np.arccos(np.clip(np.sum(directions * sun, axis=0), -1, 1)))
        self.assertLess(np.max(angles), 0.01 + 0.014 * 28)

    def test_longest_eclipse(self):
        """
        Tests that the longest eclipse of an orbit over a life is that at its
        least beta angle, over a year at least, and that a dawn-dusk orbit
        has shorter eclipses than a morning orbit.
        """
        morning = SunSynchronousOrbit(
            altitude=330e3, equator_crossing_time=time(10), epoch=EPOCH
        )
        dawn = SunSynchronousOrbit(
            altitude=330e3, equator_crossing_time=time(6), epoch=EPOCH
        )
        fraction = compute_longest_eclipse_fraction(morning, 5)
        self.assertGreater(fraction, compute_longest_eclipse_fraction(dawn, 5))
        self.assertLessEqual(fraction, compute_eclipse_fraction(330e3, 0))
        self.assertGreater(fraction, 0.9 * compute_eclipse_fraction(330e3, 0))
        self.assertEqual(
            compute_longest_eclipse_fraction(morning, 0.1),
            compute_longest_eclipse_fraction(morning, 1),
        )
        # a naive start is in UTC
        self.assertEqual(
            compute_longest_eclipse_fraction(
                morning, 1, start=EPOCH.replace(tzinfo=None)
            ),
            compute_longest_eclipse_fraction(morning, 1),
        )
        # beyond the range of an ephemeris
        late = SunSynchronousOrbit(
            altitude=330e3,
            equator_crossing_time=time(10),
            epoch=datetime(2060, 1, 1, tzinfo=timezone.utc),
        )
        self.assertAlmostEqual(
            compute_longest_eclipse_fraction(late, 5), fraction, places=2
        )


class TestSizePowerSystem(unittest.TestCase):
    """
    Tests the sizing of power systems.
    """

    def test_flow_aligned_orientation(self):
        """
        Tests that the factor of arrays along the flow is the mean of
        `|cos(theta)|` over the arc in daylight, `2 / pi` without eclipse.
        """
        self.assertAlmostEqual(compute_flow_aligned_orientation(0), 2 / math.pi)
        for fraction in (0.3, 0.4):
            theta = np.linspace(-math.pi, math.pi, 200001)
            # the eclipse is the arc about the anti-solar point
            daylight = np.abs(theta) < math.pi * (1 - fraction)
            self.assertAlmostEqual(
                compute_flow_aligned_orientation(fraction),
                np.mean(np.abs(np.cos(theta[daylight]))),
                places=4,
            )
        self.assertLess(compute_flow_aligned_orientation(0.4), 2 / math.pi)
        system = POWER_SYSTEM.model_copy(update={"orientation_factor": "flow-aligned"})
        self.assertAlmostEqual(
            system.get_area_per_power(0.4, 1) / POWER_SYSTEM.get_area_per_power(0.4, 1),
            1 / compute_flow_aligned_orientation(0.4),
        )

    def test_array_power(self):
        """
        Tests that the arrays give the load in daylight over the efficiency
        of that path, and the load in eclipse over that of the battery's.
        """
        self.assertAlmostEqual(POWER_SYSTEM.get_array_power(100, 0), 100 / 0.85)
        self.assertAlmostEqual(
            POWER_SYSTEM.get_array_power(100, 0.4),
            100 * (0.4 / 0.65 + 0.6 / 0.85) / 0.6,
        )

    def test_size_power_system(self):
        """
        Tests the areas and masses of the arrays and battery.
        """
        orbit = CircularOrbit(altitude=500e3, inclination=51.6, epoch=EPOCH)
        period = orbit.get_orbit_period().total_seconds()
        system = POWER_SYSTEM.model_copy(update={"eclipse_fraction": 0.4})
        sized = size_power_system(system, 1000, orbit, 5)
        array_power = POWER_SYSTEM.get_array_power(1000, 0.4)
        self.assertAlmostEqual(sized.array_area, array_power / (SOLAR_IRRADIANCE * 0.3))
        self.assertAlmostEqual(sized.array_mass, array_power / 60)
        self.assertAlmostEqual(sized.battery_capacity, 1000 * 0.4 * period / 3600 / 0.9)
        self.assertAlmostEqual(sized.battery_mass, sized.battery_capacity / 125)
        self.assertAlmostEqual(sized.mass, sized.array_mass + sized.battery_mass)
        self.assertEqual(sized.load, 1000)
        self.assertEqual(sized.distribution_mass, 0)
        # fixed arrays and their degradation need more area, as does a
        # shallower discharge more capacity, and regulation and distribution
        # add their mass
        fixed = system.model_copy(
            update={
                "orientation_factor": 0.6,
                "degradation": 0.02,
                "depth_of_discharge": 0.5,
                "fixed_mass": 20,
                "distribution_specific_mass": 0.01,
            }
        )
        other = size_power_system(fixed, 1000, orbit, 5)
        self.assertAlmostEqual(other.array_area / sized.array_area, 1 / (0.6 * 0.98**5))
        self.assertAlmostEqual(other.battery_capacity / sized.battery_capacity, 2)
        self.assertAlmostEqual(other.distribution_mass, 30)
        self.assertAlmostEqual(other.mass, other.array_mass + other.battery_mass + 30)
        # without its own fraction, the longest eclipse of the life
        longest = compute_longest_eclipse_fraction(orbit, 5)
        self.assertEqual(POWER_SYSTEM.get_eclipse_fraction(orbit, 5), longest)
        self.assertEqual(system.get_eclipse_fraction(orbit, 5), 0.4)
        self.assertEqual(
            size_power_system(POWER_SYSTEM, 1000, orbit, 5).eclipse_fraction, longest
        )

    def test_errors(self):
        """
        Tests that a power system needs a load that is not negative, and
        positive values.
        """
        orbit = CircularOrbit(altitude=500e3, inclination=51.6, epoch=EPOCH)
        with self.assertRaises(ValueError):
            size_power_system(POWER_SYSTEM, -1, orbit, 5)
        with self.assertRaises(ValidationError):
            PowerSystem(efficiency=1.2, specific_power=60, specific_energy=125)
        with self.assertRaises(ValidationError):
            PowerSystem(efficiency=0.3, specific_power=60, depth_of_discharge=1)
        with self.assertRaises(ValidationError):
            PowerSystem(efficiency=0.3, specific_power=60, specific_energy=125)
        with self.assertRaises(ValidationError):
            PowerSystem(
                efficiency=0.3,
                specific_power=60,
                specific_energy=125,
                depth_of_discharge=1,
                orientation_factor="fixed",
            )


if __name__ == "__main__":
    unittest.main()
