"""
Unit tests for the sizing of power systems of the tatc.sizing module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
import warnings
from datetime import datetime, time, timedelta, timezone
from zoneinfo import ZoneInfo

import numpy as np
from pydantic import ValidationError

from tatc.analysis import collect_orbit_track
from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import (
    CircularOrbit,
    KeplerianOrbit,
    Satellite,
    SunSynchronousOrbit,
)
from tatc.constants import de421, timescale
from tatc.sizing import (
    SOLAR_IRRADIANCE,
    OrbitError,
    PowerSystem,
    compute_beta_angle_range,
    compute_eclipse_fraction,
    compute_longest_eclipse_fraction,
    compute_orientation_factor,
    size_power_system,
)
from tatc.sizing.power import (
    _compute_beta_angle,
    _compute_beta_angles,
    _get_sun_directions,
)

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

    def test_beta_angle_of_time_zone(self):
        """
        Tests that the beta angle at a time in the time zone of the epoch,
        whose clocks change between them, is that at the time in UTC.
        """
        zone = ZoneInfo("America/New_York")
        orbit = CircularOrbit(
            altitude=500e3, inclination=50, epoch=datetime(2025, 3, 8, tzinfo=zone)
        )
        time = datetime(2025, 3, 10, tzinfo=zone)
        self.assertAlmostEqual(
            _compute_beta_angle(orbit, time),
            _compute_beta_angle(orbit, time.astimezone(timezone.utc)),
            places=9,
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

    def test_eclipse_errors(self):
        """
        Tests that an altitude below the surface and a beta angle beyond 90
        degrees raise errors.
        """
        for altitude, beta in ((-1, 0), ([500e3, -1], 0), (500e3, 91), (500e3, -120)):
            with self.assertRaises(ValueError):
                compute_eclipse_fraction(altitude, beta)
        self.assertEqual(
            compute_eclipse_fraction(500e3, -30), compute_eclipse_fraction(500e3, 30)
        )

    def test_beta_angle_passes_zero(self):
        """
        Tests that the least beta angle is 0 for an orbit whose plane the sun
        passes through between the days sampled.
        """
        orbit = CircularOrbit(altitude=500e3, inclination=51.6, epoch=EPOCH)
        least, greatest = compute_beta_angle_range(orbit, 1)
        self.assertEqual(least, 0)
        self.assertGreater(greatest, 70)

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
        least, greatest = compute_beta_angle_range(morning, 5)
        self.assertLess(least, greatest)
        self.assertEqual(fraction, compute_eclipse_fraction(330e3, least))
        self.assertGreater(compute_beta_angle_range(dawn, 5)[0], greatest)
        self.assertGreater(fraction, compute_longest_eclipse_fraction(dawn, 5))
        self.assertLessEqual(fraction, compute_eclipse_fraction(330e3, 0))
        self.assertGreater(fraction, 0.9 * compute_eclipse_fraction(330e3, 0))
        self.assertEqual(
            compute_longest_eclipse_fraction(morning, 0.1),
            compute_longest_eclipse_fraction(morning, 1),
        )
        # a naive start is in UTC (deprecated)
        with self.assertWarnsRegex(DeprecationWarning, "naive datetime as the start"):
            naive = compute_longest_eclipse_fraction(
                morning, 1, start=EPOCH.replace(tzinfo=None)
            )
        self.assertEqual(naive, compute_longest_eclipse_fraction(morning, 1))
        # beyond the range of an ephemeris
        late = SunSynchronousOrbit(
            altitude=330e3,
            equator_crossing_time=time(10),
            epoch=datetime(2060, 1, 1, tzinfo=timezone.utc),
        )
        self.assertAlmostEqual(
            compute_longest_eclipse_fraction(late, 5), fraction, places=2
        )


class TestEccentricOrbits(unittest.TestCase):
    """
    Unit tests for the warning of the eclipses of eccentric orbits.
    """

    def test_warning(self):
        """
        Tests that the eclipses of an orbit that is not near-circular, and the
        power system sized for them, give a warning, but not a near-circular
        one's.
        """

        def orbit(eccentricity):
            return KeplerianOrbit(
                semimajor_axis=24400e3,
                eccentricity=eccentricity,
                inclination=7,
                epoch=EPOCH,
            )

        for function in (
            lambda o: compute_longest_eclipse_fraction(o, 1),
            lambda o: size_power_system(POWER_SYSTEM, 100, o, 1),
        ):
            with self.assertWarnsRegex(UserWarning, "eccentricity of 0.72"):
                function(orbit(0.72))
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                function(orbit(0.001))


class TestSizePowerSystem(unittest.TestCase):
    """
    Tests the sizing of power systems.
    """

    def test_orientation_factor(self):
        """
        Tests that the factors of arrays along the flow are their means over
        the arc in daylight: `cos(beta) |cos(theta)|` fixed in the local
        horizontal plane, `sqrt(1 - cos(beta) ** 2 sin(theta) ** 2)` rolled
        to face the sun, both `2 / pi` at a beta angle of 0 without eclipse.
        """
        theta = np.linspace(-math.pi, math.pi, 200001)
        for beta in (0, 20, 40):
            cosine = math.cos(math.radians(beta))
            for fraction in (0, 0.3, 0.4):
                # the eclipse is the arc about the anti-solar point
                daylight = theta[np.abs(theta) <= math.pi * (1 - fraction)]
                self.assertAlmostEqual(
                    compute_orientation_factor("horizontal", beta, fraction),
                    np.mean(cosine * np.abs(np.cos(daylight))),
                    places=4,
                )
                self.assertAlmostEqual(
                    compute_orientation_factor("rolling", beta, fraction),
                    np.mean(np.sqrt(1 - (cosine * np.sin(daylight)) ** 2)),
                    places=4,
                )
        for orientation in ("horizontal", "rolling"):
            self.assertAlmostEqual(
                compute_orientation_factor(orientation, 0, 0), 2 / math.pi
            )
            self.assertAlmostEqual(
                compute_orientation_factor(orientation, 0, 0.4),
                (2 - math.sin(0.4 * math.pi)) / (0.6 * math.pi),
            )
        self.assertEqual(compute_orientation_factor("horizontal", 90, 0), 0)
        self.assertAlmostEqual(compute_orientation_factor("rolling", 90, 0), 1)
        np.testing.assert_allclose(
            compute_orientation_factor("rolling", [0, 90], [0.4, 0]),
            [(2 - math.sin(0.4 * math.pi)) / (0.6 * math.pi), 1],
        )
        with self.assertRaises(ValueError):
            compute_orientation_factor("fixed", 0, 0)
        # a power system's factor at a beta angle and its eclipse
        fraction = compute_eclipse_fraction(330e3, 20)
        for orientation in ("horizontal", "rolling"):
            system = POWER_SYSTEM.model_copy(update={"orientation_factor": orientation})
            self.assertAlmostEqual(
                system.get_area_per_power(330e3, 20, 1)
                / POWER_SYSTEM.get_area_per_power(330e3, 20, 1),
                1 / compute_orientation_factor(orientation, 20, fraction),
            )

    def test_worst_beta_angle(self):
        """
        Tests that the arrays are sized at the beta angle where they need the
        largest area per watt: the least for arrays of a fixed factor or
        rolled to face the sun, and for arrays fixed in the local horizontal
        plane the greatest of a morning sun-synchronous orbit, whose battery
        is still sized for the longest eclipse.
        """
        morning = SunSynchronousOrbit(
            altitude=330e3, equator_crossing_time=time(10), epoch=EPOCH
        )
        least, greatest = compute_beta_angle_range(morning, 5)
        horizontal = POWER_SYSTEM.model_copy(
            update={"orientation_factor": "horizontal"}
        )
        rolling = POWER_SYSTEM.model_copy(update={"orientation_factor": "rolling"})
        for system, beta in (
            (POWER_SYSTEM, least),
            (rolling, least),
            (horizontal, greatest),
        ):
            self.assertAlmostEqual(
                system.get_worst_beta_angle(330e3, (least, greatest), 5), beta
            )
            sized = size_power_system(system, 1000, morning, 5)
            self.assertAlmostEqual(sized.beta_angle, beta)
            self.assertEqual(
                sized.eclipse_fraction, compute_longest_eclipse_fraction(morning, 5)
            )
            self.assertAlmostEqual(
                sized.array_area, 1000 * system.get_area_per_power(330e3, beta, 5)
            )
        # horizontal arrays need more area than rolled ones
        self.assertGreater(
            size_power_system(horizontal, 1000, morning, 5).array_area,
            1.2 * size_power_system(rolling, 1000, morning, 5).array_area,
        )
        # the worst of a range is its largest area per watt
        angles = np.linspace(0, 60, 241)
        areas = horizontal.get_area_per_power(330e3, angles, 5)
        self.assertAlmostEqual(
            horizontal.get_worst_beta_angle(330e3, (0, 60), 5),
            angles[np.argmax(areas)],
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
        system = POWER_SYSTEM.model_copy(update={"beta_angle": 0})
        fraction = compute_eclipse_fraction(500e3, 0)
        sized = size_power_system(system, 1000, orbit, 5)
        array_power = POWER_SYSTEM.get_array_power(1000, fraction)
        self.assertAlmostEqual(sized.array_area, array_power / (SOLAR_IRRADIANCE * 0.3))
        self.assertAlmostEqual(sized.array_mass, array_power / 60)
        self.assertAlmostEqual(
            sized.battery_capacity, 1000 * fraction * period / 3600 / 0.9
        )
        self.assertAlmostEqual(sized.battery_mass, sized.battery_capacity / 125)
        self.assertAlmostEqual(sized.mass, sized.array_mass + sized.battery_mass)
        self.assertEqual(sized.load, 1000)
        self.assertEqual(sized.eclipse_fraction, fraction)
        self.assertEqual(sized.beta_angle, 0)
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
        # without its own beta angle, the range of the life, whose least has
        # the longest eclipse
        beta_angles = compute_beta_angle_range(orbit, 5)
        self.assertEqual(POWER_SYSTEM.get_beta_angles(orbit, 5), beta_angles)
        self.assertEqual(system.get_beta_angles(orbit, 5), (0, 0))
        ranged = POWER_SYSTEM.model_copy(update={"beta_angle": (10, 30)})
        self.assertEqual(ranged.get_beta_angles(orbit, 5), (10, 30))
        self.assertEqual(
            size_power_system(POWER_SYSTEM, 1000, orbit, 5).eclipse_fraction,
            compute_longest_eclipse_fraction(orbit, 5),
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
        for factor in (-0.5, 0, 1.5, math.nan):
            with self.assertRaises(ValidationError):
                PowerSystem(
                    **{**POWER_SYSTEM.model_dump(), "orientation_factor": factor}
                )
        for beta_angle in (-10, 95, (30, 10), (0, 91)):
            with self.assertRaises(ValidationError):
                PowerSystem(**{**POWER_SYSTEM.model_dump(), "beta_angle": beta_angle})
        # arrays fixed in the local horizontal plane collect no power with
        # the sun normal to the orbit
        horizontal = POWER_SYSTEM.model_copy(
            update={"orientation_factor": "horizontal", "beta_angle": (0, 90)}
        )
        with self.assertRaisesRegex(OrbitError, "no power"):
            size_power_system(horizontal, 1000, orbit, 5)


if __name__ == "__main__":
    unittest.main()
