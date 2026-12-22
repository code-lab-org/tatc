"""
Unit tests for the tatc.utils.orbital module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np

from tatc import constants
from tatc.utils import (
    compute_argument_of_latitude,
    mean_anomaly_to_true_anomaly,
    true_anomaly_to_mean_anomaly,
)
from tatc.utils.orbital import (
    compute_apoapsis_radius,
    compute_ground_inertial_velocity,
    compute_ground_surface_velocity,
    compute_j2_aop_rate,
    compute_j2_mean_motion_rate,
    compute_j2_raan_rate,
    compute_orbit_inertial_velocity,
    mean_motion_to_semimajor_axis,
    semimajor_axis_to_mean_motion,
    semimajor_axis_to_orbit_period,
)


class TestOrbital(unittest.TestCase):  # pylint: disable=too-many-public-methods
    """
    Unit tests for the tatc.utils.orbital module.
    """

    def test_compute_orbit_inertial_velocity_iss(self):
        """
        Test against the commonly cited ISS orbital speed of
        approximately 7.66 km/s at its typical ~408 km altitude
        (per NASA ISS fact sheets).
        """
        self.assertAlmostEqual(compute_orbit_inertial_velocity(408000), 7660, delta=10)

    def test_compute_orbit_inertial_velocity_geo(self):
        """
        Test against the well-known geostationary orbital speed of
        approximately 3.07 km/s at ~35,786 km altitude.
        """
        self.assertAlmostEqual(compute_orbit_inertial_velocity(35786000), 3075, delta=5)

    def test_compute_orbit_inertial_velocity_surface(self):
        """
        Test against the classic "first cosmic velocity" of
        approximately 7.9 km/s for a circular orbit at the Earth's
        surface (zero altitude).
        """
        self.assertAlmostEqual(compute_orbit_inertial_velocity(0), 7910, delta=5)

    def test_compute_ground_inertial_velocity_matches_orbit_at_same_radius(self):
        """
        Test that the ground point velocity equals the orbital velocity
        exactly when projected to the satellite's own altitude (the
        projected point coincides with the satellite).
        """
        self.assertAlmostEqual(
            compute_ground_inertial_velocity(408000, 408000),
            compute_orbit_inertial_velocity(408000),
            delta=1e-9,
        )

    def test_compute_ground_inertial_velocity_increases_with_elevation(self):
        """
        Test that, for a fixed altitude, the ground point velocity
        increases monotonically with elevation.
        """
        velocities = [
            compute_ground_inertial_velocity(408000, elevation)
            for elevation in (-1000, 0, 100000, 300000, 408000)
        ]
        self.assertEqual(velocities, sorted(velocities))

    def test_compute_ground_surface_velocity_equatorial_orbit_at_equator(self):
        """
        Test that an equatorial orbit's ground track, which moves purely
        eastward, has its ground-relative speed reduced by exactly Earth's
        eastward rotation speed at the equator.
        """
        v_inertial = compute_ground_inertial_velocity(408000, 0)
        v_earth_equator = (
            2 * np.pi / constants.EARTH_SIDEREAL_DAY_S * constants.EARTH_MEAN_RADIUS
        )
        self.assertAlmostEqual(
            compute_ground_surface_velocity(408000, 0, 0, 0),
            v_inertial - v_earth_equator,
            delta=1.0,
        )

    def test_compute_ground_surface_velocity_polar_orbit_at_equator(self):
        """
        Test that a polar orbit's ground track, which moves purely
        northward as it crosses the equator, combines with Earth's
        (perpendicular) eastward rotation speed in quadrature rather than
        by simple addition or subtraction.
        """
        v_inertial = compute_ground_inertial_velocity(408000, 0)
        v_earth_equator = (
            2 * np.pi / constants.EARTH_SIDEREAL_DAY_S * constants.EARTH_MEAN_RADIUS
        )
        self.assertAlmostEqual(
            compute_ground_surface_velocity(408000, 0, 90, 0),
            (v_inertial**2 + v_earth_equator**2) ** 0.5,
            delta=1.0,
        )

    def test_compute_ground_surface_velocity_landsat(self):
        """
        Test against the commonly cited Landsat ground track velocity of
        approximately 6.75 km/s (per USGS Landsat documentation), using
        Landsat's published altitude (705 km) and inclination (98.2
        degrees, sun-synchronous).
        """
        self.assertAlmostEqual(
            compute_ground_surface_velocity(705000, 0, 98.2, 0), 6750, delta=100
        )

    def test_semimajor_axis_to_mean_motion_geo(self):
        """
        Test against the geostationary mean motion: 360 degrees per
        sidereal day, at the well-known geostationary geocentric
        semimajor axis of approximately 42,164 km.
        """
        self.assertAlmostEqual(
            semimajor_axis_to_mean_motion(42164000),
            360 / constants.EARTH_SIDEREAL_DAY_S,
            delta=1e-6,
        )

    def test_semimajor_axis_to_mean_motion_inverts_mean_motion_to_semimajor_axis(
        self,
    ):
        """
        Test that semimajor_axis_to_mean_motion is the exact inverse of
        mean_motion_to_semimajor_axis across a range of orbit altitudes.
        """
        for semimajor_axis in (6779008, 7076008, 8071008, 42164000):
            mean_motion = semimajor_axis_to_mean_motion(semimajor_axis)
            self.assertAlmostEqual(
                mean_motion_to_semimajor_axis(mean_motion),
                semimajor_axis,
                delta=1e-3,
            )

    def test_semimajor_axis_to_orbit_period_geo(self):
        """
        Test against the geostationary orbital period, which by
        definition equals Earth's sidereal rotation period, at the
        well-known geostationary geocentric semimajor axis of
        approximately 42,164 km.
        """
        self.assertAlmostEqual(
            semimajor_axis_to_orbit_period(42164000),
            constants.EARTH_SIDEREAL_DAY_S,
            delta=1.0,
        )

    def test_integer_inputs_match_float_inputs(self):
        """
        Test that integer inputs, which could overflow in integer arithmetic
        (for example, the cube of a semimajor axis), give the same results
        as float inputs.
        """
        for function, args in [
            (semimajor_axis_to_mean_motion, (42164000,)),
            (semimajor_axis_to_orbit_period, (7000000,)),
            (compute_j2_raan_rate, (7000000, 98, 0)),
            (compute_j2_aop_rate, (7000000, 98, 0)),
            (compute_j2_mean_motion_rate, (7000000, 98, 0)),
            (compute_apoapsis_radius, (7000000, 0)),
            (compute_orbit_inertial_velocity, (500000,)),
        ]:
            with self.subTest(function=function.__name__):
                self.assertEqual(
                    function(*args), function(*(float(arg) for arg in args))
                )

    def test_semimajor_axis_to_orbit_period_iss(self):
        """
        Test against the commonly cited ISS orbital period of
        approximately 92.68 minutes, at its typical ~408 km altitude.
        """
        self.assertAlmostEqual(
            semimajor_axis_to_orbit_period(constants.EARTH_MEAN_RADIUS + 408000),
            92.68 * 60,
            delta=30,
        )

    def test_compute_apoapsis_radius_molniya_orbit(self):
        """
        Test against the published classic Molniya orbit: a semimajor axis
        of approximately 26,600 km and eccentricity of approximately 0.74
        yields an apogee altitude of approximately 40,000 km.

        See: https://en.wikipedia.org/wiki/Molniya_orbit
        """
        apogee_altitude = (
            compute_apoapsis_radius(26600000, 0.74) - constants.EARTH_MEAN_RADIUS
        )
        self.assertAlmostEqual(apogee_altitude, 40000000, delta=500000)

    def test_compute_j2_raan_rate_sun_synchronous(self):
        """
        Test against the sun-synchronous condition: at Landsat/Terra/Aqua's
        published altitude (705 km) and inclination (98.2 degrees), the
        RAAN precession rate should match the Earth's mean motion around
        the Sun (360 degrees per 365.2422-day year) -- this is exactly why
        that inclination was chosen for those missions. The altitude is
        above the equatorial radius, to which J2 is normalized (with the
        mean radius, the rate would be about 0.3% slower).
        """
        semimajor_axis = constants.EARTH_EQUATORIAL_RADIUS + 705000
        sun_synchronous_rate = 360 / 365.2422 / 86400
        self.assertAlmostEqual(
            compute_j2_raan_rate(semimajor_axis, 98.2, 0) / sun_synchronous_rate,
            1,
            delta=0.0015,
        )

    def test_compute_j2_raan_rate_zero_for_polar_orbit(self):
        """
        Test that a polar orbit (inclination = 90 degrees) has zero RAAN
        precession rate.
        """
        semimajor_axis = constants.EARTH_MEAN_RADIUS + 705000
        self.assertAlmostEqual(
            compute_j2_raan_rate(semimajor_axis, 90, 0), 0.0, delta=1e-15
        )

    def test_compute_j2_raan_rate_sign_by_inclination(self):
        """
        Test that the RAAN precession rate is negative (westward
        regression) for prograde orbits and positive for retrograde
        orbits.
        """
        semimajor_axis = constants.EARTH_MEAN_RADIUS + 705000
        self.assertLess(compute_j2_raan_rate(semimajor_axis, 51.6, 0), 0.0)
        self.assertGreater(compute_j2_raan_rate(semimajor_axis, 98.2, 0), 0.0)

    def test_compute_j2_raan_rate_increases_with_eccentricity(self):
        """
        Test that the magnitude of the RAAN precession rate increases
        monotonically with eccentricity, for a fixed semimajor axis and
        inclination.
        """
        semimajor_axis = constants.EARTH_MEAN_RADIUS + 705000
        magnitudes = [
            abs(compute_j2_raan_rate(semimajor_axis, 51.6, eccentricity))
            for eccentricity in (0, 0.1, 0.3, 0.5)
        ]
        self.assertEqual(magnitudes, sorted(magnitudes))

    def test_compute_j2_aop_rate_zero_at_critical_inclination(self):
        """
        Test against the well-known critical inclination (~63.43 degrees,
        arccos(1/sqrt(5))) at which the argument of periapsis rate is
        exactly zero -- the reason Molniya-type orbits use this
        inclination to keep their periapsis location "frozen".
        """
        critical_inclination = np.degrees(np.arccos(1 / np.sqrt(5)))
        semimajor_axis = 26600000
        self.assertAlmostEqual(
            compute_j2_aop_rate(semimajor_axis, critical_inclination, 0.74),
            0.0,
            delta=1e-15,
        )

    def test_compute_j2_aop_rate_sign_by_inclination(self):
        """
        Test that the argument of periapsis rate is positive below the
        critical inclination (~63.43 degrees) and negative above it.
        """
        semimajor_axis = constants.EARTH_MEAN_RADIUS + 705000
        self.assertGreater(compute_j2_aop_rate(semimajor_axis, 45, 0), 0.0)
        self.assertLess(compute_j2_aop_rate(semimajor_axis, 90, 0), 0.0)

    def test_compute_j2_mean_motion_rate_at_critical_inclination(self):
        """
        Test the correction to the mean anomaly's rate of advance of a
        Molniya orbit (critical inclination, where compute_j2_aop_rate is
        zero but this correction is not) against the secular rate of
        Vallado (Fundamentals of Astrodynamics and Applications, eq. 9-41):
        3/4 n J2 (R / p)^2 sqrt(1 - e^2) (3 cos^2 i - 1), with R the
        equatorial radius to which J2 is normalized.
        """
        semimajor_axis, eccentricity = 26600000, 0.74
        # at the critical inclination, cos^2 i = 1/5
        critical_inclination = np.degrees(np.arccos(1 / np.sqrt(5)))
        semilatus_rectum = semimajor_axis * (1 - eccentricity**2)
        mean_motion = np.degrees(np.sqrt(3.986004418e14 / semimajor_axis**3))
        expected = (
            3
            / 4
            * mean_motion
            * 1.0826261738504e-3
            * (6378137.0 / semilatus_rectum) ** 2
            * np.sqrt(1 - eccentricity**2)
            * (3 / 5 - 1)
        )
        self.assertAlmostEqual(
            compute_j2_mean_motion_rate(
                semimajor_axis, critical_inclination, eccentricity
            )
            / expected,
            1,
            delta=1e-9,
        )

    def test_compute_j2_mean_motion_rate_zero_crossing(self):
        """
        Test that the correction vanishes at its own zero-crossing
        inclination (~54.74 degrees, arccos(1/sqrt(3)), where
        3*cos^2(inclination) - 1 = 0) -- a different inclination than
        compute_j2_aop_rate's zero crossing, confirming this is a
        genuinely distinct correction term.
        """
        zero_crossing_inclination = np.degrees(np.arccos(1 / np.sqrt(3)))
        semimajor_axis = constants.EARTH_MEAN_RADIUS + 705000
        self.assertAlmostEqual(
            compute_j2_mean_motion_rate(semimajor_axis, zero_crossing_inclination, 0),
            0.0,
            delta=1e-9,
        )

    def test_compute_j2_mean_motion_rate_sign_by_inclination(self):
        """
        Test that the correction is positive below the ~54.74 degree
        zero-crossing inclination, and negative above it.
        """
        semimajor_axis = constants.EARTH_MEAN_RADIUS + 705000
        self.assertGreater(compute_j2_mean_motion_rate(semimajor_axis, 0, 0), 0.0)
        self.assertLess(compute_j2_mean_motion_rate(semimajor_axis, 90, 0), 0.0)

    def test_mean_anomaly_to_true_anomaly(self):
        """
        Test that the mean anomaly is converted to the true anomaly of
        Kepler's equation, at small eccentricities and Vallado's Example 2-1
        (M = 235.4 deg, e = 0.4: E = 220.512074767522 deg, so that
        tan(v/2) = sqrt((1 + e) / (1 - e)) tan(E/2) gives v = 207.164 deg).
        """
        cases = [
            (78.940629, 0.0001492, 78.95740915),
            (78.940629, 0.01, 80.06789387),
            (235.4, 0.4, 207.16399177),
        ]
        for mean_anomaly, eccentricity, true_anomaly in cases:
            self.assertAlmostEqual(
                mean_anomaly_to_true_anomaly(mean_anomaly, eccentricity),
                true_anomaly,
                delta=1e-6,
            )

    def test_true_anomaly_to_mean_anomaly(self):
        """
        Test that the true anomaly is converted to the mean anomaly of
        Kepler's equation, at small eccentricities and Vallado's Example 2-1.
        """
        cases = [
            (78.940629, 0.0001492, 78.95740915),
            (78.940629, 0.01, 80.06789387),
            (235.4, 0.4, 207.16399177),
        ]
        for mean_anomaly, eccentricity, true_anomaly in cases:
            self.assertAlmostEqual(
                true_anomaly_to_mean_anomaly(true_anomaly, eccentricity),
                mean_anomaly,
                delta=1e-6,
            )

    def test_anomalies_of_eccentric_orbits(self):
        """
        Test that the conversions of anomalies invert each other and keep
        the revolution, up to the eccentricities of Molniya orbits and beyond
        (where Newton's method starts from apoapsis), with periapsis and
        apoapsis fixed.
        """
        for eccentricity in (0.74, 0.95):
            for mean_anomaly in np.linspace(0, 360, 73)[:-1]:
                true_anomaly = mean_anomaly_to_true_anomaly(mean_anomaly, eccentricity)
                self.assertGreaterEqual(true_anomaly, 0)
                self.assertLess(true_anomaly, 360)
                # the true anomaly leads the mean anomaly from periapsis
                self.assertEqual(
                    np.sign(round(true_anomaly - mean_anomaly, 9)),
                    np.sign(round(np.sin(np.radians(mean_anomaly)), 9)),
                )
                self.assertAlmostEqual(
                    true_anomaly_to_mean_anomaly(true_anomaly, eccentricity),
                    mean_anomaly,
                    delta=1e-9,
                )
            self.assertEqual(mean_anomaly_to_true_anomaly(180, eccentricity), 180)
        # anomalies outside one revolution stay in theirs
        self.assertAlmostEqual(
            mean_anomaly_to_true_anomaly(360 + 235.4, 0.4),
            360 + 207.16399177,
            delta=1e-6,
        )


class TestGroundSurfaceVelocity(unittest.TestCase):
    """
    Unit tests for `compute_ground_surface_velocity` at an elevation.
    """

    def test_scales_with_elevation(self):
        """
        Test that the velocities of the ground point and of the Earth's
        rotation scale alike with the distance from the Earth's center.
        """
        ratio = 1 + 10e3 / constants.EARTH_MEAN_RADIUS
        for latitude in (0, 30, 50):
            with self.subTest(latitude=latitude):
                self.assertAlmostEqual(
                    compute_ground_surface_velocity(700e3, 10e3, 60, latitude)
                    / compute_ground_surface_velocity(700e3, 0, 60, latitude),
                    ratio,
                    places=9,
                )


class TestComputeArgumentOfLatitude(unittest.TestCase):
    """
    Unit tests for compute_argument_of_latitude.
    """

    def test_quadrants(self):
        """
        Test the argument of latitude at the ascending node, the
        northernmost point, the descending node, and the southernmost point
        of a circular orbit inclined 60 degrees with its ascending node on
        the x axis.
        """
        inclination = np.radians(60)
        for u_deg in (0, 45, 90, 180, 270, 315):
            u = np.radians(u_deg)
            position = np.array(
                [
                    np.cos(u),
                    np.sin(u) * np.cos(inclination),
                    np.sin(u) * np.sin(inclination),
                ]
            )
            velocity = np.array(
                [
                    -np.sin(u),
                    np.cos(u) * np.cos(inclination),
                    np.cos(u) * np.sin(inclination),
                ]
            )
            self.assertAlmostEqual(
                compute_argument_of_latitude(7e6 * position, 7e3 * velocity) % 360,
                u_deg,
                places=6,
            )

    def test_vectorized_retrograde(self):
        """
        Test that the argument of latitude is computed for (3, N) arrays and
        for a retrograde orbit (inclination 120 degrees).
        """
        inclination = np.radians(120)
        u = np.radians(np.array([10.0, 100.0, 200.0, 300.0]))
        position = np.stack(
            [
                np.cos(u),
                np.sin(u) * np.cos(inclination),
                np.sin(u) * np.sin(inclination),
            ]
        )
        velocity = np.stack(
            [
                -np.sin(u),
                np.cos(u) * np.cos(inclination),
                np.cos(u) * np.sin(inclination),
            ]
        )
        np.testing.assert_allclose(
            compute_argument_of_latitude(position, velocity), np.degrees(u), atol=1e-9
        )
