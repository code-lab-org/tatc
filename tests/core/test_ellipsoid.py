"""
Unit tests for the WGS 84 ellipsoid geometry functions in tatc.utils.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import os
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np
from skyfield.api import wgs84
from skyfield.framelib import itrs

from tatc._core.ellipsoid import (
    compute_ellipsoid_intersection,
    compute_reflection_point,
    compute_tangent_point,
    get_axes,
    get_local_axes,
    get_surface_normal,
    compute_inertial_tangent_point,
    geodetic_to_rectangular,
    itrs_rotation,
    rectangular_to_geodetic,
)
from tatc.constants import EARTH_EQUATORIAL_RADIUS, timescale
from tatc.schemas import CircularOrbit
from tatc.utils import compute_specular_point


class TestGeodeticAltitude(unittest.TestCase):
    """
    Unit tests for the geodetic altitude from `rectangular_to_geodetic`.
    """

    def test_matches_skyfield_wgs84(self):
        """
        Test that geodetic altitudes match Skyfield's WGS 84 conversion
        for points spanning all latitudes (including the poles) and
        altitudes from well below the surface (as for the straight-line
        tangent points of radio occultations) to low Earth orbit.
        """
        t = timescale.from_datetime(datetime(2024, 1, 1, tzinfo=timezone.utc))
        rng = np.random.default_rng(0)
        latitudes = np.concatenate([rng.uniform(-90, 90, 200), [-90, 90, 0]])
        longitudes = rng.uniform(-180, 180, latitudes.size)
        elevations = rng.uniform(-250e3, 1000e3, latitudes.size)
        position_itrs = np.array(
            [
                wgs84.latlon(lat, lon, elevation_m=h).itrs_xyz.m
                for lat, lon, h in zip(latitudes, longitudes, elevations)
            ]
        ).T
        np.testing.assert_allclose(
            rectangular_to_geodetic(position_itrs)[2], elevations, atol=1e-6
        )
        # a single point converted via Skyfield's GCRS path also agrees
        point = wgs84.latlon(45.0, 10.0, elevation_m=80e3).at(t)
        np.testing.assert_allclose(
            rectangular_to_geodetic(itrs.rotation_at(t) @ point.position.m)[2],
            80e3,
            atol=1e-6,
        )

    def test_wide_range_of_altitudes(self):
        """
        Test conversions from deep in the Earth to beyond the Moon, at the
        poles, and at the Earth's center (without warnings).
        """
        longitudes, latitudes = np.meshgrid(
            np.linspace(-179, 179, 25), np.linspace(-90, 90, 181)
        )
        for elevation in (-3000e3, 0.0, 20000e3, 500000e3):
            with self.subTest(elevation=elevation):
                longitude, latitude, altitude = rectangular_to_geodetic(
                    geodetic_to_rectangular(longitudes, latitudes, elevation)
                )
                np.testing.assert_allclose(altitude, elevation, rtol=0, atol=1e-6)
                np.testing.assert_allclose(latitude, latitudes, rtol=0, atol=1e-11)
                inside = np.abs(latitudes) < 90
                np.testing.assert_allclose(
                    longitude[inside], longitudes[inside], rtol=0, atol=1e-11
                )
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            _, latitude, altitude = rectangular_to_geodetic([0.0, 0.0, 0.0])
        self.assertEqual((latitude, altitude), (0.0, -EARTH_EQUATORIAL_RADIUS))


class TestItrsRotation(unittest.TestCase):
    """
    Unit tests for `itrs_rotation`.
    """

    def test_scalar_time_broadcasts_like_array_time(self):
        """
        Test that a scalar time gets a trailing axis of length one, giving
        the same rotated positions as an equivalent one-element time array.
        """
        dt = datetime(2024, 1, 1, tzinfo=timezone.utc)
        p = np.array([[7000e3], [1000e3], [-2000e3]])
        scalar = itrs_rotation(timescale.from_datetime(dt))
        array = itrs_rotation(timescale.from_datetimes([dt]))
        self.assertEqual(scalar.shape, (3, 3, 1))
        np.testing.assert_allclose(
            np.einsum("ij...,j...->i...", scalar, p),
            np.einsum("ij...,j...->i...", array, p),
        )


class TestEllipsoidalTangentPoint(unittest.TestCase):
    """
    Unit tests for `compute_inertial_tangent_point`.
    """

    def test_matches_brute_force_minimum_geodetic_altitude(self):
        """
        Test that, for random LEO-GNSS-like lines with tangent heights from
        -250 to +100 km (the range of radio occultation straight-line
        heights) at random locations, the tangent point is the point of
        minimum geodetic altitude found by densely sampling each line.
        """
        t = timescale.from_datetimes([datetime(2024, 1, 1, tzinfo=timezone.utc)] * 200)
        rotation = itrs_rotation(t)
        rng = np.random.default_rng(1)
        up = rng.normal(size=(3, 200))
        up /= np.linalg.norm(up, axis=0)
        side = np.cross(up, rng.normal(size=(3, 200)), axis=0)
        side /= np.linalg.norm(side, axis=0)
        guess = up * (6371e3 + rng.uniform(-250e3, 100e3, 200))
        rx, tx = guess - side * 2800e3, guess + side * 25500e3
        tp = compute_inertial_tangent_point(rx, tx - rx, t)

        d = (tx - rx) / np.linalg.norm(tx - rx, axis=0)
        offsets = np.linspace(-30e3, 30e3, 6001)
        line = tp[:, :, np.newaxis] + d[:, :, np.newaxis] * offsets
        line_itrs = np.einsum("ijn,jnk->ink", rotation, line)
        altitudes = rectangular_to_geodetic(line_itrs.reshape(3, -1))[2].reshape(
            200, -1
        )
        tp_altitude = rectangular_to_geodetic(
            np.einsum("ij...,j...->i...", rotation, tp)
        )[2]
        # within one 10 m sample of the minimum, and no higher than it
        self.assertLess(
            np.max(np.abs(offsets[np.argmin(altitudes, axis=1)])), 10.0 + 1e-6
        )
        self.assertLess(np.max(tp_altitude - altitudes.min(axis=1)), 1e-3)
        # the tangent point lies on the line
        residual = (tp - rx) - np.einsum("ij,ij->j", tp - rx, d) * d
        np.testing.assert_allclose(np.linalg.norm(residual, axis=0), 0, atol=1e-6)


class TestGeodeticConversions(unittest.TestCase):
    """
    Unit tests for `geodetic_to_rectangular` and `rectangular_to_geodetic`.
    """

    def setUp(self):
        rng = np.random.default_rng(0)
        self.longitude = rng.uniform(-180, 180, 500)
        self.latitude = np.concatenate([rng.uniform(-90, 90, 496), [-90, 90, 0, 45]])
        self.elevation = rng.uniform(-1000, 900e3, 500)

    def test_geodetic_to_rectangular_matches_skyfield(self):
        """
        Test that rectangular coordinates match Skyfield's WGS 84 positions.
        """
        position = geodetic_to_rectangular(
            self.longitude, self.latitude, self.elevation
        )
        expected = wgs84.latlon(
            self.latitude, self.longitude, self.elevation
        ).itrs_xyz.m
        np.testing.assert_allclose(position, expected, atol=1e-6)

    def test_round_trip(self):
        """
        Test that converting to rectangular and back to geodetic coordinates
        recovers the coordinates, including at the poles.
        """
        longitude, latitude, elevation = rectangular_to_geodetic(
            geodetic_to_rectangular(self.longitude, self.latitude, self.elevation)
        )
        polar = np.abs(self.latitude) == 90
        np.testing.assert_allclose(longitude[~polar], self.longitude[~polar], atol=1e-9)
        np.testing.assert_allclose(latitude, self.latitude, atol=1e-9)
        np.testing.assert_allclose(elevation, self.elevation, atol=1e-6)

    def test_scalar_position(self):
        """
        Test that a single position (shape (3,)) converts to scalars.
        """
        longitude, latitude, elevation = rectangular_to_geodetic(
            geodetic_to_rectangular(-74.0, 40.7, 10.0)
        )
        self.assertAlmostEqual(float(longitude), -74.0)
        self.assertAlmostEqual(float(latitude), 40.7)
        self.assertAlmostEqual(float(elevation), 10.0, places=6)


class TestComputeEllipsoidIntersection(unittest.TestCase):
    """
    Unit tests for `compute_ellipsoid_intersection`.
    """

    def test_ray_toward_surface_point(self):
        """
        Test that rays toward points on the surface (at an elevation)
        intersect it at those points, and rays away from it miss.
        """
        target = geodetic_to_rectangular([0, 100, -60], [0, 45, -80], 2000)
        origin = geodetic_to_rectangular([5, 95, -50], [10, 40, -70], 700e3)
        points, found = compute_ellipsoid_intersection(origin, target - origin, 2000)
        self.assertTrue(np.all(found))
        _, _, elevation = rectangular_to_geodetic(points)
        # the ellipsoid of semi-axes extended by an elevation approximates
        # the surface at that elevation to within centimeters
        np.testing.assert_allclose(elevation, 2000, atol=0.1)
        np.testing.assert_allclose(points, target, atol=1.0)
        points, found = compute_ellipsoid_intersection(origin, origin - target, 2000)
        self.assertFalse(np.any(found))
        np.testing.assert_allclose(points, origin)


class TestSingleVectors(unittest.TestCase):
    """
    Unit tests for rays and lines of shape (3,).
    """

    def setUp(self):
        self.position = geodetic_to_rectangular(
            [10.0, 20.0, -40.0], [0.0, 50.0, -80.0], 700e3
        )
        self.direction = -self.position + np.array([[1e6], [2e6], [-5e5]])

    def test_intersection(self):
        """
        Test that one ray gives the point and flag of the same ray of many, and
        that one origin or direction broadcasts against many.
        """
        points, found = compute_ellipsoid_intersection(
            self.position, self.direction, 100
        )
        self.assertTrue(found.all())
        for i in range(3):
            point, hit = compute_ellipsoid_intersection(
                self.position[:, i], self.direction[:, i], 100
            )
            self.assertEqual((point.shape, np.shape(hit)), ((3,), ()))
            self.assertTrue(hit)
            np.testing.assert_allclose(point, points[:, i], rtol=1e-14)
        common, _ = compute_ellipsoid_intersection(
            self.position[:, 0], self.direction, 100
        )
        self.assertEqual(common.shape, (3, 3))
        np.testing.assert_allclose(common[:, 0], points[:, 0], rtol=1e-14)
        # a ray away from the Earth stays at its origin
        point, hit = compute_ellipsoid_intersection(
            self.position[:, 1], self.position[:, 1]
        )
        self.assertFalse(hit)
        np.testing.assert_array_equal(point, self.position[:, 1])

    def test_tangent_point(self):
        """
        Test that one line gives the tangent point of the same line of many.
        """
        points = compute_tangent_point(self.position, self.direction)
        for i in range(3):
            point = compute_tangent_point(self.position[:, i], self.direction[:, i])
            self.assertEqual(point.shape, (3,))
            np.testing.assert_allclose(point, points[:, i], rtol=0, atol=1e-6)

    def test_invalid_shapes(self):
        """
        Test that vectors without three components raise a `ValueError`.
        """
        for function in (compute_ellipsoid_intersection, compute_tangent_point):
            for position in (self.position.T[:2], 1.0):
                with self.assertRaisesRegex(ValueError, "shape"):
                    function(position, self.direction)


class TestComputeTangentPoint(unittest.TestCase):
    """
    Unit tests for `compute_tangent_point`.
    """

    def test_minimum_geodetic_altitude_on_line(self):
        """
        Test that the tangent point (Earth-fixed) lies on its line, at the
        line's minimum geodetic altitude.
        """
        rng = np.random.default_rng(1)
        guess = geodetic_to_rectangular(
            rng.uniform(-180, 180, 50), rng.uniform(-85, 85, 50), -50e3
        )
        side = np.cross(guess, rng.normal(size=(3, 50)), axis=0)
        side /= np.linalg.norm(side, axis=0)
        position, direction = guess - side * 2800e3, side * 28300e3
        tp = compute_tangent_point(position, direction)
        d = direction / np.linalg.norm(direction, axis=0)
        offsets = np.linspace(-30e3, 30e3, 6001)
        line = tp[:, :, np.newaxis] + d[:, :, np.newaxis] * offsets
        altitudes = rectangular_to_geodetic(line.reshape(3, -1))[2].reshape(50, -1)
        self.assertLess(
            np.max(np.abs(offsets[np.argmin(altitudes, axis=1)])), 10.0 + 1e-6
        )
        self.assertLess(
            np.max(rectangular_to_geodetic(tp)[2] - altitudes.min(axis=1)), 1e-3
        )
        residual = (tp - position) - np.einsum("ij,ij->j", tp - position, d) * d
        np.testing.assert_allclose(np.linalg.norm(residual, axis=0), 0, atol=1e-6)


class TestGetSurfaceNormal(unittest.TestCase):
    """
    Tests `get_surface_normal`.
    """

    def test_normal_to_ellipsoid(self):
        """The normals are unit vectors along the change of the surface
        position with elevation."""
        longitude, latitude = np.array([0.0, 45.0, -120.0]), np.array(
            [0.0, 30.0, -75.0]
        )
        normals = get_surface_normal(longitude, latitude)
        self.assertEqual(normals.shape, (3, 3))
        np.testing.assert_allclose(np.linalg.norm(normals, axis=0), 1)
        rise = geodetic_to_rectangular(
            longitude, latitude, 1.0
        ) - geodetic_to_rectangular(longitude, latitude, 0.0)
        np.testing.assert_allclose(normals, rise, atol=1e-9)

    def test_grid(self):
        """A grid of positions has the normals of its shape."""
        longitude, latitude = np.meshgrid([0.0, 10.0, 20.0], [5.0, 15.0])
        normals = get_surface_normal(longitude, latitude)
        self.assertEqual(normals.shape, (3, 2, 3))
        np.testing.assert_allclose(
            normals[:, 1, 2], get_surface_normal(20.0, 15.0), atol=1e-15
        )

    def test_scalar(self):
        """A scalar position has one normal."""
        np.testing.assert_allclose(get_surface_normal(90, 0), [0, 1, 0], atol=1e-15)


class TestComputeReflectionPoint(unittest.TestCase):
    """
    Unit tests for `compute_reflection_point`.
    """

    @staticmethod
    def _pairs(count, seed=2):
        """
        Receivers at 500 km and transmitters at 20,200 km above random points,
        with the transmitters up to 60 degrees away (in view of a common
        surface point).
        """
        rng = np.random.default_rng(seed)
        longitude = rng.uniform(-180, 180, count)
        latitude = rng.uniform(-80, 80, count)
        receiver = geodetic_to_rectangular(longitude, latitude, 500e3)
        axis = np.cross(receiver, rng.normal(size=(3, count)), axis=0)
        axis /= np.linalg.norm(axis, axis=0)
        angle = np.radians(rng.uniform(0, 60, count))
        up = receiver / np.linalg.norm(receiver, axis=0)
        direction = up * np.cos(angle) + np.cross(axis, up, axis=0) * np.sin(angle)
        return receiver, direction * 26.56e6

    def test_equal_angles_in_the_plane(self):
        """
        Test that the directions to the receiver and the transmitter make
        equal angles with the normal, in its plane, at the surface's
        elevation, and that the total path is least there.
        """
        receiver, transmitter = self._pairs(400)
        for elevation in (0.0, 1500.0):
            point = compute_reflection_point(receiver, transmitter, elevation)
            longitude, latitude, altitude = rectangular_to_geodetic(point)
            np.testing.assert_allclose(altitude, elevation, atol=1e-6)
            normal = get_surface_normal(longitude, latitude)
            to_receiver = receiver - point
            to_transmitter = transmitter - point
            to_receiver /= np.linalg.norm(to_receiver, axis=0)
            to_transmitter /= np.linalg.norm(to_transmitter, axis=0)
            visible = np.einsum("ij,ij->j", to_transmitter, normal) > 0
            self.assertGreater(visible.mean(), 0.5)
            np.testing.assert_allclose(
                np.einsum("ij,ij->j", to_receiver, normal)[visible],
                np.einsum("ij,ij->j", to_transmitter, normal)[visible],
                atol=1e-9,
            )
            coplanar = np.einsum(
                "ij,ij->j", normal, np.cross(to_receiver, to_transmitter, axis=0)
            )
            np.testing.assert_allclose(coplanar[visible], 0, atol=1e-9)

            def path(lon, lat):
                surface = geodetic_to_rectangular(lon, lat, elevation)
                return np.linalg.norm(receiver - surface, axis=0) + np.linalg.norm(
                    transmitter - surface, axis=0
                )

            least = path(longitude, latitude)
            for d_lon, d_lat in ((1e-3, 0), (-1e-3, 0), (0, 1e-3), (0, -1e-3)):
                self.assertTrue(
                    np.all(
                        path(longitude + d_lon, latitude + d_lat)[visible]
                        > least[visible]
                    )
                )

    def test_nadir_and_grazing(self):
        """
        Test that a transmitter above the receiver reflects below it, and
        that grazing reflections (incidence near 80 degrees) converge.
        """
        receiver = geodetic_to_rectangular([30.0], [45.0], 500e3)
        transmitter = geodetic_to_rectangular([30.0], [45.0], 20200e3)
        point = compute_reflection_point(receiver, transmitter)
        longitude, latitude, _ = rectangular_to_geodetic(point)
        np.testing.assert_allclose([longitude[0], latitude[0]], [30, 45], atol=1e-7)
        receiver = geodetic_to_rectangular([0.0], [0.0], 500e3)
        for angle in (40.0, 55.0, 62.0):
            transmitter = 26.56e6 * np.array(
                [[np.cos(np.radians(angle))], [np.sin(np.radians(angle))], [0.0]]
            )
            point = compute_reflection_point(receiver, transmitter)
            longitude, latitude, _ = rectangular_to_geodetic(point)
            normal = get_surface_normal(longitude, latitude)
            incidence = np.degrees(
                np.arccos(
                    np.einsum("ij,ij->j", receiver - point, normal)
                    / np.linalg.norm(receiver - point, axis=0)
                )
            )
            exit_angle = np.degrees(
                np.arccos(
                    np.einsum("ij,ij->j", transmitter - point, normal)
                    / np.linalg.norm(transmitter - point, axis=0)
                )
            )
            np.testing.assert_allclose(incidence, exit_angle, atol=1e-6)
            self.assertGreater(longitude[0], 0)
            self.assertLess(longitude[0], angle)

    def test_blocked(self):
        """
        Test that a reflection the Earth blocks (a transmitter below the
        receiver's horizon) is undefined, while one in sight is not.
        """
        receiver = geodetic_to_rectangular([0.0, 0.0], [0.0, 0.0], 500e3)
        transmitter = 26.56e6 * np.array(
            [
                [np.cos(np.radians(150.0)), np.cos(np.radians(40.0))],
                [np.sin(np.radians(150.0)), np.sin(np.radians(40.0))],
                [0.0, 0.0],
            ]
        )
        point = compute_reflection_point(receiver, transmitter)
        self.assertTrue(np.isnan(point[:, 0]).all())
        self.assertTrue(np.isfinite(point[:, 1]).all())

    def test_one_pair_and_convergence(self):
        """
        Test a single pair of positions of shape (3,), positions of different
        shapes, and the warning of points not converged.
        """
        receiver, transmitter = self._pairs(3)
        points = compute_reflection_point(receiver, transmitter)
        one = compute_reflection_point(receiver[:, 1], transmitter[:, 1])
        self.assertEqual(one.shape, (3,))
        np.testing.assert_allclose(one, points[:, 1], atol=1e-6)
        with self.assertRaisesRegex(ValueError, "same shape"):
            compute_reflection_point(receiver, transmitter[:, :2])
        with self.assertWarnsRegex(RuntimeWarning, "not converged"):
            compute_reflection_point(receiver, transmitter, max_iterations=1)
        # nor of a point at grazing incidence (a receiver at 800 km and a
        # Galileo satellite on each other's horizons there), which converges
        # slowly to within centimeters
        receiver = [-801497.4173587759, 6159687.157889175, 3571112.6935766316]
        transmitter = [-15570067.93854428, -14644017.04539905, 11546100.815831713]
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            point = compute_reflection_point(receiver, transmitter)
        converged = compute_reflection_point(receiver, transmitter, max_iterations=80)
        np.testing.assert_allclose(point, converged, atol=0.05)

    def test_warning_refers_to_caller(self):
        """
        Test that the warning of points not converged refers to the code that
        called TAT-C, however deeply it is issued.
        """
        track = (
            CircularOrbit(altitude=700e3, inclination=60)
            .to_gp_orbit()
            .get_orbit_track(
                [
                    datetime(2025, 1, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * i)
                    for i in range(20)
                ]
            )
        )
        with self.assertWarnsRegex(RuntimeWarning, "not converged") as caught:
            compute_specular_point(track, max_iterations=1)
        self.assertEqual(os.path.normcase(caught.filename), os.path.normcase(__file__))


if __name__ == "__main__":
    unittest.main()


class TestLocalAxes(unittest.TestCase):
    """
    Unit tests for `get_axes` and `get_local_axes`.
    """

    def test_axes_of_elevations(self):
        """
        Test that the axes of an array of elevations are those of each.
        """
        elevations = np.array([0.0, 1000.0, -50.0])
        axes = get_axes(elevations)
        self.assertEqual(axes.shape, (3, 3))
        for i, elevation in enumerate(elevations):
            np.testing.assert_array_equal(axes[:, i], get_axes(elevation)[:, 0])
        self.assertEqual(get_axes(0, 3).shape, (3, 1, 1))

    def test_intersections_at_elevations(self):
        """
        Test that rays intersect the ellipsoid at an elevation of each.
        """
        rng = np.random.default_rng(1)
        elevations = rng.uniform(-100, 9000, 20)
        position = geodetic_to_rectangular(
            rng.uniform(-180, 180, 20), rng.uniform(-90, 90, 20), 700e3
        )
        points, hits = compute_ellipsoid_intersection(position, -position, elevations)
        for i, elevation in enumerate(elevations):
            point, hit = compute_ellipsoid_intersection(
                position[:, i], -position[:, i], elevation
            )
            np.testing.assert_allclose(points[:, i], point, atol=1e-6)
            self.assertEqual(hits[i], hit)
        # one ray (or common origin and direction) at each elevation
        for count in (2, 3):
            points, hits = compute_ellipsoid_intersection(
                position[:, 0], -position[:, 0], elevations[:count]
            )
            self.assertEqual(points.shape, (3, count))
            for i in range(count):
                point, _ = compute_ellipsoid_intersection(
                    position[:, 0], -position[:, 0], elevations[i]
                )
                np.testing.assert_allclose(points[:, i], point, atol=1e-6)

    def test_local_axes(self):
        """
        Test that the local axes are right-handed, and along changes of
        longitude and latitude.
        """
        longitude, latitude = np.array([0.0, 100.0, -60.0]), np.array([0.0, 45, -80])
        east, north, up = get_local_axes(longitude, latitude)
        np.testing.assert_allclose(np.cross(east, north, axis=0), up, atol=1e-15)
        origin = geodetic_to_rectangular(longitude, latitude, 0)
        for axis, step in ((east, (1e-5, 0)), (north, (0, 1e-5))):
            moved = geodetic_to_rectangular(longitude + step[0], latitude + step[1], 0)
            direction = (moved - origin) / np.linalg.norm(moved - origin, axis=0)
            np.testing.assert_allclose(direction, axis, atol=1e-6)

    def test_local_axes_broadcast(self):
        """
        Test that an array of longitudes and a latitude broadcast to the axes
        of each place.
        """
        longitude = np.array([0.0, 10.0, 20.0])
        for axis, expected in zip(
            get_local_axes(longitude, 45.0),
            get_local_axes(longitude, np.full(3, 45.0)),
        ):
            np.testing.assert_array_equal(axis, expected)
        np.testing.assert_array_equal(
            get_surface_normal(longitude, 45.0), get_local_axes(longitude, 45.0)[2]
        )
