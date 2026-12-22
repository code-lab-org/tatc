"""
Unit tests for the reference frames of views.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
from skyfield.api import wgs84

from tatc._core.frames import (
    NadirReference,
    VelocityFrame,
    ViewFrame,
    compute_nadir_axes,
    rotate_view_axes,
)
from tatc.schemas import (
    Attitude,
    ConicalInstrument,
    Instrument,
    MolniyaOrbit,
    PointedInstrument,
)


class _Attitude:
    """
    A body with given yaw, roll, and pitch angles, in the inertial velocity
    frame at some times.
    """

    def __init__(self, *angles):
        self.angles = angles

    def get_body_angles(self, _orbit_track):
        """Gets the body's angles."""
        return self.angles


class TestComputeNadirAxes(unittest.TestCase):
    """
    Unit tests for `compute_nadir_axes`.
    """

    def setUp(self):
        start = datetime(2025, 1, 1, tzinfo=timezone.utc)
        # an eccentric orbit, whose velocity is far from orthogonal to nadir
        self.track = (
            MolniyaOrbit(perigee_altitude=600e3)
            .to_gp_orbit()
            .get_orbit_track([start + timedelta(minutes=10 * i) for i in range(72)])
        )

    def test_orthonormal(self):
        """
        Test that the axes are orthonormal and right-handed for every
        reference, and of shape (3,) at a single time.
        """
        for velocity_frame in VelocityFrame:
            for nadir_reference in NadirReference:
                with self.subTest(frame=velocity_frame, nadir=nadir_reference):
                    _, n, a, c = compute_nadir_axes(
                        self.track, velocity_frame, nadir_reference
                    )
                    axes = np.array([n, a, c])
                    products = np.einsum("ikt,jkt->ijt", axes, axes)
                    np.testing.assert_allclose(
                        products, np.repeat(np.eye(3)[:, :, None], 72, 2), atol=1e-14
                    )
                    np.testing.assert_allclose(np.cross(a, n, axis=0), c, atol=1e-14)
                    one = compute_nadir_axes(
                        self.track[5], velocity_frame, nadir_reference
                    )
                    for axis, axis_of_one in zip((n, a, c), one[1:]):
                        self.assertEqual(axis_of_one.shape, (3,))
                        np.testing.assert_allclose(axis_of_one, axis[:, 5], atol=1e-12)

    def test_geodetic_nadir(self):
        """
        Test that geodetic nadir is normal to the ellipsoid at Skyfield's
        sub-satellite point.
        """
        _, n, _, _ = compute_nadir_axes(self.track)
        point = wgs84.geographic_position_of(self.track)
        latitude, longitude = point.latitude.radians, point.longitude.radians
        up = [
            np.cos(latitude) * np.cos(longitude),
            np.cos(latitude) * np.sin(longitude),
            np.sin(latitude),
        ]
        np.testing.assert_allclose(-n, up, atol=1e-9)

    def test_attitude(self):
        """
        Test that a body's axes are the nadir axes of its velocity frame at
        each time, rotated by its yaw, roll, and pitch angles.
        """
        rng = np.random.default_rng(0)
        yaw, roll, pitch = rng.uniform(-60, 60, (3, 72))
        inertial = rng.random(72) > 0.5
        body = compute_nadir_axes(
            self.track, attitude=_Attitude(yaw, roll, pitch, inertial)
        )
        for is_inertial, frame in (
            (True, VelocityFrame.INERTIAL),
            (False, VelocityFrame.EARTH_FIXED),
        ):
            _, n, a, c = compute_nadir_axes(self.track, frame)
            expected = rotate_view_axes(n, a, c, roll, pitch, yaw_angle=yaw)
            chosen = inertial == is_inertial
            for axis, expected_axis in zip(body[1:], expected):
                np.testing.assert_allclose(
                    axis[:, chosen], expected_axis[:, chosen], atol=1e-14
                )


class TestViewFrame(unittest.TestCase):
    """
    Unit tests for `ViewFrame` and the frames of instruments.
    """

    def setUp(self):
        start = datetime(2025, 1, 1, tzinfo=timezone.utc)
        self.track = (
            MolniyaOrbit(perigee_altitude=600e3)
            .to_gp_orbit()
            .get_orbit_track([start + timedelta(minutes=10 * i) for i in range(6)])
        )

    def test_axes(self):
        """
        Test that the axes of a view are the nadir axes of its frame rotated
        by the frame's yaw angle and the view's angles.
        """
        frame = ViewFrame(VelocityFrame.INERTIAL, NadirReference.GEOCENTRIC, None, 30)
        position, *axes = frame.compute_axes(self.track, 10, -5, 7)
        p_m, *nadir_axes = compute_nadir_axes(
            self.track, VelocityFrame.INERTIAL, NadirReference.GEOCENTRIC
        )
        np.testing.assert_array_equal(position, p_m)
        for axis, expected in zip(axes, rotate_view_axes(*nadir_axes, 10, -5, 7, 30)):
            np.testing.assert_array_equal(axis, expected)

    def test_instruments(self):
        """
        Test that the frame of an instrument has every field of it that
        orients its views, and the attitude of the body that carries it.
        """
        attitude = Attitude(yaw_angle=5)
        fields = {
            "velocity_frame": VelocityFrame.INERTIAL,
            "nadir_reference": NadirReference.GEOCENTRIC,
            "yaw_angle": 12,
        }
        view = {
            "name": "Test",
            "field_of_regard": 100,
            "cross_track_field_of_view": 10,
            "along_track_field_of_view": 1,
        }
        cone = {
            "name": "Test",
            "field_of_regard": 100,
            "cone_angle": 45,
            "along_track_field_of_view": 1,
        }
        for cls, arguments in (
            (Instrument, {"name": "Test", "field_of_regard": 100}),
            (PointedInstrument, view),
            (ConicalInstrument, cone),
        ):
            with self.subTest(instrument=cls.__name__):
                given = {k: v for k, v in fields.items() if k in cls.model_fields}
                instrument = cls(**arguments, **given).bind_attitude(attitude)
                frame = instrument.view_frame.arguments
                self.assertIs(frame.pop("attitude"), attitude)
                self.assertEqual(
                    frame,
                    {
                        "velocity_frame": VelocityFrame.EARTH_FIXED,
                        "nadir_reference": NadirReference.GEODETIC,
                        "yaw_angle": 0,
                        **given,
                    },
                )


if __name__ == "__main__":
    unittest.main()
