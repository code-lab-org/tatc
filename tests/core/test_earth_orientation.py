"""
Unit tests for the Earth orientation utilities: interpolated nutation
angles, sidereal time, and precession-nutation matrix.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import unittest
import warnings
from unittest import mock

import numpy as np
from skyfield.api import wgs84
from skyfield.framelib import itrs
from skyfield.nutationlib import iau2000a_radians

from tatc import config
from tatc.constants import timescale
from tatc.utils import compute_static_track
from tatc._core import earth_orientation


class TestEarthOrientationInterpolation(unittest.TestCase):
    """
    Unit tests for interpolated Earth orientation.
    """

    def setUp(self):
        self.setting = config.get_rc().nutation_interpolation_minutes
        self.verified = earth_orientation._EARTH_ORIENTATION_INTERPOLATION_VERIFIED

    def tearDown(self):
        config.get_rc().nutation_interpolation_minutes = self.setting
        earth_orientation._EARTH_ORIENTATION_INTERPOLATION_VERIFIED = self.verified

    def test_interpolated_angles_match_iau2000a(self):
        """
        Test that nutation angles interpolated at 15 minute steps are within
        two microarcseconds of the IAU 2000A angles over a year.
        """
        config.get_rc().nutation_interpolation_minutes = 15
        jd = 2460676.5 + np.random.default_rng(0).uniform(0, 365, 20000)
        t = timescale.tt_jd(jd)
        earth_orientation.interpolate_earth_orientation(t)
        self.assertIn("_nutation_angles_radians", vars(t))
        microarcseconds = np.degrees(1) * 3600e6
        for interpolated, exact in zip(
            t._nutation_angles_radians, iau2000a_radians(timescale.tt_jd(jd))
        ):
            self.assertLess(np.max(np.abs(interpolated - exact)) * microarcseconds, 2)

    def test_interpolated_orientation_matches_skyfield(self):
        """
        Test that the apparent sidereal time, precession-nutation matrix, and
        rotation to the Earth-fixed frame interpolated at 15 minute steps are
        within two microarcseconds of Skyfield's over a year.
        """
        config.get_rc().nutation_interpolation_minutes = 15
        jd = 2460676.5 + np.random.default_rng(1).uniform(0, 365, 20000)
        t = timescale.tt_jd(jd)
        earth_orientation.interpolate_earth_orientation(t)
        self.assertIn("gast", vars(t))
        self.assertIn("M", vars(t))
        exact = timescale.tt_jd(jd)
        microarcseconds = np.degrees(1) * 3600e6
        hours = 2 * np.pi / 24
        self.assertLess(
            np.max(np.abs(t.gast - exact.gast)) * hours * microarcseconds, 2
        )
        self.assertLess(np.max(np.abs(t.M - exact.M)) * microarcseconds, 2)
        self.assertLess(
            np.max(np.abs(itrs.rotation_at(t) - itrs.rotation_at(exact)))
            * microarcseconds,
            2,
        )

    def test_earth_fixed_tracks(self):
        """
        Test that tracks converted from the Earth-fixed frame (of fixed
        platforms and aircraft) interpolate their nutation angles, and convert
        back to their Earth-fixed positions.
        """
        config.get_rc().nutation_interpolation_minutes = 15
        t = timescale.tt_jd(2461041.5 + np.linspace(0, 1, 50))
        track = compute_static_track(-110.0, 35.0, 1000.0, 30.0, t)
        self.assertIn("_nutation_angles_radians", vars(t))
        np.testing.assert_allclose(
            track.frame_xyz(itrs).m,
            np.repeat(
                wgs84.latlon(35.0, -110.0, 1000.0).itrs_xyz.m[:, np.newaxis], 50, axis=1
            ),
            atol=1e-6,
        )

    def test_scalar_time(self):
        """
        Test that the nutation angles and sidereal time of a scalar time are
        interpolated as scalars (and its precession-nutation matrix as a
        single matrix), giving its sidereal time to well within a
        milliarcsecond.
        """
        config.get_rc().nutation_interpolation_minutes = 15
        t = timescale.tt_jd(2461041.123456)
        earth_orientation.interpolate_earth_orientation(t)
        self.assertEqual(np.shape(t._nutation_angles_radians[0]), ())
        self.assertEqual(np.shape(t.gast), ())
        self.assertEqual(np.shape(t.M), (3, 3))
        self.assertAlmostEqual(
            t.gast, timescale.tt_jd(2461041.123456).gast, delta=1e-10
        )

    def test_disabled(self):
        """
        Test that Earth orientation is not interpolated when the runtime
        configuration is None.
        """
        config.get_rc().nutation_interpolation_minutes = None
        t = timescale.tt_jd(2461041.5 + np.arange(10) / 10)
        earth_orientation.interpolate_earth_orientation(t)
        self.assertNotIn("_nutation_angles_radians", vars(t))
        self.assertNotIn("gast", vars(t))

    def test_verified(self):
        """
        Test that interpolated Earth orientation is verified to reproduce
        Skyfield's.
        """
        self.assertTrue(earth_orientation._verify_earth_orientation_interpolation())

    def test_not_used_if_not_verified(self):
        """
        Test that Earth orientation is computed as usual, with a warning, if
        interpolation is not verified to reproduce Skyfield's.
        """
        config.get_rc().nutation_interpolation_minutes = 15
        earth_orientation._EARTH_ORIENTATION_INTERPOLATION_VERIFIED = None
        verify = earth_orientation._verify_earth_orientation_interpolation
        earth_orientation._verify_earth_orientation_interpolation = lambda: False
        try:
            t = timescale.tt_jd(2461041.5 + np.arange(10) / 10)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                earth_orientation.interpolate_earth_orientation(t)
            self.assertNotIn("_nutation_angles_radians", vars(t))
            self.assertNotIn("gast", vars(t))
            self.assertTrue(any("nutation" in str(w.message) for w in caught), caught)
        finally:
            earth_orientation._verify_earth_orientation_interpolation = verify

    def test_sparse_times(self):
        """
        Test that times sparse over many days compute and keep only the nodes
        they use, in chunks, and once, with the values of the whole tables of
        their days.
        """
        config.get_rc().nutation_interpolation_minutes = 15
        jd = 2470000.3 + np.arange(1000)
        with (
            mock.patch.dict(earth_orientation._EARTH_ORIENTATION_TABLES, clear=True),
            mock.patch.dict(earth_orientation._EARTH_ORIENTATION_NODES, clear=True),
            mock.patch.object(
                earth_orientation, "iau2000a_radians", wraps=iau2000a_radians
            ) as compute,
        ):
            sparse = timescale.tt_jd(jd)
            earth_orientation._set_interpolated_earth_orientation(sparse, 96)
            sizes = [np.size(call.args[0].tt) for call in compute.call_args_list]
            self.assertEqual(sum(sizes), 2 * len(jd))
            self.assertLessEqual(max(sizes), earth_orientation._NODES_PER_CHUNK)
            self.assertEqual(len(earth_orientation._EARTH_ORIENTATION_TABLES), 0)
            values = earth_orientation._EARTH_ORIENTATION_NODES[96][1]
            self.assertEqual(np.shape(values), (12, 2 * len(jd)))
            # the same times again use the nodes computed
            earth_orientation._set_interpolated_earth_orientation(
                timescale.tt_jd(jd), 96
            )
            self.assertEqual(compute.call_count, len(sizes))
            # as does one of them alone
            earth_orientation._set_interpolated_earth_orientation(
                timescale.tt_jd(jd[10]), 96
            )
            self.assertEqual(compute.call_count, len(sizes))
            # dense times of one of the days complete its table
            dense = timescale.tt_jd(jd[10] + np.arange(200) / 1000)
            earth_orientation._set_interpolated_earth_orientation(dense, 96)
            self.assertEqual(
                sum(np.size(call.args[0].tt) for call in compute.call_args_list),
                2 * len(jd) + 97 - 2,
            )
            # whose nodes are no longer kept apart
            self.assertEqual(len(earth_orientation._EARTH_ORIENTATION_TABLES), 1)
            values = earth_orientation._EARTH_ORIENTATION_NODES[96][1]
            self.assertEqual(np.shape(values), (12, 2 * len(jd) - 2))
        exact = timescale.tt_jd(jd)
        np.testing.assert_allclose(sparse.gast, exact.gast, rtol=0, atol=1e-10)
        np.testing.assert_allclose(sparse.M, exact.M, rtol=0, atol=1e-10)
        np.testing.assert_allclose(dense.gast[0], sparse.gast[10], rtol=0, atol=1e-13)

    def test_sparse_times_with_computed_days(self):
        """
        Test that times sparse over many days compute only the nodes they use,
        even with many times on days whose tables are computed.
        """
        config.get_rc().nutation_interpolation_minutes = 15
        dense = 2470000.5 + np.linspace(0, 0.999, 20000)
        sparse = 2470100.3 + np.arange(500)
        with (
            mock.patch.dict(earth_orientation._EARTH_ORIENTATION_TABLES, clear=True),
            mock.patch.dict(earth_orientation._EARTH_ORIENTATION_NODES, clear=True),
            mock.patch.object(
                earth_orientation, "iau2000a_radians", wraps=iau2000a_radians
            ) as compute,
        ):
            earth_orientation._set_interpolated_earth_orientation(
                timescale.tt_jd(dense), 96
            )
            compute.reset_mock()
            t = timescale.tt_jd(np.concatenate([dense, sparse]))
            earth_orientation._set_interpolated_earth_orientation(t, 96)
            self.assertEqual(
                sum(np.size(call.args[0].tt) for call in compute.call_args_list),
                2 * len(sparse),
            )
        exact = timescale.tt_jd(sparse)
        np.testing.assert_allclose(t.gast[len(dense) :], exact.gast, rtol=0, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
