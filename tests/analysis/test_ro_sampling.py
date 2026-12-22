"""
Unit tests for the radio occultation (RO) coverage analysis functions in tatc.analysis.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import os
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
from skyfield.positionlib import Geocentric
from skyfield.units import Distance, Velocity

from tatc.analysis import collect_occultations, collect_ro_observations
from tatc.analysis.ro_sampling import (
    _interpolate_ro_point,
    _is_rising,
    _sample_ro_arcs,
    _tangent_point_geometry,
)
from tatc.constants import timescale
from tatc.schemas import (
    CircularOrbit,
    GeneralPerturbationsOrbit,
    Instrument,
    OccultationReceiver,
    RecordingYield,
    Satellite,
)
from tatc.utils import compute_vnb_frame
from tatc._core.ellipsoid import itrs_rotation, rectangular_to_geodetic


def _make_geocentric(position_m, velocity_m_per_s, t):
    """
    Builds a synthetic Geocentric position/velocity for direct,
    deterministic control over the geometry helper functions, bypassing
    real orbit propagation.
    """
    position_m = np.array(position_m, dtype=float)
    velocity_m_per_s = np.array(velocity_m_per_s, dtype=float)
    return Geocentric(
        Distance(m=position_m).au,
        Velocity(km_per_s=velocity_m_per_s / 1000.0).au_per_d,
        t,
    )


class TestReceiverFrameVectors(unittest.TestCase):
    """
    Unit tests for `compute_vnb_frame`.
    """

    def setUp(self):
        self.t = timescale.from_datetime(datetime(2024, 1, 1, tzinfo=timezone.utc))

    def test_circular_orbit_matches_hand_computed_frame(self):
        """
        Test the VNB frame for a simple circular-orbit-like configuration
        (position along +x, velocity along +y): V should point along the
        velocity (+y), N (orbit normal, r x v) along +z, and B (V x N,
        completing the right-handed frame) along +x -- coinciding with the
        position direction exactly in this case, since velocity is purely
        tangential.
        """
        rx = _make_geocentric([[7000e3], [0], [0]], [[0], [7.5e3], [0]], self.t)
        v_u, n_u, b_u = compute_vnb_frame(rx)
        np.testing.assert_allclose(v_u.ravel(), [0, 1, 0], atol=1e-12)
        np.testing.assert_allclose(n_u.ravel(), [0, 0, 1], atol=1e-12)
        np.testing.assert_allclose(b_u.ravel(), [1, 0, 0], atol=1e-12)

    def test_frame_is_exactly_orthonormal_for_eccentric_orbit(self):
        """
        Regression test: V, N, B must be an exact orthonormal frame, even
        when velocity has a radial component (i.e. is not purely
        tangential) -- unlike a previous implementation, which used the
        position unit vector (r-hat) in place of B, only exactly
        orthogonal to V for a circular orbit (for an eccentric orbit the
        two can differ by tens of degrees).
        """
        orbit = GeneralPerturbationsOrbit.from_tle(
            [
                "1 25544U 98067A   22171.11255782  .00008307  00000+0  15444-3 0  9992",
                "2 25544  51.6448 322.0970 0003980 282.3738 231.6559 15.49798078345636",
            ]
        )
        t = timescale.from_datetimes(
            [datetime(2022, 6, 20, i, tzinfo=timezone.utc) for i in range(5)]
        )
        track = orbit.to_gp_orbit().get_orbit_track_at_time(t)
        v_u, n_u, b_u = compute_vnb_frame(track)
        np.testing.assert_allclose(np.einsum("ij,ij->j", v_u, n_u), 0, atol=1e-9)
        np.testing.assert_allclose(np.einsum("ij,ij->j", v_u, b_u), 0, atol=1e-9)
        np.testing.assert_allclose(np.einsum("ij,ij->j", n_u, b_u), 0, atol=1e-9)
        np.testing.assert_allclose(np.linalg.norm(b_u, axis=0), 1, atol=1e-9)


class TestTangentPointGeometry(unittest.TestCase):
    """
    Unit tests for `_tangent_point_geometry`.
    """

    def setUp(self):
        self.t = timescale.from_datetime(datetime(2024, 1, 1, tzinfo=timezone.utc))

    def test_collinear_through_earth_center_is_intersecting(self):
        """
        Test that a receiver and transmitter on exactly opposite sides of
        the Earth (collinear through the center) produce a tangent point
        at the origin, correctly flagged as "intersecting" (sign < 0).
        """
        rx = _make_geocentric([[7000e3], [0], [0]], [[0], [7.5e3], [0]], self.t)
        tx = _make_geocentric([[-7000e3], [0], [0]], [[0], [-3.0e3], [0]], self.t)
        v_u, n_u, b_u = compute_vnb_frame(rx)
        tp_p, tp_sign, _, _ = _tangent_point_geometry(tx, rx, v_u, n_u, b_u)
        np.testing.assert_allclose(tp_p.ravel(), [0, 0, 0], atol=1e-6)
        self.assertEqual(tp_sign[0], -1)

    def test_same_side_is_not_intersecting(self):
        """
        Test that a receiver and transmitter on the same side of the Earth
        (tangent point not between them) are correctly flagged as
        "parallel"/non-intersecting (sign > 0).
        """
        rx = _make_geocentric([[7000e3], [0], [0]], [[0], [7.5e3], [0]], self.t)
        tx = _make_geocentric([[8000e3], [2000e3], [0]], [[0], [3.0e3], [0]], self.t)
        v_u, n_u, b_u = compute_vnb_frame(rx)
        _, tp_sign, _, _ = _tangent_point_geometry(tx, rx, v_u, n_u, b_u)
        self.assertEqual(tp_sign[0], 1)

    def test_tangent_point_is_minimum_geodetic_altitude_on_line(self):
        """
        Test that the tangent point is the point of minimum WGS 84 geodetic
        altitude on the receiver-transmitter line (checked by densely
        sampling the line on either side of it), for a realistic LEO-GNSS
        geometry with a mid-latitude tangent point below the surface (a
        straight-line height of about -50 km), and that it differs by
        kilometers from the line's closest approach to the Earth's center.
        """
        rotation = itrs_rotation(self.t)[:, :, 0]
        lat, lon = np.radians(40.0), np.radians(30.0)
        up = rotation.T @ np.array(
            [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
        )
        north = rotation.T @ np.array(
            [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)]
        )
        tp_guess = up * (6371e3 - 50e3)
        rx_p, tx_p = tp_guess - north * 2800e3, tp_guess + north * 25500e3
        rx = _make_geocentric(rx_p.reshape(3, 1), [[0], [7.5e3], [1e3]], self.t)
        tx = _make_geocentric(tx_p.reshape(3, 1), [[1e3], [-3.0e3], [0]], self.t)
        v_u, n_u, b_u = compute_vnb_frame(rx)
        tp_p, tp_sign, _, _ = _tangent_point_geometry(tx, rx, v_u, n_u, b_u)
        tp_p = tp_p.ravel()
        self.assertEqual(tp_sign[0], -1)

        d = (tx_p - rx_p) / np.linalg.norm(tx_p - rx_p)
        offsets = np.linspace(-50e3, 50e3, 10001)
        line = tp_p[:, np.newaxis] + offsets * d[:, np.newaxis]
        altitudes = rectangular_to_geodetic(rotation @ line)[2]
        # minimum sits at the reported tangent point (10 m sampling)
        self.assertLess(abs(offsets[np.argmin(altitudes)]), 100.0)
        self.assertLess(
            rectangular_to_geodetic(rotation @ tp_p)[2] - altitudes.min(), 1e-3
        )
        # whereas the geocentric closest approach is kilometers away
        geocentric_tp = rx_p - d * np.dot(rx_p, d)
        self.assertGreater(np.linalg.norm(geocentric_tp - tp_p), 5e3)


class TestInterpolateRoPoint(unittest.TestCase):
    """
    Unit tests for `_interpolate_ro_point`.
    """

    def test_interpolates_at_exact_crossing(self):
        """
        Test that the interpolated point falls exactly halfway between two
        samples when the sample elevation is exactly halfway between their
        elevations.
        """
        points = [
            {
                "time": datetime(2024, 1, 1, tzinfo=timezone.utc),
                "longitude": 0.0,
                "latitude": 0.0,
                "elevation": 100.0,
                "rx_tx_pitch": 0.0,
                "rx_tx_yaw": 0.0,
                "tp_tx_azimuth": 0.0,
            },
            {
                "time": datetime(2024, 1, 1, 0, 0, 10, tzinfo=timezone.utc),
                "longitude": 10.0,
                "latitude": 10.0,
                "elevation": 0.0,
                "rx_tx_pitch": 10.0,
                "rx_tx_yaw": 10.0,
                "tp_tx_azimuth": 10.0,
            },
        ]
        result = _interpolate_ro_point(points, 50.0)
        self.assertAlmostEqual(result["longitude"], 5.0)
        self.assertAlmostEqual(result["latitude"], 5.0)
        self.assertAlmostEqual(result["elevation"], 50.0)
        self.assertEqual(
            result["time"], datetime(2024, 1, 1, 0, 0, 5, tzinfo=timezone.utc)
        )

    def test_clamps_to_nearest_endpoint_when_never_crossed(self):
        """
        Test that when the sample elevation is never crossed by the
        profile, the result clamps to the nearest endpoint rather than
        extrapolating.
        """
        points = [
            {
                "time": datetime(2024, 1, 1, tzinfo=timezone.utc),
                "longitude": 0.0,
                "latitude": 0.0,
                "elevation": 100.0,
                "rx_tx_pitch": 0.0,
                "rx_tx_yaw": 0.0,
                "tp_tx_azimuth": 0.0,
            },
            {
                "time": datetime(2024, 1, 1, 0, 0, 10, tzinfo=timezone.utc),
                "longitude": 10.0,
                "latitude": 10.0,
                "elevation": 80.0,
                "rx_tx_pitch": 10.0,
                "rx_tx_yaw": 10.0,
                "tp_tx_azimuth": 10.0,
            },
        ]
        # both elevations (100, 80) are above sample_elevation=50, so the
        # sign of (elevation - sample_elevation) never changes -- a
        # genuine non-crossing case (unlike sample_elevation=80, which
        # would exactly touch the second point's elevation and register as
        # a crossing via the sign-based diff detection, not exercising
        # this fallback at all). 50 is closer to the second point's diff
        # (30) than the first's (50), so it should clamp to the second.
        result = _interpolate_ro_point(points, 50.0)
        self.assertEqual(result["longitude"], 10.0)
        self.assertEqual(result["elevation"], 80.0)

    def test_longitude_interpolates_along_shortest_path_across_antimeridian(self):
        """
        Test that longitude interpolation wraps across the antimeridian
        along the shortest path, rather than the long way around.
        """
        points = [
            {
                "time": datetime(2024, 1, 1, tzinfo=timezone.utc),
                "longitude": 170.0,
                "latitude": 0.0,
                "elevation": 100.0,
                "rx_tx_pitch": 0.0,
                "rx_tx_yaw": 0.0,
                "tp_tx_azimuth": 0.0,
            },
            {
                "time": datetime(2024, 1, 1, 0, 0, 10, tzinfo=timezone.utc),
                "longitude": -170.0,
                "latitude": 0.0,
                "elevation": 0.0,
                "rx_tx_pitch": 0.0,
                "rx_tx_yaw": 0.0,
                "tp_tx_azimuth": 0.0,
            },
        ]
        result = _interpolate_ro_point(points, 50.0)
        # shortest path from 170 to -170 crosses the antimeridian (180),
        # so the midpoint should be +/-180, not 0
        self.assertAlmostEqual(abs(result["longitude"]), 180.0)


class TestIsRising(unittest.TestCase):
    """
    Unit tests for `_is_rising`.
    """

    @staticmethod
    def _points(elevations, pitch=0.0):
        """
        Builds profile points at the given tangent point elevations (m),
        10 s apart, with a constant transmitter pitch angle (deg).
        """
        return [
            {
                "time": datetime(2024, 1, 1, tzinfo=timezone.utc)
                + timedelta(seconds=10 * i),
                "longitude": 0.0,
                "latitude": 0.0,
                "elevation": elevation,
                "rx_tx_pitch": pitch,
                "rx_tx_yaw": 90.0,
                "tp_tx_azimuth": 0.0,
            }
            for i, elevation in enumerate(elevations)
        ]

    def test_direction_through_sample_elevation(self):
        """
        Test that the direction is that of the tangent point through the
        sample elevation, regardless of the transmitter's pitch angle.
        """
        self.assertFalse(_is_rising(self._points([60e3, -100e3], pitch=0.0), -80e3))
        self.assertTrue(_is_rising(self._points([-100e3, 60e3], pitch=-180.0), -80e3))

    def test_direction_at_first_crossing_of_grazing_profile(self):
        """
        Test that a profile crossing the sample elevation twice (dipping
        below it and rising again) takes the direction of its first crossing,
        at which its time is interpolated.
        """
        self.assertFalse(_is_rising(self._points([60e3, -90e3, 60e3]), -80e3))
        self.assertTrue(_is_rising(self._points([-90e3, 60e3, -90e3]), -80e3))

    def test_direction_from_endpoints_when_never_crossed(self):
        """
        Test that a profile that never crosses the sample elevation takes
        the direction from its first to its last point.
        """
        self.assertTrue(_is_rising(self._points([20e3, 10e3, 50e3]), -80e3))
        self.assertFalse(_is_rising(self._points([50e3, 10e3, 20e3]), -80e3))

    def test_pitch_fallback_for_single_point(self):
        """
        Test that a single point is rising if the transmitter's pitch angle
        is above -90 deg.
        """
        self.assertTrue(_is_rising(self._points([0.0], pitch=-80.0), -80e3))
        self.assertFalse(_is_rising(self._points([0.0], pitch=-100.0), -80e3))


class TestCollectRoObservations(unittest.TestCase):
    """
    Integration tests for `collect_ro_observations`.
    """

    def setUp(self):
        self.receiver = Satellite(
            name="RX",
            orbit=GeneralPerturbationsOrbit.from_tle(
                [
                    "1 25544U 98067A   22171.11255782  .00008307  00000+0  15444-3 0  9992",
                    "2 25544  51.6448 322.0970 0003980 282.3738 231.6559 15.49798078345636",
                ]
            ),
            instruments=[Instrument(name="RO Receiver", field_of_regard=180.0)],
        )
        self.transmitter = Satellite(
            name="TX",
            orbit=GeneralPerturbationsOrbit.from_tle(
                [
                    "1 24876U 97035A   22171.50000000  .00000015  00000-0  00000-0 0  9990",
                    "2 24876  55.0000 100.0000 0100000  90.0000 270.0000  2.00561000123456",
                ]
            ),
            instruments=[Instrument(name="RO Transmitter", field_of_regard=180.0)],
        )
        self.start = datetime(2022, 6, 20, tzinfo=timezone.utc)
        self.end = self.start + timedelta(hours=6)

    def test_collect_ro_observations_empty_for_short_period(self):
        """
        Test that no observations are found for a period too short to
        contain any RO profile.
        """
        results = collect_ro_observations(
            self.receiver,
            self.transmitter,
            self.start,
            self.start + timedelta(seconds=1),
        )
        self.assertTrue(results.empty)

    def test_collect_ro_observations_smaller_max_yaw_is_more_restrictive(self):
        """
        Test that decreasing `max_yaw` excludes profiles found with a larger
        bound (a tighter yaw bound can only exclude profiles, not add new
        ones).
        """
        permissive = collect_ro_observations(
            self.receiver, self.transmitter, self.start, self.end, max_yaw=65
        )
        restrictive = collect_ro_observations(
            self.receiver, self.transmitter, self.start, self.end, max_yaw=30
        )
        self.assertGreater(len(restrictive), 0)
        self.assertLess(len(restrictive), len(permissive))

    def test_collect_ro_observations_respects_range_elevation(self):
        """
        Test that every returned profile's sampled tangent point track
        stays within the requested elevation range.
        """
        range_elevation = (-100e3, 40e3)
        results = collect_ro_observations(
            self.receiver,
            self.transmitter,
            self.start,
            self.end,
            range_elevation=range_elevation,
        )
        self.assertGreater(len(results), 0)
        for geometry in results.geometry:
            for point in geometry.geoms:
                self.assertGreaterEqual(point.z, range_elevation[0])
                self.assertLessEqual(point.z, range_elevation[1])

    def test_collect_ro_observations_multiple_transmitters(self):
        """
        Test that observations from multiple transmitters are those of each
        transmitter, combined and sorted by time.
        """
        transmitter_2 = Satellite(
            name="TX2",
            orbit=GeneralPerturbationsOrbit.from_tle(
                [
                    "1 24876U 97035A   22171.50000000  .00000015  00000-0  00000-0 0  9990",
                    "2 24876  55.0000  50.0000 0100000 200.0000  90.0000  2.00561000123456",
                ]
            ),
            instruments=[Instrument(name="RO Transmitter", field_of_regard=180.0)],
        )
        results = collect_ro_observations(
            self.receiver, [self.transmitter, transmitter_2], self.start, self.end
        )
        counts = results.transmitter.value_counts()
        for transmitter in [self.transmitter, transmitter_2]:
            separate = collect_ro_observations(
                self.receiver, transmitter, self.start, self.end
            )
            self.assertGreater(len(separate), 0)
            self.assertEqual(counts[transmitter.name], len(separate))
        self.assertEqual(len(results), counts.sum())
        self.assertTrue(results.time.is_monotonic_increasing)

    def test_collect_ro_observations_profiles_are_monotonic(self):
        """
        Test that each observation's profile only descends (setting) or only
        ascends (rising), so that it crosses the sample elevation at most once
        (grazing occultations are split where the tangent point turns).
        """
        results = collect_ro_observations(
            self.receiver, self.transmitter, self.start, self.end, max_yaw=90
        )
        self.assertGreater(len(results), 0)
        for _, row in results.iterrows():
            steps = np.diff([point.z for point in row.geometry.geoms])
            if row.is_rising:
                self.assertTrue((steps >= 0).all())
            else:
                self.assertTrue((steps <= 0).all())

    def test_collect_ro_observations_is_rising_follows_profile(self):
        """
        Test that `is_rising` agrees with the direction of each observation's
        sampled profile through the sample elevation (-80 km by default),
        including for transmitters nearly abeam of the receiver.
        """
        results = collect_ro_observations(
            self.receiver, self.transmitter, self.start, self.end, max_yaw=90
        )
        checked = 0
        for _, row in results.iterrows():
            elevations = np.array([point.z for point in row.geometry.geoms])
            crossings = np.nonzero(np.diff(np.sign(elevations + 80e3)))[0]
            if len(crossings) > 0:
                i = crossings[0]
                self.assertEqual(row.is_rising, elevations[i + 1] > elevations[i])
                checked += 1
        self.assertGreater(checked, 0)

    def test_sample_ro_arcs_closes_at_arc_boundary_when_still_in_range(self):
        """
        Test that an observation correctly closes at the sampled arc's own
        boundary, not just via exiting the elevation range -- using an
        effectively unbounded elevation range to guarantee the tangent
        point never leaves it, so the only way the sampled window's single
        observation can end is by reaching the last sample.
        """
        observations = _sample_ro_arcs(
            [self.receiver],
            [self.transmitter],
            [(0, 0, self.start, self.start + timedelta(minutes=5))],
            timedelta(seconds=30),
            (-1e9, 1e9),
        )
        self.assertEqual(len(observations), 1)
        self.assertEqual(len(observations[0]["points"]), 11)

    def test_grazing_occultation_is_split_where_it_turns(self):
        """
        Test that an occultation whose tangent point turns twice within the
        elevation range is three observations, alternately rising and setting,
        each of which starts at the sample at which the previous one ends.
        """
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        receiver, transmitter = (
            Satellite(
                name=name,
                orbit=CircularOrbit(
                    altitude=altitude,
                    inclination=inclination,
                    right_ascension_ascending_node=node,
                    epoch=start,
                ),
            )
            for name, altitude, inclination, node in (
                ("rx", 500e3, 60, 0),
                ("tx", 20200e3, 55, 100),
            )
        )
        results = collect_ro_observations(
            receiver,
            transmitter,
            start + timedelta(hours=4, minutes=30),
            start + timedelta(hours=5, minutes=30),
            max_yaw=90,
        ).sort_values("start")
        self.assertEqual(list(results.is_rising), [True, False, True])
        self.assertEqual(list(results.start[1:]), list(results.end[:-1]))
        profiles = [np.array([p.z for p in g.geoms]) for g in results.geometry]
        for profile, rising in zip(profiles, results.is_rising):
            steps = np.diff(profile)
            self.assertTrue(np.all(steps >= 0 if rising else steps <= 0))
        for before, after in zip(profiles[:-1], profiles[1:]):
            self.assertEqual(before[-1], after[0])


class TestCollectOccultations(unittest.TestCase):
    """
    Unit tests for `collect_occultations`.
    """

    def setUp(self):
        self.start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        self.end = self.start + timedelta(hours=3)
        self.wide = OccultationReceiver(name="Wide", max_yaw=60, sample_elevation=0)
        self.narrow = OccultationReceiver(name="Narrow", max_yaw=30)
        self.receivers = [
            Satellite(
                name=f"RX{i}",
                orbit=CircularOrbit(
                    altitude=520e3,
                    inclination=24,
                    right_ascension_ascending_node=90 * i,
                    epoch=self.start,
                ),
                instruments=[receiver],
            )
            for i, receiver in enumerate([self.wide, self.wide, self.narrow])
        ]
        self.transmitters = [
            Satellite(
                name=f"TX{i}",
                orbit=CircularOrbit(
                    altitude=20200e3,
                    inclination=55,
                    right_ascension_ascending_node=60 * i,
                    epoch=self.start,
                ),
            )
            for i in range(3)
        ]

    def test_equals_each_receiver(self):
        """
        Test that the occultations of receivers with different parameters
        equal those of each receiver with its parameters.
        """
        key = ["receiver", "transmitter", "start"]
        observations = (
            collect_occultations(
                self.receivers, self.transmitters, self.start, self.end
            )
            .sort_values(key)
            .reset_index(drop=True)
        )
        expected = (
            pd.concat(
                [
                    collect_ro_observations(
                        satellite,
                        self.transmitters,
                        self.start,
                        self.end,
                        sample_elevation=satellite.instruments[0].sample_elevation,
                        max_yaw=satellite.instruments[0].max_yaw,
                    )
                    for satellite in self.receivers
                ]
            )
            .sort_values(key)
            .reset_index(drop=True)
        )
        self.assertEqual(set(observations.receiver), {"RX0", "RX1", "RX2"})
        self.assertEqual(
            dict(zip(observations.receiver, observations.instrument)),
            {"RX0": "Wide", "RX1": "Wide", "RX2": "Narrow"},
        )
        pd.testing.assert_frame_equal(observations.drop(columns="instrument"), expected)

    def test_receivers_of_one_satellite(self):
        """
        Test that `instrument_index=None` collects each receiver of a
        satellite, even with the same parameters, and that an index of
        another instrument raises.
        """
        satellite = Satellite(
            name="RX",
            orbit=self.receivers[0].orbit,
            instruments=[
                self.wide,
                Instrument(),
                self.wide.model_copy(update={"name": "Spare"}),
            ],
        )
        observations = collect_occultations(
            satellite, self.transmitters, self.start, self.end, instrument_index=None
        )
        counts = observations.instrument.value_counts()
        self.assertEqual(set(counts.index), {"Wide", "Spare"})
        self.assertEqual(counts["Wide"], counts["Spare"])
        # by default, every receiver, wherever it is in the payload
        self.assertEqual(
            len(
                collect_occultations(satellite, self.transmitters, self.start, self.end)
            ),
            len(observations),
        )
        with self.assertRaisesRegex(ValueError, "not an OccultationReceiver"):
            collect_occultations(
                satellite, self.transmitters, self.start, self.end, instrument_index=1
            )

    def _with_yield(self, recording_yield, constellations=()) -> list[Satellite]:
        """The receivers, with a recording yield."""
        return [
            satellite.model_copy(
                update={
                    "instruments": [
                        satellite.instruments[0].model_copy(
                            update={
                                "recording_yield": recording_yield,
                                "constellations": list(constellations),
                            }
                        )
                    ]
                }
            )
            for satellite in self.receivers
        ]

    @staticmethod
    def _keys(observations: pd.DataFrame) -> set:
        return set(
            zip(
                observations.receiver,
                observations.transmitter,
                observations.is_rising,
                observations.time,
            )
        )

    def test_recording_yield(self):
        """
        Test that receivers record each occultation with their recording yield,
        drawn the same whatever the other receivers and transmitters, unless the
        seed differs.
        """
        everything = collect_occultations(
            self.receivers, self.transmitters, self.start, self.end
        )
        half = collect_occultations(
            self._with_yield(0.5), self.transmitters, self.start, self.end
        )
        self.assertLess(self._keys(half), self._keys(everything))
        self.assertGreater(len(half), 0.25 * len(everything))
        self.assertLess(len(half), 0.75 * len(everything))
        # common random numbers: each receiver and transmitter analyzed alone
        alone = pd.concat(
            [
                collect_occultations(receiver, transmitter, self.start, self.end)
                for receiver in self._with_yield(0.5)
                for transmitter in self.transmitters
            ]
        )
        self.assertEqual(self._keys(alone), self._keys(half))
        reseeded = collect_occultations(
            self._with_yield(0.5), self.transmitters, self.start, self.end, seed=1
        )
        self.assertNotEqual(self._keys(reseeded), self._keys(half))
        setting = collect_occultations(
            self._with_yield(RecordingYield(setting=1, rising=0)),
            self.transmitters,
            self.start,
            self.end,
        )
        self.assertEqual(
            self._keys(setting),
            self._keys(everything[~everything.is_rising.astype(bool)]),
        )
        none = collect_occultations(
            self._with_yield(0), self.transmitters, self.start, self.end
        )
        self.assertTrue(none.empty)
        self.assertIn("instrument", none.columns)

    def test_recording_yield_by_constellation(self):
        """
        Test that a recording yield by constellation identifies transmitters as
        catalog spacecraft, by their names: the occultations of constellations
        not tracked are not recorded, and those of transmitters that are not
        catalog spacecraft are all recorded, with a warning.
        """
        transmitters = [
            satellite.model_copy(update={"name": name})
            for satellite, name in zip(
                self.transmitters,
                ["GPS BIIR-5", "GPS BIIR-8", "Cosmos 2433 (GLONASS 720)"],
            )
        ]
        everything = collect_occultations(
            self.receivers, transmitters, self.start, self.end
        )
        gps = collect_occultations(
            self._with_yield({"gps": 1, "glonass": 0}, ["gps", "glonass"]),
            transmitters,
            self.start,
            self.end,
        )
        self.assertEqual(
            self._keys(gps),
            self._keys(everything[everything.transmitter.str.startswith("GPS")]),
        )
        # a receiver tracking GPS only records no GLONASS occultations
        tracked = collect_occultations(
            self._with_yield({"gps": 1}, ["gps"]), transmitters, self.start, self.end
        )
        self.assertEqual(self._keys(tracked), self._keys(gps))
        # transmitters that are not catalog spacecraft: every occultation
        with self.assertWarnsRegex(UserWarning, "not catalog spacecraft") as caught:
            unknown = collect_occultations(
                self._with_yield({"gps": 0}, ["gps"]),
                self.transmitters,
                self.start,
                self.end,
            )
        self.assertEqual(os.path.normcase(caught.filename), os.path.normcase(__file__))
        self.assertEqual(
            self._keys(unknown),
            self._keys(
                collect_occultations(
                    self.receivers, self.transmitters, self.start, self.end
                )
            ),
        )
        with self.assertRaisesRegex(ValueError, "not a catalog navigation system"):
            collect_occultations(
                self._with_yield({"gps": 0.5, "nonesuch": 0.5}, ["gps", "nonesuch"]),
                transmitters,
                self.start,
                self.end,
            )

    def test_type_of_is_rising_without_occultations(self):
        """
        Test that `is_rising` is a column of booleans also without any.
        """
        results = collect_occultations(
            self.receivers,
            self.transmitters,
            self.start,
            self.start + timedelta(milliseconds=1),
        )
        self.assertEqual(len(results), 0)
        self.assertEqual(results.is_rising.dtype, bool)

    def test_no_period(self):
        """
        Test that a period without a duration has no occultations.
        """
        results = collect_occultations(
            self.receivers, self.transmitters, self.start, self.start
        )
        self.assertEqual(len(results), 0)


if __name__ == "__main__":
    unittest.main()
