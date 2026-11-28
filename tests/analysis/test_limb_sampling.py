"""
Unit tests for the limb sounding coverage analysis functions in tatc.analysis.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
from shapely.geometry import MultiPoint
from shapely.geometry import Point as ShapelyPoint
from skyfield.api import wgs84
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric
from skyfield.units import Distance, Velocity

from tatc.analysis import (
    ScanDirection,
    collect_limb_observations,
    collect_limb_soundings,
    collect_observations,
    collect_orbit_track,
    compute_observation_quality,
)
from tatc.analysis.limb_sampling import (
    _constant_rate_scan_fractions,
    _default_scan_direction,
    _interpolate_limb_point,
    _limb_tangent_point,
    _sample_limb_scan,
)
from tatc.constants import EARTH_MEAN_RADIUS, timescale
from tatc.schemas import (
    Instrument,
    InstrumentPerformance,
    LimbSounder,
    Point,
    Satellite,
    ScanStart,
    SunSynchronousOrbit,
)
from tatc.utils.ellipsoid import rectangular_to_geodetic

from .common import IssConstellationTestCase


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


class TestLimbTangentPoint(unittest.TestCase):
    """
    Unit tests for `_limb_tangent_point`.
    """

    def setUp(self):
        self.t = timescale.from_datetime(datetime(2024, 1, 1, tzinfo=timezone.utc))
        # circular-orbit-like configuration (position along +x, velocity
        # along +y): V along +y, N (orbit normal) along +z, B along +x,
        # coinciding with the position direction exactly in this case.
        self.sat_altitude = 700e3
        self.r_sat = EARTH_MEAN_RADIUS + self.sat_altitude
        self.sat = _make_geocentric(
            [[self.r_sat], [0], [0]], [[0], [7.5e3], [0]], self.t
        )

    def test_zero_elevation_azimuth_looks_along_velocity(self):
        """
        Test that scanning for a target elevation equal to the satellite's
        own geodetic altitude (a purely horizontal view, el=0) with
        scan_azimuth=0 (looking along velocity) yields a tangent point at
        the satellite's own position -- the degenerate case where the ray
        is tangent to the surface of constant geodetic altitude exactly at
        the satellite. (Altitude varies only quadratically with distance
        along a near-horizontal ray, so the position tolerance is loose.)
        """
        sat_geodetic_altitude = rectangular_to_geodetic(
            itrs.rotation_at(self.t) @ np.array([self.r_sat, 0, 0])
        )[2]
        tp_p, in_domain = _limb_tangent_point(self.sat, 0.0, [sat_geodetic_altitude])
        self.assertTrue(in_domain[0])
        np.testing.assert_allclose(tp_p.ravel(), [self.r_sat, 0, 0], atol=500)

    def test_achieved_geodetic_altitude_matches_target(self):
        """
        Test that the tangent point's WGS 84 geodetic altitude (computed
        independently by Skyfield) matches each requested elevation, for
        several viewing azimuths and for satellites over the equator and
        at mid-latitude -- where a spherical mean-radius approximation
        would be off by several kilometers.
        """
        r = self.r_sat
        mid_latitude_sat = _make_geocentric(
            [[r * np.cos(np.radians(45))], [0], [r * np.sin(np.radians(45))]],
            [[0], [7.5e3], [0]],
            self.t,
        )
        for name, sat in [("equator", self.sat), ("mid-latitude", mid_latitude_sat)]:
            for azimuth in [0.0, 45.0, 90.0, 180.0, 270.0]:
                for target_elevation in [0.0, 50e3, 100e3, 300e3]:
                    with self.subTest(
                        sat=name, azimuth=azimuth, target_elevation=target_elevation
                    ):
                        tp_p, in_domain = _limb_tangent_point(
                            sat, azimuth, [target_elevation]
                        )
                        self.assertTrue(in_domain[0])
                        achieved = wgs84.geographic_position_of(
                            Geocentric(Distance(m=tp_p).au, None, self.t)
                        ).elevation.m
                        np.testing.assert_allclose(
                            achieved, target_elevation, atol=1e-2
                        )

    def test_tangent_point_is_minimum_geodetic_altitude_along_ray(self):
        """
        Test that the tangent point is the point of minimum WGS 84 geodetic
        altitude along the viewing ray (not merely the point closest to the
        Earth's center), by densely sampling the ray on either side of it.
        """
        r = self.r_sat
        sat = _make_geocentric(
            [[r * np.cos(np.radians(40))], [0], [r * np.sin(np.radians(40))]],
            [[0], [7.5e3], [0]],
            self.t,
        )
        sat_p = np.array(sat.position.m).ravel()
        rotation = itrs.rotation_at(self.t)
        for azimuth in [0.0, 90.0, 180.0]:
            with self.subTest(azimuth=azimuth):
                tp_p, _ = _limb_tangent_point(sat, azimuth, [30e3])
                tp_p = tp_p.ravel()
                d = (tp_p - sat_p) / np.linalg.norm(tp_p - sat_p)
                offsets = np.linspace(-50e3, 50e3, 20001)
                ray = tp_p[:, np.newaxis] + offsets * d[:, np.newaxis]
                altitudes = rectangular_to_geodetic(rotation @ ray)[2]
                # minimum sits at the reported tangent point (5 m sampling)
                self.assertLess(abs(offsets[np.argmin(altitudes)]), 100.0)
                self.assertLess(
                    rectangular_to_geodetic(rotation @ tp_p)[2] - altitudes.min(), 1e-3
                )
                # whereas the geocentric closest approach is well off it
                geocentric_offset = -np.dot(tp_p, d)
                self.assertGreater(abs(geocentric_offset), 5e3)

    def test_target_above_satellite_altitude_is_out_of_domain(self):
        """
        Test that a requested elevation at or above the satellite's own
        altitude has no valid viewing angle and is flagged out of domain.
        """
        _, in_domain = _limb_tangent_point(self.sat, 90.0, [self.sat_altitude + 1e3])
        self.assertFalse(in_domain[0])

    def test_cross_track_azimuth_stays_perpendicular_to_velocity(self):
        """
        Test that a scan_azimuth=90 (cross-track) tangent point lies in
        the plane orthogonal to velocity (here the x-z plane, since
        velocity is along +y), i.e. has no y-component.
        """
        tp_p, in_domain = _limb_tangent_point(self.sat, 90.0, [0.0])
        self.assertTrue(in_domain[0])
        self.assertAlmostEqual(tp_p.ravel()[1], 0.0, places=6)

    def test_vectorizes_across_multiple_samples(self):
        """
        Test that passing multiple satellite samples and target elevations
        (one column of `sat_pv` per target elevation) produces the same
        results as calling the function once per sample.
        """
        sat_multi = _make_geocentric(
            [[self.r_sat, self.r_sat], [0, 0], [0, 0]],
            [[0, 0], [7.5e3, 7.5e3], [0, 0]],
            timescale.from_datetimes([self.t.utc_datetime(), self.t.utc_datetime()]),
        )
        tp_p, in_domain = _limb_tangent_point(sat_multi, 90.0, [0.0, 100e3])
        tp_p_0, in_domain_0 = _limb_tangent_point(self.sat, 90.0, [0.0])
        tp_p_1, in_domain_1 = _limb_tangent_point(self.sat, 90.0, [100e3])
        np.testing.assert_allclose(tp_p[:, 0], tp_p_0.ravel(), atol=1e-6)
        np.testing.assert_allclose(tp_p[:, 1], tp_p_1.ravel(), atol=1e-6)
        self.assertEqual(list(in_domain), [in_domain_0[0], in_domain_1[0]])


class TestConstantRateScanFractions(unittest.TestCase):
    """
    Unit tests for `_constant_rate_scan_fractions`.
    """

    def test_uniform_values_give_uniform_fractions(self):
        """
        Test that evenly-spaced values are reached at evenly-spaced
        fractions of elapsed time.
        """
        fractions = _constant_rate_scan_fractions(np.array([0.0, 1.0, 2.0, 3.0]))
        np.testing.assert_allclose(fractions, [0.0, 1 / 3, 2 / 3, 1.0])

    def test_nonuniform_values_give_fractions_proportional_to_change(self):
        """
        Test that unevenly-spaced values are reached at fractions
        proportional to their cumulative absolute change, not their
        position in the sequence -- a value reached after a large jump
        arrives at a proportionally later fraction than one reached after
        a small jump.
        """
        # jumps of 1, 4, 5 -> total 10 -> cumulative fractions 0, .1, .5, 1
        fractions = _constant_rate_scan_fractions(np.array([0.0, 1.0, 5.0, 10.0]))
        np.testing.assert_allclose(fractions, [0.0, 0.1, 0.5, 1.0])

    def test_uses_path_length_not_net_displacement(self):
        """
        Test that a non-monotonic sequence is timed by its total absolute
        path length (as a constant-speed process would take), not by net
        displacement -- e.g. a value that doubles back over already-
        covered ground still takes time to do so.
        """
        # up 5, down 5, up 5 -> total path length 15
        fractions = _constant_rate_scan_fractions(np.array([0.0, 5.0, 0.0, 5.0]))
        np.testing.assert_allclose(fractions, [0.0, 1 / 3, 2 / 3, 1.0])

    def test_all_equal_values_falls_back_to_even_spacing(self):
        """
        Test that a sequence with no change at all (a degenerate case with
        no meaningful rate to infer) falls back to even time spacing
        rather than dividing by zero.
        """
        fractions = _constant_rate_scan_fractions(np.array([5.0, 5.0, 5.0]))
        np.testing.assert_allclose(fractions, [0.0, 0.5, 1.0])

    def test_single_value_is_a_single_zero_fraction(self):
        """
        Test that a single-value sequence is trivially reached at
        fraction zero.
        """
        fractions = _constant_rate_scan_fractions(np.array([5.0]))
        np.testing.assert_allclose(fractions, [0.0])


class TestDefaultScanDirection(unittest.TestCase):
    """
    Unit tests for `_default_scan_direction`.
    """

    def test_forward_azimuth_defaults_upward(self):
        """
        Test that azimuths closer to 0 deg (forward-looking) than 180 deg
        default to an upward scan.
        """
        for azimuth in [0.0, 1.0, 45.0, 89.0, -45.0, 271.0]:
            with self.subTest(azimuth=azimuth):
                self.assertEqual(_default_scan_direction(azimuth), ScanDirection.UPWARD)

    def test_rearward_azimuth_defaults_downward(self):
        """
        Test that azimuths closer to 180 deg (rearward-looking) than 0 deg
        default to a downward scan.
        """
        for azimuth in [180.0, 179.0, 91.0, 135.0, 225.0, -135.0]:
            with self.subTest(azimuth=azimuth):
                self.assertEqual(
                    _default_scan_direction(azimuth), ScanDirection.DOWNWARD
                )

    def test_exactly_sideways_defaults_upward(self):
        """
        Test that azimuths exactly equidistant from 0 and 180 deg (90 and
        270 deg) default to upward, per the documented tie-break.
        """
        self.assertEqual(_default_scan_direction(90.0), ScanDirection.UPWARD)
        self.assertEqual(_default_scan_direction(270.0), ScanDirection.UPWARD)
        self.assertEqual(_default_scan_direction(-90.0), ScanDirection.UPWARD)


class TestInterpolateLimbPoint(unittest.TestCase):
    """
    Unit tests for `_interpolate_limb_point`.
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
                "elevation": 0.0,
            },
            {
                "time": datetime(2024, 1, 1, 0, 0, 10, tzinfo=timezone.utc),
                "longitude": 10.0,
                "latitude": 10.0,
                "elevation": 100.0,
            },
        ]
        result = _interpolate_limb_point(points, 50.0)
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
            },
            {
                "time": datetime(2024, 1, 1, 0, 0, 10, tzinfo=timezone.utc),
                "longitude": 10.0,
                "latitude": 10.0,
                "elevation": 80.0,
            },
        ]
        result = _interpolate_limb_point(points, 50.0)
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
            },
            {
                "time": datetime(2024, 1, 1, 0, 0, 10, tzinfo=timezone.utc),
                "longitude": -170.0,
                "latitude": 0.0,
                "elevation": 0.0,
            },
        ]
        result = _interpolate_limb_point(points, 50.0)
        self.assertAlmostEqual(abs(result["longitude"]), 180.0)


class TestSampleLimbScanTiming(IssConstellationTestCase):
    """
    Integration tests verifying `_sample_limb_scan`'s constant-angular-rate
    timing model.
    """

    def test_larger_angular_gap_gets_more_elapsed_time(self):
        """
        Test that, for elevations with a much larger jump in viewing angle
        between the first two samples than the last two, the elapsed time
        for that first jump is correspondingly much larger -- unlike an
        "equal time per requested elevation" model, which would have split
        the scan duration evenly regardless of angular spacing.
        """
        start = datetime(2022, 6, 20, tzinfo=timezone.utc)
        scan_duration = timedelta(seconds=30)
        # a large angular gap from 0 to 300 km, followed by a much smaller
        # one from 300 to 350 km (for this ISS-like orbit: roughly 9.3 deg
        # vs 2.5 deg)
        points = _sample_limb_scan(
            self.satellite, start, 90.0, [0.0, 300e3, 350e3], scan_duration
        )
        self.assertEqual(len(points), 3)
        first_gap = (points[1]["time"] - points[0]["time"]).total_seconds()
        second_gap = (points[2]["time"] - points[1]["time"]).total_seconds()
        self.assertGreater(first_gap, 3.5 * second_gap)
        self.assertAlmostEqual(
            first_gap + second_gap, scan_duration.total_seconds(), places=6
        )


class TestCollectLimbObservations(IssConstellationTestCase):
    """
    Integration tests for `collect_limb_observations`.
    """

    def setUp(self):
        super().setUp()
        self.times = [
            datetime(2022, 6, 20, hour, tzinfo=timezone.utc) for hour in range(3)
        ]
        self.scan_elevations = [0.0, 20e3, 40e3, 60e3, 80e3, 100e3]
        self.scan_duration = timedelta(seconds=5)

    def test_collect_limb_observations_returns_results(self):
        """
        Test that limb observations are found for a satellite in an
        ISS-like orbit.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        self.assertFalse(results.empty)
        self.assertTrue((results.satellite == "Test").all())
        self.assertEqual(len(results), len(self.times))

    def test_collect_limb_observations_geometry_types(self):
        """
        Test that each scan's `geometry` is a MultiPoint (the full swept
        track) and `position` is a single Point (the interpolated
        representative sample), both 3D (lon/lat/elevation).
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        self.assertGreater(len(results), 0)
        for geometry in results.geometry:
            self.assertIsInstance(geometry, MultiPoint)
        for position in results.position:
            self.assertIsInstance(position, ShapelyPoint)
            self.assertTrue(position.has_z)

    def test_collect_limb_observations_point_count_matches_scan_elevations(self):
        """
        Test that each scan's track has one point per requested elevation,
        since every requested elevation is well below an ISS-altitude
        satellite's own altitude (all in domain).
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        for geometry in results.geometry:
            self.assertEqual(len(geometry.geoms), len(self.scan_elevations))

    def test_collect_limb_observations_start_end_bracket_time(self):
        """
        Test that the representative `time` always falls within the
        scan's `start`/`end` bounds.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        self.assertTrue((results.start <= results.time).all())
        self.assertTrue((results.time <= results.end).all())

    def test_collect_limb_observations_default_sample_elevation_is_midpoint(self):
        """
        Test that omitting `sample_elevation` selects a representative
        point near the midpoint of the requested `scan_elevations` range.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        midpoint = (min(self.scan_elevations) + max(self.scan_elevations)) / 2
        for position in results.position:
            self.assertAlmostEqual(position.z, midpoint, delta=1e3)

    def test_collect_limb_observations_all_elevations_above_altitude_is_empty(self):
        """
        Test that a scan requesting only elevations above the satellite's
        own altitude produces no rows at all.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=[10_000e3, 20_000e3],
            scan_duration=self.scan_duration,
        )
        self.assertTrue(results.empty)

    def test_collect_limb_observations_empty_for_no_times(self):
        """
        Test that requesting no scan start times produces an empty result.
        """
        results = collect_limb_observations(
            self.satellite,
            [],
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        self.assertTrue(results.empty)

    def test_collect_limb_observations_sorted_by_time(self):
        """
        Test that results are sorted by the representative `time`.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        self.assertTrue(results.time.is_monotonic_increasing)

    def test_collect_limb_observations_bottom_to_top_ascends(self):
        """
        Test that a UPWARD scan visits tangent points
        in ascending elevation order.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
            scan_direction=ScanDirection.UPWARD,
        )
        for geometry in results.geometry:
            elevations = [point.z for point in geometry.geoms]
            self.assertEqual(elevations, sorted(elevations))

    def test_collect_limb_observations_top_to_bottom_descends(self):
        """
        Test that a DOWNWARD scan visits tangent points in descending
        elevation order -- the reverse of UPWARD.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
            scan_direction=ScanDirection.DOWNWARD,
        )
        for geometry in results.geometry:
            elevations = [point.z for point in geometry.geoms]
            self.assertEqual(elevations, sorted(elevations, reverse=True))

    def test_collect_limb_observations_scan_direction_ignores_input_order(self):
        """
        Test that scan_direction determines sweep order regardless of the
        order scan_elevations was originally given in -- an unsorted input
        list still produces a properly ordered scan.
        """
        shuffled = [60e3, 0.0, 100e3, 20e3, 80e3, 40e3]
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=shuffled,
            scan_duration=self.scan_duration,
            scan_direction=ScanDirection.UPWARD,
        )
        for geometry in results.geometry:
            elevations = [point.z for point in geometry.geoms]
            self.assertEqual(elevations, sorted(elevations))

    def test_collect_limb_observations_start_is_earliest_regardless_of_direction(self):
        """
        Test that `start`/`end` always reflect the chronologically first
        and last sample -- for DOWNWARD this is the highest elevation
        first, not the lowest.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=90.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
            scan_direction=ScanDirection.DOWNWARD,
        )
        for _, row in results.iterrows():
            points = list(row.geometry.geoms)
            self.assertEqual(points[0].z, max(p.z for p in points))
            self.assertEqual(points[-1].z, min(p.z for p in points))

    def test_collect_limb_observations_default_direction_from_forward_azimuth(self):
        """
        Test that omitting scan_direction for a forward-looking azimuth
        (0 deg, e.g. MLS) defaults to an upward (ascending) scan.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=0.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        for geometry in results.geometry:
            elevations = [point.z for point in geometry.geoms]
            self.assertEqual(elevations, sorted(elevations))

    def test_collect_limb_observations_default_direction_from_rearward_azimuth(self):
        """
        Test that omitting scan_direction for a rearward-looking azimuth
        (180 deg) defaults to a downward (descending) scan.
        """
        results = collect_limb_observations(
            self.satellite,
            self.times,
            scan_azimuth=180.0,
            scan_elevations=self.scan_elevations,
            scan_duration=self.scan_duration,
        )
        for geometry in results.geometry:
            elevations = [point.z for point in geometry.geoms]
            self.assertEqual(elevations, sorted(elevations, reverse=True))


class TestLimbObservationsOfSatellites(IssConstellationTestCase):
    """
    Unit tests for the limb observations of several satellites.
    """

    def test_satellites_equal_each_satellite(self):
        """
        Test that the limb observations of several satellites equal those of
        each satellite, concatenated and sorted by time.
        """
        members = self.constellation.generate_members()
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(seconds=30 * i)
            for i in range(20)
        ]
        elevations = list(np.linspace(0, 90e3, 10))
        observations = collect_limb_observations(
            members, times, 0, elevations, timedelta(seconds=20)
        )
        expected = (
            pd.concat(
                [
                    collect_limb_observations(
                        m, times, 0, elevations, timedelta(seconds=20)
                    )
                    for m in members
                ]
            )
            .sort_values("time", kind="stable")
            .reset_index(drop=True)
        )
        self.assertEqual(len(observations.index), len(members) * len(times))
        pd.testing.assert_frame_equal(observations, expected)


class TestCollectLimbSoundings(unittest.TestCase):
    """
    Unit tests for `collect_limb_soundings`.
    """

    def setUp(self):
        self.start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        self.end = self.start + timedelta(minutes=10)
        self.elevations = [10e3, 30e3, 50e3, 70e3, 90e3]
        self.sounder = LimbSounder(
            name="Limb",
            scan_azimuth=90,
            scan_elevations=self.elevations,
            scan_duration=timedelta(seconds=15),
            scans=[
                ScanStart(direction="upward"),
                ScanStart(offset=timedelta(seconds=40), direction="downward"),
            ],
            cycle_period=timedelta(seconds=80),
            sample_elevation=30e3,
            performance=InstrumentPerformance(
                reference_altitude=700e3, ground_sample_distance=2000
            ),
        )
        self.orbit = SunSynchronousOrbit(
            altitude=700e3, equator_crossing_time="13:30", epoch=self.start
        )
        self.satellite = Satellite(
            name="S", orbit=self.orbit, instruments=[Instrument(), self.sounder]
        )

    def test_equals_scans_of_each_direction(self):
        """
        Test that the soundings equal the scans of each direction, started at
        the times of the sounder's cycle, with the sounder's name.
        """
        observations = collect_limb_soundings(
            self.satellite, self.start, self.end, instrument_index=1
        )
        expected = (
            pd.concat(
                [
                    collect_limb_observations(
                        self.satellite,
                        times,
                        90,
                        self.elevations,
                        timedelta(seconds=15),
                        scan_direction=direction,
                        sample_elevation=30e3,
                    )
                    for direction, times in self.sounder.get_scan_times(
                        self.start, self.end
                    ).items()
                ],
                ignore_index=True,
            )
            .sort_values("time", kind="stable")
            .reset_index(drop=True)
        )
        self.assertEqual(len(observations.index), 15)
        self.assertTrue((observations.instrument == "Limb").all())
        pd.testing.assert_frame_equal(observations.drop(columns="instrument"), expected)

    def test_every_limb_sounder(self):
        """
        Test that `instrument_index=None` collects every limb sounder of each
        satellite, and that an index of another instrument raises.
        """
        other = self.sounder.model_copy(update={"name": "Other"})
        satellite = Satellite(
            name="S",
            orbit=self.orbit,
            instruments=[self.sounder, Instrument(), other],
        )
        observations = collect_limb_soundings(
            satellite, self.start, self.end, instrument_index=None
        )
        self.assertEqual(
            observations.instrument.value_counts().to_dict(), {"Limb": 15, "Other": 15}
        )
        # by default, every limb sounder, wherever it is in the payload
        self.assertEqual(
            len(collect_limb_soundings(satellite, self.start, self.end)),
            len(observations),
        )
        with self.assertRaisesRegex(ValueError, "not a LimbSounder"):
            collect_limb_soundings(satellite, self.start, self.end, instrument_index=1)
        empty = collect_limb_soundings(
            Satellite(name="T", orbit=self.orbit),
            self.start,
            self.end,
            instrument_index=None,
        )
        self.assertTrue(empty.empty)
        self.assertIn("instrument", empty.columns)

    def test_views_of_targets_skip_sounders(self):
        """
        Test that analyses of views of targets reject a sounder's index and
        skip sounders for every instrument.
        """
        point = Point(id=0, latitude=0, longitude=0)
        with self.assertRaisesRegex(ValueError, "collect_limb_soundings"):
            collect_observations(
                point, self.satellite, self.start, self.end, instrument_index=1
            )
        observations = collect_observations(
            point,
            self.satellite,
            self.start,
            self.start + timedelta(days=1),
            instrument_index=None,
        )
        self.assertGreater(len(observations.index), 0)
        self.assertTrue((observations.instrument == "Default").all())

    def test_orbit_track_of_sounder(self):
        """
        Test that the orbit track of a satellite includes its sounders, with no
        swath and always valid.
        """
        track = collect_orbit_track(
            self.satellite, [self.start, self.end], instrument_index=None
        )
        sounder = track[track.instrument == "Limb"]
        self.assertEqual(len(sounder.index), 2)
        self.assertTrue(sounder.swath_width.isna().all())
        self.assertTrue(sounder.valid_obs.all())
        self.assertEqual(set(track.instrument), {"Default", "Limb"})

    def test_quality_of_soundings(self):
        """
        Test that soundings have the sounder's performance but no samples.
        """
        observations = collect_limb_soundings(
            self.satellite, self.start, self.end, instrument_index=1
        )
        quality = compute_observation_quality(observations, self.satellite)
        self.assertTrue(quality.sample_along.isna().all())
        self.assertTrue(quality.scan_angle.isna().all())
        self.assertTrue((quality.platform_range > 0).all())
        self.assertTrue((quality.ground_sample_distance > 2000).all())


if __name__ == "__main__":
    unittest.main()
