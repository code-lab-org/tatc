"""
Unit tests for the orbit track analysis functions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import Polygon
from skyfield.api import EarthSatellite, wgs84
from skyfield.framelib import itrs

from tatc.analysis import OrbitCoordinate, OrbitOutput, collect_orbit_track
from tatc.constants import de421, timescale

from .common import ISS_TLE, IssConstellationTestCase


class TestOrbitTrackAnalysis(IssConstellationTestCase):
    """
    Unit tests for the orbit track analysis functions.
    """

    def test_collect_orbit_track_empty(self):
        """
        Test that orbit track collection returns an empty DataFrame when no times are provided.
        """
        self.assertTrue(collect_orbit_track(self.satellite, []).empty)

    def test_collect_orbit_track_wgs84_altitude_matches_published_iss_range(self):
        """
        Test that the WGS84 orbit track altitude falls within the ISS's
        publicly reported operating altitude range (~330-460 km), confirming
        the reported height is the satellite's own altitude rather than a
        zero-elevation ground point or the `elevation` parameter.
        """
        results = collect_orbit_track(
            self.satellite,
            [
                datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
                for i in range(10)
            ],
        )
        for point in results.geometry:
            self.assertGreater(point.z, 330e3)
            self.assertLess(point.z, 460e3)

    def test_collect_orbit_track_elevation_only_affects_swath_width(self):
        """
        Test that the `elevation` parameter changes the computed swath width
        but does not change the reported WGS84 position, which always
        reflects the satellite's true altitude.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        results_low = collect_orbit_track(self.satellite, times, elevation=0)
        results_high = collect_orbit_track(self.satellite, times, elevation=100e3)
        for p_low, p_high in zip(results_low.geometry, results_high.geometry):
            self.assertAlmostEqual(p_low.x, p_high.x)
            self.assertAlmostEqual(p_low.y, p_high.y)
            self.assertAlmostEqual(p_low.z, p_high.z)
        self.assertTrue(
            (results_low.swath_width.values != results_high.swath_width.values).all()
        )

    def test_collect_orbit_track_ecef_roundtrips_to_wgs84(self):
        """
        Test that the ECEF coordinate output, converted back to geodetic
        longitude/latitude/height using an independent pyproj transform,
        matches the directly-computed WGS84 output for the same times.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        wgs84_results = collect_orbit_track(
            self.satellite, times, coordinates=OrbitCoordinate.WGS84
        )
        ecef_results = collect_orbit_track(
            self.satellite, times, coordinates=OrbitCoordinate.ECEF
        )
        to_wgs84 = Transformer.from_crs("EPSG:4978", "EPSG:4326", always_xy=True)
        for wgs84_point, ecef_point in zip(
            wgs84_results.geometry, ecef_results.geometry
        ):
            lon, lat, height = to_wgs84.transform(
                ecef_point.x, ecef_point.y, ecef_point.z
            )
            self.assertAlmostEqual(lon, wgs84_point.x, places=6)
            self.assertAlmostEqual(lat, wgs84_point.y, places=6)
            self.assertAlmostEqual(height, wgs84_point.z, places=2)

    def test_collect_orbit_track_crs_by_coordinates(self):
        """
        Test that the returned GeoDataFrame's CRS matches the requested
        coordinate system: geographic degrees for WGS84, geocentric meters
        for ECEF, and unset for ECI (an inertial, time-varying frame with
        no fixed EPSG code).
        """
        times = [datetime(2022, 6, 1, tzinfo=timezone.utc)]
        self.assertEqual(
            collect_orbit_track(
                self.satellite, times, coordinates=OrbitCoordinate.WGS84
            ).crs.to_string(),
            "EPSG:4326",
        )
        self.assertEqual(
            collect_orbit_track(
                self.satellite, times, coordinates=OrbitCoordinate.ECEF
            ).crs.to_string(),
            "EPSG:4978",
        )
        self.assertIsNone(
            collect_orbit_track(
                self.satellite, times, coordinates=OrbitCoordinate.ECI
            ).crs
        )

    def test_collect_orbit_track_mask_filters_consistently_across_coordinates(self):
        """
        Test that a mask (always interpreted in WGS84 lon/lat) filters the
        same set of times regardless of the requested output `coordinates`.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * i)
            for i in range(20)
        ]
        mask = Polygon([[-90, 45], [90, 45], [90, -45], [-90, -45]])
        wgs84_times = list(
            collect_orbit_track(
                self.satellite, times, mask=mask, coordinates=OrbitCoordinate.WGS84
            ).time
        )
        ecef_times = list(
            collect_orbit_track(
                self.satellite, times, mask=mask, coordinates=OrbitCoordinate.ECEF
            ).time
        )
        eci_times = list(
            collect_orbit_track(
                self.satellite, times, mask=mask, coordinates=OrbitCoordinate.ECI
            ).time
        )
        self.assertTrue(0 < len(wgs84_times) < len(times))
        self.assertEqual(wgs84_times, ecef_times)
        self.assertEqual(wgs84_times, eci_times)

    def test_collect_orbit_track_velocity_eci_matches_published_iss_speed(self):
        """
        Test that the ECI velocity magnitude matches the ISS's publicly
        reported orbital speed of approximately 7.66 km/s.
        """
        results = collect_orbit_track(
            self.satellite,
            [
                datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
                for i in range(10)
            ],
            coordinates=OrbitCoordinate.ECI,
            orbit_output=OrbitOutput.POSITION_VELOCITY,
        )
        for velocity in results.velocity:
            speed = np.linalg.norm([velocity.x, velocity.y, velocity.z])
            self.assertGreater(speed, 7.5e3)
            self.assertLess(speed, 7.8e3)

    def test_collect_orbit_track_velocity_eci_faster_than_ecef(self):
        """
        Test that the inertial (ECI) speed exceeds the Earth-fixed (ECEF)
        speed, as expected for this prograde (51.6 deg inclination) orbit
        where Earth's rotation partially cancels the satellite's ground-
        relative motion.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        eci_results = collect_orbit_track(
            self.satellite,
            times,
            coordinates=OrbitCoordinate.ECI,
            orbit_output=OrbitOutput.POSITION_VELOCITY,
        )
        ecef_results = collect_orbit_track(
            self.satellite,
            times,
            coordinates=OrbitCoordinate.ECEF,
            orbit_output=OrbitOutput.POSITION_VELOCITY,
        )
        for eci_velocity, ecef_velocity in zip(
            eci_results.velocity, ecef_results.velocity
        ):
            eci_speed = np.linalg.norm([eci_velocity.x, eci_velocity.y, eci_velocity.z])
            ecef_speed = np.linalg.norm(
                [ecef_velocity.x, ecef_velocity.y, ecef_velocity.z]
            )
            self.assertGreater(eci_speed, ecef_speed)

    def test_collect_orbit_track_velocity_wgs84_enu_matches_ecef_magnitude(self):
        """
        Test that the WGS84 East/North/Up velocity has the same magnitude as
        the ECEF velocity it is rotated from, since a rotation preserves
        vector length.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        wgs84_results = collect_orbit_track(
            self.satellite,
            times,
            coordinates=OrbitCoordinate.WGS84,
            orbit_output=OrbitOutput.POSITION_VELOCITY,
        )
        ecef_results = collect_orbit_track(
            self.satellite,
            times,
            coordinates=OrbitCoordinate.ECEF,
            orbit_output=OrbitOutput.POSITION_VELOCITY,
        )
        for enu_velocity, ecef_velocity in zip(
            wgs84_results.velocity, ecef_results.velocity
        ):
            enu_speed = np.linalg.norm([enu_velocity.x, enu_velocity.y, enu_velocity.z])
            ecef_speed = np.linalg.norm(
                [ecef_velocity.x, ecef_velocity.y, ecef_velocity.z]
            )
            self.assertAlmostEqual(enu_speed, ecef_speed, places=3)

    def test_collect_orbit_track_swath_width_independent_of_coordinates(self):
        """
        Test that `swath_width` is the same regardless of the requested
        output `coordinates`, since it depends only on the satellite's
        altitude and the `elevation` parameter, not the output frame.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        wgs84_widths = collect_orbit_track(
            self.satellite, times, coordinates=OrbitCoordinate.WGS84
        ).swath_width.values
        ecef_widths = collect_orbit_track(
            self.satellite, times, coordinates=OrbitCoordinate.ECEF
        ).swath_width.values
        eci_widths = collect_orbit_track(
            self.satellite, times, coordinates=OrbitCoordinate.ECI
        ).swath_width.values
        np.testing.assert_allclose(wgs84_widths, ecef_widths)
        np.testing.assert_allclose(wgs84_widths, eci_widths)

    def test_collect_orbit_track_mask_excludes_all_points_returns_empty(self):
        """
        Test that a mask entirely disjoint from the orbit track returns an
        empty DataFrame, rather than one with zero rows but a different
        schema.
        """
        mask = Polygon([[10, 89], [11, 89], [11, 89.5], [10, 89.5]])
        results = collect_orbit_track(
            self.satellite,
            [
                datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
                for i in range(10)
            ],
            mask=mask,
        )
        self.assertTrue(results.empty)

    def test_collect_orbit_track_sat_sunlit(self):
        """
        Test that `sat_sunlit` is whether the satellite is outside the
        Earth's shadow over an orbit, against a cylindrical shadow model: in
        shadow if behind the Earth from the sun (from the DE421 ephemeris)
        and within the equatorial radius of the Earth-sun line, with the
        satellite propagated independently (SGP4 of the TLE). Times within
        50 km of the shadow's edge (where shadow models differ) are skipped.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(0, 100, 2)
        ]
        results = collect_orbit_track(self.satellite, times, sat_sunlit=True)
        position, sun = self._positions_and_sun(times)
        along = np.sum(position * sun, axis=0)
        off_axis = np.linalg.norm(position - along * sun, axis=0)
        shadowed = (along < 0) & (off_axis < 6378137.0)
        clear = (along > 0) | (np.abs(off_axis - 6378137.0) > 50e3)
        # (in the shadow for about a third of the orbit)
        self.assertGreater(shadowed.sum(), 10)
        self.assertGreater((~shadowed).sum(), 20)
        self.assertGreater(clear.sum(), 45)
        np.testing.assert_array_equal(
            results.sat_sunlit.to_numpy(dtype=bool)[clear], ~shadowed[clear]
        )

    def test_collect_orbit_track_solar_altaz_valid_range(self):
        """
        Test that `solar_altaz` gives the solar altitude/azimuth angles seen
        from the satellite over an orbit: the direction from the satellite
        (propagated independently, SGP4 of the TLE) to the sun (from the
        DE421 ephemeris), resolved into the local east, north, and up axes of
        the WGS 84 ellipsoid at the satellite's geodetic latitude and
        longitude. The tolerances allow for the aberration and light time
        that the geometric direction omits.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(0, 100, 5)
        ]
        results = collect_orbit_track(self.satellite, times, solar_altaz=True)
        t = timescale.from_datetimes(times)
        track = EarthSatellite(*ISS_TLE, ts=timescale).at(t)
        geodetic = wgs84.geographic_position_of(track)
        sun = (de421["sun"] - de421["earth"]).at(t).frame_xyz(itrs).m
        vector = sun - track.frame_xyz(itrs).m
        lat, lon = geodetic.latitude.radians, geodetic.longitude.radians
        up = np.array(
            [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
        )
        east = np.array([-np.sin(lon), np.cos(lon), np.zeros_like(lon)])
        north = np.cross(up, east, axis=0)
        unit = vector / np.linalg.norm(vector, axis=0)
        expected = np.column_stack(
            [np.sum(axis * unit, axis=0) for axis in (east, north, up)]
        )
        self.assertTrue((expected[:, 2] > 0.2).any() and (expected[:, 2] < -0.2).any())
        np.testing.assert_allclose(
            results.solar_alt, np.degrees(np.arcsin(expected[:, 2])), atol=0.02
        )
        # as directions (the azimuth is ill-conditioned near the zenith)
        alt, az = np.radians(results.solar_alt), np.radians(results.solar_az)
        np.testing.assert_allclose(
            np.column_stack(
                [np.cos(alt) * np.sin(az), np.cos(alt) * np.cos(az), np.sin(alt)]
            ),
            expected,
            atol=5e-4,
        )

    def test_collect_orbit_track_solar_beta_valid_range(self):
        """
        Test that `solar_beta` is the angle between the sun (from the DE421
        ephemeris) and the orbit plane, positive toward the orbit normal
        (the direction of the angular momentum, r x v, of an independent
        SGP4 propagation of the TLE): the arcsine of the normal's component
        along the direction to the sun.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(0, 100, 10)
        ]
        results = collect_orbit_track(self.satellite, times, solar_beta=True)
        track = EarthSatellite(*ISS_TLE, ts=timescale).at(
            timescale.from_datetimes(times)
        )
        normal = np.cross(track.position.m, track.velocity.m_per_s, axis=0)
        normal /= np.linalg.norm(normal, axis=0)
        _, sun = self._positions_and_sun(times)
        expected = np.degrees(np.arcsin(np.sum(normal * sun, axis=0)))
        # (between about 4.3 and 4.6 degrees over the orbit)
        self.assertTrue(((expected > 4) & (expected < 5)).all())
        np.testing.assert_allclose(results.solar_beta, expected, atol=0.01)

    def _positions_and_sun(self, times):
        """
        The inertial (GCRS) positions (meters) of the satellite, propagated
        independently (SGP4 of the TLE), and the unit directions to the sun
        from the Earth's center (from the DE421 ephemeris), at times.
        """
        t = timescale.from_datetimes(times)
        position = EarthSatellite(*ISS_TLE, ts=timescale).at(t).position.m
        sun = (de421["sun"] - de421["earth"]).at(t).position.m
        return position, sun / np.linalg.norm(sun, axis=0)


class TestOrbitTrackOfSatellites(IssConstellationTestCase):
    """
    Unit tests for the orbit tracks of several satellites and instruments.
    """

    def setUp(self):
        super().setUp()
        self.times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(30)
        ]

    def test_satellites_equal_each_satellite(self):
        """
        Test that the orbit track of several satellites equals that of each
        satellite, concatenated and sorted by time.
        """
        members = self.constellation.generate_members()
        expected = (
            pd.concat([collect_orbit_track(m, self.times) for m in members])
            .sort_values("time", kind="stable")
            .reset_index(drop=True)
        )
        pd.testing.assert_frame_equal(
            collect_orbit_track(members, self.times), expected
        )

    def test_every_instrument(self):
        """
        Test that the orbit track of every instrument (`instrument_index=None`)
        has a row for each instrument at each time.
        """
        other = self.instrument.model_copy(update={"name": "Other"})
        satellite = self.satellite.model_copy(
            update={"instruments": [self.instrument, other]}
        )
        track = collect_orbit_track(satellite, self.times, None)
        self.assertEqual(len(track.index), 2 * len(self.times))
        self.assertEqual(set(track.instrument), {"Test", "Other"})
        self.assertTrue(track.time.is_monotonic_increasing)
