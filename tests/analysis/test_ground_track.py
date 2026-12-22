"""
Unit tests for the ground track analysis functions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import MultiPolygon, Point as ShapelyPoint, Polygon, box
from skyfield.api import EarthSatellite, wgs84
from skyfield.framelib import itrs

from tatc.analysis import (
    collect_ground_pixels,
    collect_ground_track,
    collect_orbit_track,
    compute_ground_track,
)
from tatc.constants import EARTH_MEAN_RADIUS, de421, timescale
from tatc.schemas import (
    GeneralPerturbationsOrbit,
    Instrument,
    PointedInstrument,
    Satellite,
)
from tatc.utils.geometry import geodesic_distance, split_polygon
from tatc.utils.observation import field_of_regard_to_swath_width

from .common import ISS_TLE, IssConstellationTestCase


def _local_altaz(vector, latitude, longitude):
    """
    The altitude and azimuth (degrees) of Earth-fixed vectors (meters, one
    column each) in the local east, north, and up axes of the WGS 84
    ellipsoid at geodetic latitudes and longitudes (radians).
    """
    up = np.array(
        [
            np.cos(latitude) * np.cos(longitude),
            np.cos(latitude) * np.sin(longitude),
            np.sin(latitude),
        ]
    )
    east = np.array([-np.sin(longitude), np.cos(longitude), np.zeros_like(longitude)])
    north = np.cross(up, east, axis=0)
    unit = vector / np.linalg.norm(vector, axis=0)
    altitude = np.degrees(np.arcsin(np.sum(up * unit, axis=0)))
    azimuth = np.degrees(
        np.arctan2(np.sum(east * unit, axis=0), np.sum(north * unit, axis=0))
    )
    return altitude, azimuth % 360


def _local_direction(altitude, azimuth):
    """The east, north, and up components of directions (degrees)."""
    alt, az = np.radians(altitude), np.radians(azimuth)
    return np.column_stack(
        [np.cos(alt) * np.sin(az), np.cos(alt) * np.cos(az), np.sin(alt)]
    )


class TestGroundTrackAnalysis(IssConstellationTestCase):
    """
    Unit tests for the ground track analysis functions.
    """

    def test_collect_ground_track_empty(self):
        """
        Test that ground track collection returns an empty DataFrame when
        no times are provided.
        """
        self.assertTrue(collect_ground_track(self.satellite, []).empty)

    def test_collect_ground_track_returns_one_row_per_time(self):
        """
        Test that ground track collection returns one polygon per requested
        time, each a valid, non-empty Polygon or MultiPolygon.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        results = collect_ground_track(self.satellite, times)
        self.assertEqual(len(results.index), len(times))
        for geometry in results.geometry:
            self.assertIsInstance(geometry, (Polygon, MultiPolygon))
            self.assertFalse(geometry.is_empty)

    def test_collect_ground_track_footprint_contains_subsatellite_point(self):
        """
        Test that the (nadir-pointing) instrument's footprint contains the
        satellite's true sub-satellite point.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        results = collect_ground_track(self.satellite, times)
        orbit_track = self.orbit.to_gp_orbit().get_orbit_track(times)
        for i, geometry in enumerate(results.geometry):
            subpoint = wgs84.subpoint_of(orbit_track[i])
            self.assertTrue(
                geometry.contains(
                    ShapelyPoint(subpoint.longitude.degrees, subpoint.latitude.degrees)
                )
            )

    def test_collect_ground_track_footprint_radius_matches_swath_width(self):
        """
        Test that the SPICE-computed footprint radius (geodesic distance
        from the sub-satellite point to the farthest footprint vertex)
        matches the analytic swath width formula from
        `field_of_regard_to_swath_width`, for a narrow field of regard
        (which keeps the footprint a single, near-circular polygon).
        """
        instrument = Instrument(name="Narrow", field_of_regard=10.0)
        satellite = Satellite(name="Narrow", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(5)
        ]
        results = collect_ground_track(satellite, times)
        orbit_track = self.orbit.to_gp_orbit().get_orbit_track(times)
        gp_orbit = self.orbit.to_gp_orbit()
        expected_radius = (
            field_of_regard_to_swath_width(
                gp_orbit.get_mean_altitude(), instrument.field_of_regard
            )
            / 2
        )
        for i, geometry in enumerate(results.geometry):
            self.assertIsInstance(geometry, Polygon)
            subpoint = wgs84.subpoint_of(orbit_track[i])
            max_distance = max(
                geodesic_distance(
                    subpoint.longitude.degrees, subpoint.latitude.degrees, x, y
                )
                for x, y, *_ in geometry.exterior.coords
            )
            self.assertAlmostEqual(
                max_distance, expected_radius, delta=expected_radius * 0.05
            )

    def test_collect_ground_track_platform_altaz_is_zenith_at_footprint_center(self):
        """
        Test that the satellite appears at zenith (90 deg altitude) as seen
        from its own footprint center, since this is a nadir-pointing
        instrument.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        results = collect_ground_track(self.satellite, times, platform_altaz=True)
        for alt in results.platform_alt:
            self.assertAlmostEqual(alt, 90.0, places=1)

    def test_collect_ground_track_sat_altaz_deprecated(self):
        """
        Test that the deprecated `sat_altaz` warns and includes the
        satellite's angles, now named `platform_alt` and `platform_az`.
        """
        times = [datetime(2022, 6, 1, tzinfo=timezone.utc)]
        with self.assertWarnsRegex(DeprecationWarning, "platform_altaz"):
            results = collect_ground_track(self.satellite, times, sat_altaz=True)
        self.assertIn("platform_alt", results.columns)
        self.assertNotIn("sat_alt", results.columns)
        with self.assertWarns(DeprecationWarning):
            pixels = collect_ground_pixels(
                self.satellite.model_copy(
                    update={
                        "instruments": [
                            PointedInstrument(
                                name="imager",
                                cross_track_field_of_view=10,
                                along_track_field_of_view=10,
                                is_rectangular=True,
                                cross_track_pixels=3,
                                along_track_pixels=1,
                            )
                        ]
                    }
                ),
                times,
                sat_altaz=True,
            )
        self.assertIn("platform_az", pixels.columns)

    def test_collect_ground_track_solar_altaz_valid_range(self):
        """
        Test that the solar altitude/azimuth angles, over an orbit (in day and
        night), are those of the sun seen from the footprint center of the
        nadir-pointing instrument: the sub-satellite point (from an
        independent SGP4 propagation of the TLE), with the sun's direction
        (from the DE421 ephemeris) resolved into the local east, north, and
        up axes of the WGS 84 ellipsoid. The tolerances allow for the
        aberration and light time that the geometric direction omits.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(0, 100, 5)
        ]
        results = collect_ground_track(self.satellite, times, solar_altaz=True)
        self.assertEqual(len(results.index), len(times))
        t = timescale.from_datetimes(times)
        subpoint = wgs84.subpoint_of(EarthSatellite(*ISS_TLE, ts=timescale).at(t))
        sun = (de421["sun"] - de421["earth"]).at(t).frame_xyz(itrs).m
        expected_alt, expected_az = _local_altaz(
            sun - subpoint.itrs_xyz.m,
            subpoint.latitude.radians,
            subpoint.longitude.radians,
        )
        self.assertTrue((expected_alt > 10).any() and (expected_alt < -10).any())
        np.testing.assert_allclose(results.solar_alt, expected_alt, atol=0.02)
        # as directions (the azimuth is ill-conditioned near the zenith)
        np.testing.assert_allclose(
            _local_direction(results.solar_alt, results.solar_az),
            _local_direction(expected_alt, expected_az),
            atol=5e-4,
        )

    def test_collect_ground_track_altaz_without_footprint(self):
        """
        Test that an observation without a footprint (at an elevation above
        the satellite) is not valid, and that the angles at its footprint
        center are NaN.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(3)
        ]
        satellite = Satellite(
            name="Narrow",
            orbit=self.orbit,
            instruments=[Instrument(name="Narrow", field_of_regard=20)],
        )
        results = collect_ground_track(
            satellite, times, elevation=1e7, platform_altaz=True, solar_altaz=True
        )
        self.assertTrue(results.geometry.is_empty.all())
        self.assertFalse(results["valid_obs"].any())
        for column in (
            "platform_alt",
            "platform_az",
            "solar_alt",
            "solar_az",
            "glint_angle",
        ):
            self.assertTrue(results[column].isna().all(), column)

    def test_collect_ground_track_mask_as_geodataframe(self):
        """
        Test that a mask passed as a GeoDataFrame (rather than a bare
        Polygon) works the same way.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * i)
            for i in range(10)
        ]
        polygon = Polygon([[-90, 45], [90, 45], [90, -45], [-90, -45]])
        mask = gpd.GeoDataFrame(geometry=[polygon], crs="EPSG:4326")
        results = collect_ground_track(self.satellite, times, mask=mask)
        self.assertTrue(0 < len(results.index) < len(times))
        for geometry in results.geometry:
            self.assertTrue(polygon.intersects(geometry))

    def test_collect_ground_track_mask_as_geoseries(self):
        """
        Test that a mask passed as a GeoSeries (rather than a bare
        Polygon) works the same way.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * i)
            for i in range(10)
        ]
        polygon = Polygon([[-90, 45], [90, 45], [90, -45], [-90, -45]])
        mask = gpd.GeoSeries([polygon], crs="EPSG:4326")
        results = collect_ground_track(self.satellite, times, mask=mask)
        self.assertTrue(0 < len(results.index) < len(times))
        for geometry in results.geometry:
            self.assertTrue(polygon.intersects(geometry))

    def test_collect_ground_track_mask_excludes_everything_at_coarse_stage(self):
        """
        Test that a mask far enough away to exclude every point even at
        the (conservative) observable-period culling stage returns an empty
        result.
        """
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(seconds=i)
            for i in range(10)
        ]
        mask = Polygon([[10, 89], [11, 89], [11, 89.5], [10, 89.5]])
        results = collect_ground_track(self.satellite, times, mask=mask)
        self.assertTrue(results.empty)

    def test_collect_ground_track_mask_excludes_everything_at_footprint_stage(self):
        """
        Test that a mask close enough to pass the (conservative)
        observable-period culling stage, but too far for any actual instrument footprint to
        intersect, still returns an empty result (rather than incorrectly
        returning the period-culled, unfiltered points).
        """
        instrument = Instrument(name="Narrow", field_of_regard=10.0)
        satellite = Satellite(name="Narrow", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(seconds=i)
            for i in range(10)
        ]
        subpoint = collect_orbit_track(satellite, [times[0]]).geometry.iloc[0]
        # 0.5 deg (~55 km) away: within the observable-period stage's
        # conservative field of regard (including its margins), but
        # well beyond the true footprint
        mask = ShapelyPoint(subpoint.x + 0.5, subpoint.y).buffer(0.01)
        results = collect_ground_track(satellite, times, mask=mask)
        self.assertTrue(results.empty)

    def test_collect_ground_track_mask_matches_unmasked_intersections(self):
        """
        Test that a mask culls exactly the times whose footprint does not
        intersect it, for masks across the anti-meridian (given past 180
        degrees longitude) and across a pole (spanning all longitudes),
        which a culling stage must not wrongly exclude.
        """
        instrument = Instrument(name="Narrow", field_of_regard=60.0)
        satellite = Satellite(name="Narrow", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(1440)
        ]
        unmasked = collect_ground_track(satellite, times)
        for mask in [
            Polygon([(170, -10), (190, -10), (190, 10), (170, 10)]),
            box(-180, -90, 180, -50),
        ]:
            with self.subTest(mask=mask.wkt):
                masked = collect_ground_track(satellite, times, mask=mask)
                expected = unmasked[
                    [split_polygon(mask).intersects(g) for g in unmasked.geometry]
                ]
                self.assertGreater(len(expected.index), 0)
                # rows are sorted by time
                self.assertEqual(list(masked.time), list(expected.time))

    def test_compute_ground_track(self):
        """
        Test that the ground track of a single satellite over a list of times
        is one polygon: the union of the footprints at each time, which, for
        a field of regard of 180 degrees, are the regions within the horizon
        of the satellite -- an Earth central angle of arccos(R / (R + h))
        (about 20.6 degrees) of the sub-satellite point, from an independent
        SGP4 propagation of the TLE. Points of a 1 degree grid farther than
        half a degree within (or beyond) the horizon of any sub-satellite
        point lie inside (or outside) the polygon.
        """
        times = [
            datetime(2022, 6, 1, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(10)
        ]
        results = compute_ground_track(self.satellite, times)
        self.assertEqual(len(results.index), 1)
        polygon = results.iloc[0].geometry
        self.assertEqual(type(polygon), Polygon)
        self.assertAlmostEqual(
            polygon.area,
            collect_ground_track(self.satellite, times).union_all().area,
            places=6,
        )
        subpoint = wgs84.geographic_position_of(
            EarthSatellite(*ISS_TLE, ts=timescale).at(timescale.from_datetimes(times))
        )
        horizon = np.degrees(
            np.arccos(EARTH_MEAN_RADIUS / (EARTH_MEAN_RADIUS + subpoint.elevation.m))
        )
        longitude, latitude = np.meshgrid(
            np.arange(-180, 180, 1.0), np.arange(-89.5, 90, 1.0)
        )
        longitude, latitude = longitude.ravel(), latitude.ravel()
        lat, lon = np.radians(latitude)[:, None], np.radians(longitude)[:, None]
        lat_0, lon_0 = subpoint.latitude.radians, subpoint.longitude.radians
        central = np.degrees(
            np.arccos(
                np.clip(
                    np.sin(lat) * np.sin(lat_0)
                    + np.cos(lat) * np.cos(lat_0) * np.cos(lon - lon_0),
                    -1,
                    1,
                )
            )
        )
        # the least angle beyond the horizon of any sub-satellite point
        beyond = (central - horizon).min(axis=1)
        inside = shapely.contains_xy(polygon, longitude, latitude)
        self.assertGreater((beyond < -0.5).sum(), 3000)
        self.assertTrue(inside[beyond < -0.5].all())
        self.assertFalse(inside[beyond > 0.5].any())

    def test_compute_ground_track_orbits_follow_element_switch_times(self):
        """
        Test that orbits are identified with the period of the element that
        propagates the orbit (as selected by element switch times), not the
        element whose epoch is closest.
        """
        element = self.orbit.elements[0]
        start = element.epoch + timedelta(days=0.5)
        # a later element with a period three times as long (about 4.6 hours)
        slow = element.model_copy(
            update={
                "epoch": element.epoch + timedelta(days=2),
                "mean_motion": element.mean_motion / 3,
            }
        )
        times = [start + timedelta(minutes=i) for i in range(0, 180, 5)]
        for switch, orbits in [(None, 2), ([element.epoch + timedelta(days=0.25)], 1)]:
            satellite = self.satellite.model_copy(
                update={
                    "orbit": GeneralPerturbationsOrbit(
                        elements=[element, slow], element_switch_times=switch
                    )
                }
            )
            results = compute_ground_track(satellite, times, dissolve_orbits=False)
            self.assertEqual(len(results.index), orbits)

    def test_compute_ground_track_satellites_and_orbits(self):
        """
        Test that the coverage of several satellites and instruments is the
        union of their coverage, and that the coverage of each orbit of each
        satellite's instrument records its times.
        """
        satellites = [
            member.model_copy(
                update={
                    "instruments": [
                        Instrument(name="Narrow", field_of_regard=20),
                        Instrument(name="Wide", field_of_regard=40),
                    ]
                }
            )
            for member in self.constellation.generate_members()[:2]
        ]
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(0, 200, 2)
        ]
        combined = compute_ground_track(satellites, times, instrument_index=None)
        self.assertListEqual(list(combined.columns), ["geometry"])
        self.assertEqual(len(combined), 1)
        separate = [
            compute_ground_track(satellite, times, instrument_index=index)
            for satellite in satellites
            for index in (0, 1)
        ]
        self.assertAlmostEqual(
            combined.geometry.iloc[0].area,
            gpd.GeoSeries([s.geometry.iloc[0] for s in separate]).union_all().area,
        )
        orbits = compute_ground_track(
            satellites, times, instrument_index=None, dissolve_orbits=False
        )
        self.assertListEqual(
            list(orbits.columns),
            ["satellite", "instrument", "orbit_id", "start", "end", "geometry"],
        )
        # three orbits (of about 93 minutes, over 200 minutes) of two
        # instruments of two satellites
        self.assertEqual(len(orbits), 12)
        self.assertTrue(orbits["start"].is_monotonic_increasing)
        self.assertTrue((orbits["start"] <= orbits["end"]).all())
        self.assertEqual(set(orbits["orbit_id"]), {0, 1, 2})
        self.assertAlmostEqual(
            orbits.union_all().area, combined.geometry.iloc[0].area, places=6
        )

    def test_compute_ground_track_empty(self):
        """
        Test that the coverage without valid observations is empty, with the
        columns of the dissolved coverage or of the coverage of each orbit.
        """
        satellite = Satellite(
            name="Narrow",
            orbit=self.orbit,
            instruments=[Instrument(name="Narrow", field_of_regard=20)],
        )
        times = [datetime(2022, 6, 1, tzinfo=timezone.utc)]
        empty = compute_ground_track(satellite, times, elevation=1e7)
        self.assertTrue(empty.empty)
        self.assertListEqual(list(empty.columns), ["geometry"])
        orbits = compute_ground_track(
            satellite, times, elevation=1e7, dissolve_orbits=False
        )
        self.assertTrue(orbits.empty)
        self.assertListEqual(
            list(orbits.columns),
            ["satellite", "instrument", "orbit_id", "start", "end", "geometry"],
        )

    def test_compute_ground_track_multipolygon(self):
        """
        Test that ground track computation works for a single satellite and a list
        of times with a multipolygon result.
        """
        results = compute_ground_track(
            self.satellite,
            [
                datetime(2022, 6, 1, 1, 40, tzinfo=timezone.utc) + timedelta(minutes=i)
                for i in range(10)
            ],
        )
        self.assertEqual(len(results.index), 1)
        self.assertEqual(type(results.iloc[0].geometry), MultiPolygon)

    def test_collect_ground_pixels_requires_rectangular_pointed_instrument(self):
        """
        Test that ground pixel collection raises a ValueError for an
        instrument that is not a rectangular PointedInstrument.
        """
        with self.assertRaises(ValueError):
            collect_ground_pixels(
                self.satellite,
                [datetime(2022, 6, 1, tzinfo=timezone.utc)],
            )

    def test_collect_ground_pixels_center_pixel_matches_subpoint(self):
        """
        Test that, for a nadir-pointing instrument with an odd-sized pixel
        grid, one pixel coincides with the satellite's true sub-satellite
        point (the exact center of the grid has zero cone-angle offset from
        boresight).
        """
        instrument = PointedInstrument(
            name="Pixels",
            cross_track_field_of_view=10.0,
            along_track_field_of_view=10.0,
            is_rectangular=True,
            cross_track_pixels=3,
            along_track_pixels=3,
        )
        satellite = Satellite(name="Pixels", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(3)
        ]
        results = collect_ground_pixels(satellite, times)
        orbit_track = self.orbit.to_gp_orbit().get_orbit_track(times)
        for i, time in enumerate(results.time.unique()):
            subpoint = wgs84.subpoint_of(orbit_track[i])
            rows = results[results.time == time]
            min_distance = min(
                geodesic_distance(
                    subpoint.longitude.degrees, subpoint.latitude.degrees, p.x, p.y
                )
                for p in rows.geometry
            )
            self.assertAlmostEqual(min_distance, 0.0, delta=1.0)

    def test_collect_ground_pixels_platform_altaz_center_pixel_is_zenith(self):
        """
        Test that the center pixel's satellite altitude is at zenith
        (90 deg), since it coincides with the nadir sub-satellite point.
        """
        instrument = PointedInstrument(
            name="Pixels",
            cross_track_field_of_view=10.0,
            along_track_field_of_view=10.0,
            is_rectangular=True,
            cross_track_pixels=3,
            along_track_pixels=3,
        )
        satellite = Satellite(name="Pixels", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=i)
            for i in range(3)
        ]
        results = collect_ground_pixels(satellite, times, platform_altaz=True)
        for _, rows in results.groupby("time"):
            self.assertAlmostEqual(rows.platform_alt.max(), 90.0, places=1)

    def test_collect_ground_pixels_footprints(self):
        """
        Test that ground pixels with footprints have a polygon about each
        pixel's center (with a mask, of the pixels whose centers lie in it),
        that empty results have the column, and that other shapes raise a
        `ValueError`.
        """
        instrument = PointedInstrument(
            name="Pixels",
            cross_track_field_of_view=10.0,
            along_track_field_of_view=10.0,
            is_rectangular=True,
            cross_track_pixels=3,
            along_track_pixels=3,
        )
        satellite = Satellite(name="Pixels", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * i)
            for i in range(10)
        ]
        mask = Polygon([[-90, 45], [90, 45], [90, -45], [-90, -45]])
        pixels = collect_ground_pixels(satellite, times, mask=mask)
        results = collect_ground_pixels(
            satellite, times, mask=mask, footprints="rectangular"
        )
        self.assertListEqual(list(results.columns), [*pixels.columns, "footprint"])
        self.assertTrue(results.geometry.equals(pixels.geometry))
        self.assertIsInstance(results.footprint, gpd.GeoSeries)
        self.assertEqual(results.footprint.crs, "EPSG:4326")
        self.assertTrue(results.footprint.contains(results.geometry).all())
        empty = collect_ground_pixels(satellite, [], footprints="elliptical")
        self.assertTrue(empty.empty)
        self.assertIn("footprint", empty.columns)
        with self.assertRaises(ValueError):
            collect_ground_pixels(satellite, times, footprints="square")  # type: ignore

    def test_collect_ground_pixels_group_times(self):
        """
        Test that the pixels of groups sampled at their own times (one pixel
        per group, scanned from left to right 2.0000005 s apart, a time finer
        than a microsecond) take those times and are projected from the
        satellite at them, with footprints about them, and that a mask keeps
        the same pixels (culling over the span of the groups' times), each
        with the time of its view (the requested time).
        """
        instrument = PointedInstrument(
            name="Pixels",
            cross_track_field_of_view=30.0,
            along_track_field_of_view=10.0,
            is_rectangular=True,
            cross_track_pixels=3,
            cross_track_pixel_groups=3,
            pixel_group_interval=2.0000005,
        )
        satellite = Satellite(name="Pixels", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * i)
            for i in range(10)
        ]
        results = collect_ground_pixels(satellite, times, footprints="elliptical")
        # the left pixel (index 2) first, the right pixel (index 0) last
        expected = [
            (time + timedelta(seconds=offset), pixel)
            for time in times
            for offset, pixel in [(-2.0000005, 2), (0, 1), (2.0000005, 0)]
        ]
        np.testing.assert_allclose(
            [(t - times[0]).total_seconds() for t in results.time],
            [(t - times[0]).total_seconds() for t, _ in expected],
            rtol=0,
            atol=1e-6,
        )
        self.assertEqual(
            list(results.view_time), [time for time in times for _ in range(3)]
        )
        for (time, pixel), point in zip(expected, results.geometry):
            position = instrument.compute_projected_pixel_position(
                self.orbit.to_gp_orbit().get_orbit_track(time), pixel, 0
            )
            self.assertAlmostEqual(point.x, position.longitude.degrees, places=9)
            self.assertAlmostEqual(point.y, position.latitude.degrees, places=9)
        self.assertTrue(results.footprint.contains(results.geometry).all())
        mask = Polygon([[-90, 45], [90, 45], [90, -45], [-90, -45]])
        masked = collect_ground_pixels(satellite, times, mask=mask)
        inside = results[[mask.intersects(g) for g in results.geometry]]
        self.assertTrue(0 < len(masked) < len(results))
        self.assertEqual(list(masked.time), list(inside.time))
        self.assertEqual(list(masked.view_time), list(inside.view_time))
        empty = collect_ground_pixels(satellite, [])
        self.assertEqual(list(empty.columns[:2]), ["time", "view_time"])

    def test_collect_ground_pixels_time_offset(self):
        """
        Test that the pixels of a view sampled at an offset from its time (and
        no interval between groups) take the offset time and are projected from
        the satellite at it, with the time of their view.
        """
        instrument = PointedInstrument(
            name="Pixels",
            cross_track_field_of_view=30.0,
            along_track_field_of_view=10.0,
            is_rectangular=True,
            cross_track_pixels=3,
            pixel_time_offset=-0.25,
        )
        satellite = Satellite(name="Pixels", orbit=self.orbit, instruments=[instrument])
        times = [datetime(2022, 6, 1, tzinfo=timezone.utc)]
        results = collect_ground_pixels(satellite, times)
        sampled = times[0] - timedelta(seconds=0.25)
        self.assertEqual(list(results.time), [sampled] * 3)
        self.assertEqual(list(results.view_time), times * 3)
        for pixel, point in zip(range(3), results.geometry):
            position = instrument.compute_projected_pixel_position(
                self.orbit.to_gp_orbit().get_orbit_track(sampled), pixel, 0
            )
            self.assertAlmostEqual(point.x, position.longitude.degrees, places=9)
            self.assertAlmostEqual(point.y, position.latitude.degrees, places=9)

    def test_collect_ground_pixels_mask_sorts_rows_by_time(self):
        """
        Test that masked ground pixels are sorted by time, with the pixels at
        each time in the same order as without the mask.
        """
        instrument = PointedInstrument(
            name="Pixels",
            cross_track_field_of_view=10.0,
            along_track_field_of_view=10.0,
            is_rectangular=True,
            cross_track_pixels=3,
            along_track_pixels=3,
        )
        satellite = Satellite(name="Pixels", orbit=self.orbit, instruments=[instrument])
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=5 * i)
            for i in range(10)
        ]
        mask = Polygon([[-90, 45], [90, 45], [90, -45], [-90, -45]])
        masked = collect_ground_pixels(satellite, times, mask=mask)
        unmasked = collect_ground_pixels(satellite, times)
        expected = unmasked[[mask.intersects(g) for g in unmasked.geometry]]
        self.assertTrue(0 < masked.time.nunique() < len(times))
        self.assertTrue(masked.time.is_monotonic_increasing)
        self.assertEqual(list(masked.time), list(expected.time))
        # the same pixels, to within rounding (the masked orbit track is
        # indexed from a longer one)
        np.testing.assert_allclose(
            [(g.x, g.y) for g in masked.geometry],
            [(g.x, g.y) for g in expected.geometry],
            rtol=0,
            atol=1e-9,
        )

    def test_collect_ground_track_repeat_cycle_far_from_epoch(self):
        """
        Test that, far from the epoch of an orbit with a repeat cycle, the
        ground track is propagated with the orbit's repeat track (as are
        observations), so that a mask culls the same footprints as clipping
        the unmasked ground track, and footprints repeat with the cycle.
        """
        orbit = GeneralPerturbationsOrbit.from_tle(
            [
                "1 39084U 13008A   26213.27824675  .00000294  00000+0  75333-4 0  9990",
                "2 39084  98.2277 282.8718 0001275  92.4910 267.6434 14.57104473704466",
            ],
            remove_drag=True,
            repeat_cycle="auto",
        )
        repeat_cycle = orbit.get_repeat_cycle()
        satellite = Satellite(
            name="Landsat 8",
            orbit=orbit,
            instruments=[Instrument(name="Imager", field_of_regard=15)],
        )
        mask = box(-110, 30, -90, 50)
        start = orbit.get_epoch() + 6 * repeat_cycle + timedelta(days=4)
        times = [start + timedelta(seconds=10 * i) for i in range(int(86400 / 10))]
        masked = collect_ground_track(satellite, times, mask=mask)
        clipped = gpd.clip(collect_ground_track(satellite, times), mask)
        self.assertGreater(len(masked), 0)
        self.assertEqual(sorted(masked.time), sorted(clipped.time))
        first = collect_ground_track(
            satellite, [t - 6 * repeat_cycle for t in times], mask=mask
        )
        self.assertEqual(
            sorted(masked.time), sorted(t + 6 * repeat_cycle for t in first.time)
        )

    def test_collect_ground_pixels_mask(self):
        """
        Test that the pixels in a mask, and their footprints, are those of the
        pixels without a mask that are in it.
        """
        satellite = self.satellite.model_copy(
            update={
                "instruments": [
                    PointedInstrument(
                        name="imager",
                        cross_track_field_of_view=60,
                        along_track_field_of_view=10,
                        is_rectangular=True,
                        cross_track_pixels=7,
                        along_track_pixels=2,
                    )
                ]
            }
        )
        start = datetime(2022, 6, 1, tzinfo=timezone.utc)
        times = [start + timedelta(seconds=20 * i) for i in range(6)]
        options = {"platform_altaz": True, "footprints": "rectangular"}
        pixels = collect_ground_pixels(satellite, times, **options)
        # a mask of some of the pixels of some of the times
        center = pixels.geometry[len(pixels) // 2]
        mask = center.buffer(2)
        inside = pixels[pixels.geometry.intersects(mask)].reset_index(drop=True)
        self.assertTrue(0 < len(inside) < len(pixels))
        masked = collect_ground_pixels(satellite, times, mask=mask, **options)
        pd.testing.assert_frame_equal(masked, inside)
        # none of them
        far = shapely.geometry.Point(center.x + 90, -center.y).buffer(1)
        empty = collect_ground_pixels(satellite, times, mask=far, **options)
        self.assertEqual(len(empty), 0)
        self.assertEqual(set(empty.columns), set(pixels.columns))


class TestGroundTrackOfSatellites(IssConstellationTestCase):
    """
    Unit tests for the ground tracks and pixels of several satellites.
    """

    def test_satellites_equal_each_satellite(self):
        """
        Test that the ground track and ground pixels of several satellites
        equal those of each satellite, concatenated and sorted by time, with
        and without a mask.
        """
        instrument = PointedInstrument(
            name="Pixels",
            cross_track_field_of_view=10.0,
            along_track_field_of_view=10.0,
            is_rectangular=True,
            cross_track_pixels=3,
            along_track_pixels=3,
        )
        members = [
            member.model_copy(update={"instruments": [instrument]})
            for member in self.constellation.generate_members()
        ]
        times = [
            datetime(2022, 6, 1, tzinfo=timezone.utc) + timedelta(minutes=2 * i)
            for i in range(30)
        ]
        mask = box(-90, -45, 90, 45)
        for collect in (collect_ground_track, collect_ground_pixels):
            for region in (None, mask):
                with self.subTest(collect=collect.__name__, mask=region is not None):
                    expected = (
                        pd.concat([collect(m, times, mask=region) for m in members])
                        .sort_values("time", kind="stable")
                        .reset_index(drop=True)
                    )
                    pd.testing.assert_frame_equal(
                        collect(members, times, mask=region), expected
                    )
