"""
Unit tests for surface platform analysis functions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import shapely
from pyproj import Geod
from shapely.geometry import Polygon, box
from skyfield.api import wgs84
from skyfield.framelib import itrs

from tatc.analysis import (
    collect_footprints,
    collect_ground_track,
    collect_platform_track,
    collect_surface_track,
    compute_platform_track,
    compute_surface_track,
)
from tatc.schemas import (
    Instrument,
    PointedInstrument,
    Satellite,
    SurfacePlatform,
    TerrainMask,
)
from tatc.utils import ViewGeometry

from .common import IssConstellationTestCase

GEOD = Geod(ellps="WGS84")


def _distances(platform, geometry):
    """
    Distances (meters) from a platform to the exterior points of a footprint.
    """
    lon, lat, *_ = zip(*geometry.exterior.coords)
    return GEOD.inv(
        np.full(len(lon), platform.longitude),
        np.full(len(lat), platform.latitude),
        lon,
        lat,
    )[2]


class TestPlatformAnalysis(IssConstellationTestCase):
    """
    Unit tests for surface platform analysis functions.
    """

    def setUp(self):
        super().setUp()
        self.camera = Instrument(name="Camera", field_of_regard=60)
        self.oblique = PointedInstrument(
            name="Oblique",
            cross_track_field_of_view=40,
            along_track_field_of_view=30,
            pitch_angle=60,
            is_rectangular=True,
        )
        self.platform = SurfacePlatform(
            name="Balloon",
            latitude=33.45,
            longitude=-112.07,
            elevation=300,
            height=500,
            heading=45,
            instruments=[self.camera, self.oblique],
        )
        self.platforms = [
            self.platform,
            SurfacePlatform(
                name="Tower",
                latitude=33.46,
                longitude=-112.06,
                elevation=310,
                height=30,
                instruments=[self.camera],
            ),
        ]

    def test_collect_surface_track_empty(self):
        """
        Test that an empty platform list produces an empty data frame.
        """
        track = collect_surface_track([])
        self.assertTrue(track.empty)
        self.assertListEqual(
            list(track.columns),
            ["surface_platform", "instrument", "valid_obs", "geometry"],
        )

    def test_collect_surface_track_instruments(self):
        """
        Test that collecting every instrument of several platforms produces
        one row per platform and instrument, in order.
        """
        track = collect_surface_track(self.platforms, instrument_index=None)
        self.assertListEqual(
            list(track.surface_platform), ["Balloon", "Balloon", "Tower"]
        )
        self.assertListEqual(list(track.instrument), ["Camera", "Oblique", "Camera"])
        # each footprint is at its platform's ground elevation (its z)
        self.assertListEqual(
            [shapely.get_coordinates(g, include_z=True)[0, 2] for g in track.geometry],
            [300, 300, 310],
        )
        track = collect_surface_track(self.platform, instrument_index=1)
        self.assertListEqual(list(track.instrument), ["Oblique"])

    def test_collect_surface_track_instrument_index_out_of_range(self):
        """
        Test that an instrument index out of range names the platform.
        """
        with self.assertRaisesRegex(IndexError, "platform 'Tower'"):
            collect_surface_track(self.platforms, instrument_index=1)

    def test_collect_surface_track_nadir_footprint(self):
        """
        Test that a nadir cone projects to a circle of radius height times the
        tangent of the half angle at the ground or a target elevation.
        """
        for elevation, height in [(None, 500), (600, 200)]:
            track = collect_surface_track(self.platform, elevation=elevation)
            distances = _distances(self.platform, track.geometry.iloc[0])
            np.testing.assert_allclose(
                distances, height * np.tan(np.radians(30)), atol=0.1
            )
            elevations = [z for *_, z in track.geometry.iloc[0].exterior.coords]
            np.testing.assert_allclose(
                elevations, self.platform.elevation if elevation is None else elevation
            )

    def test_collect_surface_track_horizon(self):
        """
        Test that a hemispheric view projects to the horizon.
        """
        platform = self.platform.model_copy(
            update={"instruments": [Instrument(field_of_regard=180)]}
        )
        track = collect_surface_track(platform)
        distances = _distances(platform, track.geometry.iloc[0])
        np.testing.assert_allclose(distances, np.sqrt(2 * 6371e3 * 500), rtol=0.005)

    def test_collect_surface_track_max_range(self):
        """
        Test that the views of a platform with a greatest range are clipped to
        a disk of that radius about it (as a hemispheric view, which would
        reach the horizon, is), and that its pixels beyond it are omitted.
        """
        platform = self.platform.model_copy(
            update={"instruments": [Instrument(field_of_regard=180)], "max_range": 2000}
        )
        footprint = collect_surface_track(platform).geometry.iloc[0]
        np.testing.assert_allclose(_distances(platform, footprint), 2000, rtol=0.001)
        # pixels of a camera looking out from 1.9 to 5.7 km, every 0.5 deg
        camera = PointedInstrument(
            cross_track_field_of_view=10,
            along_track_field_of_view=10,
            pitch_angle=80,
            is_rectangular=True,
            cross_track_pixels=20,
            along_track_pixels=20,
        )
        unlimited = platform.model_copy(
            update={"instruments": [camera], "max_range": None}
        )
        pixels = collect_footprints(unlimited, pixels=True)
        limited = collect_footprints(
            unlimited.model_copy(update={"max_range": 3000}), pixels=True
        )
        self.assertEqual(len(pixels), 400)
        self.assertGreater(len(limited), 0)
        self.assertLess(len(limited), len(pixels))
        distances = GEOD.inv(
            np.full(len(limited), platform.longitude),
            np.full(len(limited), platform.latitude),
            limited.geometry.x,
            limited.geometry.y,
        )[2]
        self.assertTrue((distances <= 3000).all())
        footprint = collect_surface_track(
            unlimited.model_copy(update={"max_range": 3000})
        ).geometry.iloc[0]
        self.assertLessEqual(max(_distances(platform, footprint)), 3000 * 1.001)

    def test_collect_surface_track_max_range_of_sky(self):
        """
        Test that views of a platform with a greatest range cover the ground
        that they see within it: none of a view entirely of the sky, and the
        part below the horizon of a view partly of the sky, compared with the
        points of the disk in the field of view.
        """
        azimuths, distances = (
            x.ravel()
            for x in np.meshgrid(
                np.arange(1, 360, 4), 500 * np.sqrt((np.arange(30) + 0.5) / 30)
            )
        )
        start = np.ones(len(azimuths))
        longitudes, latitudes, _ = GEOD.fwd(
            self.platform.longitude * start,
            self.platform.latitude * start,
            azimuths,
            distances,
        )
        points = wgs84.latlon(latitudes, longitudes, self.platform.elevation)
        platform = self.platform.model_copy(update={"height": 10, "max_range": 500})
        time = datetime(2020, 1, 1, tzinfo=timezone.utc)
        for (cross, along), rectangular, roll, pitch in [
            # entirely of the sky, including about and near the zenith
            ((49.4, 37.6), True, 0, 180),
            ((49.4, 37.6), True, 0, 162),
            ((49.4, 37.6), True, 0, 130),
            ((49.4, 37.6), True, 180, 0),
            # with an edge through the zenith
            ((120, 60), True, 0, 150),
            ((120, 60), False, 120, 0),
            ((20, 150), True, 0, 105),
            # partly of the sky
            ((49.4, 37.6), True, 0, 78.45),
            ((49.4, 37.6), True, 0, 90),
            ((49.4, 37.6), False, 60, 90),
            ((170, 170), True, 0, 135),
            # entirely of the ground
            ((170, 170), True, 0, 0),
        ]:
            instrument = PointedInstrument(
                cross_track_field_of_view=cross,
                along_track_field_of_view=along,
                is_rectangular=rectangular,
                roll_angle=roll,
                pitch_angle=pitch,
            )
            platform = platform.model_copy(update={"instruments": [instrument]})
            seen = instrument.is_in_field_of_view(
                platform.get_track([time] * len(azimuths)), points
            ).mean()
            track = collect_surface_track(platform)
            footprint = track.geometry.iloc[0]
            area = abs(GEOD.geometry_area_perimeter(footprint)[0])
            with self.subTest(
                view=(cross, along), rectangular=rectangular, roll=roll, pitch=pitch
            ):
                self.assertAlmostEqual(area / (np.pi * 500**2), seen, delta=0.02)
                self.assertEqual(track["valid_obs"].iloc[0], seen > 0)
                self.assertEqual(footprint.is_empty, seen == 0)

    def test_collect_footprints_max_range_of_pixels(self):
        """
        Test that the footprints of the pixels of a platform with a greatest
        range lie within it and about the pixels, at every time.
        """
        camera = PointedInstrument(
            cross_track_field_of_view=49.4,
            along_track_field_of_view=37.6,
            pitch_angle=78.45,
            is_rectangular=True,
            cross_track_pixels=6,
            along_track_pixels=6,
        )
        platform = self.platform.model_copy(
            update={"height": 10, "instruments": [camera], "max_range": 500}
        )
        times = [
            datetime(2020, 1, 1, tzinfo=timezone.utc) + timedelta(hours=i)
            for i in range(3)
        ]
        for shape in ("rectangular", "elliptical"):
            static = collect_footprints(platform, pixels=True, pixel_footprints=shape)
            self.assertTrue(static["footprint"].contains(static.geometry).all())
            for footprint in static["footprint"]:
                self.assertLessEqual(max(_distances(platform, footprint)), 500.01)
            timed = collect_footprints(
                platform, times, pixels=True, pixel_footprints=shape
            )
            self.assertEqual(len(timed), 3 * len(static))
            for _, group in timed.groupby("time"):
                self.assertTrue(
                    shapely.equals_exact(
                        group["footprint"].to_numpy(),
                        static["footprint"].to_numpy(),
                        tolerance=1e-9,
                    ).all()
                )

    def test_collect_surface_track_oblique_footprint(self):
        """
        Test that a forward-pitched view projects ahead of the platform,
        toward its heading, between the near and far edges of the view.
        """
        footprint = collect_surface_track(
            self.platform, instrument_index=1
        ).geometry.iloc[0]
        azimuth, _, distance = GEOD.inv(
            self.platform.longitude,
            self.platform.latitude,
            footprint.centroid.x,
            footprint.centroid.y,
        )
        self.assertAlmostEqual(azimuth, 45, delta=0.1)
        self.assertGreater(distance, 500 * np.tan(np.radians(45)))
        self.assertLess(distance, 500 * np.tan(np.radians(75)))
        self.assertAlmostEqual(min(_distances(self.platform, footprint)), 500, delta=1)

    def test_collect_surface_track_scan_geometry(self):
        """
        Test that a scanning view rolled to the left of the heading projects
        to the left.
        """
        platform = self.platform.model_copy(
            update={
                "instruments": [
                    PointedInstrument(
                        cross_track_field_of_view=20,
                        along_track_field_of_view=2,
                        roll_angle=45,
                        view_geometry=ViewGeometry.SCAN,
                        is_rectangular=True,
                    )
                ]
            }
        )
        footprint = collect_surface_track(platform).geometry.iloc[0]
        azimuth, _, _ = GEOD.inv(
            platform.longitude,
            platform.latitude,
            footprint.centroid.x,
            footprint.centroid.y,
        )
        self.assertAlmostEqual(azimuth % 360, 315, delta=0.1)

    def test_collect_surface_track_zenith_footprint(self):
        """
        Test that a zenith cone projects to a circle of radius the height of
        a target above the instruments times the tangent of the half angle.
        """
        platform = self.platforms[1].model_copy(
            update={
                "instruments": [
                    PointedInstrument(
                        cross_track_field_of_view=60,
                        along_track_field_of_view=60,
                        roll_angle=180,
                    )
                ]
            }
        )
        track = collect_surface_track(platform, elevation=1340)
        distances = _distances(platform, track.geometry.iloc[0])
        # geodesic distances on the ellipsoid, below the target elevation, to
        # the points on the circle and between them (on great circles)
        radius = 1000 * np.tan(np.radians(30))
        self.assertAlmostEqual(max(distances), radius, delta=1e-3 * radius)
        self.assertGreater(min(distances), 0.99 * radius)
        elevations = [z for *_, z in track.geometry.iloc[0].exterior.coords]
        np.testing.assert_allclose(elevations, 1340)

    def test_collect_surface_track_ground_horizon(self):
        """
        Test that a view toward a target above the instruments that is partly
        blocked by the ground is clipped to the horizon, spanning the view's
        azimuths along the lines of sight tangent to the ground.
        """
        platform = self.platforms[1].model_copy(
            update={
                "instruments": [
                    PointedInstrument(
                        cross_track_field_of_view=40,
                        along_track_field_of_view=40,
                        roll_angle=90,
                        is_rectangular=True,
                    )
                ]
            }
        )
        footprint = collect_surface_track(platform, elevation=1310).geometry.iloc[0]
        self.assertEqual(footprint.geom_type, "Polygon")
        self.assertTrue(footprint.is_valid)
        distances = _distances(platform, footprint)
        # the upper edge of the view, 20 degrees above horizontal
        self.assertAlmostEqual(
            min(distances), 970 / np.tan(np.radians(20)), delta=0.01 * 970
        )
        # the line of sight tangent to the ground, extended to 1 km above it
        horizon = np.sqrt(2 * 6371e3 * 30) + np.sqrt(2 * 6371e3 * 1000)
        np.testing.assert_allclose(max(distances), horizon, rtol=0.005)
        # the horizon spans the view's azimuths, to the left of the heading
        lon, lat, *_ = zip(*footprint.exterior.coords)
        azimuths = GEOD.inv(
            np.full(len(lon), platform.longitude),
            np.full(len(lat), platform.latitude),
            lon,
            lat,
        )[0][distances > 0.995 * horizon]
        self.assertAlmostEqual(min(azimuths), -110, delta=0.5)
        self.assertAlmostEqual(max(azimuths), -70, delta=0.5)

    def test_collect_surface_track_ground_horizon_tilted(self):
        """
        Test that tilted views toward a target above the instruments that are
        partly blocked by the ground project to valid polygons.
        """
        for roll_angle, pitch_angle in [(95, -60), (100, 30), (90, 45), (120, -15)]:
            platform = self.platforms[1].model_copy(
                update={
                    "instruments": [
                        PointedInstrument(
                            cross_track_field_of_view=30,
                            along_track_field_of_view=20,
                            roll_angle=roll_angle,
                            pitch_angle=pitch_angle,
                            is_rectangular=True,
                        )
                    ]
                }
            )
            footprint = collect_surface_track(platform, elevation=1310).geometry
            self.assertEqual(footprint.iloc[0].geom_type, "Polygon")
            self.assertTrue(footprint.iloc[0].is_valid)

    def test_collect_surface_track_ground_blocked(self):
        """
        Test that a view about nadir toward a target above the instruments
        is blocked by the ground: entirely, with an empty footprint, or
        except for an annulus between the horizontal and the horizon.
        """
        platform = self.platforms[1].model_copy(
            update={
                "instruments": [
                    Instrument(field_of_regard=60),
                    Instrument(field_of_regard=180),
                ]
            }
        )
        results = collect_surface_track(platform, instrument_index=None, elevation=1310)
        footprints = results.geometry
        self.assertTrue(footprints.iloc[0].is_empty)
        # an empty footprint is not a valid observation
        self.assertListEqual(results["valid_obs"].tolist(), [False, True])
        coverage = compute_surface_track(
            platform, instrument_index=None, elevation=1310
        )
        self.assertEqual(len(coverage), 1)
        self.assertAlmostEqual(coverage.geometry.iloc[0].area, footprints.iloc[1].area)
        blocked = compute_surface_track(platform, elevation=1310)
        self.assertTrue(blocked.empty)
        self.assertListEqual(list(blocked.columns), ["geometry"])
        annulus = footprints.iloc[1]
        self.assertTrue(annulus.is_valid)
        self.assertEqual(len(annulus.interiors), 1)
        # horizontal lines of sight reach 970 m above the instruments
        hole = Polygon(annulus.interiors[0])
        np.testing.assert_allclose(
            _distances(platform, hole), np.sqrt(2 * 6371e3 * 970), rtol=0.005
        )
        np.testing.assert_allclose(
            _distances(platform, annulus),
            np.sqrt(2 * 6371e3 * 30) + np.sqrt(2 * 6371e3 * 1000),
            rtol=0.005,
        )

    def test_collect_surface_track_ground_blocked_hemisphere(self):
        """
        Test that a view of 180 degrees about nadir toward a target above the
        instruments is an annulus wherever the platform is: the edge of the
        view is horizontal, which a direction averaged from its edge (rather
        than its center) would lie on, leaving the outcome to rounding.
        """
        for latitude, longitude in [(-70, -100), (-60, 25), (-60, 100), (10, 50)]:
            with self.subTest(latitude=latitude, longitude=longitude):
                platform = self.platforms[1].model_copy(
                    update={
                        "latitude": latitude,
                        "longitude": longitude,
                        "instruments": [Instrument(field_of_regard=180)],
                    }
                )
                annulus = collect_surface_track(platform, elevation=1310).geometry
                self.assertEqual(annulus.iloc[0].geom_type, "Polygon")
                self.assertEqual(len(annulus.iloc[0].interiors), 1)

    def test_collect_surface_track_terrain_mask(self):
        """
        Test that a terrain mask clips footprints toward a target above the
        instruments to the region visible over it, but not footprints toward
        a target below the instruments.
        """
        mask = TerrainMask(
            azimuth=[0, 240, 250, 290, 300], min_elevation_angle=[-1, -1, 2, 2, -1]
        )
        platform = self.platforms[1].model_copy(
            update={
                "terrain_mask": mask,
                "instruments": [
                    PointedInstrument(
                        cross_track_field_of_view=40,
                        along_track_field_of_view=40,
                        roll_angle=90,
                        is_rectangular=True,
                    )
                ],
            }
        )
        unmasked = platform.model_copy(update={"terrain_mask": None})
        footprint = collect_surface_track(platform, elevation=1310).geometry.iloc[0]
        self.assertTrue(footprint.is_valid)
        self.assertTrue(footprint.has_z)
        self.assertTrue(
            footprint.equals(
                collect_surface_track(unmasked, elevation=1310)
                .geometry.iloc[0]
                .intersection(platform.compute_visible_region(1310))
            )
        )
        # the ridge (2 degrees above horizontal) limits the view to the west
        self.assertLess(max(_distances(platform, footprint)), 30000)
        # but not toward a target below the instruments
        self.assertTrue(
            collect_surface_track(platform)
            .geometry.iloc[0]
            .equals(collect_surface_track(unmasked).geometry.iloc[0])
        )

    def test_collect_surface_track_elevation_at_instruments(self):
        """
        Test that a target elevation at a platform's instruments raises a
        ValueError.
        """
        with self.assertRaisesRegex(ValueError, "Tower"):
            collect_surface_track(self.platforms, elevation=340)
        with self.assertRaises(ValueError):
            collect_surface_track(self.platform, elevation=800)

    def test_collect_surface_track_mask(self):
        """
        Test that a mask clips results to the intersecting platform(s) only,
        in order.
        """
        far = self.platform.model_copy(update={"name": "Far", "longitude": -100})
        mask = box(-113, 33, -112, 34)
        track = collect_surface_track(
            [far, *self.platforms], instrument_index=None, mask=mask
        )
        self.assertListEqual(
            list(track.surface_platform), ["Balloon", "Balloon", "Tower"]
        )
        self.assertListEqual(list(track.index), [0, 1, 2])

    def test_matches_satellite_ground_track(self):
        """
        Test that a platform at a satellite's position, heading along its
        ground track, projects the same footprint as the satellite.
        """
        time = datetime(2022, 6, 20, tzinfo=timezone.utc)
        instrument = PointedInstrument(
            cross_track_field_of_view=20,
            along_track_field_of_view=10,
            roll_angle=15,
            pitch_angle=-5,
            is_rectangular=True,
        )
        satellite = Satellite(name="ISS", orbit=self.orbit, instruments=[instrument])
        expected = collect_ground_track(satellite, [time]).geometry.iloc[0]
        orbit_track = self.orbit.to_gp_orbit().get_orbit_track([time])
        _, velocity = orbit_track.frame_xyz_and_velocity(itrs)
        subpoint = wgs84.geographic_position_of(orbit_track)
        lat = np.radians(subpoint.latitude.degrees[0])
        lon = np.radians(subpoint.longitude.degrees[0])
        east = [-np.sin(lon), np.cos(lon), 0]
        north = [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)]
        v = np.array(velocity.m_per_s)[:, 0]
        platform = SurfacePlatform(
            name="ISS",
            latitude=subpoint.latitude.degrees[0],
            longitude=subpoint.longitude.degrees[0],
            height=subpoint.elevation.m[0],
            heading=np.degrees(np.arctan2(np.dot(v, east), np.dot(v, north))) % 360,
            instruments=[instrument],
        )
        footprint = collect_surface_track(platform).geometry.iloc[0]
        np.testing.assert_allclose(
            np.array(footprint.exterior.coords),
            np.array(expected.exterior.coords),
            atol=1e-6,
        )

    def test_collect_surface_track_altaz(self):
        """
        Test the altitude/azimuth angles of the instruments seen from the
        centers of their views: overhead for a nadir view, at the complement
        of the pitch angle back along the heading for an oblique view, below
        for an upward view, and NaN for an empty footprint.
        """
        results = collect_surface_track(
            self.platform, instrument_index=None, platform_altaz=True
        )
        np.testing.assert_allclose(results["platform_alt"], [90.0, 30.0], atol=0.01)
        self.assertAlmostEqual(results["platform_az"].iloc[1], 225.0, delta=0.01)
        upward = self.platforms[1].model_copy(
            update={
                "instruments": [
                    PointedInstrument(
                        cross_track_field_of_view=40,
                        along_track_field_of_view=40,
                        roll_angle=180,
                    ),
                    Instrument(field_of_regard=60),
                ]
            }
        )
        above = collect_surface_track(
            upward, instrument_index=None, elevation=2340, platform_altaz=True
        )
        self.assertAlmostEqual(above["platform_alt"].iloc[0], -90.0, delta=0.01)
        # the nadir view of a target above is blocked by the ground
        self.assertFalse(above["valid_obs"].iloc[1])
        self.assertTrue(above[["platform_alt", "platform_az"]].iloc[1].isna().all())
        empty = collect_surface_track([], platform_altaz=True)
        self.assertTrue(empty.empty)
        self.assertIn("platform_alt", empty.columns)

    def test_collect_surface_track_times(self):
        """
        Test that, with times, the static footprint of each instrument is
        repeated at each time, sorted by time, with its validity (such as a
        sunlit target) and solar angles evaluated at each time.
        """
        sunlit = PointedInstrument(
            name="Sunlit",
            cross_track_field_of_view=40,
            along_track_field_of_view=30,
            min_target_solar_elevation=10,
        )
        platform = self.platform.model_copy(
            update={"instruments": [self.camera, sunlit]}
        )
        # local noon and midnight in Phoenix (UTC-7)
        noon = datetime(2026, 6, 1, 19, tzinfo=timezone.utc)
        times = [noon, noon + timedelta(hours=12)]
        track = collect_surface_track(
            platform,
            times,
            instrument_index=None,
            platform_altaz=True,
            solar_altaz=True,
        )
        self.assertListEqual(
            list(track.columns[:6]),
            [
                "time",
                "surface_platform",
                "instrument",
                "valid_obs",
                "geometry",
                "platform_alt",
            ],
        )
        self.assertListEqual(list(track["time"]), [times[0]] * 2 + [times[1]] * 2)
        self.assertListEqual(list(track["valid_obs"]), [True, True, True, False])
        self.assertGreater(track["solar_alt"].iloc[0], 60)
        self.assertLess(track["solar_alt"].iloc[2], 0)
        static = collect_surface_track(
            platform, instrument_index=None, platform_altaz=True
        )
        for i in range(2):
            self.assertTrue(track.geometry.iloc[i].equals(static.geometry.iloc[i]))
            self.assertAlmostEqual(
                track["platform_alt"].iloc[i],
                static["platform_alt"].iloc[i],
            )
        # the coverage of valid observations at any time
        self.assertEqual(len(compute_surface_track(platform, times[1:], None)), 1)
        self.assertTrue(collect_surface_track(platform, []).empty)
        self.assertIn("time", collect_surface_track(platform, []).columns)

    def test_deprecated_names(self):
        """
        Test that the former names of the functions warn that they are
        deprecated and give the same results, with their former order of
        arguments (instrument_index second, without times).
        """
        for old, new in (
            (collect_platform_track, collect_surface_track),
            (compute_platform_track, compute_surface_track),
        ):
            with self.subTest(old.__name__):
                with self.assertWarnsRegex(DeprecationWarning, new.__name__):
                    result = old(self.platforms, None)
                self.assertTrue(
                    result.geometry.geom_equals(
                        new(self.platforms, instrument_index=None).geometry
                    ).all()
                )


if __name__ == "__main__":
    unittest.main()
