"""
Unit tests for the Point schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import pandas as pd
from pydantic import ValidationError
from shapely.geometry import Point as ShapelyPoint
from shapely.geometry import MultiPolygon, box

from tatc.analysis import (
    collect_downlinks,
    collect_footprint_observations,
    collect_ground_track,
    collect_observations,
    collect_platform_observations,
    collect_radar_track,
)
from tatc.generation import (
    generate_points_fibonacci_lattice,
    generate_points_uniform_spacing,
)
from tatc.schemas import (
    CircularOrbit,
    GroundStation,
    Instrument,
    Point,
    RadarStation,
    Satellite,
    SurfacePlatform,
)


class TestPoint(unittest.TestCase):
    """
    Unit tests for the Point schema.
    """

    def setUp(self):
        self.start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        self.end = self.start + timedelta(days=1)
        self.satellite = Satellite(
            name="Satellite",
            orbit=CircularOrbit(mean_altitude=500e3, inclination=60, epoch=self.start),
            instruments=[Instrument(name="Imager", field_of_regard=100)],
        )

    def test_longitude_limits(self):
        """
        Test that longitudes up to a whole turn are kept as given, and that
        others are invalid.
        """
        for longitude in (-360, -190, -180, 180, 190, 360):
            with self.subTest(longitude):
                point = Point(latitude=0, longitude=longitude)
                self.assertEqual(point.longitude, longitude)
        for longitude in (-360.1, 360.1, float("nan"), float("inf")):
            with self.subTest(longitude):
                with self.assertRaises(ValidationError):
                    Point(latitude=0, longitude=longitude)

    def test_generated_across_antimeridian(self):
        """
        Test that the points generated for a mask across the antimeridian can
        be made into points, whose observations match those of the generated
        points (also by the hashes that identify them).
        """
        for generate in (
            generate_points_uniform_spacing,
            generate_points_fibonacci_lattice,
        ):
            for mask in (box(170, -10, 190, 10), box(-190, -10, -170, 10)):
                with self.subTest(generate=generate.__name__, mask=mask.bounds):
                    points = generate(1000e3, mask=mask)
                    self.assertTrue((points.geometry.x.abs() > 180).any())
                    expected = collect_observations(
                        points, self.satellite, self.start, self.end
                    )
                    observations = pd.concat(
                        [
                            collect_observations(
                                Point(id=i, latitude=point.y, longitude=point.x),
                                self.satellite,
                                self.start,
                                self.end,
                            )
                            for i, point in enumerate(points.geometry)
                        ]
                    )
                    self.assertGreater(len(expected), 0)
                    self.assertCountEqual(
                        zip(observations.target_hash, observations.start),
                        zip(expected.target_hash, expected.start),
                    )
                    self.assertTrue(
                        observations.target_hash.isin(points.point_id).all()
                    )

    def test_stations_across_antimeridian(self):
        """
        Test that stations with longitudes beyond 180 degrees have the
        contacts and coverage of those at the same places within them.
        """
        downlinks, tracks = [], []
        for longitude in (-173, 187):
            place = {"name": "S", "latitude": 5, "longitude": longitude}
            downlinks.append(
                collect_downlinks(
                    GroundStation(**place), self.satellite, self.start, self.end
                )
            )
            tracks.append(collect_radar_track(RadarStation(**place), 5000))
        self.assertGreater(len(downlinks[0]), 0)
        # (within rounding of the positions)
        difference = (downlinks[0].start - downlinks[1].start).abs().max()
        self.assertLess(difference, timedelta(milliseconds=1))
        shapes = [track.geometry.iloc[0] for track in tracks]
        self.assertLess(shapes[0].symmetric_difference(shapes[1]).area, 1e-6)

    def test_platform_observations_across_antimeridian(self):
        """
        Test that surface platforms and radar stations observe points with
        longitudes beyond 180 degrees as those at the same places within
        them, and that the observations keep the points as given.
        """
        for longitude in (-173, 187):
            place = {"name": "S", "latitude": 5, "longitude": longitude}
            tower = SurfacePlatform(
                **place,
                height=300,
                instruments=[Instrument(name="Camera", field_of_regard=90)],
            )
            # (a radar station does not observe the places above it)
            for platform, elevation, places in (
                (tower, 0, (-173, 187)),
                (RadarStation(**place), 5000, (-174, 186)),
            ):
                for x in places:
                    for point in (
                        Point(latitude=5, longitude=x, elevation=elevation),
                        ShapelyPoint(x, 5, elevation),
                    ):
                        with self.subTest(platform=platform, point=point):
                            observations = collect_platform_observations(
                                point,
                                platform,
                                self.start,
                                self.end,
                                elevation=elevation,
                            )
                            self.assertEqual(len(observations), 1)
                            self.assertEqual(observations.geometry.iloc[0].x, x)
                # points elsewhere are not observed
                for x in (6, 174, -186):
                    with self.subTest(platform=platform, x=x):
                        observations = collect_platform_observations(
                            Point(latitude=5, longitude=x, elevation=elevation),
                            platform,
                            self.start,
                            self.end,
                            elevation=elevation,
                        )
                        self.assertEqual(len(observations), 0)

    def test_footprint_observations_across_antimeridian(self):
        """
        Test that the observations by a satellite's footprints of points with
        longitudes beyond 180 degrees have the times and angles of those at
        the same places within them, and the hashes that
        `collect_observations` gives.
        """
        times = pd.date_range(self.start, self.end, freq="1min").to_pydatetime()
        footprints = collect_ground_track(self.satellite, list(times))
        for within, beyond in ((-173, 187), (173, -187), (-180, 180)):
            with self.subTest(beyond):
                expected, observations = (
                    collect_footprint_observations(
                        Point(latitude=40, longitude=x),
                        footprints,
                        platforms=self.satellite,
                    )
                    for x in (within, beyond)
                )
                self.assertGreater(len(expected), 0)
                self.assertListEqual(list(observations.start), list(expected.start))
                self.assertListEqual(list(observations.end), list(expected.end))
                for column in ("platform_alt", "platform_az"):
                    pd.testing.assert_series_equal(
                        observations[column], expected[column]
                    )
                accesses = collect_observations(
                    Point(latitude=40, longitude=beyond),
                    self.satellite,
                    self.start,
                    self.end,
                )
                self.assertEqual(
                    set(observations.target_hash), set(accesses.target_hash)
                )

    def test_drawn_footprints_across_antimeridian(self):
        """
        Test that footprints drawn beyond 180 degrees of longitude observe
        the points and regions that those split at the antimeridian do,
        whichever way the longitudes of either are given.
        """
        targets = [
            (ShapelyPoint(187, 5), 1),
            (ShapelyPoint(-173, 5), 1),
            (ShapelyPoint(175, 5), 1),
            (ShapelyPoint(-185, 5), 1),
            (ShapelyPoint(7, 5), 0),
            (ShapelyPoint(165, 5), 0),
            (ShapelyPoint(195, 5), 0),
            (box(185, 2, 189, 8), 1),
            (box(-175, 2, -171, 8), 1),
            (box(172, 2, 188, 8), 1),
            (box(5, 2, 9, 8), 0),
        ]
        for footprint in (
            box(170, 0, 190, 10),
            box(-190, 0, -170, 10),
            MultiPolygon([box(170, 0, 180, 10), box(-180, 0, -170, 10)]),
        ):
            # (with a footprint that is not beyond 180 degrees)
            footprints = gpd.GeoDataFrame(
                {
                    "time": [self.start, self.end],
                    "satellite": ["A", "B"],
                    "instrument": ["Imager", "Imager"],
                    "valid_obs": [True, True],
                },
                geometry=[footprint, box(50, 0, 60, 10)],
                crs="EPSG:4326",
            )
            given = footprints.copy(deep=True)
            for target, count in targets:
                with self.subTest(footprint=footprint.bounds, target=target):
                    observations = collect_footprint_observations(target, footprints)
                    self.assertEqual(len(observations), count)
                    # a region is observed on both sides
                    self.assertAlmostEqual(
                        sum(g.area for g in observations.geometry), count * target.area
                    )
            # the footprints given are not changed
            self.assertTrue(footprints.equals(given))


if __name__ == "__main__":
    unittest.main()
