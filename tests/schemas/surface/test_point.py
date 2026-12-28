"""
Unit tests for the Point schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import pandas as pd
from pydantic import ValidationError
from shapely.geometry import box

from tatc.analysis import collect_downlinks, collect_observations, collect_radar_track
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


if __name__ == "__main__":
    unittest.main()
