"""
Unit tests for tatc.analysis.repeat_ground_tracks.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone
from math import gcd

import geopandas as gpd
import numpy as np
from shapely.geometry import Point

from tatc import constants
from tatc.analysis import (
    collect_observations,
    collect_orbit_track,
    find_repeat_ground_tracks,
)
from tatc.schemas import (
    CircularOrbit,
    Instrument,
    RepeatGroundTrackOrbit,
    Satellite,
    SunSynchronousOrbit,
)
from tatc.schemas.orbit.repeat_ground_track import compute_repeat_ground_track
from tatc.utils import swath_width_to_field_of_regard

START = datetime(2026, 7, 1, tzinfo=timezone.utc)
NODE = {"time": START, "longitude": 0}


def _find(revolutions, days, inclination=None, altitudes=(300e3, 2000e3)):
    """The row of a repeat ground track."""
    tracks = find_repeat_ground_tracks(altitudes, days, inclination, min_days=days)
    (row,) = tracks[tracks.revolutions == revolutions].itertuples()
    return row


class TestFindRepeatGroundTracks(unittest.TestCase):
    """
    Unit tests for finding repeat ground tracks.
    """

    def test_missions(self):
        """
        Tests the orbits of missions, by their published mean semimajor axes and
        inclinations.
        """
        for name, revolutions, days, given, axis, inclination in (
            ("Landsat 8", 233, 16, None, 7077.7, 98.2),
            ("Sentinel-1", 175, 12, None, 7071.0, 98.18),
            ("Sentinel-3", 385, 27, None, 7177.9, 98.62),
            ("Jason-3", 127, 10, 66.039, 7714.43, 66.039),
        ):
            with self.subTest(name):
                found = _find(revolutions, days, given)
                self.assertAlmostEqual(found.mean_semimajor_axis / 1e3, axis, delta=0.1)
                self.assertAlmostEqual(found.inclination, inclination, delta=0.02)
                self.assertEqual(found.is_sun_synchronous, given is None)
        # Jason-3 repeats in 9.9156 days, Landsat 8 in 16 solar days
        self.assertAlmostEqual(found.repeat_cycle / timedelta(days=1), 9.9156, places=3)
        landsat = _find(233, 16)
        self.assertEqual(landsat.repeat_cycle, timedelta(days=16))
        self.assertAlmostEqual(landsat.track_spacing / 1e3, 172, delta=0.1)
        # Landsat observes the next path 7 days later (or 9 days before)
        self.assertEqual(landsat.neighbor_days, 7)
        self.assertEqual(_find(143, 10).neighbor_days, 3)
        self.assertEqual(_find(15, 1).neighbor_days, 0)

    def test_complete(self):
        """
        Tests that every repeat between the altitudes is found, once, and none
        beyond them.
        """
        for inclination in (None, 0.1, 51.6, 179.0):
            for lowest, highest in ((400e3, 900e3), (4000e3, 7000e3)):
                with self.subTest(inclination=inclination, lowest=lowest):
                    found = find_repeat_ground_tracks((lowest, highest), 6, inclination)
                    expected = set()
                    for days in range(1, 7):
                        for revolutions in range(days, 17 * days):
                            if gcd(revolutions, days) > 1:
                                continue
                            try:
                                element = compute_repeat_ground_track(
                                    revolutions, days, inclination
                                )
                            except ValueError:
                                self.assertIsNone(inclination)
                                continue
                            if lowest <= element.get_mean_altitude() <= highest:
                                expected.add((revolutions, days))
                    pairs = list(zip(found.revolutions, found.days))
                    self.assertEqual(len(pairs), len(set(pairs)))
                    self.assertEqual(set(pairs), expected)

    def test_orbits(self):
        """
        Tests that the orbits built from rows are at their altitudes and
        inclinations and repeat, as are circular and sun-synchronous orbits
        built from the altitudes.
        """
        tracks = find_repeat_ground_tracks((700e3, 760e3), 3, [None, 51.6])
        self.assertEqual(set(tracks.is_sun_synchronous), {True, False})
        for row in tracks.itertuples():
            with self.subTest(revolutions=row.revolutions, days=row.days):
                orbit = RepeatGroundTrackOrbit(
                    revolutions=row.revolutions,
                    days=row.days,
                    inclination=None if row.is_sun_synchronous else row.inclination,
                    ascending_node=NODE,
                )
                self.assertAlmostEqual(
                    orbit.get_mean_altitude(), row.altitude, delta=0.01
                )
                self.assertAlmostEqual(
                    orbit.get_inclination(), row.inclination, places=6
                )
                circular = (
                    SunSynchronousOrbit(
                        mean_altitude=row.altitude,
                        equator_crossing_time="10:30",
                        epoch=START,
                    )
                    if row.is_sun_synchronous
                    else CircularOrbit(
                        mean_altitude=row.altitude,
                        inclination=row.inclination,
                        epoch=START,
                    )
                )
                for repeating in (orbit, circular):
                    satellite = Satellite(name="s", orbit=repeating)
                    track = collect_orbit_track(
                        satellite, [START, START + row.repeat_cycle]
                    ).geometry
                    self.assertAlmostEqual(track.x[0], track.x[1], delta=0.01)
                    self.assertAlmostEqual(track.y[0], track.y[1], delta=0.01)

    def test_min_swath_width(self):
        """
        Tests that the narrowest swath covers the equator in a cycle by
        ascending passes alone, and one a little narrower does not.
        """
        points = [Point(longitude, 0.0) for longitude in np.arange(0, 24, 0.05)]
        targets = gpd.GeoDataFrame(geometry=points, crs="EPSG:4326")
        for revolutions, days, inclination in ((44, 3, None), (29, 2, 40.0)):
            row = _find(revolutions, days, inclination)
            orbit = RepeatGroundTrackOrbit(
                revolutions=revolutions,
                days=days,
                inclination=inclination,
                ascending_node=NODE,
            )
            shares = []
            for factor in (0.97, 1.03):
                satellite = Satellite(
                    name="s",
                    orbit=orbit,
                    instruments=[
                        Instrument(
                            name="i",
                            field_of_regard=swath_width_to_field_of_regard(
                                row.altitude, factor * row.min_swath_width
                            ),
                        )
                    ],
                )
                found = collect_observations(
                    targets, satellite, START, START + row.repeat_cycle
                )
                before, after = (
                    collect_orbit_track(
                        satellite, [t + timedelta(seconds=s) for t in found.epoch]
                    ).geometry.y.to_numpy()
                    for s in (0, 10)
                )
                ascending = after > before
                shares.append(found.target_hash[ascending].nunique() / len(points))
            with self.subTest(inclination=inclination):
                self.assertLess(shares[0], 0.99)
                self.assertGreater(shares[0], 0.94)
                self.assertEqual(shares[1], 1)

    def test_order_and_empty(self):
        """
        Tests that rows are by inclination as given, days, and altitude, and that
        a range without repeats gives an empty table with the same columns.
        """
        tracks = find_repeat_ground_tracks((500e3, 900e3), 5, [60, None, 60])
        first = tracks.is_sun_synchronous.to_numpy()
        self.assertFalse(first[0])
        self.assertEqual(np.count_nonzero(np.diff(first)), 1)
        for _, rows in tracks.groupby("is_sun_synchronous"):
            self.assertFalse(rows.duplicated(["revolutions", "days"]).any())
            order = rows.sort_values(["days", "altitude"])
            self.assertEqual(list(order.index), list(rows.index))
        self.assertEqual(tracks.days.max(), 5)
        self.assertEqual(tracks.days.min(), 1)
        empty = find_repeat_ground_tracks((700e3, 701e3), 2)
        self.assertEqual(len(empty), 0)
        self.assertEqual(list(empty), list(tracks))
        self.assertEqual(list(empty.dtypes), list(tracks.dtypes))

    def test_invalid(self):
        """
        Tests the errors of ranges and inclinations.
        """
        for altitudes, days, options, message in (
            ((800e3, 700e3), 5, {}, "altitudes"),
            ((0, 700e3), 5, {}, "altitudes"),
            ((700e3, 800e3), 0, {}, "min_days"),
            ((700e3, 800e3), 5, {"min_days": 6}, "min_days"),
            ((700e3, 800e3), 5, {"inclination": 180}, "inclination"),
            ((700e3, 800e3), 5, {"inclination": [None, 0]}, "inclination"),
        ):
            with self.subTest(message=message, options=options):
                with self.assertRaisesRegex(ValueError, message):
                    find_repeat_ground_tracks(altitudes, days, **options)
        # too high to be sun-synchronous
        self.assertEqual(len(find_repeat_ground_tracks((9000e3, 20000e3), 2)), 0)
        with self.assertRaisesRegex(ValueError, "sun-synchronous"):
            RepeatGroundTrackOrbit(revolutions=3, days=1, ascending_node=NODE)

    def test_constant(self):
        """
        Tests that tracks are spaced evenly around the equator.
        """
        self.assertAlmostEqual(
            _find(15, 1).track_spacing * 15,
            constants.EARTH_EQUATORIAL_CIRCUMFERENCE,
            places=3,
        )
