"""
Unit tests for the pairs of two sets of observations.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Geod
from shapely.geometry import MultiPoint, Point, box

from tatc.analysis import collect_observations, pair_observations
from tatc.export import from_dict, to_dict
from tatc.utils import hash_geometry

from .common import IssConstellationTestCase

T0 = pd.Timestamp("2022-06-01", tz="UTC")
MINUTE = timedelta(minutes=1)


def _observe(minutes, x=0.0, y=0.0, **columns):
    """Builds observations at times (minutes after T0) of points."""
    minutes = np.atleast_1d(np.asarray(minutes, dtype=float))
    x, y = np.broadcast_to(x, minutes.shape), np.broadcast_to(y, minutes.shape)
    return gpd.GeoDataFrame(
        {"epoch": T0 + pd.to_timedelta(minutes, unit="min"), **columns},
        geometry=gpd.points_from_xy(x, y),
        crs="EPSG:4326",
    )


def _get_angle(alt_1, az_1, alt_2, az_2):
    """The angle between two directions at one place, by its cosine."""
    alt_1, az_1, alt_2, az_2 = np.radians([alt_1, az_1, alt_2, az_2])
    return np.degrees(
        np.arccos(
            np.sin(alt_1) * np.sin(alt_2)
            + np.cos(alt_1) * np.cos(alt_2) * np.cos(az_1 - az_2)
        )
    )


class TestPairObservations(unittest.TestCase):
    """
    Unit tests for `pair_observations` with synthetic observations.
    """

    def test_columns_of_both(self):
        """
        Each pair has the columns of both observations, whatever the order of
        their times.
        """
        first = _observe([10, 0], satellite="A", quality=[1, 2])
        second = _observe([7], satellite="B", temperature=280.5)
        pairs = pair_observations(first, second, 7 * MINUTE)
        self.assertEqual(
            list(pairs.columns),
            ["target_hash", "geometry", "time_difference"]
            + ["epoch_1", "satellite_1", "quality_1"]
            + ["epoch_2", "satellite_2", "temperature_2"],
        )
        self.assertIsInstance(pairs, gpd.GeoDataFrame)
        self.assertEqual(pairs.crs, "EPSG:4326")
        # in order of the first times, with the second's less the first's
        self.assertEqual(pairs.quality_1.tolist(), [2, 1])
        self.assertEqual(
            pairs.time_difference.tolist(),
            [pd.Timedelta(minutes=7), pd.Timedelta(minutes=-3)],
        )
        self.assertTrue((pairs.epoch_2 - pairs.epoch_1).eq(pairs.time_difference).all())
        self.assertEqual(pairs.temperature_2.tolist(), [280.5, 280.5])
        self.assertEqual(set(pairs.target_hash), {hash_geometry(Point(0, 0))})
        self.assertEqual(pairs.geometry[0], Point(0, 0))
        # the observations are unchanged
        self.assertNotIn("target_hash", first.columns)

    def test_limit_inclusive(self):
        """
        Observations pair at the maximum time difference exactly.
        """
        first, second = _observe([0, 100]), _observe([-5, 5, 5.001, 100])
        pairs = pair_observations(first, second, 5 * MINUTE)
        self.assertEqual(len(pairs), 3)
        self.assertEqual(len(pair_observations(first, second, timedelta(0))), 1)
        nearby = pair_observations(first, second, 5 * MINUTE, max_distance=0)
        self.assertEqual(len(nearby), 3)
        nearby = pair_observations(first, second, timedelta(0), max_distance=0)
        self.assertEqual(len(nearby), 1)
        # any time difference
        self.assertEqual(
            len(pair_observations(first, second, timedelta(days=106000))), 8
        )

    def test_same_as_brute_force(self):
        """
        The pairs are those of comparing every two observations, of the same
        targets or within a distance, also across the antimeridian and poles.
        """
        rng = np.random.default_rng(0)
        geod = Geod(ellps="WGS84")
        for lon, lat, spread in ((0, 45, 2), (180, 0, 2), (0, 89.5, 180)):
            with self.subTest(lon=lon, lat=lat):

                def draw(count):
                    x = lon + rng.uniform(-spread, spread, count)
                    y = lat + rng.uniform(-0.5, 0.5, count)
                    step = spread / 10
                    x = (np.round(x / step) * step + 180) % 360 - 180
                    return _observe(
                        rng.uniform(0, 100, count).round(), x, np.round(y * 5) / 5
                    )

                first, second = draw(200), draw(300)
                i, j = np.meshgrid(np.arange(200), np.arange(300), indexing="ij")
                i, j = i.ravel(), j.ravel()
                late = np.abs(
                    second.epoch.to_numpy()[j] - first.epoch.to_numpy()[i]
                ) <= np.timedelta64(10, "m")
                one, two = first.geometry.iloc[i], second.geometry.iloc[j]
                _, _, distance = geod.inv(
                    one.x.to_numpy(),
                    one.y.to_numpy(),
                    two.x.to_numpy(),
                    two.y.to_numpy(),
                )
                first["row"], second["row"] = np.arange(200), np.arange(300)
                for limit in (None, 25e3):
                    expected = late & (
                        distance <= 25e3
                        if limit
                        else (one.x.to_numpy() == two.x.to_numpy())
                        & (one.y.to_numpy() == two.y.to_numpy())
                    )
                    pairs = pair_observations(first, second, 10 * MINUTE, limit)
                    self.assertGreater(expected.sum(), 5)
                    self.assertEqual(
                        sorted(zip(pairs.row_1, pairs.row_2)),
                        sorted(zip(i[expected], j[expected])),
                    )
                    if limit:
                        lookup = distance.reshape(200, 300)[pairs.row_1, pairs.row_2]
                        np.testing.assert_allclose(pairs.separation, lookup, atol=1e-6)
                    self.assertTrue(pairs.epoch_1.is_monotonic_increasing)
                    self.assertTrue(
                        (pairs.groupby("row_1").epoch_2.diff().dropna())
                        .ge(pd.Timedelta(0))
                        .all()
                    )

    def test_places(self):
        """
        Pairs of nearby points give the place of both, whatever their
        elevations.
        """
        first = _observe([0], 10, 40)
        second = _observe([1, 2], [10.1, 12], 40, name=["near", "far"])
        second = second.set_geometry(
            gpd.points_from_xy(second.geometry.x, second.geometry.y, [5e3, 0]),
            crs="EPSG:4326",
        )
        pairs = pair_observations(first, second, 5 * MINUTE, max_distance=20e3)
        self.assertEqual(pairs.name_2.tolist(), ["near"])
        self.assertAlmostEqual(pairs.separation[0], 8539, delta=1)
        for margin, count in ((-0.01, 0), (0.01, 1)):
            limit = pairs.separation[0] + margin
            found = pair_observations(first, second, 5 * MINUTE, max_distance=limit)
            self.assertEqual(len(found), count)
        self.assertEqual(pairs.geometry[0], Point(10, 40))
        self.assertEqual(pairs.geometry_2[0].z, 5e3)
        self.assertEqual(pairs.target_hash_2[0], hash_geometry(second.geometry[0]))
        self.assertNotIn("separation", pair_observations(first, first, MINUTE).columns)

    def test_given_targets(self):
        """
        A given `target_hash` identifies the targets, also of regions.
        """
        first = _observe([0, 0], target_hash=["a", "b"]).set_geometry(
            [box(0, 0, 1, 1), box(1, 0, 2, 1)], crs="EPSG:4326"
        )
        second = _observe([1, 1], target_hash=["b", "c"])
        pairs = pair_observations(first, second, MINUTE)
        self.assertEqual(pairs.target_hash.tolist(), ["b"])
        self.assertEqual(pairs.geometry[0], box(1, 0, 2, 1))
        with self.assertRaisesRegex(ValueError, "first must be of points"):
            pair_observations(first, second, MINUTE, max_distance=1e3)

    def test_missing_target_hash(self):
        """
        An observation whose `target_hash` is missing pairs by that of its
        geometry, rather than with every other that has none.
        """
        first = _observe([0, 0, 0], [10, 20, 30], target_hash=["a", None, np.nan])
        second = _observe([1, 1, 1], [70, 20, 40], target_hash=[None, None, "a"])
        pairs = pair_observations(first, second, MINUTE)
        self.assertEqual(pairs.target_hash.tolist(), ["a", hash_geometry(Point(20, 0))])
        self.assertEqual(pairs.geometry.x.tolist(), [10, 20])
        # as those without the column do, whichever has it
        pairs = pair_observations(first, _observe([1], 30), MINUTE)
        self.assertEqual(pairs.geometry.x.tolist(), [30])
        # with a given hash that is a number
        numbers = _observe([0, 0], [10, 20], target_hash=[1, np.nan])
        pairs = pair_observations(numbers, numbers, MINUTE)
        self.assertEqual(pairs.target_hash.tolist(), [1, hash_geometry(Point(20, 0))])
        # the observations are unchanged
        self.assertEqual(first.target_hash.isna().tolist(), [False, True, True])

    def test_no_place(self):
        """
        Observations without a place have no pairs, unless by a given
        `target_hash`.
        """
        for place in (Point(), None):
            gdf = _observe([0, 0]).set_geometry([place, Point(0, 0)], crs="EPSG:4326")
            for one in (gdf, gdf.assign(target_hash=None)):
                with self.subTest(place=place, given="target_hash" in one):
                    pairs = pair_observations(one, one, MINUTE)
                    self.assertEqual(pairs.geometry.tolist(), [Point(0, 0)])
            given = gdf.assign(target_hash=["a", "b"])
            self.assertEqual(len(pair_observations(given, given, MINUTE)), 2)
        gdf = _observe([0, 0]).set_geometry([Point(), Point(0, 0)], crs="EPSG:4326")
        self.assertEqual(len(pair_observations(gdf, gdf, MINUTE, max_distance=1)), 1)

    def test_other_geometry(self):
        """
        Observations with several geometries pair by their active one, and
        keep the others.
        """
        profile = _observe([0], 10, 40).rename_geometry("position")
        profile["geometry"] = gpd.GeoSeries([MultiPoint([(10, 40), (11, 41)])])
        sonde = _observe([1], 10, 40)
        pairs = pair_observations(profile, sonde, MINUTE, max_distance=1)
        self.assertEqual(pairs.geometry[0], Point(10, 40))
        self.assertEqual(pairs.geometry_1[0].geom_type, "MultiPoint")
        pairs = pair_observations(sonde, profile, MINUTE, max_distance=1)
        self.assertEqual(pairs.position_2[0], Point(10, 40))
        self.assertEqual(pairs.geometry_2[0].geom_type, "MultiPoint")

    def test_angles(self):
        """
        The angle difference is that between the directions to the platforms,
        also of a platform on the other side of the vertical.
        """
        first = _observe([0, 0, 0], platform_alt=60.0, platform_az=90.0)
        first["platform_alt"] = [60.0, 60.0, np.nan]
        second = _observe([1, 2], platform_alt=[60.0, 50], platform_az=[270.0, 100])
        pairs = pair_observations(first, second, 5 * MINUTE)
        self.assertEqual(len(pairs), 6)
        np.testing.assert_allclose(
            pairs.angle_difference,
            [60, 60, np.nan] + [_get_angle(60, 90, 50, 100)] * 2 + [np.nan],
            atol=1e-9,
        )
        pairs = pair_observations(first, second, 5 * MINUTE, max_angle_difference=15)
        self.assertEqual(pairs.platform_az_2.tolist(), [100, 100])
        # identical directions are not apart
        same = pair_observations(first, first, MINUTE, max_angle_difference=0)
        self.assertEqual(len(same), 4)

    def test_angles_near_pole(self):
        """
        Directions at different places are compared in space, as the azimuths
        of a platform differ much between points on either side of a pole.
        """
        first = _observe([0], 0, 89.99, platform_alt=45.0, platform_az=0.0)
        second = _observe([0], 180, 89.99, platform_alt=45.0, platform_az=180.0)
        pairs = pair_observations(first, second, MINUTE, max_distance=5e3)
        self.assertAlmostEqual(pairs.angle_difference[0], 0.02, delta=1e-6)
        # east at one longitude is south a quarter of the way around
        first["platform_az"] = 90.0
        second["geometry"] = gpd.points_from_xy([90], [89.99], crs="EPSG:4326")
        pairs = pair_observations(first, second, MINUTE, max_distance=5e3)
        self.assertLess(pairs.angle_difference[0], 0.02)

    def test_nearest(self):
        """
        With `nearest`, each first observation keeps its pair nearest in time
        or in distance.
        """
        first = _observe([0, 60, 200], 0, 0, name=["a", "b", "c"])
        second = _observe(
            [-5, 5, 2, 58], [0.02, 0.01, 0.05, 0], 0, name=["w", "x", "y", "z"]
        )
        args = (first, second, 10 * MINUTE)
        pairs = pair_observations(*args, max_distance=10e3, nearest="time")
        self.assertEqual(pairs.name_1.tolist(), ["a", "b"])
        self.assertEqual(pairs.name_2.tolist(), ["y", "z"])
        pairs = pair_observations(*args, max_distance=10e3, nearest="distance")
        self.assertEqual(pairs.name_2.tolist(), ["x", "z"])
        # of two as near in time, the nearer in distance
        pairs = pair_observations(*args, max_distance=3e3, nearest="time")
        self.assertEqual(pairs.name_2.tolist(), ["x", "z"])
        # of two as near in distance, the nearer in time
        second["geometry"] = gpd.points_from_xy([0] * 4, [0] * 4, crs="EPSG:4326")
        pairs = pair_observations(first, second, 10 * MINUTE, nearest="distance")
        self.assertEqual(pairs.name_2.tolist(), ["y", "z"])
        # of those within the angle
        for gdf, azimuths in ((first, [0] * 3), (second, [0, 90, 180, 0])):
            gdf["platform_alt"], gdf["platform_az"] = 45.0, azimuths
        pairs = pair_observations(*args, max_angle_difference=10, nearest="time")
        self.assertEqual(pairs.name_2.tolist(), ["w", "z"])

    def test_nearest_valid(self):
        """
        With `nearest`, a valid observation (`valid_obs`) is preferred to one
        nearer that is not, which is kept if there is no other.
        """
        first = _observe([0, 60], name=["a", "b"])
        second = _observe([0, 2, 3, 60], [0, 0.01, 0.02, 0])
        second["name"] = ["w", "x", "y", "z"]
        for valid in (
            [False, True, True, False],
            pd.array([None, True, True, False], dtype="boolean"),
        ):
            second["valid_obs"] = valid
            for nearest in ("time", "distance"):
                with self.subTest(valid=valid, nearest=nearest):
                    pairs = pair_observations(
                        first, second, 5 * MINUTE, max_distance=5e3, nearest=nearest
                    )
                    self.assertEqual(pairs.name_2.tolist(), ["x", "z"])
        # every pair, valid or not, without it
        pairs = pair_observations(first, second, 5 * MINUTE, max_distance=5e3)
        self.assertEqual(pairs.name_2.tolist(), ["w", "x", "y", "z"])

    def test_targets(self):
        """
        The columns of the targets are given for each pair.
        """
        stations = _observe([0, 0, 0], [0, 1, 2]).drop(columns="epoch")
        stations["station"], stations["depth"] = ["x", "y", "z"], [1, 2, 3]
        first, second = _observe([0, 0, 0], [1, 0, 5]), _observe([1, 1, 1], [0, 1, 5])
        pairs = pair_observations(first, second, MINUTE, targets=stations)
        self.assertEqual(pairs.station.tolist()[:2], ["y", "x"])
        self.assertTrue(pd.isna(pairs.station[2]))
        self.assertEqual(list(pairs.columns[2:4]), ["station", "depth"])
        # stations at one place, observed or not
        twins = pd.concat([stations, stations[stations.station == "z"]])
        self.assertEqual(
            len(pair_observations(first, second, MINUTE, targets=twins)), 3
        )
        twins = pd.concat([stations, stations[stations.station == "x"]])
        with self.assertRaisesRegex(ValueError, "same place"):
            pair_observations(first, second, MINUTE, targets=twins)
        with self.assertRaisesRegex(ValueError, "named as.*time_difference"):
            pair_observations(
                first,
                second,
                MINUTE,
                targets=stations.rename(columns={"depth": "time_difference"}),
            )
        with self.assertRaisesRegex(TypeError, "targets must be a GeoDataFrame"):
            pair_observations(first, second, MINUTE, targets=stations.geometry)

    def test_targets_given_hash(self):
        """
        Targets are those of a pair by their own `target_hash`, or else by
        that of their geometry.
        """
        first = _observe([0, 0], [0, 1], target_hash=["a", "b"])
        targets = first.drop(columns="epoch").assign(station=["x", "y"])
        pairs = pair_observations(first, first, MINUTE, targets=targets)
        self.assertEqual(pairs.station.tolist(), ["x", "y"])
        # of several at one place, that of the hash
        targets["geometry"] = gpd.points_from_xy([0, 0], [0, 0], crs="EPSG:4326")
        pairs = pair_observations(first, first, MINUTE, targets=targets)
        self.assertEqual(pairs.station.tolist(), ["x", "y"])
        # observations identified by their geometry
        first = first.drop(columns="target_hash")
        targets["geometry"] = first.geometry
        for hashes in (["a", "b"], [None, "b"]):
            targets["target_hash"] = hashes
            pairs = pair_observations(first, first, MINUTE, targets=targets)
            self.assertEqual(pairs.station.tolist(), ["x", "y"])
        # several targets of one hash
        first["target_hash"], targets["target_hash"] = "a", "a"
        with self.assertRaisesRegex(ValueError, "same target_hash"):
            pair_observations(first, first, MINUTE, targets=targets)

    def test_times(self):
        """
        Each kind of observation pairs by its own time, and those without one
        have no pairs.
        """
        first = _observe([0, 0]).rename(columns={"epoch": "time"})
        first.loc[1, "time"] = pd.NaT
        second = _observe([3]).drop(columns="epoch")
        second["start"], second["end"] = T0, T0 + timedelta(minutes=6)
        for limit in (None, 1.0):
            pairs = pair_observations(first, second, 5 * MINUTE, limit)
            self.assertEqual(pairs.time_difference.tolist(), [pd.Timedelta(minutes=3)])
        # times of another precision and time zone
        other = _observe([3])
        other["epoch"] = other.epoch.dt.tz_convert("Asia/Tokyo").dt.as_unit("s")
        pairs = pair_observations(first, other, 5 * MINUTE)
        self.assertEqual(pairs.time_difference.tolist(), [pd.Timedelta(minutes=3)])

    def test_projected(self):
        """
        Observations in another coordinate system pair by their longitudes and
        latitudes.
        """
        first, second = _observe([0], 10, 40), _observe([0], 10, 40.01)
        pairs = pair_observations(
            first.to_crs("EPSG:3857"), second, MINUTE, max_distance=2e3
        )
        self.assertAlmostEqual(pairs.geometry[0].y, 40)
        self.assertEqual(pairs.crs, "EPSG:4326")
        # without one, their coordinates are
        first = first.set_crs(None, allow_override=True)
        pairs = pair_observations(first, second, MINUTE, max_distance=2e3)
        self.assertEqual(pairs.crs, "EPSG:4326")
        self.assertAlmostEqual(pairs.separation[0], 1110.4, delta=1)

    def test_empty(self):
        """
        Without pairs, the result has the columns and types of one with them.
        """
        first = _observe([0], platform_alt=45.0, platform_az=0.0)
        targets = first[["geometry"]].assign(station="x")
        for limit in (None, 1e3):
            with self.subTest(limit=limit):
                options = {"max_distance": limit, "targets": targets}
                full = pair_observations(first, first, MINUTE, **options)
                late = first.assign(epoch=first.epoch + timedelta(days=1))
                for one, two in (
                    (first, late),
                    (first[:0], first),
                    (first, first[:0]),
                    (first[:0], first[:0]),
                ):
                    for nearest in (None, "time"):
                        empty = pair_observations(
                            one, two, MINUTE, nearest=nearest, **options
                        )
                        self.assertEqual(len(empty), 0)
                        self.assertEqual(list(empty.columns), list(full.columns))
                        self.assertEqual(empty.crs, full.crs)
                        for name in ("time_difference", "angle_difference", "epoch_2"):
                            self.assertEqual(empty[name].dtype, full[name].dtype)

    def test_export(self):
        """
        Pairs are written and read as plain values.
        """
        pairs = pair_observations(_observe([0, 9]), _observe([1]), MINUTE, 1e3)
        self.assertTrue(from_dict(to_dict(pairs)).equals(pairs))

    def test_invalid(self):
        """
        Arguments that cannot pair observations raise errors.
        """
        first = _observe([0])
        for options, message in (
            ({"max_time_difference": -MINUTE}, "max_time_difference"),
            ({"max_distance": -1}, "max_distance must be non-negative"),
            ({"max_distance": np.nan}, "max_distance must be non-negative"),
            ({"max_angle_difference": 181}, "from 0 to 180"),
            ({"max_angle_difference": 5}, "platform_alt and platform_az"),
            ({"nearest": "first"}, "nearest must be"),
        ):
            with self.subTest(options=options):
                with self.assertRaisesRegex(ValueError, message):
                    pair_observations(
                        first, first, **{"max_time_difference": MINUTE, **options}
                    )
        with self.assertRaisesRegex(ValueError, "second: observations must have a tim"):
            pair_observations(first, first.drop(columns="epoch"), MINUTE)
        with self.assertRaisesRegex(TypeError, "second must be a GeoDataFrame"):
            pair_observations(first, pd.DataFrame(first), MINUTE)


class TestPairCollectedObservations(IssConstellationTestCase):
    """
    Unit tests for `pair_observations` with collected observations.
    """

    def test_collected(self):
        """
        Pairs the observations of two satellites of the same points.
        """
        start = datetime(2022, 6, 1, tzinfo=timezone.utc)
        points = gpd.GeoDataFrame(
            {"station": ["a", "b"]},
            geometry=gpd.points_from_xy([0, 30], [0, 40]),
            crs="EPSG:4326",
        )
        one, two = (
            collect_observations(points, s, start, start + timedelta(days=5))
            for s in self.constellation.generate_members()[:2]
        )
        pairs = pair_observations(one, two, timedelta(hours=1), targets=points)
        merged = one.merge(two, on="target_hash", suffixes=("_1", "_2"))
        merged = merged[(merged.epoch_2 - merged.epoch_1).abs() <= timedelta(hours=1)]
        self.assertGreater(len(pairs), 0)
        self.assertEqual(len(pairs), len(merged))
        self.assertEqual(
            set(zip(pairs.epoch_1, pairs.epoch_2)),
            set(zip(merged.epoch_1, merged.epoch_2)),
        )
        self.assertEqual(
            pairs.station.tolist(),
            ["a" if x == 0 else "b" for x in pairs.geometry.x],
        )
        np.testing.assert_allclose(
            pairs.angle_difference,
            _get_angle(
                pairs.platform_alt_1,
                pairs.platform_az_1,
                pairs.platform_alt_2,
                pairs.platform_az_2,
            ),
            atol=1e-5,
        )
