"""
Unit tests for the tatc.utils.geometry module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import MultiPolygon, Point, Polygon

from tatc.utils import (
    geodesic_destination,
    geodesic_distance,
    get_planar_bounds,
    hash_geometry,
    normalize_geometry,
    project_polygon_to_elevation,
    split_polygon,
)
from tatc.constants import EARTH_EQUATORIAL_RADIUS, EARTH_POLAR_RADIUS
from tatc.schemas import Point as TatcPoint
from tatc._core.ellipsoid import (
    get_geodetic_coordinates,
    get_surface_directions,
    get_surface_positions,
)
from tatc.utils._polygons import (
    get_boundary_arcs,
    get_nearest_arc_points,
    project_equal_area,
)
from tatc._core.geometry import get_point_coordinates, hash_geometries


class TestGeometry(unittest.TestCase):  # pylint: disable=too-many-public-methods
    """
    Unit tests for the tatc.utils.geometry module.
    """

    def test_hash_geometry_negative_zero(self):
        """
        Test that negative zero coordinates have the hash of positive ones.
        """
        value = hash_geometry(Point(0.0, 0.0))
        for point in (Point(-0.0, 0.0), Point(0.0, -0.0), Point(0.0, 0.0, -0.0)):
            self.assertEqual(hash_geometry(point), value)
        self.assertEqual(
            hash_geometry(Polygon([(-0.0, 0), (1, 0), (1, 1), (0, 1)])),
            hash_geometry(Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])),
        )

    def test_hash_geometry(self):
        """
        Test that a geometry's hash is 16 hexadecimal digits, the same for
        equal geometries with vertices in a different order or orientation,
        or without z coordinates at zero elevation, and different for
        different geometries.
        """
        polygon = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
        value = hash_geometry(polygon)
        self.assertEqual(len(value), 16)
        int(value, 16)
        self.assertEqual(
            hash_geometry(Polygon([(1, 1), (1, 0), (0, 0), (0, 1)])), value
        )
        self.assertNotEqual(
            hash_geometry(Polygon([(0, 0), (1, 0), (1, 2), (0, 2)])), value
        )
        self.assertNotEqual(
            hash_geometry(
                Polygon([(0, 0, 100), (1, 0, 100), (1, 1, 100), (0, 1, 100)])
            ),
            value,
        )
        self.assertEqual(
            hash_geometry(Polygon([(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)])), value
        )
        self.assertEqual(hash_geometry(Point(1, 2)), hash_geometry(Point(1, 2, 0)))
        # points at the same location but different elevations are distinct
        self.assertNotEqual(hash_geometry(Point(1, 2)), hash_geometry(Point(1, 2, 100)))

    def test_hash_geometries_of_none(self):
        """The hashes of no geometries are objects, not numbers, in a data
        frame (such as of no targets, or no points in a mask)."""
        self.assertEqual(
            list(hash_geometries([Point(1, 2)])), [hash_geometry(Point(1, 2))]
        )
        self.assertEqual(pd.DataFrame({"hash": hash_geometries([])})["hash"].dtype, "O")

    def test_geodesic_distance_pole_to_equator(self):
        """
        Test the geodesic distance from the North pole to the equator
        against the published WGS 84 meridian quadrant length (a meridian
        is itself a geodesic, so this distance is exact): 10001965.7293
        meters.
        """
        self.assertAlmostEqual(
            geodesic_distance(0, 90, 0, 0), 10001965.7293, delta=0.01
        )

    def test_geodesic_destination_one_degree_at_equator(self):
        """
        Test traveling due east along the equator for the known WGS 84
        equatorial circumference fraction (the equator is itself a
        geodesic, so this distance is exact): one degree of longitude
        is 111319.4908 meters.
        """
        lon, lat = geodesic_destination(0, 0, 90, 111319.4908)
        self.assertAlmostEqual(lon, 1, delta=1e-6)
        self.assertAlmostEqual(lat, 0, delta=1e-6)

    def test_project_polygon_to_elevation_polygon_with_hole(self):
        """
        Test that both exterior and interior ring coordinates are assigned
        the specified elevation.
        """
        exterior = [(0, 0), (10, 0), (10, 10), (0, 10), (0, 0)]
        interior = [(2, 2), (2, 4), (4, 4), (4, 2), (2, 2)]
        polygon = Polygon(exterior, [interior])
        result = project_polygon_to_elevation(polygon, 250)
        self.assertEqual(
            list(result.exterior.coords), [(x, y, 250) for x, y in exterior]
        )
        self.assertEqual(len(list(result.interiors)), 1)
        self.assertEqual(
            list(result.interiors[0].coords), [(x, y, 250) for x, y in interior]
        )

    def test_project_polygon_to_elevation_overwrites_existing_z(self):
        """
        Test that an existing z-coordinate is replaced (not offset) by the
        specified elevation.
        """
        polygon = Polygon(
            [(0, 0, 100), (10, 0, 100), (10, 10, 100), (0, 10, 100), (0, 0, 100)]
        )
        result = project_polygon_to_elevation(polygon, 50)
        self.assertEqual(
            list(result.exterior.coords),
            [(x, y, 50) for x, y, _ in polygon.exterior.coords],
        )

    def test_split_polygon_nominal_small(self):
        """
        Test that a polygon that does not cross the antimeridian or poles is not split.
        """
        polygon = Polygon([(-10, 10), (10, 10), (10, -10), (-10, -10), (-10, 10)])
        self.assertEqual(split_polygon(polygon), polygon)

    def test_split_polygon_nominal_large(self):
        """
        Test that a polygon that does not cross the antimeridian or poles is not split.
        """
        polygon = Polygon([(-90, 10), (90, 10), (90, -10), (-90, -10), (-90, 10)])
        self.assertEqual(split_polygon(polygon), polygon)

    def test_split_polygon_nominal_boundary(self):
        """
        Test that a polygon touching (but not exceeding) 90 degrees
        latitude is not split.
        """
        polygon = Polygon([(-10, 90), (10, 90), (10, 80), (-10, 80), (-10, 90)])
        self.assertEqual(split_polygon(polygon), polygon)

    def test_split_polygon_north_pole(self):
        """
        Test that a polygon that crosses the north pole is split into two polygons.
        """
        polygon = Polygon([(-50, 95), (-20, 95), (-20, 85), (-50, 85), (-50, 95)])
        result = MultiPolygon(
            [
                Polygon([(130, 85), (160, 85), (160, 90), (130, 90), (130, 85)]),
                Polygon([(-20, 90), (-20, 85), (-50, 85), (-50, 90), (-20, 90)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_north_pole_crosses_prime_meridian(self):
        """
        Test that a polygon crossing the north pole AND straddling the
        prime meridian is split into three valid polygons: the part below
        the pole, and the two halves above it wrapped to either side.
        """
        polygon = Polygon([(-10, 95), (10, 95), (10, 85), (-10, 85), (-10, 95)])
        result = MultiPolygon(
            [
                Polygon([(10, 90), (10, 85), (-10, 85), (-10, 90), (10, 90)]),
                Polygon([(170, 85), (180, 85), (180, 90), (170, 90), (170, 85)]),
                Polygon([(-180, 85), (-170, 85), (-170, 90), (-180, 90), (-180, 85)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_north_pole_with_hole(self):
        """
        Test that an interior ring (hole) survives the split, wrapped
        along with the piece that contains it.
        """
        polygon = Polygon(
            [(-50, 95), (-20, 95), (-20, 85), (-50, 85), (-50, 95)],
            [[(-45, 91), (-45, 93), (-40, 93), (-40, 91), (-45, 91)]],
        )
        result = split_polygon(polygon)
        self.assertIsInstance(result, MultiPolygon)
        self.assertTrue(result.is_valid)
        wrapped_part = next(g for g in result.geoms if len(g.interiors) > 0)
        self.assertTrue(
            Polygon(wrapped_part.interiors[0]).equals(
                Polygon([(135, 89), (140, 89), (140, 87), (135, 87), (135, 89)])
            )
        )

    def test_split_polygon_north_pole_multipolygon(self):
        """
        Test that a multipolygon that crosses the north pole is split into multiple polygons.
        """
        polygon = MultiPolygon(
            [
                Polygon([(-150, 95), (-120, 95), (-120, 85), (-150, 85), (-150, 95)]),
                Polygon([(150, 95), (120, 95), (120, 85), (150, 85), (150, 95)]),
            ]
        )
        result = MultiPolygon(
            [
                Polygon([(-150, 85), (-150, 90), (-120, 90), (-120, 85), (-150, 85)]),
                Polygon([(30, 90), (30, 85), (60, 85), (60, 90), (30, 90)]),
                Polygon([(120, 85), (120, 90), (150, 90), (150, 85), (120, 85)]),
                Polygon([(-60, 90), (-60, 85), (-30, 85), (-30, 90), (-60, 90)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_north_pole_top_multipolygon(self):
        """
        Test that a polygon that crosses the north pole is split into two polygons.
        """
        polygon = Polygon(
            [
                (-150, 95),
                (-140, 95),
                (-140, 85),
                (-130, 85),
                (-130, 95),
                (-120, 95),
                (-120, 85),
                (-150, 85),
                (-150, 95),
            ]
        )
        result = MultiPolygon(
            [
                Polygon([(50, 90), (60, 90), (60, 85), (50, 85), (50, 90)]),
                Polygon([(30, 90), (40, 90), (40, 85), (30, 85), (30, 90)]),
                Polygon([(-150, 85), (-150, 90), (-140, 90), (-140, 85), (-150, 85)]),
                Polygon([(-130, 85), (-130, 90), (-120, 90), (-120, 85), (-130, 85)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_south_pole(self):
        """
        Test that a polygon that crosses the south pole is split into two polygons.
        """
        polygon = Polygon(
            [(-150, -95), (-120, -95), (-120, -85), (-150, -85), (-150, -95)]
        )
        result = MultiPolygon(
            [
                Polygon(
                    [(-150, -90), (-150, -85), (-120, -85), (-120, -90), (-150, -90)]
                ),
                Polygon([(30, -85), (30, -90), (60, -90), (60, -85), (30, -85)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_south_pole_crosses_prime_meridian(self):
        """
        Test that a polygon crossing the south pole AND straddling the
        prime meridian is split into three valid polygons: the part above
        the pole, and the two halves below it wrapped to either side.
        """
        polygon = Polygon([(-10, -95), (10, -95), (10, -85), (-10, -85), (-10, -95)])
        result = MultiPolygon(
            [
                Polygon([(-10, -90), (-10, -85), (10, -85), (10, -90), (-10, -90)]),
                Polygon(
                    [
                        (-170, -90),
                        (-170, -85),
                        (-180, -85),
                        (-180, -90),
                        (-170, -90),
                    ]
                ),
                Polygon([(180, -85), (170, -85), (170, -90), (180, -90), (180, -85)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_antimeridian_short_cw(self):
        """
        Test that a polygon that crosses the antimeridian is split into two polygons.
        """
        polygon = Polygon([(170, 10), (-170, 10), (-170, -10), (170, -10), (170, 10)])
        result = MultiPolygon(
            [
                Polygon([(170, -10), (170, 10), (180, 10), (180, -10), (170, -10)]),
                Polygon(
                    [(-180, -10), (-180, 10), (-170, 10), (-170, -10), (-180, -10)]
                ),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_antimeridian_short_ccw(self):
        """
        Test that a polygon that crosses the antimeridian in a
        counter-clockwise direction is split into two polygons.
        """
        polygon = Polygon([(-170, 10), (170, 10), (170, -10), (-170, -10), (-170, 10)])
        result = MultiPolygon(
            [
                Polygon([(-180, 10), (-170, 10), (-170, -10), (-180, -10), (-180, 10)]),
                Polygon([(180, -10), (170, -10), (170, 10), (180, 10), (180, -10)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_antimeridian_long(self):
        """
        Test that a polygon that crosses the antimeridian multiple times is
        split into multiple polygons.
        """
        polygon = Polygon(
            [
                (170, 10),
                (-170, 10),
                (-70, 10),
                (30, 10),
                (30, -10),
                (-70, -10),
                (-170, -10),
                (170, -10),
                (170, 10),
            ]
        )
        result = MultiPolygon(
            [
                Polygon([(170, 10), (180, 10), (180, -10), (170, -10), (170, 10)]),
                Polygon(
                    [
                        (-180, 10),
                        (-170, 10),
                        (-70, 10),
                        (30, 10),
                        (30, -10),
                        (-70, -10),
                        (-170, -10),
                        (-180, -10),
                        (-180, 10),
                    ]
                ),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_antimeridian_with_hole(self):
        """
        Test that an interior ring (hole) survives the antimeridian split,
        remaining in the piece that contains it.
        """
        polygon = Polygon(
            [(170, 10), (-170, 10), (-170, -10), (170, -10), (170, 10)],
            [[(175, 2), (175, 4), (177, 4), (177, 2), (175, 2)]],
        )
        result = split_polygon(polygon)
        self.assertIsInstance(result, MultiPolygon)
        self.assertTrue(result.is_valid)
        wrapped_part = next(g for g in result.geoms if len(g.interiors) > 0)
        self.assertTrue(
            Polygon(wrapped_part.interiors[0]).equals(
                Polygon([(175, 2), (177, 2), (177, 4), (175, 4), (175, 2)])
            )
        )

    def test_split_polygon_antimeridian_multipolygon(self):
        """
        Test that a multipolygon that crosses the antimeridian is split into multiple polygons.
        """
        polygon = MultiPolygon(
            [
                Polygon([(170, 10), (-170, 10), (-170, -10), (170, -10), (170, 10)]),
                Polygon([(170, 50), (-170, 50), (-170, 30), (170, 30), (170, 50)]),
            ]
        )
        result = MultiPolygon(
            [
                Polygon([(170, -10), (170, 10), (180, 10), (180, -10), (170, -10)]),
                Polygon(
                    [(-180, -10), (-180, 10), (-170, 10), (-170, -10), (-180, -10)]
                ),
                Polygon([(170, 30), (170, 50), (180, 50), (180, 30), (170, 30)]),
                Polygon([(-180, 30), (-180, 50), (-170, 50), (-170, 30), (-180, 30)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_antimeridian_right_multipolygon(self):
        """
        Test that a polygon that crosses the antimeridian is split into two polygons.
        """
        polygon = Polygon(
            [
                (170, 10),
                (-170, 10),
                (-170, 5),
                (170, 5),
                (170, -5),
                (-170, -5),
                (-170, -10),
                (170, -10),
                (170, 10),
            ]
        )
        result = MultiPolygon(
            [
                Polygon([(170, -10), (170, -5), (180, -5), (180, -10), (170, -10)]),
                Polygon([(170, 5), (170, 10), (180, 10), (180, 5), (170, 5)]),
                Polygon(
                    [(-180, -10), (-180, -5), (-170, -5), (-170, -10), (-180, -10)]
                ),
                Polygon([(-180, 5), (-180, 10), (-170, 10), (-170, 5), (-180, 5)]),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_polar_cap_repairs_invalid_antimeridian_split(self):
        """
        Test that a polygon encircling a pole (all longitudes, without
        exceeding +/-90 degrees latitude) is split into a valid geometry.
        The antimeridian split's raw result touches itself along the
        prime-meridian cut, so this exercises the `make_valid` repair.
        """
        polygon = Polygon([(45, 80), (135, 80), (-135, 80), (-45, 80), (45, 80)])
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertTrue(result.contains(Point(100, 85)))
        self.assertFalse(result.contains(Point(100, 75)))

    def test_split_polygon_polar_cap_drops_z_dimension(self):
        """
        Test that a polar cap polygon with a z-dimension does not raise an
        error: the antimeridian split's pole-containing case reconstructs
        the ring using synthetic 2D corner points, so any input z must be
        discarded rather than mixed in.
        """
        polygon = Polygon(
            [
                (45, 80, 100),
                (135, 80, 100),
                (-135, 80, 100),
                (-45, 80, 100),
                (45, 80, 100),
            ]
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertFalse(result.has_z)

    def test_split_polygon_antimeridian_beyond_180(self):
        """
        Test that a polygon whose coordinates continue past 180 degrees
        longitude (without a jump between adjacent vertices) is split into
        two polygons on the standard longitude range.
        """
        polygon = Polygon([(170, -10), (190, -10), (190, 10), (170, 10), (170, -10)])
        result = MultiPolygon(
            [
                Polygon([(170, -10), (170, 10), (180, 10), (180, -10), (170, -10)]),
                Polygon(
                    [(-180, -10), (-180, 10), (-170, 10), (-170, -10), (-180, -10)]
                ),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_antimeridian_beyond_negative_180(self):
        """
        Test that a polygon whose coordinates continue past -180 degrees
        longitude is split into two polygons on the standard longitude range.
        """
        polygon = Polygon(
            [(-190, -10), (-170, -10), (-170, 10), (-190, 10), (-190, -10)]
        )
        result = MultiPolygon(
            [
                Polygon([(170, -10), (170, 10), (180, 10), (180, -10), (170, -10)]),
                Polygon(
                    [(-180, -10), (-180, 10), (-170, 10), (-170, -10), (-180, -10)]
                ),
            ]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_antimeridian_entirely_beyond_180(self):
        """
        Test that a polygon lying entirely past 180 degrees longitude is
        wrapped to the standard longitude range.
        """
        polygon = Polygon([(190, -10), (200, -10), (200, 10), (190, 10), (190, -10)])
        result = Polygon(
            [(-170, -10), (-160, -10), (-160, 10), (-170, 10), (-170, -10)]
        )
        self.assertTrue(split_polygon(polygon).equals(result))

    def test_split_polygon_all_longitudes_south_cap(self):
        """
        Test that a polygon spanning exactly -180 to 180 degrees longitude
        down to the south pole is not split: its edges between -180 and 180
        degrees are seams, not anti-meridian crossings.
        """
        polygon = Polygon(
            [(-180, -90), (180, -90), (180, -70), (-180, -70), (-180, -90)]
        )
        self.assertEqual(split_polygon(polygon), polygon)

    def test_split_polygon_polar_cap_with_seam_vertices(self):
        """
        Test that a ring encircling a pole with vertices on both sides of
        the anti-meridian (-180 and 180 degrees) is still split as a polar
        cap: the seam edge between them is crossed the shorter way.
        """
        polygon = Polygon(
            [(-180, -70), (-90, -70), (0, -70), (90, -70), (180, -70), (-180, -70)]
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertTrue(result.contains(Point(10, -80)))
        self.assertFalse(result.contains(Point(10, -60)))

    def test_get_surface_directions(self):
        """
        Test that surface directions are geocentric unit vectors, which
        coincide with geodetic directions at the equator and poles.
        """
        directions = get_surface_directions([0, 90, 0], [0, 0, 90])
        np.testing.assert_allclose(directions, np.eye(3), atol=1e-12)
        # the geocentric latitude is less than the geodetic latitude
        direction = get_surface_directions(0, 45)
        self.assertLess(np.degrees(np.arcsin(direction[2])), 45)

    def test_get_boundary_arcs_omits_seams(self):
        """
        Test that the boundary arcs of a polygon spanning all longitudes
        omit its seams along the anti-meridian and its degenerate edge along
        the pole, leaving only its 1-degree segments along -70 degrees.
        """
        start, end = get_boundary_arcs(
            Polygon([(-180, -90), (180, -90), (180, -70), (-180, -70), (-180, -90)])
        )
        self.assertEqual(start.shape, (3, 360))
        self.assertEqual(end.shape, (3, 360))

    def test_get_boundary_arcs_keeps_anti_meridian_boundary(self):
        """
        Test that an edge along the anti-meridian is kept when the polygon
        does not continue across it.
        """
        start, _ = get_boundary_arcs(
            Polygon([(170, -10), (180, -10), (180, 10), (170, 10), (170, -10)])
        )
        self.assertEqual(start.shape, (3, 60))

    def test_get_nearest_arc_points(self):
        """
        Test that the nearest point on an arc along the equator (from 0 to
        10 degrees longitude) is the projection onto it beside the arc, or
        its nearest end beyond it.
        """

        def unit(lon, lat):
            lon, lat = np.radians(lon), np.radians(lat)
            return np.array(
                [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)]
            )

        arcs = (unit([0], [0]), unit([10], [0]))
        _, nearest = get_nearest_arc_points(unit([5, 15, -4], [3, 0, 3]), arcs)
        np.testing.assert_allclose(nearest, unit([5, 10, 0], [0, 0, 0]), atol=1e-12)

    def test_get_nearest_arc_points_matches_all_pairs(self):
        """
        Test that the nearest arc points of random directions to the
        boundary arcs of an irregular region match the minimum over all
        pairs of directions and arcs, and that there are none without arcs.
        """
        rng = np.random.default_rng(0)
        theta = np.linspace(0, 2 * np.pi, 400, endpoint=False)
        radius = 15 + 4 * np.sin(7 * theta)
        start, end = get_boundary_arcs(
            Polygon(np.c_[radius * np.cos(theta), 30 + radius * np.sin(theta)])
        )
        directions = rng.normal(size=(3, 500))
        directions /= np.linalg.norm(directions, axis=0)
        distance, nearest = get_nearest_arc_points(directions, (start, end))
        # all pairs (shape (E, N)): the distance to each arc's great circle
        # within the arc, or otherwise to the arc's nearer end
        normal = np.cross(start.T, end.T).T
        normal /= np.linalg.norm(normal, axis=0)
        sine = normal.T @ directions
        within = (np.cross(normal.T, start.T) @ directions >= 0) & (
            np.cross(end.T, normal.T) @ directions >= 0
        )
        cos_start, cos_end = start.T @ directions, end.T @ directions
        candidates = np.where(
            within,
            np.arcsin(np.clip(np.abs(sine), 0, 1)),
            np.arccos(np.clip(np.maximum(cos_start, cos_end), -1, 1)),
        )
        np.testing.assert_allclose(distance, np.min(candidates, axis=0), atol=1e-12)
        # the nearest points are on the arcs at those distances
        np.testing.assert_allclose(np.linalg.norm(nearest, axis=0), 1, atol=1e-12)
        np.testing.assert_allclose(
            np.arccos(np.clip(np.sum(directions * nearest, axis=0), -1, 1)),
            distance,
            atol=1e-7,
        )
        distance, nearest = get_nearest_arc_points(
            directions, (np.empty((3, 0)), np.empty((3, 0)))
        )
        np.testing.assert_array_equal(distance, np.pi)
        np.testing.assert_array_equal(nearest, directions)

    def test_get_surface_positions_and_geodetic_coordinates(self):
        """
        Test that surface positions lie on the WGS 84 ellipsoid at the
        equatorial and polar radii, and that geodetic coordinates invert
        surface directions.
        """
        positions = get_surface_positions(np.eye(3))
        np.testing.assert_allclose(
            np.linalg.norm(positions, axis=0),
            [EARTH_EQUATORIAL_RADIUS, EARTH_EQUATORIAL_RADIUS, EARTH_POLAR_RADIUS],
        )
        longitude, latitude = get_geodetic_coordinates(
            get_surface_directions([-120, 30, 170], [-60, 15, 45])
        )
        np.testing.assert_allclose(longitude, [-120, 30, 170], atol=1e-9)
        np.testing.assert_allclose(latitude, [-60, 15, 45], atol=1e-9)

    def test_get_point_coordinates(self):
        """
        Test that the coordinates of a TAT-C point and of a shapely point
        (with or without elevation) are the same.
        """
        self.assertEqual(
            get_point_coordinates(
                TatcPoint(latitude=40.7, longitude=-74.0, elevation=10)
            ),
            (-74.0, 40.7, 10.0),
        )
        self.assertEqual(
            get_point_coordinates(Point(-74.0, 40.7, 10)), (-74.0, 40.7, 10.0)
        )
        self.assertEqual(get_point_coordinates(Point(-74.0, 40.7)), (-74.0, 40.7, 0.0))

    def test_get_point_coordinates_invalid_latitude(self):
        """
        Test that a shapely point with a latitude beyond the poles raises a
        ValueError.
        """
        with self.assertRaises(ValueError):
            get_point_coordinates(Point(0, 91))

    def test_split_polygon_polar_cap_with_hole_across_antimeridian(self):
        """
        Test that a hole across the anti-meridian in a polar cap is split
        like the cap, rather than spanning the other way around the pole.
        """
        polygon = Polygon(
            [(-180, 60), (-90, 60), (0, 60), (90, 60), (180, 60), (-180, 60)],
            [[(175, 70), (-175, 70), (-175, 75), (175, 75), (175, 70)]],
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 360 * 30 - 10 * 5)
        for point in [(178, 72), (-178, 72)]:
            self.assertFalse(result.contains(Point(*point)))
        for point in [(0, 72), (170, 72), (-170, 72), (0, 85)]:
            self.assertTrue(result.contains(Point(*point)))

    def test_split_polygon_hole_across_antimeridian(self):
        """
        Test that a hole across the anti-meridian, in a polygon across the
        anti-meridian, is split along with it.
        """
        polygon = Polygon(
            [(160, -10), (-160, -10), (-160, 10), (160, 10), (160, -10)],
            [[(175, -5), (-175, -5), (-175, 5), (175, 5), (175, -5)]],
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 40 * 20 - 10 * 10)
        for point in [(178, 0), (-178, 0)]:
            self.assertFalse(result.contains(Point(*point)))
        for point in [(165, 0), (-165, 0)]:
            self.assertTrue(result.contains(Point(*point)))

    def test_split_polygon_polar_coastline_not_monotonic_in_longitude(self):
        """
        Test that a polygon around a pole whose boundary is not monotonic in
        longitude (as a coastline with a peninsula, such as Antarctica's) keeps
        its shape, whether or not it already includes edges along the pole and
        the anti-meridian.
        """
        coast = [(-60, -80), (-60, -63), (-66, -63), (-66, -60), (60, -60)]
        with_pole_edges = Polygon(
            [(180, -80), (180, -90), (-180, -90), (-180, -80), *coast, (180, -80)]
        )
        result = split_polygon(with_pole_edges)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.symmetric_difference(with_pole_edges).area, 0)
        # the same region, as a ring of latitudes around the pole
        ring = Polygon([(-180, -80), *coast, (180, -80), (-180, -80)])
        result = split_polygon(ring)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.symmetric_difference(with_pole_edges).area, 0)
        # the strip above the doubled-back coast is included, and the bay below
        # it is not
        self.assertTrue(result.contains(Point(-63, -61.5)))
        self.assertFalse(result.contains(Point(-63, -70)))
        self.assertTrue(result.contains(Point(0, -70)))

    def test_split_polygon_hole_around_pole(self):
        """
        Test that a hole around a pole (in a ring of latitudes around it) is
        split like a polar cap.
        """
        polygon = Polygon(
            [(-180, 60), (-90, 60), (0, 60), (90, 60), (180, 60), (-180, 60)],
            [[(-180, 80), (90, 80), (0, 80), (-90, 80), (-180, 80)]],
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 360 * 20)
        self.assertFalse(result.contains(Point(0, 85)))
        self.assertTrue(result.contains(Point(0, 70)))

    def test_split_polygon_wraps_hole_past_180(self):
        """
        Test that a hole lying entirely past 180 degrees longitude is wrapped
        to the standard longitude range along with its polygon.
        """
        polygon = Polygon(
            [(170, -10), (200, -10), (200, 10), (170, 10), (170, -10)],
            [[(185, -5), (195, -5), (195, 5), (185, 5), (185, -5)]],
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 30 * 20 - 10 * 10)
        self.assertFalse(result.contains(Point(-170, 0)))
        for point in [(175, 0), (-178, 0), (-162, 0)]:
            self.assertTrue(result.contains(Point(*point)))

    def test_split_polygon_wraps_hole_beyond_pole_past_180(self):
        """
        Test that a hole beyond the south pole and past 180 degrees
        longitude is wrapped over both along with its polygon.
        """
        polygon = Polygon(
            [(170, -95), (200, -95), (200, -85), (170, -85), (170, -95)],
            [[(185, -93), (195, -93), (195, -91), (185, -91), (185, -93)]],
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 30 * 10 - 10 * 2)
        self.assertFalse(result.contains(Point(10, -88)))
        for point in [(175, -87), (-175, -87), (0, -86)]:
            self.assertTrue(result.contains(Point(*point)))

    def test_split_polygon_multipolygon_with_island_in_hole(self):
        """
        Test that an island within another part's hole, across the
        anti-meridian, is kept.
        """
        polygon = MultiPolygon(
            [
                Polygon(
                    [(160, -10), (-160, -10), (-160, 10), (160, 10), (160, -10)],
                    [[(175, -5), (-175, -5), (-175, 5), (175, 5), (175, -5)]],
                ),
                Polygon([(178, -1), (-178, -1), (-178, 1), (178, 1), (178, -1)]),
            ]
        )
        result = split_polygon(polygon)
        self.assertTrue(result.is_valid)
        self.assertAlmostEqual(result.area, 40 * 20 - 10 * 10 + 4 * 2)
        self.assertTrue(result.contains(Point(179, 0)))
        self.assertFalse(result.contains(Point(176, 0)))

    def test_split_polygon_unknown_geometry(self):
        """
        Test that an unsupported geometry type raises a ValueError.
        """
        with self.assertRaises(ValueError):
            split_polygon(Point(0, 0))

    def test_normalize_geometry_polygon(self):
        """
        Test that a polygon is normalized to a GeoDataFrame with the correct CRS and geometry.
        """
        polygon = Polygon([(-50, 10), (50, 10), (50, -10), (-50, -10), (-50, 10)])
        result = normalize_geometry(polygon)
        self.assertIsInstance(result, gpd.GeoDataFrame)
        self.assertEqual(result.crs, "EPSG:4326")
        self.assertEqual(len(result.index), 1)
        self.assertEqual(result.iloc[0].geometry, split_polygon(polygon))

    def test_normalize_geometry_polygon_invalid(self):
        """
        Test that an invalid polygon raises a ValueError when normalized.
        """
        polygon = Polygon([(-150, 0), (-50, 0), (0, 0), (50, 0), (150, 0)])
        with self.assertRaises(ValueError):
            normalize_geometry(polygon)

    def test_normalize_geometry_geoseries(self):
        """
        Test that a GeoSeries is normalized to a GeoDataFrame with the correct CRS and geometry.
        """
        polygon = Polygon([(-50, 10), (50, 10), (50, -10), (-50, -10), (-50, 10)])
        gs = gpd.GeoSeries(polygon, crs="EPSG:4326")
        result = normalize_geometry(gs)
        self.assertIsInstance(result, gpd.GeoDataFrame)
        self.assertEqual(result.crs, "EPSG:4326")
        self.assertEqual(len(result.index), 1)
        self.assertEqual(
            result.iloc[0].geometry,
            split_polygon(polygon),
        )

    def test_get_planar_bounds_no_mask_returns_global_extent(self):
        """
        Test that omitting a mask returns the full global longitude/latitude
        extent.
        """
        self.assertEqual(get_planar_bounds(None), (-180, -90, 180, 90))

    def test_get_planar_bounds_polygon_mask_returns_its_bounds(self):
        """
        Test that a Polygon mask's bounds are returned directly.
        """
        mask = Polygon([[-100, 25], [-50, 25], [-50, -25], [-100, -25], [-100, 25]])
        self.assertEqual(get_planar_bounds(mask), (-100, -25, -50, 25))

    def test_get_planar_bounds_mask_with_max_longitude_exactly_negative_180_expands_to_180(
        self,
    ):
        """
        Known-limitation regression test (not a full antimeridian fix, see
        get_planar_bounds's docstring): when a mask's raw bounding box has
        its maximum longitude exactly -180 (e.g. a mask expressed with
        unwrapped-negative longitude spanning -190 to -180), max_longitude
        is expanded to 180. This only patches max_longitude; min_longitude
        (-190 here) is left as-is, so the resulting bounds do not
        coherently describe the mask's actual extent.
        """
        mask = Polygon([[-190, -10], [-180, -10], [-180, 10], [-190, 10], [-190, -10]])
        min_longitude, _, max_longitude, _ = get_planar_bounds(mask)
        self.assertEqual(max_longitude, 180)
        self.assertEqual(min_longitude, -190)

    def test_get_planar_bounds_invalid_polygon_raises_value_error(self):
        """
        Test that a self-intersecting (invalid) Polygon mask raises a
        ValueError.
        """
        mask = Polygon([[-100, 25], [-50, 25], [-100, -25], [-50, -25], [-100, 25]])
        with self.assertRaises(ValueError):
            get_planar_bounds(mask)

    def test_normalize_geometry_geodataframe(self):
        """
        Test that a GeoDataFrame is normalized to a GeoDataFrame with the correct CRS and geometry.
        """
        polygon = Polygon([(-50, 10), (50, 10), (50, -10), (-50, -10), (-50, 10)])
        df = gpd.GeoDataFrame(geometry=[polygon], index=[0], crs="EPSG:4326")
        result = normalize_geometry(df)
        self.assertIsInstance(result, gpd.GeoDataFrame)
        self.assertEqual(result.crs, "EPSG:4326")
        self.assertEqual(len(result.index), 1)
        self.assertEqual(
            result.iloc[0].geometry,
            split_polygon(polygon),
        )

    def test_project_equal_area_gives_areas_on_the_unit_sphere(self):
        """
        Test that cells of latitude and longitude, and the globe, project to
        their areas on the unit sphere.
        """
        cell = Polygon([(10, 20), (15, 20), (15, 25), (10, 25), (10, 20)])
        globe = Polygon([(-180, -90), (180, -90), (180, 90), (-180, 90)])
        cells = project_equal_area(np.array([cell, globe]))
        self.assertAlmostEqual(
            cells[0].area,
            np.radians(5) * (np.sin(np.radians(25)) - np.sin(np.radians(20))),
        )
        self.assertAlmostEqual(cells[1].area, 4 * np.pi)
        self.assertAlmostEqual(project_equal_area(cell).area, cells[0].area)

    def test_normalize_geometry_leaves_its_input(self):
        """
        Test that a GeoDataFrame with a geometry that crosses the antimeridian
        is not changed by normalizing it, whatever its geometry's name.
        """
        polygon = Polygon([(170, 10), (-170, 10), (-170, -10), (170, -10)])
        for name in ("geometry", "shape"):
            with self.subTest(name=name):
                df = gpd.GeoDataFrame(
                    {name: [polygon], "value": [1]}, geometry=name, crs="EPSG:4326"
                )
                result = normalize_geometry(df)
                self.assertTrue(df.geometry.iloc[0].equals_exact(polygon, 0))
                self.assertTrue(result.geometry.iloc[0].equals(split_polygon(polygon)))
                self.assertEqual(result["value"].iloc[0], 1)

    def test_normalize_geometry_empty(self):
        """
        Test that an empty GeoDataFrame is normalized to an empty one.
        """
        df = gpd.GeoDataFrame({"value": []}, geometry=[], crs="EPSG:4326")
        self.assertEqual(len(normalize_geometry(df)), 0)

    def test_normalize_geometry_projected(self):
        """
        Test that geometries of a projected CRS are converted to longitudes
        and latitudes.
        """
        polygon = Polygon([(10, 40), (12, 40), (12, 42), (10, 42)])
        df = gpd.GeoDataFrame(geometry=[polygon], crs="EPSG:4326")
        result = normalize_geometry(df.to_crs("EPSG:3857"))
        self.assertEqual(result.crs, "EPSG:4326")
        np.testing.assert_allclose(result.total_bounds, (10, 40, 12, 42), atol=1e-8)

    def test_normalize_geometry_without_crs(self):
        """
        Test that geometry without a coordinate reference system is taken as
        longitudes and latitudes.
        """
        square = Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])
        normalized = normalize_geometry(gpd.GeoSeries([square]))
        self.assertEqual(normalized.crs, "EPSG:4326")
        self.assertTrue(normalized.geometry.iloc[0].equals(square))
