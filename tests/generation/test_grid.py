"""
Unit tests for the tatc.generation._grid module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import geopandas as gpd
import numpy as np
from shapely.geometry import MultiPolygon, Point, Polygon, box

from tatc.generation import (
    generate_cells_uniform_spacing,
    generate_points_fibonacci_lattice,
    generate_points_random,
    generate_points_uniform_spacing,
)
from tatc.generation._grid import (
    find_columns,
    find_longitudes,
    get_uniform_edges,
    resolve_mask,
)


class TestResolveMask(unittest.TestCase):
    """
    Unit tests for the tatc.generation._grid.resolve_mask function.
    """

    def test_data_frames_are_combined(self):
        """
        Test that the polygons of a series or data frame are combined in
        longitudes and latitudes, whatever its coordinate reference system.
        """
        series = gpd.GeoSeries([box(0, 0, 10, 10), box(5, 0, 20, 10)], crs="EPSG:4326")
        for mask in (
            series,
            gpd.GeoDataFrame(geometry=series),
            gpd.GeoSeries(list(series)),
        ):
            self.assertTrue(resolve_mask(mask).equals(box(0, 0, 20, 10)))
        projected = resolve_mask(series.to_crs("EPSG:3857"))
        np.testing.assert_allclose(projected.bounds, (0, 0, 20, 10), atol=1e-6)
        self.assertTrue(resolve_mask(series[:0]).is_empty)

    def test_elevations_are_dropped(self):
        """
        Test that a mask loses its elevations.
        """
        mask = resolve_mask(Polygon([(0, 0, 5), (1, 0, 5), (1, 1, 5)]))
        self.assertFalse(mask.has_z)
        self.assertIsNone(resolve_mask(None))

    def test_bad_masks_raise(self):
        """
        Test that a mask that is not of polygons raises a TypeError, and an
        invalid one a ValueError.
        """
        for mask in (Point(0, 0), (0, 0, 1, 1), gpd.GeoSeries([Point(0, 0)])):
            with self.assertRaises(TypeError):
                resolve_mask(mask)
        bowtie = Polygon([(0, 0), (1, 1), (0, 1), (1, 0)])
        for mask in (bowtie, gpd.GeoSeries([box(2, 2, 3, 3), bowtie])):
            with self.assertRaises(ValueError):
                resolve_mask(mask)


class TestUniformEdges(unittest.TestCase):
    """
    Unit tests for the tatc.generation._grid.get_uniform_edges function.
    """

    def test_edges_span_the_earth(self):
        """
        Test that the edges are regular from the south-west and end at 180
        degrees longitude and 90 degrees latitude, within half a spacing of
        regular.
        """
        for theta in (10, 7, 26.98, 40.47, 180):
            for edges, span in zip(get_uniform_edges(theta, theta), (180, 90)):
                self.assertEqual((edges[0], edges[-1]), (-span, span))
                np.testing.assert_allclose(np.diff(edges[:-1]), theta)
                self.assertLessEqual(abs(edges[-1] - edges[-2] - theta), theta / 2)

    def test_bad_spacings_raise(self):
        """
        Test that spacings that are not positive or exceed the Earth raise.
        """
        for spacing in ((0, 1), (1, -1), (np.nan, 1), (1, np.inf), (1, 181), (361, 1)):
            with self.subTest(spacing=spacing), self.assertRaises(ValueError):
                get_uniform_edges(*spacing)


class TestColumns(unittest.TestCase):
    """
    Unit tests for the longitudes of grids and points in masks.
    """

    def test_columns_are_found_at_each_turn(self):
        """
        Test that columns are found at each turn at which they overlap
        bounds, but not where they only touch them.
        """
        edges = np.linspace(-180, 180, 37)
        for bounds, west in (
            ((-20, 0, 10, 10), [-20, -10, 0]),
            ((-15, 0, 5, 10), [-20, -10, 0]),
            ((170, 0, 190, 10), [170, 180]),
            ((-190, 0, -170, 10), [-190, -180]),
        ):
            column, turn = find_columns(edges[:-1], edges[1:], bounds)
            self.assertEqual(sorted(edges[column] + turn), west)
        # a column across the antimeridian is at both ends of the Earth
        column, turn = find_columns(
            np.array([175.0]), np.array([185.0]), (-180, -90, 180, 90)
        )
        self.assertEqual((list(column), list(turn)), ([0, 0], [-360, 0]))

    def test_longitudes_are_found_at_each_turn(self):
        """
        Test that longitudes are found at each whole turn of the Earth at
        which they are in bounds.
        """
        longitudes = np.array([-175.0, -5, 0, 175])
        for bounds, index, expected in (
            ((170, 0, 190, 1), [0, 3], [185, 175]),
            ((-190, 0, -170, 1), [0, 3], [-175, -185]),
            ((-10, 0, 190, 1), [0, 1, 2, 3], [185, -5, 0, 175]),
            ((-180, 0, 190, 1), [0, 0, 1, 2, 3], [-175, 185, -5, 0, 175]),
            ((10, 0, 20, 1), [], []),
        ):
            found, values = find_longitudes(longitudes, bounds)
            np.testing.assert_array_equal(found, index)
            np.testing.assert_array_equal(values, expected)


class TestMaskConventions(unittest.TestCase):
    """
    Unit tests of the masks that every generator takes.
    """

    def test_multipolygon_is_kept(self):
        """
        Test that a mask of several polygons remains so.
        """
        mask = MultiPolygon([box(0, 0, 1, 1), box(5, 5, 6, 6)])
        self.assertTrue(resolve_mask(mask).equals(mask))

    def test_type_error_names_the_geometry(self):
        """
        Test that the error of a data frame of other geometries names them.
        """
        with self.assertRaisesRegex(TypeError, "Point in a GeoSeries"):
            resolve_mask(gpd.GeoSeries([box(0, 0, 1, 1), Point(0, 0)]))

    def test_masks_beyond_the_poles(self):
        """
        Test that the parts of masks beyond the poles are left out.
        """
        mask = box(0, 80, 20, 100)
        self.assertEqual(resolve_mask(mask).bounds, (0, 80, 20, 90))
        self.assertEqual(resolve_mask(mask, clip_poles=False).bounds, mask.bounds)
        for cells in (
            generate_cells_uniform_spacing(1000e3, mask=mask),
            generate_cells_uniform_spacing(1000e3, mask=mask, strips="lon"),
        ):
            self.assertEqual(cells.total_bounds[3], 90)
        latitudes = generate_points_random(1000, mask=mask, seed=1).geometry.y
        # uniform by area: a quarter of the cap is within 5 degrees of the pole
        self.assertAlmostEqual((latitudes > 85).mean(), 0.25, delta=0.05)

    def test_projected_masks(self):
        """
        Test that projected masks across the antimeridian or around a pole, or
        wider than half of the Earth, have the points inside them as projected.
        """
        for crs, x, y in (
            ("+proj=laea +lon_0=180 +lat_0=0", 1e6, 1e6),
            ("+proj=laea +lon_0=100 +lat_0=0", 1e6, 1e6),
            ("EPSG:3413", 3.03e6, 3.03e6),
            ("EPSG:6933", 9.6e6, 1.01e6),
            ("EPSG:6933", 17367530.45, 7314540.83),
        ):
            mask = gpd.GeoSeries([box(-x, -y, x, y)], crs=crs)
            for generate in (
                generate_points_uniform_spacing,
                generate_points_fibonacci_lattice,
            ):
                with self.subTest(crs=crs, x=x, generate=generate.__name__):
                    projected = generate(400e3).to_crs(crs).geometry
                    inside = (projected.x.abs() <= x) & (projected.y.abs() <= y)
                    self.assertEqual(len(generate(400e3, mask=mask)), inside.sum())


if __name__ == "__main__":
    unittest.main()


class TestSwappedMasks(unittest.TestCase):
    """
    Tests masks drawn with their latitudes and longitudes swapped.
    """

    def test_beyond_pole(self):
        """Masks wholly beyond a pole are rejected, not those across one."""
        for mask in (
            box(31, -115, 37, -109),
            box(-37, 109, -31, 115),
            MultiPolygon([box(0, 0, 10, 10), box(31, -115, 37, -109)]),
        ):
            for generate in (
                generate_points_fibonacci_lattice,
                generate_points_uniform_spacing,
                generate_cells_uniform_spacing,
            ):
                with self.assertRaisesRegex(ValueError, "longitude, latitude"):
                    generate(500e3, mask=mask)
        self.assertGreater(
            len(generate_cells_uniform_spacing(500e3, mask=box(0, 80, 40, 95))), 0
        )
