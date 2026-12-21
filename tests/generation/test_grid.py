"""
Unit tests for the tatc.generation._grid module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import geopandas as gpd
import numpy as np
from shapely.geometry import MultiPolygon, Point, Polygon, box

from tatc.generation._grid import (
    find_columns,
    get_uniform_edges,
    resolve_mask,
    shift_longitudes,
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

    def test_shift_longitudes(self):
        """
        Test that only longitudes outside bounds are shifted, and only if
        that puts them inside.
        """
        longitudes = np.array([-180.0, -175, -5, 0, 175, 180])
        for bounds, expected in (
            ((170, 0, 190, 1), [180, 185, -5, 0, 175, 180]),
            ((-190, 0, -170, 1), [-180, -175, -5, 0, -185, -180]),
            ((-10, 0, 190, 1), [180, 185, -5, 0, 175, 180]),
            ((-180, 0, 180, 1), [-180, -175, -5, 0, 175, 180]),
        ):
            np.testing.assert_array_equal(
                shift_longitudes(longitudes, bounds), expected
            )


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


if __name__ == "__main__":
    unittest.main()
