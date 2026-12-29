"""
Unit tests for the tatc.utils._grids module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np

from tatc import constants
from tatc.utils._grids import (
    FieldGrid,
    continuous_longitudes,
    unit_vectors,
    wrap_longitudes,
)


def _get_regular(latitude, longitude):
    """
    Gets a regular grid.
    """
    return FieldGrid(
        "regular",
        ("lat", "lon"),
        np.asarray(latitude, dtype=float),
        np.asarray(longitude, dtype=float),
    )


class TestFieldGrid(unittest.TestCase):
    """
    Unit tests for the horizontal grids of fields.
    """

    def test_wrap_longitudes(self):
        """
        Test that longitudes shift to the convention of a grid.
        """
        for coordinate, given, expected in (
            (np.arange(-180, 180), [190, -190, 10], [-170, 170, 10]),
            (np.arange(0, 360), [-10, 370, 10], [350, 10, 10]),
            (np.arange(170, 191), [-175, 175], [185, 175]),
            (np.arange(140, 181), [180, -179.8], [180, 180.2]),
        ):
            np.testing.assert_allclose(wrap_longitudes(given, coordinate), expected)

    def test_continuous_longitudes(self):
        """
        Test that the longitudes of a regional grid across the ends of its
        convention span one arc, and that others are unchanged.
        """
        crossing = np.concatenate([np.arange(170, 181), np.arange(-179, -169)])
        np.testing.assert_array_equal(
            continuous_longitudes(crossing), np.arange(170, 191)
        )
        np.testing.assert_array_equal(
            continuous_longitudes(np.concatenate([np.arange(350, 360), np.arange(11)])),
            np.arange(350, 371),
        )
        for unchanged in (
            np.arange(-180, 180),
            np.arange(0, 360),
            np.arange(-10, 11),
            np.arange(170, 191),
            np.arange(0, 340, 10),
        ):
            np.testing.assert_array_equal(continuous_longitudes(unchanged), unchanged)
        np.testing.assert_allclose(wrap_longitudes([-175, 0], crossing), [185, 0])

    def test_grid_across_antimeridian(self):
        """
        Test that a regional grid whose longitudes jump across the
        antimeridian finds the nearest cells of places, places beyond it
        outside, and cells of equal areas.
        """
        crossing = np.concatenate([np.arange(170, 181), np.arange(-179, -169)])
        grid = _get_regular(np.arange(-5, 6), crossing)
        index, outside = grid.nearest(
            [0, -175, 175, 180.2, -169.6, -169.4], np.zeros(6)
        )
        columns = len(crossing)
        np.testing.assert_array_equal(outside, [True, False, False, False, False, True])
        np.testing.assert_array_equal(index[1:5] - 5 * columns, [15, 5, 10, 20])
        areas = grid.cell_areas().reshape(11, columns)
        np.testing.assert_allclose(areas, areas[:, :1] * np.ones(columns))

    def test_nearest_of_grid_ending_at_antimeridian(self):
        """
        Test that places at and just across the antimeridian are inside a
        regional grid that ends there, up to half a cell beyond its edge.
        """
        for longitude in (np.arange(140, 181), np.arange(-180, -139)):
            sign = np.sign(longitude.mean())
            grid = _get_regular(np.arange(-10, 11), longitude)
            places = np.array([180, -180, 180.2 * sign, -179.8 * sign, 181 * sign])
            _, outside = grid.nearest(places, np.zeros(5))
            np.testing.assert_array_equal(outside, [False, False, False, False, True])

    def test_nearest_of_unknown_place(self):
        """
        Test that an unknown (NaN) place is outside each kind of grid.
        """
        lon, lat = np.meshgrid(np.arange(0, 10.0), np.arange(0, 10.0))
        for grid in (
            _get_regular(lat[:, 0], lon[0]),
            FieldGrid("curvilinear", ("y", "x"), lat, lon),
            FieldGrid("unstructured", ("cell",), lat.ravel(), lon.ravel()),
        ):
            with self.subTest(kind=grid.kind):
                index, outside = grid.nearest([np.nan, 5, 5], [5, np.nan, 4])
                np.testing.assert_array_equal(outside, [True, True, False])
                self.assertEqual(index[2], 45)

    def test_cell_areas_of_globe(self):
        """
        Test that the areas of the cells of a global grid add up to the
        Earth's, with rows at the poles or beside them, in any order, and with
        a repeated meridian.
        """
        total = 4 * np.pi * constants.EARTH_MEAN_RADIUS**2
        for latitude, longitude in (
            (np.linspace(-90, 90, 37), np.arange(0, 360, 5)),
            (np.linspace(90, -90, 37), np.arange(0, 360, 5)),
            (np.linspace(-87.5, 87.5, 36), np.arange(-180, 180, 5)),
            (np.linspace(-90, 90, 37), np.linspace(-180, 180, 73)),
        ):
            areas = _get_regular(latitude, longitude).cell_areas()
            self.assertAlmostEqual(areas.sum() / total, 1)
            self.assertGreater(areas.min(), 0)

    def test_cells_within_reach(self):
        """
        Test that the cells near a place include every one within the
        distance, once each, near the poles as elsewhere.
        """
        grid = _get_regular(np.linspace(-90, 90, 91), np.arange(0, 360, 3))
        latitude, longitude = grid.cells()
        cells = unit_vectors(longitude, latitude)
        self.assertTrue(cells.flags["C_CONTIGUOUS"])
        reach = 400e3
        for place in ((10, 0), (359.9, 45), (0, 85), (50, 89), (100, -90), (0, 90)):
            with self.subTest(place=place):
                owner, found = grid.cells_within([place[0]], [place[1]], reach)
                self.assertFalse(owner.any())
                self.assertEqual(len(np.unique(found)), len(found))
                cosine = cells @ unit_vectors(*place)[0]
                within = np.flatnonzero(
                    np.arccos(np.clip(cosine, -1, 1)) * constants.EARTH_MEAN_RADIUS
                    <= reach
                )
                self.assertEqual(set(within), set(found))

    def test_cells_within_reaches(self):
        """
        Test that the cells within different distances of places are those of
        each place alone, in order, and about as many as estimated.
        """
        rng = np.random.default_rng(0)
        lat, lon = np.arange(-88.0, 89.0, 4.0), np.arange(-178.0, 180.0, 4.0)
        longitudes, latitudes = np.meshgrid(lon, lat)
        places = rng.uniform(-180, 180, 40), rng.uniform(-90, 90, 40)
        reach = 10 ** rng.uniform(4, 6.5, 40)
        for grid in (
            _get_regular(lat, lon),
            FieldGrid("curvilinear", ("y", "x"), latitudes, longitudes),
            FieldGrid("unstructured", ("cell",), latitudes.ravel(), longitudes.ravel()),
        ):
            with self.subTest(kind=grid.kind):
                owner, index = grid.cells_within(*places, reach)
                self.assertTrue(np.all(np.diff(owner) >= 0))
                for k in range(40):
                    _, alone = grid.cells_within(places[0][k], places[1][k], reach[k])
                    self.assertEqual(set(index[owner == k]), set(alone))
                estimate = grid.estimate_cells(places[1], reach)
                if grid.kind == "regular":
                    self.assertTrue(
                        np.all(np.bincount(owner, minlength=40) <= estimate)
                    )

    def test_one_cell(self):
        """
        Test that a grid of one value of a coordinate is one cell, nearest to
        every place along it.
        """
        grid = _get_regular([45.0], [10.0, 11.0])
        index, outside = grid.nearest([10.2, 11.3, 10.2], [45.4, 44.7, 60.0])
        np.testing.assert_array_equal(index, [0, 1, 0])
        self.assertFalse(outside.any())

    def test_no_places(self):
        """
        Test that no places have no nearest cells or cells within reach.
        """
        grid = _get_regular(np.arange(-90, 91.0), np.arange(-180, 180.0))
        index, outside = grid.nearest([], [])
        self.assertEqual((len(index), len(outside)), (0, 0))
        self.assertEqual(len(grid.cells_within([], [], 1.0)[1]), 0)
