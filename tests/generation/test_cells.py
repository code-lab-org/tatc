"""
Unit tests for the cell generation functions.

@author: Paul T. Grogan <paul.grogan@asu.edu>"""

import unittest

import numpy as np
import shapely
from shapely.geometry import MultiPolygon, Polygon, box

from tatc.constants import EARTH_MEAN_RADIUS
from tatc.generation import (
    generate_cells_equal_area,
    generate_cells_uniform_angular_spacing,
    generate_cells_uniform_spacing,
    index_cells_equal_area,
)
from tatc.utils import hash_geometry


def _spherical_areas(cells):
    """
    Gets the areas (square meters) of cells bounded by longitude and
    latitude on a sphere of Earth's mean radius.
    """
    bounds = cells.geometry.bounds
    return (
        np.radians(bounds.maxx - bounds.minx)
        * (np.sin(np.radians(bounds.maxy)) - np.sin(np.radians(bounds.miny)))
        * EARTH_MEAN_RADIUS**2
    ).to_numpy()


class TestEqualAreaCells(unittest.TestCase):
    """
    Unit tests for the equal-area cell generator.
    """

    def test_cells_cover_the_sphere_with_about_equal_areas(self):
        """
        Test that the cells tile the sphere, each with an area near the
        square of the distance, and equal areas within each band.
        """
        distance = 500e3
        cells = generate_cells_equal_area(distance)
        areas = _spherical_areas(cells)
        self.assertAlmostEqual(areas.sum() / (4 * np.pi * EARTH_MEAN_RADIUS**2), 1)
        np.testing.assert_allclose(areas / distance**2, 1, atol=0.05)
        bands = cells.geometry.bounds.miny.round(9)
        for south in bands.unique():
            in_band = areas[(bands == south).to_numpy()]
            np.testing.assert_allclose(in_band, in_band[0])
        self.assertEqual(
            list(cells.cell_id), [hash_geometry(g) for g in cells.geometry]
        )
        self.assertTrue(cells.cell_id.is_unique)

    def test_index(self):
        """
        Test that the index of a point is the position of the cell that
        contains it, of both kinds of grid, with points at the poles in the
        first and last cells and the antimeridian in the first cell of its
        band, and that bad arguments raise.
        """
        rng = np.random.default_rng(0)
        latitude = np.degrees(np.arcsin(rng.uniform(-1, 1, 500)))
        longitude = rng.uniform(-180, 540, 500)
        for standard_parallel in (None, 30):
            cells = generate_cells_equal_area(
                500e3, standard_parallel=standard_parallel
            )
            index = index_cells_equal_area(
                latitude, longitude, 500e3, standard_parallel
            )
            self.assertTrue(
                shapely.contains_xy(
                    cells.geometry.values[index],
                    (longitude + 180) % 360 - 180,
                    latitude,
                ).all()
            )
        cells = generate_cells_equal_area(500e3)
        np.testing.assert_array_equal(
            index_cells_equal_area([-90, 90, 0], [-180, 179.9, 180], 500e3),
            [0, len(cells) - 1, index_cells_equal_area(0, -180, 500e3)],
        )
        with self.assertRaises(ValueError):
            index_cells_equal_area(0, 0, 0)
        with self.assertRaises(ValueError):
            index_cells_equal_area(0, 0, 500e3, standard_parallel=86)
        for latitude, longitude in ((np.nan, 0), (91, 0), (0, np.nan), (0, np.inf)):
            with self.assertRaisesRegex(ValueError, "Latitudes"):
                index_cells_equal_area(latitude, longitude, 500e3)

    def test_index_of_edges(self):
        """
        Test that points on the southern and western edges of cells, exactly
        as the cells have them, are in those cells.
        """
        for standard_parallel in (None, 30):
            for distance in (500e3, 250e3):
                bounds = generate_cells_equal_area(
                    distance, standard_parallel=standard_parallel
                ).geometry.bounds
                np.testing.assert_array_equal(
                    index_cells_equal_area(
                        bounds.miny, bounds.minx, distance, standard_parallel
                    ),
                    np.arange(len(bounds)),
                )

    def test_wide_mask(self):
        """
        Test that a mask wider than 180 degrees is the area it encloses, not
        the shorter way around the Earth, whether or not it crosses the
        antimeridian.
        """
        for mask, bounds in (
            (box(-100, -10, 100, 10), [-100, -10, 100, 10]),
            (box(-170, -10, 170, 10), [-170, -10, 170, 10]),
            (box(-20, -10, 200, 10), [-180, -10, 180, 10]),
        ):
            cells = generate_cells_equal_area(500e3, mask=mask)
            np.testing.assert_allclose(cells.total_bounds, bounds)
            self.assertAlmostEqual(
                shapely.area(cells.geometry.array).sum(), mask.area, places=6
            )

    def test_mask_elevation(self):
        """
        Test that clipped cells have their elevation, not that of the mask.
        """
        mask = Polygon([(0, 0, 0), (23, 7, 0), (5, 31, 0)])
        cells = generate_cells_equal_area(1000e3, elevation=100, mask=mask)
        z = shapely.get_coordinates(cells.geometry.values, include_z=True)[:, 2]
        np.testing.assert_allclose(z, 100)

    def test_mask_clips_cells(self):
        """
        Test that a mask leaves out the cells outside it and clips those
        across its edges, keeping its area.
        """
        mask = box(-180, -85, 180, 85)
        cells = generate_cells_equal_area(500e3, mask=mask)
        bounds = cells.geometry.bounds
        self.assertAlmostEqual(bounds.miny.min(), -85)
        self.assertAlmostEqual(bounds.maxy.max(), 85)
        self.assertAlmostEqual(
            _spherical_areas(cells).sum()
            / (4 * np.pi * EARTH_MEAN_RADIUS**2 * np.sin(np.radians(85))),
            1,
        )
        self.assertTrue(cells.geometry.has_z.all())

    def test_cylindrical_cells_have_equal_areas(self):
        """
        Test that the cells of a cylindrical equal-area grid tile the sphere
        in rows of the same number of cells, about the distance wide at the
        standard parallel, all of the same area, with the equator an edge.
        """
        distance = 500e3
        cells = generate_cells_equal_area(distance, standard_parallel=30)
        areas = _spherical_areas(cells)
        self.assertAlmostEqual(areas.sum() / (4 * np.pi * EARTH_MEAN_RADIUS**2), 1)
        np.testing.assert_allclose(areas, areas[0])
        np.testing.assert_allclose(areas / distance**2, 1, atol=0.05)
        bounds = cells.geometry.bounds.round(9)
        rows = bounds.groupby("miny").size()
        self.assertEqual(len(rows) % 2, 0)
        self.assertEqual(rows.nunique(), 1)
        self.assertIn(0, rows.index)
        width = 2 * np.pi * EARTH_MEAN_RADIUS * np.cos(np.radians(30)) / rows.iloc[0]
        self.assertAlmostEqual(width / distance, 1, delta=0.05)
        # the rows are higher toward the poles
        heights = (bounds.maxy - bounds.miny).groupby(bounds.miny).first()
        self.assertTrue((np.diff(heights[heights.index >= 0]) > 0).all())

    def test_cylindrical_cells_clipped_to_mask(self):
        """
        Test that a mask clips the cells of a cylindrical grid, keeping its
        area and the cells' elevation.
        """
        cells = generate_cells_equal_area(
            500e3, elevation=10, mask=box(-180, -85, 180, 85), standard_parallel=30
        )
        bounds = cells.geometry.bounds
        self.assertAlmostEqual(bounds.miny.min(), -85)
        self.assertAlmostEqual(bounds.maxy.max(), 85)
        self.assertAlmostEqual(
            _spherical_areas(cells).sum()
            / (4 * np.pi * EARTH_MEAN_RADIUS**2 * np.sin(np.radians(85))),
            1,
        )
        self.assertTrue(cells.cell_id.is_unique)
        self.assertTrue(
            all(z == 10 for g in cells.geometry for *_, z in g.exterior.coords)
        )

    def test_mask_across_antimeridian(self):
        """
        Test that a mask across the antimeridian, with longitudes beyond 180
        degrees or split at it, gives the cells on both sides of it, with
        those of the global grid that it contains.
        """
        cells = generate_cells_equal_area(500e3)
        for mask in (
            box(170, -10, 190, 10),
            box(-190, -10, -170, 10),
            MultiPolygon([box(170, -10, 180, 10), box(-180, -10, -170, 10)]),
        ):
            clipped = generate_cells_equal_area(500e3, mask=mask)
            np.testing.assert_allclose(clipped.total_bounds, [-180, -10, 180, 10])
            west = clipped.geometry.bounds.maxx <= -170
            east = clipped.geometry.bounds.minx >= 170
            self.assertTrue((west | east).all())
            self.assertEqual(west.sum(), east.sum())
            self.assertAlmostEqual(
                _spherical_areas(clipped).sum()
                / _spherical_areas(
                    generate_cells_equal_area(500e3, mask=box(-10, -10, 10, 10))
                ).sum(),
                1,
            )
            # the global grid's cells within the mask, on either side
            contained = cells[
                shapely.contains(box(-180, -10, -170, 10), cells.geometry.values)
                | shapely.contains(box(170, -10, 180, 10), cells.geometry.values)
            ]
            self.assertGreater(len(contained), 0)
            self.assertTrue(contained.cell_id.isin(clipped.cell_id).all())

    def test_mask_edges_clip_cells_to_polygons(self):
        """
        Test that a cell clipped by a mask that both overlaps it and touches
        it along an edge keeps only its polygons, without the lines where it
        touches.
        """
        # a mask whose parts meet a cell of the equator (22.5 to 27 degrees of
        # longitude at 500 km) along its eastern edge and an inner line
        west, east = 22.5, 27
        mask = shapely.union_all(
            [
                box(west, 0, (west + east) / 2, 6),
                box(west, 4.5, east + 5, 6),
                box(east, 0, east + 5, 6),
            ]
        )
        cells = generate_cells_equal_area(500e3, mask=mask)
        self.assertTrue(
            cells.geometry.geom_type.isin(["Polygon", "MultiPolygon"]).all()
        )
        # planar areas in degrees, as of the mask
        self.assertAlmostEqual(shapely.area(cells.geometry.array).sum(), mask.area)
        self.assertTrue(cells.geometry.has_z.all())

    def test_invalid_arguments_raise(self):
        """
        Test that a distance that is not positive, or a standard parallel
        beyond 85 degrees north or south, raises a ValueError.
        """
        with self.assertRaises(ValueError):
            generate_cells_equal_area(0)
        self.assertEqual(
            len(generate_cells_equal_area(500e3, standard_parallel=85))
            % len(generate_cells_equal_area(500e3, standard_parallel=-85)),
            0,
        )
        for standard_parallel in (85.1, -85.1, 89.99999, 90, -90, 120):
            with self.assertRaises(ValueError):
                generate_cells_equal_area(500e3, standard_parallel=standard_parallel)


class TestCellGenerators(unittest.TestCase):
    """
    Unit tests for the cell generation functions.
    """

    def test_generated_cell_ids_are_geometry_hashes(self):
        """
        Test that every cell_id returned by the cell generators is the hash
        of the cell's (clipped) geometry, and unique.
        """
        mask = Polygon([(-10, -10), (10, -10), (10, 10), (-10, 10)])
        for cells in [
            generate_cells_uniform_angular_spacing(10, 10),
            generate_cells_uniform_spacing(500000, mask=mask),
        ]:
            self.assertEqual(
                list(cells.cell_id), [hash_geometry(g) for g in cells.geometry]
            )
            self.assertTrue(cells.cell_id.is_unique)

    def test_generate_equally_spaced_cells_no_mask_count(self):
        """
        Test that the number of cells generated by the equally spaced generator is correct.
        """
        points = generate_cells_uniform_angular_spacing(10, 10)
        num_samples = (360 / 10) * (180 / 10)
        self.assertEqual(len(points), num_samples)

    def test_generate_cells_uniform_spacing_mask_contains(self):
        """
        Test that the cells generated by the equally spaced generator
        are contained within the mask.
        """
        distance = 2000000
        mask = Polygon([[-100, 25], [-50, 25], [-50, -25], [-100, -25], [-100, 25]])
        points = generate_cells_uniform_spacing(distance, mask=mask)
        points.apply(lambda r: self.assertTrue(mask.contains(r.geometry)), axis=1)

    def test_generate_cells_uniform_spacing_mask_small(self):
        """
        Test that a mask smaller than a cell, wherever it is in it, gives
        the part of the cell in the mask.
        """
        for x in range(0, 18, 3):
            mask = box(x, x, x + 0.5, x + 0.5)
            cells = generate_cells_uniform_spacing(2000000, mask=mask)
            self.assertTrue(
                shapely.union_all(cells.geometry.values).symmetric_difference(mask).area
                < 1e-9
            )

    def test_tiny_masks(self):
        """
        Test that masks of a few meters give the parts of large cells in them.
        """
        mask = box(10, 10, 10.00001, 10.00001)
        for cells in (
            generate_cells_uniform_spacing(500e3, mask=mask),
            generate_cells_equal_area(500e3, mask=mask),
        ):
            self.assertEqual(len(cells), 1)
            self.assertAlmostEqual(cells.geometry.iloc[0].area / mask.area, 1, 6)

    def test_uniform_cells_cover_the_earth(self):
        """
        Test that cells cover the Earth, without going beyond it, whether or
        not the spacing divides it evenly.
        """
        for distance in (2000e3, 3000e3, 4500e3, 5000e3):
            for strips in (None, "lat", "lon"):
                cells = generate_cells_uniform_spacing(distance, strips=strips)
                np.testing.assert_array_equal(cells.total_bounds, [-180, -90, 180, 90])
                self.assertAlmostEqual(
                    shapely.area(cells.geometry.array).sum(), 360 * 180, places=6
                )

    def test_uniform_cells_cover_the_mask(self):
        """
        Test that cells clipped to a convex mask cover it, not only where
        their centers are within its bounds.
        """
        for mask in (
            box(-100, -25, -50, 25),
            Polygon([(0, 0), (23, 7), (5, 31)]),
            box(170, -10, 190, 10),
            box(-190, -10, -170, 10),
        ):
            for strips in (None, "lat", "lon"):
                cells = generate_cells_uniform_spacing(
                    1000e3, elevation=10, mask=shapely.force_3d(mask), strips=strips
                )
                union = shapely.union_all(cells.geometry.values)
                self.assertLess(union.symmetric_difference(mask).area, 1e-6)
                self.assertTrue(cells.cell_id.is_unique)
                # with the cells' elevation rather than the mask's
                z = shapely.get_coordinates(cells.geometry.values, include_z=True)[:, 2]
                np.testing.assert_allclose(z, 10)

    def test_uniform_cells_are_the_global_ones(self):
        """
        Test that masks across the antimeridian are of the cells of the
        global grid.
        """
        cells = generate_cells_uniform_spacing(1000e3)
        bounds = cells.geometry.bounds
        rows = (bounds.miny > -10) & (bounds.maxy < 10)
        for mask, turn in ((box(90, -10, 270, 10), 360), (box(-270, -10, -90, 10), 0)):
            clipped = generate_cells_uniform_spacing(1000e3, mask=mask)
            west = clipped.geometry.bounds.minx
            expected = bounds.minx[rows & (bounds.maxx < -90)] + turn
            for longitude in expected.unique():
                self.assertLess(np.abs(west - longitude).min(), 1e-9)

    def test_cells_that_touch_the_mask_are_left_out(self):
        """
        Test that cells that only share an edge or corner with the mask are
        left out, rather than being lines or points.
        """
        mask = shapely.union_all([box(0, 0, 30, 10), box(0, 0, 10, 30)])
        cells = generate_cells_uniform_angular_spacing(10, 10, mask=mask)
        self.assertEqual(len(cells), 5)
        self.assertTrue((cells.geometry.geom_type == "Polygon").all())

    def test_uniform_cells_invalid_arguments(self):
        """
        Test that distances that are not positive, or unknown strips, raise.
        """
        for distance in (0, -1e6, np.nan, np.inf):
            with self.subTest(distance=distance), self.assertRaises(ValueError):
                generate_cells_uniform_spacing(distance)
        with self.assertRaisesRegex(ValueError, "Strips"):
            generate_cells_uniform_spacing(1e6, strips="latitude")

    def test_empty_mask(self):
        """
        Test that an empty mask gives no cells.
        """
        for generate in (generate_cells_uniform_spacing, generate_cells_equal_area):
            cells = generate(1000e3, mask=Polygon())
            self.assertEqual(list(cells.columns), ["cell_id", "geometry"])
            self.assertEqual(len(cells), 0)

    def test_generate_cells_uniform_spacing_mask_invalid(self):
        """
        Test that the cells generated by the equally spaced generator
        raise a ValueError when the mask is invalid.
        """
        distance = 2000000
        mask = Polygon([[-100, 25], [-50, 25], [-100, -25], [-50, -25], [-100, 25]])
        with self.assertRaises(ValueError):
            generate_cells_uniform_spacing(distance, mask=mask)

    def test_generate_equally_spaced_cells_no_mask_lat(self):
        """
        Test that the number of cells generated by the equally spaced
        generator is correct when using latitude strips.
        """
        points = generate_cells_uniform_angular_spacing(10, 10, strips="lat")
        num_samples = 180 / 10
        self.assertEqual(len(points), num_samples)

    def test_generate_equally_spaced_cells_no_mask_lon(self):
        """
        Test that the number of cells generated by the equally spaced
        generator is correct when using longitude strips.
        """
        points = generate_cells_uniform_angular_spacing(10, 10, strips="lon")
        num_samples = 360 / 10
        self.assertEqual(len(points), num_samples)
