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
        Test that the cells generated by the equally spaced generator
        are empty when the mask is smaller than the cell size.
        """
        distance = 2000000
        mask = Polygon([[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]])
        points = generate_cells_uniform_spacing(distance, mask=mask)
        self.assertEqual(len(points), 0)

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
