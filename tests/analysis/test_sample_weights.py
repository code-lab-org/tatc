"""
Unit tests for the weights of the cells of grids in samples.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import geopandas as gpd
import numpy as np
from shapely.geometry import box, Point

from tatc.analysis._sample_weights import (
    FootprintWeights,
    RegionWeights,
    SampleWeights,
)
from tatc.utils._grids import FieldGrid


class TestSampleWeights(unittest.TestCase):
    """
    Unit tests for the weights of cells over footprints, inside regions, or of
    the nearest cells of samples.
    """

    def setUp(self):
        latitude, longitude = np.arange(-9.5, 10), np.arange(-9.5, 10)
        self.grid = FieldGrid("regular", ("lat", "lon"), latitude, longitude)
        self.areas = np.full(400, 1.2e10)
        # near the middle of the grid, and beyond its edge
        self.points = gpd.GeoDataFrame(
            {
                "sample_along": [3e5, 3e5],
                "sample_cross": [3e5, 3e5],
                "sample_azimuth": [0.0, 0.0],
            },
            geometry=[Point(0.4, 0.4), Point(12, 0)],
            crs="EPSG:4326",
        )
        self.rows = np.arange(2)

    def _get_matrix(self, weights):
        """Gets the only chunk of the weights of all samples."""
        chunks = list(weights.get_matrices(self.rows))
        self.assertEqual(len(chunks), 1)
        return chunks[0]

    def test_nearest(self):
        """Tests that samples take their nearest cell, without others."""
        weights = SampleWeights(self.points, self.grid)
        self.assertFalse(weights.is_weighted().any())
        self.assertFalse(weights.is_unsized().any())
        samples, alone, cells, matrix = self._get_matrix(weights)
        np.testing.assert_array_equal(samples, self.rows)
        self.assertTrue(alone.all())
        self.assertIn(10 * 20 + 10, cells)
        np.testing.assert_array_equal(matrix.sum(axis=1), 1)
        self.assertEqual([len(x) for x in weights._get_cells(self.rows)], [0, 0, 0])
        np.testing.assert_array_equal(weights.outside, [False, True])
        np.testing.assert_array_equal(weights.get_share_inside(self.rows), [1, 0])

    def test_footprints(self):
        """Tests the cells of footprints, and those of unknown sizes."""
        self.points.loc[1, "sample_azimuth"] = np.nan
        weights = FootprintWeights(self.points, self.grid, self.areas, "uniform")
        np.testing.assert_array_equal(weights.is_weighted(), [True, False])
        np.testing.assert_array_equal(weights.is_unsized(), [False, True])
        _, alone, _, matrix = self._get_matrix(weights)
        np.testing.assert_array_equal(alone, [False, True])
        # the 3 x 3 cells whose centers are within 150 km
        self.assertEqual(np.sum(matrix.toarray()[0] > 0), 9)

    def test_regions(self):
        """Tests the cells inside regions, and the share within the grid."""
        regions = gpd.GeoDataFrame(
            geometry=[box(-2, -2, 2, 2), box(8, -2, 12, 2)], crs="EPSG:4326"
        )
        weights = RegionWeights(regions, self.grid, self.areas)
        self.assertTrue(weights.is_weighted().all())
        self.assertFalse(weights.is_unsized().any())
        _, alone, _, matrix = self._get_matrix(weights)
        self.assertFalse(alone.any())
        np.testing.assert_array_equal(np.sum(matrix.toarray() > 0, axis=1), [16, 8])
        np.testing.assert_allclose(
            weights.get_share_inside(self.rows), [1, 0.5], atol=0.01
        )


if __name__ == "__main__":
    unittest.main()
