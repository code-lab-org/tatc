"""
Unit tests for the tatc.utils.surface module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np

from tatc import constants
from tatc.utils import compute_cell_areas, compute_number_samples


class TestSurface(unittest.TestCase):
    """
    Unit tests for the tatc.utils.surface module.
    """

    def test_compute_number_samples_matches_flat_approximation_at_small_scale(self):
        """
        Test that, for sample distances much smaller than the Earth's
        radius, the spherical-cap-based sample count closely approximates
        the flat-plane (circular disk area) approximation.
        """
        for sample_distance in (1000, 50000, 200000):
            spherical = compute_number_samples(sample_distance)
            flat = constants.EARTH_SURFACE_AREA / (np.pi * (sample_distance / 2) ** 2)
            self.assertAlmostEqual(spherical / flat, 1.0, delta=1e-4)

    def test_compute_number_samples_exceeds_flat_approximation_at_large_scale(self):
        """
        Test that, at a sample distance large enough for Earth's curvature
        to matter, the spherical-cap-based sample count is greater than
        the flat-plane approximation: a spherical cap covers less area
        than a flat disk of the same angular radius, so more of them are
        needed to cover the same total surface area.
        """
        sample_distance = 5000000
        spherical = compute_number_samples(sample_distance)
        flat = int(constants.EARTH_SURFACE_AREA / (np.pi * (sample_distance / 2) ** 2))
        self.assertGreater(spherical, flat)

    def test_compute_number_samples_zero_distance_raises(self):
        """
        Test that a zero sample distance (a meaningless, infinitely dense
        request) raises a clear ValueError rather than returning a
        misleading value. (Previously this reached an unguarded division
        by zero deep in the geometry, which happened to raise
        OverflowError -- via a RuntimeWarning-then-inf-then-int(inf)
        chain -- purely by numeric coincidence, and did not extend to
        negative distances at all; see
        test_compute_number_samples_negative_distance_raises.)
        """
        with self.assertRaises(ValueError):
            compute_number_samples(0)

    def test_compute_number_samples_negative_distance_raises(self):
        """
        Regression test: a negative sample distance must also be
        rejected. Previously this was silently accepted and treated as
        if it were the corresponding positive distance, since the
        geometry's cos(theta/2) term is an even function of distance and
        so cannot distinguish the sign on its own.
        """
        with self.assertRaises(ValueError):
            compute_number_samples(-2000000)

    def test_compute_cell_areas_of_the_globe_and_a_band(self):
        """
        Test that the cells of a global grid (centered on the poles, whose
        cells are caps within them) cover the sphere, and the cells of a band
        of latitudes cover the band, exactly.
        """
        radius = constants.EARTH_MEAN_RADIUS
        areas = compute_cell_areas(
            np.arange(-90, 90.1, 0.5), np.arange(-180, 180, 0.625)
        )
        self.assertAlmostEqual(areas.sum() / (4 * np.pi * radius**2), 1.0, delta=1e-12)
        band = compute_cell_areas(
            np.arange(-66.5, 66.6, 0.5), np.arange(-180, 180, 0.5)
        )
        exact = 2 * np.pi * radius**2 * 2 * np.sin(np.radians(66.75))
        self.assertAlmostEqual(band.sum() / exact, 1.0, delta=1e-12)

    def test_compute_cell_areas_in_any_order(self):
        """
        Test that cells of coordinates in any order (such as latitudes from
        north to south) have the areas of their positions.
        """
        latitude, longitude = np.arange(0.0, 5.0), np.arange(10.0, 13.0)
        areas = compute_cell_areas(latitude, longitude)
        flipped = compute_cell_areas(latitude[::-1], longitude[::-1])
        np.testing.assert_allclose(flipped, areas[::-1, ::-1])
        self.assertTrue(np.all(np.diff(areas[:, 0]) < 0))

    def test_compute_cell_areas_across_the_antimeridian(self):
        """
        Test that the cells of a regional grid across the antimeridian (of
        longitudes from -180 to 180) have the areas of contiguous longitudes,
        as do longitudes from 0 to 360 across the prime meridian.
        """
        latitude = np.arange(0.0, 3.0)
        contiguous = compute_cell_areas(latitude, np.arange(178.0, 182.0))
        np.testing.assert_allclose(
            compute_cell_areas(latitude, [178.0, 179.0, -180.0, -179.0]), contiguous
        )
        np.testing.assert_allclose(
            compute_cell_areas(latitude, [358.0, 359.0, 0.0, 1.0]), contiguous
        )
