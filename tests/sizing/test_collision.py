"""
Unit tests for the risk of collision with orbital debris of the tatc.sizing
module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timezone

import numpy as np
from pydantic import ValidationError

from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import CircularOrbit, KeplerianOrbit
from tatc.sizing import (
    FRAGMENT_LENGTH,
    DebrisFlux,
    SpacecraftSizing,
    compute_collision_probability,
    compute_fragment_count,
)

EPOCH = datetime(2027, 1, 1, tzinfo=timezone.utc)

FLUX = DebrisFlux(
    altitudes=[250e3, 300e3, 350e3, 400e3],
    inclinations=[0, 90, 180],
    flux=[[1e-6, 2e-6, 3e-6], [4e-6, 5e-6, 6e-6]],
    size=0.01,
    source="test",
)


class TestDebrisFlux(unittest.TestCase):
    """
    Tests the flux of debris in cells of altitude and inclination.
    """

    def test_cells_include_upper_edges(self):
        """
        Tests that each cell includes its upper edges, and the first its
        lower ones.
        """
        self.assertEqual(FLUX.get_flux(300e3, 45), 1e-6)  # 250-300 km
        self.assertEqual(FLUX.get_flux(300.001e3, 45), 2e-6)
        self.assertEqual(FLUX.get_flux(250e3, 0), 1e-6)
        self.assertEqual(FLUX.get_flux(400e3, 180), 6e-6)
        self.assertEqual(FLUX.get_flux(350e3, 90), 2e-6)  # 0-90 degrees
        self.assertEqual(FLUX.get_flux(350e3, 90.5), 5e-6)

    def test_arrays(self):
        """
        Tests that the flux broadcasts arrays of altitudes and inclinations.
        """
        flux = FLUX.get_flux([260e3, 360e3], [[10], [100]])
        np.testing.assert_array_equal(flux, [[1e-6, 3e-6], [4e-6, 6e-6]])

    def test_outside_table(self):
        """
        Tests that altitudes and inclinations outside the table raise.
        """
        with self.assertRaisesRegex(ValueError, "altitude"):
            FLUX.get_flux(200e3, 45)
        with self.assertRaisesRegex(ValueError, "altitude"):
            FLUX.get_flux(401e3, 45)
        with self.assertRaisesRegex(ValueError, "inclination"):
            FLUX.get_flux(300e3, -1)
        with self.assertRaisesRegex(ValueError, "altitude"):
            FLUX.get_flux(math.nan, 45)

    def test_invalid_tables(self):
        """
        Tests that edges must ascend and the flux match them.
        """
        with self.assertRaisesRegex(ValidationError, "ascend"):
            DebrisFlux(altitudes=[300e3, 250e3], inclinations=[0, 180], flux=[[1]])
        with self.assertRaisesRegex(ValidationError, "ascend"):
            DebrisFlux(
                altitudes=[250e3, float("nan"), 300e3],
                inclinations=[0, 180],
                flux=[[1, 1]],
            )
        with self.assertRaisesRegex(ValidationError, "rows"):
            DebrisFlux(altitudes=[250e3, 300e3], inclinations=[0, 180], flux=[[1, 2]])
        with self.assertRaisesRegex(ValidationError, "negative"):
            DebrisFlux(altitudes=[250e3, 300e3], inclinations=[0, 180], flux=[[-1]])

    def test_hashable(self):
        """
        Tests that a flux, and a sizing that gives one, are hashable.
        """
        self.assertEqual(hash(FLUX), hash(FLUX.model_copy()))
        self.assertIsInstance(FLUX.altitudes, tuple)
        hash(
            SpacecraftSizing(dry_mass=10, design_life=1, drag_area=1, debris_flux=FLUX)
        )

    def test_circular_orbit(self):
        """
        Tests that the flux of a circular orbit is that of its cell.
        """
        orbit = CircularOrbit(altitude=325e3, inclination=97, epoch=EPOCH)
        self.assertEqual(FLUX.get_orbit_flux(orbit), 5e-6)

    def test_eccentric_orbit(self):
        """
        Tests that the flux of an eccentric orbit is its mean over time.
        """
        # perigee at 270 km and apogee at 330 km: the fraction of the time
        # above 300 km is that of eccentric anomalies with cos E < 0
        semimajor_axis = EARTH_MEAN_RADIUS + 300e3
        eccentricity = 30e3 / semimajor_axis
        orbit = KeplerianOrbit(
            semimajor_axis=semimajor_axis,
            eccentricity=eccentricity,
            inclination=45,
            right_ascension_ascending_node=0,
            perigee_argument=0,
            true_anomaly=0,
            epoch=EPOCH,
        )
        self.assertAlmostEqual(orbit.get_semimajor_axis(), semimajor_axis, delta=1)
        above = 0.5 + eccentricity / math.pi
        self.assertAlmostEqual(
            FLUX.get_orbit_flux(orbit), 1e-6 * (1 - above) + 2e-6 * above, delta=1e-9
        )


class TestCollisionRisk(unittest.TestCase):
    """
    Tests the probability of collision and the fragments of a collision.
    """

    def test_probability(self):
        """
        Tests the probability of a Poisson process at the flux's rate, as
        Table 4 of Mackintosh et al. (2026) gives it.
        """
        self.assertAlmostEqual(
            compute_collision_probability(2.905e-6, 1.4, 3), 1.22e-5, delta=1e-7
        )
        self.assertAlmostEqual(
            compute_collision_probability(1e-3, 10, 5, count=4),
            1 - math.exp(-0.2),
        )
        np.testing.assert_allclose(
            compute_collision_probability([1e-4, 2e-4], 1, 10),
            [1 - math.exp(-1e-3), 1 - math.exp(-2e-3)],
        )
        self.assertEqual(compute_collision_probability(1e-4, 1, 0), 0)
        with self.assertRaises(ValueError):
            compute_collision_probability(-1e-4, 1, 1)

    def test_fragments(self):
        """
        Tests NASA's breakup model, as Table 4 of Mackintosh et al. (2026)
        gives it.
        """
        self.assertEqual(FRAGMENT_LENGTH, 0.1)
        self.assertAlmostEqual(compute_fragment_count(107.2), 170.9, delta=0.1)
        self.assertAlmostEqual(compute_fragment_count(1361.8), 1149.7, delta=0.5)
        self.assertAlmostEqual(compute_fragment_count(100, length=1), 0.1 * 100**0.75)
        np.testing.assert_allclose(compute_fragment_count([0, 16], length=1), [0, 0.8])
        np.testing.assert_allclose(
            compute_fragment_count(16, [1, 10]), [0.8, 0.8 * 10**-1.71]
        )
        with self.assertRaises(ValueError):
            compute_fragment_count(-1)
        with self.assertRaises(ValueError):
            compute_fragment_count(1, length=0)
        with self.assertRaises(ValueError):
            compute_fragment_count(1, length=[0.1, 0])
