"""
Unit tests for the tatc.schemas.orbit.base_molniya_tundra module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

from tatc.constants import EARTH_J2_CRITICAL_INCLINATION
from tatc.schemas.orbit.base_molniya_tundra import MolniyaTundraOrbitBase


class TestMolniyaTundraOrbitBase(unittest.TestCase):
    """
    Unit tests for the
    tatc.schemas.orbit.base_molniya_tundra.MolniyaTundraOrbitBase schema.
    """

    def test_get_inclination_is_the_j2_critical_inclination(self):
        """
        Test that get_inclination returns Earth's J2 critical inclination
        (~63.4 degrees), the inclination at which J2 perturbation of the
        argument of perigee vanishes -- the defining property of a frozen
        Molniya/Tundra orbit.
        """
        o = MolniyaTundraOrbitBase(perigee_altitude=1000000)
        self.assertEqual(o.get_inclination(), EARTH_J2_CRITICAL_INCLINATION)

    def test_get_perigee_argument_northern_coverage_true(self):
        """
        Test that get_perigee_argument returns 270 degrees (apogee over
        the northern hemisphere) when northern_coverage is True (the
        default).
        """
        o = MolniyaTundraOrbitBase(perigee_altitude=1000000, northern_coverage=True)
        self.assertEqual(o.get_perigee_argument(), 270)

    def test_get_perigee_argument_northern_coverage_false(self):
        """
        Test that get_perigee_argument returns 90 degrees (apogee over the
        southern hemisphere) when northern_coverage is False.
        """
        o = MolniyaTundraOrbitBase(perigee_altitude=1000000, northern_coverage=False)
        self.assertEqual(o.get_perigee_argument(), 90)


if __name__ == "__main__":
    unittest.main()
