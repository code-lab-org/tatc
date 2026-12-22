"""
Unit tests for the tatc.schemas.orbit.base_molniya_tundra module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

from skyfield.api import wgs84

from tatc.schemas import MolniyaOrbit, TundraOrbit
from tatc.schemas.orbit.base_molniya_tundra import MolniyaTundraOrbitBase


class TestMolniyaTundraOrbitBase(unittest.TestCase):
    """
    Unit tests for what Molniya and Tundra orbits share.
    """

    def test_apogee_over_hemisphere_of_coverage(self):
        """
        Test that the apogee is at the critical inclination (63.4 degrees) of
        latitude, over the hemisphere of coverage (by default, the northern).
        """
        for orbit_type, perigee_altitude in ((MolniyaOrbit, 1e6), (TundraOrbit, 24e6)):
            for coverage, latitude in (
                ({}, 63.4),
                ({"northern_coverage": True}, 63.4),
                ({"northern_coverage": False}, -63.4),
            ):
                with self.subTest(orbit_type.__name__, **coverage):
                    orbit = orbit_type(
                        perigee_altitude=perigee_altitude, true_anomaly=180, **coverage
                    )
                    track = orbit.to_gp_orbit().get_orbit_track(orbit.epoch)
                    # (the geodetic latitude is up to 0.2 degrees above)
                    self.assertAlmostEqual(
                        wgs84.subpoint_of(track).latitude.degrees, latitude, delta=0.3
                    )

    def test_base_has_no_period(self):
        """
        Test that the shared base, whose subclasses define the period, validates
        without the eccentricity that the period implies.
        """
        orbit = MolniyaTundraOrbitBase(perigee_altitude=1e6)
        with self.assertRaises(NotImplementedError):
            orbit.get_orbit_period()


if __name__ == "__main__":
    unittest.main()
