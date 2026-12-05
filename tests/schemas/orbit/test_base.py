"""
Unit tests for the tatc.schemas.orbit.base module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timezone

from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas.orbit.base import OrbitBase


class TestOrbitBase(unittest.TestCase):
    """
    Unit tests for the tatc.schemas.orbit.base.OrbitBase schema.
    """

    def test_epoch_defaults_to_fixed_reference_timestamp(self):
        """
        Test that omitting epoch defaults to the fixed reference timestamp
        2020-01-01T00:00:00Z, not the current time. A prior version used
        datetime.now(), which pydantic evaluates once at class-definition
        time (module import), freezing every instance that omits epoch to
        the same, increasingly stale timestamp.
        """
        self.assertEqual(OrbitBase().epoch, datetime(2020, 1, 1, tzinfo=timezone.utc))

    def test_get_mean_anomaly_treats_orbit_as_circular(self):
        """
        Test that get_mean_anomaly assumes zero eccentricity by default,
        so mean anomaly equals true anomaly exactly.
        """
        self.assertEqual(OrbitBase(true_anomaly=123.4).get_mean_anomaly(), 123.4)


class _OrbitWithFixedSemimajorAxis(OrbitBase):  # pylint: disable=abstract-method
    """
    Minimal OrbitBase subclass implementing only get_semimajor_axis, used
    to test OrbitBase's generic get_mean_altitude default in isolation from
    any production subclass's own overrides.
    """

    semimajor_axis: float

    def get_semimajor_axis(self) -> float:
        return self.semimajor_axis


class TestOrbitBaseDerivedDefaults(unittest.TestCase):
    """
    Unit tests for OrbitBase's generic get_mean_altitude default, derived
    solely from get_semimajor_axis.
    """

    def setUp(self):
        self.orbit = _OrbitWithFixedSemimajorAxis(semimajor_axis=7000000)

    def test_get_mean_altitude_derived_from_semimajor_axis(self):
        """
        Test that get_mean_altitude defaults to semimajor axis minus
        Earth's mean radius.
        """
        self.assertAlmostEqual(
            self.orbit.get_mean_altitude(), 7000000 - EARTH_MEAN_RADIUS, delta=0.01
        )


if __name__ == "__main__":
    unittest.main()
