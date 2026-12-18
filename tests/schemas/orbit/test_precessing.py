"""
Unit tests for the PrecessingOrbit schema.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, time, timedelta, timezone

import numpy as np
from pydantic import ValidationError

from tatc.constants import EARTH_MEAN_RADIUS, TROPICAL_YEAR_S
from tatc.schemas import PrecessingOrbit, SunSynchronousOrbit
from tatc.schemas.orbit._precession import _SUN_RATE
from tatc.schemas.orbit.base_local_time import LocalTimeOrbitBase
from tatc.schemas.orbit.gp_elements import _init_satrec

EPOCH = datetime(2001, 1, 4, 8, 52, tzinfo=timezone.utc)
YEAR = timedelta(seconds=TROPICAL_YEAR_S)
# a semimajor axis of 7,071 km (Hocking et al., 2024)
ALTITUDE = 7071e3 - EARTH_MEAN_RADIUS


def _orbit(period, drift="earlier", crossing=time(10, 30), **kwargs):
    """A precessing orbit at 700 km, drifting through the day once a period."""
    return PrecessingOrbit(
        altitude=ALTITUDE,
        local_time_period=period,
        local_time_drift=drift,
        equator_crossing_time=crossing,
        epoch=EPOCH,
        **kwargs,
    )


class TestPrecessingOrbit(unittest.TestCase):
    """
    Unit tests for the PrecessingOrbit schema.
    """

    def test_inclination_matches_published_values(self):
        """
        Test the inclinations of orbits at 7,071 km that sample the diurnal
        cycle (twice each turn of their equator crossing time through the
        day) two, four, and six times a year against Hocking et al. (2024),
        "Sampling the diurnal and annual cycles of the Earth's energy
        imbalance with constellations of satellite-borne radiometers",
        Atmos. Meas. Tech. 17, 7077-7095 (Sect. 2.4): 90 (polar), 81.81,
        and 73.45 degrees (from a first-order rate).
        """
        self.assertEqual(_orbit(YEAR).get_inclination(), 90.0)
        self.assertAlmostEqual(_orbit(YEAR / 2).get_inclination(), 81.81, delta=0.03)
        self.assertAlmostEqual(_orbit(YEAR / 3).get_inclination(), 73.45, delta=0.05)

    def test_precession_rate(self):
        """The orbit plane precesses, as propagated by SGP4, at the rate of
        the mean Sun less (or plus) a turn every period."""
        sun = 2 * np.pi / TROPICAL_YEAR_S
        for period, drift, sign in (
            (YEAR / 2, "earlier", -1),
            (YEAR / 3, "earlier", -1),
            (YEAR / 5, "earlier", -1),
            (YEAR, "later", 1),
            (timedelta(days=90), "later", 1),
        ):
            orbit = _orbit(period, drift)
            satrec = _init_satrec(
                EPOCH,
                inclination=np.radians(orbit.get_inclination()),
                mean_motion=np.radians(orbit.to_gp_orbit().get_mean_motion()) * 60,
            )
            rate = satrec.nodedot / 60
            expected = sun + sign * 2 * np.pi / period.total_seconds()
            self.assertAlmostEqual(rate / expected, 1.0, delta=1e-6)
        self.assertGreater(_orbit(YEAR, "later").get_inclination(), 98.17)

    def test_right_ascension_matches_sun_synchronous(self):
        """The equator crossing time sets the ascending node at the epoch as
        for a sun-synchronous orbit."""
        for ascending in (True, False):
            orbit = _orbit(YEAR / 2, equator_crossing_ascending=ascending)
            sso = SunSynchronousOrbit(
                altitude=ALTITUDE,
                equator_crossing_time=time(10, 30),
                equator_crossing_ascending=ascending,
                epoch=EPOCH,
            )
            self.assertAlmostEqual(
                orbit.get_right_ascension_ascending_node(),
                sso.get_right_ascension_ascending_node(),
            )

    def test_too_fast(self):
        """A period too short for any inclination at the altitude is refused."""
        with self.assertRaises(ValidationError):
            _orbit(timedelta(days=30))
        with self.assertRaises(ValidationError):
            _orbit(timedelta(0))
        # a low orbit precesses faster
        self.assertGreater(
            PrecessingOrbit(
                altitude=400e3,
                local_time_period=timedelta(days=60),
                equator_crossing_time=time(0),
            ).get_inclination(),
            0,
        )

    def test_get_derived_orbit(self):
        """A derived orbit shifts the equator crossing time by an hour every
        15 degrees of right ascension, and keeps its precession."""
        orbit = _orbit(YEAR / 2)
        derived = orbit.get_derived_orbit(20, 30)
        self.assertEqual(derived.equator_crossing_time, time(12, 30))
        self.assertEqual(derived.local_time_period, orbit.local_time_period)
        self.assertAlmostEqual(derived.get_inclination(), orbit.get_inclination())
        self.assertAlmostEqual(
            derived.get_right_ascension_ascending_node(),
            (orbit.get_right_ascension_ascending_node() + 30) % 360,
        )
        self.assertAlmostEqual(
            derived.get_mean_anomaly(), orbit.get_mean_anomaly() + 20, delta=0.001
        )

    def test_shared_base(self):
        """A sun-synchronous orbit is the base at the rate of the mean Sun,
        as a precessing orbit with no drift would be."""
        sso = SunSynchronousOrbit(
            altitude=ALTITUDE, equator_crossing_time=time(10, 30), epoch=EPOCH
        )
        self.assertIsInstance(sso, LocalTimeOrbitBase)
        self.assertIsInstance(_orbit(YEAR / 2), LocalTimeOrbitBase)
        self.assertEqual(sso.get_rate(), _SUN_RATE)
        derived = sso.get_derived_orbit(0, 15)
        self.assertIsInstance(derived, SunSynchronousOrbit)
        self.assertEqual(derived.equator_crossing_time, time(11, 30))

    def test_to_gp_orbit(self):
        """The orbit converts to general perturbations elements."""
        gp = _orbit(YEAR / 3).to_gp_orbit()
        self.assertAlmostEqual(gp.get_inclination(), 73.49, delta=0.01)
        self.assertAlmostEqual(gp.get_mean_altitude(), ALTITUDE, delta=1.0)
