"""
Unit tests for the SunSynchronousOrbit schema.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, time, timedelta, timezone

import numpy as np

from pydantic import ValidationError
from skyfield.framelib import itrs

from tatc.constants import EARTH_MEAN_RADIUS, TROPICAL_YEAR_S
from tatc.schemas import SunSynchronousOrbit
from tatc.schemas.orbit.gp import GeneralPerturbationsOrbit


class TestSunSynchronousOrbit(unittest.TestCase):
    """
    Unit tests for the SunSynchronousOrbit schema.
    """

    def setUp(self):
        self.test_data = {
            "mean_altitude": 567000,
            "true_anomaly": 0.0,
            "epoch": datetime(2022, 1, 1, 12, 0, 0, tzinfo=timezone.utc),
            "equator_crossing_time": time(10, 30),
            "equator_crossing_ascending": True,
        }
        self.test_orbit = SunSynchronousOrbit(**self.test_data)

    def test_numeric_crossing_times(self):
        """
        Test that an equator crossing time given as a number (such as of
        hours), which would be read as seconds of the day, is rejected, and
        that a time or its text is not.
        """
        for value in (10, 10.5, 1030, np.float64(10.5), np.int64(10)):
            with self.assertRaisesRegex(ValidationError, "10:30"):
                SunSynchronousOrbit(mean_altitude=567e3, equator_crossing_time=value)
        for value in (time(10, 30), "10:30", "10:30:00"):
            orbit = SunSynchronousOrbit(
                mean_altitude=567e3, equator_crossing_time=value
            )
            self.assertEqual(
                orbit.equator_crossing_time.replace(tzinfo=None), time(10, 30)
            )
            self.assertEqual(
                SunSynchronousOrbit.model_validate_json(orbit.model_dump_json()), orbit
            )

    def test_bad_mean_altitude_too_large(self):
        """
        Test that a mean_altitude at or above 12,352,000 - EARTH_MEAN_RADIUS
        meters is rejected, since the sun-synchronous inclination formula's
        arccos argument goes out of its valid [-1, 1] domain at or beyond
        that reference semimajor axis.
        """
        with self.assertRaises(ValidationError):
            SunSynchronousOrbit(
                mean_altitude=12352000 - EARTH_MEAN_RADIUS,
                equator_crossing_time=time(12),
            )

    def test_get_derived_orbit_shifts_equator_crossing_time(self):
        """
        Test that get_derived_orbit shifts equator_crossing_time by 1 hour
        per 15 degrees of delta_raan (the documented conversion rate),
        in both directions.
        """
        later = self.test_orbit.get_derived_orbit(0, 15)
        self.assertEqual(later.equator_crossing_time, time(11, 30))
        earlier = self.test_orbit.get_derived_orbit(0, -15)
        self.assertEqual(earlier.equator_crossing_time, time(9, 30))

    def test_get_derived_orbit_wraps_equator_crossing_time_across_midnight(self):
        """
        Test that get_derived_orbit wraps equator_crossing_time correctly
        when the RAAN shift pushes it past midnight.
        """
        o = SunSynchronousOrbit(mean_altitude=500000, equator_crossing_time=time(23, 0))
        derived = o.get_derived_orbit(0, 30)
        self.assertEqual(derived.equator_crossing_time, time(1, 0))

    def test_get_inclination_matches_landsat8_published_value(self):
        """
        Test get_inclination against Landsat 8's published orbit: a
        705 km mean altitude sun-synchronous orbit is documented (USGS)
        as having a 98.2 degree inclination.

        See: https://www.usgs.gov/landsat-missions/landsat-8
        """
        o = SunSynchronousOrbit(
            mean_altitude=705000,
            equator_crossing_time=time(10, 0),
            equator_crossing_ascending=False,
        )
        self.assertAlmostEqual(o.get_inclination(), 98.2, delta=0.05)

    def test_get_inclination_matches_noaa20_published_value(self):
        """
        Test get_inclination against NOAA-20/JPSS-1's published orbit: an
        824 km mean altitude sun-synchronous orbit is documented (NOAA
        eoPortal) as having a 98.7 degree inclination.

        See: https://www.eoportal.org/satellite-missions/noaa-20
        """
        o = SunSynchronousOrbit(
            mean_altitude=824000,
            equator_crossing_time=time(13, 30),
            equator_crossing_ascending=True,
        )
        self.assertAlmostEqual(o.get_inclination(), 98.7, delta=0.05)

    def test_get_right_ascension_ascending_node_matches_real_noaa20_tle(self):
        """
        Test get_right_ascension_ascending_node against a real NOAA-20
        two-line element set (the same TLE used in
        docs/examples/getting_started/ComputeCoverage.ipynb), rather than only a
        synthetic/derived example. NOAA-20's documented local time of
        ascending node is 13:30 +/- 10 minutes (see eoPortal), which
        corresponds to a RAAN tolerance of about +/- 2.5 degrees (15
        degrees per hour of local time); the actual TLE RAAN falls
        comfortably within that documented station-keeping deadband of
        the nominal 13:30 crossing time.
        """
        tle = [
            "1 43013U 17073A   22195.78278435  .00000038  00000+0  38919-4 0  9996",
            "2 43013  98.7169 133.9110 0001202  63.8768 296.2532 14.19561306241107",
        ]
        real_gp_orbit = GeneralPerturbationsOrbit.from_tle(tle)
        o = SunSynchronousOrbit(
            mean_altitude=824000,
            equator_crossing_time=time(13, 30),
            equator_crossing_ascending=True,
            epoch=real_gp_orbit.get_epoch(),
        )
        self.assertAlmostEqual(
            o.get_right_ascension_ascending_node(),
            real_gp_orbit.get_right_ascension_ascending_node(),
            delta=3.0,
        )

    def test_to_gp_orbit(self):
        """
        Test that the SunSynchronousOrbit schema correctly converts
        to a general perturbations orbit.
        """
        gp_orbit = self.test_orbit.to_gp_orbit()
        self.assertAlmostEqual(
            gp_orbit.get_mean_altitude(), self.test_data.get("mean_altitude"), delta=1.0
        )
        self.assertAlmostEqual(
            gp_orbit.get_true_anomaly(), self.test_data.get("true_anomaly"), delta=0.001
        )
        self.assertAlmostEqual(
            gp_orbit.get_epoch().timestamp(),
            self.test_data.get("epoch").timestamp(),
            delta=1,
        )
        self.assertAlmostEqual(gp_orbit.get_inclination(), 97.7, delta=0.1)

    def test_to_gp_orbit_raan_ascending_equinox(self):
        """
        Test that the SunSynchronousOrbit schema correctly converts
        to a general perturbations orbit with RAAN at ascending equinox.
        """
        data = {
            "mean_altitude": 567000,
            "true_anomaly": 0.0,
            "epoch": datetime(2020, 3, 20, 3, 49, 0, tzinfo=timezone.utc),
            "equator_crossing_time": time(12),
            "equator_crossing_ascending": True,
        }
        gp_orbit = SunSynchronousOrbit(**data).to_gp_orbit()
        # the equator crossing time is local mean solar time: at the March
        # equinox, the mean Sun trails the apparent Sun (at right ascension
        # 0 deg) by 1.87 deg (an equation of time of -7.5 minutes)
        self.assertAlmostEqual(
            gp_orbit.get_right_ascension_ascending_node(), 360.0 - 1.87, delta=0.25
        )

    def test_to_gp_orbit_raan_descending_equinox(self):
        """
        Test that the SunSynchronousOrbit schema correctly converts
        to a general perturbations orbit with RAAN at descending equinox.
        """
        data = {
            "mean_altitude": 567000,
            "true_anomaly": 0.0,
            "epoch": datetime(2020, 3, 20, 3, 49, 0, tzinfo=timezone.utc),
            "equator_crossing_time": time(12),
            "equator_crossing_ascending": False,
        }
        gp_orbit = SunSynchronousOrbit(**data).to_gp_orbit()
        # local mean solar time (see test_to_gp_orbit_raan_ascending_equinox)
        self.assertAlmostEqual(
            gp_orbit.get_right_ascension_ascending_node(), 180.0 - 1.87, delta=0.25
        )

    def test_to_gp_orbit_ascending_node_local_mean_solar_time(self):
        """
        Test that the propagated orbit crosses the equator northbound at the
        requested local mean solar time (universal time plus longitude), for
        ascending and descending equator crossing times and epochs with
        equations of time from -14 to +16 minutes.
        """
        for epoch in [
            datetime(2026, 2, 11, 6, tzinfo=timezone.utc),
            datetime(2026, 10, 4, 12, tzinfo=timezone.utc),
            datetime(2026, 11, 3, 18, tzinfo=timezone.utc),
        ]:
            for ect, ascending, node_hours in [
                (time(13, 30), True, 13.5),
                (time(10, 30), False, 22.5),
            ]:
                gp_orbit = SunSynchronousOrbit(
                    mean_altitude=800000,
                    equator_crossing_time=ect,
                    equator_crossing_ascending=ascending,
                    epoch=epoch,
                ).to_gp_orbit()
                times = [epoch + timedelta(seconds=10 * k) for k in range(700)]
                position = gp_orbit.get_orbit_track(times).frame_xyz(itrs).m
                k = np.nonzero((position[2][:-1] < 0) & (position[2][1:] >= 0))[0][0]
                f = -position[2][k] / (position[2][k + 1] - position[2][k])
                x = position[0][k] + f * (position[0][k + 1] - position[0][k])
                y = position[1][k] + f * (position[1][k + 1] - position[1][k])
                universal_hours = (times[k] - epoch.replace(hour=0)) / timedelta(
                    hours=1
                ) + f * 10 / 3600
                local_hours = np.mod(
                    universal_hours + np.degrees(np.arctan2(y, x)) / 15, 24
                )
                difference = (local_hours - node_hours + 12) % 24 - 12
                self.assertLess(abs(difference) * 60, 0.5, (epoch, ect))

    def test_inclination_precesses_with_mean_sun(self):
        """
        Test that the inclination makes SGP4's secular precession rate of
        the ascending node equal the mean Sun's (360 degrees per tropical
        year) at several altitudes, about 0.012 degrees above the classical
        J2 estimate at 705 km.
        """
        for altitude in (400e3, 705e3, 824e3, 1500e3):
            orbit = SunSynchronousOrbit(
                mean_altitude=altitude, equator_crossing_time=time(10, 30)
            )
            satrec = orbit.to_gp_orbit().elements[0].to_satrec()
            self.assertAlmostEqual(
                satrec.nodedot / (2 * np.pi / TROPICAL_YEAR_S * 60), 1, places=9
            )
        landsat = SunSynchronousOrbit(
            mean_altitude=705e3, equator_crossing_time=time(10)
        )
        classical = np.degrees(
            np.arccos(-np.power(landsat.get_semimajor_axis() / 12352000, 7 / 2))
        )
        self.assertAlmostEqual(
            landsat.get_inclination() - classical, 0.012, delta=0.002
        )

    def test_local_time_constant_over_a_year(self):
        """
        Test that the local mean solar time of the ascending node of the
        propagated orbit changes by less than 3 seconds over a year
        (previously, about 2 minutes per year).
        """
        epoch = datetime(2026, 1, 1, tzinfo=timezone.utc)
        gp_orbit = SunSynchronousOrbit(
            mean_altitude=705e3, equator_crossing_time=time(22), epoch=epoch
        ).to_gp_orbit()

        def node_local_hours(start):
            times = [start + timedelta(seconds=10 * k) for k in range(700)]
            position = gp_orbit.get_orbit_track(times).frame_xyz(itrs).m
            k = np.nonzero((position[2][:-1] < 0) & (position[2][1:] >= 0))[0][0]
            f = -position[2][k] / (position[2][k + 1] - position[2][k])
            x = position[0][k] + f * (position[0][k + 1] - position[0][k])
            y = position[1][k] + f * (position[1][k + 1] - position[1][k])
            midnight = start.replace(hour=0, minute=0, second=0, microsecond=0)
            universal = (times[k] - midnight) / timedelta(hours=1) + f * 10 / 3600
            return np.mod(universal + np.degrees(np.arctan2(y, x)) / 15, 24)

        drift = node_local_hours(epoch + timedelta(days=365)) - node_local_hours(epoch)
        self.assertLess(abs((drift + 12) % 24 - 12) * 3600, 3)

    def test_gp_orbit_cache_follows_fields(self):
        """
        Test that the cached general perturbations orbit is reused for the
        same orbit but recomputed for a copy with changed fields (which
        model_copy copies along with the cache).
        """
        low = SunSynchronousOrbit(mean_altitude=500e3, equator_crossing_time=time(10))
        gp_orbit = low.to_gp_orbit()
        self.assertIs(low.to_gp_orbit(), gp_orbit)
        high = low.model_copy(update={"mean_altitude": 900e3})
        self.assertLess(
            high.to_gp_orbit().get_mean_motion(), gp_orbit.get_mean_motion()
        )
        self.assertEqual(
            high.to_gp_orbit().elements[0],
            SunSynchronousOrbit(mean_altitude=900e3, equator_crossing_time=time(10))
            .to_gp_orbit()
            .elements[0],
        )

    def test_inclination_cache_follows_altitude(self):
        """
        Test that the cached inclination is recomputed for a copy of the
        orbit with a different altitude.
        """
        low = SunSynchronousOrbit(mean_altitude=500e3, equator_crossing_time=time(10))
        low_inclination = low.get_inclination()
        high = low.model_copy(update={"mean_altitude": 900e3})
        self.assertGreater(high.get_inclination(), low_inclination + 0.5)
