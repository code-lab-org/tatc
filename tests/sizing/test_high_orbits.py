"""
Unit tests for sizing in geosynchronous and highly elliptical orbits:
station-keeping, injection, graveyard orbits, drag, and eclipses.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np

from tatc.analysis import compute_energy_balance
from tatc.analysis.energy import _find_sunlight
from tatc.constants import EARTH_MEAN_RADIUS, EARTH_MU
from tatc.schemas import (
    CircularOrbit,
    GeosynchronousOrbit,
    KeplerianOrbit,
    MOGConstellation,
    MolniyaOrbit,
    PowerLoads,
    Satellite,
    TundraOrbit,
    WalkerConstellation,
)
from tatc.sizing import (
    GEOSYNCHRONOUS_ALTITUDE,
    DeltaVBudget,
    DisposalRule,
    OrbitError,
    PowerSystem,
    SpacecraftSizing,
    StationKeeping,
    compute_budget_propellant_mass,
    compute_delta_v_budget,
    compute_eclipse_fraction,
    compute_graveyard_raise,
    compute_injection_delta_v,
    compute_longest_eclipse_fraction,
    compute_orientation_factor,
    compute_propellant_mass,
    compute_station_keeping,
    size_power_system,
    size_spacecraft,
)
from tatc.sizing.eclipses import compute_eccentric_eclipses, compute_life_eclipses
from tatc.sizing.station_keeping import (
    _get_drift_rates,
    _get_longitude_acceleration,
    _get_vector_rates,
)
from tatc.utils import compute_drag_acceleration, compute_drag_delta_v
from tatc.utils.decay import compute_decay_rates
from tatc.utils.orbital import (
    compute_hohmann_delta_v,
    compute_j2_aop_rate,
    compute_j2_raan_rate,
)

EPOCH = datetime(2024, 1, 1, tzinfo=timezone.utc)
YEAR = 365.25 * 86400
GEO = GeosynchronousOrbit(longitude=-75, epoch=EPOCH)
MOLNIYA = MolniyaOrbit(
    perigee_altitude=600e3, right_ascension_ascending_node=40, epoch=EPOCH
)
TUNDRA = TundraOrbit(
    perigee_altitude=24500e3, right_ascension_ascending_node=180, epoch=EPOCH
)
RULE = DisposalRule(graveyard_raise=300e3)
POWER_SYSTEM = PowerSystem(
    efficiency=0.3,
    specific_power=80,
    specific_energy=150,
    depth_of_discharge=0.6,
    degradation=0.02,
)


def _get_eccentric(semimajor_axis, eccentricity, inclination, perigee_argument=270):
    return KeplerianOrbit(
        semimajor_axis=semimajor_axis,
        eccentricity=eccentricity,
        inclination=inclination,
        perigee_argument=perigee_argument,
        right_ascension_ascending_node=40,
        epoch=EPOCH,
    )


def _get_geosynchronous(eccentricity, inclination, node, epoch=EPOCH):
    return KeplerianOrbit(
        semimajor_axis=42164172,
        eccentricity=eccentricity,
        inclination=inclination,
        perigee_argument=270,
        right_ascension_ascending_node=node,
        epoch=epoch,
    )


class TestStationKeeping(unittest.TestCase):
    """
    Tests the velocities of station-keeping.
    """

    def test_geostationary_inclination(self):
        """
        Tests that the inclination of a geostationary orbit drifts by 0.75 to
        0.95 degrees each year over the cycle of the Moon's node (ITU-R S.484-3).
        """
        speed = math.sqrt(EARTH_MU / GEO.get_semimajor_axis())
        drifts = [
            math.degrees(
                compute_station_keeping(
                    GEO, 1, start=datetime(year, 1, 1, tzinfo=timezone.utc)
                ).inclination
                / speed
            )
            for year in range(2005, 2024)
        ]
        self.assertAlmostEqual(min(drifts), 0.75, delta=0.01)
        self.assertAlmostEqual(max(drifts), 0.95, delta=0.01)

    def test_geostationary_longitude(self):
        """
        Tests that the longitude of a geostationary orbit is stable near 75
        degrees east and 105 degrees west (as satellites pushed east rise and so
        drift west), and
        that holding others takes up to about 2 meters per second each year.
        """
        for longitude, sign in ((75.1, 1), (-105.3, 1), (161.9, -1), (-11.5, -1)):
            west = _get_longitude_acceleration(longitude - 0.5)
            east = _get_longitude_acceleration(longitude + 0.5)
            self.assertLess(sign * west, 0)
            self.assertGreater(sign * east, 0)
        rates = [
            compute_station_keeping(
                GeosynchronousOrbit(longitude=longitude, epoch=EPOCH), 1
            ).longitude
            for longitude in range(-180, 180, 5)
        ]
        self.assertAlmostEqual(max(rates), 2.07, delta=0.02)
        self.assertLess(min(rates), 0.05)

    def test_oblateness(self):
        """
        Tests that low orbits drift as by the Earth's oblateness.
        """
        orbit = (8000e3, 0.1, 40.0, 30.0, 50.0)
        rates = _get_drift_rates(
            (*orbit[:2], *(math.radians(angle) for angle in orbit[2:])), 0.0
        )
        tilt = math.radians(40)
        node = rates[1] / math.sin(tilt)
        self.assertAlmostEqual(
            math.degrees(node) / compute_j2_raan_rate(8000e3, 40, 0.1), 1, places=3
        )
        self.assertAlmostEqual(
            math.degrees(rates[3] - math.cos(tilt) * node)
            / compute_j2_aop_rate(8000e3, 40, 0.1),
            1,
            places=3,
        )

    def test_tundra_perigee(self):
        """
        Tests that the perigee of an orbit of an eccentricity of 0.4 inclined at
        70 degrees, the worst of 54 geosynchronous orbits of E. Fantino et al.
        ("Geosynchronous inclined orbits for high-latitude communications", 2017),
        drifts by about 15 degrees in two years, which takes about 180 meters
        per second to correct.
        """
        epoch = datetime(2013, 7, 1, tzinfo=timezone.utc)
        budgets = [
            compute_station_keeping(_get_geosynchronous(0.4, 70, node, epoch), 2)
            for node in range(0, 360, 60)
        ]
        perigees = [budget.perigee for budget in budgets]
        self.assertEqual(int(np.argmax(perigees)), 3)  # a node of 180 degrees
        self.assertAlmostEqual(max(perigees), 182, delta=15)

    def test_direct_integration(self):
        """
        Tests that the averaged drifts are those of the motion in the gravity of
        the Earth, Moon, and Sun: of a Tundra orbit, 0.0148 in eccentricity and
        -11.71 degrees in its argument of perigee over two years from July 2013,
        as integrated with steps of minutes.
        """
        speed = math.sqrt(EARTH_MU / (42164172 * (1 - 0.4**2)))
        epoch = datetime(2013, 7, 1, tzinfo=timezone.utc)
        budget = compute_station_keeping(_get_geosynchronous(0.4, 63.4, 180, epoch), 2)
        drift = math.hypot(0.0149, 0.4 * math.radians(270 - 258.2915))
        self.assertAlmostEqual(budget.perigee / (speed / 2 * drift), 1, delta=0.05)

    def test_near_equatorial(self):
        """
        Tests that a small inclination changes the velocity little.
        """
        flat = compute_station_keeping(GEO, 15).inclination
        for inclination in (1e-6, 0.05, 0.49, 0.51, 1):
            orbit = GeosynchronousOrbit(
                longitude=-75, inclination=inclination, epoch=EPOCH
            )
            self.assertAlmostEqual(
                compute_station_keeping(orbit, 15).inclination / flat, 1, delta=0.05
            )

    def test_low_equatorial(self):
        """
        Tests that the Earth's oblateness, which turns the plane of an equatorial
        orbit as it tilts, keeps the pull of the Moon and the Sun from adding up
        over a year: the tilt is at most `2 f / w`, for its rate `f` without the
        oblateness and the rate `w` at which the oblateness turns it.
        """
        for semimajor_axis in (6971e3, 12000e3):
            speed = math.sqrt(EARTH_MU / semimajor_axis)
            turn = -math.radians(compute_j2_raan_rate(semimajor_axis, 0, 0))
            fastest = max(
                math.hypot(
                    *_get_drift_rates((semimajor_axis, 0.0, 0.0, 0.0, 0.0), day)[:2]
                )
                for day in range(8766, 8766 + 5 * 366, 5)
            )
            for inclination in (0, 0.49):
                held = compute_station_keeping(
                    _get_eccentric(semimajor_axis, 0, inclination), 5
                ).inclination
                self.assertGreater(held, 0)
                self.assertLess(held, 5 * speed * 2 * fastest / turn)
                # far less than of a drift in a fixed direction
                self.assertLess(held, 0.2 * speed * fastest * 5 * YEAR)

    def test_equatorial_integration(self):
        """
        Tests that the velocity to hold equatorial orbits is that of the tilt, at the
        end of each year, of the vector of their angular momentum, integrated with
        the oblateness on its tilted plane, by a burn on the axis of the tilt.
        """
        cases = ((12000e3, 0.0, 0), (24400e3, 0.72, 178), (24400e3, 0.72, 270))
        first = (EPOCH - datetime(2000, 1, 1, 12, tzinfo=timezone.utc)).days + 0.5
        for semimajor_axis, eccentricity, perigee_argument in cases:
            size = math.sqrt(1 - eccentricity**2)
            turn = compute_j2_raan_rate(semimajor_axis, 0, eccentricity) * 86400

            # pylint: disable-next=cell-var-from-loop
            def get_rate(momentum, day):
                angle = math.radians(40 + perigee_argument + turn * day)
                toward = np.array([math.cos(angle), math.sin(angle), 0.0])
                normal = momentum / size
                toward -= normal * (toward @ normal)
                toward *= eccentricity / np.linalg.norm(toward)
                rates = _get_vector_rates(
                    semimajor_axis, tuple(momentum), tuple(toward), first + day
                )
                return np.array(rates[0]) * 86400

            tilt = 0.0
            for year in range(2):
                momentum = np.array([0.0, 0.0, size])
                for day in 365.25 * year + np.arange(0, 365.25, 0.75):
                    middle = momentum + 0.375 * get_rate(momentum, day)
                    momentum = momentum + 0.75 * get_rate(middle, day + 0.375)
                # the axis is normal to the drift of the momentum
                axis = np.array([-momentum[1], momentum[0]])
                angle = math.radians(40 + perigee_argument + turn * 365.25 * (year + 1))
                cosine = axis @ [math.cos(angle), math.sin(angle)]
                tilt += (np.linalg.norm(axis) - eccentricity * abs(cosine)) / size
            speed = math.sqrt(EARTH_MU / semimajor_axis) / size
            orbit = _get_eccentric(semimajor_axis, eccentricity, 0, perigee_argument)
            self.assertAlmostEqual(
                compute_station_keeping(orbit, 2).inclination / (tilt * speed),
                1,
                delta=0.02,
            )

    def test_equatorial_threshold(self):
        """
        Tests that an eccentric orbit takes about as much just below the
        inclination at which it is held as an equatorial one as just above it, and
        that its perigee takes as much as at 2 degrees (nearer, the Moon and the Sun
        may hold the node of so high an orbit, and so slow its perigee).
        """
        for perigee_argument in (0, 90, 178, 270):
            below, above, inclined = (
                compute_station_keeping(
                    _get_eccentric(24400e3, 0.72, inclination, perigee_argument), 5
                )
                for inclination in (0.49, 0.51, 2)
            )
            self.assertLess(below.inclination, 1.6 * above.inclination)
            self.assertGreater(below.inclination, above.inclination / 1.6)
            self.assertAlmostEqual(below.perigee / inclined.perigee, 1, delta=0.05)

    def test_equatorial_node(self):
        """
        Tests that the velocities to hold an equatorial orbit do not depend on its
        node, which is arbitrary, but on the direction of its perigee.
        """
        for perigee in (True, False):
            held = StationKeeping(perigee=perigee)
            budgets = [
                compute_station_keeping(
                    KeplerianOrbit(
                        semimajor_axis=24400e3,
                        eccentricity=0.72,
                        inclination=0,
                        perigee_argument=(310 - node) % 360,
                        right_ascension_ascending_node=node,
                        epoch=EPOCH,
                    ),
                    5,
                    held,
                )
                for node in (0, 40, 130, 310)
            ]
            for budget in budgets[1:]:
                self.assertAlmostEqual(budget.inclination, budgets[0].inclination)
                self.assertAlmostEqual(budget.perigee, budgets[0].perigee)

    def test_free_perigee(self):
        """
        Tests that a perigee that is not held turns, by the Earth's oblateness,
        from the epoch and over the life, and with it the drift of the inclination.
        """
        free = StationKeeping(perigee=False)
        orbit = _get_eccentric(26561744, 0.7, 50)
        # as integrated in steps of half a day
        self.assertAlmostEqual(
            compute_station_keeping(orbit, 5, free).inclination, 162, delta=5
        )
        self.assertAlmostEqual(
            compute_station_keeping(orbit, 5).inclination, 52.8, delta=1
        )
        # a day, years after the epoch
        for days in (0, 400, 1000):
            start = EPOCH + timedelta(days=days)
            node = 40 + compute_j2_raan_rate(26561744, 50, 0.7) * days * 86400
            perigee = 270 + compute_j2_aop_rate(26561744, 50, 0.7) * days * 86400
            elapsed = start - datetime(2000, 1, 1, 12, tzinfo=timezone.utc)
            rate = _get_drift_rates(
                (26561744, 0.7, *(math.radians(a) for a in (50, node, perigee))),
                elapsed / timedelta(days=1) + 0.5,
            )[0]
            speed = math.sqrt(EARTH_MU / (26561744 * (1 - 0.7**2)))
            farther = 1 - 0.7 * abs(math.cos(math.radians(perigee)))
            self.assertAlmostEqual(
                compute_station_keeping(orbit, 1 / 365.25, free, start).inclination
                / (abs(rate) * 86400 * speed * farther),
                1,
                places=3,
            )

    def test_inclination_burns(self):
        """
        Tests that the inclination of an eccentric orbit is corrected at the
        farther of its nodes, and that the longitude of an inclined orbit takes
        less than that of an equatorial one.
        """
        orbit = KeplerianOrbit(
            semimajor_axis=26561744,
            eccentricity=0.7,
            inclination=63.4,
            perigee_argument=0,
            right_ascension_ascending_node=90,
            epoch=EPOCH,
        )
        elements = (26561744, 0.7, *(math.radians(angle) for angle in (63.4, 90, 0)))
        elapsed = EPOCH - datetime(2000, 1, 1, 12, tzinfo=timezone.utc)
        rate = _get_drift_rates(elements, elapsed / timedelta(days=1) + 0.5)[0]
        apogee = 26561744 * 1.7
        momentum = math.sqrt(EARTH_MU * 26561744 * (1 - 0.7**2))
        day = 1 / 365.25
        self.assertAlmostEqual(
            compute_station_keeping(orbit, day).inclination
            / (abs(rate) * 86400 * momentum / apogee),
            1,
            delta=0.02,
        )
        level, inclined = (
            compute_station_keeping(
                GeosynchronousOrbit(longitude=0, inclination=angle, epoch=EPOCH), 1
            ).longitude
            for angle in (0, 60)
        )
        self.assertAlmostEqual(inclined / level, 0.75**2, delta=0.02)

    def test_options(self):
        """
        Tests that only the elements to hold take velocity, by orbit, and that
        holding the perigee changes that of the inclination of eccentric orbits.
        """
        none = StationKeeping(inclination=False, perigee=False, longitude=False)
        for orbit in (GEO, MOLNIYA, TUNDRA):
            self.assertEqual(compute_station_keeping(orbit, 5, none).total, 0)
            every = compute_station_keeping(orbit, 5)
            free = compute_station_keeping(orbit, 5, StationKeeping(perigee=False))
            if orbit is not GEO:
                self.assertNotAlmostEqual(free.inclination, every.inclination, 1)
            for name in ("inclination", "perigee", "longitude"):
                one = compute_station_keeping(
                    orbit, 5, none.model_copy(update={name: True})
                )
                expected = getattr(every if name == "perigee" else free, name)
                self.assertAlmostEqual(getattr(one, name), expected)
                self.assertAlmostEqual(one.total, expected)
        self.assertEqual(compute_station_keeping(GEO, 5).perigee, 0)
        self.assertEqual(compute_station_keeping(MOLNIYA, 5).longitude, 0)
        self.assertGreater(compute_station_keeping(MOLNIYA, 5).perigee, 0)
        other = none.model_copy(update={"other": 3.0})
        self.assertAlmostEqual(compute_station_keeping(GEO, 5, other).total, 15)
        self.assertEqual(compute_station_keeping(GEO, 0).total, 0)
        for duration in (-1, math.inf):
            with self.assertRaises(ValueError):
                compute_station_keeping(GEO, duration)


class TestHighBudgets(unittest.TestCase):
    """
    Tests the velocity budgets of geosynchronous and highly elliptical orbits.
    """

    def test_injection(self):
        """
        Tests that the velocity from a transfer orbit is that of a burn at its
        apogee, combined with its change of inclination.
        """
        radius = GEO.get_semimajor_axis()
        perigee = EARTH_MEAN_RADIUS + 185e3
        slow = math.sqrt(EARTH_MU * (2 / radius - 2 / (radius + perigee)))
        fast = math.sqrt(EARTH_MU / radius)
        expected = math.sqrt(
            slow**2 + fast**2 - 2 * slow * fast * math.cos(math.radians(28.5))
        )
        self.assertAlmostEqual(
            compute_injection_delta_v(GEO, 185e3, GEOSYNCHRONOUS_ALTITUDE, 28.5),
            expected,
            places=6,
        )
        # a circular injection is a Hohmann transfer
        self.assertAlmostEqual(
            compute_injection_delta_v(GEO, 185e3),
            compute_hohmann_delta_v(perigee, radius),
            places=6,
        )
        # from a circular orbit, the inclination changes at the apogee
        first = math.sqrt(EARTH_MU * (2 / perigee - 2 / (radius + perigee)))
        self.assertAlmostEqual(
            compute_injection_delta_v(GEO, 185e3, inclination=28.5),
            first - math.sqrt(EARTH_MU / perigee) + expected,
            places=6,
        )
        # a higher apogee makes a change of inclination cheaper
        self.assertLess(compute_injection_delta_v(GEO, 185e3, 70000e3, 51.6), 2200)
        self.assertGreater(
            compute_injection_delta_v(GEO, 185e3, GEOSYNCHRONOUS_ALTITUDE, 51.6), 2300
        )
        # into its own orbit
        apogee = MOLNIYA.get_semimajor_axis() * (1 + MOLNIYA.get_eccentricity())
        self.assertAlmostEqual(
            compute_injection_delta_v(MOLNIYA, 600e3, apogee - EARTH_MEAN_RADIUS),
            0,
            delta=0.01,
        )
        with self.assertRaisesRegex(OrbitError, "inclination"):
            compute_injection_delta_v(MOLNIYA, 200e3, None, 28.5)
        with self.assertRaisesRegex(ValueError, "apogee"):
            compute_injection_delta_v(GEO, 200e3, 100e3)
        with self.assertRaisesRegex(ValueError, "altitude"):
            compute_delta_v_budget(
                GEO, 50, 5, injection_inclination=28.5, disposal=None
            )
        with self.assertRaisesRegex(ValueError, "altitude"):
            SpacecraftSizing(injection_apogee_altitude=35786e3)

    def test_graveyard(self):
        """
        Tests the raise of a graveyard orbit (ITU-R S.1003-2) and its velocity,
        about 11 meters per second for 300 km.
        """
        self.assertAlmostEqual(compute_graveyard_raise(0.02, 1.2), 259e3)
        self.assertAlmostEqual(compute_graveyard_raise(0.02), 275e3)
        with self.assertRaises(ValueError):
            compute_graveyard_raise(-1)
        with self.assertRaises(ValueError):
            compute_graveyard_raise(0.02, 0.5)
        budget = compute_delta_v_budget(
            GEO, 50, 15, disposal=RULE, station_keeping=StationKeeping()
        )
        self.assertAlmostEqual(budget.disposal, 10.9, delta=0.1)
        # a satellite above the graveyard orbit needs none
        above = GeosynchronousOrbit(longitude=0, epoch=EPOCH, altitude=35900e3)
        low = DisposalRule(graveyard_raise=50e3)
        budget = compute_delta_v_budget(above, 50, 15, disposal=low, other=1)
        self.assertEqual(budget.disposal, 0)

    def test_warnings(self):
        """
        Tests that a budget warns of the station-keeping and disposal that it
        leaves out, and only of these.
        """
        every = StationKeeping()
        cases = (
            (GEO, None, DisposalRule(), "station-keeping and disposal to a graveyard"),
            (GEO, None, RULE, "leaves out station-keeping, which"),
            (GEO, every, DisposalRule(), "leaves out disposal to a graveyard orbit"),
            (MOLNIYA, None, DisposalRule(), "leaves out station-keeping, which"),
            (TUNDRA, every, RULE, "leaves out disposal, which"),
        )
        for orbit, held, rule, message in cases:
            with self.assertWarnsRegex(UserWarning, message):
                compute_delta_v_budget(
                    orbit, 50, 5, station_keeping=held, disposal=rule
                )
        low = CircularOrbit(altitude=500e3, inclination=97, epoch=EPOCH)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            compute_delta_v_budget(GEO, 50, 5, station_keeping=every, disposal=RULE)
            compute_delta_v_budget(MOLNIYA, 50, 5, station_keeping=every)
            compute_delta_v_budget(TUNDRA, 50, 5, station_keeping=every, disposal=None)
            compute_delta_v_budget(TUNDRA, 50, 5, other=100)
            compute_delta_v_budget(low, 50, 5)

    def test_total(self):
        """
        Tests that station-keeping counts in the total, margin, and propellant.
        """
        budget = compute_delta_v_budget(
            GEO, 50, 15, station_keeping=StationKeeping(), disposal=RULE, margin=0.1
        )
        held = compute_station_keeping(GEO, 15).total
        self.assertAlmostEqual(budget.station_keeping, held)
        self.assertAlmostEqual(budget.total, 1.1 * (held + budget.disposal))
        self.assertAlmostEqual(
            compute_budget_propellant_mass(1000, budget, 300),
            compute_propellant_mass(1000, budget.total, 300),
        )
        self.assertGreater(
            compute_budget_propellant_mass(1000, DeltaVBudget(station_keeping=50), 300),
            0,
        )

    def test_eccentric_disposal(self):
        """
        Tests that the perigee of a highly elliptical orbit is lowered at its
        apogee, for little velocity.
        """
        rule = DisposalRule(perigee_altitude=50e3)
        budget = compute_delta_v_budget(
            MOLNIYA, 50, 5, station_keeping=StationKeeping(), disposal=rule
        )
        apogee = MOLNIYA.get_semimajor_axis() * (1 + MOLNIYA.get_eccentricity())
        speeds = [
            math.sqrt(2 * EARTH_MU * (1 / apogee - 1 / (apogee + perigee)))
            for perigee in (
                MOLNIYA.get_semimajor_axis() * (1 - MOLNIYA.get_eccentricity()),
                EARTH_MEAN_RADIUS + 50e3,
            )
        ]
        self.assertAlmostEqual(budget.disposal, speeds[0] - speeds[1], places=6)
        self.assertLess(budget.disposal, 100)

    def test_eccentric_drag(self):
        """
        Tests that the burns that hold an eccentric orbit against drag restore
        its elements, and tend to those of a circular orbit.
        """
        semimajor_axis, eccentricity = 9000e3, 0.25
        altitude = semimajor_axis - EARTH_MEAN_RADIUS
        rates = compute_decay_rates(semimajor_axis, eccentricity, 60, 50, 0.5)
        mean = compute_drag_acceleration(altitude, 60, 50, eccentricity=eccentricity)
        # drag near the perigee is restored by a burn there
        fastest = math.sqrt(EARTH_MU * 1.25 / 0.75 / semimajor_axis)
        burn = -rates[0] * EARTH_MU / (2 * semimajor_axis**2) / fastest
        self.assertAlmostEqual(mean / burn, 1, delta=0.05)
        self.assertGreaterEqual(mean, burn)
        self.assertAlmostEqual(
            compute_drag_delta_v(altitude, 60, 50, 2, eccentricity=eccentricity)
            / (mean * 2 * YEAR),
            1,
            places=9,
        )
        circular = compute_drag_delta_v(500e3, 97, 50, 5)
        nearly = compute_drag_delta_v(500e3, 97, 50, 5, eccentricity=1e-6)
        self.assertAlmostEqual(nearly / circular, 1, places=4)
        for value in (-0.1, 1):
            with self.assertRaisesRegex(ValueError, "eccentricity"):
                compute_drag_delta_v(500e3, 97, 50, 5, eccentricity=value)
        with self.assertRaisesRegex(ValueError, "100 km"):
            compute_drag_acceleration(500e3, 97, 50, eccentricity=0.1)


class TestEccentricEclipses(unittest.TestCase):
    """
    Tests the eclipses of orbits that are not near-circular.
    """

    def test_circular_limit(self):
        """
        Tests that the eclipses and factors of the arrays are those of a
        circular orbit without eccentricity.
        """
        beta = np.arange(0.0, 90, 10)
        eclipses = compute_eccentric_eclipses(
            EARTH_MEAN_RADIUS + 700e3, 0.0, beta, np.linspace(0, 300, len(beta))
        )
        fractions = compute_eclipse_fraction(700e3, beta)
        np.testing.assert_allclose(eclipses.fraction, fractions, atol=1e-4)
        for name in ("horizontal", "rolling"):
            np.testing.assert_allclose(
                getattr(eclipses, name),
                compute_orientation_factor(name, beta, fractions),
                atol=1e-3,
            )

    def test_perigee_direction(self):
        """
        Tests that an eclipse with the sun toward the perigee is much longer
        than one with the sun toward the apogee, as satellites are slow there.
        """
        at_apogee, at_perigee = compute_eccentric_eclipses(
            24400e3, 0.72, np.zeros(2), np.array([0.0, 180.0])
        ).fraction
        self.assertGreater(at_apogee, 4 * at_perigee)

    def test_propagated_sunlight(self):
        """
        Tests that eclipses are within 2 minutes of those of propagated tracks.
        """
        transfer = KeplerianOrbit(
            semimajor_axis=24400e3,
            eccentricity=0.72,
            inclination=7,
            perigee_argument=178,
            right_ascension_ascending_node=100,
            epoch=EPOCH,
        )
        for orbit, day in ((transfer, 60), (transfer, 240), (MOLNIYA, 108)):
            period = orbit.get_orbit_period().total_seconds()
            satellite = Satellite(name="satellite", orbit=orbit)
            is_lit, changes = _find_sunlight(
                satellite, EPOCH + timedelta(days=day), 2 * period
            )
            first = 0 if is_lit else 1
            eclipse = changes[first + 1] - changes[first]
            fraction = compute_life_eclipses(orbit, 1.0, EPOCH).fraction[day]
            self.assertAlmostEqual(fraction * period, eclipse, delta=120)

    def test_longest(self):
        """
        Tests that the longest eclipse of an eccentric orbit is that of its
        year, and that of the sun in every direction is as long.
        """
        for orbit in (MOLNIYA, TUNDRA):
            longest = compute_longest_eclipse_fraction(orbit, 1)
            fractions = compute_life_eclipses(orbit, 1.0, EPOCH).fraction
            self.assertEqual(longest, np.max(fractions))
            sized = size_power_system(POWER_SYSTEM, 100, orbit, 1)
            self.assertAlmostEqual(sized.eclipse_fraction, longest)
            given = POWER_SYSTEM.model_copy(update={"beta_angle": (0, 90)})
            anywhere = size_power_system(given, 100, orbit, 1)
            self.assertGreaterEqual(anywhere.eclipse_fraction, longest - 1e-3)

    def test_normal_sun(self):
        """
        Tests that arrays in the local horizontal plane collect no power with the
        sun normal to an eccentric orbit, as to a circular one.
        """
        normal = compute_eccentric_eclipses(
            26561744, 0.7, np.array([-90.0, 90.0]), np.zeros(2)
        )
        np.testing.assert_array_equal(normal.horizontal, 0)
        np.testing.assert_allclose(normal.rolling, 1)
        np.testing.assert_array_equal(normal.fraction, 0)
        system = POWER_SYSTEM.model_copy(
            update={"orientation_factor": "horizontal", "beta_angle": (0, 90)}
        )
        for orbit in (MOLNIYA, _get_eccentric(8000e3, 0.001, 50)):
            with self.assertRaisesRegex(OrbitError, "no power at a beta angle of 90"):
                size_power_system(system, 100, orbit, 1)

    def test_held_perigee(self):
        """
        Tests that the eclipses of an orbit whose perigee is held are those of its
        perigee as it is, as the node drifts.
        """
        orbit = _get_eccentric(42164172, 0.4, 40)
        drifting = compute_longest_eclipse_fraction(orbit, 15)
        held = compute_longest_eclipse_fraction(orbit, 15, hold_perigee=True)
        self.assertLess(held, 0.85 * drifting)
        sized = size_power_system(POWER_SYSTEM, 100, orbit, 15, hold_perigee=True)
        self.assertAlmostEqual(sized.eclipse_fraction, held)
        # the perigee drifts by nothing at first, and years later
        later = EPOCH + timedelta(days=3650)
        first, last = (
            [
                compute_life_eclipses(orbit, 0.0, start, hold).fraction[0]
                for hold in (False, True)
            ]
            for start in (EPOCH + timedelta(days=75), later)
        )
        self.assertAlmostEqual(first[0], first[1], delta=0.002)
        turned = _get_eccentric(
            42164172, 0.4, 40, 270 + compute_j2_aop_rate(42164172, 40, 0.4) * 3.1536e8
        )
        self.assertAlmostEqual(
            compute_life_eclipses(turned, 0.0, later, True).fraction[0], last[0]
        )

    def test_held_supply(self):
        """
        Tests that the supply of an orbit whose perigee is held is, at any time,
        that of its perigee as it is.
        """
        orbit = _get_eccentric(42164172, 0.4, 40)
        start = EPOCH + timedelta(days=3652)
        node = 40 + compute_j2_raan_rate(42164172, 40, 0.4) * 3652 * 86400
        later = orbit.model_copy(
            update={"right_ascension_ascending_node": node % 360, "epoch": start}
        )
        for orientation in ("horizontal", "rolling"):
            system = POWER_SYSTEM.model_copy(update={"orientation_factor": orientation})
            sized = size_power_system(system, 100, orbit, 15, hold_perigee=True)
            held, drifting = (
                system.get_supply(sized, orbit, start=start, hold_perigee=hold)
                for hold in (True, False)
            )
            expected = system.get_supply(sized, later)
            self.assertAlmostEqual(held.array_power, expected.array_power, places=6)
            self.assertNotAlmostEqual(held.array_power, drifting.array_power, 1)

    def test_unsized_supply(self):
        """
        Tests that a power system without the factor of its arrays' orientation, as
        one sized for a circular orbit, gives no supply in an eccentric one, unless
        its factor is fixed.
        """
        circular = CircularOrbit(altitude=700e3, inclination=60, epoch=EPOCH)
        for orientation in ("horizontal", "rolling"):
            system = POWER_SYSTEM.model_copy(update={"orientation_factor": orientation})
            sized = size_power_system(system, 100, circular, 1)
            self.assertGreater(system.get_supply(sized, circular).array_power, 0)
            with self.assertRaisesRegex(ValueError, "size it again"):
                system.get_supply(sized, MOLNIYA)
        sized = size_power_system(POWER_SYSTEM, 100, circular, 1)
        self.assertGreater(POWER_SYSTEM.get_supply(sized, MOLNIYA).array_power, 0)

    def test_energy_balance(self):
        """
        Tests that the arrays and battery sized for a highly elliptical orbit
        power it through its longest eclipses, and little more.
        """
        satellite = Satellite(name="satellite", orbit=MOLNIYA)
        for orientation in (1.0, "horizontal", "rolling"):
            system = POWER_SYSTEM.model_copy(update={"orientation_factor": orientation})
            sized = size_power_system(system, 100, MOLNIYA, 1)
            eclipses = compute_life_eclipses(MOLNIYA, 1.0, EPOCH)
            start = EPOCH + timedelta(days=int(np.argmax(eclipses.fraction)))
            supply = system.get_supply(sized, MOLNIYA, start=start)
            balance = compute_energy_balance(
                satellite,
                start,
                start + timedelta(days=2),
                supply,
                PowerLoads(idle=100),
            )
            share = balance.summary.iloc[0].min_charge
            self.assertAlmostEqual(share, 0.4, delta=0.03)
            with self.assertRaisesRegex(ValueError, "beta angle"):
                system.get_supply(sized, MOLNIYA, beta_angle=10)


class TestSizeHighSpacecraft(unittest.TestCase):
    """
    Tests the sizing of spacecraft in high orbits.
    """

    SIZING = SpacecraftSizing(
        dry_mass=1000,
        power=1500,
        design_life=10,
        drag_area=20,
        specific_impulse=300,
        power_system=POWER_SYSTEM,
        station_keeping=StationKeeping(),
        disposal=RULE,
    )

    def test_geostationary(self):
        """
        Tests a geostationary satellite injected in a transfer orbit.
        """
        sizing = self.SIZING.model_copy(
            update={
                "injection_altitude": 250e3,
                "injection_apogee_altitude": 35786e3,
                "injection_inclination": 6.0,
            }
        )
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            sized = size_spacecraft(Satellite(name="satellite", orbit=GEO), sizing)
        self.assertTrue(sized.feasible)
        self.assertAlmostEqual(sized.budget.raising, 1491, delta=5)
        self.assertAlmostEqual(sized.budget.station_keeping, 465, delta=30)
        self.assertAlmostEqual(
            sized.propellant_mass,
            compute_propellant_mass(1000, sized.budget.total, 300),
        )

    def test_molniya(self):
        """
        Tests a satellite in a Molniya orbit, which was not sized.
        """
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            sized = size_spacecraft(
                Satellite(name="satellite", orbit=MOLNIYA), self.SIZING
            )
        self.assertTrue(sized.feasible)
        self.assertGreater(sized.budget.station_keeping, 100)
        self.assertGreater(sized.power_system.array_area, 0)

    def test_constellation(self):
        """
        Tests that the members of a constellation are sized for the one that
        needs the most, by its node.
        """
        constellation = WalkerConstellation(
            name="constellation",
            orbit=TUNDRA,
            number_satellites=3,
            number_planes=3,
        )
        sizing = self.SIZING.model_copy(update={"disposal": None})
        members = [
            size_spacecraft(member, sizing)
            for member in constellation.generate_members()
        ]
        sized = size_spacecraft(constellation, sizing)
        needs = [member.budget.station_keeping for member in members]
        self.assertGreater(max(needs), 1.2 * min(needs))
        self.assertAlmostEqual(sized.budget.station_keeping, max(needs))
        for name in ("array_area", "battery_capacity"):
            self.assertAlmostEqual(
                getattr(sized.power_system, name),
                max(getattr(member.power_system, name) for member in members),
            )

    def test_held_perigee(self):
        """
        Tests that the battery is sized for the eclipses of a held perigee only if
        propulsion and station-keeping hold it.
        """
        orbit = _get_eccentric(42164172, 0.4, 40)
        satellite = Satellite(name="satellite", orbit=orbit)
        drifting, held = (
            compute_longest_eclipse_fraction(orbit, 10, hold_perigee=hold)
            for hold in (False, True)
        )
        self.assertLess(held, drifting)
        free = StationKeeping(perigee=False)
        for update, expected in (
            ({}, held),
            ({"station_keeping": free}, drifting),
            ({"station_keeping": None}, drifting),
            ({"specific_impulse": None}, drifting),
        ):
            sizing = self.SIZING.model_copy(update={"disposal": None, **update})
            sized = size_spacecraft(satellite, sizing)
            self.assertAlmostEqual(sized.power_system.eclipse_fraction, expected)

    def test_electric_station_keeping(self):
        """
        Tests that sizing warns that the power of electric thrusters leaves out
        station-keeping, if it takes more velocity than drag.
        """
        electric = {"specific_impulse": 1800, "thruster_efficiency": 0.5}
        satellite = Satellite(name="satellite", orbit=GEO)
        with self.assertWarnsRegex(UserWarning, "leaves out that of its station"):
            size_spacecraft(satellite, self.SIZING.model_copy(update=electric))
        low = CircularOrbit(altitude=400e3, inclination=97, epoch=EPOCH)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            size_spacecraft(satellite, self.SIZING)
            size_spacecraft(
                Satellite(name="satellite", orbit=low),
                self.SIZING.model_copy(update=electric),
            )

    def test_graveyard_propulsion(self):
        """
        Tests that a geosynchronous satellite below its graveyard orbit violates its
        disposal rule without propulsion.
        """
        sizing = self.SIZING.model_copy(update={"specific_impulse": None})
        above = GeosynchronousOrbit(longitude=0, epoch=EPOCH, altitude=35900e3)
        low = DisposalRule(graveyard_raise=50e3)
        for orbit, rule, violations in (
            (GEO, RULE, {"disposal": 1.0}),
            (GEO, DisposalRule(), {}),
            (GEO, None, {}),
            (above, RULE, {"disposal": 1.0}),
            (above, low, {}),
            (MOLNIYA.model_copy(), None, {}),
            (TUNDRA, RULE, {}),
        ):
            sized = size_spacecraft(
                Satellite(name="satellite", orbit=orbit),
                sizing.model_copy(update={"disposal": rule}),
            )
            self.assertEqual(sized.violations, violations)
            self.assertEqual(sized.feasible, not violations)

    def test_mutual_orbiting_group(self):
        """
        Tests that station-keeping, that of the member that needs the most, changes
        no other velocity of a constellation whose members' inclinations differ.
        """
        group = MOGConstellation(
            name="group",
            orbit=CircularOrbit(altitude=550e3, inclination=66, epoch=EPOCH),
            parallel_axis=100e3,
            transverse_axis=100e3,
            number_satellites=6,
        )
        sizing = SpacecraftSizing(
            dry_mass=100,
            power=100,
            design_life=5,
            drag_area=1,
            specific_impulse=200,
            injection_altitude=500e3,
            injection_inclination=66,
            margin=0.1,
        )
        without = size_spacecraft(group, sizing).budget
        budget = size_spacecraft(
            group, sizing.model_copy(update={"station_keeping": StationKeeping()})
        ).budget
        for name in ("raising", "drag", "other"):
            self.assertAlmostEqual(getattr(budget, name), getattr(without, name))
        self.assertAlmostEqual(budget.disposal, without.disposal, delta=0.5)
        self.assertAlmostEqual(
            budget.station_keeping,
            max(
                compute_station_keeping(member.orbit, 5).total
                for member in group.generate_members()
            ),
        )
        self.assertAlmostEqual(budget.margin, 0.1 * (budget.total - budget.margin))
