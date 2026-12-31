"""
Unit tests for the velocity budgets of the tatc.sizing module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
import warnings
from datetime import datetime, timedelta, timezone

from pydantic import ValidationError

from tatc.constants import EARTH_MEAN_RADIUS, EARTH_MU, STANDARD_GRAVITY
from tatc.schemas import CircularOrbit, GeosynchronousOrbit, KeplerianOrbit
from tatc.sizing import (
    DeltaVBudget,
    StationKeepingBudget,
    DisposalRule,
    compute_budget_propellant_mass,
    compute_delta_v_budget,
    compute_disposal_delta_v,
    compute_propellant_mass,
    compute_transfer_delta_v,
)
from tatc.sizing.orbits import compute_lifetime
from tatc.utils import (
    SolarActivityHistory,
    SolarCycle,
    compute_drag_delta_v,
    compute_hohmann_delta_v,
    compute_orbit_lifetime,
)
from tatc.utils.atmosphere import YEAR_S

EPOCH = datetime(2027, 1, 1, tzinfo=timezone.utc)


class TestPropellant(unittest.TestCase):
    """
    Tests the propellant of velocities and the transfers between orbits.
    """

    def test_rocket_equation(self):
        """
        Tests that the propellant doubles the mass at a velocity of the
        specific impulse times standard gravity times ln(2).
        """
        delta_v = 220 * STANDARD_GRAVITY * math.log(2)
        self.assertAlmostEqual(compute_propellant_mass(150, delta_v, 220), 150)
        self.assertEqual(compute_propellant_mass(150, 0, 220), 0)
        # no finite mass gives a velocity far beyond the exhaust velocity
        self.assertEqual(compute_propellant_mass(150, 2e6, 220), math.inf)
        self.assertEqual(compute_propellant_mass(0, 2e6, 220), 0)
        with self.assertRaises(ValueError):
            compute_propellant_mass(150, 10, 0)
        with self.assertRaises(ValueError):
            compute_propellant_mass(-1, 10, 220)

    def test_drag_impulse(self):
        """
        Tests that the propellant of holding an orbit against drag is the
        impulse of the drag (the dry mass times the drag's velocity) over the
        exhaust velocity, which the rocket equation of the same velocity
        overstates by (exp(x) - 1) / x.
        """
        exhaust = 4000 * STANDARD_GRAVITY
        budget = DeltaVBudget(drag=7140.6)
        propellant = compute_budget_propellant_mass(250, budget, 4000)
        self.assertAlmostEqual(propellant, 250 * 7140.6 / exhaust)
        x = propellant / 250
        self.assertAlmostEqual(
            compute_propellant_mass(250, budget.total, 4000) / propellant,
            math.expm1(x) / x,
        )
        # drag far beyond the exhaust velocity takes a finite impulse
        self.assertTrue(
            math.isfinite(
                compute_budget_propellant_mass(250, DeltaVBudget(drag=2e6), 220)
            )
        )

    def test_budget_order(self):
        """
        Tests that disposal takes propellant from the dry mass, and raising
        and other maneuvers with the propellant of drag and disposal aboard.
        """
        self.assertAlmostEqual(
            compute_budget_propellant_mass(160, DeltaVBudget(disposal=50), 220),
            compute_propellant_mass(160, 50, 220),
        )
        self.assertAlmostEqual(
            compute_budget_propellant_mass(160, DeltaVBudget(raising=80), 220),
            compute_propellant_mass(160, 80, 220),
        )
        budget = DeltaVBudget(raising=80, drag=100, disposal=50, other=10)
        before_disposal = 160 + compute_propellant_mass(160, 50, 220)
        before_drag = before_disposal + 160 * 100 / (220 * STANDARD_GRAVITY)
        start = before_drag + compute_propellant_mass(before_drag, 90, 220)
        self.assertAlmostEqual(
            compute_budget_propellant_mass(160, budget, 220), start - 160
        )

    def test_budget_margin(self):
        """
        Tests that the margin scales each part of a budget, and is a maneuver
        at the start of a budget of no other velocity.
        """
        parts = {"raising": 80, "drag": 100, "disposal": 50, "other": 10}
        margined = DeltaVBudget(**parts, margin=0.1 * sum(parts.values()))
        scaled = DeltaVBudget(**{k: 1.1 * v for k, v in parts.items()})
        self.assertAlmostEqual(
            compute_budget_propellant_mass(160, margined, 220),
            compute_budget_propellant_mass(160, scaled, 220),
        )
        self.assertAlmostEqual(
            compute_budget_propellant_mass(160, DeltaVBudget(margin=20), 220),
            compute_propellant_mass(160, 20, 220),
        )

    def test_budget_round_trip(self):
        """
        Tests that budgets are read back from what they write, which has their
        total, and that a total that is not of the parts is an error.
        """
        parts = {"raising": 80.1, "drag": 100.2, "disposal": 50.3, "other": 10.7}
        for budget in (
            DeltaVBudget(**parts, margin=0.1, station_keeping=0.2),
            StationKeepingBudget(inclination=46.1, perigee=0.2, longitude=1.3),
            DeltaVBudget(),
        ):
            kind = type(budget)
            with self.subTest(kind=kind.__name__):
                data = budget.model_dump()
                self.assertEqual(data["total"], budget.total)
                self.assertEqual(kind.model_validate(data), budget)
                self.assertEqual(kind(**data), budget)
                self.assertEqual(
                    kind.model_validate_json(budget.model_dump_json()), budget
                )
                self.assertIs(kind.model_validate(budget), budget)
                for total in (budget.total + 1, "a total", None):
                    with self.assertRaisesRegex(ValidationError, "total"):
                        kind.model_validate({**data, "total": total})
                with self.assertRaisesRegex(ValidationError, "unknown"):
                    kind.model_validate({**data, "unknown": 1})

    def test_budget_limits(self):
        """
        Tests the propellant of budgets that no finite mass gives, of no dry
        mass, and of invalid values.
        """
        for budget in (DeltaVBudget(raising=2e6), DeltaVBudget(disposal=2e6)):
            self.assertEqual(compute_budget_propellant_mass(150, budget, 220), math.inf)
        self.assertEqual(
            compute_budget_propellant_mass(0, DeltaVBudget(raising=2e6, drag=10), 220),
            0,
        )
        self.assertEqual(compute_budget_propellant_mass(150, DeltaVBudget(), 220), 0)
        with self.assertRaises(ValueError):
            compute_budget_propellant_mass(-1, DeltaVBudget(drag=10), 220)
        with self.assertRaises(ValueError):
            compute_budget_propellant_mass(150, DeltaVBudget(drag=10), 0)

    def test_hohmann_transfer(self):
        """
        Tests that a Hohmann transfer from low Earth orbit (300 km) to
        geostationary orbit takes about 3.9 km/s, either way, and none
        between equal orbits.
        """
        low, geostationary = EARTH_MEAN_RADIUS + 300e3, 42164e3
        self.assertAlmostEqual(
            compute_hohmann_delta_v(low, geostationary), 3.9e3, delta=30
        )
        self.assertAlmostEqual(
            compute_hohmann_delta_v(low, geostationary),
            compute_hohmann_delta_v(geostationary, low),
        )
        self.assertEqual(compute_hohmann_delta_v(low, low), 0)


class TestTransfer(unittest.TestCase):
    """
    Unit tests for the velocity of transfers between circular orbits.
    """

    def test_transfer(self):
        """A Hohmann transfer between the altitudes, then a change of
        inclination at the higher one, by its circular velocity."""
        low, high = EARTH_MEAN_RADIUS + 500e3, EARTH_MEAN_RADIUS + 550e3
        # the two burns of the transfer, by the vis-viva equation
        transfer = 2 / (low + high)
        burns = math.sqrt(EARTH_MU / low) * (math.sqrt(high * transfer) - 1) + (
            math.sqrt(EARTH_MU / high) * (1 - math.sqrt(low * transfer))
        )
        self.assertAlmostEqual(compute_transfer_delta_v(500e3, 550e3), burns)
        self.assertAlmostEqual(compute_transfer_delta_v(550e3, 500e3), burns)
        plane = 2 * math.sqrt(EARTH_MU / high) * math.sin(math.radians(2) / 2)
        self.assertAlmostEqual(
            compute_transfer_delta_v(500e3, 550e3, inclination_change=-2),
            burns + plane,
        )
        self.assertAlmostEqual(compute_transfer_delta_v(500e3, 500e3), 0.0)
        with self.assertRaises(ValueError):
            compute_transfer_delta_v(-1.0, 500e3)


class TestDisposal(unittest.TestCase):
    """
    Tests the velocity to dispose of spacecraft.
    """

    def test_natural_disposal(self):
        """
        Tests that orbits that drag brings down within the limit need no
        velocity, and that a stricter limit needs some.
        """
        self.assertEqual(compute_disposal_delta_v(500e3, 98, 100), 0)
        self.assertGreater(
            compute_disposal_delta_v(500e3, 98, 100, rule=DisposalRule(limit=2)), 0
        )

    def test_disposal_by_perigee(self):
        """
        Tests that a budget disposes of an orbit whose perigee is in the
        protected region, even if its mean altitude is above it.
        """
        rule = DisposalRule(perigee_altitude=50e3)

        def orbit(altitude):
            return KeplerianOrbit(
                semimajor_axis=EARTH_MEAN_RADIUS + altitude,
                eccentricity=0.005,
                inclination=98,
                right_ascension_ascending_node=0,
                perigee_argument=0,
                true_anomaly=0,
                epoch=EPOCH,
            )

        # perigees of about 1968 km and 2088 km
        inside = compute_delta_v_budget(orbit(2010e3), 100, 5, disposal=rule)
        self.assertGreater(inside.disposal, 0)
        with self.assertWarnsRegex(UserWarning, "disposal, which"):
            above = compute_delta_v_budget(orbit(2130e3), 100, 5, disposal=rule)
        self.assertEqual(above.disposal, 0)

    def test_above_low_earth_orbit(self):
        """
        Tests that the budget of a geosynchronous orbit warns that it leaves
        out station-keeping and disposal, unless their velocity is given or it
        has no disposal.
        """
        orbit = GeosynchronousOrbit(longitude=-75, epoch=EPOCH)
        with self.assertWarnsRegex(UserWarning, "station-keeping"):
            budget = compute_delta_v_budget(orbit, 30, 15)
        self.assertEqual(budget.total, 0)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.assertEqual(
                compute_delta_v_budget(orbit, 30, 15, other=750).total, 750
            )
            compute_delta_v_budget(orbit, 30, 15, disposal=None)

    def test_lowered_perigee(self):
        """
        Tests that the perigee lowered by the velocity brings the orbit down
        within the limit, and that a perigee 2 km higher does not.
        """
        rule = DisposalRule(limit=10)
        altitude = 700e3
        delta_v = compute_disposal_delta_v(altitude, 98, 100, rule=rule)
        radius = EARTH_MEAN_RADIUS + altitude
        speed = math.sqrt(EARTH_MU / radius) - delta_v
        # the perigee of the ellipse whose apogee speed is reduced by delta_v
        a = 1 / (2 / radius - speed**2 / EARTH_MU)
        perigee_radius = 2 * a - radius

        def lifetime(perigee_radius):
            return compute_orbit_lifetime(
                (radius + perigee_radius) / 2,
                (radius - perigee_radius) / (radius + perigee_radius),
                98,
                100,
                horizon=20,
            )

        self.assertLessEqual(lifetime(perigee_radius), rule.limit)
        self.assertGreater(lifetime(perigee_radius + 2e3), rule.limit)

    def test_shared_lifetimes(self):
        """
        Tests that lifetimes shared by spacecraft of every ballistic
        coefficient are those computed for each, for any horizon.
        """
        radius = EARTH_MEAN_RADIUS + 600e3
        for coefficient in (5.0, 72.7, 900.0):
            for eccentricity in (0, 0.02):
                orbit = (radius, eccentricity, 97, coefficient)
                expected = compute_orbit_lifetime(*orbit, horizon=1000)
                options = {"activity": "moderate", "start": None}
                self.assertAlmostEqual(
                    compute_lifetime(*orbit, **options, horizon=1000) / expected, 1
                )
                self.assertEqual(
                    compute_lifetime(*orbit, **options, horizon=expected / 2), math.inf
                )
        with self.assertRaisesRegex(ValueError, "ballistic"):
            compute_lifetime(radius, 0, 97, 0, **options, horizon=25)

    def test_naive_start(self):
        """
        Tests that a naive start is in UTC (deprecated).
        """
        orbit = CircularOrbit(altitude=700e3, inclination=97, epoch=EPOCH)
        naive, aware = datetime(2030, 1, 1), datetime(2030, 1, 1, tzinfo=timezone.utc)
        options = {"activity": SolarCycle(), "rule": DisposalRule(limit=5)}
        with self.assertWarnsRegex(DeprecationWarning, "naive"):
            disposal = compute_disposal_delta_v(700e3, 97, 70, start=naive, **options)
        self.assertEqual(
            disposal, compute_disposal_delta_v(700e3, 97, 70, start=aware, **options)
        )
        with self.assertWarnsRegex(DeprecationWarning, "naive"):
            budget = compute_delta_v_budget(orbit, 70, 5, start=naive)
        self.assertEqual(budget, compute_delta_v_budget(orbit, 70, 5, start=aware))

    def test_controlled_reentry(self):
        """
        Tests that a controlled reentry lowers the perigee to its altitude,
        and that orbits above the protected region are not disposed of.
        """
        rule = DisposalRule(perigee_altitude=50e3)
        radius = EARTH_MEAN_RADIUS + 700e3
        perigee_radius = EARTH_MEAN_RADIUS + 50e3
        expected = math.sqrt(EARTH_MU / radius) - math.sqrt(
            EARTH_MU * (2 / radius - 2 / (radius + perigee_radius))
        )
        self.assertAlmostEqual(
            compute_disposal_delta_v(700e3, 98, 100, rule=rule), expected
        )
        self.assertEqual(compute_disposal_delta_v(2500e3, 98, 100, rule=rule), 0)
        self.assertEqual(compute_disposal_delta_v(2500e3, 98, 100), 0)
        with self.assertRaises(ValidationError):
            DisposalRule(limit=0)


class TestDeltaVBudget(unittest.TestCase):
    """
    Tests the velocity budgets of orbits.
    """

    def test_parts(self):
        """
        Tests the parts of a budget and its total.
        """
        orbit = CircularOrbit(altitude=450e3, inclination=51.6, epoch=EPOCH)
        budget = compute_delta_v_budget(
            orbit, 100, 5, injection_altitude=300e3, other=10, margin=0.1
        )
        self.assertAlmostEqual(
            budget.raising,
            compute_hohmann_delta_v(
                EARTH_MEAN_RADIUS + 300e3, EARTH_MEAN_RADIUS + 450e3
            ),
        )
        self.assertAlmostEqual(budget.drag, compute_drag_delta_v(450e3, 51.6, 100, 5))
        self.assertEqual(budget.disposal, 0)
        self.assertEqual(budget.other, 10)
        self.assertAlmostEqual(
            budget.margin, 0.1 * (budget.raising + budget.drag + budget.other)
        )
        self.assertAlmostEqual(budget.total, 1.1 * (budget.raising + budget.drag + 10))
        self.assertIn("total", budget.model_dump())

    def test_disposal_under_history(self):
        """
        Tests that the disposal under a history of solar activity depends on
        its start, which a constant activity ignores.
        """
        days = [EPOCH + timedelta(days=k) for k in range(2)]
        history = SolarActivityHistory(times=days, indices=[0.5, 0.5], then="moderate")
        self.assertAlmostEqual(
            compute_disposal_delta_v(750e3, 98, 100, activity=history, start=EPOCH),
            compute_disposal_delta_v(750e3, 98, 100, activity="moderate"),
        )
        with self.assertRaises(ValueError):
            compute_disposal_delta_v(750e3, 98, 100, activity=history)

    def test_disposal_after_life(self):
        """
        Tests that the disposal is that at the end of the life, under a solar
        cycle, and none without a rule.
        """
        cycle = SolarCycle()
        orbit = CircularOrbit(altitude=750e3, inclination=98, epoch=EPOCH)
        budget = compute_delta_v_budget(orbit, 100, 3, activity=cycle)
        self.assertAlmostEqual(
            budget.disposal,
            compute_disposal_delta_v(
                750e3,
                98,
                100,
                activity=cycle,
                start=EPOCH + timedelta(seconds=3 * YEAR_S),
            ),
        )
        self.assertGreater(budget.disposal, 0)
        self.assertEqual(
            compute_delta_v_budget(orbit, 100, 3, disposal=None).disposal, 0
        )

    def test_invalid_orbits(self):
        """
        Tests that budgets require non-negative values.
        """
        circular = CircularOrbit(altitude=500e3, inclination=60, epoch=EPOCH)
        with self.assertRaises(ValueError):
            compute_delta_v_budget(circular, 100, -1)
        with self.assertRaisesRegex(ValueError, "injection"):
            compute_delta_v_budget(circular, 100, 5, injection_altitude=-1)
        with self.assertRaises(ValidationError):
            DeltaVBudget(drag=-1)
