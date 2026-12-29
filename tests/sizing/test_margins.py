"""
Unit tests for the margins and loads by activity of the tatc.sizing module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
from pydantic import ValidationError

from tatc.analysis import compute_energy_balance
from tatc.schemas import (
    CircularOrbit,
    Instrument,
    InstrumentResources,
    PowerLoads,
    Satellite,
    SpacecraftResources,
)
from tatc.sizing import (
    DutyCycles,
    OrbitError,
    PowerSystem,
    SpacecraftSizing,
    compute_beta_angle_range,
    compute_budget_propellant_mass,
    compute_eclipse_fraction,
    size_power_system,
    size_spacecraft,
)

EPOCH = datetime(2027, 1, 1, tzinfo=timezone.utc)
ORBIT = CircularOrbit(mean_altitude=550e3, inclination=30, epoch=EPOCH)
POWER_SYSTEM = PowerSystem(
    efficiency=0.3,
    specific_power=80,
    specific_energy=150,
    depth_of_discharge=0.3,
    distribution_specific_mass=0.01,
)
BASE = {
    "payload_mass_fraction": 0.25,
    "design_life": 5,
    "drag_area": 1,
    "specific_impulse": 220,
}
FRACTIONS = BASE | {"payload_power_fraction": 0.4}
LOADS = BASE | {
    "loads": PowerLoads(idle=50, slewing=15, transmitting=40),
    "duty": DutyCycles(imaging=(0.5, 0), slewing=0.1, transmitting=(0.1, 0.2)),
}


def _satellite(resources=None, orbit=ORBIT, power=60):
    imager = Instrument(
        name="imager",
        field_of_regard=30,
        resources=InstrumentResources(mass=40, power=power),
    )
    return Satellite(name="S", orbit=orbit, instruments=[imager], resources=resources)


def _size(sizing, satellite=None, **options):
    return size_spacecraft(
        satellite or _satellite(), SpacecraftSizing(**sizing | options)
    )


class TestMassMargins(unittest.TestCase):
    """
    Unit tests for the growth allowance and margin of the mass.
    """

    def test_margins(self):
        """
        Tests that the growth and then the margin multiply the estimate, and
        that the propellant is that of the mass with them.
        """
        sized = _size(FRACTIONS, mass_growth=0.1, mass_margin=0.2, margin=0.05)
        budget = sized.mass_budget
        self.assertAlmostEqual(budget.estimate, 160)
        self.assertAlmostEqual(budget.predicted, 176)
        self.assertAlmostEqual(sized.resources.dry_mass, 211.2)
        self.assertAlmostEqual(sized.ballistic_coefficient, 211.2 / 2.2)
        self.assertAlmostEqual(
            sized.propellant_mass,
            compute_budget_propellant_mass(211.2, sized.budget, 220),
        )
        self.assertAlmostEqual(budget.wet, sized.resources.launch_mass)

    def test_hardware(self):
        """
        Tests that the parts of the hardware are in the estimate, including the
        tanks of the propellant of the mass with margins.
        """
        sized = _size(
            FRACTIONS,
            specific_impulse=1500,
            thruster_efficiency=0.5,
            thruster_specific_mass=0.005,
            tank_fraction=0.3,
            activity="high",
            power_system=POWER_SYSTEM,
            mass_growth=0.2,
            mass_margin=0.2,
        )
        budget = sized.mass_budget
        self.assertAlmostEqual(budget.power_system, sized.power_system.mass)
        self.assertAlmostEqual(budget.thrusters, 0.005 * sized.propulsion_power)
        self.assertAlmostEqual(budget.tanks, 0.3 * sized.propellant_mass)
        self.assertGreater(budget.tanks, 0)
        self.assertAlmostEqual(budget.dry, 1.44 * budget.estimate)
        self.assertAlmostEqual(
            sized.propellant_mass,
            compute_budget_propellant_mass(budget.dry, sized.budget, 1500),
        )

    def test_given_mass(self):
        """
        Tests that margins add to an estimate of the sizing, but not to the
        spacecraft's own dry mass, with a warning.
        """
        given = {"dry_mass": 100, "payload_mass_fraction": None}
        margins = {"mass_growth": 0.2, "mass_margin": 0.1}
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            sized = _size(FRACTIONS | given, **margins)
        self.assertAlmostEqual(sized.resources.dry_mass, 132)
        satellite = _satellite(SpacecraftResources(dry_mass=100))
        with self.assertWarnsRegex(UserWarning, "own resources"):
            sized = _size(FRACTIONS, satellite, **margins)
        self.assertEqual(sized.resources.dry_mass, 100)
        self.assertEqual(sized.mass_budget.growth, 0)

    def test_launch_mass(self):
        """
        Tests that margins count against a given launch mass.
        """
        satellite = _satellite(SpacecraftResources(launch_mass=180))
        self.assertTrue(_size(FRACTIONS, satellite).feasible)
        sized = _size(FRACTIONS, satellite, mass_margin=0.2)
        self.assertAlmostEqual(sized.violations["mass"], 192 / 180 - 1)

    def test_unbounded_tanks(self):
        """
        Tests that tanks that converge without margins may not with them.
        """
        options = {"other_delta_v": 2000, "tank_fraction": 0.5}
        self.assertGreater(_size(FRACTIONS, **options).mass_budget.tanks, 0)
        with self.assertRaisesRegex(OrbitError, "tanks"):
            _size(FRACTIONS, **options, mass_growth=0.5, mass_margin=0.5)

    def test_table(self):
        """
        Tests that the parts of the table sum to its totals.
        """
        table = _size(
            FRACTIONS, mass_growth=0.1, mass_margin=0.2, power_system=POWER_SYSTEM
        ).mass_budget.to_frame()
        mass = table["mass"]
        parts = ["spacecraft", "power system", "thrusters", "tanks"]
        self.assertAlmostEqual(mass[parts].sum(), mass["estimated dry mass"])
        parts += ["growth allowance", "margin"]
        self.assertAlmostEqual(mass[parts].sum(), mass["dry mass"])
        self.assertAlmostEqual(mass[[*parts, "propellant"]].sum(), mass["wet mass"])
        self.assertEqual(table["fraction"]["wet mass"], 1)


class TestLoads(unittest.TestCase):
    """
    Unit tests for the margin of the loads, and loads by activity.
    """

    def test_margin(self):
        """
        Tests that the margin adds to a sized or assumed power, and that the
        power system is sized for it.
        """
        for power in ({}, {"payload_power_fraction": None, "power": 150}):
            sizing = FRACTIONS | power | {"power_system": POWER_SYSTEM}
            sized, bare = _size(sizing, load_margin=0.2), _size(sizing)
            self.assertAlmostEqual(sized.resources.power, 180)
            self.assertAlmostEqual(sized.power_system.load, 180)
            self.assertAlmostEqual(
                sized.power_system.array_area, 1.2 * bare.power_system.array_area
            )
            self.assertTrue(sized.feasible)

    def test_own_power(self):
        """
        Tests that the spacecraft's own power is as it is, and must cover its
        loads with their margin.
        """
        satellite = _satellite(SpacecraftResources(power=70))
        sizing = FRACTIONS | {"power_system": POWER_SYSTEM}
        self.assertTrue(_size(sizing, satellite, load_margin=0.1).feasible)
        sized = _size(sizing, satellite, load_margin=0.2)
        self.assertEqual(sized.resources.power, 70)
        self.assertAlmostEqual(sized.power_system.load, 70)
        self.assertAlmostEqual(sized.violations["power"], 72 / 70 - 1)

    def test_by_activity(self):
        """
        Tests the mean loads in daylight and in eclipse, and the arrays and
        battery that give them.
        """
        sized = _size(LOADS, power_system=POWER_SYSTEM, load_margin=0.2)
        daylight = 1.2 * (50 + 0.5 * 60 + 0.1 * 15 + 0.1 * 40)
        eclipse = 1.2 * (50 + 0.1 * 15 + 0.2 * 40)
        self.assertAlmostEqual(sized.resources.power, 1.2 * (50 + 60 + 15 + 40))
        system = sized.power_system
        self.assertAlmostEqual(system.load, daylight)
        self.assertAlmostEqual(system.eclipse_load, eclipse)
        # (Wertz and Larson, eq. 11-5, 11-6, and 11-8)
        fraction = compute_eclipse_fraction(550e3, system.beta_angle)
        array_power = eclipse * fraction / 0.65 / (1 - fraction) + daylight / 0.85
        self.assertAlmostEqual(system.array_area, array_power / (1361 * 0.3))
        hours = ORBIT.get_orbit_period().total_seconds() / 3600
        self.assertAlmostEqual(
            system.battery_capacity,
            eclipse * system.eclipse_fraction * hours / (0.3 * 0.9),
        )
        # regulation and distribution pass every load on at once
        self.assertAlmostEqual(system.distribution_mass, 0.01 * 1.2 * 165)

    def test_constant_loads(self):
        """
        Tests that loads that are always on are those of a constant power.
        """
        loads = PowerLoads(idle=50, imaging=30, transmitting=20)
        sized = _size(
            BASE,
            loads=loads,
            duty=DutyCycles(imaging=1, transmitting=(1, 1)),
            power_system=POWER_SYSTEM,
        )
        constant = _size(BASE, power=100, power_system=POWER_SYSTEM)
        for name, value in constant.power_system.model_dump().items():
            self.assertAlmostEqual(getattr(sized.power_system, name), value)

    def test_worst_beta_angle(self):
        """
        Tests that the arrays are sized where they need the most area for the
        loads: for fixed arrays, a load in eclipse needs less at a greater beta
        angle, with a shorter eclipse.
        """
        system = POWER_SYSTEM.model_copy(update={"orientation_factor": "horizontal"})
        angles = np.linspace(0, 53, 213)
        fractions = compute_eclipse_fraction(550e3, angles)
        found = []
        for daylight, eclipse in ((10, 100), (100, 100), (100, 10)):
            sized = size_power_system(
                system.model_copy(update={"beta_angle": (0, 53)}),
                daylight,
                ORBIT,
                5,
                eclipse_load=eclipse,
            )
            areas = (
                system.get_array_power(daylight, fractions, eclipse)
                / system.get_orientation_factor(angles, fractions)
                / (1361 * 0.3)
            )
            self.assertAlmostEqual(sized.array_area, np.max(areas))
            found.append(sized.beta_angle)
        self.assertLessEqual(found[0], found[1])
        self.assertLess(found[0], found[2])

    def test_thrusters(self):
        """
        Tests that the loads include the thrusters that hold the drag of the
        arrays, which grow with the loads and their margin.
        """
        sized = _size(
            LOADS,
            _satellite(orbit=CircularOrbit(mean_altitude=300e3, epoch=EPOCH)),
            specific_impulse=1500,
            thruster_efficiency=0.5,
            load_margin=0.2,
            power_system=POWER_SYSTEM.model_copy(update={"drag_coefficient": 0.1}),
        )
        table = sized.power_budget.to_frame()
        self.assertAlmostEqual(table["daylight"]["propulsion"], sized.propulsion_power)
        self.assertGreater(sized.propulsion_power, 10)
        self.assertAlmostEqual(table["peak"]["total"], sized.resources.power)
        self.assertAlmostEqual(table["daylight"]["total"], sized.power_system.load)
        self.assertAlmostEqual(
            table["eclipse"]["total"], sized.power_system.eclipse_load
        )
        self.assertAlmostEqual(
            sized.power_system.distribution_mass, 0.01 * table["peak"]["total"]
        )
        parts = table.drop(index="total").sum()
        pd.testing.assert_series_equal(parts, table.loc["total"], check_names=False)

    def test_size_again(self):
        """
        Tests that a spacecraft sized again with its sized resources is the same.
        """
        electric = {
            "specific_impulse": 1500,
            "thruster_efficiency": 0.5,
            "power_system": POWER_SYSTEM.model_copy(update={"drag_coefficient": 0.1}),
        }
        margins = {"mass_growth": 0.2, "mass_margin": 0.2, "load_margin": 0.2}
        for sizing in (FRACTIONS, LOADS, FRACTIONS | electric, LOADS | electric):
            first = _size(sizing, **margins)
            with self.assertWarns(UserWarning):
                again = _size(sizing, _satellite(first.resources), **margins)
            self.assertTrue(again.feasible)
            self.assertEqual(again.resources.dry_mass, first.resources.dry_mass)
            self.assertEqual(again.resources.power, first.resources.power)
            if first.power_system is not None:
                self.assertAlmostEqual(
                    again.power_system.array_area, first.power_system.array_area
                )

    def test_size_again_ballistic_coefficient(self):
        """
        Tests that a spacecraft sized again by a ballistic coefficient, which is
        that of its mass before the hardware, growth, and margin, has the same
        drag, whether or not its resources give a drag coefficient.
        """
        margins = {"mass_growth": 0.2, "mass_margin": 0.2, "load_margin": 0.2}
        by_drag = {"drag_area": None, "ballistic_coefficient": 60}
        electric = {
            "specific_impulse": 1500,
            "thruster_efficiency": 0.5,
            "power_system": POWER_SYSTEM.model_copy(update={"drag_coefficient": 0.1}),
        }
        passive = {"specific_impulse": None, "disposal": None}
        for options in ({}, electric, passive):
            for resources in (None, SpacecraftResources(drag_coefficient=2.5)):
                sizing = FRACTIONS | by_drag | options
                first = _size(sizing, _satellite(resources), **margins)
                coefficient = 2.2 if resources is None else 2.5
                self.assertAlmostEqual(
                    first.resources.drag_area, 160 / 60 / coefficient
                )
                with self.assertWarns(UserWarning):
                    again = _size(sizing, _satellite(first.resources), **margins)
                self.assertEqual(again.violations, first.violations)
                self.assertEqual(again.resources, first.resources)
                for name in ("ballistic_coefficient", "lifetime", "propellant_mass"):
                    self.assertAlmostEqual(getattr(again, name), getattr(first, name))

    def test_energy_balance(self):
        """
        Tests that the sized power system powers its loads through each eclipse
        to its depth of discharge, and no further.
        """
        loads = PowerLoads(idle=50, transmitting=40)
        satellite = _satellite()
        end = EPOCH + timedelta(hours=8)
        # at the beta angle of the period
        beta = compute_beta_angle_range(ORBIT, 1e-3, EPOCH)[0]
        sizing = SpacecraftSizing(
            **BASE,
            loads=loads,
            duty=DutyCycles(imaging=0, transmitting=0.25),
            power_system=POWER_SYSTEM.model_copy(update={"beta_angle": beta}),
        )
        sized = size_spacecraft(satellite, sizing)
        supply = sizing.power_system.get_supply(sized.power_system, ORBIT)
        starts = pd.date_range(EPOCH, end, freq="60s", inclusive="left")
        links = pd.DataFrame(
            {"satellite": "S", "start": starts, "end": starts + timedelta(seconds=15)}
        )
        balance = compute_energy_balance(
            satellite, EPOCH, end, supply, loads, links=links
        )
        summary = balance.summary.iloc[0]
        self.assertAlmostEqual(summary["min_charge"], 0.7, delta=0.005)

    def test_several_instruments(self):
        """
        Tests that an imaging load is that of each instrument, as in the energy
        balance, and that the power margin counts all of the loads.
        """
        satellite = _satellite(SpacecraftResources(power=400))
        instrument = satellite.instruments[0]
        other = instrument.model_copy(update={"name": "other"})
        satellite = satellite.model_copy(update={"instruments": [instrument, other]})
        for imaging, expected in ((None, 120), (30, 60)):
            loads = PowerLoads(idle=50, imaging=imaging)
            sized = _size(
                BASE,
                satellite,
                loads=loads,
                duty=DutyCycles(imaging=0.5),
                load_margin=0.2,
            )
            table = sized.power_budget.to_frame()
            self.assertAlmostEqual(table["peak"]["imaging"], expected)
            self.assertAlmostEqual(sized.power_margin, 1 - (50 + expected) / 400)

    def test_invalid(self):
        """
        Tests that loads and duty cycles that do not go together are rejected.
        """
        loads = PowerLoads(idle=50, transmitting=40)
        for options in (
            {"loads": loads},
            {"duty": DutyCycles()},
            {"loads": loads, "duty": DutyCycles(), "power": 100},
            {"loads": loads, "duty": DutyCycles(), "payload_power_fraction": 0.5},
        ):
            with self.assertRaises(ValidationError):
                SpacecraftSizing(**BASE, **options)
        for message, options in (
            ("imaging", {"loads": loads, "duty": DutyCycles(transmitting=0.1)}),
            ("transmitting", {"loads": loads, "duty": DutyCycles(imaging=0.1)}),
            (
                "needs its load",
                {
                    "loads": PowerLoads(idle=50),
                    "duty": DutyCycles(imaging=0, transmitting=0.1),
                },
            ),
        ):
            with self.assertRaisesRegex(ValueError, message):
                _size(BASE, **options)
        # also of a copy, which is not validated
        copy = SpacecraftSizing(**BASE).model_copy(update={"loads": loads})
        with self.assertRaisesRegex(ValueError, "duty cycle"):
            size_spacecraft(_satellite(), copy)
        for duty in (1.1, -0.1, (0.5, 2)):
            with self.assertRaises(ValidationError):
                DutyCycles(imaging=duty)
        with self.assertRaisesRegex(ValueError, "negative"):
            size_power_system(POWER_SYSTEM, 10, ORBIT, 5, eclipse_load=-1)
