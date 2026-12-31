"""
Unit tests for the sizing of spacecraft of the tatc.sizing module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, time, timedelta, timezone

from pydantic import ValidationError

from tatc.constants import EARTH_MEAN_RADIUS, STANDARD_GRAVITY
from tatc.schemas import (
    CircularOrbit,
    Instrument,
    InstrumentResources,
    KeplerianOrbit,
    Satellite,
    SpacecraftResources,
    SunSynchronousOrbit,
    WalkerConstellation,
)
from tatc.sizing import (
    DebrisFlux,
    DisposalRule,
    OrbitError,
    PowerSystem,
    SizedSpacecraft,
    SpacecraftSizing,
    compute_budget_propellant_mass,
    compute_collision_probability,
    compute_delta_v_budget,
    compute_eclipse_fraction,
    compute_fragment_count,
    compute_longest_eclipse_fraction,
    size_power_system,
    size_spacecraft,
)
from tatc.sizing.power import get_worst_case
from tatc.utils import (
    SolarActivityHistory,
    SolarCycle,
    compute_drag_acceleration,
    compute_orbit_lifetime,
)

EPOCH = datetime(2027, 1, 1, tzinfo=timezone.utc)
PAYLOAD = Instrument(
    name="imager", field_of_regard=30, resources=InstrumentResources(mass=40, power=60)
)
SIZING = SpacecraftSizing(
    payload_mass_fraction=0.25,
    payload_power_fraction=0.4,
    design_life=5,
    drag_area=1,
    specific_impulse=220,
)


def get_satellite(altitude, resources=None, instruments=(PAYLOAD,)):
    """
    Gets a satellite in a circular orbit at an altitude (meters).
    """
    return Satellite(
        name="satellite",
        orbit=CircularOrbit(altitude=altitude, inclination=97, epoch=EPOCH),
        instruments=list(instruments),
        resources=resources,
    )


class TestSizeSpacecraft(unittest.TestCase):
    """
    Tests the sizing of spacecraft.
    """

    def test_sized_by_payload(self):
        """
        Tests that the dry mass and power are sized by the payload's
        fractions, and the launch mass by the propellant of the budget.
        """
        satellite = get_satellite(500e3)
        sized = size_spacecraft(satellite, SIZING)
        self.assertAlmostEqual(sized.resources.dry_mass, 160)
        self.assertAlmostEqual(sized.resources.power, 150)
        self.assertAlmostEqual(sized.power_margin, 0.6)
        self.assertAlmostEqual(sized.ballistic_coefficient, 160 / 2.2)
        budget = compute_delta_v_budget(satellite.orbit, 160 / 2.2, 5)
        self.assertEqual(sized.budget, budget)
        self.assertAlmostEqual(
            sized.propellant_mass, compute_budget_propellant_mass(160, budget, 220)
        )
        self.assertAlmostEqual(sized.resources.launch_mass, 160 + sized.propellant_mass)
        self.assertEqual(sized.resources.design_life, 5)
        self.assertTrue(sized.feasible)
        # it is read back, with its budgets, from what it writes
        for copy in (
            SizedSpacecraft.model_validate(sized.model_dump()),
            SizedSpacecraft.model_validate_json(sized.model_dump_json()),
        ):
            self.assertEqual(copy, sized)

    def test_resources_take_precedence(self):
        """
        Tests that the spacecraft's own resources take precedence over the
        sizing, and an explicit design life over both.
        """
        resources = SpacecraftResources(
            dry_mass=300, launch_mass=400, power=500, design_life=7, drag_area=2
        )
        sized = size_spacecraft(get_satellite(500e3, resources), SIZING)
        self.assertEqual(sized.resources.dry_mass, 300)
        self.assertEqual(sized.resources.launch_mass, 400)
        self.assertEqual(sized.resources.power, 500)
        self.assertEqual(sized.resources.design_life, 7)
        self.assertAlmostEqual(sized.ballistic_coefficient, 300 / (2.2 * 2))
        self.assertEqual(
            size_spacecraft(
                get_satellite(500e3, resources), SIZING, design_life=3
            ).resources.design_life,
            3,
        )

    def test_missing_values(self):
        """
        Tests that sizing without a dry mass, design life, or drag raises
        errors.
        """
        with self.assertRaises(ValueError):
            size_spacecraft(get_satellite(500e3), SpacecraftSizing(design_life=5))
        with self.assertRaises(ValueError):
            size_spacecraft(
                get_satellite(
                    500e3, instruments=[Instrument(name="x", field_of_regard=30)]
                ),
                SIZING,
            )
        with self.assertRaises(ValueError):
            size_spacecraft(
                get_satellite(500e3), SIZING.model_copy(update={"design_life": None})
            )
        with self.assertRaises(ValueError):
            size_spacecraft(
                get_satellite(500e3), SIZING.model_copy(update={"drag_area": None})
            )
        with self.assertRaises(ValidationError):
            SpacecraftSizing(drag_area=1, ballistic_coefficient=50)
        for activity in (1.5, -0.2):
            with self.assertRaises(ValidationError):
                SpacecraftSizing(activity=activity)
        # a history that ends without an activity after it
        days = (EPOCH, EPOCH + timedelta(days=1))
        with self.assertRaises(ValidationError):
            SpacecraftSizing(activity=SolarActivityHistory(times=days, indices=(0, 0)))

    def test_ballistic_coefficient(self):
        """
        Tests that a ballistic coefficient may be given in place of a drag
        area.
        """
        sizing = SIZING.model_copy(
            update={"drag_area": None, "ballistic_coefficient": 50.0}
        )
        self.assertEqual(
            size_spacecraft(get_satellite(500e3), sizing).ballistic_coefficient, 50
        )

    def test_altitude_window_without_propulsion(self):
        """
        Tests that without propulsion an orbit must last the design life and
        come down within the disposal limit after it.
        """
        sizing = SIZING.model_copy(update={"specific_impulse": None})
        low = size_spacecraft(get_satellite(400e3), sizing)
        lifetime = compute_orbit_lifetime(
            get_satellite(400e3).orbit.get_semimajor_axis(),
            0,
            97,
            low.ballistic_coefficient,
        )
        self.assertAlmostEqual(low.lifetime, lifetime)
        self.assertAlmostEqual(low.violations["decay"], (5 - lifetime) / 5)
        self.assertIsNone(low.budget)
        self.assertEqual(low.propellant_mass, 0)
        self.assertEqual(low.resources.launch_mass, low.resources.dry_mass)
        self.assertTrue(size_spacecraft(get_satellite(600e3), sizing).feasible)
        high = size_spacecraft(get_satellite(700e3), sizing)
        self.assertLess(high.lifetime, 200)
        self.assertAlmostEqual(
            high.violations["disposal"], (high.lifetime - 5 - 25) / 25
        )
        # beyond the horizon of lifetimes, the excess of the horizon
        self.assertAlmostEqual(
            size_spacecraft(get_satellite(900e3), sizing).violations["disposal"],
            (200 - 5 - 25) / 25,
        )
        controlled = sizing.model_copy(
            update={"disposal": DisposalRule(perigee_altitude=50e3)}
        )
        self.assertEqual(
            size_spacecraft(get_satellite(600e3), controlled).violations,
            {"disposal": 1.0},
        )
        self.assertTrue(
            size_spacecraft(
                get_satellite(800e3), sizing.model_copy(update={"disposal": None})
            ).feasible
        )

    def test_propellant_and_power_violations(self):
        """
        Tests that a launch mass that does not hold the propellant of the
        budget, and a payload that uses more than the power, are violations.
        """
        resources = SpacecraftResources(dry_mass=160, launch_mass=161, power=50)
        sized = size_spacecraft(get_satellite(400e3, resources), SIZING)
        self.assertGreater(sized.propellant_mass, 1)
        self.assertAlmostEqual(
            sized.violations["propellant"],
            (sized.propellant_mass - 1) / sized.propellant_mass,
        )
        self.assertAlmostEqual(sized.violations["power"], 60 / 50 - 1)
        self.assertFalse(sized.feasible)

    def test_mass_violation(self):
        """
        Tests that a sized dry mass that exceeds the given launch mass is a
        violation, with and without propulsion, rather than an error.
        """
        resources = SpacecraftResources(launch_mass=100)
        for sizing in (SIZING, SIZING.model_copy(update={"specific_impulse": None})):
            sized = size_spacecraft(get_satellite(500e3, resources), sizing)
            self.assertAlmostEqual(sized.resources.dry_mass, 160)
            self.assertAlmostEqual(sized.violations["mass"], 160 / 100 - 1)
            self.assertNotIn("propellant", sized.violations)
            self.assertAlmostEqual(
                sized.resources.launch_mass,
                sized.resources.dry_mass + sized.propellant_mass,
            )

    def test_unmodeled_orbits(self):
        """
        Tests that orbits with perigees below 100 km, or eccentric orbits
        whose inclination changes from their injection, raise errors.
        """
        eccentric = Satellite(
            name="satellite",
            orbit=KeplerianOrbit(
                semimajor_axis=EARTH_MEAN_RADIUS + 1000e3,
                eccentricity=0.05,
                inclination=97,
                right_ascension_ascending_node=0,
                perigee_argument=0,
                true_anomaly=0,
                epoch=EPOCH,
            ),
            instruments=[PAYLOAD],
        )
        self.assertGreater(size_spacecraft(eccentric, SIZING).budget.drag, 0)
        injected = {"injection_altitude": 200e3, "injection_inclination": 28.5}
        with self.assertRaisesRegex(OrbitError, "inclination"):
            size_spacecraft(eccentric, SIZING.model_copy(update=injected))
        drifting = SIZING.model_copy(update={"specific_impulse": None})
        self.assertGreater(size_spacecraft(eccentric, drifting).lifetime, 5)
        with self.assertRaises(OrbitError):
            size_spacecraft(get_satellite(90e3), SIZING)
        # drag low in the thermosphere takes a finite impulse, but other
        # maneuvers far beyond the exhaust velocity no finite mass
        low = size_spacecraft(get_satellite(110e3), SIZING)
        self.assertAlmostEqual(
            low.propellant_mass, 160 * low.budget.total / (220 * STANDARD_GRAVITY)
        )
        with self.assertRaisesRegex(OrbitError, "finite mass"):
            size_spacecraft(
                get_satellite(500e3), SIZING.model_copy(update={"other_delta_v": 2e6})
            )

    def test_disposal_violation_beyond_horizon(self):
        """
        Tests that an orbit that outlasts a long disposal limit violates it
        by a positive amount.
        """
        rule = DisposalRule(limit=200)
        sizing = SIZING.model_copy(update={"specific_impulse": None, "disposal": rule})
        sized = size_spacecraft(get_satellite(1200e3), sizing, design_life=10)
        self.assertGreater(sized.violations["disposal"], 0)

    def test_decay_within_long_life(self):
        """
        Tests that an orbit that decays within a life beyond the horizon of
        lifetimes violates it, with and without a disposal rule.
        """
        for disposal in (None, DisposalRule()):
            sizing = SIZING.model_copy(
                update={"specific_impulse": None, "disposal": disposal}
            )
            sized = size_spacecraft(get_satellite(780e3), sizing, design_life=1000)
            self.assertGreater(sized.lifetime, 200)
            self.assertLess(sized.lifetime, 1000)
            self.assertAlmostEqual(sized.violations["decay"], 1 - sized.lifetime / 1000)

    def test_payload_without_mass_or_power(self):
        """
        Tests that a payload of no mass or power, by which nothing can be
        sized, raises an error that says so, unless they are given.
        """
        for mass, power, message in ((0, 60, "dry mass"), (40, 0, "power")):
            payload = Instrument(
                name="imager",
                field_of_regard=30,
                resources=InstrumentResources(mass=mass, power=power),
            )
            satellite = get_satellite(500e3, instruments=[payload])
            with self.assertRaisesRegex(ValueError, f"sizing the {message}"):
                size_spacecraft(satellite, SIZING)
            given = SIZING.model_copy(update={"dry_mass": 160.0, "power": 150.0})
            self.assertTrue(size_spacecraft(satellite, given).feasible)

    def test_naive_start(self):
        """
        Tests that a naive start is in UTC (deprecated).
        """
        sizing = SIZING.model_copy(update={"activity": SolarCycle()})
        start = datetime(2030, 1, 1)
        with self.assertWarnsRegex(DeprecationWarning, "naive"):
            naive = size_spacecraft(get_satellite(500e3), sizing, start=start)
        self.assertEqual(
            naive,
            size_spacecraft(
                get_satellite(500e3), sizing, start=start.replace(tzinfo=timezone.utc)
            ),
        )

    def test_constellation(self):
        """
        Tests that a constellation is sized as each of its members.
        """
        constellation = WalkerConstellation(
            name="walker",
            orbit=CircularOrbit(altitude=500e3, inclination=60, epoch=EPOCH),
            number_satellites=4,
            number_planes=2,
            instruments=[PAYLOAD],
        )
        member = constellation.generate_members()[1]
        self.assertEqual(
            size_spacecraft(constellation, SIZING), size_spacecraft(member, SIZING)
        )


ELECTRIC = SIZING.model_copy(
    update={
        "specific_impulse": 2500,
        "thruster_efficiency": 0.6,
        "activity": "high",
        "disposal": None,
    }
)
POWER_SYSTEM = PowerSystem(
    efficiency=0.3,
    specific_power=60,
    specific_energy=125,
    depth_of_discharge=0.3,
    drag_coefficient=0.1,
    fixed_mass=5,
    distribution_specific_mass=0.01,
)


class TestElectricPropulsion(unittest.TestCase):
    """
    Tests the sizing of spacecraft with electric thrusters and power systems.
    """

    def get_thrust_power(self, altitude, drag):
        """
        Gets the power of the thrusters per drag area (times its coefficient).
        """
        acceleration = compute_drag_acceleration(
            altitude, 97, 1.0, duration=5, activity="high"
        )
        return acceleration * STANDARD_GRAVITY * 2500 / (2 * 0.6) * drag

    def test_propulsion_power(self):
        """
        Tests that the thrusters use the power of the largest drag force
        times the exhaust velocity over twice their efficiency, which adds
        to the power of the bus, or must fit within a given power.
        """
        sized = size_spacecraft(get_satellite(300e3), ELECTRIC)
        power = self.get_thrust_power(300e3, 2.2)
        self.assertAlmostEqual(sized.propulsion_power / power, 1)
        self.assertAlmostEqual(sized.resources.power, 150 + power)
        self.assertAlmostEqual(
            sized.power_margin, 1 - (60 + power) / sized.resources.power
        )
        self.assertTrue(sized.feasible)
        # the thrusters' power at the drag of the mean activity is that of
        # the velocity budget
        moderate = size_spacecraft(
            get_satellite(300e3), ELECTRIC.model_copy(update={"activity": "moderate"})
        )
        self.assertAlmostEqual(
            moderate.propulsion_power,
            160
            * moderate.budget.drag
            / (5 * 365.25 * 86400)
            * STANDARD_GRAVITY
            * 2500
            / (2 * 0.6),
            delta=1e-6 * moderate.propulsion_power,
        )
        given = size_spacecraft(
            get_satellite(300e3), ELECTRIC.model_copy(update={"power": 100})
        )
        self.assertAlmostEqual(given.resources.power, 100)
        self.assertAlmostEqual(given.violations["power"], (60 + power) / 100 - 1)
        # without a thruster efficiency, no propulsion power
        sized = size_spacecraft(
            get_satellite(500e3),
            ELECTRIC.model_copy(update={"thruster_efficiency": None}),
        )
        self.assertIsNone(sized.propulsion_power)
        self.assertAlmostEqual(sized.resources.power, 150)
        # a thruster efficiency requires a specific impulse
        with self.assertRaisesRegex(ValueError, "specific impulse"):
            size_spacecraft(
                get_satellite(500e3),
                ELECTRIC.model_copy(update={"specific_impulse": None}),
            )

    def test_power_system(self):
        """
        Tests that the arrays are sized for the power of the bus and of the
        thrusters that hold the drag of the body and arrays, and that their
        mass, the battery's, the regulation and distribution's, and the
        thrusters' add to the dry mass.
        """
        sizing = ELECTRIC.model_copy(
            update={"power_system": POWER_SYSTEM, "thruster_specific_mass": 0.01}
        )
        satellite = get_satellite(300e3)
        sized = size_spacecraft(satellite, sizing)
        system = sized.power_system
        drag = 2.2 + 0.1 * system.array_area
        self.assertAlmostEqual(
            sized.propulsion_power, self.get_thrust_power(300e3, drag)
        )
        self.assertAlmostEqual(sized.resources.power, 150 + sized.propulsion_power)
        eclipse = compute_longest_eclipse_fraction(satellite.orbit, 5)
        self.assertEqual(system.eclipse_fraction, eclipse)
        expected = size_power_system(
            POWER_SYSTEM, sized.resources.power, satellite.orbit, 5
        )
        for name, value in expected.model_dump(exclude_none=True).items():
            self.assertAlmostEqual(
                getattr(system, name), value, delta=1e-9 * max(1, value), msg=name
            )
        self.assertAlmostEqual(
            sized.resources.dry_mass,
            160 + system.mass + 0.01 * sized.propulsion_power,
        )
        self.assertAlmostEqual(
            sized.ballistic_coefficient, sized.resources.dry_mass / drag
        )
        self.assertAlmostEqual(sized.resources.drag_area, 1)
        # a given power sizes the arrays, and a given dry mass holds them
        resources = SpacecraftResources(dry_mass=200, power=900)
        given = size_spacecraft(get_satellite(300e3, resources), sizing)
        self.assertAlmostEqual(given.power_system.load, 900)
        self.assertAlmostEqual(given.resources.dry_mass, 200)
        # arrays whose drag needs more power than they give
        with self.assertRaisesRegex(OrbitError, "arrays"):
            size_spacecraft(
                get_satellite(160e3),
                sizing.model_copy(
                    update={
                        "power_system": POWER_SYSTEM.model_copy(
                            update={"drag_coefficient": 3.0}
                        )
                    }
                ),
            )
        # a power system needs a power to size
        with self.assertRaisesRegex(ValueError, "power system"):
            size_spacecraft(
                get_satellite(
                    300e3, instruments=[Instrument(name="imager", field_of_regard=30)]
                ),
                sizing.model_copy(
                    update={"payload_mass_fraction": None, "dry_mass": 100}
                ),
            )

    def test_constellation_beta_angles(self):
        """
        Tests that the power system of a sun-synchronous constellation, whose
        planes cross the equator at different local times, is sized over the
        beta angles of all members: for the longest eclipse of any member.
        """
        constellation = WalkerConstellation(
            name="walker",
            orbit=SunSynchronousOrbit(
                altitude=600e3, equator_crossing_time=time(6), epoch=EPOCH
            ),
            number_satellites=4,
            number_planes=4,
            configuration="star",
            instruments=[PAYLOAD],
        )
        sizing = SIZING.model_copy(update={"power_system": POWER_SYSTEM})
        sized = size_spacecraft(constellation, sizing)
        members = [
            size_spacecraft(member, sizing)
            for member in constellation.generate_members()
        ]
        longest = max(members, key=lambda m: m.power_system.eclipse_fraction)
        self.assertGreater(
            longest.power_system.eclipse_fraction,
            members[0].power_system.eclipse_fraction,
        )
        self.assertEqual(sized, longest)
        # a power system's own beta angle is kept
        fixed = sizing.model_copy(
            update={"power_system": POWER_SYSTEM.model_copy(update={"beta_angle": 0})}
        )
        self.assertEqual(
            size_spacecraft(constellation, fixed).power_system.eclipse_fraction,
            compute_eclipse_fraction(600e3, 0),
        )

    def test_constellation_worst_beta_angle(self):
        """
        Tests that the arrays of a constellation are sized at the worst beta
        angle of its members, not at one between those of their planes, where
        arrays fixed in the local horizontal plane may need more area.
        """
        orbit = CircularOrbit(altitude=800e3, inclination=97, epoch=EPOCH)
        system = POWER_SYSTEM.model_copy(update={"orientation_factor": "horizontal"})
        ranges = [(0, 30), (62, 64)]
        # the peak of the area per watt is between the ranges
        self.assertAlmostEqual(
            system.get_worst_beta_angle(800e3, (0, 64), 5), 56.5, delta=0.5
        )
        worst = get_worst_case(system, orbit, 5, ranges, (1.0, 1.0))
        angles = [system.get_worst_beta_angle(800e3, r, 5) for r in ranges]
        areas = [system.get_area_per_power(800e3, angle, 5) for angle in angles]
        self.assertAlmostEqual(worst.array_area, max(areas))
        self.assertEqual(worst.beta_angle, angles[areas.index(max(areas))])
        self.assertLess(
            worst.array_area,
            system.get_area_per_power(
                800e3, system.get_worst_beta_angle(800e3, (0, 64), 5), 5
            ),
        )
        self.assertEqual(worst.eclipse_fraction, compute_eclipse_fraction(800e3, 0))

    def test_power_margin(self):
        """
        Tests that the power margin counts the thrusters without a payload
        power, and is NaN without either.
        """
        imager = Instrument(name="imager", field_of_regard=30)
        resources = SpacecraftResources(dry_mass=160, power=200)
        sized = size_spacecraft(
            get_satellite(300e3, resources, instruments=[imager]), ELECTRIC
        )
        self.assertIsNone(sized.payload_power)
        self.assertAlmostEqual(sized.power_margin, 1 - sized.propulsion_power / 200)
        unpowered = size_spacecraft(
            get_satellite(300e3, resources, instruments=[imager]),
            ELECTRIC.model_copy(update={"thruster_efficiency": None}),
        )
        self.assertTrue(math.isnan(unpowered.power_margin))

    def test_tanks(self):
        """
        Tests that the tanks' mass, a fraction of the propellant, adds to a
        sized dry mass, whose propellant it changes.
        """
        sizing = SIZING.model_copy(update={"tank_fraction": 0.2})
        sized = size_spacecraft(get_satellite(400e3), sizing)
        self.assertAlmostEqual(
            sized.resources.dry_mass, 160 + 0.2 * sized.propellant_mass, places=6
        )
        self.assertAlmostEqual(
            sized.propellant_mass,
            compute_budget_propellant_mass(sized.resources.dry_mass, sized.budget, 220),
        )
        self.assertGreater(
            sized.propellant_mass,
            size_spacecraft(get_satellite(400e3), SIZING).propellant_mass,
        )
        # whose disposal changes with the dry mass
        disposed = size_spacecraft(get_satellite(700e3), sizing)
        self.assertGreater(disposed.budget.disposal, 0)
        self.assertAlmostEqual(
            disposed.resources.dry_mass, 160 + 0.2 * disposed.propellant_mass, places=6
        )
        budget = compute_delta_v_budget(
            get_satellite(700e3).orbit, disposed.ballistic_coefficient, 5
        )
        self.assertEqual(disposed.budget.disposal, budget.disposal)
        self.assertAlmostEqual(disposed.budget.drag, budget.drag)
        # a given dry mass holds them
        resources = SpacecraftResources(dry_mass=160)
        given = size_spacecraft(get_satellite(400e3, resources), sizing)
        self.assertAlmostEqual(given.resources.dry_mass, 160)
        with self.assertRaisesRegex(OrbitError, "without bound"):
            size_spacecraft(
                get_satellite(400e3),
                sizing.model_copy(update={"tank_fraction": 1e3, "other_delta_v": 1e3}),
            )


DEBRIS_FLUX = DebrisFlux(
    altitudes=[200e3, 400e3, 600e3, 800e3],
    inclinations=[0, 90, 180],
    flux=[[1e-6, 1e-5, 1e-4], [2e-6, 2e-5, 2e-4]],
)


class TestCollisionRisk(unittest.TestCase):
    """
    Tests the risk of collision with debris of sized spacecraft.
    """

    def test_without_flux(self):
        """
        Tests that a sizing without a flux of debris assesses no risk.
        """
        sized = size_spacecraft(get_satellite(500e3), SIZING)
        self.assertIsNone(sized.collision_probability)
        self.assertIsNone(sized.fragment_count)
        self.assertIsNone(sized.emission_potential)

    def test_satellite(self):
        """
        Tests that the probability is that of the drag area in the flux of
        the orbit over the life, and the fragments those of the launch mass.
        """
        sizing = SIZING.model_copy(update={"debris_flux": DEBRIS_FLUX})
        sized = size_spacecraft(get_satellite(500e3), sizing)  # 97 degrees
        self.assertAlmostEqual(
            sized.collision_probability, compute_collision_probability(2e-5, 1, 5)
        )
        self.assertAlmostEqual(
            sized.fragment_count,
            compute_fragment_count(sized.resources.launch_mass),
        )
        self.assertAlmostEqual(
            sized.emission_potential,
            sized.collision_probability * sized.fragment_count,
        )
        area = size_spacecraft(
            get_satellite(500e3),
            sizing.model_copy(update={"collision_area": 3.0}),
            design_life=2,
        )
        self.assertAlmostEqual(
            area.collision_probability, compute_collision_probability(2e-5, 3, 2)
        )

    def test_area_without_flux(self):
        """
        Tests that an area of collision needs a flux of debris.
        """
        with self.assertRaisesRegex(ValueError, "flux of debris"):
            SpacecraftSizing(payload_mass_fraction=0.25, collision_area=3.0)

    def test_ballistic_coefficient(self):
        """
        Tests that with a ballistic coefficient, the area is the drag over a
        drag coefficient of 2.2.
        """
        sizing = SIZING.model_copy(
            update={
                "drag_area": None,
                "ballistic_coefficient": 50.0,
                "debris_flux": DEBRIS_FLUX,
            }
        )
        sized = size_spacecraft(get_satellite(500e3), sizing)
        area = sized.resources.dry_mass / 50 / 2.2
        self.assertAlmostEqual(
            sized.collision_probability, compute_collision_probability(2e-5, area, 5)
        )

    def test_power_system(self):
        """
        Tests that half the area of the solar arrays adds to the drag area.
        """
        sizing = ELECTRIC.model_copy(
            update={"power_system": POWER_SYSTEM, "debris_flux": DEBRIS_FLUX}
        )
        sized = size_spacecraft(get_satellite(300e3), sizing)
        area = 1 + sized.power_system.array_area / 2
        self.assertAlmostEqual(
            sized.collision_probability, compute_collision_probability(2e-6, area, 5)
        )

    def test_constellation(self):
        """
        Tests that the probability of a constellation is that of any member.
        """
        constellation = WalkerConstellation(
            name="walker",
            orbit=CircularOrbit(altitude=500e3, inclination=60, epoch=EPOCH),
            number_satellites=4,
            number_planes=2,
            instruments=[PAYLOAD],
        )
        sizing = SIZING.model_copy(update={"debris_flux": DEBRIS_FLUX})
        sized = size_spacecraft(constellation, sizing)
        self.assertAlmostEqual(
            sized.collision_probability,
            compute_collision_probability(1e-5, 1, 5, count=4),
        )
        member = size_spacecraft(constellation.generate_members()[0], sizing)
        self.assertEqual(sized.fragment_count, member.fragment_count)

    def test_outside_table(self):
        """
        Tests that an orbit outside the table of the flux raises.
        """
        sizing = SIZING.model_copy(update={"debris_flux": DEBRIS_FLUX})
        with self.assertRaisesRegex(OrbitError, "flux of debris"):
            size_spacecraft(get_satellite(900e3), sizing)
