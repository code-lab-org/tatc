"""
Sizing of spacecraft from their payloads and orbits: the dry mass and power
of a bus that carries a payload, the propellant of its velocity budget, the
power of electric thrusters that hold its orbit against drag, its solar
arrays and battery, and whether its orbit lasts its life and meets its
disposal rule.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime
from functools import lru_cache

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from ..constants import EARTH_MEAN_RADIUS, STANDARD_GRAVITY
from ..schemas.orbit import AllOrbits
from ..schemas.resources import SpacecraftResources
from ..schemas.space import Satellite
from ..schemas.space.base_constellation import BaseConstellation
from ..utils.atmosphere import MIN_DENSITY_ALTITUDE, SolarActivity, SolarCycle
from ..utils.decay import (
    DEFAULT_DRAG_COEFFICIENT,
    compute_drag_acceleration,
    compute_orbit_lifetime,
)
from .budget import (
    MAX_ECCENTRICITY,
    DeltaVBudget,
    DisposalRule,
    _split_budget,
    compute_delta_v_budget,
)
from .power import (
    PowerSystem,
    SizedPowerSystem,
    size_power_system,
)

LIFETIME_HORIZON = 200.0
"""float: The longest orbit lifetime (years) that sizing computes; longer
lifetimes are infinite (unless a disposal rule needs a longer horizon, see
`size_spacecraft`)."""

_MAX_MASS_ITERATIONS = 20
"""The most iterations of the dry mass of a spacecraft whose tanks' mass
grows with its propellant, whose disposal changes with its dry mass."""


class OrbitError(ValueError):
    """
    Raised when sizing a spacecraft in an orbit that sizing does not model:
    a perigee below 100 km (see `tatc.utils.MIN_DENSITY_ALTITUDE`), or, with
    propulsion, an orbit that is not near-circular (an eccentricity above
    0.01, see `tatc.sizing.budget.MAX_ECCENTRICITY`). A trade study records
    designs in such orbits as infeasible (see `tatc.tradespace.MissionPlan`).
    """


class SpacecraftSizing(BaseModel):
    """
    The assumptions by which to size a spacecraft (see `size_spacecraft`):
    values that a spacecraft's own resources (`SpacecraftResources`) do not
    give, such as those of a notional spacecraft in a trade study. Its dry
    mass and power may be given, or sized from those of its payload (the
    total of its instruments' resources, see `InstrumentResources`) by the
    fractions of the dry mass and power the payload takes. TAT-C gives no
    default fractions: they vary widely by mission class, so a study states
    its own, with their sources. Its drag is given by a drag area (and drag
    coefficient), or by a ballistic coefficient. Without a specific impulse
    (here or in its resources), a spacecraft has no propulsion: its orbit
    decays freely, which must last its life and meet its disposal rule.
    With a thruster efficiency, its thrusters are electric, and use power to
    hold its orbit against drag. With a power system, its solar arrays and
    battery are sized for its power, and the arrays' drag adds to its own.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    payload_mass_fraction: float | None = Field(
        None,
        gt=0,
        le=1,
        description="The fraction of the dry mass that is the payload's, by "
        + "which to size the dry mass, or `None` if the dry mass is given.",
    )
    payload_power_fraction: float | None = Field(
        None,
        gt=0,
        le=1,
        description="The fraction of the spacecraft's power that the payload "
        + "uses, by which to size the power, or `None`.",
    )
    dry_mass: float | None = Field(None, gt=0, description="The dry mass (kg).")
    power: float | None = Field(
        None, gt=0, description="The power (watts) of the spacecraft."
    )
    design_life: float | None = Field(
        None, gt=0, description="The design life (years)."
    )
    drag_area: float | None = Field(
        None, gt=0, description="The mean drag area (square meters)."
    )
    drag_coefficient: float | None = Field(
        None,
        gt=0,
        description="The drag coefficient, or `None` for 2.2 (see "
        + "`tatc.utils.DEFAULT_DRAG_COEFFICIENT`).",
    )
    ballistic_coefficient: float | None = Field(
        None,
        gt=0,
        description="The ballistic coefficient (kg/m^2) at the dry mass, in "
        + "place of a drag area.",
    )
    specific_impulse: float | None = Field(
        None,
        gt=0,
        description="The specific impulse (seconds) of its propulsion, or `None` "
        + "for none.",
    )
    thruster_efficiency: float | None = Field(
        None,
        gt=0,
        le=1,
        description="The efficiency of its electric thrusters, the power of "
        + "their exhaust over the power they use, or `None` for thrusters that "
        + "use no power (such as chemical thrusters).",
    )
    tank_fraction: float = Field(
        0.0,
        ge=0,
        description="The mass of the tanks and feed of its propulsion per mass "
        + "of propellant, which adds to a sized dry mass.",
    )
    thruster_specific_mass: float = Field(
        0.0,
        ge=0,
        description="The mass (kg/W) of its thrusters and their power "
        + "processing per watt of propulsion power, which adds to a sized dry "
        + "mass.",
    )
    power_system: PowerSystem | None = Field(
        None,
        description="The assumptions of its power system (see `PowerSystem`), "
        + "by which to size its arrays and battery, or `None`.",
    )
    activity: SolarActivity = Field(
        "moderate",
        description="The solar activity (see `tatc.utils.SolarActivity`).",
    )
    disposal: DisposalRule | None = Field(
        DisposalRule(),
        description="The rule of its disposal (see `DisposalRule`), or `None` "
        + "not to dispose of it.",
    )
    injection_altitude: float | None = Field(
        None,
        ge=0,
        description="The altitude (meters above the mean radius) at which a "
        + "launch injects it, from which it raises its orbit, or `None` for "
        + "its own orbit.",
    )
    other_delta_v: float = Field(
        0.0, ge=0, description="The velocity (m/s) of other maneuvers."
    )
    margin: float = Field(
        0.0, ge=0, description="The margin of the velocity budget, as a fraction."
    )

    @field_validator("activity")
    @classmethod
    def _check_activity(cls, activity: SolarActivity) -> SolarActivity:
        if isinstance(activity, float) and not 0 <= activity <= 1:
            raise ValueError(
                f"the index of solar activity must be in [0, 1], not {activity}"
            )
        return activity

    @model_validator(mode="after")
    def _check_drag(self) -> SpacecraftSizing:
        if self.drag_area is not None and self.ballistic_coefficient is not None:
            raise ValueError("give a drag area or a ballistic coefficient, not both")
        if self.ballistic_coefficient is not None and self.drag_coefficient is not None:
            raise ValueError(
                "a ballistic coefficient includes the drag coefficient; give one"
            )
        return self


class SizedSpacecraft(BaseModel):
    """
    A spacecraft sized for its orbit and life (see `size_spacecraft`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    resources: SpacecraftResources = Field(
        ...,
        description="Its resources: those given, with the dry mass, power, "
        + "design life, launch mass (the dry mass and propellant, if not "
        + "given or if the dry mass exceeds it), and properties of drag and "
        + "propulsion sized.",
    )
    ballistic_coefficient: float = Field(
        ..., gt=0, description="The ballistic coefficient (kg/m^2) at its dry mass."
    )
    lifetime: float = Field(
        ...,
        ge=0,
        description="The lifetime (years) of its orbit without propulsion, from "
        + "the start of its life (infinite beyond 200 years, or beyond its "
        + "life and twice its disposal limit, if longer).",
    )
    budget: DeltaVBudget | None = Field(
        ..., description="Its velocity budget, or `None` without propulsion."
    )
    propellant_mass: float = Field(
        ..., ge=0, description="The propellant (kg) its budget needs."
    )
    payload_power: float | None = Field(
        ..., description="The power (watts) of its payload, if given."
    )
    propulsion_power: float | None = Field(
        None,
        description="The power (watts) its electric thrusters use to hold its "
        + "orbit against the largest drag over its life, or `None` without a "
        + "thruster efficiency.",
    )
    power_system: SizedPowerSystem | None = Field(
        None,
        description="Its sized arrays and battery, or `None` without a power "
        + "system.",
    )
    violations: dict[str, float] = Field(
        default_factory=dict,
        description="The amount by which it violates each constraint that it "
        + "does, relative to the constraint: `decay` (without propulsion, its "
        + "orbit decays within its life: the shortfall over the life), "
        + "`disposal` (without propulsion, its orbit outlasts the disposal "
        + "rule's limit: the excess over the limit, or 1 for a controlled "
        + "reentry), `power` (its payload and thrusters use more than its "
        + "power: the excess over the power), `mass` (its dry mass exceeds its given launch "
        + "mass: the excess over the launch mass), and `propellant` (its "
        + "budget needs more propellant than its launch mass holds: the "
        + "shortfall over the need).",
    )

    @property
    def feasible(self) -> bool:
        """bool: Whether it violates no constraint."""
        return not self.violations

    @property
    def power_margin(self) -> float:
        """float: The fraction of its power that its payload and thrusters do
        not use, or NaN if its power or its payload's is not given."""
        if self.payload_power is None or self.resources.power is None:
            return math.nan
        use = self.payload_power + (self.propulsion_power or 0.0)
        return 1 - use / self.resources.power


def _first(*values: float | None) -> float | None:
    """
    Gets the first value that is given.
    """
    return next((value for value in values if value is not None), None)


@lru_cache(maxsize=4096)
def _compute_lifetime(
    semimajor_axis: float,
    eccentricity: float,
    inclination: float,
    ballistic_coefficient: float,
    activity: SolarActivity,
    start: datetime | None,
    horizon: float,
) -> float:
    """
    Computes the lifetime of an orbit (see `compute_orbit_lifetime`), cached
    for the many spacecraft that share orbits and properties.
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments
    return compute_orbit_lifetime(
        semimajor_axis,
        eccentricity,
        inclination,
        ballistic_coefficient,
        activity=activity,
        start=start,
        horizon=horizon,
    )


def size_spacecraft(
    spacecraft: Satellite | BaseConstellation,
    sizing: SpacecraftSizing | None = None,
    *,
    design_life: float | None = None,
    start: datetime | None = None,
) -> SizedSpacecraft:
    """
    Sizes a spacecraft (or each member of a constellation) for its orbit and
    life. Each value is the spacecraft's own (its `resources`), if given, or
    else the sizing's (see `SpacecraftSizing`): the dry mass, or the mass of
    its payload over its fraction of the dry mass; the power, or the power
    of its payload over its fraction of the power; the design life; the
    drag area and coefficient, or the ballistic coefficient; and the specific
    impulse. With a specific impulse, its velocity budget (see
    `compute_delta_v_budget`, holding its orbit against drag for its life,
    with the ballistic coefficient at its dry mass) needs propellant (see
    `compute_budget_propellant_mass`: the impulse of drag over the exhaust
    velocity, and the other velocities by the rocket equation), which a
    given launch mass must hold (as it must hold the dry mass), and its
    launch mass is otherwise its dry mass and propellant. Without one, its
    orbit decays freely: its lifetime must exceed its life, and outlast it
    by no more than its disposal rule's limit (a controlled reentry is not
    possible).

    With a thruster efficiency `eta`, its electric thrusters use the power
    `F g0 Isp / (2 eta)` to give the largest drag force `F` over its life
    (eq. 11 of Crisp et al., "System modelling of very low Earth orbit
    satellites for Earth observation", 2021). A given power is its whole
    power, which its payload and thrusters must not exceed; a power sized
    by the payload's fraction is that of the bus, to which the thrusters'
    power adds. With a power system, its arrays and battery are sized for
    its power (see `size_power_system`, at the longest eclipse of its life
    unless the power system gives one), and the arrays' drag (their drag
    coefficient times their area) adds to that of its drag area (or of its
    ballistic coefficient, at its dry mass before the power system), which
    the thrusters' power must also hold. A dry mass sized by the payload's
    fraction is then that of the rest of the spacecraft, to which add the
    arrays and battery, the thrusters (by their specific mass), and the
    tanks (by their fraction of the propellant).

    Args:
        spacecraft (Satellite | BaseConstellation): The spacecraft, with its
            orbit, instruments, and resources.
        sizing (SpacecraftSizing | None): The assumptions of values that its
            resources do not give, if any.
        design_life (float | None): The design life (years) in place of
            those of its resources and the sizing, if given.
        start (datetime.datetime | None): The start of its life, by default
            the epoch of its orbit (as of a solar cycle).

    Returns:
        SizedSpacecraft: The sized spacecraft.

    Raises:
        ValueError: If a value it needs is not given: the dry mass (or the
            payload mass and its fraction), the design life, or the drag
            area (or ballistic coefficient).
        ValueError: If a power system has no power to size: neither the
            power, nor the payload's power and fraction of it.
        OrbitError: If sizing does not model its orbit: a perigee below
            100 km, or, with propulsion, an eccentricity above 0.01, a
            velocity of raising, disposal, or other maneuvers that no finite
            mass of propellant gives, arrays whose drag needs more power of
            the thrusters than the arrays give, or tanks whose mass grows
            without bound with their propellant.
    """
    # pylint: disable=too-many-locals,too-many-branches,too-many-statements
    sizing = SpacecraftSizing() if sizing is None else sizing
    given = (
        SpacecraftResources() if spacecraft.resources is None else spacecraft.resources
    )
    payload = spacecraft.get_payload_resources()
    base_mass, sized_mass = _get_base_mass(given, sizing, payload.mass)
    given_power = _first(given.power, sizing.power)
    bus_power = None
    if (
        given_power is None
        and sizing.payload_power_fraction is not None
        and payload.power is not None
    ):
        bus_power = payload.power / sizing.payload_power_fraction
    life = _first(design_life, given.design_life, sizing.design_life)
    if life is None:
        raise ValueError(
            "the design life is not given: give it (in the spacecraft's resources "
            + "or the sizing)"
        )
    drag_area = _first(given.drag_area, sizing.drag_area)
    drag_coefficient = _first(given.drag_coefficient, sizing.drag_coefficient)
    if drag_area is not None:
        drag = _first(drag_coefficient, DEFAULT_DRAG_COEFFICIENT) * drag_area
    elif sizing.ballistic_coefficient is not None:
        drag = base_mass / sizing.ballistic_coefficient
    else:
        raise ValueError(
            "the drag area is not given: give it (in the spacecraft's resources or "
            + "the sizing), or a ballistic coefficient"
        )
    specific_impulse = _first(given.specific_impulse, sizing.specific_impulse)

    orbit = spacecraft.orbit
    start = orbit.get_epoch() if start is None else start
    activity = sizing.activity
    cycle_start = start if isinstance(activity, SolarCycle) else None
    semimajor_axis = orbit.get_semimajor_axis()
    eccentricity = orbit.get_eccentricity()
    inclination = orbit.get_inclination()
    perigee = semimajor_axis * (1 - eccentricity) - EARTH_MEAN_RADIUS
    if perigee < MIN_DENSITY_ALTITUDE:
        raise OrbitError(
            f"the perigee ({perigee / 1e3:.4g} km) is below "
            + f"{MIN_DENSITY_ALTITUDE / 1e3:.4g} km, where an orbit reenters"
        )
    if specific_impulse is not None and eccentricity > MAX_ECCENTRICITY:
        raise OrbitError(
            "the velocity budgets of propulsion are of near-circular orbits "
            + f"(eccentricity at most {MAX_ECCENTRICITY}), not {eccentricity:.4f}"
        )

    # the power (watts) of the thrusters per drag area (times its coefficient)
    power_per_drag = None
    if specific_impulse is not None and sizing.thruster_efficiency is not None:
        power_per_drag = (
            compute_drag_acceleration(
                semimajor_axis - EARTH_MEAN_RADIUS,
                inclination,
                1.0,
                duration=life,
                activity=activity,
                start=start,
            )
            * STANDARD_GRAVITY
            * specific_impulse
            / (2 * sizing.thruster_efficiency)
        )
    sized_power = None
    if sizing.power_system is not None:
        # a given power is the load; a sized one grows with the arrays' drag
        load, growth = given_power, 0.0
        if bus_power is not None:
            growth = power_per_drag or 0.0
            load = bus_power + growth * drag
        sized_power = _size_power_system(
            sizing.power_system, orbit, life, start, load, growth
        )
        drag += sizing.power_system.drag_coefficient * sized_power.array_area
    propulsion_power = None if power_per_drag is None else power_per_drag * drag
    power = given_power if bus_power is None else bus_power + (propulsion_power or 0.0)

    dry_mass, budget, propellant = base_mass, None, 0.0
    if sized_mass:
        dry_mass += 0.0 if sized_power is None else sized_power.mass
        dry_mass += sizing.thruster_specific_mass * (propulsion_power or 0.0)
    if specific_impulse is not None:
        dry_mass, budget, propellant = _size_propellant(
            orbit,
            dry_mass,
            drag,
            life,
            start,
            specific_impulse,
            sizing,
            sizing.tank_fraction if sized_mass else 0.0,
        )
    ballistic_coefficient = dry_mass / drag

    rule = sizing.disposal
    # a horizon beyond the disposal limit, so that an infinite lifetime exceeds it
    horizon = LIFETIME_HORIZON
    if rule is not None:
        horizon = max(horizon, life + 2 * rule.limit)
    lifetime = _compute_lifetime(
        float(semimajor_axis),
        float(eccentricity),
        float(inclination),
        float(ballistic_coefficient),
        activity,
        cycle_start,
        horizon,
    )
    violations: dict[str, float] = {}
    if specific_impulse is None:
        if lifetime < life:
            violations["decay"] = (life - lifetime) / life
        if rule is not None and perigee <= rule.region_altitude:
            if rule.perigee_altitude is not None:
                # a controlled reentry needs propulsion
                violations["disposal"] = 1.0
            elif lifetime - life > rule.limit:
                remaining = min(lifetime, horizon) - life
                violations["disposal"] = (remaining - rule.limit) / rule.limit
    launch_mass = dry_mass + propellant
    if given.launch_mass is not None:
        if dry_mass > given.launch_mass:
            violations["mass"] = dry_mass / given.launch_mass - 1
        else:
            launch_mass = given.launch_mass
            available = given.launch_mass - dry_mass
            if propellant > available:
                violations["propellant"] = (propellant - available) / propellant
    use = [value for value in (payload.power, propulsion_power) if value is not None]
    if power is not None and use and sum(use) > power:
        violations["power"] = sum(use) / power - 1
    resources = SpacecraftResources(
        **{
            **given.model_dump(),
            "dry_mass": dry_mass,
            "launch_mass": launch_mass,
            "power": power,
            "design_life": life,
            "drag_area": drag_area,
            "drag_coefficient": drag_coefficient,
            "specific_impulse": specific_impulse,
        }
    )
    return SizedSpacecraft(
        resources=resources,
        ballistic_coefficient=ballistic_coefficient,
        lifetime=lifetime,
        budget=budget,
        propellant_mass=propellant,
        payload_power=payload.power,
        propulsion_power=propulsion_power,
        power_system=sized_power,
        violations=violations,
    )


def _get_base_mass(
    given: SpacecraftResources, sizing: SpacecraftSizing, payload_mass: float | None
) -> tuple[float, bool]:
    """
    Gets the dry mass of a spacecraft, given or sized by its payload's
    fraction, and whether it is sized (to which its power system and
    propulsion hardware add).
    """
    mass = _first(given.dry_mass, sizing.dry_mass)
    if mass is not None:
        return mass, False
    if sizing.payload_mass_fraction is None:
        raise ValueError(
            "the dry mass is not given: give it (in the spacecraft's resources or "
            + "the sizing), or the payload's fraction of it"
        )
    if payload_mass is None:
        raise ValueError(
            "sizing the dry mass by the payload's fraction requires the "
            + "masses of its instruments (InstrumentResources.mass)"
        )
    return payload_mass / sizing.payload_mass_fraction, True


def _size_propellant(
    orbit: AllOrbits,
    fixed_mass: float,
    drag: float,
    life: float,
    start: datetime,
    specific_impulse: float,
    sizing: SpacecraftSizing,
    tank_fraction: float,
) -> tuple[float, DeltaVBudget, float]:
    """
    Sizes the dry mass of a spacecraft, with tanks of a fraction of its
    propellant, and the velocity budget and propellant of its drag area
    (times its coefficient). For a budget, the propellant is linear in the
    dry mass (see `_split_budget`: the drag's impulse is the same at any dry
    mass, and the rest scales with it), so the dry mass with its tanks is
    exact; the budget changes with the dry mass only by its disposal (by the
    ballistic coefficient), over which it iterates.
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments
    dry_mass = fixed_mass
    for _ in range(_MAX_MASS_ITERATIONS):
        budget = compute_delta_v_budget(
            orbit,
            dry_mass / drag,
            life,
            activity=sizing.activity,
            start=start,
            disposal=sizing.disposal,
            injection_altitude=sizing.injection_altitude,
            other=sizing.other_delta_v,
            margin=sizing.margin,
        )
        maneuvers, drag_rate, growth = _split_budget(budget, specific_impulse)
        if not math.isfinite(maneuvers):
            raise OrbitError(
                f"the velocity budget ({budget.total:.4g} m/s) needs more "
                + "propellant than any finite mass, at a specific impulse of "
                + f"{specific_impulse:.4g} s"
            )
        if tank_fraction * maneuvers >= 1:
            raise OrbitError(
                "the mass of the tanks grows without bound with their propellant"
            )
        drag_propellant = dry_mass * drag_rate * growth
        mass = (fixed_mass + tank_fraction * drag_propellant) / (
            1 - tank_fraction * maneuvers
        )
        if abs(mass - dry_mass) <= 1e-9 * mass:
            break
        dry_mass = mass
    # beyond the iterations, the disposal's perigee alternates within its
    # tolerance: the last mass is as accurate
    return mass, budget, mass * maneuvers + drag_propellant


def _size_power_system(
    power_system: PowerSystem,
    orbit: AllOrbits,
    life: float,
    start: datetime,
    load: float | None,
    power_per_drag: float,
) -> SizedPowerSystem:
    """
    Sizes the power system of a spacecraft for a load and the power of the
    thrusters that hold the drag of its arrays (per drag area): for arrays
    of area `a` per watt and drag coefficient `c`, the thrusters' power `k`
    per drag area adds `k c a` per watt, so that the whole load is
    `load / (1 - k c a)`.
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments
    if load is None:
        raise ValueError(
            "sizing a power system requires the power: give it (in the "
            + "spacecraft's resources or the sizing), or the payload's fraction of it"
        )
    gain = power_per_drag * power_system.drag_coefficient
    if gain > 0:
        gain *= power_system.get_area_per_power(
            power_system.get_eclipse_fraction(orbit, life, start), life
        )
        if gain >= 1:
            raise OrbitError(
                "the drag of the solar arrays needs more power of the thrusters "
                + "than the arrays give"
            )
    return size_power_system(power_system, load / (1 - gain), orbit, life, start)
