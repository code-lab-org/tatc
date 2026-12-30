"""
Sizing of spacecraft from their payloads and orbits: the dry mass and power
of a bus that carries a payload, the propellant of its velocity budget, the
power of electric thrusters that hold its orbit against drag, its solar
arrays and battery, and whether its orbit lasts its life and meets its
disposal rule.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import math
from collections import Counter
from datetime import datetime

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from .._core.time import as_aware
from .._core.warnings import warn
from ..constants import EARTH_MEAN_RADIUS, STANDARD_GRAVITY
from ..schemas.orbit import AllOrbits
from ..schemas.power import PowerLoads
from ..schemas.resources import InstrumentResources, SpacecraftResources
from ..schemas.space import Satellite
from ..schemas.space.base_constellation import BaseConstellation
from ..utils.atmosphere import (
    MIN_DENSITY_ALTITUDE,
    SolarActivity,
    SolarActivityHistory,
)
from ..utils.decay import DEFAULT_DRAG_COEFFICIENT, compute_drag_acceleration
from .budget import (
    DeltaVBudget,
    DisposalRule,
    compute_delta_v_budget,
    get_graveyard_altitude,
    split_budget,
)
from .collision import (
    DebrisFlux,
    compute_collision_probability,
    compute_fragment_count,
)
from .loads import DutyCycles, LoadItem, PowerBudget, get_load_items
from .orbits import (
    LIFETIME_HORIZON,
    MAX_ECCENTRICITY,
    OrbitError,
    compute_lifetime,
    get_mean_altitude,
)
from .power import (
    PowerSystem,
    SizedPowerSystem,
    build_power_system,
    get_sizing_eclipses,
    get_worst_case,
)
from .station_keeping import StationKeeping, compute_station_keeping

_MAX_MASS_ITERATIONS = 20
"""The most iterations of the dry mass of a spacecraft whose tanks' mass
grows with its propellant, whose disposal changes with its dry mass."""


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
    With a flux of debris, its risk of collision over its life is assessed.

    Its loads may be given by activity (`loads`) with the fractions of time that
    each is on (`duty`), in place of its power, to size its power system for the
    mean loads in daylight and in eclipse.

    Reviews of early designs expect estimates to grow. The margins of the mass
    (`mass_growth` and `mass_margin`), loads (`load_margin`), and velocity
    (`margin`) are fractions added to the estimates, by default none. The margin
    philosophy of ESA for assessment studies (SRE-PA/2011.097, issue 1.3, 2012)
    adds a growth of 5% (off-the-shelf equipment) to 20% (new equipment) to the
    mass, and then a system margin of 20% to each of the mass and the loads.
    Others state margins as fractions of the resource available, such as the 25%
    of rule 1.06 of NASA's GSFC-STD-1000 before phase A: a fraction `f` of the
    available resource is one of `f / (1 - f)` here (a third, for 25%).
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
    mass_growth: float = Field(
        0.0,
        ge=0,
        description="The growth allowance of the dry mass, for the maturity of its "
        + "design, as a fraction of its estimate (that sized, or `dry_mass`; not "
        + "that of the spacecraft's own resources).",
        examples=[0.2],
    )
    mass_margin: float = Field(
        0.0,
        ge=0,
        description="The system margin of the dry mass, as a fraction of its "
        + "estimate with its growth allowance.",
        examples=[0.2],
    )
    loads: PowerLoads | None = Field(
        None,
        description="The loads of the spacecraft by activity, in place of its power "
        + "(their total, all on at once). The load of imaging is by default the "
        + "power of its instruments, and one that is given is that of each. Those "
        + "of electric thrusters are apart.",
    )
    duty: DutyCycles | None = Field(
        None,
        description="The fractions of time that each of the `loads` but the idle "
        + "load is on.",
    )
    load_margin: float = Field(
        0.0,
        ge=0,
        description="The margin of the loads (with those of electric thrusters), "
        + "as a fraction, for which to size the power and the power system, and "
        + "which a power of the spacecraft's own resources must cover.",
        examples=[0.2],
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
        description="The ballistic coefficient (kg/m^2), in place of a drag "
        + "area: the drag of the body is the dry mass, given or sized by the "
        + "payload's fraction, over it (so that the power system and propulsion "
        + "hardware, which add to a sized dry mass, and the growth and margin of "
        + "the mass add no drag of the body). The sized resources have the drag "
        + "area that gives that drag.",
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
        + "their exhaust over the power they use (which requires a specific "
        + "impulse), or `None` for thrusters that use no power (such as "
        + "chemical thrusters).",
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
        description="The solar activity (see `tatc.utils.SolarActivity`); a "
        + "history needs an activity after it.",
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
        + "launch injects it (of its perigee), from which it raises its orbit, or "
        + "`None` for its own orbit.",
    )
    injection_apogee_altitude: float | None = Field(
        None,
        ge=0,
        description="The altitude (meters above the mean radius) of the apogee of "
        + "its injection, such as of a geostationary transfer orbit, or `None` for "
        + "a circular orbit (see `compute_injection_delta_v`).",
        examples=[35786e3],
    )
    injection_inclination: float | None = Field(
        None,
        ge=0,
        le=180,
        description="The inclination (degrees) of its injection, or `None` for "
        + "that of its orbit.",
    )
    station_keeping: StationKeeping | None = Field(
        None,
        description="Which elements of its orbit to hold against the pull of the "
        + "Moon and the Sun and the shape of the Earth (see `StationKeeping`), as "
        + "satellites above low Earth orbit do, or `None` for none.",
    )
    other_delta_v: float = Field(
        0.0, ge=0, description="The velocity (m/s) of other maneuvers."
    )
    margin: float = Field(
        0.0, ge=0, description="The margin of the velocity budget, as a fraction."
    )
    debris_flux: DebrisFlux | None = Field(
        None,
        description="The flux of debris (see `DebrisFlux`) by which to assess "
        + "the risk of collision over the life, or `None` not to.",
    )
    collision_area: float | None = Field(
        None,
        gt=0,
        description="The mean area (square meters) that the spacecraft exposes "
        + "to debris, or `None` for its drag area (or its drag over its drag "
        + "coefficient, by default 2.2, with a ballistic coefficient) and half the "
        + "area of its solar arrays (the mean projection of a flat plate); "
        + "only with a flux of debris.",
    )

    @field_validator("activity")
    @classmethod
    def _check_activity(cls, activity: SolarActivity) -> SolarActivity:
        if isinstance(activity, float) and not 0 <= activity <= 1:
            raise ValueError(
                f"the index of solar activity must be in [0, 1], not {activity}"
            )
        if isinstance(activity, SolarActivityHistory) and activity.then is None:
            raise ValueError(
                "a history of solar activity in sizing needs an activity after "
                + "it (`then`), as lifetimes run for up to "
                + f"{LIFETIME_HORIZON:g} years"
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
        if self.collision_area is not None and self.debris_flux is None:
            raise ValueError("an area of collision needs a flux of debris")
        return self

    @model_validator(mode="after")
    def _check_injection(self) -> SpacecraftSizing:
        apogee = self.injection_apogee_altitude
        if self.injection_altitude is None:
            if apogee is not None or self.injection_inclination is not None:
                raise ValueError(
                    "the apogee and inclination of the injection need its altitude "
                    + "(of its perigee)"
                )
        elif apogee is not None and apogee < self.injection_altitude:
            raise ValueError("the apogee of the injection is below its perigee")
        return self

    @model_validator(mode="after")
    def _check_loads(self) -> SpacecraftSizing:
        if (self.loads is None) != (self.duty is None):
            raise ValueError("give the loads and their duty cycles together")
        if self.loads is not None and (
            self.power is not None or self.payload_power_fraction is not None
        ):
            raise ValueError(
                "loads are in place of a power, or the payload's fraction of it"
            )
        return self


class MassBudget(BaseModel):
    """
    The parts of the mass (kg) of a spacecraft (see `size_spacecraft`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    spacecraft: float = Field(
        ...,
        gt=0,
        description="The dry mass given, or sized by the payload's fraction (its "
        + "payload and bus, but for the parts below).",
    )
    power_system: float = Field(
        0.0, ge=0, description="The mass that its power system adds."
    )
    thrusters: float = Field(
        0.0, ge=0, description="The mass that its thrusters and their power add."
    )
    tanks: float = Field(0.0, ge=0, description="The mass that its tanks add.")
    growth: float = Field(
        0.0, ge=0, description="The growth allowance, as a fraction of the estimate."
    )
    margin: float = Field(
        0.0,
        ge=0,
        description="The system margin, as a fraction of the estimate with its "
        + "growth allowance.",
    )
    propellant: float = Field(0.0, ge=0, description="The propellant.")

    @property
    def estimate(self) -> float:
        """float: The dry mass (kg) without growth or margin."""
        return self.spacecraft + self.power_system + self.thrusters + self.tanks

    @property
    def predicted(self) -> float:
        """float: The dry mass (kg) with its growth allowance."""
        return self.estimate * (1 + self.growth)

    @property
    def dry(self) -> float:
        """float: The dry mass (kg) with its growth allowance and margin."""
        return self.predicted * (1 + self.margin)

    @property
    def wet(self) -> float:
        """float: The mass (kg) with propellant."""
        return self.dry + self.propellant

    def to_frame(self) -> pd.DataFrame:
        """
        Tabulates the budget: each part and total, in kilograms (`mass`) and as a
        `fraction` of the mass with propellant.

        Returns:
            pandas.DataFrame: The table, by `item`.
        """
        rows = {
            "spacecraft": self.spacecraft,
            "power system": self.power_system,
            "thrusters": self.thrusters,
            "tanks": self.tanks,
            "estimated dry mass": self.estimate,
            "growth allowance": self.predicted - self.estimate,
            "predicted dry mass": self.predicted,
            "margin": self.dry - self.predicted,
            "dry mass": self.dry,
            "propellant": self.propellant,
            "wet mass": self.wet,
        }
        table = pd.DataFrame({"mass": rows}).rename_axis("item")
        return table.assign(fraction=table["mass"] / self.wet)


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
        + "life, and twice its disposal limit, if longer).",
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
        + "orbit against the largest drag over its life (but not for its "
        + "station-keeping), or `None` without a thruster efficiency.",
    )
    power_system: SizedPowerSystem | None = Field(
        None,
        description="Its sized arrays and battery, or `None` without a power "
        + "system.",
    )
    mass_budget: MassBudget | None = Field(
        None, description="The parts of its mass, with its growth and margin."
    )
    power_budget: PowerBudget | None = Field(
        None,
        description="Its loads, with their duty cycles and margin, or `None` "
        + "without a power.",
    )
    collision_probability: float | None = Field(
        None,
        description="The probability of at least one collision with debris "
        + "over its life (of any member, for a constellation), or `None` "
        + "without a flux of debris.",
    )
    fragment_count: float | None = Field(
        None,
        description="The number of fragments larger than 10 cm of a "
        + "catastrophic collision at its launch mass (see "
        + "`compute_fragment_count`), or `None` without a flux of debris.",
    )
    violations: dict[str, float] = Field(
        default_factory=dict,
        description="The amount by which it violates each constraint that it "
        + "does, relative to the constraint: `decay` (without propulsion, its "
        + "orbit decays within its life: the shortfall over the life), "
        + "`disposal` (without propulsion, its orbit outlasts the disposal "
        + "rule's limit: the excess over the limit, or 1 for a controlled "
        + "reentry or a graveyard orbit), `power` (its payload, or loads, and "
        + "thrusters, with the margin of the loads, use more than its "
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
    def emission_potential(self) -> float | None:
        """float | None: The fragments its collisions are expected to emit,
        its probability of collision times the fragments of one (the
        emission potential of Mackintosh et al., 2026, eq. 13), or `None`
        without a flux of debris."""
        if self.collision_probability is None or self.fragment_count is None:
            return None
        return self.collision_probability * self.fragment_count

    @property
    def power_margin(self) -> float:
        """float: The fraction of its power that its payload and thrusters do
        not use (of those given), or NaN if its power is not given, or
        neither its payload's power nor its thrusters' is. With loads by
        activity, it is that which they do not use, all on at once (without
        their margin)."""
        budget, power = self.power_budget, self.resources.power
        if power is None:
            return math.nan
        # (only loads by activity have an idle load)
        if budget is not None and any(item.name == "idle" for item in budget.items):
            return 1 - budget.peak / (1 + budget.margin) / power
        if self.payload_power is None and self.propulsion_power is None:
            return math.nan
        use = (self.payload_power or 0.0) + (self.propulsion_power or 0.0)
        return 1 - use / power


def _first(*values: float | None) -> float | None:
    """
    Gets the first value that is given.
    """
    return next((value for value in values if value is not None), None)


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
    by no more than its disposal rule's limit (a controlled reentry or a
    graveyard orbit is not possible, nor is station-keeping).

    Satellites above low Earth orbit also need `station_keeping` (see
    `compute_station_keeping`), which for a constellation is that of the member
    that needs the most, as it depends on the node and longitude (the other
    velocities are those of the constellation's orbit); in
    geosynchronous orbit, a graveyard orbit for their disposal
    (`DisposalRule.graveyard_raise`); and mostly a transfer from their injection
    (`injection_apogee_altitude` and `injection_inclination`). A warning says that
    the first two are left out.

    With a flux of debris (`SpacecraftSizing.debris_flux`), the probability
    of a collision over its life (see `compute_collision_probability`) is
    that of its collision area in the flux of its orbit (summed over the
    members of a constellation), and the fragments of a collision are those
    of its launch mass (see `compute_fragment_count`).

    With a thruster efficiency `eta`, its electric thrusters use the power
    `F g0 Isp / (2 eta)` to give the largest drag force `F` over its life
    (eq. 11 of Crisp et al., "System modelling of very low Earth orbit
    satellites for Earth observation", 2021). A given power is its whole
    power, which its payload and thrusters must not exceed; a power sized
    by the payload's fraction is that of the bus, to which the thrusters'
    power adds. With a power system, its arrays and battery are sized for
    its power (see `size_power_system`, over the beta angles of its life, or
    of all members' of a constellation, unless the power system gives
    them), and the arrays' drag (their drag
    coefficient times their area) adds to that of its drag area (or of its
    ballistic coefficient, at its dry mass before the power system and the
    growth and margin of the mass), which the thrusters' power must also
    hold. A dry mass sized by the payload's fraction is then that of the rest
    of the spacecraft, to which add the power system (its arrays, battery, and
    regulation and distribution), the thrusters (by their specific mass), and
    the tanks (by their fraction of the propellant).

    With loads by activity (`SpacecraftSizing.loads`), the power system is
    sized for their means in daylight and in eclipse, by their duty cycles, and
    the power is their total with all on at once, as at its peak, with the
    thrusters', which its regulation and distribution must pass. The arrays
    and battery so sized give the mean loads, but the charge of the battery in
    an orbit depends on when each load is on (such as a load in daylight beyond
    the power of the arrays, which discharges the battery): see
    `tatc.analysis.compute_energy_balance`, with `PowerSystem.get_supply`.

    The growth allowance and margin of the mass add to a dry mass that the
    sizing gives or sizes, with the hardware above, and the propellant is that
    of the mass with them. The margin of the loads adds to a power or loads that
    the sizing gives or sizes (with the thrusters' power). The spacecraft's own
    dry mass and power are as they are, with any margin they have, so that
    sizing a spacecraft again with its sized resources does not add margins
    twice: a warning says that its own dry mass takes no margin, and its own
    power must cover the loads with theirs. A heavier spacecraft of the
    same drag area decays more slowly, so without propulsion, check that the
    orbit also lasts the life without the margins of the mass.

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
            area (or ballistic coefficient); or if the payload's mass or
            power, by which to size the spacecraft's, is 0.
        ValueError: If a power system has no power to size: neither the
            power, nor the payload's power and fraction of it.
        ValueError: If a load is given without its duty cycle, or a duty cycle
            without its load.
        ValueError: If a thruster efficiency is given without a specific
            impulse.
        OrbitError: If sizing does not model its orbit: a perigee below
            100 km, or, with propulsion, a change of inclination from the
            injection of an orbit of an eccentricity above 0.01, a velocity of
            raising, station-keeping, disposal, or other maneuvers that no finite
            mass of propellant gives, arrays that collect no power at a beta
            angle of the life or whose drag needs more power of the
            thrusters than the arrays give, tanks whose mass grows
            without bound with their propellant, or, with a flux of debris,
            altitudes or an inclination outside its table.

    Example:
        A spacecraft of 150 kg held at 500 km for 5 years::

            from tatc.schemas import CircularOrbit, Satellite
            from tatc.sizing import SpacecraftSizing, size_spacecraft

            sized = size_spacecraft(
                Satellite(
                    name="Imager",
                    orbit=CircularOrbit(mean_altitude=500e3, inclination=97.4),
                ),
                SpacecraftSizing(
                    dry_mass=150,  # kg
                    power=200,  # W
                    design_life=5,  # years
                    drag_area=1,  # square meters
                    specific_impulse=220,  # seconds
                ),
            )
            print(sized.propellant_mass, sized.feasible)
    """
    sizing = SpacecraftSizing() if sizing is None else sizing
    given = (
        SpacecraftResources() if spacecraft.resources is None else spacecraft.resources
    )
    values = _get_values(
        given,
        sizing,
        spacecraft.get_payload_resources(),
        len(spacecraft.instruments),
        design_life,
    )
    orbit = spacecraft.orbit
    start = orbit.get_epoch() if start is None else as_aware(start, "start")
    perigee = _check_orbit(orbit)
    members = _get_member_orbits(spacecraft, sizing)
    power = _size_power(values, sizing, orbit, members, start)

    masses, budget = _size_mass(values, sizing, power, orbit, start, members)
    if (
        budget is not None
        and sizing.thruster_efficiency is not None
        and budget.station_keeping > budget.drag
    ):
        warn(
            "the power of the electric thrusters is that to hold the orbit against "
            + "drag, and leaves out that of its station-keeping, which takes more "
            + "velocity: add their power when they fire to the loads or the power"
        )
    # (the spacecraft's own dry mass is exact)
    dry_mass, propellant = masses.dry, masses.propellant
    lifetime = _get_lifetime(orbit, dry_mass / power.drag, values.life, sizing, start)

    violations: dict[str, float] = {}
    if values.specific_impulse is None:
        violations.update(
            _get_decay_violations(
                lifetime, values.life, sizing.disposal, orbit, perigee
            )
        )
    launch_mass = dry_mass + propellant
    if given.launch_mass is not None:
        if dry_mass > given.launch_mass:
            violations["mass"] = dry_mass / given.launch_mass - 1
        else:
            launch_mass = given.launch_mass
            # (within rounding, as for a launch mass that was sized)
            if dry_mass + propellant > launch_mass * (1 + 1e-12):
                violations["propellant"] = 1 - (launch_mass - dry_mass) / propellant
    # (within rounding, for a power sized for the same loads)
    if power.power is not None and power.use > power.power * (1 + 1e-12):
        violations["power"] = power.use / power.power - 1
    probability, fragments = _get_collision_risk(
        members, sizing, values, power, launch_mass
    )
    return SizedSpacecraft(
        resources=SpacecraftResources(
            **{
                **given.model_dump(),
                "dry_mass": dry_mass,
                "launch_mass": launch_mass,
                "power": power.power,
                "design_life": values.life,
                "drag_area": values.drag_area,
                "drag_coefficient": values.drag_coefficient,
                "specific_impulse": values.specific_impulse,
            }
        ),
        ballistic_coefficient=dry_mass / power.drag,
        lifetime=lifetime,
        budget=budget,
        propellant_mass=propellant,
        payload_power=values.payload_power,
        propulsion_power=power.propulsion,
        power_system=power.system,
        mass_budget=masses,
        power_budget=power.budget,
        collision_probability=probability,
        fragment_count=fragments,
        violations=violations,
    )


@dataclasses.dataclass(frozen=True)
class _Values:
    """
    The values by which to size a spacecraft (see `size_spacecraft`): its
    own, if given, or else the sizing's.
    """

    # pylint: disable=too-many-instance-attributes
    mass: float
    """The dry mass (kg), before the power system and propulsion hardware."""
    sized_mass: bool
    """Whether the dry mass is sized by the payload's fraction (to which the
    power system and propulsion hardware add)."""
    growth: float
    """The growth allowance of the dry mass, as a fraction."""
    margin: float
    """The margin of the dry mass, as a fraction."""
    power: float | None
    """The given power (watts), the whole spacecraft's."""
    own_power: bool
    """Whether the given power is of the spacecraft's own resources, with any
    margin it has."""
    loads: tuple[LoadItem, ...] | None
    """The loads by activity, if given."""
    bus_power: float | None
    """The power (watts) sized by the payload's fraction, without a given
    power, to which the thrusters' power adds."""
    life: float
    """The design life (years)."""
    drag_area: float
    """The drag area (square meters) of the body, given or by the ballistic
    coefficient."""
    drag_coefficient: float | None
    """The drag coefficient."""
    drag: float
    """The drag area times its coefficient (square meters) of the body."""
    specific_impulse: float | None
    """The specific impulse (seconds), or `None` without propulsion."""
    payload_power: float | None
    """The power (watts) of its payload, if given."""


def _get_values(
    given: SpacecraftResources,
    sizing: SpacecraftSizing,
    payload: InstrumentResources,
    n_instruments: int,
    design_life: float | None,
) -> _Values:
    """
    Gets the values by which to size a spacecraft from its resources, its
    sizing, and its payload's resources.
    """
    mass, sized_mass = _get_base_mass(given, sizing, payload.mass)
    own_mass = given.dry_mass is not None
    if own_mass and (sizing.mass_growth or sizing.mass_margin):
        warn(
            "the growth and margin of the mass do not add to the dry mass of the "
            + "spacecraft's own resources, which has any it needs: give an "
            + "estimate in the sizing (`dry_mass`) to add them"
        )
    loads = None
    if sizing.loads is not None:
        # (a copy of a sizing may update one without the other)
        duty = DutyCycles() if sizing.duty is None else sizing.duty
        loads = get_load_items(sizing.loads, duty, payload.power, n_instruments)
    power = _first(given.power, sizing.power)
    bus_power = None
    if (
        power is None
        and loads is None
        and sizing.payload_power_fraction is not None
        and payload.power is not None
    ):
        if payload.power == 0:
            raise ValueError(
                "sizing the power by the payload's fraction requires instruments "
                + "that use power: give the power (in the spacecraft's resources "
                + "or the sizing)"
            )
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
        # (the area holds that drag for a spacecraft sized again, whose own dry
        # mass has the hardware, growth, and margin)
        drag = mass / sizing.ballistic_coefficient
        drag_area = drag / _first(drag_coefficient, DEFAULT_DRAG_COEFFICIENT)
    else:
        raise ValueError(
            "the drag area is not given: give it (in the spacecraft's resources or "
            + "the sizing), or a ballistic coefficient"
        )
    specific_impulse = _first(given.specific_impulse, sizing.specific_impulse)
    if sizing.thruster_efficiency is not None and specific_impulse is None:
        raise ValueError(
            "a thruster efficiency requires a specific impulse: give it (in the "
            + "spacecraft's resources or the sizing)"
        )
    return _Values(
        mass=mass,
        sized_mass=sized_mass,
        growth=0.0 if own_mass else sizing.mass_growth,
        margin=0.0 if own_mass else sizing.mass_margin,
        power=power,
        own_power=given.power is not None,
        loads=loads,
        bus_power=bus_power,
        life=life,
        drag_area=drag_area,
        drag_coefficient=drag_coefficient,
        drag=drag,
        specific_impulse=specific_impulse,
        payload_power=payload.power,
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
    if not payload_mass:
        raise ValueError(
            "sizing the dry mass by the payload's fraction requires the "
            + "masses of its instruments (InstrumentResources.mass), more than 0"
        )
    return payload_mass / sizing.payload_mass_fraction, True


def _get_member_orbits(
    spacecraft: Satellite | BaseConstellation, sizing: SpacecraftSizing
) -> list[AllOrbits]:
    """
    Gets the orbits over which to size a spacecraft: its own, or those of
    the members of a constellation, if its sizing depends on them. The
    members' nodes differ, and so do their beta angles (as of the planes of
    a sun-synchronous constellation, which cross the equator at different
    local times), and each may collide with debris.
    """
    power_system = sizing.power_system
    if isinstance(spacecraft, BaseConstellation) and (
        sizing.debris_flux is not None
        or sizing.station_keeping is not None
        or (power_system is not None and power_system.beta_angle is None)
    ):
        return [member.orbit for member in spacecraft.generate_members()]
    return [spacecraft.orbit]


def _check_orbit(orbit: AllOrbits) -> float:
    """
    Checks that sizing models an orbit (see `size_spacecraft`), and gets its
    perigee altitude (meters above the mean radius).
    """
    eccentricity = orbit.get_eccentricity()
    perigee = orbit.get_semimajor_axis() * (1 - eccentricity) - EARTH_MEAN_RADIUS
    if perigee < MIN_DENSITY_ALTITUDE:
        raise OrbitError(
            f"the perigee ({perigee / 1e3:.4g} km) is below "
            + f"{MIN_DENSITY_ALTITUDE / 1e3:.4g} km, where an orbit reenters"
        )
    return float(perigee)


@dataclasses.dataclass(frozen=True)
class _Power:
    """
    The power of a spacecraft (see `size_spacecraft`).
    """

    power: float | None
    """The whole power (watts), given or sized, if either."""
    propulsion: float | None
    """The power (watts) of its electric thrusters, if any."""
    use: float
    """The power (watts) its payload (or loads by activity) and thrusters use, of
    those given, with the margin of its loads."""
    budget: PowerBudget | None
    """Its loads, if any."""
    system: SizedPowerSystem | None
    """Its arrays and battery, if sized."""
    drag: float
    """The drag area times its coefficient (square meters) of its body and
    arrays."""


def _size_power(
    values: _Values,
    sizing: SpacecraftSizing,
    orbit: AllOrbits,
    members: list[AllOrbits],
    start: datetime,
) -> _Power:
    """
    Sizes the power of a spacecraft: of its electric thrusters, at the
    largest drag over its life, and its arrays and battery (over the beta
    angles of the orbits of each member of a constellation), whose drag adds
    to its body's.
    """
    # the power (watts) of the thrusters per drag area (times its coefficient)
    per_drag = None
    eccentricity = float(orbit.get_eccentricity())
    if values.specific_impulse is not None and sizing.thruster_efficiency is not None:
        per_drag = (
            compute_drag_acceleration(
                get_mean_altitude(orbit),
                orbit.get_inclination(),
                1.0,
                duration=values.life,
                activity=sizing.activity,
                start=start,
                eccentricity=eccentricity if eccentricity > MAX_ECCENTRICITY else 0.0,
            )
            * STANDARD_GRAVITY
            * values.specific_impulse
            / (2 * sizing.thruster_efficiency)
        )
    items = values.loads
    if items is None:
        load = _first(values.power, values.bus_power)
        items = () if load is None else (LoadItem(name="spacecraft", load=load),)
    # the thrusters' power is within a given power, and adds to other loads
    adds = values.loads is not None or values.power is None
    growth = (per_drag or 0.0) if adds else 0.0
    # the spacecraft's own power has any margin it needs
    margin = sizing.load_margin
    if values.own_power and values.loads is None:
        margin = 0.0
    drag, system = values.drag, None
    if sizing.power_system is not None:
        if not items:
            raise ValueError(
                "sizing a power system requires the power: give it (in the "
                + "spacecraft's resources or the sizing), or the payload's fraction "
                + "of it, or loads"
            )
        budget = _add_propulsion(items, growth * drag, margin)
        ranges = [
            sizing.power_system.get_beta_angles(member, values.life, start)
            for member in members
        ]
        worst = get_worst_case(
            sizing.power_system,
            orbit,
            values.life,
            ranges,
            (budget.daylight, budget.eclipse),
            growth * sizing.power_system.drag_coefficient * (1 + margin),
            get_sizing_eclipses(
                sizing.power_system,
                members,
                values.life,
                start,
                # (only propulsion holds a perigee)
                hold_perigee=values.specific_impulse is not None
                and sizing.station_keeping is not None
                and sizing.station_keeping.perigee,
            ),
        )
        drag += sizing.power_system.drag_coefficient * worst.array_area
    propulsion = None if per_drag is None else per_drag * drag
    budget = _add_propulsion(items, propulsion if adds else 0.0, margin)
    if sizing.power_system is not None:
        system = build_power_system(sizing.power_system, orbit, worst, budget.peak)
    # what the power must cover: the loads by activity, or else the payload's
    use = budget.peak
    if values.loads is None:
        use = (values.payload_power or 0.0) + (propulsion or 0.0)
        use *= 1 + sizing.load_margin
    return _Power(
        power=values.power if values.own_power else budget.peak if items else None,
        propulsion=propulsion,
        use=use,
        budget=budget if items else None,
        system=system,
        drag=drag,
    )


def _add_propulsion(
    items: tuple[LoadItem, ...], propulsion: float | None, margin: float
) -> PowerBudget:
    """Gets the budget of loads with those of electric thrusters, if any."""
    if propulsion:
        items = (*items, LoadItem(name="propulsion", load=propulsion))
    return PowerBudget(items=items, margin=margin)


def _get_horizon(life: float, rule: DisposalRule | None) -> float:
    """
    Gets the horizon (years) of the lifetime of an orbit: beyond the life
    and the disposal limit, so that an infinite lifetime exceeds them.
    """
    return max(LIFETIME_HORIZON, life + (0 if rule is None else 2 * rule.limit))


def _get_lifetime(
    orbit: AllOrbits,
    ballistic_coefficient: float,
    life: float,
    sizing: SpacecraftSizing,
    start: datetime,
) -> float:
    """
    Gets the lifetime (years) of the orbit of a spacecraft without
    propulsion, from the start of its life.
    """
    return compute_lifetime(
        orbit.get_semimajor_axis(),
        orbit.get_eccentricity(),
        orbit.get_inclination(),
        ballistic_coefficient,
        activity=sizing.activity,
        start=start,
        horizon=_get_horizon(life, sizing.disposal),
    )


def _get_decay_violations(
    lifetime: float,
    life: float,
    rule: DisposalRule | None,
    orbit: AllOrbits,
    perigee: float,
) -> dict[str, float]:
    """
    Gets the violations of a spacecraft without propulsion: an orbit that
    decays within its life, outlasts its disposal rule's limit, or is below the
    rule's graveyard orbit (see `SizedSpacecraft.violations`).
    """
    violations = {}
    if lifetime < life:
        violations["decay"] = (life - lifetime) / life
    if rule is not None and perigee <= rule.region_altitude:
        if rule.perigee_altitude is not None:
            # a controlled reentry needs propulsion
            violations["disposal"] = 1.0
        elif lifetime - life > rule.limit:
            remaining = min(lifetime, _get_horizon(life, rule)) - life
            violations["disposal"] = (remaining - rule.limit) / rule.limit
    elif rule is not None and get_graveyard_altitude(orbit, rule) is not None:
        # a graveyard orbit needs propulsion
        violations["disposal"] = 1.0
    return violations


def _size_mass(
    values: _Values,
    sizing: SpacecraftSizing,
    power: _Power,
    orbit: AllOrbits,
    start: datetime,
    members: list[AllOrbits],
) -> tuple[MassBudget, DeltaVBudget | None]:
    """
    Sizes the mass of a spacecraft, with the propellant of its propulsion, if
    any, and the velocity budget. A sized dry mass adds the power
    system, the thrusters, and tanks of a fraction of the propellant, and
    the growth allowance and margin multiply it all.
    For a budget, the propellant is linear in the dry mass (see
    `split_budget`: the drag's impulse is the same at any dry mass, and the
    rest scales with it), so the dry mass with its tanks is exact; the budget
    changes with the dry mass only by its disposal (by the ballistic
    coefficient), over which it iterates.
    """
    parts = {
        "spacecraft": values.mass,
        "growth": values.growth,
        "margin": values.margin,
    }
    factor = (1 + values.growth) * (1 + values.margin)
    tank_fraction = 0.0
    if values.sized_mass:
        parts["power_system"] = 0.0 if power.system is None else power.system.mass
        parts["thrusters"] = sizing.thruster_specific_mass * (power.propulsion or 0.0)
        tank_fraction = sizing.tank_fraction * factor
    specific_impulse = values.specific_impulse
    if specific_impulse is None:
        return MassBudget(**parts), None
    held = None
    if sizing.station_keeping is not None:
        # that of the member of a constellation that needs the most
        held = max(
            compute_station_keeping(
                member, values.life, sizing.station_keeping, start
            ).total
            for member in members
        )
    fixed_mass = dry_mass = MassBudget(**parts).dry
    for _ in range(_MAX_MASS_ITERATIONS):
        budget = compute_delta_v_budget(
            orbit,
            dry_mass / power.drag,
            values.life,
            activity=sizing.activity,
            start=start,
            disposal=sizing.disposal,
            injection_altitude=sizing.injection_altitude,
            injection_apogee_altitude=sizing.injection_apogee_altitude,
            injection_inclination=sizing.injection_inclination,
            station_keeping=sizing.station_keeping,
            other=sizing.other_delta_v,
            margin=sizing.margin,
        )
        if held is not None:
            budget = _replace_station_keeping(budget, held, sizing.margin)
        maneuvers, drag_rate, growth = split_budget(budget, specific_impulse)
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
    propellant = mass * maneuvers + drag_propellant
    if values.sized_mass:
        parts["tanks"] = sizing.tank_fraction * propellant
    return MassBudget(**parts, propellant=propellant), budget


def _replace_station_keeping(
    budget: DeltaVBudget, station_keeping: float, margin: float
) -> DeltaVBudget:
    """
    Replaces the velocity of station-keeping of a budget, and so its margin (of a
    fraction of the other velocities).
    """
    if station_keeping == budget.station_keeping:
        return budget
    others = budget.raising + budget.drag + budget.disposal + budget.other
    return budget.model_copy(
        update={
            "station_keeping": station_keeping,
            "margin": margin * (others + station_keeping),
        }
    )


def _get_collision_risk(
    members: list[AllOrbits],
    sizing: SpacecraftSizing,
    values: _Values,
    power: _Power,
    launch_mass: float,
) -> tuple[float | None, float | None]:
    """
    Gets the probability of a collision of a spacecraft (of any member of a
    constellation) with debris over its life, and the fragments of a
    collision at its launch mass, or `None` without a flux of debris.
    """
    flux = sizing.debris_flux
    if flux is None:
        return None, None
    area = sizing.collision_area
    if area is None:
        area = values.drag_area
        if power.system is not None:
            area += power.system.array_area / 2
    # members' orbits mostly differ only in their nodes and anomalies, which
    # their fluxes do not depend on
    orbits: dict[tuple[float, float, float], AllOrbits] = {}
    counts: Counter[tuple[float, float, float]] = Counter()
    for orbit in members:
        elements = (
            orbit.get_semimajor_axis(),
            orbit.get_eccentricity(),
            orbit.get_inclination(),
        )
        orbits.setdefault(elements, orbit)
        counts[elements] += 1
    try:
        total = sum(
            count * flux.get_orbit_flux(orbits[elements])
            for elements, count in counts.items()
        )
    except ValueError as error:
        raise OrbitError(
            f"the flux of debris does not model the orbit: {error}"
        ) from error
    probability = compute_collision_probability(total, area, values.life)
    return probability, compute_fragment_count(launch_mass)
