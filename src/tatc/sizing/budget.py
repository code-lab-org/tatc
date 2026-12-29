"""
Velocity budgets of the orbits of spacecraft and the propellant they need.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime, timedelta
from functools import lru_cache

from pydantic import BaseModel, ConfigDict, Field, computed_field

from .._core.time import as_aware
from .._core.warnings import warn
from ..constants import EARTH_MEAN_RADIUS, EARTH_MU, STANDARD_GRAVITY
from ..schemas.orbit import AllOrbits
from ..utils.atmosphere import (
    MIN_DENSITY_ALTITUDE,
    YEAR_S,
    SolarActivity,
    varies_over_time,
)
from ..utils.decay import compute_drag_delta_v, compute_orbit_lifetime
from ..utils.orbital import compute_hohmann_delta_v
from .orbits import MAX_ECCENTRICITY, OrbitError, get_mean_altitude
from .station_keeping import (
    GEOSYNCHRONOUS_ALTITUDE,
    StationKeeping,
    compute_station_keeping,
    is_geosynchronous,
)

_PERIGEE_TOLERANCE = 1e3
"""The tolerance (meters) of the perigee of a disposal orbit."""

_MAX_EXPONENT = 700.0
"""The largest exponent of the rocket equation whose mass ratio is finite."""


class DisposalRule(BaseModel):
    """
    The rule by which a spacecraft in low Earth orbit is disposed of at the
    end of its life: by lowering its perigee until drag brings it down
    within a time limit (by default, 25 years, the guideline of the
    Inter-Agency Space Debris Coordination Committee, IADC-02-01, and of ISO
    24113; 5 years under the U.S. Federal Communications Commission's rule
    of 2022, FCC 22-74, and ESA's Zero Debris approach), or to a perigee
    altitude low enough to reenter at once (a controlled reentry). Orbits
    whose perigees are above the protected region of low Earth orbit (by
    default, 2000 km) do not reenter: geosynchronous satellites are raised to
    graveyard orbits, by `graveyard_raise`, and others are not disposed of.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    limit: float = Field(
        25.0,
        gt=0,
        description="The longest time (years) after the end of its life that "
        + "a spacecraft may remain in orbit.",
    )
    perigee_altitude: float | None = Field(
        None,
        ge=0,
        description="The perigee altitude (meters above the mean radius) to "
        + "which to lower the orbit for a controlled reentry, or `None` to "
        + "lower it only as far as the time limit requires.",
        examples=[50e3],
    )
    region_altitude: float = Field(
        2000e3,
        gt=0,
        description="The highest perigee altitude (meters above the mean "
        + "radius) of the orbits to dispose of by reentry.",
    )
    graveyard_raise: float | None = Field(
        None,
        ge=0,
        description="The height (meters) above the geosynchronous altitude of the "
        + "graveyard orbit to which to raise a satellite in a near-circular "
        + "geosynchronous orbit (see `compute_graveyard_raise`), or `None` not "
        + "to dispose of it.",
        examples=[300e3],
    )


class DeltaVBudget(BaseModel):
    """
    The velocity budget (meters per second) of a spacecraft's orbit over its
    life (see `compute_delta_v_budget`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    raising: float = Field(
        0.0, ge=0, description="To raise its orbit from its injection by a launch."
    )
    drag: float = Field(
        0.0, ge=0, description="To hold its orbit against drag over its life."
    )
    station_keeping: float = Field(
        0.0,
        ge=0,
        description="To hold its orbit against the pull of the Moon and the Sun and "
        + "the shape of the Earth over its life.",
    )
    disposal: float = Field(0.0, ge=0, description="To dispose of it.")
    other: float = Field(
        0.0, ge=0, description="For other maneuvers, such as collision avoidance."
    )
    margin: float = Field(0.0, ge=0, description="The margin on the others.")

    @computed_field  # type: ignore[prop-decorator]
    @property
    def total(self) -> float:
        """float: The total velocity (meters per second)."""
        return (
            self.raising
            + self.drag
            + self.disposal
            + self.other
            + self.margin
            + self.station_keeping
        )


def compute_propellant_mass(
    dry_mass: float, delta_v: float, specific_impulse: float
) -> float:
    """
    Computes the mass of propellant that gives a spacecraft a velocity, by
    the rocket equation: `dry_mass * (exp(delta_v / (specific_impulse * g0))
    - 1)`, for standard gravity `g0`.

    Args:
        dry_mass (float): The dry mass (kg).
        delta_v (float): The velocity (meters per second).
        specific_impulse (float): The specific impulse (seconds).

    Returns:
        float: The mass of propellant (kg), infinite for a velocity so large
            (relative to the exhaust velocity) that no finite mass gives it.

    Raises:
        ValueError: If a mass or velocity is negative or the specific
            impulse is not positive.
    """
    if dry_mass < 0 or delta_v < 0:
        raise ValueError("the dry mass and velocity must not be negative")
    if specific_impulse <= 0:
        raise ValueError("the specific impulse must be positive")
    ratio = delta_v / (specific_impulse * STANDARD_GRAVITY)
    if ratio > _MAX_EXPONENT:
        return math.inf if dry_mass > 0 else 0.0
    return dry_mass * math.expm1(ratio)


def compute_budget_propellant_mass(
    dry_mass: float, budget: DeltaVBudget, specific_impulse: float
) -> float:
    """
    Computes the mass of propellant of a velocity budget whose velocity of
    holding the orbit against drag is that of the ballistic coefficient at
    the dry mass (as `compute_delta_v_budget` gives it to `size_spacecraft`).
    Holding an orbit against drag takes an impulse, the drag force over the
    life (the dry mass times the drag's velocity), whose propellant is the
    impulse over the exhaust velocity whatever the spacecraft's mass (eq. 9
    of Crisp et al., 2021, https://doi.org/10.1016/j.actaastro.2021.07.004).
    The other velocities take propellant by the rocket equation (see
    `compute_propellant_mass`) in the order of a life: disposal at its end,
    from the dry mass, and raising, station-keeping, and other maneuvers at its
    start, with the propellant of drag and disposal aboard (conservatively, for maneuvers
    during the life). The margin scales each part (and is a maneuver at the
    start of a budget of no other velocity). The rocket equation of the
    budget's total velocity would overstate the propellant of drag by
    `(exp(x) - 1) / x` for propellant `x` times the dry mass.

    Args:
        dry_mass (float): The dry mass (kg).
        budget (DeltaVBudget): The velocity budget.
        specific_impulse (float): The specific impulse (seconds).

    Returns:
        float: The mass of propellant (kg), infinite for a velocity of
            raising, station-keeping, disposal, or other maneuvers so large
            (relative to the exhaust velocity) that no finite mass gives it.

    Raises:
        ValueError: If the dry mass is negative or the specific impulse is
            not positive.
    """
    if dry_mass < 0:
        raise ValueError("the dry mass must not be negative")
    if specific_impulse <= 0:
        raise ValueError("the specific impulse must be positive")
    if dry_mass == 0:
        return 0.0
    maneuvers, drag, growth = _split_budget(budget, specific_impulse)
    return dry_mass * (maneuvers + drag * growth)


def _split_budget(
    budget: DeltaVBudget, specific_impulse: float
) -> tuple[float, float, float]:
    """
    Splits the propellant of a budget (see `compute_budget_propellant_mass`)
    into `dry_mass * (maneuvers + drag * growth)`: the propellant per dry
    mass of its maneuvers by the rocket equation (infinite if no finite mass
    gives them), of holding its orbit against drag (an impulse, the same at
    any dry mass of the budget's ballistic coefficient), and the growth of
    the latter by the maneuvers at the start of the life.
    """
    exhaust = specific_impulse * STANDARD_GRAVITY
    base = (
        budget.raising
        + budget.drag
        + budget.disposal
        + budget.other
        + budget.station_keeping
    )
    scale = 1 + budget.margin / base if base > 0 else 1.0
    start = scale * (budget.raising + budget.other + budget.station_keeping) + (
        budget.margin if base == 0 else 0
    )
    exponent = (start + scale * budget.disposal) / exhaust
    if exponent > _MAX_EXPONENT:
        return math.inf, 0.0, 1.0
    return (
        math.expm1(exponent),
        scale * budget.drag / exhaust,
        math.exp(start / exhaust),
    )


def compute_transfer_delta_v(
    altitude: float, other_altitude: float, inclination_change: float = 0.0
) -> float:
    """
    Computes the velocity of a transfer between circular orbits, such as of
    a satellite reconfigured from one shell of a constellation to another
    (see `tatc.tradespace.Stage`): a Hohmann transfer between their
    altitudes, and a change of inclination at the higher one (where it costs
    least, `2 v sin(di / 2)` at its circular velocity `v`). A change of the
    right ascension of the ascending node is left to the differential
    precession of the orbits (by drift), which takes time but no velocity.
    Add it to a budget's other maneuvers (see `SpacecraftSizing.other_delta_v`)
    to size the propellant of a satellite that may be reconfigured.

    Args:
        altitude (float): The altitude (meters above the mean radius) of the
            first orbit.
        other_altitude (float): The altitude (meters) of the other orbit.
        inclination_change (float): The change of inclination (degrees).

    Returns:
        float: The velocity (meters per second).

    Raises:
        ValueError: If an altitude is negative.
    """
    if altitude < 0 or other_altitude < 0:
        raise ValueError("the altitudes must not be negative")
    radius = EARTH_MEAN_RADIUS + altitude
    other = EARTH_MEAN_RADIUS + other_altitude
    transfer = float(compute_hohmann_delta_v(radius, other))
    higher = math.sqrt(EARTH_MU / max(radius, other))
    plane = 2 * higher * math.sin(math.radians(abs(inclination_change)) / 2)
    return transfer + plane


def _get_apsis_speed(radius: float, other_radius: float) -> float:
    """
    Gets the speed at an apsis of a radius of an orbit whose other apsis is at
    another radius.
    """
    return math.sqrt(EARTH_MU * (2 / radius - 2 / (radius + other_radius)))


def compute_injection_delta_v(
    orbit: AllOrbits,
    altitude: float,
    apogee_altitude: float | None = None,
    inclination: float | None = None,
) -> float:
    """
    Computes the velocity to raise a satellite to its orbit from the one in which
    a launch injects it, such as a geostationary transfer orbit: the least of two
    burns at the apsides, first at the perigee of its injection and then at the
    apogee of its orbit, or first at the apogee of its injection and then at the
    perigee of its orbit. A change of inclination is combined with either of the
    burns, whichever takes less, and requires that the apsides of the transfer be at
    its nodes, as those of a geostationary transfer orbit are. The apsides of the
    injection of an orbit that is not near-circular are taken to be along its own.

    The burns are at once, as of chemical thrusters: electric thrusters, which
    raise an orbit over months, need more velocity.

    Args:
        orbit (AllOrbits): The orbit.
        altitude (float): The altitude (meters above the mean radius) of the
            perigee of its injection.
        apogee_altitude (float | None): The altitude (meters) of the apogee of its
            injection, or `None` for a circular orbit.
        inclination (float | None): The inclination (degrees) of its injection, or
            `None` for its own.

    Returns:
        float: The velocity (meters per second).

    Raises:
        OrbitError: If the inclination changes for an orbit that is not
            near-circular, whose apsides are mostly not at its nodes (a
            `ValueError`).
        ValueError: If the altitude is negative or above that of the apogee.
    """
    if altitude < 0:
        raise ValueError("the injection altitude must not be negative")
    apogee_altitude = altitude if apogee_altitude is None else apogee_altitude
    if apogee_altitude < altitude:
        raise ValueError(
            "the apogee of the injection must not be below its perigee, "
            + f"{altitude / 1e3:.4g} km"
        )
    semimajor_axis = float(orbit.get_semimajor_axis())
    eccentricity = float(orbit.get_eccentricity())
    if eccentricity <= MAX_ECCENTRICITY:
        eccentricity = 0.0
    change = 0.0
    if inclination is not None:
        change = math.radians(abs(inclination - orbit.get_inclination()))
    if change > 0 and eccentricity > 0:
        raise OrbitError(
            "the change of inclination from the injection is modeled for "
            + "near-circular orbits: give the velocity as that of other maneuvers"
        )
    injected = (EARTH_MEAN_RADIUS + altitude, EARTH_MEAN_RADIUS + apogee_altitude)
    final = (semimajor_axis * (1 - eccentricity), semimajor_axis * (1 + eccentricity))

    def burn(radius: float, before: float, after: float, turn: float) -> float:
        # at an apsis, from one other apsis to another
        first = _get_apsis_speed(radius, before)
        second = _get_apsis_speed(radius, after)
        square = (first - second) ** 2 + 4 * first * second * math.sin(turn / 2) ** 2
        return math.sqrt(square)

    options = []
    for start, end in ((0, 1), (1, 0)):
        # from the injection's apsis `start` to the orbit's apsis `end`
        apsis, other = injected[start], injected[1 - start]
        target, last = final[end], final[1 - end]
        for turn in (0.0, change):
            options.append(
                burn(apsis, other, target, change - turn)
                + burn(target, apsis, last, turn)
            )
    return min(options)


def compute_graveyard_raise(area_to_mass: float, reflectivity: float = 2.0) -> float:
    """
    Computes the least height of a graveyard orbit above the geosynchronous
    altitude, `235 km + 1000 km Cr A / m`, from which a satellite does not return to
    within 200 km of it by the pull of the Moon and the Sun and the pressure of
    sunlight (Recommendation ITU-R S.1003-2, for eccentricities below 0.003, and
    the guidelines of the Inter-Agency Space Debris Coordination Committee).

    Args:
        area_to_mass (float): The area (square meters) that the satellite exposes to
            the sun, with its solar arrays, over its dry mass (kg): typically
            0.01 to 0.1.
        reflectivity (float): The coefficient `Cr` of the pressure of sunlight, from
            1 (absorbed) to 2 (reflected, the default, which raises it the most).

    Returns:
        float: The height (meters), for `DisposalRule.graveyard_raise`.

    Raises:
        ValueError: If the area is negative or the reflectivity is not from 1 to 2.
    """
    if area_to_mass < 0:
        raise ValueError("the area over the mass must not be negative")
    if not 1 <= reflectivity <= 2:
        raise ValueError(f"the reflectivity must be from 1 to 2, not {reflectivity}")
    return 235e3 + 1000e3 * reflectivity * area_to_mass


def compute_disposal_delta_v(
    altitude: float,
    inclination: float,
    ballistic_coefficient: float,
    *,
    rule: DisposalRule | None = None,
    activity: SolarActivity = "moderate",
    start: datetime | None = None,
) -> float:
    """
    Computes the velocity to dispose of a spacecraft in a circular orbit by a
    rule (see `DisposalRule`): to lower its perigee to the rule's perigee
    altitude, if given; or else none if drag brings it down within the
    rule's time limit, and otherwise to lower its perigee to the highest
    altitude (within 1 km) from which drag brings it down within the limit
    (see `tatc.utils.compute_orbit_lifetime`).

    Args:
        altitude (float): The altitude (meters above the mean radius).
        inclination (float): The inclination (degrees).
        ballistic_coefficient (float): The ballistic coefficient (kg/m^2) of
            the spacecraft at its disposal.
        rule (DisposalRule | None): The rule, or `None` for the default rule.
        activity (SolarActivity): The solar activity after its disposal.
        start (datetime.datetime | None): The time of its disposal, required
            for a solar cycle or a history.

    Returns:
        float: The velocity (meters per second).
    """
    rule = DisposalRule() if rule is None else rule
    start = None if start is None else as_aware(start, "start")
    if altitude > rule.region_altitude:
        return 0.0
    return _get_disposal_delta_v(
        altitude, 0.0, inclination, ballistic_coefficient, rule, activity, start
    )


def _get_disposal_delta_v(
    altitude: float,
    eccentricity: float,
    inclination: float,
    ballistic_coefficient: float,
    rule: DisposalRule,
    activity: SolarActivity,
    start: datetime | None,
) -> float:
    """
    Gets the velocity to dispose of a spacecraft (see
    `compute_disposal_delta_v`) whose perigee is in the rule's region.
    """
    # pylint: disable=too-many-positional-arguments
    if not varies_over_time(activity):
        start = None  # the same for any start
    return _compute_disposal_delta_v(
        float(altitude),
        float(eccentricity),
        float(inclination),
        float(ballistic_coefficient),
        rule,
        activity,
        start,
    )


@lru_cache(maxsize=4096)
def _compute_disposal_delta_v(
    altitude: float,
    eccentricity: float,
    inclination: float,
    ballistic_coefficient: float,
    rule: DisposalRule,
    activity: SolarActivity,
    start: datetime | None,
) -> float:
    """
    Computes the velocity to dispose of a spacecraft (see
    `compute_disposal_delta_v`), whose searches of perigees are cached for
    the many spacecraft that share orbits and properties. The perigee of an
    eccentric orbit, of a semimajor axis at an altitude, is lowered at its apogee.
    """
    # pylint: disable=too-many-positional-arguments
    radius = EARTH_MEAN_RADIUS + altitude
    if eccentricity > 0:
        altitude = radius * (1 - eccentricity) - EARTH_MEAN_RADIUS  # of its perigee
        radius *= 1 + eccentricity  # of its apogee
    speed = _get_apsis_speed(radius, EARTH_MEAN_RADIUS + altitude)

    def lowering(perigee: float) -> float:
        return speed - _get_apsis_speed(radius, EARTH_MEAN_RADIUS + perigee)

    if rule.perigee_altitude is not None:
        if rule.perigee_altitude >= altitude:
            return 0.0
        return lowering(rule.perigee_altitude)

    def lifetime(perigee: float) -> float:
        perigee_radius = EARTH_MEAN_RADIUS + perigee
        return compute_orbit_lifetime(
            (radius + perigee_radius) / 2,
            (radius - perigee_radius) / (radius + perigee_radius),
            inclination,
            ballistic_coefficient,
            activity=activity,
            start=start,
            horizon=rule.limit,
        )

    if lifetime(altitude) <= rule.limit:
        return 0.0
    # the highest perigee (lower) that comes down within the limit, and the
    # lowest (upper) that does not
    lower, upper = MIN_DENSITY_ALTITUDE, altitude
    while upper - lower > _PERIGEE_TOLERANCE:
        middle = (lower + upper) / 2
        if lifetime(middle) <= rule.limit:
            lower = middle
        else:
            upper = middle
    return lowering(lower)


def get_graveyard_altitude(orbit: AllOrbits, rule: DisposalRule) -> float | None:
    """
    Gets the altitude of the graveyard orbit to which a disposal rule raises a
    satellite.

    Args:
        orbit (AllOrbits): The orbit of the satellite.
        rule (DisposalRule): The rule.

    Returns:
        float | None: The altitude (meters above the mean radius), or `None` if the
            rule raises it to none: its orbit is not geosynchronous, or is already
            as high.
    """
    if rule.graveyard_raise is None or not is_geosynchronous(orbit):
        return None
    altitude = GEOSYNCHRONOUS_ALTITUDE + rule.graveyard_raise
    return altitude if altitude > get_mean_altitude(orbit) else None


def compute_delta_v_budget(
    orbit: AllOrbits,
    ballistic_coefficient: float,
    design_life: float,
    *,
    activity: SolarActivity = "moderate",
    start: datetime | None = None,
    disposal: DisposalRule | None = DisposalRule(),
    injection_altitude: float | None = None,
    injection_apogee_altitude: float | None = None,
    injection_inclination: float | None = None,
    station_keeping: StationKeeping | None = None,
    other: float = 0.0,
    margin: float = 0.0,
) -> DeltaVBudget:
    """
    Computes the velocity budget of a spacecraft over its life: to raise its
    orbit from that in which a launch injects it (a Hohmann transfer from a
    circular orbit to another, see `compute_injection_delta_v`), to hold its orbit
    against drag (see `tatc.utils.compute_drag_delta_v`) and, with
    `station_keeping`, against the pull of the Moon and the Sun and the shape of
    the Earth (see `compute_station_keeping`), to dispose of it at the end of its
    life, for other maneuvers, and a margin on these. Its orbit is held for its
    life, so that the solar activity of its disposal is that at the end of its life.
    An orbit of an eccentricity of at most 0.01 (see `MAX_ECCENTRICITY`) is taken as
    circular at its mean altitude.

    A spacecraft whose perigee is in the region of the rule of its disposal is
    disposed of by lowering its perigee, at its apogee (see
    `compute_disposal_delta_v`). Drag alone brings it down in the limit of the rule:
    the Moon and the Sun also raise or lower the perigees of highly elliptical
    orbits, which may shorten or prolong their lives. A geosynchronous satellite is
    raised to the graveyard orbit of the rule, if given. The rule disposes of no
    others above its region.

    Satellites that rise above low Earth orbit need station-keeping, and those that
    stay above it a disposal that reentry does not give. A warning says which of these
    the budget leaves out, unless it has `other` maneuvers, for which to give their
    velocity, or no rule of disposal (`None`).

    Args:
        orbit (AllOrbits): The orbit.
        ballistic_coefficient (float): The ballistic coefficient (kg/m^2).
        design_life (float): The life (years) for which the orbit is held.
        activity (SolarActivity): The solar activity.
        start (datetime.datetime | None): The start of its life, by default
            the epoch of the orbit (as of a solar cycle).
        disposal (DisposalRule | None): The rule of its disposal, or `None`
            not to dispose of it.
        injection_altitude (float | None): The altitude (meters above the mean
            radius) of the orbit into which a launch injects it (of its perigee),
            or `None` for its own orbit.
        injection_apogee_altitude (float | None): The altitude (meters) of the
            apogee of its injection, or `None` for a circular orbit.
        injection_inclination (float | None): The inclination (degrees) of its
            injection, or `None` for its own.
        station_keeping (StationKeeping | None): Which elements of its orbit to
            hold, or `None` for none (but its altitude against drag).
        other (float): The velocity (meters per second) of other maneuvers.
        margin (float): The margin, as a fraction of the other velocities.

    Returns:
        DeltaVBudget: The budget.

    Raises:
        OrbitError: If the inclination changes from the injection of an orbit
            that is not near-circular (a `ValueError`).
        ValueError: If the design life, a velocity, or the injection altitude
            is negative, an apogee or inclination of the injection is without its
            altitude, or the altitude (of the perigee) is below 100 km.

    Example:
        A geostationary satellite for 15 years, from a transfer orbit::

            from tatc.schemas import GeosynchronousOrbit
            from tatc.sizing import DisposalRule, StationKeeping, compute_delta_v_budget

            budget = compute_delta_v_budget(
                GeosynchronousOrbit(longitude=-75),
                ballistic_coefficient=50,  # kg per square meter
                design_life=15,  # years
                injection_altitude=250e3,  # m, of its perigee
                injection_apogee_altitude=35786e3,  # m
                injection_inclination=27,  # degrees
                station_keeping=StationKeeping(),
                disposal=DisposalRule(graveyard_raise=300e3),  # m
            )
            print(budget.raising, budget.station_keeping, budget.disposal)
    """
    if design_life < 0 or other < 0 or margin < 0:
        raise ValueError(
            "the design life, other velocity, and margin must not be negative"
        )
    if injection_altitude is not None and injection_altitude < 0:
        raise ValueError("the injection altitude must not be negative")
    if injection_altitude is None and (
        injection_apogee_altitude is not None or injection_inclination is not None
    ):
        raise ValueError(
            "the apogee and inclination of the injection need its altitude (of its "
            + "perigee)"
        )
    radius = orbit.get_semimajor_axis()
    # (a near-circular orbit is taken as circular)
    eccentricity = float(orbit.get_eccentricity())
    if eccentricity <= MAX_ECCENTRICITY:
        eccentricity = 0.0
    altitude = get_mean_altitude(orbit)
    inclination = orbit.get_inclination()
    start = orbit.get_epoch() if start is None else as_aware(start, "start")
    raising = 0.0
    if injection_altitude is not None:
        if (
            injection_apogee_altitude is None
            and injection_inclination is None
            and eccentricity == 0
        ):
            raising = float(
                compute_hohmann_delta_v(EARTH_MEAN_RADIUS + injection_altitude, radius)
            )
        else:
            raising = compute_injection_delta_v(
                orbit,
                injection_altitude,
                injection_apogee_altitude,
                injection_inclination,
            )
    drag = compute_drag_delta_v(
        altitude,
        inclination,
        ballistic_coefficient,
        design_life,
        activity=activity,
        start=start,
        eccentricity=eccentricity,
    )
    held = (
        0.0
        if station_keeping is None
        else compute_station_keeping(orbit, design_life, station_keeping, start).total
    )
    perigee = radius * (1 - orbit.get_eccentricity()) - EARTH_MEAN_RADIUS
    apogee = radius * (1 + eccentricity) - EARTH_MEAN_RADIUS
    disposed, is_disposed = 0.0, True
    if disposal is not None:
        if perigee <= disposal.region_altitude:
            disposed = _get_disposal_delta_v(
                altitude,
                eccentricity,
                inclination,
                ballistic_coefficient,
                disposal,
                activity,
                start + timedelta(seconds=design_life * YEAR_S),
            )
        elif disposal.graveyard_raise is not None and is_geosynchronous(orbit):
            graveyard = get_graveyard_altitude(orbit, disposal)
            if graveyard is not None:
                disposed = float(
                    compute_hohmann_delta_v(radius, EARTH_MEAN_RADIUS + graveyard)
                )
        else:
            is_disposed = False
        is_high = perigee > disposal.region_altitude or (
            eccentricity > 0 and apogee > disposal.region_altitude
        )
        if other == 0 and is_high:
            _warn_left_out(orbit, station_keeping is not None, is_disposed)
    return DeltaVBudget(
        raising=raising,
        drag=drag,
        station_keeping=held,
        disposal=disposed,
        other=other,
        margin=margin * (raising + drag + disposed + other + held),
    )


def _warn_left_out(orbit: AllOrbits, is_held: bool, is_disposed: bool) -> None:
    """
    Warns of what the budget of an orbit above low Earth orbit leaves out:
    station-keeping, or its disposal.
    """
    parts, remedies = [], []
    if not is_held:
        parts.append("station-keeping")
        remedies.append("a `StationKeeping` (station_keeping)")
    if not is_disposed:
        if is_geosynchronous(orbit):
            parts.append("disposal to a graveyard orbit")
            remedies.append("the raise of a graveyard orbit (graveyard_raise)")
        else:
            parts.append("disposal")
    if not parts:
        return
    remedies.append(
        ("their velocity" if len(parts) > 1 else "its velocity")
        + " as that of other maneuvers (other_delta_v of SpacecraftSizing)"
    )
    warn(
        f"the velocity budget of an orbit at {get_mean_altitude(orbit) / 1e3:.0f} km "
        + f"leaves out {' and '.join(parts)}, which satellites above low Earth orbit "
        + f"need: give {', '.join(remedies)}, or no disposal rule (None) to leave "
        + ("them" if len(parts) > 1 else "it")
        + " out"
    )
