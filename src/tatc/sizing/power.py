"""
Sizing of the electrical power systems of spacecraft: solar arrays that
power their loads in daylight and charge batteries that power them in
eclipse, over the beta angles of their orbits over their lives.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import math
from collections.abc import Iterable
from datetime import datetime
from typing import Annotated, Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, field_validator

from .._core.time import as_aware
from ..schemas.orbit import AllOrbits
from ..schemas.power import PowerSupply
from ..utils._arrays import to_float
from .eclipses import (  # pylint: disable=unused-import
    EccentricEclipses,
    compute_beta_angle,
    compute_beta_angle_range,
    compute_beta_eclipses,
    compute_eclipse_fraction,
    compute_life_eclipses,
    compute_longest_eclipse_fraction,  # (kept importable from here)
)
from .loads import (  # pylint: disable=unused-import
    Duty,  # (these are kept importable from here)
    DutyCycles,
    LoadItem,
    PowerBudget,
)
from .orbits import MAX_ECCENTRICITY, OrbitError, get_mean_altitude

SOLAR_IRRADIANCE = 1361.0
"""float: The mean total solar irradiance (W/m^2) at 1 au (Kopp and Lean,
"A new, lower value of total solar irradiance", 2011)."""


ArrayOrientation = Literal["horizontal", "rolling"]
"""The orientation of solar arrays along the flow, which add little drag:
`"horizontal"`, fixed in the local horizontal plane (and lit on either
side), or `"rolling"`, rolled about the flow to face the sun (see
`compute_orientation_factor`)."""


def compute_orientation_factor(
    orientation: ArrayOrientation,
    beta_angle: float | npt.ArrayLike,
    eclipse_fraction: float | npt.ArrayLike,
) -> float | npt.NDArray:
    """
    Computes the mean factor of the power of solar arrays along the flow
    for their orientation to the sun, over the arc of the orbit in daylight,
    at a beta angle `beta` and an angle `theta` of the orbit from the point
    nearest the sun. Arrays fixed in the local horizontal plane (and lit on
    either side) collect `cos(beta) |cos(theta)|`, which is least at large
    beta angles; arrays rolled about the flow to face the sun collect
    `sqrt(1 - cos(beta) ** 2 sin(theta) ** 2)`, which is least at a beta
    angle of 0. At a beta angle of 0 both are `|cos(theta)|`, whose mean in
    daylight is `(2 - sin(pi f)) / (pi (1 - f))` for an eclipse fraction `f`
    (0.556 at 330 km). Eq. (4) of Crisp et al. ("System modelling of very
    low Earth orbit satellites for Earth observation", 2021) gives its mean
    over the whole orbit, `2 / pi` (0.637), which includes the arc in
    eclipse, where `|cos(theta)|` is largest but the arrays give no power.

    Args:
        orientation (ArrayOrientation): The orientation of the arrays:
            `"horizontal"` or `"rolling"`.
        beta_angle (float | numpy.typing.ArrayLike): The beta angle
            (degrees).
        eclipse_fraction (float | numpy.typing.ArrayLike): The fraction of
            the orbit in eclipse.

    Returns:
        float | numpy.typing.NDArray: The mean factor of the arrays' power
            in daylight.

    Raises:
        ValueError: If the orientation is not known.
    """
    degrees = np.asarray(beta_angle, dtype=float)
    beta = np.radians(degrees)
    # half the arc in daylight
    half = np.pi * (1 - np.asarray(eclipse_fraction, dtype=float))
    if orientation == "horizontal":
        # the integral of |cos(theta)| from 0 to half the arc in daylight
        integral = np.where(half > np.pi / 2, 2 - np.sin(half), np.sin(half))
        # exactly no power with the sun normal to the orbit
        factor = np.where(np.abs(degrees) < 90, np.cos(beta), 0.0) * integral / half
    elif orientation == "rolling":
        # pylint: disable-next=import-outside-toplevel,no-name-in-module
        from scipy.special import ellipeinc

        factor = ellipeinc(half, np.cos(beta) ** 2) / half
    else:
        raise ValueError(
            f"unknown orientation of arrays {orientation!r}; "
            + "expected 'horizontal' or 'rolling'"
        )
    return to_float(factor)


def _check_beta_angle(
    beta_angle: float | tuple[float, float] | None,
) -> float | tuple[float, float] | None:
    """
    Checks that a beta angle, or a range of them, is of magnitudes from 0 to
    90 degrees, least first.
    """
    angles = (beta_angle,) if isinstance(beta_angle, (int, float)) else beta_angle
    if angles is not None:
        if any(not 0 <= angle <= 90 for angle in angles):
            raise ValueError(
                f"beta angles are magnitudes from 0 to 90 degrees, not {beta_angle}"
            )
        if len(angles) == 2 and angles[0] > angles[1]:
            raise ValueError(
                f"a range of beta angles is the least first, not {beta_angle}"
            )
    return beta_angle


class PowerSystem(BaseModel):
    """
    The assumptions by which to size the electrical power system of a
    spacecraft (see `size_power_system`): solar arrays that power its load in
    daylight and charge a battery that powers it in eclipse (the methods of
    Wertz and Larson, "Space Mission Analysis and Design", 3rd ed., 1999,
    section 11.4). TAT-C gives no default efficiency, specific power,
    specific energy, or depth of discharge: a study states its own, with
    their sources. Its defaults of the efficiencies of the paths of power
    are those of direct energy transfer. Its regulation and distribution
    (such as power control units and harness) have a fixed mass and a mass
    per watt of the load, by default none.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    efficiency: float = Field(
        ..., gt=0, le=1, description="The efficiency of the solar arrays."
    )
    specific_power: float = Field(
        ...,
        gt=0,
        description="The specific power (W/kg) of the solar arrays: their power "
        + "at the start of life, facing the sun, over their mass.",
    )
    specific_energy: float = Field(
        ...,
        gt=0,
        description="The specific energy (Wh/kg) of the battery: its capacity "
        + "over its mass.",
    )
    orientation_factor: Annotated[float, Field(gt=0, le=1)] | ArrayOrientation = Field(
        1.0,
        description="The mean factor of the arrays' power in daylight for their "
        + "orientation to the sun: 1 for arrays that track the sun, less for "
        + "fixed arrays, or the orientation of arrays along the flow, "
        + "`horizontal` or `rolling` (see `compute_orientation_factor`), whose "
        + "factor varies with the beta angle.",
    )
    degradation: float = Field(
        0.0,
        ge=0,
        lt=1,
        description="The fraction of the arrays' power lost each year.",
    )
    depth_of_discharge: float = Field(
        ...,
        gt=0,
        le=1,
        description="The fraction of the battery's capacity that powers an "
        + "eclipse, which its cycles over the life limit (each orbit's eclipse "
        + "is a cycle).",
    )
    daylight_efficiency: float = Field(
        0.85,
        gt=0,
        le=1,
        description="The efficiency of the path of power from the arrays to the "
        + "load in daylight.",
    )
    eclipse_efficiency: float = Field(
        0.65,
        gt=0,
        le=1,
        description="The efficiency of the path of power from the arrays, "
        + "through the battery, to the load in eclipse.",
    )
    discharge_efficiency: float = Field(
        0.9,
        gt=0,
        le=1,
        description="The efficiency of the path of power from the battery to "
        + "the load.",
    )
    irradiance: float = Field(
        SOLAR_IRRADIANCE,
        gt=0,
        description="The solar irradiance (W/m^2).",
    )
    drag_coefficient: float = Field(
        0.0,
        ge=0,
        description="The drag coefficient of the arrays, per area of the arrays, "
        + "which adds their drag to that of the body.",
    )
    beta_angle: float | tuple[float, float] | None = Field(
        None,
        description="The magnitude of the beta angle (degrees) at which to size, "
        + "the least and greatest magnitudes between which to size at the worst, "
        + "or `None` for those of the orbit over the life (see "
        + "`compute_beta_angle_range`).",
    )
    fixed_mass: float = Field(
        0.0,
        ge=0,
        description="The mass (kg) of the regulation and distribution of power "
        + "that does not grow with the load.",
    )
    distribution_specific_mass: float = Field(
        0.0,
        ge=0,
        description="The mass (kg/W) of the regulation and distribution of power "
        + "per watt of the load they pass: with loads by activity, that with every "
        + "load on at once.",
    )

    _check_beta = field_validator("beta_angle")(_check_beta_angle)

    def get_beta_angles(
        self, orbit: AllOrbits, life: float, start: datetime | None = None
    ) -> tuple[float, float]:
        """
        Gets the least and greatest magnitudes of the beta angle (degrees)
        for which to size: its own, if given, or else those of the orbit
        over a life (see `compute_beta_angle_range`).

        Args:
            orbit (AllOrbits): The orbit.
            life (float): The life (years).
            start (datetime.datetime | None): The start of the life, by
                default the epoch of the orbit.

        Returns:
            tuple[float, float]: The least and greatest magnitudes.
        """
        if self.beta_angle is None:
            return compute_beta_angle_range(orbit, life, start)
        if isinstance(self.beta_angle, tuple):
            return self.beta_angle
        return (self.beta_angle, self.beta_angle)

    def get_orientation_factor(
        self, beta_angle: float | npt.ArrayLike, eclipse_fraction: float | npt.ArrayLike
    ) -> float | npt.NDArray:
        """
        Gets the mean factor of the arrays' power in daylight for their
        orientation to the sun: its own, or that of arrays along the flow
        at a beta angle and an eclipse (see `compute_orientation_factor`).

        Args:
            beta_angle (float | numpy.typing.ArrayLike): The beta angle
                (degrees).
            eclipse_fraction (float | numpy.typing.ArrayLike): The fraction
                of the orbit in eclipse.

        Returns:
            float | numpy.typing.NDArray: The factor.
        """
        if isinstance(self.orientation_factor, str):
            return compute_orientation_factor(
                self.orientation_factor, beta_angle, eclipse_fraction
            )
        return self.orientation_factor

    def get_array_power(
        self,
        load: float,
        eclipse_fraction: float | npt.ArrayLike,
        eclipse_load: float | None = None,
    ) -> float | npt.NDArray:
        """
        Gets the power the arrays must give in daylight to power a load in
        daylight and to charge the battery to power it in eclipse.

        Args:
            load (float): The mean load (watts), in daylight and eclipse.
            eclipse_fraction (float | numpy.typing.ArrayLike): The fraction
                of the orbit in eclipse.
            eclipse_load (float | None): The mean load (watts) in eclipse, if
                it differs from that in daylight, or `None`.

        Returns:
            float | numpy.typing.NDArray: The power (watts) at the end of
                life.
        """
        daylight = 1 - np.asarray(eclipse_fraction, dtype=float)
        if eclipse_load is not None and eclipse_load != load:
            return to_float(
                eclipse_load * (1 - daylight) / self.eclipse_efficiency / daylight
                + load / self.daylight_efficiency
            )
        power = (
            load
            * (
                (1 - daylight) / self.eclipse_efficiency
                + daylight / self.daylight_efficiency
            )
            / daylight
        )
        return to_float(power)

    def get_area_per_power(
        self, altitude: float, beta_angle: float | npt.ArrayLike, life: float
    ) -> float | npt.NDArray:
        """
        Gets the area of the arrays per watt of load at the end of a life,
        at a beta angle (and its eclipse, see `compute_eclipse_fraction`):
        infinite for arrays that collect no power there.

        Args:
            altitude (float): The altitude (meters) above the mean radius.
            beta_angle (float | numpy.typing.ArrayLike): The beta angle
                (degrees).
            life (float): The life (years).

        Returns:
            float | numpy.typing.NDArray: The area (square meters per watt).
        """
        fraction = compute_eclipse_fraction(altitude, beta_angle)
        return self._get_area_per_power(
            fraction, self.get_orientation_factor(beta_angle, fraction), life
        )

    def _get_area_per_power(
        self,
        fraction: float | npt.ArrayLike,
        orientation_factor: float | npt.ArrayLike,
        life: float,
    ) -> float | npt.NDArray:
        """
        Gets the area of the arrays per watt of load at the end of a life, for
        the fraction of the orbit in eclipse and their mean factor in daylight.
        """
        end_of_life = (1 - self.degradation) ** life
        collected = (
            self.irradiance
            * self.efficiency
            * np.asarray(orientation_factor)
            * end_of_life
        )
        with np.errstate(divide="ignore"):
            area = np.where(
                collected > 0, self.get_array_power(1.0, fraction) / collected, np.inf
            )
        return to_float(area)

    def get_worst_beta_angle(
        self, altitude: float, beta_angles: tuple[float, float], life: float
    ) -> float:
        """
        Gets the beta angle, between the least and greatest magnitudes, at
        which the arrays need the largest area per watt of load (see
        `get_area_per_power`), searched in steps of a quarter of a degree:
        the least for arrays of a fixed factor or rolled to face the sun,
        whose eclipse is longest there, but often the greatest for arrays
        fixed in the local horizontal plane.

        Args:
            altitude (float): The altitude (meters) above the mean radius.
            beta_angles (tuple[float, float]): The least and greatest
                magnitudes of the beta angle (degrees).
            life (float): The life (years).

        Returns:
            float: The beta angle (degrees).
        """
        angles = _get_beta_grid(beta_angles)
        return float(angles[np.argmax(self.get_area_per_power(altitude, angles, life))])

    def get_supply(
        self,
        sized: SizedPowerSystem,
        orbit: AllOrbits,
        initial_charge: float = 1.0,
        *,
        beta_angle: float | None = None,
        start: datetime | None = None,
        hold_perigee: bool = False,
    ) -> PowerSupply:
        """
        Gets the arrays and battery sized by these assumptions as the supply
        of a satellite in operation (see
        `tatc.analysis.compute_energy_balance`). The power of the arrays is
        that of their area at the end of life. That of arrays whose
        orientation to the sun varies with the beta angle (`horizontal` or
        `rolling`) is that at the beta angle of the period to analyze, which
        may give much more or less than that for which they are sized.

        Args:
            sized (SizedPowerSystem): The sized power system (see
                `size_power_system`).
            orbit (AllOrbits): The orbit for which it is sized.
            initial_charge (float): The charge of the battery at the start,
                as a fraction of its capacity.
            beta_angle (float | None): The beta angle (degrees) of the period
                to analyze, or `None` for that of the orbit at its start (as it
                must be for an orbit that is not near-circular, whose eclipses
                do not depend on it alone).
            start (datetime.datetime | None): The start of the period to
                analyze, by default the epoch of the orbit.
            hold_perigee (bool): Whether station-keeping holds the argument of
                perigee of an orbit that is not near-circular from its epoch to
                the start (see `StationKeeping.perigee`). The energy balance
                propagates the orbit, whose perigee drifts: give it the orbit
                as it is at the start.

        Returns:
            PowerSupply: The supply.

        Raises:
            ValueError: If the system is sized for no load, and so has no
                battery, or for an orbit without eclipse; or if a beta angle
                is given for an orbit that is not near-circular, or the system
                was not sized for such an orbit (without an
                `array_orientation_factor`) and its arrays' orientation to the
                sun varies.
        """
        if sized.battery_capacity <= 0:
            raise ValueError(
                "the sized power system has no battery: it is sized for no load or "
                + "no eclipse"
            )
        altitude = get_mean_altitude(orbit)
        eccentric = orbit.get_eccentricity() > MAX_ECCENTRICITY
        if eccentric and beta_angle is not None:
            raise ValueError(
                "the eclipses of an orbit that is not near-circular do not depend "
                + "on the beta angle alone: give the start of the period instead"
            )
        eclipse = sized.array_eclipse_fraction
        if eclipse is None:
            eclipse = compute_eclipse_fraction(altitude, sized.beta_angle)
        power = float(self.get_array_power(sized.load, eclipse, sized.eclipse_load))
        if isinstance(self.orientation_factor, str) and eccentric:
            if sized.array_orientation_factor is None:
                raise ValueError(
                    "the sized power system has no factor of the orientation of its "
                    + "arrays (array_orientation_factor), as it is not sized for an "
                    + "orbit that is not near-circular: size it again for the orbit"
                )
            epoch = orbit.get_epoch() if start is None else as_aware(start, "start")
            eclipses = compute_life_eclipses(orbit, 0.0, epoch, hold_perigee)
            power *= (
                float(_get_factors(self, eclipses)[0]) / sized.array_orientation_factor
            )
        elif isinstance(self.orientation_factor, str):
            if beta_angle is None:
                beta_angle = compute_beta_angle(orbit, start)
            # the same area gives power by its factor at each beta angle
            power *= float(
                self.get_orientation_factor(
                    beta_angle, compute_eclipse_fraction(altitude, beta_angle)
                )
            ) / float(self.get_orientation_factor(sized.beta_angle, eclipse))
        return PowerSupply(
            array_power=power,
            battery_capacity=sized.battery_capacity,
            depth_of_discharge=self.depth_of_discharge,
            daylight_efficiency=self.daylight_efficiency,
            eclipse_efficiency=self.eclipse_efficiency,
            discharge_efficiency=self.discharge_efficiency,
            initial_charge=initial_charge,
        )


class SizedPowerSystem(BaseModel):
    """
    An electrical power system sized for a load (see `size_power_system`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    load: float = Field(
        ...,
        ge=0,
        description="The mean load (watts) in daylight (and in eclipse, without "
        + "an `eclipse_load`).",
    )
    eclipse_load: float | None = Field(
        None,
        ge=0,
        description="The mean load (watts) in eclipse, or `None` for that in "
        + "daylight.",
    )
    eclipse_fraction: float = Field(
        ...,
        ge=0,
        lt=1,
        description="The fraction of the orbit in eclipse for which the battery "
        + "is sized: the longest, at the least beta angle.",
    )
    beta_angle: float = Field(
        ...,
        ge=0,
        le=90,
        description="The beta angle (degrees) at which the arrays are sized: "
        + "where they need the largest area per watt.",
    )
    array_eclipse_fraction: float | None = Field(
        None,
        ge=0,
        lt=1,
        description="The fraction of the orbit in eclipse for which the arrays "
        + "are sized, for an orbit that is not near-circular, or `None` for that "
        + "at the beta angle.",
    )
    array_orientation_factor: float | None = Field(
        None,
        ge=0,
        le=1,
        description="The mean factor of the arrays' power in daylight for which "
        + "they are sized, for an orbit that is not near-circular, or `None` for "
        + "that at the beta angle.",
    )
    array_area: float = Field(
        ..., ge=0, description="The area (square meters) of the arrays."
    )
    array_mass: float = Field(..., ge=0, description="The mass (kg) of the arrays.")
    battery_capacity: float = Field(
        ..., ge=0, description="The capacity (watt-hours) of the battery."
    )
    battery_mass: float = Field(..., ge=0, description="The mass (kg) of the battery.")
    distribution_mass: float = Field(
        0.0,
        ge=0,
        description="The mass (kg) of the regulation and distribution of power.",
    )

    @property
    def mass(self) -> float:
        """float: The mass (kg) of the arrays, battery, and regulation and
        distribution of power."""
        return self.array_mass + self.battery_mass + self.distribution_mass


def _get_beta_grid(beta_angles: tuple[float, float]) -> npt.NDArray:
    """Gets the beta angles to search between the least and greatest, in steps
    of a quarter of a degree at most."""
    least, greatest = beta_angles
    steps = max(1, math.ceil((greatest - least) / 0.25))
    return np.linspace(least, greatest, steps + 1)


@dataclasses.dataclass(frozen=True)
class WorstCase:
    """
    The worst cases, over the beta angles of a life, for which to size a
    power system.
    """

    eclipse_fraction: float
    """The longest fraction of the orbit in eclipse, at the least beta angle."""
    beta_angle: float
    """The beta angle (degrees) at which the arrays need the largest area."""
    array_area: float
    """That area (square meters)."""
    load: float
    """The mean load (watts) in daylight, with that of the arrays' drag."""
    eclipse_load: float
    """The mean load (watts) in eclipse, with that of the arrays' drag."""
    array_eclipse_fraction: float | None = None
    """The fraction of the orbit in eclipse where the arrays need the largest
    area, of an orbit that is not near-circular."""
    array_orientation_factor: float | None = None
    """The mean factor of the arrays' power there, of such an orbit."""


def get_sizing_eclipses(
    power_system: PowerSystem,
    orbits: Iterable[AllOrbits],
    life: float,
    start: datetime | None,
    hold_perigee: bool,
) -> list[EccentricEclipses]:
    """
    Gets the eclipses for which to size a power system, over a life (or at the
    beta angles that it gives), of each orbit that is not near-circular, whose
    argument of perigee is held or drifts.
    """
    eclipses = []
    for orbit in orbits:
        if orbit.get_eccentricity() <= MAX_ECCENTRICITY:
            continue
        if power_system.beta_angle is not None:
            angles = power_system.get_beta_angles(orbit, life, start)
            eclipses.append(compute_beta_eclipses(orbit, angles))
        else:
            time = orbit.get_epoch() if start is None else as_aware(start, "start")
            eclipses.append(
                compute_life_eclipses(orbit, max(1.0, life), time, hold_perigee)
            )
    return eclipses


def _get_factors(power_system: PowerSystem, eclipses: EccentricEclipses) -> npt.NDArray:
    """Gets the mean factors of the arrays' power in daylight, by revolution."""
    if power_system.orientation_factor == "horizontal":
        return eclipses.horizontal
    if power_system.orientation_factor == "rolling":
        return eclipses.rolling
    return np.full_like(eclipses.fraction, power_system.orientation_factor)


def get_worst_case(
    power_system: PowerSystem,
    orbit: AllOrbits,
    life: float,
    ranges: Iterable[tuple[float, float]],
    loads: tuple[float, float],
    power_per_area: float = 0.0,
    eclipses: Iterable[EccentricEclipses] = (),
) -> WorstCase:
    """
    Gets the worst cases for which to size a power system, over ranges of
    the magnitudes of the beta angle (one, or those of the members of a
    constellation), or over the eclipses of orbits that are not near-circular,
    raising an `OrbitError` if its arrays collect no power.

    The loads are the means in daylight and in eclipse, to both of which adds
    the power of the thrusters that hold the drag of the arrays (per area). For
    arrays of area `a` per watt of a load at all times, and `d` per watt of one in
    daylight alone, a power `k` per area, and loads `P_e` in eclipse and `P_d` in
    daylight, their area is `(P_e a + (P_d - P_e) d) / (1 - k a)`.
    """
    # pylint: disable=too-many-positional-arguments
    if min(loads) < 0:
        raise ValueError("the load must not be negative")
    altitude = get_mean_altitude(orbit)
    ranges = sorted(set(ranges))
    eclipses = tuple(eclipses)
    factors = None
    if eclipses:
        angles = np.abs(np.concatenate([each.beta for each in eclipses]))
        fractions = np.concatenate([each.fraction for each in eclipses])
        factors = np.concatenate(
            [_get_factors(power_system, each) for each in eclipses]
        )
        # pylint: disable-next=protected-access
        per_power = np.asarray(
            power_system._get_area_per_power(fractions, factors, life)
        )
        longest = float(np.max(fractions))
    else:
        angles = np.concatenate([_get_beta_grid(each) for each in ranges])
        per_power = np.asarray(power_system.get_area_per_power(altitude, angles, life))
        fractions = np.asarray(compute_eclipse_fraction(altitude, angles))
        longest = float(compute_eclipse_fraction(altitude, ranges[0][0]))
    if not np.all(np.isfinite(per_power)):
        worst = int(np.argmax(per_power))
        raise OrbitError(
            f"the solar arrays collect no power at a beta angle of "
            f"{angles[worst]:.4g} degrees"
        )
    # of the area for a load at all times, the part for that in daylight
    in_daylight = per_power * np.asarray(
        power_system.get_array_power(1.0, fractions, 0.0)
        / power_system.get_array_power(1.0, fractions)
    )
    daylight, eclipse = loads
    gain = power_per_area * per_power
    if np.any(gain >= 1):
        raise OrbitError(
            "the drag of the solar arrays needs more power of the thrusters "
            + "than the arrays give"
        )
    areas = eclipse / (1 - gain) * per_power
    if daylight != eclipse:
        areas = areas + (daylight - eclipse) / (1 - gain) * in_daylight
    # (with no load, that of any load)
    worst = int(np.argmax(areas if max(loads) > 0 else per_power))
    area = float(areas[worst])
    if daylight == eclipse:
        daylight = eclipse = float(eclipse / (1 - gain[worst]))
    else:
        daylight += power_per_area * area
        eclipse += power_per_area * area
    return WorstCase(
        eclipse_fraction=longest,
        beta_angle=float(angles[worst]),
        array_area=area,
        load=daylight,
        eclipse_load=eclipse,
        array_eclipse_fraction=None if factors is None else float(fractions[worst]),
        array_orientation_factor=None if factors is None else float(factors[worst]),
    )


def size_power_system(
    power_system: PowerSystem,
    load: float,
    orbit: AllOrbits,
    life: float,
    start: datetime | None = None,
    eclipse_load: float | None = None,
    *,
    hold_perigee: bool = False,
) -> SizedPowerSystem:
    """
    Sizes an electrical power system for a load in daylight and eclipse in
    an orbit over a life (Wertz and Larson, "Space Mission Analysis and
    Design", 3rd ed., 1999, section 11.4), over the magnitudes of the beta
    angle of the life (or the power system's, see
    `PowerSystem.get_beta_angles`): solar arrays that give, at the end of
    the life, the power of the load in daylight and the power to charge the
    battery for the eclipse, `(P_e T_e / X_e + P_d T_d / X_d) / T_d`, over the
    solar power their area collects, at the beta angle where that needs the
    largest area (see `PowerSystem.get_worst_beta_angle`); arrays whose
    mass is their power facing the sun at the start of life over their
    specific power; a battery whose capacity, `P_e T_e / (DoD n)`, powers the
    load through the longest eclipse (at the least beta angle); and
    regulation and distribution of a fixed mass and a mass per watt of the
    load (the greater of those in daylight and in eclipse, whereas
    `size_spacecraft` takes the peak of its loads by activity).

    The eclipses of an orbit that is not near-circular (see
    `tatc.sizing.MAX_ECCENTRICITY`) depend on where the sun is relative to its
    perigee, too: they are those of a revolution each day of the life (see
    `compute_longest_eclipse_fraction`), or, at beta angles that the power
    system gives, with the sun in every direction relative to its perigee.

    Args:
        power_system (PowerSystem): The assumptions of the power system.
        load (float): The mean load (watts), in daylight and eclipse.
        orbit (AllOrbits): The orbit.
        life (float): The life (years).
        start (datetime.datetime | None): The start of the life, by default
            the epoch of the orbit.
        eclipse_load (float | None): The mean load (watts) in eclipse, if it
            differs from that in daylight, or `None`.
        hold_perigee (bool): Whether station-keeping holds the argument of
            perigee of an orbit that is not near-circular (see
            `StationKeeping.perigee`).

    Returns:
        SizedPowerSystem: The sized power system.

    Raises:
        ValueError: If a load is negative.
        OrbitError: If the arrays collect no power at a beta angle of the
            life (arrays fixed in the local horizontal plane at 90 degrees).
    """
    beta_angles = power_system.get_beta_angles(orbit, life, start)
    loads = (load, load if eclipse_load is None else eclipse_load)
    eclipses = get_sizing_eclipses(power_system, [orbit], life, start, hold_perigee)
    worst = get_worst_case(
        power_system, orbit, life, [beta_angles], loads, eclipses=eclipses
    )
    peak = max(worst.load, worst.eclipse_load)
    return build_power_system(power_system, orbit, worst, peak)


def build_power_system(
    power_system: PowerSystem, orbit: AllOrbits, worst: WorstCase, peak: float
) -> SizedPowerSystem:
    """
    Sizes an electrical power system (see `size_power_system`) for the worst
    cases of its life, and the peak load (watts) that its regulation and
    distribution pass.
    """
    rated = worst.array_area * power_system.irradiance * power_system.efficiency
    period = orbit.get_orbit_period().total_seconds()
    capacity = (
        worst.eclipse_load
        * worst.eclipse_fraction
        * period
        / 3600
        / (power_system.depth_of_discharge * power_system.discharge_efficiency)
    )
    return SizedPowerSystem(
        load=worst.load,
        eclipse_load=worst.eclipse_load,
        eclipse_fraction=worst.eclipse_fraction,
        beta_angle=worst.beta_angle,
        array_eclipse_fraction=worst.array_eclipse_fraction,
        array_orientation_factor=worst.array_orientation_factor,
        array_area=worst.array_area,
        array_mass=rated / power_system.specific_power,
        battery_capacity=capacity,
        battery_mass=capacity / power_system.specific_energy,
        distribution_mass=power_system.fixed_mass
        + power_system.distribution_specific_mass * peak,
    )
