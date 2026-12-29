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
from functools import lru_cache
from typing import Annotated, Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, field_validator

from .._core.time import as_aware, get_elapsed_time
from ..constants import EARTH_MEAN_RADIUS
from ..schemas.orbit import AllOrbits
from ..schemas.power import PowerSupply
from ..utils._arrays import broadcast_floats, to_float
from ..utils.orbital import compute_j2_raan_rate
from .orbits import OrbitError, get_mean_altitude, warn_if_eccentric

SOLAR_IRRADIANCE = 1361.0
"""float: The mean total solar irradiance (W/m^2) at 1 au (Kopp and Lean,
"A new, lower value of total solar irradiance", 2011)."""

_J2000_JULIAN_DATE = 2451545.0
"""The Julian date of the epoch J2000."""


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
        + "per watt of the load.",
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
        self, load: float, eclipse_fraction: float | npt.ArrayLike
    ) -> float | npt.NDArray:
        """
        Gets the power the arrays must give in daylight to power a load in
        daylight and to charge the battery to power it in eclipse.

        Args:
            load (float): The load (watts), in daylight and eclipse.
            eclipse_fraction (float | numpy.typing.ArrayLike): The fraction
                of the orbit in eclipse.

        Returns:
            float | numpy.typing.NDArray: The power (watts) at the end of
                life.
        """
        daylight = 1 - np.asarray(eclipse_fraction, dtype=float)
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
        end_of_life = (1 - self.degradation) ** life
        collected = (
            self.irradiance
            * self.efficiency
            * np.asarray(self.get_orientation_factor(beta_angle, fraction))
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
        least, greatest = beta_angles
        steps = max(1, math.ceil((greatest - least) / 0.25))
        angles = np.linspace(least, greatest, steps + 1)
        return float(angles[np.argmax(self.get_area_per_power(altitude, angles, life))])

    def get_supply(
        self,
        sized: SizedPowerSystem,
        orbit: AllOrbits,
        initial_charge: float = 1.0,
        *,
        beta_angle: float | None = None,
        start: datetime | None = None,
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
                to analyze, or `None` for that of the orbit at its start.
            start (datetime.datetime | None): The start of the period to
                analyze, by default the epoch of the orbit.

        Returns:
            PowerSupply: The supply.

        Raises:
            ValueError: If the system is sized for no load, and so has no
                battery, or for an orbit without eclipse.
        """
        if sized.battery_capacity <= 0:
            raise ValueError(
                "the sized power system has no battery: it is sized for no load or "
                + "no eclipse"
            )
        altitude = get_mean_altitude(orbit)
        eclipse = compute_eclipse_fraction(altitude, sized.beta_angle)
        power = float(self.get_array_power(sized.load, eclipse))
        if isinstance(self.orientation_factor, str):
            if beta_angle is None:
                beta_angle = _compute_beta_angle(orbit, start)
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
        ..., ge=0, description="The load (watts), in daylight and eclipse."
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


@broadcast_floats
def compute_eclipse_fraction(
    altitude: float | npt.ArrayLike, beta_angle: float | npt.ArrayLike
) -> float | npt.NDArray:
    """
    Computes the fraction of a circular orbit in the Earth's shadow (a
    cylinder), at a beta angle: the angle of the sun to the orbit's plane
    (Wertz and Larson, "Space Mission Analysis and Design", 3rd ed., 1999,
    eq. 5-6, or Vallado, "Fundamentals of Astrodynamics and Applications",
    4th ed., 2013, section 5.3).

    Args:
        altitude (float | numpy.typing.ArrayLike): The altitude (meters)
            above the mean radius.
        beta_angle (float | numpy.typing.ArrayLike): The beta angle
            (degrees).

    Returns:
        float | numpy.typing.NDArray: The fraction of the orbit in eclipse.

    Raises:
        ValueError: If an altitude is negative or a beta angle is not from
            -90 to 90 degrees.
    """
    if np.any(altitude < 0):
        raise ValueError("the altitude must not be negative")
    if np.any(np.abs(beta_angle) > 90):
        raise ValueError("the beta angle must be from -90 to 90 degrees")
    radius = EARTH_MEAN_RADIUS + altitude
    beta = np.radians(beta_angle)
    # the cosine of half the orbit's arc in shadow
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.sqrt(radius**2 - EARTH_MEAN_RADIUS**2) / (radius * np.cos(beta))
    return np.where(ratio < 1, np.arccos(np.clip(ratio, -1, 1)) / np.pi, 0.0)


def _get_sun_directions(start: datetime, days: int) -> npt.NDArray:
    """
    Gets the unit vectors from the Earth to the sun (in the mean equator and
    equinox of date) each day from a start, by the low-precision solar
    coordinates of Vallado ("Fundamentals of Astrodynamics and
    Applications", 4th ed., 2013, algorithm 29), within 0.01 degrees from
    1950 to 2050 and without the range of an ephemeris.
    """
    julian_date = (
        start.timestamp() / 86400.0 + 2440587.5 + np.arange(days + 1, dtype=float)
    )
    centuries = (julian_date - _J2000_JULIAN_DATE) / 36525.0
    mean_longitude = np.radians(280.460 + 36000.771 * centuries)
    anomaly = np.radians(357.5291092 + 35999.05034 * centuries)
    longitude = mean_longitude + np.radians(
        1.914666471 * np.sin(anomaly) + 0.019994643 * np.sin(2 * anomaly)
    )
    obliquity = np.radians(23.439291 - 0.0130042 * centuries)
    return np.array(
        [
            np.cos(longitude),
            np.cos(obliquity) * np.sin(longitude),
            np.sin(obliquity) * np.sin(longitude),
        ]
    )


def _compute_beta_angles(
    semimajor_axis: float,
    eccentricity: float,
    inclination: float,
    node: float,
    epoch: datetime,
    start: datetime,
    duration: float,
) -> npt.NDArray:
    """
    Computes the beta angles (degrees) of an orbit each day of a duration
    (years).
    """
    # pylint: disable=too-many-positional-arguments
    days = max(1, math.ceil(duration * 365.25))
    offsets = np.arange(days + 1) * 86400.0
    rate = compute_j2_raan_rate(semimajor_axis, inclination, eccentricity)
    elapsed = get_elapsed_time(epoch, start).total_seconds()
    nodes = np.radians(node + rate * (offsets + elapsed))
    i = math.radians(inclination)
    normal = np.array(
        [
            math.sin(i) * np.sin(nodes),
            -math.sin(i) * np.cos(nodes),
            np.full_like(nodes, math.cos(i)),
        ]
    )
    sun = _get_sun_directions(start, days)
    return np.degrees(np.arcsin(np.clip(np.sum(normal * sun, axis=0), -1, 1)))


def _compute_beta_angle(orbit: AllOrbits, time: datetime | None) -> float:
    """
    Computes the beta angle (degrees) of an orbit at a time, by default its
    epoch.
    """
    epoch = orbit.get_epoch()
    angles = _compute_beta_angles(
        float(orbit.get_semimajor_axis()),
        float(orbit.get_eccentricity()),
        float(orbit.get_inclination()),
        float(orbit.get_right_ascension_ascending_node()),
        epoch,
        epoch if time is None else as_aware(time, "start"),
        0.0,
    )
    return float(angles[0])


@lru_cache(maxsize=4096)
def _compute_beta_angle_range(
    semimajor_axis: float,
    eccentricity: float,
    inclination: float,
    node: float,
    epoch: datetime,
    start: datetime,
    duration: float,
) -> tuple[float, float]:
    """
    Computes the least and greatest magnitudes of the beta angles (degrees)
    of an orbit over a duration (years), cached for the many spacecraft that
    share orbits.
    """
    # pylint: disable=too-many-positional-arguments
    angles = _compute_beta_angles(
        semimajor_axis, eccentricity, inclination, node, epoch, start, duration
    )
    magnitudes = np.abs(angles)
    # angles of both signs pass 0 between days
    crosses = np.min(angles) < 0 < np.max(angles)
    return 0.0 if crosses else float(np.min(magnitudes)), float(np.max(magnitudes))


def compute_beta_angle_range(
    orbit: AllOrbits, duration: float, start: datetime | None = None
) -> tuple[float, float]:
    """
    Computes the least and greatest magnitudes of the beta angle of a
    near-circular orbit over a duration, at least a year (sampled each day,
    the least 0 if the angle changes sign), as the sun moves and the orbit's
    node drifts by the Earth's oblateness (J2).

    Args:
        orbit (AllOrbits): The orbit.
        duration (float): The duration (years).
        start (datetime.datetime | None): The start, by default the epoch
            of the orbit.

    Returns:
        tuple[float, float]: The least and greatest magnitudes (degrees).
    """
    epoch = orbit.get_epoch()
    start = epoch if start is None else as_aware(start, "start")
    return _compute_beta_angle_range(
        float(orbit.get_semimajor_axis()),
        float(orbit.get_eccentricity()),
        float(orbit.get_inclination()),
        float(orbit.get_right_ascension_ascending_node()),
        epoch,
        start,
        max(1.0, float(duration)),
    )


def compute_longest_eclipse_fraction(
    orbit: AllOrbits, duration: float, start: datetime | None = None
) -> float:
    """
    Computes the largest fraction of a near-circular orbit in eclipse (see
    `compute_eclipse_fraction`) over a duration, at least a year: the
    eclipse at its least beta angle (see `compute_beta_angle_range`). Warns
    of an orbit that is not near-circular (see
    `tatc.sizing.MAX_ECCENTRICITY`), whose eclipses may be much longer.

    Args:
        orbit (AllOrbits): The orbit.
        duration (float): The duration (years).
        start (datetime.datetime | None): The start, by default the epoch
            of the orbit.

    Returns:
        float: The fraction of the orbit in eclipse.
    """
    warn_if_eccentric(orbit)
    least, _ = compute_beta_angle_range(orbit, duration, start)
    return float(compute_eclipse_fraction(get_mean_altitude(orbit), least))


@dataclasses.dataclass(frozen=True)
class _WorstCase:
    """
    The worst cases, over the beta angles of a life, for which to size a
    power system.
    """

    eclipse_fraction: float
    """The longest fraction of the orbit in eclipse, at the least beta angle."""
    beta_angle: float
    """The beta angle (degrees) at which the arrays need the largest area."""
    area_per_power: float
    """That area (square meters) per watt of load."""


def _get_worst_case(
    power_system: PowerSystem,
    orbit: AllOrbits,
    life: float,
    ranges: Iterable[tuple[float, float]],
) -> _WorstCase:
    """
    Gets the worst cases for which to size a power system, over ranges of
    the magnitudes of the beta angle (one, or those of the members of a
    constellation), raising an `OrbitError` if its arrays collect no power,
    and warning of an orbit that is not near-circular.
    """
    warn_if_eccentric(orbit)
    altitude = get_mean_altitude(orbit)
    ranges = sorted(set(ranges))
    angles = [
        power_system.get_worst_beta_angle(altitude, beta_angles, life)
        for beta_angles in ranges
    ]
    areas = power_system.get_area_per_power(altitude, angles, life)
    worst = int(np.argmax(areas))
    if not math.isfinite(areas[worst]):
        raise OrbitError(
            f"the solar arrays collect no power at a beta angle of "
            f"{angles[worst]:.4g} degrees"
        )
    return _WorstCase(
        eclipse_fraction=float(compute_eclipse_fraction(altitude, ranges[0][0])),
        beta_angle=angles[worst],
        area_per_power=float(areas[worst]),
    )


def size_power_system(
    power_system: PowerSystem,
    load: float,
    orbit: AllOrbits,
    life: float,
    start: datetime | None = None,
) -> SizedPowerSystem:
    """
    Sizes an electrical power system for a load in daylight and eclipse in
    an orbit over a life (Wertz and Larson, "Space Mission Analysis and
    Design", 3rd ed., 1999, section 11.4), over the magnitudes of the beta
    angle of the life (or the power system's, see
    `PowerSystem.get_beta_angles`): solar arrays that give, at the end of
    the life, the power of the load in daylight and the power to charge the
    battery for the eclipse, `P (T_e / X_e + T_d / X_d) / T_d`, over the
    solar power their area collects, at the beta angle where that needs the
    largest area (see `PowerSystem.get_worst_beta_angle`); arrays whose
    mass is their power facing the sun at the start of life over their
    specific power; a battery whose capacity, `P T_e / (DoD n)`, powers the
    load through the longest eclipse (at the least beta angle); and
    regulation and distribution of a fixed mass and a mass per watt of the
    load.

    Args:
        power_system (PowerSystem): The assumptions of the power system.
        load (float): The load (watts), in daylight and eclipse.
        orbit (AllOrbits): The orbit.
        life (float): The life (years).
        start (datetime.datetime | None): The start of the life, by default
            the epoch of the orbit.

    Returns:
        SizedPowerSystem: The sized power system.

    Raises:
        ValueError: If the load is negative.
        OrbitError: If the arrays collect no power at a beta angle of the
            life (arrays fixed in the local horizontal plane at 90 degrees).
    """
    beta_angles = power_system.get_beta_angles(orbit, life, start)
    worst = _get_worst_case(power_system, orbit, life, [beta_angles])
    return _build_power_system(power_system, load, orbit, worst)


def _build_power_system(
    power_system: PowerSystem, load: float, orbit: AllOrbits, worst: _WorstCase
) -> SizedPowerSystem:
    """
    Sizes an electrical power system for a load (see `size_power_system`)
    in the worst cases of its life.
    """
    if load < 0:
        raise ValueError("the load must not be negative")
    area = load * worst.area_per_power
    rated = area * power_system.irradiance * power_system.efficiency
    period = orbit.get_orbit_period().total_seconds()
    capacity = (
        load
        * worst.eclipse_fraction
        * period
        / 3600
        / (power_system.depth_of_discharge * power_system.discharge_efficiency)
    )
    return SizedPowerSystem(
        load=load,
        eclipse_fraction=worst.eclipse_fraction,
        beta_angle=worst.beta_angle,
        array_area=area,
        array_mass=rated / power_system.specific_power,
        battery_capacity=capacity,
        battery_mass=capacity / power_system.specific_energy,
        distribution_mass=power_system.fixed_mass
        + power_system.distribution_specific_mass * load,
    )
