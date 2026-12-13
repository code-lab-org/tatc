"""
Sizing of the electrical power systems of spacecraft: solar arrays that
power their loads in daylight and charge batteries that power them in
eclipse, with the longest eclipses of their orbits over their lives.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime, timezone
from functools import lru_cache
from typing import Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field

from ..constants import EARTH_MEAN_RADIUS
from ..schemas.orbit import AllOrbits
from ..utils.orbital import compute_j2_raan_rate

SOLAR_IRRADIANCE = 1361.0
"""float: The mean total solar irradiance (W/m^2) at 1 au (Kopp and Lean,
"A new, lower value of total solar irradiance", 2011)."""

_J2000_JULIAN_DATE = 2451545.0
"""The Julian date of the epoch J2000."""


def compute_flow_aligned_orientation(
    eclipse_fraction: float | npt.ArrayLike,
) -> float | npt.NDArray:
    """
    Computes the mean factor of the power of solar arrays along the flow
    for their orientation to the sun in daylight, at the worst beta angle
    of 0 degrees: arrays in the local horizontal plane (or rolled about the
    flow to face the sun, which at a beta angle of 0 is the same), whose
    factor is `|cos(theta)|` at an angle `theta` of the orbit from the sun.
    Eq. (4) of Crisp et al. ("System modelling of very low Earth orbit
    satellites for Earth observation", 2021) gives its mean over the whole
    orbit, `2 / pi`, which includes the arc in eclipse, where `|cos(theta)|`
    is largest but the arrays give no power; over the arc in daylight, the
    mean is `(2 - sin(pi f)) / (pi (1 - f))` for an eclipse fraction `f`
    (0.556 at 330 km, against 0.637), which is `2 / pi` without eclipse.

    Args:
        eclipse_fraction (float | numpy.typing.ArrayLike): The fraction of
            the orbit in eclipse.

    Returns:
        float | numpy.typing.NDArray: The mean factor of the arrays' power
            in daylight.
    """
    fraction = np.asarray(eclipse_fraction, dtype=float)
    factor = (2 - np.sin(np.pi * fraction)) / (np.pi * (1 - fraction))
    return float(factor) if np.ndim(factor) == 0 else factor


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
    orientation_factor: float | Literal["flow-aligned"] = Field(
        1.0,
        description="The mean factor of the arrays' power in daylight for their "
        + "orientation to the sun: 1 for arrays that track the sun, less for "
        + "fixed arrays, or `flow-aligned` for arrays along the flow at the "
        + "worst beta angle (see `compute_flow_aligned_orientation`), at the "
        + "eclipse for which the system is sized.",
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
    eclipse_fraction: float | None = Field(
        None,
        ge=0,
        lt=1,
        description="The fraction of the orbit in eclipse, or `None` for the "
        + "longest eclipse of the orbit over the life (see "
        + "`compute_longest_eclipse_fraction`).",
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

    def get_orientation_factor(self, eclipse_fraction: float) -> float:
        """
        Gets the mean factor of the arrays' power in daylight for their
        orientation to the sun: its own, or that of arrays along the flow
        at an eclipse (see `compute_flow_aligned_orientation`).

        Args:
            eclipse_fraction (float): The fraction of the orbit in eclipse.

        Returns:
            float: The factor.
        """
        if self.orientation_factor == "flow-aligned":
            return float(compute_flow_aligned_orientation(eclipse_fraction))
        return self.orientation_factor

    def get_eclipse_fraction(
        self, orbit: AllOrbits, life: float, start: datetime | None = None
    ) -> float:
        """
        Gets the fraction of an orbit in eclipse for which to size: its own,
        if given, or else the longest eclipse of the orbit over a life (see
        `compute_longest_eclipse_fraction`).

        Args:
            orbit (AllOrbits): The orbit.
            life (float): The life (years).
            start (datetime.datetime | None): The start of the life, by
                default the epoch of the orbit.

        Returns:
            float: The fraction of the orbit in eclipse.
        """
        if self.eclipse_fraction is not None:
            return self.eclipse_fraction
        return compute_longest_eclipse_fraction(orbit, life, start)

    def get_array_power(self, load: float, eclipse_fraction: float) -> float:
        """
        Gets the power the arrays must give in daylight to power a load in
        daylight and to charge the battery to power it in eclipse.

        Args:
            load (float): The load (watts), in daylight and eclipse.
            eclipse_fraction (float): The fraction of the orbit in eclipse.

        Returns:
            float: The power (watts) at the end of life.
        """
        daylight = 1 - eclipse_fraction
        return (
            load
            * (
                eclipse_fraction / self.eclipse_efficiency
                + daylight / self.daylight_efficiency
            )
            / daylight
        )

    def get_area_per_power(self, eclipse_fraction: float, life: float) -> float:
        """
        Gets the area of the arrays per watt of load at the end of a life.

        Args:
            eclipse_fraction (float): The fraction of the orbit in eclipse.
            life (float): The life (years).

        Returns:
            float: The area (square meters per watt).
        """
        end_of_life = (1 - self.degradation) ** life
        return self.get_array_power(1.0, eclipse_fraction) / (
            self.irradiance
            * self.efficiency
            * self.get_orientation_factor(eclipse_fraction)
            * end_of_life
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
        ..., ge=0, lt=1, description="The fraction of the orbit in eclipse."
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
    """
    radius = EARTH_MEAN_RADIUS + np.asarray(altitude, dtype=float)
    beta = np.radians(np.asarray(beta_angle, dtype=float))
    # the cosine of half the orbit's arc in shadow
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.sqrt(radius**2 - EARTH_MEAN_RADIUS**2) / (radius * np.cos(beta))
    fraction = np.where(
        np.abs(ratio) < 1, np.arccos(np.clip(ratio, -1, 1)) / np.pi, 0.0
    )
    return float(fraction) if np.ndim(fraction) == 0 else fraction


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
    # pylint: disable=too-many-arguments,too-many-positional-arguments
    days = max(1, math.ceil(duration * 365.25))
    offsets = np.arange(days + 1) * 86400.0
    rate = compute_j2_raan_rate(semimajor_axis, inclination, eccentricity)
    nodes = np.radians(node + rate * (offsets + (start - epoch).total_seconds()))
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


@lru_cache(maxsize=4096)
def _compute_least_beta_angle(
    semimajor_axis: float,
    eccentricity: float,
    inclination: float,
    node: float,
    epoch: datetime,
    start: datetime,
    duration: float,
) -> float:
    """
    Computes the least magnitude of the beta angles (degrees) of an orbit
    over a duration (years), cached for the many spacecraft that share
    orbits.
    """
    # pylint: disable=too-many-arguments,too-many-positional-arguments
    return float(
        np.min(
            np.abs(
                _compute_beta_angles(
                    semimajor_axis,
                    eccentricity,
                    inclination,
                    node,
                    epoch,
                    start,
                    duration,
                )
            )
        )
    )


def _utc(time: datetime) -> datetime:
    """
    Gets a time with its time zone (UTC if without).
    """
    return time if time.tzinfo is not None else time.replace(tzinfo=timezone.utc)


def compute_longest_eclipse_fraction(
    orbit: AllOrbits, duration: float, start: datetime | None = None
) -> float:
    """
    Computes the largest fraction of a near-circular orbit in eclipse (see
    `compute_eclipse_fraction`) over a duration, at least a year: the
    eclipse at its least beta angle (sampled each day), as the sun moves and
    the orbit's node drifts by the Earth's oblateness (J2).

    Args:
        orbit (AllOrbits): The orbit.
        duration (float): The duration (years).
        start (datetime.datetime | None): The start, by default the epoch
            of the orbit.

    Returns:
        float: The fraction of the orbit in eclipse.
    """
    epoch = _utc(orbit.get_epoch())
    start = epoch if start is None else _utc(start)
    semimajor_axis = float(orbit.get_semimajor_axis())
    beta = _compute_least_beta_angle(
        semimajor_axis,
        float(orbit.get_eccentricity()),
        float(orbit.get_inclination()),
        float(orbit.get_right_ascension_ascending_node()),
        epoch,
        start,
        max(1.0, float(duration)),
    )
    altitude = semimajor_axis - EARTH_MEAN_RADIUS
    return float(compute_eclipse_fraction(altitude, beta))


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
    Design", 3rd ed., 1999, section 11.4): solar arrays that give, at the
    end of the life, the power of the load in daylight and the power to
    charge the battery for the eclipse, `P (T_e / X_e + T_d / X_d) / T_d`,
    over the solar power their area collects; arrays whose mass is their
    power facing the sun at the start of life over their specific power; and
    a battery whose capacity, `P T_e / (DoD n)`, powers the load through the
    eclipse (the power system's fraction of the orbit in eclipse, or else
    the longest of the life, see `PowerSystem.get_eclipse_fraction`); and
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
    """
    if load < 0:
        raise ValueError("the load must not be negative")
    fraction = power_system.get_eclipse_fraction(orbit, life, start)
    area = load * power_system.get_area_per_power(fraction, life)
    rated = area * power_system.irradiance * power_system.efficiency
    period = orbit.get_orbit_period().total_seconds()
    capacity = (
        load
        * fraction
        * period
        / 3600
        / (power_system.depth_of_discharge * power_system.discharge_efficiency)
    )
    return SizedPowerSystem(
        load=load,
        eclipse_fraction=fraction,
        array_area=area,
        array_mass=rated / power_system.specific_power,
        battery_capacity=capacity,
        battery_mass=capacity / power_system.specific_energy,
        distribution_mass=power_system.fixed_mass
        + power_system.distribution_specific_mass * load,
    )
