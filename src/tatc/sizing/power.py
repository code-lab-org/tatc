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

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field

from ..constants import EARTH_MEAN_RADIUS, de421, timescale
from ..schemas.orbit import AllOrbits
from ..utils.orbital import compute_j2_raan_rate

SOLAR_IRRADIANCE = 1361.0
"""float: The mean total solar irradiance (W/m^2) at 1 au (Kopp and Lean,
"A new, lower value of total solar irradiance", 2011)."""

FLOW_ALIGNED_ORIENTATION = 2 / math.pi
"""float: The mean factor of the power of fixed solar arrays in the local
horizontal plane (along the flow) over an orbit whose beta angle is 0
degrees, the mean of `|cos(theta)|` (eq. 4 of Crisp et al., "System
modelling of very low Earth orbit satellites for Earth observation", 2021),
in place of 1 for arrays that track the sun."""


class PowerSystem(BaseModel):
    """
    The assumptions by which to size the electrical power system of a
    spacecraft (see `size_power_system`): solar arrays that power its load in
    daylight and charge a battery that powers it in eclipse (the methods of
    Wertz and Larson, "Space Mission Analysis and Design", 3rd ed., 1999,
    section 11.4). TAT-C gives no default efficiency, specific power, or
    specific energy: a study states its own, with their sources. Its
    defaults of the efficiencies of the paths of power are those of direct
    energy transfer.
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
    orientation_factor: float = Field(
        1.0,
        gt=0,
        le=1,
        description="The mean factor of the arrays' power for their orientation "
        + "to the sun: 1 for arrays that track the sun, or less for fixed "
        + "arrays (such as `FLOW_ALIGNED_ORIENTATION`).",
    )
    degradation: float = Field(
        0.0,
        ge=0,
        lt=1,
        description="The fraction of the arrays' power lost each year.",
    )
    depth_of_discharge: float = Field(
        1.0,
        gt=0,
        le=1,
        description="The fraction of the battery's capacity that powers an eclipse.",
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
        + "`compute_eclipse_fraction`).",
    )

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
            self.irradiance * self.efficiency * self.orientation_factor * end_of_life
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

    @property
    def mass(self) -> float:
        """float: The mass (kg) of the arrays and battery."""
        return self.array_mass + self.battery_mass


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


@lru_cache(maxsize=64)
def _get_sun_directions(start: datetime, days: int) -> npt.NDArray:
    """
    Gets the unit vectors from the Earth to the sun (ICRF) each day from a
    start, cached for the many orbits sized over the same days.
    """
    t = timescale.from_datetime(start) + np.arange(days + 1)
    sun = de421["earth"].at(t).observe(de421["sun"]).position.m  # type: ignore
    return sun / np.linalg.norm(sun, axis=0)


@lru_cache(maxsize=1024)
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
    (years), cached for the many spacecraft that share orbits.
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
    beta = _compute_beta_angles(
        semimajor_axis,
        float(orbit.get_eccentricity()),
        float(orbit.get_inclination()),
        float(orbit.get_right_ascension_ascending_node()),
        epoch,
        start,
        max(1.0, float(duration)),
    )
    altitude = semimajor_axis - EARTH_MEAN_RADIUS
    return float(compute_eclipse_fraction(altitude, np.min(np.abs(beta))))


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
    the longest of the life, see `PowerSystem.get_eclipse_fraction`).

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
    )
