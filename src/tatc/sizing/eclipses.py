"""
The sun over the life of an orbit, and the eclipses of orbits: those of
near-circular orbits, whose length depends on the angle of the sun to their
planes (the beta angle), and those of other orbits, whose length depends on where
their perigees are relative to the Earth's shadow, too.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import math
from datetime import datetime
from functools import lru_cache
from typing import NamedTuple

import numpy as np
import numpy.typing as npt

from .._core.time import as_aware, get_elapsed_time
from ..constants import EARTH_MEAN_RADIUS
from ..schemas.orbit import AllOrbits
from ..utils._arrays import broadcast_floats
from ..utils.orbital import compute_j2_aop_rate, compute_j2_raan_rate
from .orbits import MAX_ECCENTRICITY, get_mean_altitude

_J2000_JULIAN_DATE = 2451545.0
"""The Julian date of the epoch J2000."""

_ANOMALIES = 720
"""The steps of the eccentric anomaly of a revolution over which to find
eclipses, whose edges are interpolated within steps."""

_BLOCK = 512
"""The revolutions whose eclipses are found at once, to bound memory."""

_AZIMUTH_STEP = 5.0
"""The step (degrees) of the directions of the sun relative to the perigee over
which to find the longest eclipse at a beta angle."""


def get_sun_directions(start: datetime, days: int) -> npt.NDArray:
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


class _Elements(NamedTuple):
    """
    The elements of an orbit on which its beta angles depend, by which to cache
    them for the many spacecraft that share orbits.
    """

    semimajor_axis: float
    eccentricity: float
    inclination: float
    node: float
    epoch: datetime

    @classmethod
    def of(cls, orbit: AllOrbits) -> _Elements:
        """Gets the elements of an orbit (in meters and degrees)."""
        return cls(
            float(orbit.get_semimajor_axis()),
            float(orbit.get_eccentricity()),
            float(orbit.get_inclination()),
            float(orbit.get_right_ascension_ascending_node()),
            orbit.get_epoch(),
        )

    def get_node_rate(self) -> float:
        """Gets the rate (degrees per second) at which the node drifts."""
        return compute_j2_raan_rate(
            self.semimajor_axis, self.inclination, self.eccentricity
        )


def _compute_beta_angles(
    elements: _Elements, start: datetime, duration: float
) -> npt.NDArray:
    """
    Computes the beta angles (degrees) of an orbit each day of a duration
    (years).
    """
    days = max(1, math.ceil(duration * 365.25))
    offsets = np.arange(days + 1) * 86400.0
    rate = elements.get_node_rate()
    elapsed = get_elapsed_time(elements.epoch, start).total_seconds()
    nodes = np.radians(elements.node + rate * (offsets + elapsed))
    i = math.radians(elements.inclination)
    normal = np.array(
        [
            math.sin(i) * np.sin(nodes),
            -math.sin(i) * np.cos(nodes),
            np.full_like(nodes, math.cos(i)),
        ]
    )
    sun = get_sun_directions(start, days)
    return np.degrees(np.arcsin(np.clip(np.sum(normal * sun, axis=0), -1, 1)))


def compute_beta_angle(orbit: AllOrbits, time: datetime | None) -> float:
    """
    Computes the beta angle (degrees) of an orbit at a time, by default its
    epoch.
    """
    elements = _Elements.of(orbit)
    start = elements.epoch if time is None else as_aware(time, "start")
    return float(_compute_beta_angles(elements, start, 0.0)[0])


@lru_cache(maxsize=4096)
def _compute_beta_angle_range(
    elements: _Elements, start: datetime, duration: float
) -> tuple[float, float]:
    """
    Computes the least and greatest magnitudes of the beta angles (degrees)
    of an orbit over a duration (years), cached for the many spacecraft that
    share orbits.
    """
    angles = _compute_beta_angles(elements, start, duration)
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
    elements = _Elements.of(orbit)
    start = elements.epoch if start is None else as_aware(start, "start")
    return _compute_beta_angle_range(elements, start, max(1.0, float(duration)))


@dataclasses.dataclass(frozen=True, eq=False)
class EccentricEclipses:
    """
    The eclipses of revolutions of an eccentric orbit, and the mean factors
    over daylight (by time) of the power of arrays along the flow, by their
    orientation (see `tatc.sizing.compute_orientation_factor`).
    """

    beta: npt.NDArray
    """The beta angle (degrees) of each revolution."""
    fraction: npt.NDArray
    """The fraction of its period in eclipse."""
    horizontal: npt.NDArray
    """The factor of arrays in the local horizontal plane."""
    rolling: npt.NDArray
    """The factor of arrays that roll about the flow to face the sun."""


def compute_eccentric_eclipses(
    semimajor_axis: float,
    eccentricity: float,
    beta: npt.NDArray,
    azimuth: npt.NDArray,
) -> EccentricEclipses:
    """
    Computes the eclipses (in the cylinder of the Earth's shadow, as for circular
    orbits, see `tatc.sizing.compute_eclipse_fraction`) of revolutions of an
    eccentric orbit, by time, for the directions of the sun.

    Args:
        semimajor_axis (float): The semimajor axis (meters).
        eccentricity (float): The eccentricity.
        beta (numpy.typing.NDArray): The angles (degrees) of the sun to the
            orbit's plane.
        azimuth (numpy.typing.NDArray): The angles (degrees) of the sun in the
            plane from the perigee, in the direction of motion.

    Returns:
        EccentricEclipses: The eclipses.
    """
    anomaly = np.linspace(0, 2 * np.pi, _ANOMALIES + 1)
    # the time of each step, as a fraction of the period
    times = np.diff(anomaly - eccentricity * np.sin(anomaly)) / (2 * np.pi)
    radius = semimajor_axis * (1 - eccentricity * np.cos(anomaly))
    # the direction of the satellite from the perigee
    along = semimajor_axis * (np.cos(anomaly) - eccentricity) / radius
    across = semimajor_axis * math.sqrt(1 - eccentricity**2) * np.sin(anomaly) / radius
    parts = []
    for first in range(0, len(beta), _BLOCK):
        angle = np.radians(azimuth[first : first + _BLOCK, np.newaxis])
        degrees = beta[first : first + _BLOCK, np.newaxis]
        # exactly 0 with the sun normal to the orbit
        cosine = np.where(np.abs(degrees) < 90, np.cos(np.radians(degrees)), 0.0)
        # of the angles between the directions of the satellite and the sun,
        # from the zenith and from the flow
        zenith = cosine * (np.cos(angle) * along + np.sin(angle) * across)
        flow = cosine * (np.sin(angle) * along - np.cos(angle) * across)
        # the distance into the sunlight: out of the shadow's side, or before it
        depth = np.maximum(
            radius * np.sqrt(np.clip(1 - zenith**2, 0, None)) - EARTH_MEAN_RADIUS,
            radius * zenith,
        )
        before, after = depth[:, :-1], depth[:, 1:]
        with np.errstate(divide="ignore", invalid="ignore"):
            partial = np.maximum(before, after) / np.abs(after - before)
        lit = np.where(
            np.minimum(before, after) >= 0,
            1.0,
            np.where(np.maximum(before, after) <= 0, 0.0, partial),
        )
        weights = lit * times
        daylight = np.sum(weights, axis=1)
        factors = [
            np.sum(weights * (value[:, :-1] + value[:, 1:]) / 2, axis=1) / daylight
            for value in (np.abs(zenith), np.sqrt(np.clip(1 - flow**2, 0, None)))
        ]
        parts.append((1 - daylight, *factors))
    fraction, horizontal, rolling = (np.concatenate(values) for values in zip(*parts))
    # no eclipse, to rounding
    fraction = np.where(fraction < 1e-12, 0.0, fraction)
    return EccentricEclipses(beta, fraction, horizontal, rolling)


@lru_cache(maxsize=256)
def _compute_life_eclipses(
    elements: _Elements,
    perigee: float,
    start: datetime,
    duration: float,
    hold_perigee: bool,
) -> EccentricEclipses:
    """
    Computes the eclipses of an eccentric orbit each day of a duration (years; see
    `compute_life_eclipses`), cached for the many spacecraft that share orbits.
    """
    days = max(1, math.ceil(duration * 365.25))
    elapsed = (
        np.arange(days + 1) * 86400.0
        + get_elapsed_time(elements.epoch, start).total_seconds()
    )
    nodes = np.radians(elements.node + elements.get_node_rate() * elapsed)
    turn = (
        0.0
        if hold_perigee
        else compute_j2_aop_rate(
            elements.semimajor_axis, elements.inclination, elements.eccentricity
        )
    )
    perigees = np.radians(perigee + turn * elapsed)
    tilt = math.radians(elements.inclination)
    x, y, z = get_sun_directions(start, days)
    # along the line of nodes, ahead of it in the plane, and normal to it
    ascending = x * np.cos(nodes) + y * np.sin(nodes)
    level = y * np.cos(nodes) - x * np.sin(nodes)
    ahead = level * math.cos(tilt) + z * math.sin(tilt)
    normal = z * math.cos(tilt) - level * math.sin(tilt)
    return compute_eccentric_eclipses(
        elements.semimajor_axis,
        elements.eccentricity,
        np.degrees(np.arcsin(np.clip(normal, -1, 1))),
        np.degrees(np.arctan2(ahead, ascending) - perigees),
    )


def compute_life_eclipses(
    orbit: AllOrbits, duration: float, start: datetime, hold_perigee: bool = False
) -> EccentricEclipses:
    """
    Computes the eclipses of an eccentric orbit each day of a duration, as the
    sun moves and the orbit's node and perigee (unless it is held) drift by the
    Earth's oblateness (J2).

    Args:
        orbit (AllOrbits): The orbit.
        duration (float): The duration (years).
        start (datetime.datetime): The start.
        hold_perigee (bool): Whether station-keeping holds the argument of
            perigee (see `tatc.sizing.StationKeeping`).

    Returns:
        EccentricEclipses: The eclipses, a revolution each day.
    """
    return _compute_life_eclipses(
        _Elements.of(orbit),
        float(orbit.get_perigee_argument()),
        start,
        float(duration),
        hold_perigee,
    )


def compute_longest_eclipse_fraction(
    orbit: AllOrbits,
    duration: float,
    start: datetime | None = None,
    *,
    hold_perigee: bool = False,
) -> float:
    """
    Computes the largest fraction of an orbit in eclipse over a duration, at
    least a year. That of a near-circular orbit is the eclipse at its least beta
    angle (see `compute_eclipse_fraction` and `compute_beta_angle_range`). That
    of an orbit that is not (see `tatc.sizing.MAX_ECCENTRICITY`) depends on where
    its perigee is relative to the Earth's shadow, as a satellite is slowest at
    its apogee: it is the longest of its eclipses, by time, of a revolution each
    day, as the sun moves and the orbit's node and perigee drift by the Earth's
    oblateness (J2), unless its perigee is held. The Moon and the Sun also move the
    perigees of high orbits, by a few degrees each year, which is not included.

    Args:
        orbit (AllOrbits): The orbit.
        duration (float): The duration (years).
        start (datetime.datetime | None): The start, by default the epoch
            of the orbit.
        hold_perigee (bool): Whether station-keeping holds the argument of
            perigee of an orbit that is not near-circular (see
            `StationKeeping.perigee`).

    Returns:
        float: The fraction of the orbit in eclipse.
    """
    if orbit.get_eccentricity() > MAX_ECCENTRICITY:
        start = orbit.get_epoch() if start is None else as_aware(start, "start")
        eclipses = compute_life_eclipses(orbit, max(1.0, duration), start, hold_perigee)
        return float(np.max(eclipses.fraction))
    least, _ = compute_beta_angle_range(orbit, duration, start)
    return float(compute_eclipse_fraction(get_mean_altitude(orbit), least))


@lru_cache(maxsize=256)
def _compute_beta_eclipses(
    semimajor_axis: float, eccentricity: float, least: float, greatest: float
) -> EccentricEclipses:
    """
    Computes the eclipses of an eccentric orbit between beta angles (see
    `compute_beta_eclipses`), cached.
    """
    betas = np.linspace(least, greatest, max(1, math.ceil(greatest - least)) + 1)
    azimuths = np.arange(0, 360, _AZIMUTH_STEP)
    beta, azimuth = np.meshgrid(np.unique(betas), azimuths, indexing="ij")
    return compute_eccentric_eclipses(
        semimajor_axis, eccentricity, beta.ravel(), azimuth.ravel()
    )


def compute_beta_eclipses(
    orbit: AllOrbits, beta_angles: tuple[float, float]
) -> EccentricEclipses:
    """
    Computes the eclipses of an eccentric orbit between the least and greatest
    magnitudes of the beta angle, in steps of a degree at most, with the sun in
    every direction relative to its perigee.

    Args:
        orbit (AllOrbits): The orbit.
        beta_angles (tuple[float, float]): The least and greatest magnitudes
            (degrees).

    Returns:
        EccentricEclipses: The eclipses.
    """
    return _compute_beta_eclipses(
        float(orbit.get_semimajor_axis()),
        float(orbit.get_eccentricity()),
        *(float(angle) for angle in beta_angles),
    )
