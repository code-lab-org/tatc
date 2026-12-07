"""
Orbital utility functions.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

from .. import constants
from ._arrays import broadcast_floats

if TYPE_CHECKING:
    from skyfield.positionlib import Geocentric


@broadcast_floats
def compute_orbit_inertial_velocity(
    mean_altitude: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of orbit inertial velocity (the orbital speed relative
    to a non-rotating, Earth-centered frame) assuming a circular orbit
    around a spherical Earth (using the mean Earth radius).

    Args:
        mean_altitude (float | numpy.ndarray): Orbit mean altitude (meters) above the
            mean Earth radius.

    Returns:
        float | numpy.ndarray: Inertial orbit velocity (meters/second).
    """
    return np.sqrt(constants.EARTH_MU / (constants.EARTH_MEAN_RADIUS + mean_altitude))


@broadcast_floats
def compute_ground_inertial_velocity(
    mean_altitude: float | np.ndarray, elevation: float | np.ndarray = 0
) -> float | np.ndarray:
    """
    Fast computation of the inertial velocity (relative to a non-rotating,
    Earth-centered frame) of the sub-satellite point projected onto a
    sphere at the specified elevation, assuming a circular orbit around a
    spherical Earth (using the mean Earth radius). Since the projected
    point shares the satellite's angular velocity, its linear velocity
    scales with its (smaller, or larger if elevation exceeds mean_altitude)
    radius relative to the orbit's radius.

    Args:
        mean_altitude (float | numpy.ndarray): Orbit mean altitude (meters) above the
            mean Earth radius.
        elevation (float | numpy.ndarray): Surface elevation (meters) above the mean
            Earth radius at which to project the ground point.

    Returns:
        float | numpy.ndarray: Ground point inertial velocity (meters/second).
    """
    v_orbital = compute_orbit_inertial_velocity(mean_altitude)
    return (
        v_orbital
        * (constants.EARTH_MEAN_RADIUS + elevation)
        / (constants.EARTH_MEAN_RADIUS + mean_altitude)
    )


@broadcast_floats
def compute_ground_surface_velocity(
    mean_altitude: float | np.ndarray,
    elevation: float | np.ndarray = 0,
    inclination: float | np.ndarray = 0,
    latitude: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of ground surface velocity (relative to the rotating
    Earth's surface) assuming a circular orbit around a spherical Earth
    (using the mean Earth radius).

    Args:
        mean_altitude (float | numpy.ndarray): Orbit mean altitude (meters) above the
            mean Earth radius.
        elevation (float | numpy.ndarray): Surface elevation (meters) above the mean
            Earth radius at which to project the ground point.
        inclination (float | numpy.ndarray): Orbit inclination (degrees).
        latitude (float | numpy.ndarray): Surface latitude (degrees) at which to
            evaluate the ground velocity.

    Returns:
        float | numpy.ndarray: Ground surface velocity (meters/second), relative to the
            rotating Earth.
    """
    v_inertial = compute_ground_inertial_velocity(mean_altitude, elevation)
    # compute flight path angle beta relative to due North
    sin_beta = np.cos(np.deg2rad(inclination)) / np.cos(np.deg2rad(latitude))
    sin_beta = np.clip(sin_beta, -1.0, 1.0)
    beta = np.arcsin(sin_beta)
    v_surface_north = v_inertial * np.cos(beta)
    v_surface_east = v_inertial * np.sin(beta)
    v_earth_west = (
        2
        * np.pi
        / constants.EARTH_SIDEREAL_DAY_S
        * constants.EARTH_MEAN_RADIUS
        * np.cos(np.deg2rad(latitude))
    )
    return np.sqrt((v_surface_east - v_earth_west) ** 2 + v_surface_north**2)


@broadcast_floats
def semimajor_axis_to_mean_motion(
    semimajor_axis: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of mean motion (average angular rate) from Kepler's
    third law, assuming a circular orbit around a spherical Earth.

    Args:
        semimajor_axis (float | numpy.ndarray): Orbit semimajor axis (meters).

    Returns:
        float | numpy.ndarray: Orbit mean motion (degrees/second).
    """
    return np.degrees(np.sqrt(constants.EARTH_MU / semimajor_axis**3))


@broadcast_floats
def mean_motion_to_orbit_period(mean_motion: float | np.ndarray) -> float | np.ndarray:
    """
    Fast computation of orbital period: the time (360 degrees of mean
    motion) to complete one revolution. This function is its own inverse:
    calling it again on a period (seconds) recovers the mean motion
    (degrees/second), since both are 360 divided by the other.

    Args:
        mean_motion (float | numpy.ndarray): Orbit mean motion (degrees/second).

    Returns:
        float | numpy.ndarray: Orbital period (seconds).
    """
    return 360 / mean_motion


@broadcast_floats
def mean_motion_to_semimajor_axis(
    mean_motion: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of semimajor axis from Kepler's third law, assuming a
    circular orbit around a spherical Earth. This is the inverse of
    `semimajor_axis_to_mean_motion`.

    Args:
        mean_motion (float | numpy.ndarray): Orbit mean motion (degrees/second).

    Returns:
        float | numpy.ndarray: The semimajor axis (meters).
    """
    return np.cbrt(constants.EARTH_MU / (np.radians(mean_motion) ** 2))


@broadcast_floats
def semimajor_axis_to_orbit_period(
    semimajor_axis: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of orbital period from Kepler's third law, assuming a
    circular orbit around a spherical Earth.

    Args:
        semimajor_axis (float | numpy.ndarray): Orbit semimajor axis (meters).

    Returns:
        float | numpy.ndarray: Orbital period (seconds).
    """
    return mean_motion_to_orbit_period(semimajor_axis_to_mean_motion(semimajor_axis))


@broadcast_floats
def _wrap_angle(angle: float | np.ndarray) -> float | np.ndarray:
    """
    Wraps an angle to [-pi, pi).

    Args:
        angle (float | numpy.ndarray): Angle (radians).

    Returns:
        float | numpy.ndarray: the angle, wrapped (radians).
    """
    return angle - 2 * np.pi * np.floor((angle + np.pi) / (2 * np.pi))


@broadcast_floats
def mean_anomaly_to_true_anomaly(
    mean_anomaly: float | np.ndarray, eccentricity: float | np.ndarray = 0
) -> float | np.ndarray:
    """
    Computes orbit true anomaly from mean anomaly, solving Kepler's equation
    (M = E - e sin E) for the eccentric anomaly with Newton's method.

    The true anomaly is in the same revolution as the mean anomaly (equal at
    periapsis and apoapsis), so a mean anomaly in [0, 360) gives a true
    anomaly in [0, 360).

    Args:
        mean_anomaly (float | numpy.ndarray): Orbit mean anomaly (degrees).
        eccentricity (float | numpy.ndarray): Orbit eccentricity, in [0, 1).

    Returns:
        float | numpy.ndarray: Orbit true anomaly (degrees).
    """
    mean_anomaly_rad = np.radians(mean_anomaly)
    wrapped = _wrap_angle(mean_anomaly_rad)
    # start from the mean anomaly, or from apoapsis for very eccentric orbits,
    # where Newton's method converges for every mean anomaly
    eccentric_anomaly = np.where(
        eccentricity < 0.8, wrapped, np.where(wrapped >= 0, np.pi, -np.pi)
    )
    # each element stops at its own convergence, independent of the others
    active = np.ones(np.shape(eccentric_anomaly), dtype=bool)
    for _ in range(50):
        step = (
            eccentric_anomaly - eccentricity * np.sin(eccentric_anomaly) - wrapped
        ) / (1 - eccentricity * np.cos(eccentric_anomaly))
        step = np.where(active, step, 0.0)
        eccentric_anomaly = eccentric_anomaly - step
        active = active & ~(np.abs(step) < 1e-15)
        if not np.any(active):
            break
    true_anomaly_rad = 2 * np.arctan2(
        np.sqrt(1 + eccentricity) * np.sin(eccentric_anomaly / 2),
        np.sqrt(1 - eccentricity) * np.cos(eccentric_anomaly / 2),
    )
    # exactly the mean anomaly for a circular orbit, whatever the rounding
    # of the trigonometric functions
    return np.where(
        eccentricity == 0,
        mean_anomaly,
        np.degrees(mean_anomaly_rad + (true_anomaly_rad - wrapped)),
    )


@broadcast_floats
def true_anomaly_to_mean_anomaly(
    true_anomaly: float | np.ndarray, eccentricity: float | np.ndarray = 0
) -> float | np.ndarray:
    """
    Computes orbit mean anomaly from true anomaly, through the eccentric
    anomaly (M = E - e sin E).

    The mean anomaly is in the same revolution as the true anomaly (equal at
    periapsis and apoapsis), so a true anomaly in [0, 360) gives a mean
    anomaly in [0, 360).

    Args:
        true_anomaly (float | numpy.ndarray): Orbit true anomaly (degrees).
        eccentricity (float | numpy.ndarray): Orbit eccentricity, in [0, 1).

    Returns:
        float | numpy.ndarray: Orbit mean anomaly (degrees).
    """
    true_anomaly_rad = np.radians(true_anomaly)
    wrapped = _wrap_angle(true_anomaly_rad)
    eccentric_anomaly = 2 * np.arctan2(
        np.sqrt(1 - eccentricity) * np.sin(wrapped / 2),
        np.sqrt(1 + eccentricity) * np.cos(wrapped / 2),
    )
    mean_anomaly_rad = eccentric_anomaly - eccentricity * np.sin(eccentric_anomaly)
    # exactly the true anomaly for a circular orbit, whatever the rounding of
    # the trigonometric functions
    return np.where(
        eccentricity == 0,
        true_anomaly,
        np.degrees(true_anomaly_rad + (mean_anomaly_rad - wrapped)),
    )


@broadcast_floats
def compute_apoapsis_radius(
    semimajor_axis: float | np.ndarray, eccentricity: float | np.ndarray
) -> float | np.ndarray:
    """
    Fast computation of the apoapsis radius: the maximum orbit-to-Earth's-
    center distance, at the far point of the ellipse from the focus.

    Args:
        semimajor_axis (float | numpy.ndarray): Orbit semimajor axis (meters).
        eccentricity (float | numpy.ndarray): Orbit eccentricity.

    Returns:
        float | numpy.ndarray: The apoapsis radius (meters).
    """
    return semimajor_axis * (1 + eccentricity)


@broadcast_floats
def compute_hohmann_delta_v(
    radius: float | np.ndarray, other_radius: float | np.ndarray
) -> float | np.ndarray:
    """
    Fast computation of the velocity (the sum of the magnitudes of its two
    burns) of a Hohmann transfer between coplanar circular orbits: a burn
    onto an ellipse whose apsides are the two radii, and a burn at its other
    apsis onto the other circular orbit.

    Args:
        radius (float | numpy.ndarray): The radius (meters) of the first orbit.
        other_radius (float | numpy.ndarray): The radius (meters) of the other orbit.

    Returns:
        float | numpy.ndarray: The velocity (meters/second).
    """
    r_1, r_2 = radius, other_radius
    v_1 = np.sqrt(constants.EARTH_MU / r_1)
    v_2 = np.sqrt(constants.EARTH_MU / r_2)
    transfer = 2 / (r_1 + r_2)
    return np.abs(v_1 * (np.sqrt(r_2 * transfer) - 1)) + np.abs(
        v_2 * (1 - np.sqrt(r_1 * transfer))
    )


@broadcast_floats
def compute_j2_raan_rate(
    semimajor_axis: float | np.ndarray,
    inclination: float | np.ndarray,
    eccentricity: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of the secular precession rate of the right ascension
    of the ascending node (nodal regression) due to Earth's J2 oblateness
    perturbation. The rate is negative (westward regression) for prograde
    orbits (inclination < 90 degrees), zero for polar orbits (cos(90) = 0),
    and positive for retrograde orbits. Sun-synchronous orbits are defined
    by choosing an inclination that makes this rate equal to the Earth's
    mean motion around the Sun (about 360/365.2422 degrees/day).

    Args:
        semimajor_axis (float | numpy.ndarray): Orbit semimajor axis (meters).
        inclination (float | numpy.ndarray): Orbit inclination (degrees).
        eccentricity (float | numpy.ndarray): Orbit eccentricity.

    Returns:
        float | numpy.ndarray: The right ascension of ascending node precession rate
            (degrees/second).
    """
    return (
        -3
        / 2
        * constants.EARTH_J2
        * semimajor_axis_to_mean_motion(semimajor_axis)
        * (constants.EARTH_EQUATORIAL_RADIUS / (semimajor_axis * (1 - eccentricity**2)))
        ** 2
        * np.cos(np.radians(inclination))
    )


@broadcast_floats
def compute_j2_aop_rate(
    semimajor_axis: float | np.ndarray,
    inclination: float | np.ndarray,
    eccentricity: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of the secular precession rate of the argument of
    periapsis due to Earth's J2 oblateness perturbation. The rate is
    positive below the critical inclination (~63.43 degrees, where
    5*cos^2(inclination) - 1 = 0), negative above it, and exactly zero at
    the critical inclination itself. Molniya-type orbits use this
    critical inclination specifically so their periapsis (and apoapsis)
    location does not drift over time.

    Args:
        semimajor_axis (float | numpy.ndarray): Orbit semimajor axis (meters).
        inclination (float | numpy.ndarray): Orbit inclination (degrees).
        eccentricity (float | numpy.ndarray): Orbit eccentricity.

    Returns:
        float | numpy.ndarray: The argument of periapsis rate (degrees/second).
    """
    return (
        3
        / 4
        * constants.EARTH_J2
        * semimajor_axis_to_mean_motion(semimajor_axis)
        * (constants.EARTH_EQUATORIAL_RADIUS / (semimajor_axis * (1 - eccentricity**2)))
        ** 2
        * (5 * np.cos(np.radians(inclination)) ** 2 - 1)
    )


@broadcast_floats
def compute_j2_mean_motion_rate(
    semimajor_axis: float | np.ndarray,
    inclination: float | np.ndarray,
    eccentricity: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of the secular correction to mean anomaly's rate of
    advance (beyond the unperturbed two-body mean motion) due to Earth's
    J2 oblateness perturbation. Unlike the argument of periapsis rate,
    this correction is generally nonzero even at the critical inclination
    (~63.43 degrees), since its trigonometric factor
    (3*cos^2(inclination) - 1) only vanishes near ~54.7 degrees, not
    ~63.43 degrees. The true ("anomalistic") mean motion is the
    unperturbed mean motion plus this correction; the anomalistic period
    (time from periapsis to periapsis) is 360 degrees divided by that
    sum, rather than by the unperturbed mean motion alone.

    Args:
        semimajor_axis (float | numpy.ndarray): Orbit semimajor axis (meters).
        inclination (float | numpy.ndarray): Orbit inclination (degrees).
        eccentricity (float | numpy.ndarray): Orbit eccentricity.

    Returns:
        float | numpy.ndarray: The correction to the mean anomaly rate (degrees/second).
    """
    return (
        3
        / 4
        * constants.EARTH_J2
        * semimajor_axis_to_mean_motion(semimajor_axis)
        * (constants.EARTH_EQUATORIAL_RADIUS / (semimajor_axis * (1 - eccentricity**2)))
        ** 2
        * np.sqrt(1 - eccentricity**2)
        * (3 * np.cos(np.radians(inclination)) ** 2 - 1)
    )


def compute_argument_of_latitude(
    position: npt.ArrayLike, velocity: npt.ArrayLike
) -> float | npt.NDArray[np.float64]:
    """
    Computes the argument of latitude (degrees, from 0 to 360): the angle in
    the orbit plane from the ascending node to the satellite, in the
    direction of motion (0 at the ascending node, 90 at the northernmost
    point, 180 at the descending node, and 270 at the southernmost point).

    Args:
        position (numpy.typing.ArrayLike): Inertial position(s), with shape
            (3,) or (3, N).
        velocity (numpy.typing.ArrayLike): Inertial velocity(ies), with shape
            (3,) or (3, N).

    Returns:
        float | numpy.typing.NDArray[numpy.float64]: the argument(s) of latitude (degrees)
    """
    r = np.asarray(position, dtype=float)
    h = np.cross(r, np.asarray(velocity, dtype=float), axis=0)
    h = h / np.linalg.norm(h, axis=0)
    # unit vector toward the ascending node (z cross h)
    node = np.stack([-h[1], h[0], np.zeros_like(h[0])])
    node = node / np.linalg.norm(node, axis=0)
    # unit vector 90 degrees ahead of the node in the orbit plane
    ahead = np.cross(h, node, axis=0)
    u = np.mod(
        np.degrees(np.arctan2(np.sum(r * ahead, axis=0), np.sum(r * node, axis=0))),
        360,
    )
    return float(u) if np.ndim(u) == 0 else u


def compute_ascending_argument_of_latitude(
    latitude: float, altitude: float, inclination: float
) -> float:
    """
    Computes the argument of latitude (degrees, from 0 to 360) at which a
    circular orbit, ascending, passes over a geodetic latitude.

    Args:
        latitude (float): The geodetic latitude (degrees) of the satellite.
        altitude (float): The satellite's altitude (meters).
        inclination (float): The orbit's inclination (degrees).

    Returns:
        float: The argument of latitude (degrees, from 0 to 360).

    Raises:
        ValueError: If the orbit does not reach the latitude.
    """
    phi = np.radians(latitude)
    e2 = constants.EARTH_ECCENTRICITY**2
    normal = constants.EARTH_EQUATORIAL_RADIUS / np.sqrt(1 - e2 * np.sin(phi) ** 2)
    geocentric = np.arctan2(
        (normal * (1 - e2) + altitude) * np.sin(phi), (normal + altitude) * np.cos(phi)
    )
    ratio = np.sin(geocentric) / np.sin(np.radians(inclination))
    if abs(ratio) > 1:
        raise ValueError(
            f"an orbit inclined by {inclination} deg does not reach latitude {latitude}"
        )
    return float(np.mod(np.degrees(np.arcsin(ratio)), 360))


def compute_vnb_frame(
    orbit_track: Geocentric,
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Computes the unit vectors of a satellite's VNB (velocity, normal,
    binormal) frame: along its inertial velocity (V), normal to its orbit
    plane (N, along the angular momentum), and completing the right-handed
    frame (B, V x N), which coincides with the radial direction only for a
    circular orbit.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): The satellite orbit track
            (inertial position and velocity).

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
            the V, N, and B unit vectors (inertial, shape (3, ...))
    """
    rx_pv = orbit_track
    rx_p_m = np.array(rx_pv.position.m)
    rx_v_m_per_s = np.array(rx_pv.velocity.m_per_s)
    # unit vector tangent to receiver orbit plane (VNB x-axis)
    rx_v_u = np.divide(rx_v_m_per_s, np.linalg.norm(rx_v_m_per_s, axis=0))
    # unit vector normal to receiver orbit plane (VNB y-axis)
    rx_n_u = np.cross(rx_p_m, rx_v_m_per_s, 0, 0, -1).T
    rx_n_u = np.divide(rx_n_u, np.linalg.norm(rx_n_u, axis=0))
    # unit vector completing the right-handed VNB frame (V x N),
    # perpendicular to both V and N by construction. This is NOT the same
    # as the position unit vector (r-hat): the two coincide only for a
    # circular orbit.
    rx_b_u = np.cross(rx_v_u, rx_n_u, 0, 0, -1).T
    return rx_v_u, rx_n_u, rx_b_u


def _check_angle_profile(
    profile: list[tuple[float, float]] | None, kind: str
) -> list[tuple[float, float]] | None:
    """
    Checks that an angle profile's arguments of latitude lie in [0, 360) and
    its angles in [-180, 180], and sorts it by argument of latitude.

    Args:
        profile (list[tuple[float, float]] | None): (argument of latitude,
            angle) pairs (degrees).
        kind (str): The kind of angle (for example, "Roll"), for messages.

    Returns:
        list[tuple[float, float]] | None: the sorted profile
    """
    if profile is None:
        return None
    for argument, angle in profile:
        if not 0 <= argument < 360:
            raise ValueError("Arguments of latitude must be in [0, 360).")
        if not -180 <= angle <= 180:
            raise ValueError(f"{kind} angles must be in [-180, 180].")
    return sorted(profile)


def _interpolate_angle_profile(
    profile: list[tuple[float, float]], orbit_track: Geocentric
) -> float | npt.NDArray[np.float64]:
    """
    Interpolates an angle profile linearly and periodically at the
    satellite's argument(s) of latitude.

    Args:
        profile (list[tuple[float, float]]): (argument of latitude, angle) pairs.
        orbit_track (skyfield.positionlib.Geocentric): The satellite
            position/velocity (in an inertial frame).

    Returns:
        float | numpy.typing.NDArray[numpy.float64]: the angle(s) (degrees)
    """
    argument = compute_argument_of_latitude(
        orbit_track.position.m, orbit_track.velocity.m_per_s
    )
    arguments, angles = zip(*profile)
    angle = np.interp(argument, arguments, angles, period=360)
    return float(angle) if np.ndim(angle) == 0 else angle
