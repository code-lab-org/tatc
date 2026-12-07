"""
Observation utility functions.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
from numba import njit

from .. import constants
from .ellipsoid import geodetic_to_rectangular
from .orbital import compute_ground_surface_velocity, semimajor_axis_to_mean_motion


@njit(cache=True)
def swath_width_to_field_of_regard(
    altitude: float, swath_width: float, elevation: float = 0
) -> float:
    """
    Fast computation of the field of regard (the total angular width an
    instrument must be able to point or scan across) required to observe a
    specified ground swath width, assuming a spherical Earth (using the
    mean Earth radius) and a circular orbit at constant altitude.

    Args:
        altitude (float): Altitude (meters) above the mean Earth radius for the
            observing instrument.
        swath_width (float): Ground swath width (meters): the cross-track distance,
            measured along the Earth's surface, at the specified elevation.
        elevation (float): Elevation (meters) above the mean Earth radius of the observed swath.

    Returns:
        float: The field of regard (degrees): the full angular width, centered on
        nadir, that the instrument must be able to point across to observe the swath.
    """
    # as floats, since integers can overflow when compiled
    altitude, swath_width, elevation = (
        altitude * 1.0,
        swath_width * 1.0,
        elevation * 1.0,
    )
    # rho is the angular radius of the earth viewed by the satellite
    sin_rho = (constants.EARTH_MEAN_RADIUS + elevation) / (
        constants.EARTH_MEAN_RADIUS + altitude
    )
    # lambda is the Earth central angle
    sin_lambda = np.sin((swath_width / 2) / (constants.EARTH_MEAN_RADIUS + elevation))
    # eta is the angular radius of the region viewable by the satellite
    tan_eta = sin_rho * sin_lambda / (1 - sin_rho * np.cos(np.arcsin(sin_lambda)))
    return np.degrees(2 * np.arctan(tan_eta))


@njit(cache=True)
def swath_width_to_field_of_view(
    altitude: float, swath_width: float, look_angle: float = 0, elevation: float = 0
) -> float:
    """
    Fast computation of the field of view (the angular extent, as seen
    from the satellite, spanning the near to far edge of a swath) required
    to observe a specified ground swath width centered on a given off-nadir
    look angle, assuming a spherical Earth (using the mean Earth radius)
    and a circular orbit at constant altitude. Unlike
    `swath_width_to_field_of_regard`, the swath is not centered on nadir,
    so the field of view spans asymmetrically between the near and far
    edges of the swath.

    Args:
        altitude (float): Altitude (meters) above the mean Earth radius for the
            observing instrument.
        swath_width (float): Ground swath width (meters): the cross-track distance,
            measured along the Earth's surface, centered on the look angle direction.
        look_angle (float): Off-nadir look angle (degrees), measured at the satellite,
            to the center of the swath. Saturates at the horizon-limited maximum.
        elevation (float): Elevation (meters) above the mean Earth radius of the observed swath.

    Returns:
        float: The field of view (degrees): the angular extent, as seen from the
        satellite, spanning the near to far edge of the swath.
    """
    # as floats, since integers can overflow when compiled
    altitude, swath_width, look_angle, elevation = (
        altitude * 1.0,
        swath_width * 1.0,
        look_angle * 1.0,
        elevation * 1.0,
    )
    # rho is the angular radius of the earth viewed by the satellite
    sin_rho = (constants.EARTH_MEAN_RADIUS + elevation) / (
        constants.EARTH_MEAN_RADIUS + altitude
    )
    # eta is the angular radius from sub-satellite point to center of view
    sin_eta = min(sin_rho, np.sin(np.radians(look_angle)))
    # epsilon is the satellite elevation from the center of view
    cos_epsilon = sin_eta / sin_rho
    # lambda is the Earth central angle to the center of view
    _lambda = np.pi / 2 - np.arcsin(sin_eta) - np.arccos(cos_epsilon)
    sin_lambda_1 = np.sin(
        _lambda - (swath_width / 2) / (constants.EARTH_MEAN_RADIUS + elevation)
    )
    sin_lambda_2 = np.sin(
        _lambda + (swath_width / 2) / (constants.EARTH_MEAN_RADIUS + elevation)
    )
    # eta is the angular radius of the region viewable by the satellite
    tan_eta_1 = sin_rho * sin_lambda_1 / (1 - sin_rho * np.cos(np.arcsin(sin_lambda_1)))
    tan_eta_2 = sin_rho * sin_lambda_2 / (1 - sin_rho * np.cos(np.arcsin(sin_lambda_2)))
    return np.degrees(np.arctan(tan_eta_2) - np.arctan(tan_eta_1))


@njit(cache=True)
def field_of_regard_to_swath_width(
    altitude: float, field_of_regard: float, elevation: float = 0
) -> float:
    """
    Fast computation of the ground swath width observable for a specified
    field of regard, assuming a spherical Earth (using the mean Earth
    radius) and a circular orbit at constant altitude. This is the inverse
    of `swath_width_to_field_of_regard`. A `field_of_regard` at or beyond
    the horizon-limited maximum (i.e. pointing to the horizon) saturates
    to the maximum observable swath width rather than growing without bound.

    Args:
        altitude (float): Altitude (meters) above the mean Earth radius for the
            observing instrument.
        field_of_regard (float): The full angular width (degrees), centered on
            nadir, that the instrument points or scans across.
        elevation (float): Elevation (meters) above the mean Earth radius of the observed swath.

    Returns:
        float: The ground swath width (meters): the cross-track distance,
        measured along the Earth's surface, at the specified elevation.
    """
    # as floats, since integers can overflow when compiled
    altitude, field_of_regard, elevation = (
        altitude * 1.0,
        field_of_regard * 1.0,
        elevation * 1.0,
    )
    # rho is the angular radius of the earth viewed by the satellite
    sin_rho = (constants.EARTH_MEAN_RADIUS + elevation) / (
        constants.EARTH_MEAN_RADIUS + altitude
    )
    # eta is the angular radius of the region viewable by the satellite
    sin_eta = min(sin_rho, np.sin(np.radians(field_of_regard) / 2))
    # epsilon is the min satellite elevation for obs (grazing angle)
    cos_epsilon = sin_eta / sin_rho
    # lambda is the Earth central angle
    _lambda = np.pi / 2 - np.arcsin(sin_eta) - np.arccos(cos_epsilon)
    return 2 * (constants.EARTH_MEAN_RADIUS + elevation) * _lambda


@njit(cache=True)
def compute_field_of_regard(
    altitude: float, min_elevation_angle: float, elevation: float = 0
) -> float:
    """
    Fast computation of field of regard for observation with a minimum altitude angle.

    Args:
        altitude (float): Altitude (meters) above WGS 84 datum for the observing instrument.
        min_elevation_angle (float): The minimum elevation angle (degrees) for observation.
        elevation (float): Elevation (meters) above WGS 84 datum to observe.

    Returns:
        float: Angular width (degrees) of observation.
    """
    # as floats, since integers can overflow when compiled
    altitude, min_elevation_angle, elevation = (
        altitude * 1.0,
        min_elevation_angle * 1.0,
        elevation * 1.0,
    )
    # rho is the angular radius of the earth viewed by the satellite
    sin_rho = (constants.EARTH_MEAN_RADIUS + elevation) / (
        constants.EARTH_MEAN_RADIUS + altitude
    )
    # epsilon is the min satellite elevation for obs (grazing angle)
    cos_epsilon = np.cos(np.radians(min_elevation_angle))
    # eta is the angular radius of the region viewable by the satellite
    sin_eta = sin_rho * cos_epsilon
    return np.degrees(np.arcsin(sin_eta) * 2)


@njit(cache=True)
def compute_min_elevation_angle(
    altitude: float, field_of_regard: float, elevation: float = 0
) -> float:
    """
    Fast computation of minimum elevation angle required to observe a point.

    Args:
        altitude (float): Altitude (meters) above WGS 84 datum for the observing instrument.
        field_of_regard (float): Angular width (degrees) of observation.
        elevation (float): Elevation (meters) above WGS 84 datum to observe.

    Returns:
        float: The minimum elevation angle (degrees) for observation.
    """
    # as floats, since integers can overflow when compiled
    altitude, field_of_regard, elevation = (
        altitude * 1.0,
        field_of_regard * 1.0,
        elevation * 1.0,
    )
    # eta is the angular radius of the region viewable by the satellite
    sin_eta = np.sin(np.radians(field_of_regard) / 2)
    # rho is the angular radius of the earth viewed by the satellite
    sin_rho = (constants.EARTH_MEAN_RADIUS + elevation) / (
        constants.EARTH_MEAN_RADIUS + altitude
    )
    # epsilon is the min satellite elevation for obs (grazing angle)
    cos_epsilon = sin_eta / sin_rho
    if cos_epsilon > 1:
        return 0
    return np.degrees(np.arccos(cos_epsilon))


@njit(cache=True)
def compute_max_access_time(altitude: float, min_elevation_angle: float) -> float:
    """
    Fast computation of maximum access time to observe a point.

    Args:
        altitude (float): Orbit altitude (meters).
        min_elevation_angle (float): Minimum elevation angle (degrees) for observation.

    Returns:
        float: The maximum access time (seconds) for observation.
    """
    # as floats, since integers can overflow when compiled
    altitude, min_elevation_angle = altitude * 1.0, min_elevation_angle * 1.0
    # angular distance from sub-satellite point to edge of viewable region
    earth_angle = np.degrees(
        np.arccos(
            constants.EARTH_MEAN_RADIUS
            / (constants.EARTH_MEAN_RADIUS + altitude)
            * np.cos(np.radians(min_elevation_angle))
        )
        - np.radians(min_elevation_angle)
    )
    # max access time is twice the earth central angle divided by the mean motion of the orbit
    return (
        2
        * earth_angle
        / semimajor_axis_to_mean_motion(constants.EARTH_MEAN_RADIUS + altitude)
    )


@njit(cache=True)
def compute_max_transit_time(
    mean_altitude: float, inclination: float, along_track: float
) -> float:
    """
    Fast computation of the maximum (conservative, worst-case) transit time
    to cover a specified along-track distance, using the slowest ground
    track velocity attained over the orbit, which occurs at the orbit's
    extreme latitude (min(inclination, 180 - inclination)), not the equator.

    Args:
        mean_altitude (float): The mean orbit altitude (meters) above WGS 84 datum.
        inclination (float): The orbit inclination (degrees).
        along_track (float): The along track distance (meters) observed during access.

    Returns:
        float: The maximum access time (seconds) to traverse the along track distance.
    """
    # as floats, since integers can overflow when compiled
    mean_altitude, inclination, along_track = (
        mean_altitude * 1.0,
        inclination * 1.0,
        along_track * 1.0,
    )
    # slowest velocity occurs at the orbit's extreme latitude
    extreme_latitude = min(inclination, 180 - inclination)
    v_slowest = compute_ground_surface_velocity(
        mean_altitude, 0, inclination, extreme_latitude
    )
    return along_track / v_slowest


@njit(cache=True)
def compute_min_along_track_distance(
    mean_altitude: float, inclination: float, access_time: float
) -> float:
    """
    Fast computation of the minimum (conservative, worst-case) along-track
    distance observed in a specified access time, using the slowest ground
    track velocity attained over the orbit, which occurs at the orbit's
    extreme latitude (min(inclination, 180 - inclination)), not the
    equator. This is the inverse of `compute_max_transit_time`.

    Args:
        mean_altitude (float): The mean orbit altitude (meters) above WGS 84 datum.
        inclination (float): The orbit inclination (degrees).
        access_time (float): The access time (seconds) during observation.

    Returns:
        float: The minimum along track distance (meters) observed during the access time.
    """
    # as floats, since integers can overflow when compiled
    mean_altitude, inclination, access_time = (
        mean_altitude * 1.0,
        inclination * 1.0,
        access_time * 1.0,
    )
    # slowest velocity occurs at the orbit's extreme latitude
    extreme_latitude = min(inclination, 180 - inclination)
    v_slowest = compute_ground_surface_velocity(
        mean_altitude, 0, inclination, extreme_latitude
    )
    return access_time * v_slowest


def compute_along_track_field_of_view(
    mean_altitude: float,
    time_step: float,
    inclination: float,
    latitude: float | None = None,
    eccentricity: float = 0,
) -> float:
    """
    Compute an along-track field of view tailored to a time step: the angle
    subtended at nadir (from the satellite's height above the WGS 84
    ellipsoid) by the distance the ground track advances, relative to the
    rotating Earth, in one time step. The footprints of an instrument with
    this along-track field of view, at consecutive time steps, tile the
    ground track, so that the field of view represents the integration over
    the time step.

    The ground track velocity varies with latitude by a few percent, as the
    Earth's rotation adds to the motion of a retrograde orbit (such as a
    sun-synchronous orbit) and subtracts from that of a prograde orbit. By
    default, the fastest ground track velocity over the orbit is used, with
    the satellite at its lowest height above the ellipsoid (above the
    equator, where the ellipsoid's radius is greatest, about 7 km below the
    mean altitude) and the ground track advancing over the ellipsoid's
    greatest radius. For an eccentric orbit, the angle and velocity are
    evaluated at perigee, where the footprint is shortest relative to the
    ground track's advance. Together, these make footprints tile without
    gaps over the whole orbit.

    Args:
        mean_altitude (float): The mean orbit altitude (meters) above the mean
            Earth radius.
        time_step (float): The time step (seconds).
        inclination (float): The orbit inclination (degrees).
        latitude (float | None): The geodetic latitude (degrees) at which to
            evaluate the ground track velocity and the height above the
            ellipsoid, or `None` to use the fastest ground track velocity and
            lowest height over the orbit.
        eccentricity (float): The orbit eccentricity.

    Returns:
        float: The along-track field of view (degrees).
    """
    # perigee radius and altitude (above the mean Earth radius), and the
    # factor by which the orbital velocity at perigee exceeds that of a
    # circular orbit of the same radius (conservatively applied to the ground
    # track velocity)
    radius = (constants.EARTH_MEAN_RADIUS + mean_altitude) * (1 - eccentricity)
    altitude = radius - constants.EARTH_MEAN_RADIUS
    factor = np.sqrt(1 + eccentricity)
    if latitude is None:
        # sample the latitudes reached by the orbit
        extreme_latitude = min(inclination, 180 - inclination)
        velocity = max(
            compute_ground_surface_velocity(altitude, 0, inclination, lat)
            for lat in np.linspace(-extreme_latitude, extreme_latitude, 181)
        )
        surface_radius = constants.EARTH_EQUATORIAL_RADIUS
    else:
        velocity = compute_ground_surface_velocity(altitude, 0, inclination, latitude)
        surface_radius = float(np.linalg.norm(geodetic_to_rectangular(0, latitude)))
    # the ground track advances over the ellipsoid's surface (at its radius,
    # rather than the mean Earth radius) below the satellite's height above it
    advance = (
        factor * velocity * time_step * surface_radius / constants.EARTH_MEAN_RADIUS
    )
    height = radius - surface_radius
    return float(np.degrees(2 * np.arctan(advance / 2 / height)))


def compute_local_incidence_angle(
    elevation_angle: float | np.ndarray,
    azimuth: float | np.ndarray,
    slope: float | np.ndarray = 0,
    aspect: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Compute the local incidence angle at a target on sloped terrain: the
    angle between the line of sight to the satellite and the normal to the
    terrain surface. On flat terrain (zero slope), it is the incidence angle
    on the WGS 84 ellipsoid, 90 degrees less the satellite's elevation
    angle. Terrain facing the satellite (an aspect toward its azimuth)
    reduces the angle by up to the slope, as for the foreshortened slopes in
    a side-looking radar image, and terrain facing away increases it. An
    angle above 90 degrees means the satellite views the back of the slope,
    so the target is hidden (in a radar shadow, or out of an optical
    sensor's view).

    The satellite's elevation angle and azimuth are measured from the
    target's local (geodetic) horizon, as by the `platform_alt` and
    `platform_az` columns of observations and ground pixels with platform
    angles (see
    `tatc.analysis.collect_observations` and
    `tatc.analysis.collect_ground_pixels`). See
    `tatc.preprocess.compute_terrain_slope_aspect` for the slope and aspect
    of a digital elevation model.

    Args:
        elevation_angle (float | numpy.ndarray): The satellite's elevation
            angle (degrees) above the target's horizon.
        azimuth (float | numpy.ndarray): The satellite's azimuth (degrees,
            clockwise from north) from the target.
        slope (float | numpy.ndarray): The terrain slope (degrees from
            horizontal).
        aspect (float | numpy.ndarray): The terrain aspect: the azimuth
            (degrees, clockwise from north) of the downslope direction,
            which the slope faces.

    Returns:
        float | numpy.ndarray: The local incidence angle (degrees).
    """
    elevation_angle = np.radians(elevation_angle)
    slope = np.radians(slope)
    cos_angle = np.cos(elevation_angle) * np.sin(slope) * np.cos(
        np.radians(np.subtract(azimuth, aspect))
    ) + np.sin(elevation_angle) * np.cos(slope)
    angle = np.degrees(np.arccos(np.clip(cos_angle, -1, 1)))
    return float(angle) if np.ndim(angle) == 0 else angle


def _sin_rho(altitude: npt.ArrayLike, elevation: npt.ArrayLike) -> npt.NDArray:
    """The sine of the angular radius of the Earth seen from an altitude."""
    radius = constants.EARTH_MEAN_RADIUS + np.asarray(elevation, dtype=float)
    return radius / (constants.EARTH_MEAN_RADIUS + np.asarray(altitude, dtype=float))


def _out(value: npt.NDArray) -> float | npt.NDArray:
    """A scalar as a float, or an array."""
    return float(value) if np.ndim(value) == 0 else value


def compute_nadir_angle(
    altitude: npt.ArrayLike, elevation_angle: npt.ArrayLike, elevation: float = 0
) -> float | npt.NDArray:
    """
    Computes the nadir angle (degrees) at which a satellite sees a point at
    an elevation angle, `eta = asin(R cos(e) / (R + h))`, on a spherical
    Earth (of the mean radius) from a circular orbit: half the field of
    regard of a minimum elevation angle (see `compute_field_of_regard`).

    Args:
        altitude (numpy.typing.ArrayLike): The altitude (meters) of the
            satellite above the mean Earth radius.
        elevation_angle (numpy.typing.ArrayLike): The elevation angle
            (degrees) of the satellite seen from the point.
        elevation (float): The elevation (meters) of the point.

    Returns:
        float | numpy.typing.NDArray: The nadir angle (degrees).
    """
    sin_eta = _sin_rho(altitude, elevation) * np.cos(
        np.radians(np.asarray(elevation_angle, dtype=float))
    )
    return _out(np.degrees(np.arcsin(sin_eta)))


def compute_earth_central_angle(
    altitude: npt.ArrayLike, elevation_angle: npt.ArrayLike, elevation: float = 0
) -> float | npt.NDArray:
    """
    Computes the Earth central angle (degrees) between a satellite's nadir
    and a point that sees it at an elevation angle, `lambda = 90 - e - eta`
    (see `compute_nadir_angle`): the angular radius of the footprint of a
    minimum elevation angle, whose ground radius is `R lambda` (in radians).

    Args:
        altitude (numpy.typing.ArrayLike): The altitude (meters) of the
            satellite above the mean Earth radius.
        elevation_angle (numpy.typing.ArrayLike): The elevation angle
            (degrees) of the satellite seen from the point.
        elevation (float): The elevation (meters) of the point.

    Returns:
        float | numpy.typing.NDArray: The Earth central angle (degrees).
    """
    eta = compute_nadir_angle(altitude, elevation_angle, elevation)
    return _out(90 - np.asarray(elevation_angle, dtype=float) - np.asarray(eta))


def compute_slant_range(
    altitude: npt.ArrayLike, elevation_angle: npt.ArrayLike, elevation: float = 0
) -> float | npt.NDArray:
    """
    Computes the distance (meters) from a point to a satellite that it sees
    at an elevation angle, `sqrt((R + h)^2 - (R cos e)^2) - R sin e`, on a
    spherical Earth (of the mean radius, raised by the point's elevation):
    the range of a link at the edge of the coverage of a minimum elevation
    angle (see `compute_link_rate`).

    Args:
        altitude (numpy.typing.ArrayLike): The altitude (meters) of the
            satellite above the mean Earth radius.
        elevation_angle (numpy.typing.ArrayLike): The elevation angle
            (degrees) of the satellite seen from the point.
        elevation (float): The elevation (meters) of the point.

    Returns:
        float | numpy.typing.NDArray: The slant range (meters).
    """
    radius = constants.EARTH_MEAN_RADIUS + elevation
    orbit = constants.EARTH_MEAN_RADIUS + np.asarray(altitude, dtype=float)
    angle = np.radians(np.asarray(elevation_angle, dtype=float))
    distance = np.sqrt(orbit**2 - (radius * np.cos(angle)) ** 2) - radius * np.sin(
        angle
    )
    return _out(distance)


def compute_coverage_area(
    altitude: npt.ArrayLike, min_elevation_angle: npt.ArrayLike, elevation: float = 0
) -> float | npt.NDArray:
    """
    Computes the area (square meters) of the footprint of a satellite at a
    minimum elevation angle: the spherical cap `2 pi R^2 (1 - cos lambda)`
    of its Earth central angle (see `compute_earth_central_angle`).

    Args:
        altitude (numpy.typing.ArrayLike): The altitude (meters) of the
            satellite above the mean Earth radius.
        min_elevation_angle (numpy.typing.ArrayLike): The minimum elevation
            angle (degrees).
        elevation (float): The elevation (meters) of the footprint.

    Returns:
        float | numpy.typing.NDArray: The area (square meters).
    """
    angle = np.radians(
        np.asarray(
            compute_earth_central_angle(altitude, min_elevation_angle, elevation)
        )
    )
    radius = constants.EARTH_MEAN_RADIUS + elevation
    return _out(2 * np.pi * radius**2 * (1 - np.cos(angle)))


def compute_min_altitude(
    earth_central_angle: npt.ArrayLike,
    min_elevation_angle: npt.ArrayLike,
    elevation: float = 0,
) -> float | npt.NDArray:
    """
    Computes the least altitude (meters, above the mean Earth radius) of a
    circular orbit whose footprint at a minimum elevation angle has an Earth
    central angle, `R cos e / sin(90 - e - lambda) - R`, the inverse of
    `compute_earth_central_angle`: for example, the least altitude at which
    `n` satellites in a plane cover a continuous street along it (of central
    angle `180 / n` degrees) at a minimum elevation angle.

    Args:
        earth_central_angle (numpy.typing.ArrayLike): The Earth central
            angle (degrees) of the footprint, less than `90 - e`.
        min_elevation_angle (numpy.typing.ArrayLike): The minimum elevation
            angle (degrees).
        elevation (float): The elevation (meters) of the footprint.

    Returns:
        float | numpy.typing.NDArray: The altitude (meters).

    Raises:
        ValueError: if a central angle is not in `(0, 90 - e)`.
    """
    angle = np.asarray(earth_central_angle, dtype=float)
    e = np.asarray(min_elevation_angle, dtype=float)
    if np.any(angle <= 0) or np.any(angle >= 90 - e):
        raise ValueError(
            "the Earth central angle must be positive and less than 90 degrees "
            + "less the minimum elevation angle"
        )
    radius = constants.EARTH_MEAN_RADIUS + elevation
    altitude = (
        radius * np.cos(np.radians(e)) / np.sin(np.radians(90 - e - angle))
        - constants.EARTH_MEAN_RADIUS
    )
    return _out(altitude)
