"""
Observation utility functions.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np

from .. import constants
from ._arrays import broadcast_floats
from .._core.ellipsoid import geodetic_to_rectangular
from .orbital import compute_ground_surface_velocity, semimajor_axis_to_mean_motion


def _sin_rho(
    altitude: float | np.ndarray, elevation: float | np.ndarray
) -> float | np.ndarray:
    """
    Gets the sine of the angular radius of the Earth (a sphere of the mean
    radius raised by an elevation) seen from an altitude.
    """
    return (constants.EARTH_MEAN_RADIUS + elevation) / (
        constants.EARTH_MEAN_RADIUS + altitude
    )


def _sin_half_field_of_regard(field_of_regard: float | np.ndarray) -> np.ndarray:
    """
    Gets the sine of half a field of regard (degrees), at most a right angle
    from nadir: a wider one (up to 360 degrees, in every direction) also reaches
    the horizon.
    """
    return np.sin(np.radians(np.minimum(field_of_regard, 180)) / 2)


def _central_angle(
    sin_rho: float | np.ndarray, sin_eta: float | np.ndarray
) -> np.ndarray:
    """
    Gets the Earth central angle (radians) from nadir to the point seen at a
    nadir angle (by its sine), or to the horizon for one beyond it.
    """
    sin_eta = np.minimum(sin_rho, sin_eta)
    return np.pi / 2 - np.arcsin(sin_eta) - np.arccos(sin_eta / sin_rho)


def _nadir_angle(
    sin_rho: float | np.ndarray, central_angle: float | np.ndarray
) -> np.ndarray:
    """
    Gets the nadir angle (radians) at which a point at an Earth central angle
    (radians) from nadir is seen, or that of the horizon for one beyond it.
    """
    horizon = np.arccos(np.minimum(sin_rho, 1))
    # (without a horizon, below the elevation, the angle is not limited)
    horizon = np.where(horizon > 0, horizon, np.pi / 2)
    angle = np.clip(central_angle, -horizon, horizon)
    return np.arctan2(sin_rho * np.sin(angle), 1 - sin_rho * np.cos(angle))


@broadcast_floats
def swath_width_to_field_of_regard(
    altitude: float | np.ndarray,
    swath_width: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of the field of regard (the total angular width an
    instrument must be able to point or scan across) required to observe a
    specified ground swath width, assuming a spherical Earth (using the
    mean Earth radius) and a circular orbit at constant altitude. A swath
    that reaches beyond the horizon saturates to the field of regard of the
    horizon.

    Args:
        altitude (float | numpy.ndarray): Altitude (meters) above the mean Earth radius
            for the observing instrument.
        swath_width (float | numpy.ndarray): Ground swath width (meters): the
            cross-track distance, measured along the Earth's surface, at the specified
            elevation.
        elevation (float | numpy.ndarray): Elevation (meters) above the mean Earth
            radius of the observed swath.

    Returns:
        float | numpy.ndarray: The field of regard (degrees): the full angular width,
            centered on nadir, that the instrument must be able to point across to
            observe the swath.

    Example:
        The field of regard of a swath of 185 km from an altitude of 705 km::

            from tatc.utils import swath_width_to_field_of_regard

            field_of_regard = swath_width_to_field_of_regard(705e3, 185e3)  # degrees
    """
    angle = swath_width / 2 / (constants.EARTH_MEAN_RADIUS + elevation)
    return np.degrees(2 * _nadir_angle(_sin_rho(altitude, elevation), angle))


@broadcast_floats
def swath_width_to_field_of_view(
    altitude: float | np.ndarray,
    swath_width: float | np.ndarray,
    look_angle: float | np.ndarray = 0,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of the field of view (the angular extent, as seen
    from the satellite, spanning the near to far edge of a swath) required
    to observe a specified ground swath width centered on a given off-nadir
    look angle, assuming a spherical Earth (using the mean Earth radius)
    and a circular orbit at constant altitude. Unlike
    `swath_width_to_field_of_regard`, the swath is not centered on nadir,
    so the field of view spans asymmetrically between the near and far
    edges of the swath. An edge beyond the horizon is taken at the horizon.

    Args:
        altitude (float | numpy.ndarray): Altitude (meters) above the mean Earth radius
            for the observing instrument.
        swath_width (float | numpy.ndarray): Ground swath width (meters): the
            cross-track distance, measured along the Earth's surface, centered on the
            look angle direction.
        look_angle (float | numpy.ndarray): Off-nadir look angle (degrees), measured at
            the satellite, to the center of the swath. Saturates at the horizon-limited
            maximum.
        elevation (float | numpy.ndarray): Elevation (meters) above the mean Earth
            radius of the observed swath.

    Returns:
        float | numpy.ndarray: The field of view (degrees): the angular extent, as seen
            from the satellite, spanning the near to far edge of the swath.
    """
    sin_rho = _sin_rho(altitude, elevation)
    # the Earth central angles to the center of the swath, and to its half width
    center = _central_angle(sin_rho, np.sin(np.radians(look_angle)))
    half = swath_width / 2 / (constants.EARTH_MEAN_RADIUS + elevation)
    return np.degrees(
        _nadir_angle(sin_rho, center + half) - _nadir_angle(sin_rho, center - half)
    )


@broadcast_floats
def field_of_regard_to_swath_width(
    altitude: float | np.ndarray,
    field_of_regard: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of the ground swath width observable for a specified
    field of regard, assuming a spherical Earth (using the mean Earth
    radius) and a circular orbit at constant altitude. This is the inverse
    of `swath_width_to_field_of_regard`. A `field_of_regard` at or beyond
    the horizon-limited maximum (i.e. pointing to the horizon) saturates
    to the maximum observable swath width rather than growing without bound.

    Args:
        altitude (float | numpy.ndarray): Altitude (meters) above the mean Earth radius
            for the observing instrument.
        field_of_regard (float | numpy.ndarray): The full angular width (degrees),
            centered on nadir, that the instrument points or scans across.
        elevation (float | numpy.ndarray): Elevation (meters) above the mean Earth
            radius of the observed swath.

    Returns:
        float | numpy.ndarray: The ground swath width (meters): the cross-track
            distance, measured along the Earth's surface, at the specified elevation.
    """
    angle = _central_angle(
        _sin_rho(altitude, elevation), _sin_half_field_of_regard(field_of_regard)
    )
    return 2 * (constants.EARTH_MEAN_RADIUS + elevation) * angle


@broadcast_floats
def compute_field_of_regard(
    altitude: float | np.ndarray,
    min_elevation_angle: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of field of regard for observation with a minimum altitude angle.

    Args:
        altitude (float | numpy.ndarray): Altitude (meters) above WGS 84 datum for the
            observing instrument.
        min_elevation_angle (float | numpy.ndarray): The minimum elevation angle
            (degrees) for observation.
        elevation (float | numpy.ndarray): Elevation (meters) above WGS 84 datum to
            observe.

    Returns:
        float | numpy.ndarray: Angular width (degrees) of observation.
    """
    return 2 * compute_nadir_angle(altitude, min_elevation_angle, elevation)


@broadcast_floats
def compute_min_elevation_angle(
    altitude: float | np.ndarray,
    field_of_regard: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of minimum elevation angle required to observe a point:
    zero for a field of regard that reaches the horizon.

    Args:
        altitude (float | numpy.ndarray): Altitude (meters) above WGS 84 datum for the
            observing instrument.
        field_of_regard (float | numpy.ndarray): Angular width (degrees) of observation.
        elevation (float | numpy.ndarray): Elevation (meters) above WGS 84 datum to
            observe.

    Returns:
        float | numpy.ndarray: The minimum elevation angle (degrees) for observation.
    """
    # epsilon is the min satellite elevation for obs (grazing angle)
    cos_epsilon = _sin_half_field_of_regard(field_of_regard) / _sin_rho(
        altitude, elevation
    )
    # zero if the field of regard reaches the horizon
    return np.where(
        cos_epsilon > 1, 0.0, np.degrees(np.arccos(np.minimum(cos_epsilon, 1.0)))
    )


@broadcast_floats
def compute_max_access_time(
    altitude: float | np.ndarray, min_elevation_angle: float | np.ndarray
) -> float | np.ndarray:
    """
    Fast computation of maximum access time to observe a point.

    Args:
        altitude (float | numpy.ndarray): Orbit altitude (meters).
        min_elevation_angle (float | numpy.ndarray): Minimum elevation angle (degrees)
            for observation.

    Returns:
        float | numpy.ndarray: The maximum access time (seconds) for observation.
    """
    # angular distance from sub-satellite point to edge of viewable region
    earth_angle = compute_earth_central_angle(altitude, min_elevation_angle)
    # max access time is twice the earth central angle divided by the mean motion of the orbit
    return (
        2
        * earth_angle
        / semimajor_axis_to_mean_motion(constants.EARTH_MEAN_RADIUS + altitude)
    )


@broadcast_floats
def compute_max_transit_time(
    mean_altitude: float | np.ndarray,
    inclination: float | np.ndarray,
    along_track: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of the maximum (conservative, worst-case) transit time
    to cover a specified along-track distance, using the slowest ground
    track velocity attained over the orbit, which occurs at the orbit's
    extreme latitude (min(inclination, 180 - inclination)), not the equator.

    Args:
        mean_altitude (float | numpy.ndarray): The mean orbit altitude (meters) above
            WGS 84 datum.
        inclination (float | numpy.ndarray): The orbit inclination (degrees).
        along_track (float | numpy.ndarray): The along track distance (meters) observed
            during access.

    Returns:
        float | numpy.ndarray: The maximum access time (seconds) to traverse the along
            track distance.
    """
    # slowest velocity occurs at the orbit's extreme latitude
    extreme_latitude = np.minimum(inclination, 180 - inclination)
    v_slowest = compute_ground_surface_velocity(
        mean_altitude, 0, inclination, extreme_latitude
    )
    return along_track / v_slowest


@broadcast_floats
def compute_min_along_track_distance(
    mean_altitude: float | np.ndarray,
    inclination: float | np.ndarray,
    access_time: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast computation of the minimum (conservative, worst-case) along-track
    distance observed in a specified access time, using the slowest ground
    track velocity attained over the orbit, which occurs at the orbit's
    extreme latitude (min(inclination, 180 - inclination)), not the
    equator. This is the inverse of `compute_max_transit_time`.

    Args:
        mean_altitude (float | numpy.ndarray): The mean orbit altitude (meters) above
            WGS 84 datum.
        inclination (float | numpy.ndarray): The orbit inclination (degrees).
        access_time (float | numpy.ndarray): The access time (seconds) during
            observation.

    Returns:
        float | numpy.ndarray: The minimum along track distance (meters) observed during
            the access time.
    """
    # slowest velocity occurs at the orbit's extreme latitude
    extreme_latitude = np.minimum(inclination, 180 - inclination)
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
        velocity = float(
            np.max(
                compute_ground_surface_velocity(
                    altitude,
                    0,
                    inclination,
                    np.linspace(-extreme_latitude, extreme_latitude, 181),
                )
            )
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


@broadcast_floats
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
    return np.degrees(np.arccos(np.clip(cos_angle, -1, 1)))


@broadcast_floats
def compute_nadir_angle(
    altitude: float | np.ndarray,
    elevation_angle: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Computes the nadir angle (degrees) at which a satellite sees a point at
    an elevation angle, `eta = asin(R cos(e) / (R + h))`, on a spherical
    Earth (of the mean radius) from a circular orbit: half the field of
    regard of a minimum elevation angle (see `compute_field_of_regard`).

    Args:
        altitude (float | numpy.ndarray): The altitude (meters) of the
            satellite above the mean Earth radius.
        elevation_angle (float | numpy.ndarray): The elevation angle
            (degrees) of the satellite seen from the point.
        elevation (float | numpy.ndarray): The elevation (meters) of the point.

    Returns:
        float | numpy.ndarray: The nadir angle (degrees).
    """
    return np.degrees(
        np.arcsin(_sin_rho(altitude, elevation) * np.cos(np.radians(elevation_angle)))
    )


@broadcast_floats
def compute_earth_central_angle(
    altitude: float | np.ndarray,
    elevation_angle: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Computes the Earth central angle (degrees) between a satellite's nadir
    and a point that sees it at an elevation angle, `lambda = 90 - e - eta`
    (see `compute_nadir_angle`): the angular radius of the footprint of a
    minimum elevation angle, whose ground radius is `R lambda` (in radians).

    Args:
        altitude (float | numpy.ndarray): The altitude (meters) of the
            satellite above the mean Earth radius.
        elevation_angle (float | numpy.ndarray): The elevation angle
            (degrees) of the satellite seen from the point.
        elevation (float | numpy.ndarray): The elevation (meters) of the point.

    Returns:
        float | numpy.ndarray: The Earth central angle (degrees).
    """
    return (
        90 - elevation_angle - compute_nadir_angle(altitude, elevation_angle, elevation)
    )


@broadcast_floats
def compute_slant_range(
    altitude: float | np.ndarray,
    elevation_angle: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Computes the distance (meters) from a point to a satellite that it sees
    at an elevation angle, `sqrt((R + h)^2 - (R cos e)^2) - R sin e`, on a
    spherical Earth (of the mean radius, raised by the point's elevation):
    the range of a link at the edge of the coverage of a minimum elevation
    angle (see `compute_link_rate`).

    Args:
        altitude (float | numpy.ndarray): The altitude (meters) of the
            satellite above the mean Earth radius.
        elevation_angle (float | numpy.ndarray): The elevation angle
            (degrees) of the satellite seen from the point.
        elevation (float | numpy.ndarray): The elevation (meters) of the point.

    Returns:
        float | numpy.ndarray: The slant range (meters).
    """
    radius = constants.EARTH_MEAN_RADIUS + elevation
    orbit = constants.EARTH_MEAN_RADIUS + altitude
    angle = np.radians(elevation_angle)
    return np.sqrt(orbit**2 - (radius * np.cos(angle)) ** 2) - radius * np.sin(angle)


@broadcast_floats
def compute_coverage_area(
    altitude: float | np.ndarray,
    min_elevation_angle: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Computes the area (square meters) of the footprint of a satellite at a
    minimum elevation angle: the spherical cap `2 pi R^2 (1 - cos lambda)`
    of its Earth central angle (see `compute_earth_central_angle`).

    Args:
        altitude (float | numpy.ndarray): The altitude (meters) of the
            satellite above the mean Earth radius.
        min_elevation_angle (float | numpy.ndarray): The minimum elevation
            angle (degrees).
        elevation (float | numpy.ndarray): The elevation (meters) of the footprint.

    Returns:
        float | numpy.ndarray: The area (square meters).
    """
    angle = np.radians(
        compute_earth_central_angle(altitude, min_elevation_angle, elevation)
    )
    radius = constants.EARTH_MEAN_RADIUS + elevation
    return 2 * np.pi * radius**2 * (1 - np.cos(angle))


@broadcast_floats
def compute_min_altitude(
    earth_central_angle: float | np.ndarray,
    min_elevation_angle: float | np.ndarray,
    elevation: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Computes the least altitude (meters, above the mean Earth radius) of a
    circular orbit whose footprint at a minimum elevation angle has an Earth
    central angle, `R cos e / sin(90 - e - lambda) - R`, the inverse of
    `compute_earth_central_angle`: for example, the least altitude at which
    `n` satellites in a plane cover a continuous street along it (of central
    angle `180 / n` degrees) at a minimum elevation angle.

    Args:
        earth_central_angle (float | numpy.ndarray): The Earth central
            angle (degrees) of the footprint, less than `90 - e`.
        min_elevation_angle (float | numpy.ndarray): The minimum elevation
            angle (degrees).
        elevation (float | numpy.ndarray): The elevation (meters) of the footprint.

    Returns:
        float | numpy.ndarray: The altitude (meters).

    Raises:
        ValueError: if a central angle is not in `(0, 90 - e)`.
    """
    limit = 90 - min_elevation_angle
    if np.any(earth_central_angle <= 0) or np.any(earth_central_angle >= limit):
        raise ValueError(
            "the Earth central angle must be positive and less than 90 degrees "
            + "less the minimum elevation angle"
        )
    radius = constants.EARTH_MEAN_RADIUS + elevation
    return (
        radius
        * np.cos(np.radians(min_elevation_angle))
        / np.sin(np.radians(limit - earth_central_angle))
        - constants.EARTH_MEAN_RADIUS
    )


@broadcast_floats
def estimate_visits_per_day(
    latitude: float | np.ndarray,
    altitude: float | np.ndarray,
    inclination: float | np.ndarray,
    swath_width: float | np.ndarray,
) -> float | np.ndarray:
    """
    Fast estimate of the visits a day of a point at a latitude by a satellite
    with a swath in a circular orbit, averaged over longitudes, from the
    geometry of the swath: the satellite crosses the latitude twice a
    revolution (northward and southward) below its highest latitude, and
    each pass covers the width of the swath across its track, whose angle to
    the parallel follows from the inclination, so that the visits a day are
    `n w / (pi R sqrt(cos^2(latitude) - cos^2(inclination)))` for `n`
    revolutions a day (of a Keplerian orbit), a swath width `w`, and the
    Earth's mean radius `R`. Sum the visits of the satellites of a
    constellation (they do not depend on its arrangement in planes).

    The estimate neglects the Earth's rotation under the track and the
    curvature of the swath, and counts no visits beyond the highest latitude
    (where a swath reaches half its width further); it rises steeply toward
    the highest latitude, where the tracks run along the parallel, and is at
    most two visits a revolution, and one a revolution at the highest
    latitude itself (such as the equator of an equatorial orbit), whose
    track touches the parallel once a revolution. Within a few degrees of the highest
    latitude, collect observations instead (see
    `tatc.analysis.collect_observations`); elsewhere, it is within a few
    percent of them for swaths of tens of kilometers.

    Args:
        latitude (float | numpy.ndarray): The latitude (degrees) of the point.
        altitude (float | numpy.ndarray): The altitude (meters) of the orbit.
        inclination (float | numpy.ndarray): The inclination (degrees) of the
            orbit.
        swath_width (float | numpy.ndarray): The width (meters) of the swath
            on the ground (see `field_of_regard_to_swath_width`).

    Returns:
        float | numpy.ndarray: The visits a day.
    """
    revolutions = (
        semimajor_axis_to_mean_motion(constants.EARTH_MEAN_RADIUS + altitude)
        * 86400
        / 360
    )
    cos2 = np.cos(np.radians(latitude)) ** 2
    cos2i = np.cos(np.radians(inclination)) ** 2
    # the highest latitude, within rounding
    turning = np.abs(cos2 - cos2i) <= 1e-12
    excess = np.where((cos2 > cos2i) & ~turning, cos2 - cos2i, np.inf)
    visits = revolutions * swath_width / (np.pi * constants.EARTH_MEAN_RADIUS)
    return np.where(
        turning, revolutions, np.minimum(visits / np.sqrt(excess), 2 * revolutions)
    )
