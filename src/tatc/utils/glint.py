"""
Methods to compute the geometry of the Sun and of sun glint: the specular
reflection of the Sun on the WGS 84 ellipsoid (as on a calm water surface)
toward a satellite.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime

import numpy as np
import numpy.typing as npt
from skyfield.api import wgs84
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric
from skyfield.timelib import Time
from skyfield.toposlib import GeographicPosition

from ..constants import de421
from .._core.ellipsoid import (
    compute_reflection_point,
    get_surface_normal,
    rectangular_to_geodetic,
)
from .._core.time import to_time


def _unit(vector: npt.NDArray) -> npt.NDArray:
    """
    Normalizes vectors (stacked on the first axis).
    """
    return vector / np.linalg.norm(vector, axis=0)


def _get_sun_position(t: Time) -> npt.NDArray:
    """
    Gets the Earth-fixed (ITRS) position (meters, shape (3, N)) of the Sun
    relative to the Earth's center at times.
    """
    sun = de421["earth"].at(t).observe(de421["sun"]).frame_xyz(itrs).m
    return np.reshape(np.array(sun), (3, -1))


def compute_specular_point(
    orbit_track: Geocentric, max_iterations: int = 30
) -> GeographicPosition:
    """
    Compute the specular point (the center of the sun glint) seen from a
    satellite: the point on the WGS 84 ellipsoid where the surface normal
    bisects the directions toward the satellite and toward the Sun, so that
    sunlight reflected by a level surface there (for example, calm water)
    reaches the satellite. At the specular point, the Sun and the satellite
    are at the same elevation angle, in opposite azimuths. It is the
    reflection point of the Sun's light toward the satellite (see
    `tatc.utils.compute_reflection_point`), undefined (`NaN`) where the Sun
    is below the horizon at the point, as when the satellite is over the
    night side of the Earth.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        max_iterations (int): The maximum number of iterations.

    Returns:
        skyfield.toposlib.GeographicPosition: the specular point (one for each
            time of the orbit track).
    """
    satellite = np.reshape(np.array(orbit_track.frame_xyz(itrs).m), (3, -1))
    point = compute_reflection_point(
        satellite, _get_sun_position(orbit_track.t), max_iterations=max_iterations
    )
    longitude, latitude, _ = rectangular_to_geodetic(point)
    if np.ndim(orbit_track.t.tt) == 0:
        return wgs84.latlon(latitude[0], longitude[0])
    return wgs84.latlon(latitude, longitude)


def compute_glint_angle(
    orbit_track: Geocentric, target: GeographicPosition
) -> npt.NDArray:
    """
    Compute the glint angle (degrees) at a target: the angle between the
    direction from the target toward the satellite and the direction of the
    Sun's specular reflection at the target (the direction toward the Sun
    mirrored about the WGS 84 surface normal). It is zero at the specular
    point (see `compute_specular_point`), where a level surface reflects
    sunlight toward the satellite, and grows away from it. Sun glint
    contaminates observations of water (for example, of ocean color) at
    small glint angles, typically below about 20 to 30 degrees, whereas
    glint observations (for example, of greenhouse gases over the ocean)
    seek them.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).

    Returns:
        numpy.typing.NDArray: the glint angle (degrees).
    """
    satellite = np.reshape(np.array(orbit_track.frame_xyz(itrs).m), (3, -1))
    sun = _get_sun_position(orbit_track.t)
    position = np.reshape(np.array(target.itrs_xyz.m), (3, -1))
    up = get_surface_normal(
        np.reshape(target.longitude.degrees, -1),
        np.reshape(target.latitude.degrees, -1),
    )
    to_sun = _unit(sun - position)
    reflected = 2 * np.sum(up * to_sun, axis=0) * up - to_sun
    angle = np.degrees(
        np.arccos(
            np.clip(np.sum(_unit(satellite - position) * reflected, axis=0), -1, 1)
        )
    )
    if np.ndim(orbit_track.t.tt) == 0 and np.ndim(target.latitude.degrees) == 0:
        return angle[0]
    return angle


def compute_subsolar_latitude(at: datetime) -> float:
    """
    Computes the subsolar latitude (degrees): the geocentric latitude of the
    Sun's apparent direction, or its declination of date.

    Args:
        at (datetime.datetime): The time (timezone-aware).

    Returns:
        float: The subsolar latitude (degrees).
    """
    t = to_time(at)
    x, y, z = de421["earth"].at(t).observe(de421["sun"]).apparent().frame_xyz(itrs).m
    return float(np.degrees(np.arctan2(z, np.hypot(x, y))))
