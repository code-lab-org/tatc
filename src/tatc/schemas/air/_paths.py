"""
Internal helpers of the paths of trajectories, shared with
`tatc.preprocess.airborne`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta

import numpy as np
import numpy.typing as npt

from ..._core.geometry import WGS84_GEOD
from ...constants import EARTH_ECCENTRICITY, EARTH_EQUATORIAL_RADIUS

# tolerance (seconds) of the times at the ends of the parts of a trajectory,
# which absorbs their rounding
TIME_TOLERANCE = 1e-6


def get_radius_of_curvature(latitude: npt.NDArray, azimuth: npt.NDArray) -> npt.NDArray:
    """
    Gets the radius of curvature (meters) of the WGS 84 ellipsoid in an
    azimuth at a latitude (by Euler's theorem, from its meridian and prime
    vertical radii of curvature), by which a horizontal distance at an
    altitude scales to the distance over the ellipsoid below.

    Args:
        latitude (numpy.typing.NDArray): The geodetic latitudes (degrees).
        azimuth (numpy.typing.NDArray): The azimuths (degrees clockwise from
            north).

    Returns:
        numpy.typing.NDArray: the radii of curvature (meters)
    """
    lat, azi = np.radians(latitude), np.radians(azimuth)
    e2 = EARTH_ECCENTRICITY**2
    w = 1 - e2 * np.sin(lat) ** 2
    meridian = EARTH_EQUATORIAL_RADIUS * (1 - e2) / w**1.5
    prime = EARTH_EQUATORIAL_RADIUS / np.sqrt(w)
    return 1 / (np.cos(azi) ** 2 / meridian + np.sin(azi) ** 2 / prime)


def split_at_gaps(seconds: npt.ArrayLike, max_gap: timedelta | None) -> list:
    """
    Splits states (in increasing order of time) into the parts between gaps
    longer than a maximum gap, as those of a trajectory (see
    `Trajectory.max_gap`).

    Args:
        seconds (numpy.typing.ArrayLike): The time (seconds) of each state.
        max_gap (datetime.timedelta | None): The longest time between
            consecutive states of a part, or `None` for no gaps.

    Returns:
        list[numpy.typing.NDArray]: the indices of the states of each part
    """
    seconds = np.asarray(seconds, dtype=float)
    index = np.arange(len(seconds))
    if max_gap is None:
        return [index]
    return np.split(
        index, np.flatnonzero(np.diff(seconds) > max_gap.total_seconds()) + 1
    )


def sample_geodesics(
    longitude: npt.ArrayLike, latitude: npt.ArrayLike, distance: npt.ArrayLike
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Samples a path through vertices (longitudes and latitudes) at distances
    along it, following the geodesics (on the WGS 84 ellipsoid) between
    consecutive distinct vertices: at each distance, the position and the
    direction of the path (its track). A distance beyond either end extends
    the first or last geodesic.

    Args:
        longitude (numpy.typing.ArrayLike): The longitudes (degrees) of the
            vertices.
        latitude (numpy.typing.ArrayLike): The latitudes (degrees) of the
            vertices.
        distance (numpy.typing.ArrayLike): The distances (meters) along the
            path.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
            the longitudes, latitudes, and tracks (degrees clockwise from
            north) at the distances, and the cumulative length (meters) of
            the path at each distinct vertex (from zero); for a path without
            length, its first vertex and a track of zero
    """
    longitude = np.asarray(longitude, dtype=float)
    latitude = np.asarray(latitude, dtype=float)
    distance = np.asarray(distance, dtype=float)
    azimuth, _, length = WGS84_GEOD.inv(
        longitude[:-1], latitude[:-1], longitude[1:], latitude[1:]
    )
    keep = np.asarray(length) > 0
    if not np.any(keep):
        return (
            np.full(distance.shape, longitude[0]),
            np.full(distance.shape, latitude[0]),
            np.zeros(distance.shape),
            np.zeros(1),
        )
    azimuth, length = np.asarray(azimuth)[keep], np.asarray(length)[keep]
    cumulative = np.concatenate([[0.0], np.cumsum(length)])
    leg = np.clip(
        np.searchsorted(cumulative, distance, side="right") - 1, 0, len(length) - 1
    )
    sample_longitude, sample_latitude, back_azimuth = WGS84_GEOD.fwd(
        longitude[:-1][keep][leg],
        latitude[:-1][keep][leg],
        azimuth[leg],
        distance - cumulative[leg],
    )
    return (
        np.asarray(sample_longitude, dtype=float),
        np.asarray(sample_latitude, dtype=float),
        np.mod(np.asarray(back_azimuth) + 180, 360),
        cumulative,
    )
