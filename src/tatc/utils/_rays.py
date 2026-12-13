"""
Internal helpers projecting the rays of instruments onto the Earth's surface
and limb, and shifting positions between frames and along the track.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any

import numpy as np
import numpy.typing as npt
from shapely.geometry import MultiPolygon, Polygon
from skyfield.constants import AU_M, DAY_S
from skyfield.framelib import itrs
from skyfield.functions import _T, mxv
from skyfield.positionlib import Geocentric
from skyfield.timelib import Time

from .._core.earth_orientation import interpolate_earth_orientation
from .._core.ellipsoid import (
    compute_ellipsoid_intersection,
    geodetic_to_rectangular,
    get_axes,
    intersect_limb,
    rectangular_to_geodetic,
)
from .._core.frames import (
    NadirReference,
    VelocityFrame,
    compute_nadir_axes,
    rotate_view_axes,
)
from ._polygons import build_split_polygons


def shift_along_track(orbit_track: Geocentric, seconds: npt.ArrayLike) -> Geocentric:
    """
    Shifts satellite positions along their Earth-fixed velocity (a linear
    approximation of the motion relative to the ground over a short time).

    Args:
        orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
        seconds (numpy.typing.ArrayLike): The shift (seconds) at each time.

    Returns:
        skyfield.positionlib.Geocentric: The shifted satellite position/velocity.
    """
    position, velocity = orbit_track.frame_xyz_and_velocity(itrs)
    shifted = np.array(position.m) + np.array(velocity.m_per_s) * seconds
    # rotate from Earth-fixed to inertial (GCRS) coordinates at the same times
    gcrs = np.einsum("ji...,j...->i...", itrs.rotation_at(orbit_track.t), shifted)
    return Geocentric(
        gcrs / AU_M, orbit_track.velocity.au_per_d, orbit_track.t, center=399
    )


def get_rectangular_ray_coefficients(
    angle: float, tan_a_2: float, tan_c_2: float
) -> tuple[float, float]:
    """
    Gets the along-track and cross-track coefficients of a ray on the
    boundary of a rectangular view (see `compute_projected_ray_position`).

    Args:
        angle (float): ray angle (radians) about the view center, of any
            value (wrapped to [0, 2*pi)).
        tan_a_2 (float): the tangent of the along-track half field of view.
        tan_c_2 (float): the tangent of the cross-track half field of view.

    Returns:
        tuple[float, float]: the along-track and cross-track coefficients.
    """
    angle = np.mod(angle, 2 * np.pi)
    # find orientation of rectangle corner (the ratio of the half-width
    # tangents, not of the fields of view, which differ for wide views)
    theta = np.arctan2(tan_a_2, tan_c_2)
    # a ray at a corner lies on two edges; it is assigned to the edge whose
    # formula stays finite there: the left or right edge, unless the view
    # has no cross-track extent (theta = pi/2), and otherwise the top or
    # bottom edge, which fails if the view has no along-track extent
    # (theta = 0), as for a line across track
    on_sides = tan_a_2 <= tan_c_2
    # compose the ray by walking around the rectangle boundary: the (v, c)
    # coefficients are determined together, one segment at a time, rather
    # than by two independently re-derived branch chains. Corners are at
    # theta, pi - theta, pi + theta, and 2*pi - theta; the pi/2, pi, and
    # 3*pi/2 splits are just internal subdivisions of a single flat edge
    # (each formula is continuous across them) chosen to keep every
    # tan() argument close to zero.
    if angle < theta or (angle == theta and on_sides):
        # right edge, upper half
        return tan_c_2 * np.tan(angle), tan_c_2
    if angle < np.pi / 2:
        # top edge, right half
        return tan_a_2, tan_a_2 * np.tan(np.pi / 2 - angle)
    if angle < np.pi - theta or (angle == np.pi - theta and not on_sides):
        # top edge, left half
        return tan_a_2, -tan_a_2 * np.tan(angle - np.pi / 2)
    if angle < np.pi:
        # left edge, upper half
        return tan_c_2 * np.tan(np.pi - angle), -tan_c_2
    if angle < np.pi + theta or (angle == np.pi + theta and on_sides):
        # left edge, lower half
        return -tan_c_2 * np.tan(angle - np.pi), -tan_c_2
    if angle < 3 * np.pi / 2:
        # bottom edge, right half
        return -tan_a_2, -tan_a_2 * np.tan(3 * np.pi / 2 - angle)
    if angle < 2 * np.pi - theta or (angle == 2 * np.pi - theta and not on_sides):
        # bottom edge, left half
        return -tan_a_2, tan_a_2 * np.tan(angle - 3 * np.pi / 2)
    # right edge, lower half
    return -tan_c_2 * np.tan(2 * np.pi - angle), tan_c_2


def is_looking_up(
    position: npt.NDArray, elevation: float, ground_elevation: float
) -> npt.NDArray[np.bool_]:
    """
    Determines whether positions lie between the ground and a target
    elevation above them (inside the WGS 84 ellipsoid with semi-axes
    extended by the target elevation, and outside the one extended by the
    ground elevation), so that views of the target look up.

    Args:
        position (numpy.typing.NDArray): The positions (meters, Earth-fixed, shape (3, N)).
        elevation (float): The target elevation (meters) above the WGS 84 ellipsoid.
        ground_elevation (float): The ground elevation (meters) above the WGS 84 ellipsoid.

    Returns:
        numpy.typing.NDArray[numpy.bool_]: whether each position looks up
    """
    inside = np.sum((position / get_axes(elevation)) ** 2, axis=0) < 1
    above = np.sum((position / get_axes(ground_elevation)) ** 2, axis=0) > 1
    return inside & above


def is_blocked_by_ground(
    position: npt.NDArray,
    direction: npt.NDArray,
    elevation: float,
    ground_elevation: float,
) -> npt.NDArray[np.bool_]:
    """
    Determines whether rays toward a target elevation above their origins
    (see `is_looking_up`) intersect the ground below their origins before
    reaching it.

    Args:
        position (numpy.typing.NDArray): The rays' origins (meters, Earth-fixed, shape (3, N)).
        direction (numpy.typing.NDArray): The rays' directions (Earth-fixed, shape (3, N)).
        elevation (float): The target elevation (meters) above the WGS 84 ellipsoid.
        ground_elevation (float): The ground elevation (meters) above the WGS 84 ellipsoid.

    Returns:
        numpy.typing.NDArray[numpy.bool_]: whether each ray is blocked
    """
    looking_up = is_looking_up(position, elevation, ground_elevation)
    if not np.any(looking_up):
        return looking_up
    _, hits = compute_ellipsoid_intersection(position, direction, ground_elevation)
    return looking_up & hits


def get_frame_pixel_rotation(
    cross_track_offset: float, along_track_offset: float
) -> tuple[float, float]:
    """
    Gets the roll and pitch angles (degrees) that rotate the axes of a
    frame view (see `ViewGeometry.FRAME`) from its center to the line of
    sight of a pixel at angular offsets from it, as a pixel is placed (see
    `PointedInstrument.compute_projected_pixel_position`): at the cone angle
    `hypot(cross_track_offset, along_track_offset)` from the center, in the
    direction of its clock angle.

    Args:
        cross_track_offset (float): The pixel's offset (degrees) across
            track, positive to the left.
        along_track_offset (float): The pixel's offset (degrees) along
            track, positive forward.

    Returns:
        tuple[float, float]: the roll and pitch angles (degrees), rotations
            of the view's axes about its along-track axis and then about its
            rolled cross-track axis (see `rotate_view_axes`).
    """
    cone = np.radians(np.hypot(cross_track_offset, along_track_offset))
    clock = np.arctan2(along_track_offset, cross_track_offset)
    return (
        float(np.degrees(np.arctan(np.tan(cone) * np.cos(clock)))),
        float(np.degrees(np.arcsin(np.sin(cone) * np.sin(clock)))),
    )


def compute_rays(
    orbit_track: Geocentric,
    cross_track_field_of_view: float,
    along_track_field_of_view: float,
    roll_angle: npt.ArrayLike = 0,
    pitch_angle: npt.ArrayLike = 0,
    is_rectangular: bool = False,
    angles: npt.ArrayLike = (0,),
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    tilt_angle: float = 0,
    attitude: Any = None,
    yaw_angle: npt.ArrayLike = 0,
    frame_offset: tuple[float, float] | None = None,
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray, npt.NDArray, npt.NDArray, bool]:
    """
    Get several rays from an instrument (see `compute_projected_rays` for
    the arguments), vectorized across rays and times. A `frame_offset`
    (the angular offsets of a pixel in a frame view, see
    `get_frame_pixel_rotation`) rotates the view center and its axes to
    the pixel's line of sight before the rays are added about it.

    Returns:
        tuple: the rays' origins (meters, Earth-fixed) and directions, the
            normals of the planes of each ray about the view center, and the
            unrotated nadir and along-track unit vectors, each with shape
            (3, K, N); and whether `orbit_track` has a vector of times
    """
    # convert to radians for internal use (with shape (K, 1) to broadcast
    # against times)
    angle = np.radians(np.reshape(np.asarray(angles, dtype=float), (-1, 1)))
    # the unrotated view axes, with shape (3, 1, N) to broadcast against rays
    p_m, n, a, c = compute_nadir_axes(
        orbit_track, velocity_frame, nadir_reference, attitude
    )
    # whether orbit_track represents a single time or a vector of times
    is_vectorized = len(np.shape(p_m)) > 1
    p_m, n, a, c = (np.reshape(x, (3, 1, -1)) for x in (p_m, n, a, c))
    # ray pointed at the field of view center (before adding the field of
    # view extent) and the along-track (v) and cross-track (u) axes of the view
    base_ray, v, u = rotate_view_axes(
        n, a, c, roll_angle, pitch_angle, tilt_angle, yaw_angle
    )
    if frame_offset is not None:
        # the axes of a pixel's view, rotated from the view center to its
        # line of sight
        base_ray, v, u = rotate_view_axes(
            base_ray, v, u, *get_frame_pixel_rotation(*frame_offset)
        )
    # construct projected rays
    if is_rectangular:
        # along track half width
        tan_a_2 = np.tan(np.radians(along_track_field_of_view / 2))
        # cross track half width
        tan_c_2 = np.tan(np.radians(cross_track_field_of_view / 2))
        v_coef, c_coef = np.reshape(
            [
                get_rectangular_ray_coefficients(x, tan_a_2, tan_c_2)
                for x in angle[:, 0]
            ],
            (-1, 2, 1),
        ).transpose(1, 0, 2)
        ray = base_ray + v * v_coef + u * c_coef
    else:
        ray = (
            base_ray
            + v * np.sin(angle) * np.tan(np.radians(along_track_field_of_view / 2))
            + u * np.cos(angle) * np.tan(np.radians(cross_track_field_of_view / 2))
        )
    shape = np.broadcast_shapes(ray.shape, (3, len(angle), 1))
    # the planes of each ray, normal to the ray's angle about the view center
    normal = v * np.sin(np.pi / 2 + angle) + u * np.cos(np.pi / 2 + angle)
    return (
        *(np.broadcast_to(x, shape) for x in (p_m, ray, normal, n, a)),
        is_vectorized,
    )


def project_rays(
    position: npt.NDArray,
    direction: npt.NDArray,
    normal: npt.NDArray,
    nadir: npt.NDArray,
    elevation: float = 0,
    ground_elevation: float = 0,
) -> tuple[npt.NDArray, npt.NDArray[np.bool_]]:
    """
    Project rays from an instrument to an elevation (see
    `compute_projected_ray_position`), vectorized across rays.

    Args:
        position (numpy.typing.NDArray): The rays' origins (meters, Earth-fixed, shape (3, M)).
        direction (numpy.typing.NDArray): The rays' directions (Earth-fixed, shape (3, M)).
        normal (numpy.typing.NDArray): The normals of the planes of each ray
            about the view center (Earth-fixed, shape (3, M)).
        nadir (numpy.typing.NDArray): The nadir unit vectors (Earth-fixed, shape (3, M)).
        elevation (float): The elevation (meters) at which project the rays.
        ground_elevation (float): The elevation (meters) of the ground, which
            blocks rays toward an elevation above the instrument.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray[numpy.bool_]]: the
            geodetic longitudes (degrees), latitudes (degrees), and altitudes
            (meters) of the projected rays (shape (3, M)), and whether each
            ray is blocked by the ground
    """
    # find the intersections of the rays and the WGS 84 ellipsoid (raised to
    # the elevation), vectorized across rays
    points, found = compute_ellipsoid_intersection(position, direction, elevation)
    geos = np.array(rectangular_to_geodetic(points))
    miss = ~found
    if np.any(miss):
        # projected points do not fall on the raised ellipsoid's surface: use the
        # points of its limb on the plane of each ray
        geos[:, miss] = np.array(
            rectangular_to_geodetic(
                intersect_limb(
                    position[:, miss], direction[:, miss], normal[:, miss], elevation
                )
            )
        )
    blocked = is_blocked_by_ground(position, direction, elevation, ground_elevation)
    if np.any(blocked):
        # rays toward a target above the instrument are blocked by the ground
        # below the horizon: use the lines of sight tangent to the ground at
        # the points of its limb in the same azimuth (on the vertical plane
        # through each ray and nadir, or the plane of the ray about the view
        # center for a ray toward nadir), extended to the target elevation
        origin, toward = position[:, blocked], direction[:, blocked]
        vertical = np.cross(nadir[:, blocked], toward, axis=0)
        toward_nadir = np.linalg.norm(vertical, axis=0) <= 1e-9 * np.linalg.norm(
            toward, axis=0
        )
        vertical[:, toward_nadir] = normal[:, blocked][:, toward_nadir]
        limb = intersect_limb(origin, toward, vertical, ground_elevation)
        horizon, _ = compute_ellipsoid_intersection(origin, limb - origin, elevation)
        geos[:, blocked] = np.array(rectangular_to_geodetic(horizon))
    return geos, blocked


def compute_horizon_region(
    longitude: float,
    latitude: float,
    altitude: float,
    elevation: float,
    ground_elevation: float,
    azimuths: npt.ArrayLike,
    min_elevation_angles: npt.ArrayLike,
) -> Polygon | MultiPolygon:
    """
    Compute the region at an elevation above an instrument that is visible
    over the horizon: the lines of sight at azimuths and minimum elevation
    angles (for example, from a terrain mask) projected to the elevation,
    where those below the horizon of the ground are projected along the
    lines of sight tangent to the ground in the same azimuth.

    Args:
        longitude (float): The instrument longitude (degrees).
        latitude (float): The instrument latitude (degrees).
        altitude (float): The instrument elevation (meters) above the WGS 84 ellipsoid.
        elevation (float): The elevation (meters) at which project the region,
            above the instrument.
        ground_elevation (float): The elevation (meters) of the ground.
        azimuths (numpy.typing.ArrayLike): The azimuths (degrees, clockwise
            from north) of the lines of sight.
        min_elevation_angles (numpy.typing.ArrayLike): The elevation angles
            (degrees, above local horizontal) of the lines of sight, limited
            to [-89, 89].

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The region.
    """
    lon, lat = np.radians(longitude), np.radians(latitude)
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    east = np.array([-np.sin(lon), np.cos(lon), 0])
    north = np.cross(up, east)
    azimuth = np.radians(np.asarray(azimuths, dtype=float))
    angle = np.radians(np.clip(np.asarray(min_elevation_angles, dtype=float), -89, 89))
    direction = (
        np.outer(east, np.cos(angle) * np.sin(azimuth))
        + np.outer(north, np.cos(angle) * np.cos(azimuth))
        + np.outer(up, np.sin(angle))
    )
    position = geodetic_to_rectangular(longitude, latitude, altitude)
    position = np.repeat(position[:, np.newaxis], len(azimuth), axis=1)
    nadir = np.repeat(-up[:, np.newaxis], len(azimuth), axis=1)
    geos, _ = project_rays(
        position,
        direction,
        np.cross(nadir, direction, axis=0),
        nadir,
        elevation,
        ground_elevation,
    )
    return build_split_polygons(geos[0][np.newaxis], geos[1][np.newaxis])[0]


def compute_projected_rays(
    orbit_track: Geocentric,
    cross_track_field_of_view: float,
    along_track_field_of_view: float,
    roll_angle: npt.ArrayLike = 0,
    pitch_angle: npt.ArrayLike = 0,
    is_rectangular: bool = False,
    angles: npt.ArrayLike = (0,),
    elevation: float = 0,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    tilt_angle: float = 0,
    ground_elevation: float = 0,
    attitude: Any = None,
    yaw_angle: npt.ArrayLike = 0,
) -> npt.NDArray:
    """
    Get the locations of several projected rays from an instrument (see
    `compute_projected_ray_position`), vectorized across rays and times:
    the view frame is computed once, and all rays are projected together.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        cross_track_field_of_view (float): the instrument cross-track field
            of view (degrees).
        along_track_field_of_view (float): the instrument along-track field
            of view (degrees).
        roll_angle (numpy.typing.ArrayLike): the roll angle (degrees): a
            scalar, an array of one per time (shape (N,)), or an array of one
            per ray (shape (K, 1)) or per ray and time (shape (K, N)).
        pitch_angle (numpy.typing.ArrayLike): the pitch angle (degrees),
            shaped as `roll_angle`.
        is_rectangular (bool): `True` if the instrument view has a rectangular
            shape (otherwise elliptical).
        angles (numpy.typing.ArrayLike): the ray angles (degrees, shape (K,))
            about the view center.
        elevation (float): The elevation (meters) at which project the rays.
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.
        tilt_angle (float): a rotation (degrees) about the cross-track axis,
            positive forward, applied before the roll angle.
        ground_elevation (float): The elevation (meters) of the ground, which
            blocks rays toward an elevation above the instrument.

        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (numpy.typing.ArrayLike): the yaw angle (degrees) about the
            nadir axis, applied first, shaped as `roll_angle`.
    Returns:
        numpy.typing.NDArray: the geodetic longitudes (degrees), latitudes
            (degrees), and altitudes (meters) of the projected rays, with
            shape (3, K, N), or (3, K) for a single time.
    """
    *rays, is_vectorized = compute_rays(
        orbit_track,
        cross_track_field_of_view,
        along_track_field_of_view,
        roll_angle,
        pitch_angle,
        is_rectangular,
        angles,
        velocity_frame,
        nadir_reference,
        tilt_angle,
        attitude,
        yaw_angle,
    )
    geos, _ = project_rays(
        *(np.reshape(x, (3, -1)) for x in rays[:4]), elevation, ground_elevation
    )
    geos = np.reshape(geos, rays[0].shape)
    return geos if is_vectorized else geos[:, :, 0]


def earth_fixed_to_geocentric(
    position: npt.NDArray, velocity: npt.NDArray, t: Time
) -> Geocentric:
    """
    Converts Earth-fixed (ITRS) positions and velocities (relative to the
    rotating Earth) to a track in the form of a satellite's orbit track, from
    which instruments project their views (see `compute_footprint`).

    Args:
        position (numpy.typing.NDArray): The positions (meters), with shape
            (3,) for a scalar time or (3, N) for N times.
        velocity (numpy.typing.NDArray): The velocities (meters per second)
            relative to the Earth-fixed frame, with the shape of the positions.
        t (skyfield.timelib.Time): The time(s).

    Returns:
        skyfield.positionlib.Geocentric: The position/velocity.
    """
    # the conversion to the inertial frame (here) and back to the Earth-fixed
    # frame (to project views) needs the Earth's orientation at each time,
    # which is costly (see interpolate_earth_orientation)
    interpolate_earth_orientation(t)
    r_au = position / AU_M
    v_au_per_d = velocity / AU_M * DAY_S
    # invert Skyfield's conversion to the Earth-fixed frame (see
    # `ICRF.frame_xyz_and_velocity`), which adds the velocity of the rotating
    # frame, so that the track converts back to this position and velocity
    rotation = itrs.rotation_at(t)
    rate = itrs._dRdt_times_RT_at(t)  # pylint: disable=protected-access
    return Geocentric(
        mxv(_T(rotation), r_au),
        mxv(_T(rotation), v_au_per_d - mxv(rate, r_au)),
        t,
        center=399,
    )
