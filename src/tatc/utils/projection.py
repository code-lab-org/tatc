"""
Projection utility functions.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric
from skyfield.toposlib import GeographicPosition

from .._core.frames import ViewGeometry  # pylint: disable=unused-import
from .._core.frames import (
    NadirReference,
    VelocityFrame,
    compute_line_of_sight,
    compute_nadir_axes,
    compute_view_frame,
)
from .._core.ellipsoid import compute_ellipsoid_intersection
from .._core.warnings import warn
from ._rays import shift_along_track

_MOVED = {
    name: "tatc.utils.footprints"
    for name in [
        "buffer_footprint",
        "buffer_target",
        "compute_footprint",
        "compute_limb",
        "compute_projected_ray_position",
        "compute_static_track",
        "compute_swept_footprints",
    ]
}
"""The module of each function moved from this module, by name."""


def __getattr__(name: str) -> Any:
    # the functions of footprints, which moved to tatc.utils.footprints (deprecated)
    if name not in _MOVED:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    warn(
        f"importing {name} from {__name__} is deprecated and will be removed in "
        f"TAT-C 4.0: import it from {_MOVED[name]} (or tatc.utils) instead",
        DeprecationWarning,
    )
    from . import footprints  # pylint: disable=import-outside-toplevel

    return getattr(footprints, name)


def compute_incidence_angle(
    orbit_track: Geocentric, target: GeographicPosition
) -> npt.NDArray:
    """
    Compute the incidence angle (degrees) at a target of the line of sight from a
    satellite: the angle between the line of sight to the satellite and the
    normal to the WGS 84 ellipsoid at the target, 90 degrees less the
    satellite's elevation angle (see `compute_local_incidence_angle` for sloped
    terrain).

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).

    Returns:
        numpy.typing.NDArray: the incidence angle(s) (degrees).
    """
    p_m = np.asarray(orbit_track.frame_xyz(itrs).m)
    up = -compute_line_of_sight(target, p_m)
    latitude = np.radians(target.latitude.degrees)
    longitude = np.radians(target.longitude.degrees)
    normal = np.stack(
        [
            np.cos(latitude) * np.cos(longitude),
            np.cos(latitude) * np.sin(longitude),
            np.sin(latitude) * np.ones_like(longitude),
        ]
    )
    if normal.ndim < up.ndim:
        normal = np.reshape(normal, (3,) + (1,) * (up.ndim - 1))
    cosine = np.sum(up * normal, axis=0) / np.linalg.norm(up, axis=0)
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


def compute_view_tangents(
    orbit_track: Geocentric,
    target: GeographicPosition,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    roll_angle: float = 0,
    pitch_angle: float = 0,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    attitude: Any = None,
    yaw_angle: float = 0,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Compute the tangents of the along-track and cross-track view angles of a
    target relative to the center of an instrument's view, using the same
    frame as `compute_projected_ray_position`: the line of sight to the
    target is parallel to `boresight + along * along_axis + cross *
    cross_axis`, where the boresight and axes are rotated from nadir by the
    yaw, roll, and pitch angles. With zero roll and pitch, a target with tangents
    `(along, cross)` lies at the center of a view with roll angle
    `arctan(cross)` and pitch angle `arctan(along / sqrt(1 + cross**2))`.
    Does not check whether the target is above the satellite's horizon.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        roll_angle (float): the instrument roll angle (degrees).
        pitch_angle (float): the instrument pitch angle (degrees).
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.

        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (float): the instrument yaw angle (degrees) about the
            nadir axis, applied before the roll angle.
    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the along-track and
            cross-track (positive left) view angle tangents (`NaN` if the
            target is not in front of the view).
    """
    p_m, boresight, along, cross = compute_view_frame(
        orbit_track,
        roll_angle,
        pitch_angle,
        velocity_frame,
        nadir_reference,
        attitude=attitude,
        yaw_angle=yaw_angle,
    )
    # line of sight from the satellite to the target
    los = compute_line_of_sight(target, p_m)
    with np.errstate(divide="ignore", invalid="ignore"):
        scale = np.sum(los * boresight, axis=0)
        scale = np.where(scale > 0, scale, np.nan)
        return np.sum(los * along, axis=0) / scale, np.sum(los * cross, axis=0) / scale


def compute_ground_sample_size(
    orbit_track: Geocentric,
    target: GeographicPosition,
    along_track_angle: float,
    cross_track_angle: float,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    roll_angle: npt.ArrayLike = 0,
    pitch_angle: npt.ArrayLike = 0,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    tilt_angle: npt.ArrayLike = 0,
    attitude: Any = None,
    yaw_angle: npt.ArrayLike = 0,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Compute the size on the ground of an angular extent centered on the line
    of sight to a target, such as the instantaneous field of view of an
    instrument's sample (or the angle between neighboring samples): the
    distances between the points where rays at half the extent on either
    side of the line of sight meet the WGS 84 ellipsoid (raised to the
    target's elevation), along track and across track. The extents lie
    along the view's along-track and cross-track axes (rotated from nadir by
    the yaw, tilt, roll, and pitch angles, see `compute_view_frame`), each made
    perpendicular to the line of sight, so the sizes include the
    lengthening of a view off nadir and the curvature of the Earth. Rays
    that miss the Earth (beyond its limb) give `NaN`.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).
        along_track_angle (float): the along-track angular extent (degrees).
        cross_track_angle (float): the cross-track angular extent (degrees).
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        roll_angle (numpy.typing.ArrayLike): the view's roll angle (degrees).
        pitch_angle (numpy.typing.ArrayLike): the view's pitch angle (degrees).
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.
        tilt_angle (numpy.typing.ArrayLike): the tilt angle (degrees) of a
            scan plane about the cross-track axis (positive forward).

        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (numpy.typing.ArrayLike): the view's yaw angle (degrees)
            about the nadir axis, applied before the tilt angle.
    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the along-track
            and cross-track sizes (meters).
    """
    p_m, los, along, cross = _compute_ground_axes(
        orbit_track,
        target,
        velocity_frame,
        roll_angle,
        pitch_angle,
        nadir_reference,
        tilt_angle,
        attitude,
        yaw_angle,
    )
    elevation = np.broadcast_to(
        np.atleast_1d(target.elevation.m).astype(float), los.shape[1:]
    )
    sizes = []
    for normal, angle in ((along, along_track_angle), (cross, cross_track_angle)):
        half = np.radians(angle) / 2
        ends = []
        for sign in (-1, 1):
            direction = np.cos(half) * los + sign * np.sin(half) * normal
            end = np.full(direction.shape, np.nan)
            for value in np.unique(elevation):
                selected = elevation == value
                point, found = compute_ellipsoid_intersection(
                    p_m[:, selected], direction[:, selected], value
                )
                end[:, selected] = np.where(found, point, np.nan)
            ends.append(end)
        sizes.append(np.linalg.norm(ends[1] - ends[0], axis=0))
    if _is_scalar(orbit_track, target):
        return sizes[0][0], sizes[1][0]
    return sizes[0], sizes[1]


def _is_scalar(orbit_track: Geocentric, target: GeographicPosition) -> bool:
    """Whether an orbit track is at one time and the target is one place."""
    return (
        np.ndim(np.asarray(orbit_track.t.tt)) == 0
        and np.ndim(target.latitude.degrees) == 0
    )


def _compute_ground_axes(
    orbit_track: Geocentric,
    target: GeographicPosition,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    roll_angle: npt.ArrayLike = 0,
    pitch_angle: npt.ArrayLike = 0,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    tilt_angle: npt.ArrayLike = 0,
    attitude: Any = None,
    yaw_angle: npt.ArrayLike = 0,
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Compute the axes of a view of a target (see `compute_ground_sample_size`):
    the Earth-fixed position (meters) of the satellite, the unit line of sight
    to the target, and the view's along-track and cross-track axes (rotated
    from nadir by the yaw, tilt, roll, and pitch angles, see
    `compute_view_frame`), each made perpendicular to the line of sight, all
    with shape (3, N).
    """
    p_m, _, along, cross = compute_view_frame(
        orbit_track,
        roll_angle,
        pitch_angle,
        velocity_frame,
        nadir_reference,
        tilt_angle,
        attitude,
        yaw_angle,
    )
    p_m, along, cross = (np.reshape(v, (3, -1)) for v in (p_m, along, cross))
    los = np.reshape(compute_line_of_sight(target, p_m), (3, -1))
    los = los / np.linalg.norm(los, axis=0)
    p_m = np.broadcast_to(p_m, los.shape)
    axes = []
    for axis in (along, cross):
        # the axis made perpendicular to the line of sight
        normal = axis - np.sum(axis * los, axis=0) * los
        axes.append(normal / np.linalg.norm(normal, axis=0))
    return p_m, los, axes[0], axes[1]


def compute_ground_sample_azimuth(
    orbit_track: Geocentric,
    target: GeographicPosition,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    roll_angle: npt.ArrayLike = 0,
    pitch_angle: npt.ArrayLike = 0,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    tilt_angle: npt.ArrayLike = 0,
    attitude: Any = None,
    yaw_angle: npt.ArrayLike = 0,
) -> npt.NDArray:
    """
    Compute the azimuth (degrees clockwise from north) on the ground of a
    view's along-track axis at a target: the direction in which a sample's
    along-track size (see `compute_ground_sample_size`) lies, which orients
    its footprint. The along-track axis (rotated from nadir by the yaw, tilt,
    roll, and pitch angles, see `compute_view_frame`), made perpendicular to
    the line of sight, is projected along the line of sight onto the plane
    tangent to the WGS 84 ellipsoid at the target, as a small turn of the
    line of sight about the cross-track axis moves the point it meets on the
    ground. Its cross-track size lies about perpendicular to it (exactly at
    nadir; a view pointed obliquely both along and across track skews its
    axes on the ground). A view grazing the ground gives `NaN`.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        roll_angle (numpy.typing.ArrayLike): the view's roll angle (degrees).
        pitch_angle (numpy.typing.ArrayLike): the view's pitch angle (degrees).
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.
        tilt_angle (numpy.typing.ArrayLike): the tilt angle (degrees) of a
            scan plane about the cross-track axis (positive forward).
        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (numpy.typing.ArrayLike): the view's yaw angle (degrees)
            about the nadir axis, applied before the tilt angle.

    Returns:
        numpy.typing.NDArray: the azimuth(s) (degrees, in [0, 360)).
    """
    _, los, along, _ = _compute_ground_axes(
        orbit_track,
        target,
        velocity_frame,
        roll_angle,
        pitch_angle,
        nadir_reference,
        tilt_angle,
        attitude,
        yaw_angle,
    )
    shape = los.shape[1:]
    latitude = np.broadcast_to(
        np.radians(np.atleast_1d(target.latitude.degrees)), shape
    )
    longitude = np.broadcast_to(
        np.radians(np.atleast_1d(target.longitude.degrees)), shape
    )
    up = np.stack(
        [
            np.cos(latitude) * np.cos(longitude),
            np.cos(latitude) * np.sin(longitude),
            np.sin(latitude),
        ]
    )
    east = np.stack([-np.sin(longitude), np.cos(longitude), np.zeros(shape)])
    north = np.stack(
        [
            -np.sin(latitude) * np.cos(longitude),
            -np.sin(latitude) * np.sin(longitude),
            np.cos(latitude),
        ]
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        slant = np.sum(los * up, axis=0)
        slant = np.where(np.abs(slant) > 1e-9, slant, np.nan)
        ground = along - np.sum(along * up, axis=0) / slant * los
    azimuth = (
        np.degrees(
            np.arctan2(np.sum(ground * east, axis=0), np.sum(ground * north, axis=0))
        )
        % 360
    )
    if _is_scalar(orbit_track, target):
        return azimuth[0]
    return azimuth


def compute_ground_advance(
    orbit_track: Geocentric,
    target: GeographicPosition,
    seconds: float,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    attitude: Any = None,
) -> npt.NDArray:
    """
    Compute the distance on the ground (meters) that a view fixed to the
    spacecraft advances at a target in a period of time: from the target to
    the point where the line of sight to it, held fixed relative to the
    view's axes (the nadir frame, or the body's axes with an attitude),
    meets the WGS 84 ellipsoid (raised to the target's elevation) after the
    satellite moves along its Earth-fixed velocity for that period (a linear
    approximation over a short period, such as that of a scan). For a
    cross-track scanner, it is the spacing along track between the samples
    of consecutive scans, which is nearly constant across the scan. Rays
    that miss the Earth give `NaN`.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).
        seconds (float): the period (seconds).
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        nadir_reference (NadirReference): The definition of the nadir
            direction.
        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), or
            `None` for a body aligned with the nadir frame (in `velocity_frame`).

    Returns:
        numpy.typing.NDArray: the distance (meters).
    """
    p_m, nadir, along, cross = (
        np.reshape(v, (3, -1))
        for v in compute_nadir_axes(
            orbit_track, velocity_frame, nadir_reference, attitude
        )
    )
    target_m = np.reshape(np.array(target.itrs_xyz.m), (3, -1))
    los = target_m - p_m
    los = los / np.linalg.norm(los, axis=0)
    # the line of sight on the axes, which move with the satellite
    components = [np.sum(los * axis, axis=0) for axis in (nadir, along, cross)]
    q_m, nadir, along, cross = (
        np.reshape(v, (3, -1))
        for v in compute_nadir_axes(
            shift_along_track(orbit_track, seconds),
            velocity_frame,
            nadir_reference,
            attitude,
        )
    )
    direction = components[0] * nadir + components[1] * along + components[2] * cross
    q_m = np.broadcast_to(q_m, direction.shape)
    elevation = np.broadcast_to(
        np.atleast_1d(target.elevation.m).astype(float), direction.shape[1:]
    )
    end = np.full(direction.shape, np.nan)
    for value in np.unique(elevation):
        selected = elevation == value
        point, found = compute_ellipsoid_intersection(
            q_m[:, selected], direction[:, selected], value
        )
        end[:, selected] = np.where(found, point, np.nan)
    distance = np.linalg.norm(end - target_m, axis=0)
    if (
        np.ndim(np.asarray(orbit_track.t.tt)) == 0
        and np.ndim(target.latitude.degrees) == 0
    ):
        return distance[0]
    return distance


def compute_view_angles(
    orbit_track: Geocentric,
    target: GeographicPosition,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    tilt_angle: float = 0,
    attitude: Any = None,
    yaw_angle: float = 0,
    along_first: bool = False,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Compute the roll and pitch angles (degrees) that point a view's center at
    a target, following the rigid rotation of `compute_projected_ray_position`
    (after the yaw angle about the nadir axis and the tilt angle about the
    cross-track axis, first by the roll angle
    about the along-track axis, then by the pitch angle about the rolled
    cross-track axis): the angles of the target in a `ViewGeometry.SCAN` view,
    whose scan plane is tilted by the tilt angle (the target's scan angle and
    its along-track angle from the scan plane). Does not check whether the
    target is above the satellite's horizon.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.
        tilt_angle (float): the tilt angle (degrees) of the scan plane about
            the cross-track axis (positive forward).

        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (float): the yaw angle (degrees) of the view about the
            nadir axis, applied before the tilt angle.
        along_first (bool): `True` for the angles in the other order, of a
            `ViewGeometry.SCAN_ALONG_FIRST` view: the pitch angle about the
            cross-track axis (from the tilt angle, as the tilt and the pitch
            rotate about the same axis), then the roll angle about the pitched
            along-track axis.
    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the roll (positive
            left) and pitch (positive forward) angles (degrees).
    """
    if along_first:
        p_m, nadir, along, cross = compute_view_frame(
            orbit_track,
            0,
            0,
            velocity_frame,
            nadir_reference,
            0,
            attitude,
            yaw_angle,
        )
        los = compute_line_of_sight(target, p_m)
        los = los / np.linalg.norm(los, axis=0)
        pitch = np.degrees(
            np.arctan2(np.sum(los * along, axis=0), np.sum(los * nadir, axis=0))
        )
        roll = np.degrees(np.arcsin(np.clip(np.sum(los * cross, axis=0), -1, 1)))
        return roll, pitch - tilt_angle
    p_m, nadir, along, cross = compute_view_frame(
        orbit_track,
        0,
        0,
        velocity_frame,
        nadir_reference,
        tilt_angle,
        attitude,
        yaw_angle,
    )
    los = compute_line_of_sight(target, p_m)
    los = los / np.linalg.norm(los, axis=0)
    roll = np.degrees(
        np.arctan2(np.sum(los * cross, axis=0), np.sum(los * nadir, axis=0))
    )
    pitch = np.degrees(np.arcsin(np.clip(np.sum(los * along, axis=0), -1, 1)))
    return roll, pitch


def compute_cone_and_azimuth(
    orbit_track: Geocentric,
    target: GeographicPosition,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    attitude: Any = None,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Compute the cone angle (from nadir) and the scan azimuth
    (about the nadir, from the along-track direction, positive to the left of
    the direction of motion) of the line of sight from a satellite to a
    target, as used to describe a conically scanning instrument. Does not
    check whether the target is above the satellite's horizon.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        target (skyfield.toposlib.GeographicPosition): the target position
            (a single target, or one target for each time of the orbit track).
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        nadir_reference (NadirReference): The definition of the nadir
            direction.

        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the cone angle
            (degrees, from 0 to 180) and scan azimuth (degrees, from -180 to
            180).
    """
    p_m, nadir, along, cross = compute_view_frame(
        orbit_track, 0, 0, velocity_frame, nadir_reference, attitude=attitude
    )
    # line of sight from the satellite to the target
    los = compute_line_of_sight(target, p_m)
    down = np.sum(los * nadir, axis=0)
    forward = np.sum(los * along, axis=0)
    left = np.sum(los * cross, axis=0)
    return (
        np.degrees(np.arctan2(np.hypot(forward, left), down)),
        np.degrees(np.arctan2(left, forward)),
    )
