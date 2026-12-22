"""
Reference frames of views: the nadir and velocity directions that define an
instrument's frame (see `VelocityFrame`, `NadirReference`, and `ViewFrame`), its
rotation by the attitude of the body and the instrument's own angles, and lines
of sight.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric
from skyfield.toposlib import GeographicPosition

from .. import constants
from .ellipsoid import get_surface_normal, rectangular_to_geodetic


class VelocityFrame(str, Enum):
    """
    Enumeration of reference frames for the velocity vector that defines an
    instrument's along-track direction (and hence its cross-track direction,
    orthogonal to velocity and nadir).
    """

    EARTH_FIXED = "earth_fixed"
    """
    Velocity relative to the rotating Earth: the field of view is aligned
    with the ground track, as for a yaw-steered spacecraft (for example,
    zero-Doppler steering for synthetic aperture radar).
    """
    INERTIAL = "inertial"
    """
    Inertial (orbital) velocity: the field of view is aligned with the orbit
    plane, as for a spacecraft without yaw steering. Near the equator, the
    field of view is rotated by up to about 4 degrees (in low Earth orbit)
    relative to the ground track.
    """


class NadirReference(str, Enum):
    """
    Enumeration of definitions of the nadir direction, from which an
    instrument's view is rotated. The two coincide over the equator and the
    poles and otherwise differ by up to about 0.19 degrees (at middle
    latitudes), which shifts a projected view by up to about 2.7 km from
    800 km altitude.
    """

    GEODETIC = "geodetic"
    """
    The geodetic vertical: the WGS 84 ellipsoid surface normal through the
    satellite, toward the Earth (matching Skyfield's sub-satellite point).
    """
    GEOCENTRIC = "geocentric"
    """
    The geocentric direction: from the satellite toward the Earth's center.
    """


class ViewGeometry(str, Enum):
    """
    Enumeration of the geometries in which a pointed instrument's view (its
    fields of view and pixels) is defined.
    """

    FRAME = "frame"
    """
    In a plane perpendicular to the boresight (as for the focal plane of a
    framing camera or a pushbroom array): a rectangle with half widths
    `tan(field_of_view / 2)`, or an ellipse inscribed in it. The angular
    extent along track narrows away from the view center across track (in
    proportion to the cosine of the cross-track angle).
    """
    SCAN = "scan"
    """
    In angles (as for a cross-track scanner or a radar): the pitch angle tilts
    the scan plane (a rotation about the cross-track axis, as for a scanner
    that tilts fore or aft), and each direction is the tilted nadir rotated
    by a cross-track (scan) angle about the tilted along-track axis and then
    by an along-track angle about the rotated cross-track axis, with the
    fields of view as the ranges of these angles about the roll angle and
    the scan plane. The angular extent along track is constant across the
    scan, so the footprint widens along track away from nadir. A geostationary
    imager's fixed grid of scan angles whose sweep is about the x axis (that of
    GOES-R's ABI) is a `SCAN` view in the inertial frame, whose along-track
    direction is east.
    """
    SCAN_ALONG_FIRST = "scan_along_first"
    """
    In angles, as `SCAN`, but with the along-track angle first: each direction
    is nadir rotated by the along-track angle (with the pitch angle) about the
    cross-track axis, and then by the cross-track angle (with the roll angle)
    about the rotated along-track axis. The angular extent across track is
    constant along track. A geostationary imager's fixed grid of scan angles
    whose sweep is about the y axis (the convention of CGMS, as of Himawari's AHI
    and MTG's FCI) is a `SCAN_ALONG_FIRST` view in the inertial frame. Along
    track at the view's center (the scan line), it is the same as `SCAN`.
    """

    @property
    def is_scan(self) -> bool:
        """
        Whether the view is defined in angles (`SCAN` or `SCAN_ALONG_FIRST`).
        """
        return self in (ViewGeometry.SCAN, ViewGeometry.SCAN_ALONG_FIRST)


def compute_line_of_sight(
    target: GeographicPosition | npt.NDArray, p_m: npt.NDArray
) -> npt.NDArray:
    """
    Compute the Earth-fixed line of sight from a satellite to a target: a
    single target, seen from each position, or one target for each position
    (with the same number of positions as targets).

    Args:
        target (skyfield.toposlib.GeographicPosition | numpy.typing.NDArray):
            the target position(s), or their Earth-fixed coordinates (meters),
            with shape (3,) or (3, N).
        p_m (numpy.typing.NDArray): the satellite position(s) (meters), with
            shape (3,) or (3, N).

    Returns:
        numpy.typing.NDArray: the line(s) of sight (meters).
    """
    xyz = np.asarray(
        target.itrs_xyz.m if isinstance(target, GeographicPosition) else target
    )
    if xyz.ndim == 1:
        xyz = np.reshape(xyz, (3,) + (1,) * (p_m.ndim - 1))
    return xyz - p_m


@dataclass(frozen=True)
class ViewFrame:
    """
    The frame from which an instrument's view is rotated by its roll and pitch
    angles: the nadir and along-track directions, the attitude of the body, and
    the yaw angle of the instrument on it. These are the same for every view of
    an instrument (see `tatc.schemas.Instrument.view_frame`), and are given
    together so that none is left out.
    """

    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED
    """
    VelocityFrame: The reference frame of the velocity vector that defines the
    along-track direction (without an attitude).
    """
    nadir_reference: NadirReference = NadirReference.GEODETIC
    """NadirReference: The definition of the nadir direction."""
    attitude: Any = None
    """
    Any: The attitude of the spacecraft's body (see `tatc.schemas.Attitude` and
    `tatc.schemas.AttitudeSchedule`), from which the view is rotated, or `None`
    for a body aligned with the nadir frame (in `velocity_frame`).
    """
    yaw_angle: npt.ArrayLike = 0
    """
    numpy.typing.ArrayLike: The instrument yaw angle(s) (degrees) about the
    nadir axis, applied before the other angles of a view.
    """

    @property
    def arguments(self) -> dict[str, Any]:
        """
        The arguments that give this frame to the functions of views in
        `tatc.utils` (such as `tatc.utils.compute_footprint`), by name.
        """
        return dict(vars(self))

    def compute_axes(
        self,
        orbit_track: Geocentric,
        roll_angle: npt.ArrayLike = 0,
        pitch_angle: npt.ArrayLike = 0,
        tilt_angle: npt.ArrayLike = 0,
    ) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray, npt.NDArray]:
        """
        Compute the Earth-fixed position and the orthonormal unit vectors that
        orient a pointed instrument's view: the boresight (view center), the
        along-track axis, and the cross-track axis (to the left of the direction
        of motion). The view is rotated rigidly from nadir (the body's axes,
        with an attitude): first by the yaw angle about the nadir axis (positive
        turning the along-track axis to the left), then by the tilt angle about
        the (yawed) cross-track axis (positive forward), then by the roll angle
        about the (tilted) along-track axis (positive to the left), then by the
        pitch angle about the rolled cross-track axis (positive forward).

        Args:
            orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
            roll_angle (numpy.typing.ArrayLike): the instrument roll angle(s)
                (degrees).
            pitch_angle (numpy.typing.ArrayLike): the instrument pitch angle(s)
                (degrees).
            tilt_angle (numpy.typing.ArrayLike): the tilt angle(s) (degrees) of
                the plane in which the roll angle is measured, as for the scan
                plane of a scanner that tilts fore or aft.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
                the position (meters) and the boresight, along-track, and
                cross-track unit vectors, each with shape (3,) or (3, N) in
                Earth-fixed coordinates.
        """
        p_m, n, a, c = compute_nadir_axes(
            orbit_track, self.velocity_frame, self.nadir_reference, self.attitude
        )
        return (
            p_m,
            *rotate_view_axes(
                n, a, c, roll_angle, pitch_angle, tilt_angle, self.yaw_angle
            ),
        )


def compute_nadir_axes(
    orbit_track: Geocentric,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    attitude: Any = None,
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Compute the Earth-fixed position and the orthonormal unit vectors of an
    unrotated view (see `ViewFrame.compute_axes`): nadir, along-track
    (forward), and cross-track (left). With an attitude, these are the axes
    of the spacecraft's body: the nadir frame (in the attitude's velocity
    frame at each time) rotated by the body's yaw angle about the nadir
    axis, then by its roll and pitch angles (see `rotate_view_axes`).

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction (without an
            attitude).
        nadir_reference (NadirReference): The definition of the nadir
            direction.
        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
            the position (meters) and the nadir, along-track, and
            cross-track unit vectors, each with shape (3,) or (3, N) in
            Earth-fixed coordinates.
    """
    position, velocity = orbit_track.frame_xyz_and_velocity(itrs)
    p_m, v_m_per_s = np.array(position.m), np.array(velocity.m_per_s)
    if nadir_reference == NadirReference.GEOCENTRIC:
        # toward the Earth's center
        n = -p_m / np.linalg.norm(p_m, axis=0)
    else:
        # the WGS 84 ellipsoid surface normal at the sub-satellite point,
        # pointed inward (toward the Earth). This is NOT simply the geocentric
        # direction (toward the Earth's center): the two coincide only at the
        # equator and poles, and otherwise differ by up to the WGS 84
        # geodetic/geocentric latitude discrepancy (~0.19 degrees), which can
        # shift a projected nadir point by kilometers at typical LEO altitudes.
        longitude, latitude, _ = rectangular_to_geodetic(p_m)
        n = -get_surface_normal(longitude, latitude)
    if attitude is None:
        return (p_m, n, *_compute_track_axes(p_m, v_m_per_s, n, velocity_frame))
    yaw, roll, pitch, inertial = attitude.get_body_angles(orbit_track)
    a, c = _compute_track_axes(p_m, v_m_per_s, n, VelocityFrame.EARTH_FIXED)
    if np.any(inertial):
        a_inertial, c_inertial = _compute_track_axes(
            p_m, v_m_per_s, n, VelocityFrame.INERTIAL
        )
        a = np.where(inertial, a_inertial, a)
        c = np.where(inertial, c_inertial, c)
    return (p_m, *rotate_view_axes(n, a, c, roll, pitch, yaw_angle=yaw))


def _compute_track_axes(
    p_m: npt.NDArray,
    v_m_per_s: npt.NDArray,
    n: npt.NDArray,
    velocity_frame: VelocityFrame,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Compute the unit vectors orthogonal to nadir along and across the track.

    Args:
        p_m (numpy.typing.NDArray): the position(s) (meters, Earth-fixed).
        v_m_per_s (numpy.typing.NDArray): the velocity(ies) (meters per
            second) relative to the rotating Earth, in Earth-fixed coordinates.
        n (numpy.typing.NDArray): the nadir unit vector(s).
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the along-track
            (forward) and cross-track (left) unit vectors
    """
    if velocity_frame == VelocityFrame.INERTIAL:
        # add the velocity of the rotating frame (omega x r, with omega along
        # the Earth-fixed z-axis) to express the inertial velocity in
        # Earth-fixed coordinates
        v_m_per_s = v_m_per_s + constants.EARTH_ROTATION_RATE * np.array(
            [-p_m[1], p_m[0], np.zeros_like(p_m[2])]
        )
    c = np.cross(v_m_per_s, n, axis=0)
    c = c / np.linalg.norm(c, axis=0)
    return np.cross(n, c, axis=0), c


def rotate_view_axes(
    n: npt.NDArray,
    a: npt.NDArray,
    c: npt.NDArray,
    roll_angle: npt.ArrayLike = 0,
    pitch_angle: npt.ArrayLike = 0,
    tilt_angle: npt.ArrayLike = 0,
    yaw_angle: npt.ArrayLike = 0,
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Rotate the axes of an unrotated view (see `compute_nadir_axes`) by the
    yaw, tilt, roll, and pitch angles (see `ViewFrame.compute_axes`). The angles
    broadcast against the axes without their first (vector) dimension.

    Args:
        n (numpy.typing.NDArray): The nadir unit vectors.
        a (numpy.typing.NDArray): The along-track unit vectors.
        c (numpy.typing.NDArray): The cross-track unit vectors.
        roll_angle (numpy.typing.ArrayLike): the roll angle(s) (degrees).
        pitch_angle (numpy.typing.ArrayLike): the pitch angle(s) (degrees).
        tilt_angle (numpy.typing.ArrayLike): the tilt angle(s) (degrees).
        yaw_angle (numpy.typing.ArrayLike): the yaw angle(s) (degrees).

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
            the boresight, along-track, and cross-track unit vectors.
    """
    # yaw about the nadir axis, turning the along-track axis to the left
    if np.any(np.asarray(yaw_angle) != 0):
        yaw = np.radians(yaw_angle)
        a, c = np.cos(yaw) * a + np.sin(yaw) * c, np.cos(yaw) * c - np.sin(yaw) * a
    # tilt about the cross-track axis
    tilt = np.radians(tilt_angle)
    n, a = np.cos(tilt) * n + np.sin(tilt) * a, np.cos(tilt) * a - np.sin(tilt) * n
    # roll about the along-track axis
    roll, pitch = np.radians(roll_angle), np.radians(pitch_angle)
    boresight = np.cos(roll) * n + np.sin(roll) * c
    cross = np.cos(roll) * c - np.sin(roll) * n
    # pitch about the rolled cross-track axis
    boresight, along = (
        np.cos(pitch) * boresight + np.sin(pitch) * a,
        np.cos(pitch) * a - np.sin(pitch) * boresight,
    )
    return boresight, along, cross
