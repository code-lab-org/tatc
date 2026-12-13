"""
Footprints of instruments on the Earth's surface: the positions of projected
rays, the footprints of views (at an instant, or swept over time), the limb,
static tracks, and the buffers of footprints and targets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any

import numpy as np
import numpy.typing as npt
import shapely
from pyproj import Transformer
from shapely import Geometry
from shapely.geometry import MultiPolygon, Point, Polygon
from skyfield.api import wgs84
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric
from skyfield.timelib import Time
from skyfield.toposlib import GeographicPosition
from spiceypy.spiceypy import edlimb, recgeo

from .. import config, constants
from .._core.ellipsoid import intersect_limb
from .._core.frames import NadirReference, VelocityFrame, ViewGeometry
from .._core.warnings import warn
from ._polygons import build_split_polygons
from ._rays import (
    compute_projected_rays,
    compute_rays,
    earth_fixed_to_geocentric,
    is_looking_up,
    project_rays,
)
from .geometry import project_polygon_to_elevation, split_polygon
from .observation import field_of_regard_to_swath_width
from .orbital import compute_ground_surface_velocity


def compute_projected_ray_position(  # pylint: disable=too-many-branches,too-many-statements
    orbit_track: Geocentric,
    cross_track_field_of_view: float,
    along_track_field_of_view: float,
    roll_angle: float = 0,
    pitch_angle: float = 0,
    is_rectangular: bool = False,
    angle: float = 0,
    elevation: float = 0,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    tilt_angle: float = 0,
    ground_elevation: float = 0,
    attitude: Any = None,
    yaw_angle: float = 0,
) -> GeographicPosition:
    """
    Get the location of a projected ray from an instrument. The ray is cast
    from the satellite position toward the WGS 84 ellipsoid raised to the
    specified elevation; if it misses it entirely (e.g. an off-nadir angle
    pointing past the horizon), the projected position instead falls back
    to the nearest point on the visible Earth limb. Toward an elevation
    above the instrument (for example, from a surface platform), a ray
    blocked by the ground below the horizon instead falls back to the line
    of sight tangent to the ground in the same azimuth. Zero roll, pitch, and
    field of view center on nadir: by default, the geodetic nadir (the WGS 84
    ellipsoid surface normal through the satellite), matching Skyfield's
    `wgs84.subpoint_of`/`wgs84.geographic_position_of`.

    The view is rotated rigidly from nadir (the body's axes, with an
    attitude), first by the yaw angle about the nadir axis (and the tilt
    angle about the cross-track axis), then by the roll angle about the
    along-track axis, then by the pitch angle about the rolled cross-track
    axis. Its shape is defined in the plane perpendicular to the
    boresight at unit distance (as for the focal plane of a camera): a
    rectangle with half widths `tan(field_of_view / 2)`, or an ellipse
    inscribed in it.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
        cross_track_field_of_view (float): the instrument cross-track
            (orthogonal to velocity vector) field of view (degrees).
        along_track_field_of_view (float): the instrument along-track
            (parallel to velocity vector) field of view (degrees).
        roll_angle (float): the instrument roll angle (degrees), a rotation
            about the along-track axis, positive to the left of the
            direction of motion (right-hand about the velocity vector).
        pitch_angle (float): the instrument pitch angle (degrees), a rotation
            about the rolled cross-track axis, positive forward (in the
            direction of motion).
        is_rectangular (bool): `True` if the instrument view has a rectangular
            shape (otherwise elliptical).
        angle (float): ray angle (degrees) about the view center, measured
            from the cross-track axis on the left of the direction of motion
            (0 degrees) toward the along-track axis forward (90 degrees).
        elevation (float): The elevation (meters) at which project the footprint.
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.
        tilt_angle (float): a rotation (degrees) about the cross-track axis,
            positive forward, applied before the roll angle (tilting the
            plane in which the roll angle is measured, as for the scan plane
            of a `ViewGeometry.SCAN` view).
        ground_elevation (float): The elevation (meters) of the ground, which
            blocks rays toward an elevation above the instrument.

        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (float): the instrument yaw angle (degrees), a rotation
            about the nadir axis applied first, positive turning the
            along-track axis to the left (as an attitude's yaw angle).
    Returns:
        (skyfield.toposlib.GeographicPosition): the geographic position of the projected ray
    """
    geos = compute_projected_rays(
        orbit_track,
        cross_track_field_of_view,
        along_track_field_of_view,
        roll_angle,
        pitch_angle,
        is_rectangular,
        [angle],
        elevation,
        velocity_frame,
        nadir_reference,
        tilt_angle,
        ground_elevation,
        attitude,
        yaw_angle,
    )[:, 0]
    # return resulting geographic position
    return wgs84.latlon(geos[1], geos[0], geos[2])


def _clip_to_horizon(
    position: npt.NDArray,
    direction: npt.NDArray,
    center: npt.NDArray,
    nadir: npt.NDArray,
    along: npt.NDArray,
    elevation: float,
    ground_elevation: float,
) -> Polygon | MultiPolygon | None:
    """
    Compute the footprint of a view toward an elevation above the instrument
    that is partly blocked by the ground: the part of the view above the
    horizon. The view is clipped to the horizon (the lines of sight tangent
    to the ground) in an azimuthal equidistant projection of directions about
    zenith, which preserves the azimuth of each direction.

    Args:
        position (numpy.typing.NDArray): The instrument position (meters, Earth-fixed, shape (3,)).
        direction (numpy.typing.NDArray): The directions of the rays on the
            boundary of the view (Earth-fixed, shape (3, K)).
        center (numpy.typing.NDArray): The direction of the center of the
            view, inside its boundary (Earth-fixed, shape (3,)).
        nadir (numpy.typing.NDArray): The nadir unit vector (Earth-fixed, shape (3,)).
        along (numpy.typing.NDArray): The along-track unit vector (Earth-fixed, shape (3,)).
        elevation (float): The elevation (meters) at which project the footprint.
        ground_elevation (float): The elevation (meters) of the ground.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon | None: The
            footprint (empty if the view is entirely below the horizon), or
            None if the view cannot be projected about zenith (if it contains
            nadir).
    """
    cross = np.cross(nadir, along)

    def to_plane(rays: npt.NDArray) -> npt.NDArray:
        # zenith angles (degrees) and azimuths of the directions
        rays = rays / np.linalg.norm(rays, axis=0)
        zenith = np.degrees(np.arccos(np.clip(-nadir @ rays, -1, 1)))
        azimuth = np.arctan2(cross @ rays, along @ rays)
        return np.stack([zenith * np.cos(azimuth), zenith * np.sin(azimuth)], axis=1)

    def from_plane(xy: npt.NDArray) -> npt.NDArray:
        zenith = np.radians(np.hypot(xy[:, 0], xy[:, 1]))
        azimuth = np.arctan2(xy[:, 1], xy[:, 0])
        level = np.outer(along, np.cos(azimuth)) + np.outer(cross, np.sin(azimuth))
        return np.sin(zenith) * level - np.cos(zenith) * nadir[:, np.newaxis]

    def project(xy: npt.NDArray) -> npt.NDArray:
        # longitudes and latitudes (degrees) of directions projected to the elevation
        rays = from_plane(xy)
        geos, _ = project_rays(
            np.repeat(position[:, np.newaxis], rays.shape[1], axis=1),
            rays,
            np.cross(nadir[:, np.newaxis], rays, axis=0),
            np.repeat(nadir[:, np.newaxis], rays.shape[1], axis=1),
            elevation,
            ground_elevation,
        )
        return geos[:2]

    # interpolate the boundary of the view along great circles at most one
    # degree apart, whose straight segments in the projection would
    # otherwise cut across wide views
    unit = direction / np.linalg.norm(direction, axis=0)
    following = np.roll(unit, -1, axis=1)
    count = np.maximum(
        1,
        np.ceil(
            np.degrees(np.arccos(np.clip(np.sum(unit * following, axis=0), -1, 1)))
        ).astype(int),
    )
    index = np.repeat(np.arange(unit.shape[1]), count)
    fraction = (np.arange(len(index)) - np.repeat(np.cumsum(count) - count, count)) / (
        count[index]
    )
    direction = unit[:, index] * (1 - fraction) + following[:, index] * fraction
    view = Polygon(to_plane(direction))
    if not view.is_valid:
        return None
    # the horizon: lines of sight tangent to the ground, sampled in azimuth
    azimuth = np.linspace(0, 2 * np.pi, 360, endpoint=False)
    level = np.outer(along, np.cos(azimuth)) + np.outer(cross, np.sin(azimuth))
    origin = np.repeat(position[:, np.newaxis], len(azimuth), axis=1)
    limb = intersect_limb(
        origin, level, np.cross(nadir[:, np.newaxis], level, axis=0), ground_elevation
    )
    horizon = Polygon(to_plane(limb - origin))
    # a view whose center projects outside its boundary contains nadir, and
    # lies outside its boundary; the mean direction of the boundary would not
    # do, as it lies on the boundary of a view of 180 degrees about nadir
    if view.contains(Point(to_plane(center[:, np.newaxis])[0])):
        visible = shapely.intersection(view, horizon)
    else:
        visible = shapely.difference(horizon, view)
    parts = []
    for part in shapely.get_parts(visible):
        if not isinstance(part, Polygon) or part.is_empty:
            continue
        shell = project(np.array(part.exterior.coords)[:-1])
        if len(part.interiors) > 0:
            # a view about nadir that reaches above the horizon: an annulus
            holes = [project(np.array(ring.coords)[:-1]).T for ring in part.interiors]
            parts.append(Polygon(shell.T, holes))
        else:
            footprint = build_split_polygons(shell[:1], shell[1:])[0]
            parts.extend(shapely.get_parts(footprint))
    if len(parts) == 0:
        return Polygon()
    return parts[0] if len(parts) == 1 else MultiPolygon(parts)


def compute_footprint(
    orbit_track: Geocentric,
    cross_track_field_of_view: float,
    along_track_field_of_view: float,
    roll_angle: float = 0,
    pitch_angle: float = 0,
    is_rectangular: bool = False,
    number_points: int | None = None,
    elevation: float = 0,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    view_geometry: ViewGeometry = ViewGeometry.FRAME,
    ground_elevation: float = 0,
    attitude: Any = None,
    yaw_angle: float = 0,
    pixel_offset: tuple[float, float] | None = None,
) -> list[Polygon | MultiPolygon]:
    """
    Compute the instantaneous instrument footprint. Supports both a scalar
    (single-time) and vectorized (multi-time) `orbit_track`; the result is
    always a list, with one footprint per time (length 1 for a scalar
    `orbit_track`). Toward an elevation above the instrument (for example,
    from a surface platform), the footprint is the part of the view above
    the horizon, clipped to the lines of sight tangent to the ground: empty
    for a view entirely below the horizon, or an annulus for a view about
    nadir that reaches above it.

    With a `pixel_offset`, the footprint is that of a pixel's view (whose
    fields of view are those of the pixel): about the pixel's line of
    sight, at its angular offsets from the view center, placed as
    `PointedInstrument.compute_projected_pixel_position` places a pixel's
    center. In frame geometry, the pixel's view is rotated rigidly from the
    view center to its line of sight; in scan geometry, its fields of view
    extend about its angles across and along track.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
        cross_track_field_of_view (float): The angular (degrees) view orthogonal to velocity.
        along_track_field_of_view (float): The angular (degrees) view in direction of velocity.
        roll_angle (float): The left/right look angle (degrees), a rotation
            about the along-track axis, positive to the left of the direction
            of motion.
        pitch_angle (float): The fore/aft look angle (degrees), a rotation
            about the rolled cross-track axis, positive forward (in
            `ViewGeometry.SCAN`, the tilt of the scan plane: a rotation about
            the cross-track axis applied before the roll angle).
        is_rectangular (bool): True, if this is a rectangular sensor.
        number_points (int | None): The required number of polygon points to
            generate: per side for a rectangular sensor, or total for an
            elliptical sensor. Defaults to the runtime configuration.
        elevation (float): The elevation (meters) at which project the footprint.
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.
        view_geometry (ViewGeometry): The geometry in which the fields of view
            are defined.
        ground_elevation (float): The elevation (meters) of the ground, which
            blocks rays toward an elevation above the instrument.

        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (float): The instrument yaw angle (degrees), a rotation
            about the nadir axis applied before the roll and pitch angles,
            positive turning the along-track axis to the left.
        pixel_offset (tuple[float, float] | None): The angular offsets
            (degrees) of a pixel's line of sight from the view center,
            across track (positive left) and along track (positive forward),
            as of a `PointedInstrument`'s pixels, or `None` for the view
            itself.
    Returns:
        list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The instrument footprint(s).
    """
    if number_points is None:
        # default number of points
        if is_rectangular:
            number_points = config.get_rc().footprint_points_rectangular_side
        else:
            number_points = config.get_rc().footprint_points_elliptical
    if is_rectangular:
        # space points evenly along each side of the rectangle (in the plane
        # one unit from the instrument), starting from the lower right corner;
        # evenly spaced clock angles would instead cluster points near the
        # middle of the long sides of an elongated view
        tan_a_2 = np.tan(np.radians(along_track_field_of_view / 2))
        tan_c_2 = np.tan(np.radians(cross_track_field_of_view / 2))
        s = np.linspace(-1, 1, number_points, endpoint=False)
        theta = np.degrees(np.arctan2(tan_a_2, tan_c_2))
        angles = np.degrees(
            np.concatenate(
                (
                    np.arctan2(s * tan_a_2, tan_c_2),  # right side
                    np.arctan2(tan_a_2, -s * tan_c_2),  # top side
                    np.arctan2(-s * tan_a_2, -tan_c_2),  # left side
                    np.arctan2(-tan_a_2, s * tan_c_2),  # bottom side
                )
            )
        )
        # wrap to the range [-theta, 360 - theta) expected for clock angles
        angles = np.where(angles < -theta, angles + 360, angles)
    else:
        angles = np.linspace(0, 360, number_points)
    view_geometry = ViewGeometry(view_geometry)
    cross_offset, along_offset = (0, 0) if pixel_offset is None else pixel_offset
    # along track first, the along-track angles tilt with the pitch angle
    along_first = view_geometry == ViewGeometry.SCAN_ALONG_FIRST
    if view_geometry.is_scan:
        # perimeter in (cross-track, along-track) angles, counterclockwise from
        # the left side as for the clock angles above, with points evenly
        # spaced in angle along each side
        half_c, half_a = cross_track_field_of_view / 2, along_track_field_of_view / 2
        if is_rectangular:
            s = np.linspace(-1, 1, number_points, endpoint=False)
            offsets = np.concatenate(
                (
                    np.stack([np.full_like(s, half_c), s * half_a], axis=1),
                    np.stack([-s * half_c, np.full_like(s, half_a)], axis=1),
                    np.stack([np.full_like(s, -half_c), -s * half_a], axis=1),
                    np.stack([s * half_c, np.full_like(s, -half_a)], axis=1),
                )
            )
        else:
            theta = np.radians(np.linspace(0, 360, number_points))
            offsets = np.stack([half_c * np.cos(theta), half_a * np.sin(theta)], axis=1)
        # rays at the angular offsets from the roll angle and the scan plane,
        # which the pitch angle tilts about the cross-track axis (or, along
        # track first, tilted by the pitch angle and the along-track offset)
        along = along_offset + offsets[:, 1:]
        *rays, _ = compute_rays(
            orbit_track,
            0,
            0,
            roll_angle + cross_offset + offsets[:, :1],
            0 if along_first else along,
            False,
            np.zeros(len(offsets)),
            velocity_frame,
            nadir_reference,
            pitch_angle + along if along_first else pitch_angle,
            attitude,
            yaw_angle,
        )
    else:
        *rays, _ = compute_rays(
            orbit_track,
            cross_track_field_of_view,
            along_track_field_of_view,
            roll_angle,
            pitch_angle,
            is_rectangular,
            angles,
            velocity_frame,
            nadir_reference,
            attitude=attitude,
            yaw_angle=yaw_angle,
            frame_offset=pixel_offset,
        )
    position, direction, _, nadir, along = rays
    geos, _ = project_rays(
        *(np.reshape(x, (3, -1)) for x in rays[:4]), elevation, ground_elevation
    )
    geos = np.reshape(geos, position.shape)
    # footprint polygons (one per time), built at once from their points
    # (split along the anti-meridian and poles, and repaired if invalid)
    footprints = build_split_polygons(geos[0].T, geos[1].T)
    looking_up = np.flatnonzero(
        is_looking_up(position[:, 0], elevation, ground_elevation)
    )
    if len(looking_up) > 0:
        # clip views toward a target above the instrument to the horizon
        # (including views about nadir, whose boundaries may be visible),
        # given the center of each view (its ray before adding its extent)
        is_scan = view_geometry.is_scan
        _, center, *_ = compute_rays(
            orbit_track,
            0,
            0,
            roll_angle + cross_offset if is_scan else roll_angle,
            pitch_angle if not is_scan else 0 if along_first else along_offset,
            False,
            (0,),
            velocity_frame,
            nadir_reference,
            pitch_angle + (along_offset if along_first else 0) if is_scan else 0,
            attitude,
            yaw_angle,
            frame_offset=None if is_scan else pixel_offset,
        )
        for i in looking_up:
            clipped = _clip_to_horizon(
                position[:, 0, i],
                direction[:, :, i],
                center[:, 0, i],
                nadir[:, 0, i],
                along[:, 0, i],
                elevation,
                ground_elevation,
            )
            if clipped is not None:
                footprints[i] = clipped
    # project the footprints to the elevation
    return list(shapely.force_3d(footprints, elevation))


def compute_swept_footprints(
    orbit_track: Geocentric,
    counts: npt.ArrayLike,
    cross_track_field_of_view: float,
    roll_angle: npt.ArrayLike = 0,
    pitch_angle: npt.ArrayLike = 0,
    number_points: int | None = None,
    elevation: float = 0,
    velocity_frame: VelocityFrame = VelocityFrame.EARTH_FIXED,
    nadir_reference: NadirReference = NadirReference.GEODETIC,
    view_geometry: ViewGeometry = ViewGeometry.FRAME,
    attitude: Any = None,
    yaw_angle: npt.ArrayLike = 0,
) -> list[Polygon | MultiPolygon]:
    """
    Compute the footprints swept by an instrument's cross-track line over
    spans of time: the strip between the points the line's ends trace on the
    ground, closed by the line at the start and end of each span. The line is
    the set of directions in the view whose along-track angle relative to the
    view center is zero (in `ViewGeometry.SCAN`, the scan plane), spanning the
    cross-track field of view, as observed by
    `tatc.analysis.collect_observations` when the view sweeps over a point.
    Unlike the footprint of a view at an instant (see `compute_footprint`),
    the strip does not depend on the along-track field of view, so a swath of
    consecutive spans does not depend on their length. Toward an elevation
    above the instrument (as from an aircraft below a cloud layer), a span
    whose line is entirely below the horizon has an empty footprint.

    Args:
        orbit_track (skyfield.positionlib.Geocentric): The satellite
            position/velocity at the times of all spans, in order: those of
            each span (at least two, from its start to its end), followed by
            those of the next.
        counts (numpy.typing.ArrayLike): The number of times of each span.
        cross_track_field_of_view (float): The angular (degrees) view
            orthogonal to velocity.
        roll_angle (numpy.typing.ArrayLike): The roll angle (degrees), a
            scalar or one per time (see `compute_footprint`).
        pitch_angle (numpy.typing.ArrayLike): The pitch angle (degrees), a
            scalar or one per time (see `compute_footprint`).
        number_points (int | None): The number of points across the line.
            Defaults to one more than the runtime configuration's number of
            points per side of a rectangular footprint.
        elevation (float): The elevation (meters) at which project the footprints.
        velocity_frame (VelocityFrame): The reference frame of the velocity
            vector that defines the along-track direction.
        nadir_reference (NadirReference): The definition of the nadir
            direction from which the view is rotated.
        view_geometry (ViewGeometry): The geometry in which the fields of view
            are defined.
        attitude (Any): The attitude of the spacecraft's body (see
            `tatc.schemas.Attitude` and `tatc.schemas.AttitudeSchedule`), from
            which the view is rotated, or `None` for a body aligned with the
            nadir frame (in `velocity_frame`).
        yaw_angle (numpy.typing.ArrayLike): The yaw angle (degrees) about the
            nadir axis, applied before the roll and pitch angles, a scalar or
            one per time (see `compute_footprint`).

    Returns:
        list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The
            footprint of each span.
    """
    counts = np.atleast_1d(np.asarray(counts, dtype=int))
    if len(counts) == 0:
        return []
    if np.any(counts < 2):
        raise ValueError("each span needs at least two times")
    if number_points is None:
        number_points = config.get_rc().footprint_points_rectangular_side + 1
    number_points = max(2, number_points)
    # positions across the line, from its left end (1) to its right end (-1)
    s = np.linspace(1, -1, number_points)
    if ViewGeometry(view_geometry).is_scan:
        # rays at cross-track angles from the roll angle, in the scan plane
        # that the pitch angle tilts about the cross-track axis
        *rays, _ = compute_rays(
            orbit_track,
            0,
            0,
            np.asarray(roll_angle) + s[:, None] * cross_track_field_of_view / 2,
            0,
            False,
            np.zeros(number_points),
            velocity_frame,
            nadir_reference,
            pitch_angle,
            attitude,
            yaw_angle,
        )
    else:
        # rays of an elliptical view without along-track extent, at the
        # angles whose cross-track tangents are s * tan(field of view / 2)
        *rays, _ = compute_rays(
            orbit_track,
            cross_track_field_of_view,
            0,
            roll_angle,
            pitch_angle,
            False,
            np.degrees(np.arccos(s)),
            velocity_frame,
            nadir_reference,
            attitude=attitude,
            yaw_angle=yaw_angle,
        )
    geos, blocked = project_rays(*(np.reshape(x, (3, -1)) for x in rays[:4]), elevation)
    # longitudes and latitudes with shape (points across the line, times)
    lon, lat = np.reshape(geos[:2], (2, number_points, -1))
    if lon.shape[1] != np.sum(counts):
        raise ValueError("the counts must sum to the number of times")
    footprints = np.empty(len(counts), dtype=object)
    starts = np.concatenate([[0], np.cumsum(counts)[:-1]])
    # spans whose line is entirely blocked by the ground, toward an elevation
    # above the instrument (as for a downward view from an aircraft below it),
    # observe nothing
    hidden = np.logical_and.reduceat(
        np.reshape(blocked, (number_points, -1)).all(axis=0), starts
    )
    # build the rings of spans with the same number of times together
    for count in np.unique(counts):
        index = np.flatnonzero(counts == count)
        columns = starts[index, None] + np.arange(count)
        rings = []
        for values in (lon, lat):
            # the left end forward in time, the line at the end from left to
            # right, the right end backward in time, and the line at the start
            # from right to left (without repeating the corners)
            rings.append(
                np.concatenate(
                    [
                        values[0][columns],
                        values[1:, columns[:, -1]].T,
                        values[-1][columns[:, -2::-1]],
                        values[-2:0:-1, columns[:, 0]].T,
                    ],
                    axis=1,
                )
            )
        footprints[index] = build_split_polygons(*rings)
    footprints[hidden] = Polygon()
    # project the footprints to the elevation
    return list(shapely.force_3d(footprints, elevation))


def _compute_limb_for_position(
    position: Iterable[float],
    number_points: int = 16,
    elevation: float = 0,
) -> Polygon | MultiPolygon:
    """
    Compute the visible Earth limb (the outline of the Earth's disk, at the
    specified elevation, as seen from a single observer position) as a
    polygon sampled at evenly spaced angles around the limb ellipse
    returned by SPICE's `edlimb`.

    Args:
        position (Iterable[float]): The observer position (meters), in an
            Earth-fixed frame, from which the limb is visible.
        number_points (int): The required number of polygon points to generate.
        elevation (float): The elevation (meters) at which to project the limb.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The limb.
    """
    limb = edlimb(
        constants.EARTH_EQUATORIAL_RADIUS + elevation,
        constants.EARTH_EQUATORIAL_RADIUS + elevation,
        constants.EARTH_POLAR_RADIUS + elevation,
        position,
    )
    return project_polygon_to_elevation(
        split_polygon(
            Polygon(
                [
                    Point(np.degrees(g[0]), np.degrees(g[1]))
                    for p in [
                        limb.center
                        + np.cos(i) * limb.semi_major
                        + np.sin(i) * limb.semi_minor
                        for i in np.linspace(0, np.pi * 2, number_points)
                    ]
                    for g in [
                        recgeo(
                            p,
                            constants.EARTH_EQUATORIAL_RADIUS,
                            constants.EARTH_FLATTENING,
                        )
                    ]
                ]
            )
        ),
        elevation,
    )


def compute_limb(
    orbit_track: Geocentric,
    number_points: int = 16,
    elevation: float = 0,
) -> list[Polygon | MultiPolygon]:
    """
    Compute the instantaneous limb (the outline of the visible Earth disk).
    Supports both a scalar (single-time) and vectorized (multi-time)
    `orbit_track`; the result is always a list, with one limb per time
    (length 1 for a scalar `orbit_track`).

    Args:
        orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
        number_points (int): The required number of polygon points to generate.
        elevation (float): The elevation (meters) at which project the limb.

    Returns:
        list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The limb(s).
    """
    position, _ = orbit_track.frame_xyz_and_velocity(itrs)
    p_m = np.array(position.m)
    if len(np.shape(p_m)) > 1:
        return [
            _compute_limb_for_position(p_m[:, i].copy(), number_points, elevation)
            for i in range(np.size(p_m, axis=1))
        ]
    return [_compute_limb_for_position(p_m, number_points, elevation)]


def compute_static_track(
    longitude: float,
    latitude: float,
    elevation: float = 0,
    heading: float = 0,
    t: Time | None = None,
) -> Geocentric:
    """
    Compute the track of an instrument fixed in the Earth-fixed (ITRS) frame,
    as for a tower or a tethered balloon: a position and velocity, in the
    form of a satellite's orbit track, from which instruments project their
    views (see `compute_footprint`). Its Earth-fixed velocity is a unit
    vector (1 m/s) in the local horizontal plane toward the heading, which
    only orients the view: the along-track axis points toward the heading,
    so that a positive roll angle looks to its left and a positive pitch
    angle looks toward it. The track is static: its Earth-fixed position and
    view do not change with time, while its inertial (GCRS) position and
    velocity rotate with the Earth (for example, to evaluate sunlit
    conditions).

    Args:
        longitude (float): The geodetic longitude (degrees).
        latitude (float): The geodetic latitude (degrees).
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        heading (float): The azimuth (degrees, clockwise from north) of the
            along-track (forward) direction.
        t (skyfield.timelib.Time | None): The time(s), a scalar or a vector.
            Defaults to 2020-01-01 00:00:00 UTC.

    Returns:
        skyfield.positionlib.Geocentric: The position/velocity (with shape
            (3,) for a scalar time or (3, N) for N times).
    """
    if t is None:
        t = constants.timescale.utc(2020, 1, 1)
    lat, lon, azimuth = np.radians([latitude, longitude, heading])
    position = np.array(wgs84.latlon(latitude, longitude, elevation).itrs_xyz.m)
    # unit vector toward the heading in the local (geodetic) horizontal plane
    east = np.array([-np.sin(lon), np.cos(lon), 0])
    north = np.array(
        [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)]
    )
    velocity = np.sin(azimuth) * east + np.cos(azimuth) * north
    if np.ndim(t.tt) > 0:
        position = np.repeat(position[:, np.newaxis], np.size(t.tt), axis=1)
        velocity = np.repeat(velocity[:, np.newaxis], np.size(t.tt), axis=1)
    return earth_fixed_to_geocentric(position, velocity, t)


def _transform(geometry: Geometry, transformer: Transformer) -> Geometry:
    """
    Transforms the (x, y) coordinates of a geometry with a pyproj
    transformer, dropping any z coordinates.

    Args:
        geometry (shapely.Geometry): The geometry to transform.
        transformer (pyproj.Transformer): The transformer.

    Returns:
        shapely.Geometry: The transformed geometry.
    """
    return shapely.transform(
        geometry,
        lambda coords: np.column_stack(
            transformer.transform(coords[:, 0], coords[:, 1])
        ),
    )


def buffer_footprint(
    geometry: Geometry,
    to_crs: Transformer,
    from_crs: Transformer,
    swath_width: float,
    elevation: float,
) -> Polygon | MultiPolygon:
    """
    Buffers a ground track point (in EPSG:4326 coordinates) to create a
    footprint, by reprojecting to a distance-preserving CRS, buffering by
    half the swath width, and reprojecting back.

    Args:
        geometry (shapely.Geometry): The geometry (with EPSG:4326 coordinates) to buffer.
        to_crs (pyproj.Transformer): Transformer from EPSG:4326 to the CRS
            in which to perform the buffer (must use meters).
        from_crs (pyproj.Transformer): Transformer back from the buffering
            CRS to EPSG:4326.
        swath_width (float): The swath width (meters) to buffer.
        elevation (float): The elevation (meters) at which project the buffered polygon.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The buffered footprint.
    """
    # do the swath projection in the specified coordinate reference system
    # split polygons to wrap over the anti-meridian and poles
    # reproject to specified elevation (lost during buffer)
    return project_polygon_to_elevation(
        split_polygon(
            _transform(_transform(geometry, to_crs).buffer(swath_width / 2), from_crs)
        ),
        elevation,
    )


def buffer_target(
    geometry: Geometry,
    altitude: float,
    inclination: float,
    field_of_regard: float,
    time_step: float,
    distance_crs: str | None = None,
    distance_scaling: float = 1.0,
) -> Polygon | MultiPolygon:
    """
    Buffers a target geometry to support culling operations. Selects a
    buffer distance equal to the distance traveled in one time step plus
    half of the field of regard swath width, so that no point still
    reachable within the time step is incorrectly excluded. The ground
    distance traveled uses the ground velocity at the equator, which is
    the fastest (most conservative, largest-distance) point for any given
    inclination.

    Deprecated: buffering in a planar (equidistant cylindrical) projection
    does not conservatively bound observations near the poles or across the
    anti-meridian. The analysis functions instead cull to the periods when
    an instrument's field of regard may observe a region (see
    `tatc.analysis.region_sampling.compute_region_access_periods`). This
    function will be removed in a future release.

    Args:
        geometry (shapely.Geometry): The target geometry (with EPSG:4326 coordinates) to buffer.
        altitude (float): The spacecraft orbit altitude (meters).
        inclination (float): The spacecraft orbit inclination (degrees).
        field_of_regard (float): The spacecraft instrument field of regard (degrees).
        time_step (float): The simulation time step (seconds).
        distance_crs (str | None): The coordinate reference system in which to
            perform distance calculations. Defaults to `None`, which builds an
            equidistant cylindrical projection whose true-scale parallel
            (`lat_ts`) is set to `geometry`'s own most poleward latitude. This
            keeps the buffer conservative (true ground distance >= the
            requested distance) at every latitude within `geometry`.
        distance_scaling (float): A multiplicative scaling factor to adjust the buffer
            distance (default: 1.0).

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The buffered geometry.
    """
    warn(
        "buffer_target is deprecated and will be removed in a future release",
        DeprecationWarning,
    )
    if distance_crs is None:
        _, min_lat, _, max_lat = geometry.bounds
        lat_ts = min(max(abs(min_lat), abs(max_lat)), 89.9)
        distance_crs = f"+proj=eqc +lat_ts={lat_ts} +datum=WGS84 +units=m"
    to_crs = Transformer.from_crs("EPSG:4326", distance_crs, always_xy=True)
    from_crs = Transformer.from_crs(distance_crs, "EPSG:4326", always_xy=True)
    swath_width = field_of_regard_to_swath_width(altitude, field_of_regard)
    ground_distance = (
        compute_ground_surface_velocity(altitude, 0, inclination) * time_step
    )
    distance = (ground_distance + swath_width / 2) * distance_scaling
    return split_polygon(
        _transform(_transform(geometry, to_crs).buffer(distance), from_crs)
    )
