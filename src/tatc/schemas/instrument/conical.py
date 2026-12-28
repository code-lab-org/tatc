"""
Object schemas for conically scanning instruments.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any, Literal

import numpy as np
import numpy.typing as npt
from pydantic import Field, model_validator
from shapely import MultiPolygon, Polygon, unary_union
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric
from skyfield.toposlib import GeographicPosition
from typing_extensions import Self

from ... import config, constants
from ..._core.frames import ViewFrame
from ..._core.time import index_orbit_track
from ...utils.geometry import project_polygon_to_elevation
from ...utils._polygons import build_split_polygons
from ...utils.projection import (
    VelocityFrame,
    compute_cone_and_azimuth,
    compute_ground_sample_azimuth,
    compute_ground_sample_size,
)
from ...utils.footprints import compute_projected_ray_position
from ...utils._rays import (
    compute_projected_rays,
    compute_rays,
    project_rays,
    shift_along_track,
)
from .simple import Instrument

# the longest part (seconds) of a span over which the area swept by the arc is
# traced as one polygon by its ends (see `compute_swept_footprints`)
_MAX_SWEEP_PART = 30


def _cone_ray(cone_angle: float, azimuth: float) -> tuple[float, float]:
    """
    Gets the roll and pitch angles (degrees) of a rigidly rotated view
    centered on a ray at a cone angle and scan azimuth (degrees).

    Args:
        cone_angle (float): The angle (degrees) of the ray from nadir.
        azimuth (float): The scan azimuth (degrees) of the ray, from the
            along-track direction, positive to the left.

    Returns:
        tuple[float, float]: The roll and pitch angles (degrees).
    """
    cone, azimuth = np.radians(cone_angle), np.radians(azimuth)
    return (
        float(np.degrees(np.arctan2(np.sin(cone) * np.sin(azimuth), np.cos(cone)))),
        float(np.degrees(np.arcsin(np.sin(cone) * np.cos(azimuth)))),
    )


class ConicalInstrument(Instrument):
    """
    Remote sensing instrument that scans a cone about the nadir: its view
    sweeps rays at a constant angle from nadir (the cone angle) through a
    sector of scan azimuths, tracing an arc on the ground (for example, ahead
    of the satellite). A point is observed when it crosses the cone within
    the scan sector. The instantaneous footprint is the region the arc sweeps
    as the satellite moves along track by the distance subtended at nadir by
    the along-track field of view, which stands in for the motion of the arc
    over an integration time.

    Unless given, the field of regard is derived from the cone angle and the
    along-track field of view, to contain the footprint. To change them, make
    a new instrument (such as from `model_dump(exclude_unset=True)`, which
    leaves out a derived field of regard): `model_copy` does not validate its
    result, whose field of regard stays that of the original until the copy is
    given to a satellite.

    The footprints of a ground track are by default those at each instant, with
    gaps between times further apart than the along-track field of view spans.
    With `is_swept`, each is the ground that the arc sweeps over its time step
    (see `compute_swept_footprints`), without gaps at any time step.

    Example:
        A radiometer that scans 70 degrees to each side of the direction of
        motion::

            from tatc.schemas import ConicalInstrument

            instrument = ConicalInstrument(
                name="Radiometer",
                cone_angle=48,
                along_track_field_of_view=1,
                scan_half_width=70,
            )
    """

    type: Literal["conical"] = Field(
        default="conical", description="Instrument type discriminator."
    )
    cone_angle: float = Field(
        ...,
        description="Angle (degrees) of the scanned cone from nadir.",
        gt=0,
        lt=90,
    )
    along_track_field_of_view: float = Field(
        ...,
        description="Angle (degrees) subtended at nadir by the along-track distance "
        + "swept by the instantaneous footprint (standing in for the motion of the "
        + "arc over an integration time).",
        gt=0,
        lt=180,
    )
    scan_center_azimuth: float = Field(
        default=0,
        description="Scan azimuth (degrees) at the center of the scan sector, "
        + "from the along-track direction, positive to the left of the direction "
        + "of motion (0: forward; 180: aft).",
        ge=-180,
        le=180,
    )
    scan_half_width: float = Field(
        default=180,
        description="Half width (degrees) of the scan sector on either side of "
        + "its center (180: a full rotation).",
        gt=0,
        le=180,
    )
    beam_width: float | None = Field(
        default=None,
        description="Angular width (degrees) of the beam (for example, its "
        + "half-power width), which sets the size of a sample on the ground "
        + "(see `compute_sample_size`), or `None` if not modeled.",
        gt=0,
        lt=90,
    )
    scan_sample_spacing: float | None = Field(
        default=None,
        description="Scan azimuth (degrees) between the centers of neighboring "
        + "samples along the scanned arc (see `compute_sample_spacing`), or "
        + "`None` if not modeled.",
        gt=0,
        le=180,
    )
    velocity_frame: VelocityFrame = Field(
        default=VelocityFrame.EARTH_FIXED,
        description="Reference frame of the velocity vector that defines the "
        + "along-track direction (`earth_fixed`: aligned with the ground track, "
        + "as for a yaw-steered spacecraft; `inertial`: aligned with the orbit "
        + "plane, as for a spacecraft without yaw steering).",
    )

    is_swept: bool = Field(
        default=False,
        description="True, if the footprints of this instrument over the time "
        + "steps of a ground track are the ground its scanned arc sweeps over each "
        + "step (see `compute_swept_footprints`), as "
        + "`tatc.analysis.collect_observations` observes a point when the arc "
        + "sweeps over it, rather than its footprint at each instant, which "
        + "leaves gaps between times further apart than the along-track field "
        + "of view spans. The along-track field of view still sets the footprint "
        + "at an instant (see `compute_footprint`).",
    )

    @property
    def view_frame(self) -> ViewFrame:
        """
        The frame from which this instrument's views are rotated (see
        `Instrument.view_frame`).
        """
        return ViewFrame(self.velocity_frame, self.nadir_reference, self._attitude)

    @model_validator(mode="before")
    @classmethod
    def _drop_missing_field_of_regard(cls, data: Any) -> Any:
        """
        Leaves out a field of regard of `None`, to be derived.
        """
        if isinstance(data, dict) and data.get("field_of_regard", 0) is None:
            return {k: v for k, v in data.items() if k != "field_of_regard"}
        return data

    @model_validator(mode="after")
    def default_field_of_regard(self) -> Self:
        """
        Defaults the field of regard to contain the instantaneous footprint,
        with a margin of 1 degree. A derived field of regard is not marked as
        set, so that it is derived again for an instrument made from this
        one's set fields (`model_dump(exclude_unset=True)`) with other angles.
        """
        if "field_of_regard" not in self.model_fields_set:
            half_width = self.cone_angle + self.along_track_field_of_view / 2 + 1
            # (not assigned as an attribute, which marks it as set, and which a
            # frozen subclass does not allow)
            self.__dict__["field_of_regard"] = min(180, 2 * half_width)
        return self

    def get_swath_width(self, height: float) -> float:
        """
        Gets the instrument swath width projected to the Earth's surface: the
        cross-track extent of the scanned arc, assuming a spherical Earth.

        Args:
            height (float): Height (meters) above surface of the observation.

        Returns:
            float: The swath width (meters).
        """
        radius = constants.EARTH_MEAN_RADIUS
        cone = np.radians(self.cone_angle)
        # earth central angle from nadir to the cone on the surface (limited
        # to the horizon)
        central = np.arcsin(min(1.0, (radius + height) / radius * np.sin(cone))) - cone
        # scan azimuths at the ends of the sector and, if within it, at the
        # extreme left and right of the cone
        azimuths = [
            self.scan_center_azimuth - self.scan_half_width,
            self.scan_center_azimuth + self.scan_half_width,
        ] + [azimuth for azimuth in (-90, 90) if self._in_sector(azimuth)]
        cross = np.arcsin(np.sin(central) * np.sin(np.radians(azimuths)))
        return float(radius * (np.max(cross) - np.min(cross)))

    def _in_sector(self, azimuth: npt.ArrayLike) -> npt.NDArray[np.bool_]:
        """
        Determines if scan azimuths (degrees) lie within the scan sector.
        """
        offset = (np.asarray(azimuth) - self.scan_center_azimuth + 180) % 360 - 180
        return np.abs(offset) <= self.scan_half_width

    def _sub_sectors(self) -> list[tuple[float, float]]:
        """
        Divides the scan sector at the cross-track directions (scan azimuths
        of -90 and 90 degrees), where moving along track moves the arc along
        itself, so that each part sweeps a simple polygon.
        """
        if self.scan_half_width >= 180:
            # a full rotation, cut only at the cross-track directions
            return [(-90, 90), (90, 270)]
        lower = self.scan_center_azimuth - self.scan_half_width
        upper = self.scan_center_azimuth + self.scan_half_width
        cuts = [
            a
            for a in np.arange(-450, 451, 180)
            if lower < a < upper
            and not np.isclose(a, lower)
            and not np.isclose(a, upper)
        ]
        bounds = [lower, *cuts, upper]
        return list(zip(bounds[:-1], bounds[1:]))

    def _sweep_time(self, orbit_track: Geocentric) -> npt.NDArray:
        """
        Gets the time (seconds) over which the satellite's ground track
        advances by half the along-track distance swept by the footprint.
        """
        position, velocity = orbit_track.frame_xyz_and_velocity(itrs)
        radius = np.linalg.norm(np.array(position.m), axis=0)
        altitude = radius - constants.EARTH_MEAN_RADIUS
        ground_speed = (
            np.linalg.norm(np.array(velocity.m_per_s), axis=0)
            * constants.EARTH_MEAN_RADIUS
            / radius
        )
        return (
            altitude
            * np.tan(np.radians(self.along_track_field_of_view / 2))
            / ground_speed
        )

    def compute_footprint(
        self,
        orbit_track: Geocentric,
        number_points: int | None = None,
        elevation: float = 0,
        ground_elevation: float = 0,
    ) -> list[Polygon | MultiPolygon]:
        """
        Compute the instanteous instrument footprint: the region swept by the
        scanned arc as the satellite moves along track by the distance
        subtended at nadir by the along-track field of view.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            number_points (int | None): The number of points along a full
                rotation of each edge of the arc. Defaults to the runtime
                configuration.
            elevation (float): The elevation (meters) at which project the footprint.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.

        Returns:
            list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The instrument footprint(s).
        """
        if number_points is None:
            number_points = config.get_rc().footprint_points_elliptical
        sweep = self._sweep_time(orbit_track)
        fractions = np.linspace(1, -1, 5)
        tracks = {f: shift_along_track(orbit_track, f * sweep) for f in fractions}

        def project(rays):
            # rays as (shift fraction, cone azimuth) pairs, projected together
            # for each shift fraction
            shifts = np.array([f for f, _ in rays])
            angles = np.array([_cone_ray(self.cone_angle, a) for _, a in rays])
            geos = np.empty((2, len(rays)) + np.shape(orbit_track.t))  # type: ignore
            for f in np.unique(shifts):
                index = np.flatnonzero(shifts == f)
                geos[:, index] = compute_projected_rays(
                    tracks[f],
                    self.view_frame,
                    0,
                    0,
                    angles[index, :1],
                    angles[index, 1:],
                    False,
                    np.zeros(len(index)),
                    elevation,
                    ground_elevation=ground_elevation,
                )[:2]
            return np.stack([geos[0], geos[1]], axis=-1)

        # boundary of each sub-sector: the forward arc, the end of the arc
        # moving aft, the aft arc (reversed), and the start of the arc moving
        # forward
        # (with the rays of all sub-sectors projected together)
        rays = []
        for lower, upper in self._sub_sectors():
            n = max(4, int(np.ceil(number_points * (upper - lower) / 360)) + 1)
            azimuths = np.linspace(lower, upper, n)
            rays.append(
                [(fractions[0], a) for a in azimuths]
                + [(f, upper) for f in fractions[1:-1]]
                + [(fractions[-1], a) for a in azimuths[::-1]]
                + [(f, lower) for f in fractions[::-1][1:-1]]
            )
        rings = np.split(
            project([ray for sector in rays for ray in sector]),
            np.cumsum([len(sector) for sector in rays])[:-1],
        )
        is_vectorized = len(np.shape(orbit_track.t)) > 0  # type: ignore
        # polygons of each sub-sector (one per time), built at once and split
        # along the anti-meridian and poles, and repaired if invalid
        parts = []
        for ring in rings:
            coords = np.swapaxes(ring, 0, 1) if is_vectorized else ring[np.newaxis]
            parts.append(build_split_polygons(coords[..., 0], coords[..., 1]))
        footprints = []
        for i in range(len(parts[0])):
            footprint = (
                parts[0][i] if len(parts) == 1 else unary_union([p[i] for p in parts])
            )
            footprints.append(project_polygon_to_elevation(footprint, elevation))
        return footprints

    def compute_swept_footprints(
        self,
        orbit_track: Geocentric,
        counts: npt.ArrayLike,
        number_points: int | None = None,
        elevation: float = 0,
    ) -> list[Polygon | MultiPolygon]:
        """
        Compute the footprints swept by the scanned arc over spans of time:
        the ground that the arc crosses between the start and end of each
        span, whose points `tatc.analysis.collect_observations` observes then.
        Unlike the footprint at an instant (see `compute_footprint`), it does
        not depend on the along-track field of view, so a swath of consecutive
        spans does not depend on their length. Toward an elevation above the
        instrument (as from an aircraft below a cloud layer), a span whose arc
        is entirely below the horizon has an empty footprint.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite
                position/velocity at the times of each span (at least two,
                from its start to its end), one span after another. A span is
                swept in parts of at most about 30 seconds, if it has times
                between them.
            counts (numpy.typing.ArrayLike): The number of times of each span.
            number_points (int | None): The number of points along a full
                rotation of the arc. Defaults to the runtime configuration.
            elevation (float): The elevation (meters) at which project the footprints.

        Returns:
            list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The
                footprint of each span.
        """
        counts = np.atleast_1d(np.asarray(counts, dtype=int))
        if len(counts) == 0:
            return []
        if np.any(counts < 2):
            raise ValueError("each span needs at least two times")
        if np.sum(counts) != np.size(orbit_track.t.tt):  # type: ignore
            raise ValueError("the counts must sum to the number of times")
        if number_points is None:
            number_points = config.get_rc().footprint_points_elliptical
        start, end, owner = self._divide_spans(orbit_track, counts)
        # the times that bound the parts, at which the whole arc is projected
        # (elsewhere, only the ends of its sub-sectors are)
        bounds, inverse = np.unique(np.concatenate([start, end]), return_inverse=True)
        at_start, at_end = np.reshape(inverse, (2, -1))
        bound_track = index_orbit_track(orbit_track, bounds)
        polygons, owners = [], []
        for lower, upper in self._sub_sectors():
            n = max(4, int(np.ceil(number_points * (upper - lower) / 360)) + 1)
            # longitudes and latitudes, with shape (2, azimuths, times)
            arcs, blocked = self._project_azimuths(
                bound_track, np.linspace(lower, upper, n), elevation
            )
            ends, _ = self._project_azimuths(
                orbit_track, np.array([lower, upper]), elevation
            )
            # build the rings of parts with the same number of times together
            for steps in np.unique(end - start):
                index = np.flatnonzero(end - start == steps)
                inner = start[index, None] + np.arange(1, steps)
                # the arc at the end, its upper end backward in time, the arc
                # at the start (reversed), and its lower end forward in time
                rings = np.concatenate(
                    [
                        np.swapaxes(arcs[:, :, at_end[index]], 1, 2),
                        ends[:, 1][:, inner[:, ::-1]],
                        np.swapaxes(arcs[:, ::-1, at_start[index]], 1, 2),
                        ends[:, 0][:, inner],
                    ],
                    axis=2,
                )
                pieces = build_split_polygons(rings[0], rings[1])
                # an arc entirely blocked by the ground, toward an elevation
                # above the instrument, observes nothing
                hidden = blocked.all(axis=0)
                pieces[hidden[at_start[index]] & hidden[at_end[index]]] = Polygon()
                polygons.append(pieces)
                owners.append(owner[index])
        parts, owners = np.concatenate(polygons), np.concatenate(owners)
        order = np.argsort(owners, kind="stable")
        return [
            project_polygon_to_elevation(
                pieces[0] if len(pieces) == 1 else unary_union(pieces), elevation
            )
            for pieces in np.split(
                parts[order], np.searchsorted(owners[order], np.arange(1, len(counts)))
            )
        ]

    @staticmethod
    def _divide_spans(
        orbit_track: Geocentric, counts: npt.NDArray
    ) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
        """
        Divides spans of time (see `compute_swept_footprints`) into parts of
        at most about `_MAX_SWEEP_PART`, at the times of the spans.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
                the indices of the times at the start and end of each part,
                and the index of its span
        """
        starts, ends, owners = [], [], []
        first = np.cumsum(counts) - counts
        days = np.asarray(orbit_track.t.tt)  # type: ignore
        durations = (days[first + counts - 1] - days[first]) * 86400
        for k, (count, duration) in enumerate(zip(counts, durations)):
            # (rounded, as days resolve times to tens of microseconds)
            parts = max(1, int(np.ceil(round(duration / _MAX_SWEEP_PART, 3))))
            bounds = first[k] + np.unique(
                np.round(np.linspace(0, count - 1, parts + 1)).astype(int)
            )
            starts.append(bounds[:-1])
            ends.append(bounds[1:])
            owners.append(np.full(len(bounds) - 1, k))
        return np.concatenate(starts), np.concatenate(ends), np.concatenate(owners)

    def _project_azimuths(
        self, orbit_track: Geocentric, azimuths: npt.NDArray, elevation: float
    ) -> tuple[npt.NDArray, npt.NDArray[np.bool_]]:
        """
        Projects rays of the cone at scan azimuths (degrees) at each time.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray[numpy.bool_]]:
                the longitudes and latitudes (degrees), with shape (2,
                azimuths, times), and whether each ray is blocked by the
                ground (toward an elevation above the instrument)
        """
        angles = np.array([_cone_ray(self.cone_angle, a) for a in azimuths])
        *rays, _ = compute_rays(
            orbit_track,
            self.view_frame,
            0,
            0,
            angles[:, :1],
            angles[:, 1:],
            False,
            np.zeros(len(azimuths)),
        )
        geos, blocked = project_rays(
            *(np.reshape(x, (3, -1)) for x in rays[:4]), elevation
        )
        return (
            np.reshape(geos[:2], (2, len(azimuths), -1)),
            np.reshape(blocked, (len(azimuths), -1)),
        )

    def compute_sample_size(
        self, orbit_track: Geocentric, target: GeographicPosition
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Computes the size on the ground (meters) of the beam viewing a
        target, along track and across track (see
        `tatc.utils.compute_ground_sample_size`): the beam is circular, but
        its footprint is longer in the direction of the view (along track,
        for a view ahead of the satellite), as the view is oblique. The sizes
        are `NaN` if the beam width is not modeled.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position
                (a single target, or one target for each time of the orbit track).

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the along-track
                and cross-track sizes (meters).
        """
        if self.beam_width is None:
            nan = np.full(
                np.broadcast(
                    np.asarray(orbit_track.t.tt), np.asarray(target.latitude.degrees)
                ).shape,
                np.nan,
            )
            return nan, nan.copy()
        return compute_ground_sample_size(
            orbit_track,
            target,
            self.beam_width,
            self.beam_width,
            **self.view_frame.arguments,
        )

    def compute_sample_azimuth(
        self, orbit_track: Geocentric, target: GeographicPosition
    ) -> npt.NDArray:
        """
        Computes the azimuth (degrees clockwise from north) on the ground of
        the along-track axis of the beam viewing a target (see
        `tatc.utils.compute_ground_sample_azimuth`), in which its along-track
        size (see `compute_sample_size`) lies; its cross-track size lies
        about perpendicular to it. The sizes are measured along the axes of
        the satellite's motion, so that away from the center of the scanned
        arc, where the beam's footprint is longer in the direction of the
        view, the footprint's longer axis lies between them.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position
                (a single target, or one target for each time of the orbit track).

        Returns:
            numpy.typing.NDArray: the azimuths (degrees, in [0, 360)).
        """
        return compute_ground_sample_azimuth(
            orbit_track,
            target,
            **self.view_frame.arguments,
        )

    def compute_sample_spacing(
        self, orbit_track: Geocentric, target: GeographicPosition
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Computes the spacing on the ground (meters) between the centers of
        neighboring samples viewing a target: along track, the distance the
        scanned arc advances between scans (subtended at nadir by the
        along-track field of view), and across track, the distance between
        samples along the scanned arc (the scan sample spacing times the
        arc's radius on the ground, from the sub-satellite point to the
        target). The cross-track spacing is `NaN` if the scan sample spacing
        is not modeled.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position
                (a single target, or one target for each time of the orbit track).

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the along-track
                and cross-track spacings (meters).
        """
        position = np.reshape(np.array(orbit_track.frame_xyz(itrs).m), (3, -1))
        radius = np.linalg.norm(position, axis=0)
        # the along-track distance swept per scan (see _sweep_time)
        along = (
            2
            * (radius - constants.EARTH_MEAN_RADIUS)
            * np.tan(np.radians(self.along_track_field_of_view / 2))
        )
        target_xyz = np.reshape(np.array(target.itrs_xyz.m), (3, -1))
        # the Earth central angle from the sub-satellite point to the target
        central = np.arccos(
            np.clip(
                np.sum(position * target_xyz, axis=0)
                / radius
                / np.linalg.norm(target_xyz, axis=0),
                -1,
                1,
            )
        )
        along, central = np.broadcast_arrays(along, central)
        cross = np.full(central.shape, np.nan)
        if self.scan_sample_spacing is not None:
            cross = (
                central
                * np.linalg.norm(target_xyz, axis=0)
                * np.radians(self.scan_sample_spacing)
            )
        if (
            np.ndim(np.asarray(orbit_track.t.tt)) == 0
            and np.ndim(target.latitude.degrees) == 0
        ):
            return along[0], cross[0]
        return along, cross

    def compute_footprint_center(
        self,
        orbit_track: Geocentric,
        elevation: float = 0,
        ground_elevation: float = 0,
    ) -> GeographicPosition:
        """
        Compute the center of an instaneous instrument footprint: the point
        on the cone at the center of the scan sector.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            elevation (float): The elevation (meters) at which project the footprint.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.

        Returns:
            skyfield.toposlib.GeographicPosition: The instrument footprint center.
        """
        roll, pitch = _cone_ray(self.cone_angle, self.scan_center_azimuth)
        return compute_projected_ray_position(
            orbit_track,
            0,
            0,
            roll,
            pitch,
            elevation=elevation,
            ground_elevation=ground_elevation,
            **self.view_frame.arguments,
        )

    def is_in_field_of_view(
        self,
        orbit_track: Geocentric,
        target: GeographicPosition,
    ) -> npt.NDArray[np.bool_]:
        """
        Determines if a target lies within the instantaneous footprint: if it
        crosses the cone within the scan sector as the satellite moves along
        track by the distance subtended at nadir by the along-track field of
        view (linearly interpolating its cone angle and scan azimuth between
        the start, middle, and end of the motion). Does not check whether
        the target is above the satellite's horizon.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position.

        Returns:
            numpy.typing.NDArray: Array of indicators: `True` if the target is in the field of view.
        """
        sweep = self._sweep_time(orbit_track)
        angles = [
            compute_cone_and_azimuth(
                shift_along_track(orbit_track, f * sweep),
                target,
                self.velocity_frame,
                self.nadir_reference,
                attitude=self._attitude,
            )
            for f in (-1, 0, 1)
        ]
        inside = np.zeros(np.size(orbit_track.t.tt), dtype=bool)  # type: ignore
        for (cone_a, azimuth_a), (cone_b, azimuth_b) in zip(angles[:-1], angles[1:]):
            cone_a, cone_b = np.atleast_1d(cone_a), np.atleast_1d(cone_b)
            crosses = (cone_a - self.cone_angle) * (cone_b - self.cone_angle) <= 0
            with np.errstate(divide="ignore", invalid="ignore"):
                fraction = np.where(
                    cone_a == cone_b, 0, (self.cone_angle - cone_a) / (cone_b - cone_a)
                )
            # interpolate the scan azimuth along the shorter way around
            change = (np.atleast_1d(azimuth_b) - azimuth_a + 180) % 360 - 180
            inside |= crosses & self._in_sector(azimuth_a + fraction * change)
        return inside
