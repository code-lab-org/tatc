"""
Object schemas for off-nadir pointing instruments.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, Literal

import numpy as np
import numpy.typing as npt
import shapely
from pydantic import Field, ValidationInfo, field_validator
from shapely import MultiPolygon, Polygon
from shapely.geometry import MultiPoint
from skyfield.api import wgs84
from skyfield.positionlib import Geocentric
from skyfield.toposlib import GeographicPosition

from ...utils._profiles import check_angle_profile, interpolate_angle_profile
from ...utils._rays import compute_projected_rays
from ...utils.projection import (
    VelocityFrame,
    ViewGeometry,
    compute_ground_advance,
    compute_ground_sample_azimuth,
    compute_ground_sample_size,
    compute_incidence_angle,
    compute_view_angles,
    compute_view_tangents,
)
from ...utils.footprints import (
    compute_footprint,
    compute_projected_ray_position,
    compute_swept_footprints,
)
from .simple import Instrument

PixelShape = Literal["elliptical", "rectangular"]
"""
The shape of a pixel's instantaneous field of view (see
`PointedInstrument.compute_pixel_footprints`): `elliptical`, as the beam of
a scanning radiometer or a sounder's field of view, or `rectangular`, as a
detector of an imager.
"""

_MAX_PROJECTED_RAYS = 20_000
"""The most rays of pixels projected together (see
`PointedInstrument.compute_footprint_pixel_array`)."""


def _get_cone_and_clock_angle(
    cross_track_offset: npt.ArrayLike, along_track_offset: npt.ArrayLike
) -> tuple[Any, Any]:
    """
    Gets the cone and clock angles (degrees) of pixels from their angular
    offsets (see `PointedInstrument.get_pixel_cone_and_clock_angle`).
    """
    return (
        np.hypot(cross_track_offset, along_track_offset),
        np.degrees(np.arctan2(along_track_offset, cross_track_offset)),
    )


class PointedInstrument(Instrument):
    """
    Remote sensing instrument with an optional off-nadir (roll/pitch)
    pointing offset and a rectangular or elliptical pixel array.

    The view is rotated from the axes of the space system's body (see
    `tatc.schemas.Attitude`), or from the nadir frame without an attitude,
    by the instrument's own angles: first by its yaw angle about the nadir
    axis, then (in scan geometry) by the tilt of the scan plane, then by
    its roll angle about the along-track axis, then (in frame geometry) by
    its pitch angle about the rolled cross-track axis. The body's attitude
    is shared by the instruments it carries, while these angles orient
    each instrument on the body, as its mounting does.
    """

    type: Literal["pointed"] = Field(
        default="pointed", description="Instrument type discriminator."
    )
    yaw_angle: float = Field(
        default=0,
        description="Rotation (degrees) of the view about the body's nadir axis, "
        + "before its roll and pitch, positive turning its along-track axis to "
        + "the left of the direction of motion, as an attitude's yaw angle turns "
        + "the body (for example, an instrument whose scan line is rotated on "
        + "the body).",
        ge=-180,
        le=180,
    )
    cross_track_field_of_view: float = Field(
        ...,
        description="Angular field (degrees) of view orthogonal to instrument motion.",
        gt=0,
        le=180,
    )
    along_track_field_of_view: float = Field(
        ...,
        description="Angular field (degrees) of view in direction of instrument motion.",
        gt=0,
        le=180,
    )
    roll_angle: float = Field(
        default=0,
        description="Left/right look angle (degrees): a rotation of the view about the "
        + "along-track axis, positive to the left of the direction of motion.",
        ge=-180,
        le=180,
    )
    roll_angle_profile: list[tuple[float, float]] | None = Field(
        default=None,
        description="Roll angle (degrees) as a function of the satellite's "
        + "argument of latitude (degrees from the ascending node, 0 to 360, in "
        + "the direction of motion), as (argument of latitude, roll angle) pairs "
        + "interpolated linearly and periodically, for an instrument whose roll "
        + "varies around the orbit (for example, the roll steering of a "
        + "synthetic aperture radar). If given, it overrides `roll_angle`.",
        min_length=1,
    )
    pitch_angle: float = Field(
        default=0,
        description="Fore/aft look angle (degrees): a rotation of the view about the "
        + "rolled cross-track axis (after roll), positive forward. In scan "
        + "geometry, the tilt of the scan plane: a rotation about the cross-track "
        + "axis before roll, as for a scanner that tilts fore or aft.",
        ge=-180,
        le=180,
    )
    pitch_angle_profile: list[tuple[float, float]] | None = Field(
        default=None,
        description="Pitch angle (degrees) as a function of the satellite's "
        + "argument of latitude (degrees from the ascending node, 0 to 360, in "
        + "the direction of motion), as (argument of latitude, pitch angle) pairs "
        + "interpolated linearly and periodically, for an instrument whose pitch "
        + "varies around the orbit (for example, an imager that tilts fore or aft "
        + "to avoid sun glint). If given, it overrides `pitch_angle`.",
        min_length=1,
    )
    view_geometry: ViewGeometry = Field(
        default=ViewGeometry.FRAME,
        description="Geometry in which the fields of view and pixels are defined: "
        + "in a plane perpendicular to the boresight (`frame`, as for a framing "
        + "camera or a pushbroom array), or in cross-track and along-track angles "
        + "(`scan`, as for a cross-track scanner, whose along-track angular extent "
        + "is constant across the scan), or in the same angles with the along-track "
        + "angle first (`scan_along_first`, whose cross-track angular extent is "
        + "constant along track, as for the fixed grid of a geostationary imager "
        + "that sweeps about the y axis).",
    )
    is_rectangular: bool = Field(
        default=False,
        description="True, if this instrument produces a rectangular view.",
    )
    is_swept: bool = Field(
        default=False,
        description="True, if this instrument's view sweeps along track, as for a "
        + "pushbroom imager or a cross-track scanner, whose footprints over the "
        + "time steps of a ground track or the samples of a region are the "
        + "strips swept by its cross-track line (the directions whose along-track "
        + "angle relative to the view center is zero; see "
        + "`compute_swept_footprints`), as `tatc.analysis.collect_observations` "
        + "observes a point when that line sweeps over it, rather than its view "
        + "at each instant. The along-track field of view still sets the view at "
        + "an instant (see `compute_footprint`).",
    )
    cross_track_pixels: int = Field(
        default=1, description="Number of pixels in cross-track direction.", ge=1
    )
    along_track_pixels: int = Field(
        default=1, description="Number of pixels in along-track direction.", ge=1
    )
    cross_track_pixel_groups: int = Field(
        default=1,
        description="Number of groups into which the cross-track pixels divide "
        + "evenly, whose centers are spaced evenly across the field of view (for "
        + "example, the 30 fields of regard of CrIS, each an array of three by "
        + "three fields of view). Each group's pixels are arranged about its "
        + "center (see `cross_track_pixel_spacing` and `pixel_group_rotation`).",
        ge=1,
    )
    cross_track_pixel_spacing: float | None = Field(
        default=None,
        description="Angular spacing (degrees) between the centers of "
        + "neighboring cross-track pixels of a group (see "
        + "`cross_track_pixel_groups`), which arranges them and, with "
        + "`cross_track_oversampling`, sets their instantaneous field of view, "
        + "or `None` to space all pixels evenly across the field of view (the "
        + "field of view divided among the pixels). The spacing of samples on "
        + "the ground (`compute_sample_spacing`) is instead the mean spacing "
        + "of all pixels, as the pixels of groups (closer within a group than "
        + "between groups) sample the scene on average.",
        gt=0,
    )
    pixel_group_rotation: float = Field(
        default=0,
        description="Factor of each pixel group's cross-track angle from the view "
        + "center by which its pixels turn about the group center, positive from "
        + "the cross-track axis on the left of the direction of motion toward the "
        + "along-track axis forward (for example, 1 for an array of detectors "
        + "viewing the scene through a 45-degree mirror that rotates about the "
        + "along-track axis, as that of CrIS, whose image turns with the scan "
        + "angle), or 0 for groups whose pixels keep the view's axes.",
    )
    pixel_group_interval: float = Field(
        default=0,
        description="Time (seconds) between the samples of consecutive pixel "
        + "groups (see `cross_track_pixel_groups`), centered on the time of the "
        + "view: positive for a scan from the left of the direction of motion to "
        + "the right (as that of CrIS, whose fields of regard are 0.2 s apart), "
        + "negative from the right to the left, or 0 to observe all pixels at "
        + "the time of the view. With one pixel per group, each pixel has its own "
        + "time, as the samples of a scanning radiometer. Applied by the analyses "
        + "of pixels (such as `tatc.analysis.collect_ground_pixels`), which give "
        + "each pixel its own time (and the time of its view, `view_time`); see "
        + "`get_pixel_time_offset`.",
    )
    pixel_time_offset: float = Field(
        default=0,
        description="Time (seconds) from the time of the view to that of the "
        + "middle of its pixels' samples, added to the time of each pixel group "
        + "(see `pixel_group_interval`): for example, that of a view covering one "
        + "part of a scan (as each of the aggregation zones of VIIRS) from the "
        + "time of the scan, sampled earlier for a negative offset. Applied by the "
        + "analyses of pixels, as `pixel_group_interval`.",
    )
    cross_track_oversampling: float = Field(
        default=0,
        description="Fraction of pixel overlap in cross-track direction: the "
        + "fraction of a pixel's instantaneous field of view shared with its "
        + "neighbor (negative for a gap between pixels, as a fraction of the "
        + "instantaneous field of view), whose center is the "
        + "`cross_track_pixel_spacing` away within a group of pixels.",
        lt=1,
    )
    along_track_oversampling: float = Field(
        default=0,
        description="Fraction of pixel overlap in along-track direction: the "
        + "fraction of a pixel's instantaneous field of view shared with its "
        + "neighbor (negative for a gap between pixels, as a fraction of the "
        + "instantaneous field of view).",
        lt=1,
    )
    scan_period: float | None = Field(
        default=None,
        description="Period (seconds) between consecutive scans of a scanning "
        + "instrument (for example, 8/3 s for ATMS), whose scans are spaced along "
        + "track by the distance they advance on the ground in one period (see "
        + "`compute_sample_spacing`), or `None` if not modeled.",
        gt=0,
    )
    range_resolution: float | None = Field(
        default=None,
        description="Resolution (meters) of a radar's sample in range: in slant "
        + "range (as set by its bandwidth and processing), whose size on the ground "
        + "across track is divided by the sine of the incidence angle at the target, "
        + "or on the ground (see `range_resolution_frame`), or `None` for the "
        + "instantaneous field of view of a pixel (see `compute_sample_size`).",
        gt=0,
    )
    range_resolution_frame: Literal["slant", "ground"] = Field(
        default="slant",
        description="Frame of `range_resolution`: in slant range (`slant`), or a "
        + "size on the ground across track (`ground`, as of a product on a grid of "
        + "constant resolution).",
    )
    azimuth_resolution: float | None = Field(
        default=None,
        description="Resolution (meters) of a radar's sample in azimuth, a size on "
        + "the ground along track, or `None` for the instantaneous field of view of "
        + "a pixel (see `compute_sample_size`).",
        gt=0,
    )
    velocity_frame: VelocityFrame = Field(
        default=VelocityFrame.EARTH_FIXED,
        description="Reference frame of the velocity vector that defines the "
        + "along-track direction (`earth_fixed`: aligned with the ground track, "
        + "as for a yaw-steered spacecraft; `inertial`: aligned with the orbit "
        + "plane, as for a spacecraft without yaw steering).",
    )

    def get_cross_track_sample_spacing(self) -> float:
        """
        Gets the mean angular spacing (degrees) between the centers of
        neighboring cross-track pixels: the field of view divided among the
        pixels. For pixel groups (see `cross_track_pixel_groups`), spaced more
        closely within a group (`get_cross_track_pixel_pitch`) than between
        groups, it is the mean of both.

        Returns:
            float: the cross-track sample spacing (degrees)
        """
        return self.cross_track_field_of_view / self.cross_track_pixels

    def get_cross_track_pixel_pitch(self) -> float:
        """
        Gets the angular spacing (degrees) between the centers of neighboring
        cross-track pixels of a group: the `cross_track_pixel_spacing`, if
        given, or else the field of view divided among the pixels. It arranges
        a group's pixels and, with `cross_track_oversampling`, sets their
        instantaneous field of view.

        Returns:
            float: the cross-track pixel pitch (degrees)
        """
        if self.cross_track_pixel_spacing is not None:
            return self.cross_track_pixel_spacing
        return self.get_cross_track_sample_spacing()

    def get_along_track_sample_spacing(self) -> float:
        """
        Gets the angular spacing (degrees) between the centers of neighboring
        along-track pixels: the field of view divided among the pixels.

        Returns:
            float: the along-track sample spacing (degrees)
        """
        return self.along_track_field_of_view / self.along_track_pixels

    def compute_sample_size(
        self, orbit_track: Geocentric, target: GeographicPosition
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Computes the size on the ground (meters) of a pixel viewing a target:
        the extent of its instantaneous field of view along track and across
        track, centered on the line of sight to the target (see
        `tatc.utils.compute_ground_sample_size`). The sizes grow with the
        slant range and, in the direction of a view off nadir, with the
        obliquity of the view. A radar's resolutions replace them, if given:
        the `azimuth_resolution` along track, and the `range_resolution`
        across track (in slant range, divided by the sine of the incidence
        angle at the target, see `tatc.utils.compute_incidence_angle`; or on
        the ground).

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position
                (a single target, or one target for each time of the orbit track).

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the along-track
                and cross-track sizes (meters).
        """
        along, cross = self._compute_ground_extent(
            orbit_track,
            target,
            self.get_along_track_instantaneous_field_of_view(),
            self.get_cross_track_instantaneous_field_of_view(),
        )
        # a radar's resolutions, where its pixel's rays meet the Earth
        if self.azimuth_resolution is not None:
            along = np.where(np.isnan(along), np.nan, self.azimuth_resolution)
        if self.range_resolution is not None:
            if self.range_resolution_frame == "ground":
                size = self.range_resolution
            else:
                incidence = np.radians(compute_incidence_angle(orbit_track, target))
                # infinite at zero incidence, where a slant range has no extent
                with np.errstate(divide="ignore"):
                    size = np.reshape(
                        self.range_resolution / np.sin(incidence), np.shape(cross)
                    )
            cross = np.where(np.isnan(cross), np.nan, size)
        return along, cross

    def compute_sample_spacing(
        self, orbit_track: Geocentric, target: GeographicPosition
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Computes the spacing on the ground (meters) between the centers of
        neighboring pixels viewing a target, along track and across track
        (see `compute_sample_size`). The spacing of a radar's samples is not
        modeled: it is `NaN` in the directions whose resolutions are given
        (`azimuth_resolution` along track, `range_resolution` across track),
        whose samples are cells of its products rather than pixels of its view. A pixel smaller than the spacing (a
        negative oversampling) leaves gaps between pixels, and a sensor
        cannot resolve detail finer than the larger of the two.

        The spacing is that of the angles between pixels, projected around
        the line of sight to the target. For a scanning instrument with a
        `scan_period`, the spacing along track is instead the larger of the
        angular spacing between its pixels within a scan (if it has more than
        one along track) and the distance the scan advances on the ground at
        the target in one period, divided among its pixels along track (see
        `tatc.utils.compute_ground_advance`). The advance, nearly constant
        across the scan, spaces the scans of an instrument with one pixel
        along track (such as a microwave sounder); toward the edges of the
        swath, where the pixels of an array of detectors grow larger than the
        advance, consecutive scans overlap and the spacing within a scan
        dominates.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position
                (a single target, or one target for each time of the orbit track).

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the along-track
                and cross-track spacings (meters).
        """
        along, cross = self._compute_ground_extent(
            orbit_track,
            target,
            self.get_along_track_sample_spacing(),
            self.get_cross_track_sample_spacing(),
        )
        if self.scan_period is None:
            return self._without_radar_spacing(along, cross)
        advance = compute_ground_advance(
            orbit_track,
            target,
            self.scan_period,
            self.velocity_frame,
            self.nadir_reference,
            self._attitude,
        )
        within_scan = along if self.along_track_pixels > 1 else 0
        along = np.maximum(within_scan, advance / self.along_track_pixels)
        return self._without_radar_spacing(along, cross)

    def _without_radar_spacing(
        self, along: npt.NDArray, cross: npt.NDArray
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Gets spacings with `NaN` in the directions of a radar's resolutions, whose
        spacing is not modeled.
        """
        if self.azimuth_resolution is not None:
            along = np.full(np.shape(along), np.nan)
        if self.range_resolution is not None:
            cross = np.full(np.shape(cross), np.nan)
        return along, cross

    def _get_ground_view(
        self, orbit_track: Geocentric, target: GeographicPosition
    ) -> tuple[npt.ArrayLike, npt.ArrayLike, dict]:
        """
        Gets the view of a target along whose axes this instrument's extents
        lie on the ground (see `_compute_ground_extent`): the factors of its
        along-track and cross-track angular extents, and the arguments of
        `tatc.utils.compute_ground_sample_size` (and
        `tatc.utils.compute_ground_sample_azimuth`) that orient the view.
        """
        if self.view_geometry == ViewGeometry.SCAN_ALONG_FIRST:
            roll, pitch = compute_view_angles(
                orbit_track,
                target,
                self.velocity_frame,
                self.nadir_reference,
                attitude=self._attitude,
                yaw_angle=self.yaw_angle,
                along_first=True,
            )
            return (
                np.cos(np.radians(roll)),
                1,
                {
                    "velocity_frame": self.velocity_frame,
                    "nadir_reference": self.nadir_reference,
                    "tilt_angle": pitch,
                    "attitude": self._attitude,
                    "yaw_angle": self.yaw_angle,
                },
            )
        if ViewGeometry(self.view_geometry).is_scan:
            # the axes of the view rolled and pitched to the target, in the scan
            # plane, along which a step of the cross-track angle (about the tilted
            # along-track axis) moves the line of sight by its cosine of the
            # target's along-track angle from the plane
            roll, pitch = compute_view_angles(
                orbit_track,
                target,
                self.velocity_frame,
                self.nadir_reference,
                self.get_pitch_angle(orbit_track),
                attitude=self._attitude,
                yaw_angle=self.yaw_angle,
            )
            return (
                1,
                np.cos(np.radians(pitch)),
                {
                    "velocity_frame": self.velocity_frame,
                    "roll_angle": roll,
                    "pitch_angle": pitch,
                    "nadir_reference": self.nadir_reference,
                    "tilt_angle": self.get_pitch_angle(orbit_track),
                    "attitude": self._attitude,
                    "yaw_angle": self.yaw_angle,
                },
            )
        return (
            1,
            1,
            {
                "velocity_frame": self.velocity_frame,
                "roll_angle": self.get_roll_angle(orbit_track),
                "pitch_angle": self.get_pitch_angle(orbit_track),
                "nadir_reference": self.nadir_reference,
                "attitude": self._attitude,
                "yaw_angle": self.yaw_angle,
            },
        )

    def _compute_ground_extent(
        self,
        orbit_track: Geocentric,
        target: GeographicPosition,
        along_track_angle: float,
        cross_track_angle: float,
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Computes the size on the ground (meters) of angular extents centered
        on the line of sight to a target, along this instrument's view axes:
        those of the rolled and pitched view, or, for a `ViewGeometry.SCAN` view,
        of the scan plane tilted by the pitch angle, rotated to the target (its
        cross-track and along-track angles), in which a step of the cross-track
        angle moves the line of sight by its cosine of the target's along-track
        angle from the plane. Along track first
        (`ViewGeometry.SCAN_ALONG_FIRST`), they are those of the plane tilted to
        the target's along-track angle, in which a step of the along-track angle
        (about the cross-track axis) moves the line of sight by its cosine of the
        target's cross-track angle.
        """
        along, cross, view = self._get_ground_view(orbit_track, target)
        return compute_ground_sample_size(
            orbit_track,
            target,
            along_track_angle * along,
            cross_track_angle * cross,
            **view,
        )

    def compute_sample_azimuth(
        self, orbit_track: Geocentric, target: GeographicPosition
    ) -> npt.NDArray:
        """
        Computes the azimuth (degrees clockwise from north) on the ground of
        the along-track axis of a pixel viewing a target (see
        `tatc.utils.compute_ground_sample_azimuth`), in which its along-track
        size (see `compute_sample_size`) lies; its cross-track size lies
        about perpendicular to it.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position
                (a single target, or one target for each time of the orbit track).

        Returns:
            numpy.typing.NDArray: the azimuths (degrees, in [0, 360)).
        """
        _, _, view = self._get_ground_view(orbit_track, target)
        return compute_ground_sample_azimuth(orbit_track, target, **view)

    def get_cross_track_instantaneous_field_of_view(self) -> float:
        """
        Gets the instananeous field of view (degrees) for cross-track pixels.

        Returns:
            float: the cross-track instantaneous pixel field of view (degrees)
        """
        return self.get_cross_track_pixel_pitch() / (1 - self.cross_track_oversampling)

    def get_along_track_instantaneous_field_of_view(self) -> float:
        """
        Gets the instananeous field of view (degrees) for along-track pixels.

        Returns:
            float: the along-track instantaneous pixel field of view (degrees)
        """
        return (
            self.along_track_field_of_view
            / self.along_track_pixels
            / (1 - self.along_track_oversampling)
        )

    def compute_footprint(
        self,
        orbit_track: Geocentric,
        number_points: int | None = None,
        elevation: float = 0,
        ground_elevation: float = 0,
    ) -> list[Polygon | MultiPolygon]:
        """
        Compute the instanteous instrument footprint.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            number_points (int | None): The required number of polygon points to generate.
            elevation (float): The elevation (meters) at which project the footprint.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.

        Returns:
            list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The instrument footprint(s).
        """
        return compute_footprint(
            orbit_track=orbit_track,
            cross_track_field_of_view=self.cross_track_field_of_view,
            along_track_field_of_view=self.along_track_field_of_view,
            roll_angle=self.get_roll_angle(orbit_track),
            pitch_angle=self.get_pitch_angle(orbit_track),
            is_rectangular=self.is_rectangular,
            number_points=number_points,
            elevation=elevation,
            velocity_frame=self.velocity_frame,
            nadir_reference=self.nadir_reference,
            view_geometry=self.view_geometry,
            ground_elevation=ground_elevation,
            attitude=self._attitude,
            yaw_angle=self.yaw_angle,
        )

    def compute_swept_footprints(
        self,
        orbit_track: Geocentric,
        counts: npt.ArrayLike,
        number_points: int | None = None,
        elevation: float = 0,
    ) -> list[Polygon | MultiPolygon]:
        """
        Compute the footprints swept by the view's cross-track line over spans
        of time (see `tatc.utils.compute_swept_footprints`).

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite
                position/velocity at the times of each span (at least two,
                from its start to its end), one span after another.
            counts (numpy.typing.ArrayLike): The number of times of each span.
            number_points (int | None): The number of points across the line.
            elevation (float): The elevation (meters) at which project the footprints.

        Returns:
            list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The
                footprint of each span.
        """
        return compute_swept_footprints(
            orbit_track=orbit_track,
            counts=counts,
            cross_track_field_of_view=self.cross_track_field_of_view,
            roll_angle=self.get_roll_angle(orbit_track),
            pitch_angle=self.get_pitch_angle(orbit_track),
            number_points=number_points,
            elevation=elevation,
            velocity_frame=self.velocity_frame,
            nadir_reference=self.nadir_reference,
            view_geometry=self.view_geometry,
            attitude=self._attitude,
            yaw_angle=self.yaw_angle,
        )

    @field_validator("roll_angle_profile", "pitch_angle_profile")
    @classmethod
    def _validate_angle_profile(
        cls, profile: list[tuple[float, float]] | None, info: ValidationInfo
    ) -> list[tuple[float, float]] | None:
        """
        Validates that a roll or pitch angle profile's arguments of latitude
        lie in [0, 360) and its angles in [-180, 180], and sorts it by
        argument of latitude.
        """
        kind = "Roll" if info.field_name == "roll_angle_profile" else "Pitch"
        return check_angle_profile(profile, kind)

    @field_validator("cross_track_pixel_groups")
    @classmethod
    def _validate_pixel_groups(cls, groups: int, info: ValidationInfo) -> int:
        """
        Validates that the cross-track pixels divide evenly into the groups.
        """
        pixels = info.data.get("cross_track_pixels")
        if pixels is not None and pixels % groups != 0:
            raise ValueError(
                f"cross_track_pixels ({pixels}) must divide evenly into "
                f"cross_track_pixel_groups ({groups})"
            )
        return groups

    @staticmethod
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
        return interpolate_angle_profile(profile, orbit_track)

    def get_roll_angle(
        self, orbit_track: Geocentric | None = None
    ) -> float | npt.NDArray[np.float64]:
        """
        Gets the roll angle (degrees) at the satellite position(s) of an orbit
        track: interpolated from `roll_angle_profile` at the satellite's
        argument of latitude, if given, or otherwise `roll_angle`.

        Args:
            orbit_track (skyfield.positionlib.Geocentric | None): The
                satellite position/velocity (in an inertial frame).

        Returns:
            float | numpy.typing.NDArray[numpy.float64]: the roll angle(s) (degrees)
        """
        if self.roll_angle_profile is None or orbit_track is None:
            return self.roll_angle
        return self._interpolate_angle_profile(self.roll_angle_profile, orbit_track)

    def get_pitch_angle(
        self, orbit_track: Geocentric | None = None
    ) -> float | npt.NDArray[np.float64]:
        """
        Gets the pitch angle (degrees) at the satellite position(s) of an orbit
        track: interpolated from `pitch_angle_profile` at the satellite's
        argument of latitude, if given, or otherwise `pitch_angle`.

        Args:
            orbit_track (skyfield.positionlib.Geocentric | None): The
                satellite position/velocity (in an inertial frame).

        Returns:
            float | numpy.typing.NDArray[numpy.float64]: the pitch angle(s) (degrees)
        """
        if self.pitch_angle_profile is None or orbit_track is None:
            return self.pitch_angle
        return self._interpolate_angle_profile(self.pitch_angle_profile, orbit_track)

    def is_in_field_of_view(
        self,
        orbit_track: Geocentric,
        target: GeographicPosition,
    ) -> npt.NDArray[np.bool_]:
        """
        Determines if a target lies within the instantaneous field of view.
        Does not check whether the target is above the satellite's horizon.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            target (skyfield.toposlib.GeographicPosition): The target position.

        Returns:
            numpy.typing.NDArray: Array of indicators: `True` if the target is in the field of view.
        """
        if ViewGeometry(self.view_geometry).is_scan:
            along_first = self.view_geometry == ViewGeometry.SCAN_ALONG_FIRST
            # angles in the scan plane, tilted by the pitch angle (or, along
            # track first, the pitch angle from nadir and the roll angle)
            roll, pitch = compute_view_angles(
                orbit_track,
                target,
                self.velocity_frame,
                self.nadir_reference,
                self.get_pitch_angle(orbit_track),
                attitude=self._attitude,
                yaw_angle=self.yaw_angle,
                along_first=along_first,
            )
            # angular offsets from the view center, normalized by the half widths
            cross_offset = (
                (roll - self.get_roll_angle(orbit_track) + 180) % 360 - 180
            ) / (self.cross_track_field_of_view / 2)
            along_offset = pitch / (self.along_track_field_of_view / 2)
        else:
            along, cross = compute_view_tangents(
                orbit_track,
                target,
                self.velocity_frame,
                self.get_roll_angle(orbit_track),
                self.get_pitch_angle(orbit_track),
                self.nadir_reference,
                attitude=self._attitude,
                yaw_angle=self.yaw_angle,
            )
            # offsets from the view center, normalized by the view half widths
            along_offset = along / np.tan(
                np.radians(self.along_track_field_of_view / 2)
            )
            cross_offset = cross / np.tan(
                np.radians(self.cross_track_field_of_view / 2)
            )
        with np.errstate(invalid="ignore"):
            if self.is_rectangular:
                inside = (np.abs(along_offset) <= 1) & (np.abs(cross_offset) <= 1)
            else:
                inside = along_offset**2 + cross_offset**2 <= 1
        return np.atleast_1d(inside)

    def compute_footprint_center(
        self,
        orbit_track: Geocentric,
        elevation: float = 0,
        ground_elevation: float = 0,
    ) -> GeographicPosition:
        """
        Compute the center of an instaneous instrument footprint.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            elevation (float): The elevation (meters) at which project the footprint.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.

        Returns:
            skyfield.toposlib.GeographicPosition: The instrument footprint center.
        """
        return compute_projected_ray_position(
            orbit_track=orbit_track,
            cross_track_field_of_view=0,
            along_track_field_of_view=0,
            roll_angle=self.get_roll_angle(orbit_track),
            pitch_angle=self.get_pitch_angle(orbit_track),
            is_rectangular=False,
            angle=0,
            elevation=elevation,
            velocity_frame=self.velocity_frame,
            nadir_reference=self.nadir_reference,
            ground_elevation=ground_elevation,
            attitude=self._attitude,
            yaw_angle=self.yaw_angle,
        )

    def compute_projected_pixel_position(
        self,
        orbit_track: Geocentric,
        cross_track_index: int,
        along_track_index: int,
        elevation: float = 0,
        ground_elevation: float = 0,
    ) -> GeographicPosition:
        """
        Get the location of a projected pixel.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
            cross_track_index (int): cross-track pixel index (right to left:
                index 0 is on the right of the direction of motion).
            along_track_index (int): along-track pixel index (fore-to-aft).
            elevation (float): The elevation (meters) at which project the pixel.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.

        Returns:
            (skyfield.toposlib.GeographicPosition): the geographic position of the projected pixel
        """
        geos = self._project_pixels(
            orbit_track,
            [(cross_track_index, along_track_index)],
            elevation,
            ground_elevation,
        )[:, 0]
        return wgs84.latlon(geos[1], geos[0], geos[2])

    def _project_pixels(
        self,
        orbit_track: Geocentric,
        pixels: Sequence[tuple[int, int]],
        elevation: float = 0,
        ground_elevation: float = 0,
    ) -> npt.NDArray:
        """
        Gets the locations of projected pixels, together.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): the satellite orbit track.
            pixels (Sequence[tuple[int, int]]): the cross-track and along-track
                indices of each pixel (see `compute_projected_pixel_position`).
            elevation (float): The elevation (meters) at which project the pixels.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.

        Returns:
            numpy.typing.NDArray: the geodetic longitudes (degrees), latitudes
                (degrees), and altitudes (meters) of the pixels, with shape
                (3, K, N), or (3, K) for a single time
        """
        # the angles of each pixel, with shape (K, 1) to broadcast against times
        offsets = np.array([self._get_pixel_offsets(i, j) for i, j in pixels])
        cross_offset, along_offset = offsets.T[:, :, np.newaxis]
        roll_angle = self.get_roll_angle(orbit_track)
        pitch_angle = self.get_pitch_angle(orbit_track)
        view: dict[str, Any]
        if ViewGeometry(self.view_geometry).is_scan:
            # along track first, the along-track offset tilts with the pitch
            along_first = self.view_geometry == ViewGeometry.SCAN_ALONG_FIRST
            view = {
                "cross_track_field_of_view": 0,
                "along_track_field_of_view": 0,
                "roll_angle": roll_angle + cross_offset,
                "pitch_angle": 0 if along_first else along_offset,
                "tilt_angle": pitch_angle + (along_offset if along_first else 0),
                "angles": np.zeros(len(pixels)),
            }
        else:
            cone, clock = _get_cone_and_clock_angle(cross_offset, along_offset)
            view = {
                # the elliptical rays are offset by half of the field of view:
                # double the cone angle, each pixel's offset from the boresight
                "cross_track_field_of_view": 2 * cone,
                "along_track_field_of_view": 2 * cone,
                "roll_angle": roll_angle,
                "pitch_angle": pitch_angle,
                "angles": clock,
            }
        return compute_projected_rays(
            orbit_track,
            **view,
            elevation=elevation,
            velocity_frame=self.velocity_frame,
            nadir_reference=self.nadir_reference,
            ground_elevation=ground_elevation,
            attitude=self._attitude,
            yaw_angle=self.yaw_angle,
        )

    def _get_pixel_offsets(
        self, cross_track_index: int, along_track_index: int
    ) -> tuple[float, float]:
        """
        Gets a pixel's angular offsets (degrees) from the view center, across
        track (positive left) and along track (positive forward): those of its
        group's center (see `cross_track_pixel_groups`), spaced evenly across
        the field of view, plus its offsets within the group, turned by the
        `pixel_group_rotation` of the group's cross-track angle. The offsets
        are composed as small angles, accurate to second order in the offsets
        within a group.

        Args:
            cross_track_index (int): pixel index in cross-track dimension
                (right to left: index 0 is on the right of the direction of motion).
            along_track_index (int): pixel index in along-track dimension (fore to aft).

        Returns:
            tuple[float, float]: the cross-track and along-track offsets (degrees).
        """
        groups = self.cross_track_pixel_groups
        group_pixels = self.cross_track_pixels // groups
        group, index = divmod(cross_track_index, group_pixels)
        # group centers are spaced evenly across the field of view
        group_offset = (0.5 + group - groups / 2) * (
            self.cross_track_field_of_view / groups
        )
        # the pixel's offsets from its group center
        cross_track_offset = (
            0.5 + index - group_pixels / 2
        ) * self.get_cross_track_pixel_pitch()
        along_track_offset = (
            self.along_track_pixels / 2 - 0.5 - along_track_index
        ) * self.get_along_track_sample_spacing()
        if self.pixel_group_rotation != 0:
            turn = np.radians(self.pixel_group_rotation * group_offset)
            cross_track_offset, along_track_offset = (
                cross_track_offset * np.cos(turn) - along_track_offset * np.sin(turn),
                cross_track_offset * np.sin(turn) + along_track_offset * np.cos(turn),
            )
        return group_offset + float(cross_track_offset), float(along_track_offset)

    def get_pixel_group(self, cross_track_index: int) -> int:
        """
        Gets the group (see `cross_track_pixel_groups`) of a cross-track pixel.

        Args:
            cross_track_index (int): pixel index in cross-track dimension
                (right to left: index 0 is on the right of the direction of motion).

        Returns:
            int: the group index (right to left: group 0 is on the right).
        """
        return cross_track_index // (
            self.cross_track_pixels // self.cross_track_pixel_groups
        )

    def get_pixel_time_offset(self, cross_track_index: int) -> float:
        """
        Gets the time (seconds) of a pixel's sample relative to the time of
        the view: that of its group, spaced by `pixel_group_interval` and
        centered on the time of the view (earliest on the left for a positive
        interval), offset by `pixel_time_offset`.

        Args:
            cross_track_index (int): pixel index in cross-track dimension
                (right to left: index 0 is on the right of the direction of motion).

        Returns:
            float: the time offset (seconds).
        """
        groups = self.cross_track_pixel_groups
        group = self.get_pixel_group(cross_track_index)
        return float(
            self.pixel_group_interval * ((groups - 1) / 2 - group)
            + self.pixel_time_offset
        )

    def get_pixel_group_time_offsets(self) -> npt.NDArray[np.float64]:
        """
        Gets the time (seconds) of each pixel group's samples relative to the
        time of the view (see `get_pixel_time_offset`).

        Returns:
            numpy.typing.NDArray: the time offsets, in the order of the groups
                (right to left).
        """
        group_pixels = self.cross_track_pixels // self.cross_track_pixel_groups
        return np.array(
            [
                self.get_pixel_time_offset(group * group_pixels)
                for group in range(self.cross_track_pixel_groups)
            ]
        )

    def _get_pixel_track(
        self,
        orbit_track: Geocentric,
        group_tracks: Sequence[Geocentric] | None,
        cross_track_index: int,
    ) -> Geocentric:
        """
        Gets the track at which a pixel is projected: its group's track, if
        given, or else the track of the view.
        """
        if group_tracks is None:
            return orbit_track
        if len(group_tracks) != self.cross_track_pixel_groups:
            raise ValueError(
                f"group_tracks has {len(group_tracks)} tracks, not one for each of "
                f"the {self.cross_track_pixel_groups} pixel groups"
            )
        return group_tracks[self.get_pixel_group(cross_track_index)]

    def get_pixel_cone_and_clock_angle(
        self, cross_track_index: int, along_track_index: int
    ) -> tuple[float, float]:
        """
        Gets the cone and clock angles (degrees) for a given pixel: its
        angular offset from the instrument boresight (after roll/pitch),
        expressed in polar form.

        Args:
            cross_track_index (int): pixel index in cross-track dimension
                (right to left: index 0 is on the right of the direction of motion).
            along_track_index (int): pixel index in along-track dimension (fore to aft).

        Returns:
            tuple[float, float]: cone (the pixel's total angular
                displacement from boresight) and clock (about the boresight,
                from the cross-track axis on the left of the direction of
                motion toward the along-track axis forward) angles (degrees).
        """
        return _get_cone_and_clock_angle(
            *self._get_pixel_offsets(cross_track_index, along_track_index)
        )

    def compute_footprint_pixel_array(
        self,
        orbit_track: Geocentric,
        elevation: float = 0,
        ground_elevation: float = 0,
        group_tracks: Sequence[Geocentric] | None = None,
    ) -> list[MultiPoint]:
        """
        Compute the footprint pixel array: the pixels of the view at each
        time, or, with `group_tracks`, the pixels of each group projected
        from the track at its samples' times.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            elevation (float): The elevation (meters) at which project the footprint.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.
            group_tracks (Sequence[skyfield.positionlib.Geocentric] | None): The
                platform's track at the times of each pixel group's samples
                (the times of `orbit_track` offset by `get_pixel_time_offset`),
                in the order of the groups (from the right), or `None` to
                project every pixel at `orbit_track`.

        Returns:
            list[shapely.geometry.MultiPoint]: The instrument pixel array(s).
        """
        # the pixels of each track (a group's, if given), projected together in
        # parts of a limited number of rays (and so, of memory)
        size = self.cross_track_pixels
        if group_tracks is not None:
            size //= self.cross_track_pixel_groups
        number_times = max(np.size(orbit_track.t.tt), 1)
        step = max(_MAX_PROJECTED_RAYS // (number_times * self.along_track_pixels), 1)
        parts = []
        for start in range(0, self.cross_track_pixels, size):
            track = self._get_pixel_track(orbit_track, group_tracks, start)
            for first in range(start, start + size, step):
                last = min(first + step, start + size)
                pixels = [
                    (i, j)
                    for i in range(first, last)
                    for j in range(self.along_track_pixels)
                ]
                geos = self._project_pixels(track, pixels, elevation, ground_elevation)
                parts.append(np.reshape(geos, (3, len(pixels), -1)))
        # coordinates of each pixel at each time, with shape (times, pixels, 3)
        coordinates = np.transpose(np.concatenate(parts, axis=1))
        return list(shapely.multipoints(coordinates))

    def compute_pixel_footprints(
        self,
        orbit_track: Geocentric,
        shape: PixelShape = "elliptical",
        number_points: int | None = None,
        elevation: float = 0,
        ground_elevation: float = 0,
        group_tracks: Sequence[Geocentric] | None = None,
    ) -> list[list[Polygon | MultiPolygon]]:
        """
        Compute the footprint of each pixel: its instantaneous field of view
        (see `get_cross_track_instantaneous_field_of_view` and
        `get_along_track_instantaneous_field_of_view`) about its line of
        sight, projected onto the WGS 84 ellipsoid raised to an elevation
        (see `tatc.utils.compute_footprint` with `pixel_offset`), in the
        order of the pixels of `compute_footprint_pixel_array`, about whose
        centers they lie. The footprints of overlapping pixels (with positive
        oversampling) overlap, and those of pixels with gaps between them do
        not touch.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            shape (PixelShape): The shape of each pixel's instantaneous
                field of view: `elliptical` (as the beam of a scanning
                radiometer or a sounder's field of view) or `rectangular`
                (as a detector of an imager).
            number_points (int | None): The required number of polygon
                points to generate (see `tatc.utils.compute_footprint`).
            elevation (float): The elevation (meters) at which project the footprints.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.
            group_tracks (Sequence[skyfield.positionlib.Geocentric] | None): The
                platform's track at the times of each pixel group's samples
                (the times of `orbit_track` offset by `get_pixel_time_offset`),
                in the order of the groups (from the right), or `None` to
                project every pixel at `orbit_track`.

        Returns:
            list[list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]]:
                The footprints of the pixels at each time.
        """
        if shape not in ("elliptical", "rectangular"):
            raise ValueError(
                f"shape must be 'elliptical' or 'rectangular', not {shape!r}"
            )
        by_pixel = []
        for i in range(self.cross_track_pixels):
            track = self._get_pixel_track(orbit_track, group_tracks, i)
            roll_angle = self.get_roll_angle(track)
            pitch_angle = self.get_pitch_angle(track)
            by_pixel += [
                compute_footprint(
                    orbit_track=track,
                    cross_track_field_of_view=self.get_cross_track_instantaneous_field_of_view(),
                    along_track_field_of_view=self.get_along_track_instantaneous_field_of_view(),
                    roll_angle=roll_angle,
                    pitch_angle=pitch_angle,
                    is_rectangular=shape == "rectangular",
                    number_points=number_points,
                    elevation=elevation,
                    velocity_frame=self.velocity_frame,
                    nadir_reference=self.nadir_reference,
                    view_geometry=self.view_geometry,
                    ground_elevation=ground_elevation,
                    attitude=self._attitude,
                    yaw_angle=self.yaw_angle,
                    pixel_offset=self._get_pixel_offsets(i, j),
                )
                for j in range(self.along_track_pixels)
            ]
        return [list(footprints) for footprints in zip(*by_pixel)]
