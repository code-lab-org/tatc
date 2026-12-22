"""
Object schemas for nadir-pointing instruments.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta
from typing import Any, Literal

import numpy as np
import numpy.typing as npt

from pydantic import BaseModel, ConfigDict, Field, PrivateAttr, model_validator
from shapely import MultiPolygon, Polygon
from skyfield.api import wgs84
from skyfield.positionlib import Geocentric
from skyfield.toposlib import GeographicPosition

from ..._core.frames import ViewFrame
from ...constants import de421
from ...utils.glint import compute_glint_angle
from ...utils.observation import (
    compute_min_elevation_angle,
    field_of_regard_to_swath_width,
    swath_width_to_field_of_regard,
)
from ...utils.projection import NadirReference
from ...utils.footprints import compute_footprint, compute_projected_ray_position
from ..resources import InstrumentPerformance, InstrumentResources


class Instrument(BaseModel):
    """
    Remote sensing instrument that can observe anywhere within a cone about
    nadir (its field of regard), under conditions such as a sunlit target.

    See `tatc.schemas.PointedInstrument` for the view of an instrument at a
    fixed angle and its pixels, and `tatc.schemas.ConicalInstrument` for
    conical scanners.

    Example:
        An imager with a swath of 185 km from an altitude of 705 km, which
        observes sunlit targets::

            from tatc.schemas import Instrument
            from tatc.utils import swath_width_to_field_of_regard

            instrument = Instrument(
                name="Imager",
                field_of_regard=swath_width_to_field_of_regard(705e3, 185e3),
                req_target_sunlit=True,
            )
    """

    # unknown fields are errors: a misspelled field must not silently fall back
    # to its default, which could change the results of an analysis
    model_config = ConfigDict(extra="forbid")

    type: Literal["instrument"] = Field(
        default="instrument", description="Instrument type discriminator."
    )
    name: str = Field(default="Default", description="Instrument name.")
    field_of_regard: float = Field(
        default=180,
        description="Angular field (degrees) of possible observations (with pointing).",
        gt=0,
        le=360,
        examples=[50],
    )
    min_access_time: timedelta = Field(
        default=timedelta(0),
        description="Minimum access (integration) time to record an observation.",
        examples=[timedelta(seconds=10)],
    )
    req_self_sunlit: bool | None = Field(
        default=None,
        description="Required instrument sunlit state for valid observation "
        + "(`True`: sunlit, `False`: eclipse, `None`: no requirement).",
    )
    req_target_sunlit: bool | None = Field(
        default=None,
        description="Required target sunlit state for valid observation "
        + "(`True`: sunlit, `False`: eclipse, `None`: no requirement). "
        + "Equivalent to a minimum (`True`) or maximum (`False`) target "
        + "solar elevation angle of 0 degrees.",
    )
    min_target_solar_elevation: float | None = Field(
        default=None,
        description="Minimum solar elevation angle (degrees) at the target "
        + "for valid observation (`None`: no requirement), for example to "
        + "require daylight imaging conditions.",
        ge=-90,
        le=90,
        examples=[10],
    )
    max_target_solar_elevation: float | None = Field(
        default=None,
        description="Maximum solar elevation angle (degrees) at the target "
        + "for valid observation (`None`: no requirement), for example to "
        + "require night-time imaging conditions.",
        ge=-90,
        le=90,
        examples=[-12],
    )
    min_target_glint_angle: float | None = Field(
        default=None,
        description="Minimum glint angle (degrees) at the target for valid "
        + "observation (`None`: no requirement): the angle between the "
        + "directions toward the satellite and of the Sun's specular "
        + "reflection (see `tatc.utils.compute_glint_angle`), for example to "
        + "avoid sun glint over water.",
        ge=0,
        le=180,
        examples=[25],
    )
    max_target_glint_angle: float | None = Field(
        default=None,
        description="Maximum glint angle (degrees) at the target for valid "
        + "observation (`None`: no requirement), for example to observe in "
        + "sun glint over water.",
        ge=0,
        le=180,
        examples=[10],
    )
    access_time_fixed: bool = Field(
        default=False, description="`True`, if access time is fixed to minimum value."
    )
    nadir_reference: NadirReference = Field(
        default=NadirReference.GEODETIC,
        description="Definition of the nadir direction from which the view "
        + "is rotated (`geodetic`: the WGS 84 ellipsoid normal; `geocentric`: "
        + "toward the Earth's center). The two differ by up to about 0.19 "
        + "degrees at middle latitudes.",
    )
    performance: InstrumentPerformance | None = Field(
        default=None,
        description="The nominal ground sample distance and signal-to-noise "
        + "ratio at a reference altitude, and their scaling with altitude, if "
        + "given. They do not affect which observations are made.",
    )
    resources: InstrumentResources | None = Field(
        default=None,
        description="The mass, power, and data rate, if given.",
    )
    # the attitude of the space system that carries this instrument (see
    # `bind_attitude`), from which its views are rotated
    _attitude: Any = PrivateAttr(default=None)

    @property
    def platform_attitude(self) -> Any:
        """
        The attitude of the space system that carries this instrument, from
        which its views are rotated (see `SpaceSystem.get_instrument`), or
        `None` for a body aligned with the nadir frame.
        """
        return self._attitude

    @property
    def view_frame(self) -> ViewFrame:
        """
        The frame from which this instrument's views are rotated: the
        definitions of its nadir and along-track directions, the attitude of
        the space system that carries it (see `platform_attitude`), and its yaw
        angle. Its `arguments` give the frame to the functions of views in
        `tatc.utils`, such as
        `compute_view_angles(orbit_track, target, **instrument.view_frame.arguments)`.
        """
        return ViewFrame(nadir_reference=self.nadir_reference, attitude=self._attitude)

    def bind_attitude(self, attitude: Any) -> "Instrument":
        """
        Gets a copy of this instrument carried by a space system with an
        attitude (see `tatc.schemas.Attitude` and
        `tatc.schemas.AttitudeSchedule`): its views (but not its field of
        regard, measured from nadir) are rotated from the body's axes.

        Args:
            attitude (Any): The attitude, or `None`.

        Returns:
            Instrument: the bound copy
        """
        bound = self.model_copy()
        bound._attitude = attitude  # pylint: disable=protected-access
        return bound

    def is_observing(self, orbit_track: Geocentric) -> npt.NDArray[np.bool_]:
        """
        Determines if the instrument observes at each time of an orbit track:
        outside the blind intervals of the attitude of the space system that
        carries it (see `tatc.schemas.Attitude.blind_intervals`), if any.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.

        Returns:
            numpy.typing.NDArray: Array of indicators: `True` if the instrument observes.
        """
        if self._attitude is None:
            return np.ones(np.size(orbit_track.t.tt), dtype=bool)  # type: ignore
        return np.reshape(self._attitude.is_observing(orbit_track), -1)

    @model_validator(mode="after")
    def check_target_solar_elevation_range(self) -> "Instrument":
        """
        Check that the minimum target solar elevation angle does not exceed
        the maximum.
        """
        if (
            self.min_target_solar_elevation is not None
            and self.max_target_solar_elevation is not None
            and self.min_target_solar_elevation > self.max_target_solar_elevation
        ):
            raise ValueError(
                "min_target_solar_elevation must not exceed max_target_solar_elevation"
            )
        if (
            self.min_target_glint_angle is not None
            and self.max_target_glint_angle is not None
            and self.min_target_glint_angle > self.max_target_glint_angle
        ):
            raise ValueError(
                "min_target_glint_angle must not exceed max_target_glint_angle"
            )
        return self

    def get_swath_width(self, height: float) -> float:
        """
        Gets the instrument swath width projected to the Earth's surface.

        Args:
            height (float): Height (meters) above surface of the observation.

        Returns:
            float: The observation diameter (meters).
        """
        return field_of_regard_to_swath_width(height, self.field_of_regard)

    def with_swath_width(
        self, height: float, swath_width: float, elevation: float = 0.0
    ) -> Instrument:
        """
        Gets a copy of the instrument whose field of regard spans a swath on
        the ground from a height (the inverse of `get_swath_width`, see
        `tatc.utils.swath_width_to_field_of_regard`), such as for satellites
        at different altitudes that observe swaths of the same width (see
        `SpaceSystem.with_swath_width`).

        Args:
            height (float): Height (meters) above the mean Earth radius.
            swath_width (float): The width (meters) of the swath.
            elevation (float): The elevation (meters) of the swath above the
                mean Earth radius (default 0).

        Returns:
            Instrument: The copy.

        Raises:
            TypeError: If the instrument is of a subclass (whose swath is not
                set by its field of regard alone).
            ValueError: If the swath is not positive or reaches beyond the
                horizon of the height.
        """
        if type(self) is not Instrument:  # pylint: disable=unidiomatic-typecheck
            raise TypeError(
                "the swath of a field of regard is that of an Instrument, not a "
                + f"{type(self).__name__} (instrument {self.name!r})"
            )
        horizon = float(field_of_regard_to_swath_width(height, 180, elevation))
        field_of_regard = float(
            swath_width_to_field_of_regard(height, swath_width, elevation)
        )
        if (
            not 0 < swath_width <= horizon
            or not np.isfinite(field_of_regard)
            or not 0 < field_of_regard <= 180
        ):
            raise ValueError(
                f"a swath of {swath_width} m is not observable from {height:.0f} m"
            )
        return self.model_copy(update={"field_of_regard": field_of_regard})

    def get_min_elevation_angle(self, height: float) -> float:
        """
        Get the minimum elevation angle required to observe a point.

        Args:
            height (float): Height (meters) above surface of the observation.

        Returns:
            float: The minimum elevation angle (degrees) for observation.
        """
        return compute_min_elevation_angle(height, self.field_of_regard)

    def compute_footprint(
        self,
        orbit_track: Geocentric,
        number_points: int | None = None,
        elevation: float = 0,
        ground_elevation: float = 0,
        max_range: float | None = None,
    ) -> list[Polygon | MultiPolygon]:
        """
        Compute the instanteous instrument footprint.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite position/velocity.
            number_points (int | None): The required number of polygon points to generate.
            elevation (float): The elevation (meters) at which project the footprint.
            ground_elevation (float): The elevation (meters) of the ground,
                which blocks rays toward an elevation above the instrument.
            max_range (float | None): The greatest horizontal distance (meters)
                of the footprint toward an elevation below the instrument (see
                `tatc.utils.compute_footprint`), or `None` for no limit.

        Returns:
            list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]: The instrument footprint(s).
        """
        return compute_footprint(
            orbit_track=orbit_track,
            cross_track_field_of_view=self.field_of_regard,
            along_track_field_of_view=self.field_of_regard,
            roll_angle=0,
            pitch_angle=0,
            is_rectangular=False,
            number_points=number_points,
            elevation=elevation,
            nadir_reference=self.nadir_reference,
            ground_elevation=ground_elevation,
            max_range=max_range,
        )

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
            roll_angle=0,
            pitch_angle=0,
            is_rectangular=False,
            angle=0,
            elevation=elevation,
            nadir_reference=self.nadir_reference,
            ground_elevation=ground_elevation,
        )

    def is_valid_observation(
        self, orbit_track: Geocentric, target: GeographicPosition | None = None
    ) -> npt.NDArray[np.bool_]:
        """Determines if an instrument can provide a valid observations: the
        instrument must observe (see `is_observing`), and the instrument's
        sunlit state and the target's sunlit state, solar elevation angle
        (without atmospheric refraction), and glint angle must satisfy any
        requirements.

        Args:
            orbit_track (skyfield.positionlib.Geocentric): orbit track position/velocity from Skyfield
            target (skyfield.toposlib.GeographicPosition): target position from Skyfield

        Returns:
            numpy.typing.NDArray: Array of indicators: `True` if instrument provides a valid observation.
        """
        if target is None:
            # support backwards compatibility
            target = wgs84.subpoint_of(orbit_track)
        is_valid = self.is_observing(orbit_track)
        if self.req_self_sunlit is not None:
            # compare requirement to satellite sunlit condition
            is_self_sunlit_valid = orbit_track.is_sunlit(de421) == self.req_self_sunlit
            is_valid = np.logical_and(is_valid, is_self_sunlit_valid)
        if (
            self.req_target_sunlit is not None
            or self.min_target_solar_elevation is not None
            or self.max_target_solar_elevation is not None
        ):
            # compute solar altitude angle at the target
            solar_alt = (
                (de421["earth"] + target)
                .at(orbit_track.t)
                .observe(de421["sun"])
                .apparent()
                .altaz()[0]
                .degrees
            )
            if self.req_target_sunlit is not None:
                # compare requirement to target sunlit conditions
                is_target_sunlit_valid = (solar_alt > 0) == self.req_target_sunlit
                is_valid = np.logical_and(is_valid, is_target_sunlit_valid)
            if self.min_target_solar_elevation is not None:
                is_valid = np.logical_and(
                    is_valid, solar_alt >= self.min_target_solar_elevation
                )
            if self.max_target_solar_elevation is not None:
                is_valid = np.logical_and(
                    is_valid, solar_alt <= self.max_target_solar_elevation
                )
        if (
            self.min_target_glint_angle is not None
            or self.max_target_glint_angle is not None
        ):
            glint_angle = compute_glint_angle(orbit_track, target)
            if self.min_target_glint_angle is not None:
                is_valid = np.logical_and(
                    is_valid, glint_angle >= self.min_target_glint_angle
                )
            if self.max_target_glint_angle is not None:
                is_valid = np.logical_and(
                    is_valid, glint_angle <= self.max_target_glint_angle
                )
        return is_valid
