"""
Object schemas for fixed surface platforms.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime

import numpy as np
import shapely
from pydantic import Field, model_validator
from shapely.geometry import MultiPolygon, Polygon
from skyfield.positionlib import Geocentric

from ...utils.footprints import compute_static_track
from ...utils._rays import compute_horizon_region
from ..._core.time import to_time
from ..instrument import (
    AllInstruments,
    InSituInstrument,
    Instrument,
    _check_platform_instruments,
)
from .point import Point
from .terrain import TerrainMask


class SurfacePlatform(Point):
    """
    Platform fixed above the Earth's surface (e.g. a tower or a tethered
    balloon) in the WGS 84 coordinate system, hosting one or more
    instruments. Unlike a satellite, the platform does not move in the
    Earth-fixed frame, so the views of its instruments, and the footprints
    they project, are static.

    Instruments are oriented as on a satellite whose direction of motion is
    the platform's `heading`: a view at zero roll and pitch looks straight
    down (nadir), a positive roll angle looks to the left of the heading,
    a positive pitch angle looks toward the heading, and a roll angle of 180
    degrees looks straight up (zenith). A generic `Instrument` observes a
    cone about nadir; a `PointedInstrument` observes a view rotated from
    nadir by fixed roll and pitch angles, for example looking up at a
    target above the instruments (such as clouds).
    """

    name: str = Field(..., description="Platform name.", examples=["tower 1"])
    elevation: float = Field(
        default=0,
        description="Elevation (meters) of the ground below the platform above "
        + "the WGS 84 ellipsoid: a height above mean sea level plus the geoid "
        + "height (see `tatc.utils.compute_geoid_height`).",
    )
    height: float = Field(
        ...,
        description="Height (meters) of the instruments above the ground, for "
        + "example the height of a tower or the altitude of a tethered balloon "
        + "above its tether point.",
        gt=0,
        examples=[30],
    )
    heading: float = Field(
        default=0,
        description="Azimuth (decimal degrees, clockwise from north) of the "
        + "platform's forward (along-track) direction, which orients the views "
        + "of its instruments.",
        ge=0,
        lt=360,
    )
    instruments: list[AllInstruments] = Field(
        default=[Instrument()],
        min_length=1,
        description="List of hosted instruments (`Instrument`, "
        + "`PointedInstrument`, or `InSituInstrument`).",
    )
    terrain_mask: TerrainMask | None = Field(
        default=None,
        description="Optional azimuthal terrain blockage mask as seen from the "
        + "instruments (e.g. from "
        + "`tatc.preprocess.compute_terrain_mask_for_platform`), which, with "
        + "the horizon of the ground, blocks views toward a target above the "
        + "instruments (see `compute_visible_region`). It does not apply to "
        + "targets below the instruments.",
    )
    max_range: float | None = Field(
        default=None,
        gt=0,
        description="Optional greatest horizontal distance (meters) from the "
        + "platform at which its instruments observe (such as that within which "
        + "a camera's images resolve their targets): footprints are clipped to a "
        + "geodesic disk of this radius about the platform, at the target "
        + "elevation, pixels beyond it are omitted, and the footprints of "
        + "others are clipped to it (see `compute_range_region`). Without it, "
        + "views that miss the ground extend to the horizon.",
    )

    @model_validator(mode="after")
    def check_instruments(self) -> SurfacePlatform:
        """
        Checks that each instrument's view is defined for a fixed platform:
        not a `ConicalInstrument` (whose footprint is swept by motion along
        track), and without roll or pitch angle profiles (which vary with an
        orbit's argument of latitude) or an inertial velocity frame (aligned
        with an orbit plane).
        """
        _check_platform_instruments(
            self.instruments,
            "a surface platform",
            "heading",
            allow_conical=False,
            allow_in_situ=True,
        )
        return self

    def get_altitude(self) -> float:
        """
        Gets the elevation of the instruments: the ground elevation plus the
        platform height.

        Returns:
            float: the elevation (meters) above the WGS 84 ellipsoid
        """
        return self.elevation + self.height

    def compute_visible_region(
        self, elevation: float, number_azimuths: int = 360
    ) -> Polygon | MultiPolygon:
        """
        Computes the region at a target elevation above the instruments that
        is visible over the horizon: bounded at each azimuth by the lowest
        line of sight that clears both the terrain mask (if any) and the
        horizon of the ground, projected to the target elevation. Footprints
        toward a target above the instruments are clipped to this region
        (see `tatc.analysis.collect_surface_track`).

        Args:
            elevation (float): The target elevation (meters) above the WGS 84
                ellipsoid, above the instruments.
            number_azimuths (int): The number of evenly spaced azimuths at
                which to sample the region (in addition to those of the
                terrain mask).

        Returns:
            shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The
                visible region.
        """
        if elevation <= self.get_altitude():
            raise ValueError(
                f"target elevation ({elevation} m) must be above the "
                f"instruments of platform {self.name!r} ({self.get_altitude()} m)"
            )
        azimuths = np.linspace(0, 360, number_azimuths, endpoint=False)
        if self.terrain_mask is None:
            # below the horizon of the ground at every azimuth
            angles = np.full(len(azimuths), -89.0)
        else:
            azimuths = np.union1d(azimuths, self.terrain_mask.azimuth)
            angles = self.terrain_mask.get_min_elevation_angles(azimuths)
        return compute_horizon_region(
            self.longitude,
            self.latitude,
            self.get_altitude(),
            elevation,
            self.elevation,
            azimuths,
            angles,
        )

    def compute_range_region(self, elevation: float) -> Polygon | MultiPolygon | None:
        """
        Computes the region within the platform's `max_range`: a geodesic disk
        of that radius about the platform, at a target elevation.

        Args:
            elevation (float): The elevation (meters) above the WGS 84
                ellipsoid of the target.

        Returns:
            shapely.geometry.Polygon | shapely.geometry.MultiPolygon | None: The
                region (longitudes and latitudes), or `None` without a
                `max_range`.
        """
        if self.max_range is None:
            return None
        disk = InSituInstrument(radius=self.max_range).compute_footprint(
            self.get_track(), elevation=elevation
        )[0]
        return shapely.force_2d(disk)

    def get_instrument(self, index: int = 0) -> Instrument:
        """
        Gets an instrument carried by this platform, whose views are rotated
        from the axes of the platform (see `get_track`), as
        `tatc.schemas.Satellite.get_instrument` and
        `tatc.schemas.Aircraft.get_instrument` get those of a satellite and
        an aircraft.

        Args:
            index (int): The index of the instrument.

        Returns:
            Instrument: the instrument
        """
        return self.instruments[index]

    def get_track(self, times: datetime | list[datetime] | None = None) -> Geocentric:
        """
        Gets the static track of the platform's instruments (see
        `tatc.utils.compute_static_track`), from which they project their
        views as from a satellite's orbit track.

        Args:
            times (datetime.datetime | list[datetime.datetime] | None): The
                time(s). The views and footprints do not depend on time; times
                are needed only to evaluate time-varying conditions (such as
                the sunlit conditions of `Instrument.is_valid_observation`).
                Defaults to 2020-01-01 00:00:00 UTC.

        Returns:
            skyfield.positionlib.Geocentric: The position/velocity.
        """
        return compute_static_track(
            self.longitude,
            self.latitude,
            self.get_altitude(),
            self.heading,
            None if times is None else to_time(times),
        )
