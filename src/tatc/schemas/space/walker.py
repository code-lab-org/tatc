"""
Object schemas for Walker constellations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from enum import Enum
from typing import Literal

from pydantic import Field, model_validator

from ...utils.formatting import zero_pad
from ..orbit import AllOrbits
from .base_constellation import BaseConstellation
from .satellite import Satellite


class WalkerConfiguration(str, Enum):
    """
    Whether the orbit planes of a Walker constellation are spread over 360
    degrees of right ascension (`DELTA`) or 180 degrees (`STAR`).
    """

    DELTA = "delta"
    STAR = "star"


class WalkerDistribution(str, Enum):
    """
    Enumeration of the ways to distribute satellites among the planes of a
    Walker constellation if they do not divide evenly. `FILL` fills
    each plane before the next, so that the last planes may have fewer or none
    (5 satellites in 4 planes are 2 + 2 + 1 + 0). `SPREAD` has satellites in
    every plane, with one more in the first planes (2 + 1 + 1 + 1).
    """

    FILL = "fill"
    SPREAD = "spread"


class WalkerConstellation(BaseConstellation):
    """
    Constellation whose satellites are spread evenly over orbit planes (a
    Walker pattern).

    Example:
        Twelve satellites in three planes, whose members the analyses accept::

            from tatc.schemas import CircularOrbit, WalkerConstellation

            constellation = WalkerConstellation(
                name="Constellation",
                orbit=CircularOrbit(mean_altitude=700e3, inclination=60),
                number_satellites=12,
                number_planes=3,
                relative_spacing=1,
            )
            satellites = constellation.generate_members()
    """

    type: Literal["walker"] = Field(
        default="walker", description="Space system type discriminator."
    )
    configuration: WalkerConfiguration = Field(
        default=WalkerConfiguration.DELTA, description="Walker configuration."
    )
    orbit: AllOrbits = Field(..., description="Lead orbit for this constellation.")
    number_satellites: int = Field(
        default=1, description="Number of satellites in the constellation.", ge=1
    )
    number_planes: int = Field(
        default=1,
        description="The number of equally-spaced planes in a Walker Delta "
        + "constellation. Ranges from 1 to (number of satellites).",
        ge=1,
    )
    distribution: WalkerDistribution = Field(
        default=WalkerDistribution.FILL,
        description="Distribution of satellites among the planes if they do not "
        + "divide evenly: `fill` (default) fills each plane before the next, so "
        + "that the last planes may have fewer or none (5 satellites in 4 planes "
        + "are 2 + 2 + 1 + 0), and `spread` has satellites in every plane, with "
        + "one more in the first planes (2 + 1 + 1 + 1). Satellites "
        + "have the same spacing in every plane, with gaps in place of those "
        + "missing.",
    )
    relative_spacing: int = Field(
        default=0,
        description="Relative spacing of satellites between planes for a Walker Delta "
        + "constellation. Ranges from 0 for equal mean anomaly to "
        + "(number of planes) - 1. For example, `relative_spacing=1` "
        + "means the mean anomaly is shifted by `360/number_satellites` "
        + "between adjacent planes.",
        ge=0,
    )
    seam_spacing: float | None = Field(
        default=None,
        description="Difference in right ascension of ascending node (degrees) "
        + "across the seam of a Walker star constellation, where the ascending "
        + "sides of the last plane face the descending sides of the first plane "
        + "(180 degrees from its ascending node). The other adjacent planes are "
        + "spaced (180 - seam_spacing) / (number_planes - 1) degrees apart. "
        + "None (default) spaces all planes equally (180 / number_planes degrees, "
        + "including across the seam). Satellites moving in opposite directions "
        + "across the seam cover a narrower street than those in adjacent planes "
        + "moving in the same direction, so continuous coverage designs such as "
        + "Iridium's (six planes 31.6 degrees apart with a 22 degree seam) use a "
        + "narrower seam.",
        gt=0,
        lt=180,
    )

    @model_validator(mode="after")
    def seam_spacing_requires_star(self) -> WalkerConstellation:
        """
        Validates that the seam spacing is only set for a star configuration.
        """
        if (
            self.seam_spacing is not None
            and self.configuration != WalkerConfiguration.STAR
        ):
            raise ValueError("seam spacing requires a star configuration")
        return self

    @model_validator(mode="after")
    def number_planes_le_number_satellites(self) -> WalkerConstellation:
        """
        Validates the number of planes given the number of satellites.
        """
        if (
            self.number_planes is not None
            and self.number_satellites is not None
            and self.number_planes > self.number_satellites
        ):
            raise ValueError("number planes exceeds number satellites")
        return self

    @model_validator(mode="after")
    def relative_spacing_lt_number_planes(self) -> WalkerConstellation:
        """
        Validates the relative spacing given the number of planes.
        """
        if (
            self.relative_spacing is not None
            and self.number_planes is not None
            and self.relative_spacing >= self.number_planes
        ):
            raise ValueError("relative spacing exceeds number planes - 1")
        return self

    def get_satellites_per_plane(self) -> int:
        """
        Gets the (max) number of satellites per plane. If the satellites do
        not divide evenly among the planes, some have fewer (see
        `get_plane_sizes`).

        Returns:
            int: number of satellites per plane
        """
        return math.ceil(self.number_satellites / self.number_planes)

    def get_plane_sizes(self) -> list[int]:
        """
        Gets the number of satellites in each plane, following the
        `distribution` if they do not divide evenly among the planes.

        Returns:
            list[int]: number of satellites in each plane
        """
        if self.distribution == WalkerDistribution.FILL:
            most = self.get_satellites_per_plane()
            return [
                min(most, max(0, self.number_satellites - plane * most))
                for plane in range(self.number_planes)
            ]
        fewest, extra = divmod(self.number_satellites, self.number_planes)
        return [fewest + (plane < extra) for plane in range(self.number_planes)]

    def get_delta_mean_anomaly_within_planes(self) -> float:
        """
        Gets the difference in mean anomaly (decimal degrees) for adjacent
        member satellites within a single plane. Planes with fewer
        satellites have the same spacing, with gaps in place of the last.

        Returns:
            float: difference in mean anomaly
        """
        return 360 / self.get_satellites_per_plane()

    def get_delta_mean_anomaly_between_planes(self) -> float:
        """
        Gets the difference in mean anomaly (decimal degrees) for adjacent
        member satellites between adjacent planes.

        Returns:
            float: difference in mean anomaly
        """
        return 360 * self.relative_spacing / self.number_satellites

    def get_delta_raan_between_planes(self) -> float:
        """
        Gets the difference in right ascension of ascending node (decimal
        degrees) for adjacent planes of member satellites.

        Returns:
            float: difference in right ascension of ascending node
        """
        if self.configuration == WalkerConfiguration.DELTA:
            return 360 / self.number_planes
        if self.seam_spacing is None or self.number_planes == 1:
            return 180 / self.number_planes
        return (180 - self.seam_spacing) / (self.number_planes - 1)

    def get_seam_spacing(self) -> float:
        """
        Gets the difference in right ascension of ascending node (decimal
        degrees) across the seam, between the ascending sides of the last
        plane and the descending sides of the first plane. For a delta
        configuration, which has no seam, this is the spacing between
        adjacent planes.

        Returns:
            float: difference in right ascension of ascending node across the seam
        """
        if self.configuration == WalkerConfiguration.DELTA:
            return self.get_delta_raan_between_planes()
        return 180 - (self.number_planes - 1) * self.get_delta_raan_between_planes()

    def generate_members(self) -> list[Satellite]:
        """
        Generate space system member satellites.

        Returns:
            list[Satellite]: the member satellites
        """
        within_planes = self.get_delta_mean_anomaly_within_planes()
        between_planes = self.get_delta_mean_anomaly_between_planes()
        delta_raan = self.get_delta_raan_between_planes()
        slots = [
            (plane, index)
            for plane, size in enumerate(self.get_plane_sizes())
            for index in range(size)
        ]
        return [
            Satellite(
                name=zero_pad(self.name, self.number_satellites, i + 1),
                orbit=self.orbit.get_derived_orbit(
                    index * within_planes + plane * between_planes,
                    plane * delta_raan,
                ),
                **self._member_fields(),
            )
            for i, (plane, index) in enumerate(slots)
        ]
