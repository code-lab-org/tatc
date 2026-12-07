"""
Object schema for streets-of-coverage (SOC) constellations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from typing import Literal

from pydantic import Field, model_validator

from tatc.utils.formatting import zero_pad
from tatc.utils.observation import (
    compute_field_of_regard,
    field_of_regard_to_swath_width,
    compute_min_elevation_angle,
    swath_width_to_field_of_regard,
)

from ...constants import EARTH_EQUATORIAL_RADIUS, EARTH_MEAN_RADIUS
from ..orbit import CircularOrbit
from .base_constellation import BaseConstellation
from .satellite import Satellite
from .walker import WalkerConstellation

POLAR_INCLINATION_TOLERANCE = 10
"""Maximum difference (degrees) between a near-polar inclination and 90 degrees."""


def _spacing_of(separation: float, sin_i: float) -> float:
    """
    Gets the difference (degrees) of the right ascensions of circular orbit
    planes (of an inclination of sine `sin_i`) whose angle is `separation`
    (degrees).
    """
    return math.degrees(
        2 * math.asin(min(1, math.sin(math.radians(separation / 2)) / sin_i))
    )


def _span_of(street: float, sin_i: float) -> float:
    """
    Gets the difference (degrees) of the right ascensions of the first and
    last circular orbit planes (of an inclination of sine `sin_i`) whose
    counter-rotating sides are 2 `street` (degrees) apart across the seam.
    """
    return math.degrees(2 * math.asin(min(1, math.cos(math.radians(street)) / sin_i)))


def _closing_scale(gamma: float, c: float, number_planes: int, sin_i: float) -> float:
    """
    Gets the factor (at most 1) by which to scale the maximum angles between
    co-rotating planes (`gamma + c`) and across the seam (`2 c`) so that
    `number_planes` planes, equally spaced in right ascension, close the seam
    exactly: by bisection, as the span of the planes, less that which closes
    the seam, increases with the factor, which is at least that of a street
    just wide enough to cover the seam.
    """

    def excess(scale: float) -> float:
        return (number_planes - 1) * _spacing_of((gamma + c) * scale, sin_i) - _span_of(
            c * scale, sin_i
        )

    low, high = math.degrees(math.acos(min(1, sin_i))) / c, 1.0
    if excess(low) < 0:
        for _ in range(100):
            middle = (low + high) / 2
            low, high = (middle, high) if excess(middle) < 0 else (low, middle)
    return high


class SOCConstellation(BaseConstellation):
    """
    A constellation that arranges member satellites following the streets of coverage pattern.

    For inclined orbits, the satellites follow a Walker delta pattern based on Joshua F.
    Anderson, Michel-Alexandre Cardin, and Paul T. Grogan (2022). "Design and analysis
    of flexible multi-layer staged deployment for satellite mega-constellations under
    demand uncertainty" Acta Astronautica, vol. 198, pp. 179-193.
    doi: 10.1016/j.actaastro.2022.05.022, with footprint centers on the hexagonal
    lattice that covers a plane with the fewest circles (rather than the hexagonal
    lattice of touching circles, which leaves gaps between them).

    For near-polar orbits, the satellites follow the polar streets-of-coverage pattern
    of Lloyd Rider (1985). "Optimized polar orbit constellations for redundant earth
    coverage" Journal of the Astronautical Sciences, vol. 33, pp. 147-161, and John
    G. Adams and Lloyd Rider (1987). "Circular polar constellations providing continuous
    single or multiple coverage above a specified latitude" Journal of the Astronautical
    Sciences, vol. 35, pp. 155-192: planes spanning 180 degrees of right ascension,
    in which the ascending (co-rotating) sides of adjacent planes are farther apart than
    the ascending and descending (counter-rotating) sides of the first and last planes
    across the "seam". Planes of near-polar inclinations do not meet at the poles,
    which opens the seam and shifts the points at which co-rotating planes are
    farthest apart, both of which the design accounts for (see `get_polar_design`
    and `get_polar_phase_offset`).
    """

    type: Literal["soc"] = Field(
        default="soc", description="Space system type discriminator."
    )
    orbit: CircularOrbit = Field(
        ..., description="Reference circular orbit for this constellation."
    )
    swath_width: float | None = Field(
        None,
        description="Observation diameter (meters) at specified elevation, or "
        + "`None` for that of the minimum elevation angle.",
        gt=0,
    )
    min_elevation_angle: float | None = Field(
        None,
        description="Minimum elevation angle (degrees) at which the footprints "
        + "see the satellites (such as of the user terminals of a communications "
        + "constellation), from which the swath width follows at the mean "
        + "altitude, if not given.",
        ge=0,
        lt=90,
    )
    packing_distance: float = Field(
        ...,
        description="Relative distance between footprint centers (inclined orbits), "
        + "where 1 places the footprints on the hexagonal lattice that just "
        + "covers continuously, or relative footprint radius used as a coverage "
        + "margin (polar orbits). Smaller values add overlap as a coverage margin.",
        gt=0,
        le=1,
    )
    polar: bool | None = Field(
        default=None,
        description="True, to use the polar streets-of-coverage pattern; False, to "
        + "use the Walker delta pattern; None (default), to use the polar pattern "
        + "for near-polar orbits (inclination within "
        + f"{POLAR_INCLINATION_TOLERANCE} degrees of 90 degrees) whose footprints "
        + "can cover the seam (see get_polar_design).",
    )

    @model_validator(mode="after")
    def _swath_of_elevation(self) -> SOCConstellation:
        if self.swath_width is None and self.min_elevation_angle is None:
            raise ValueError("give either swath_width or min_elevation_angle")
        if self.min_elevation_angle is not None:
            altitude = self.orbit.mean_altitude
            swath_width = float(
                field_of_regard_to_swath_width(
                    altitude,
                    compute_field_of_regard(altitude, self.min_elevation_angle),
                )
            )
            # (both, as of a constellation written and read again, must agree)
            if self.swath_width is not None and abs(self.swath_width - swath_width) > 1:
                raise ValueError(
                    "give either swath_width or min_elevation_angle, not both"
                )
            self.swath_width = swath_width
        return self

    def is_polar(self) -> bool:
        """
        Checks whether this constellation follows the polar streets-of-coverage pattern:
        if not given (`polar`), for inclinations within `POLAR_INCLINATION_TOLERANCE`
        of 90 degrees whose footprints can cover the seam (see `get_polar_design`).

        Returns:
            bool: True, if the polar pattern is used.
        """
        if self.polar is not None:
            return self.polar
        if abs(self.orbit.get_inclination() - 90) > POLAR_INCLINATION_TOLERANCE:
            return False
        try:
            self.get_polar_design()
        except ValueError:
            return False  # the footprints cannot cover the seam
        return True

    def get_footprint_angle(self) -> float:
        """
        Gets the Earth central angle (degrees) of the footprint radius
        [Eqs. (19)-(20) in Anderson et al. (2022)].

        Returns:
            float: the footprint Earth central angle
        """
        # minimum elevation angle (degrees)
        e = compute_min_elevation_angle(
            altitude=self.orbit.mean_altitude,
            field_of_regard=swath_width_to_field_of_regard(
                altitude=self.orbit.mean_altitude, swath_width=self.swath_width
            ),
        )
        # nadir angle (degrees) [Eq. (19) in Anderson et al. (2022)]
        eta = math.degrees(
            math.asin(
                (EARTH_MEAN_RADIUS / (EARTH_MEAN_RADIUS + self.orbit.mean_altitude))
                * math.cos(math.radians(e))
            )
        )
        # earth central angle [Eq. (20) in Anderson et al. (2022)]
        return 90 - e - eta

    def get_equatorial_footprint_angle(self) -> float:
        """
        Gets the Earth central angle (degrees) of the footprint radius over the
        equator, where a circular orbit is lowest above the ellipsoid (by the
        difference of the equatorial and mean radii, about 7 km): of the field of
        regard that gives the swath width at the mean altitude, over a sphere of
        the equatorial radius. It is smaller than the footprint angle (see
        `get_footprint_angle`), by about 0.4 degrees for a minimum elevation
        angle near 8 degrees at 780 km.

        Returns:
            float: the footprint Earth central angle over the equator
        """
        # nadir angle (radians) of the edge of the field of regard
        eta = math.radians(
            swath_width_to_field_of_regard(
                altitude=self.orbit.mean_altitude, swath_width=self.swath_width
            )
            / 2
        )
        radius = self.orbit.get_semimajor_axis()
        # cosine of the elevation angle at the edge of the footprint
        cos_e = radius * math.sin(eta) / EARTH_EQUATORIAL_RADIUS
        if cos_e >= 1:  # the field of regard reaches beyond the horizon
            return math.degrees(math.acos(EARTH_EQUATORIAL_RADIUS / radius))
        return 90 - math.degrees(eta) - math.degrees(math.acos(cos_e))

    def get_polar_design(self) -> tuple[int, int, float, float]:
        """
        Gets the polar streets-of-coverage design for continuous single coverage
        with the fewest satellites (Adams and Rider, 1987). With S satellites per
        plane, footprints of Earth central angle gamma over the equator (see
        `get_equatorial_footprint_angle`; the streets are farthest apart at the
        equator, where the footprints on the ellipsoid are smallest), reduced by
        the packing distance as a coverage margin, overlap along each plane in a street of
        half width c, where cos(c) = cos(gamma) / cos(180 / S). Adjacent
        co-rotating planes may be up to gamma + c apart and the counter-rotating
        planes across the seam up to 2c apart, so that P polar planes span 180
        degrees of right ascension if (P - 1) (gamma + c) + 2 c >= 180.

        Planes of a near-polar inclination i do not meet at the poles: the
        angle between planes whose right ascensions differ by d is theta, where
        sin(theta / 2) = sin(i) sin(d / 2), so that the seam between planes
        whose right ascensions differ by up to 180 degrees opens at least
        2 |i - 90| degrees somewhere along it, and is only covered if
        c > |i - 90|. Both maxima are scaled down equally (by a factor of at
        most 1) so that the planes, spaced equally in right ascension, close
        the seam exactly; for polar orbits, the planes span 180 degrees.

        Returns:
            tuple[int, int, float, float]: the number of satellites per plane,
                the number of planes, the spacing (degrees) between the right
                ascensions of co-rotating planes, and the angle (degrees)
                between the counter-rotating planes across the seam.

        Raises:
            ValueError: if the footprint is too small to cover the seam at
                the orbit's inclination (or at all).
        """
        gamma = self.get_equatorial_footprint_angle() * self.packing_distance
        if gamma <= 0:
            raise ValueError("Footprint too small for a streets-of-coverage design.")
        sin_i = math.sin(math.radians(self.orbit.get_inclination()))
        tilt = math.degrees(math.acos(min(1, sin_i)))  # |i - 90|
        best, best_satellites = None, math.inf
        # the fewest satellites per plane whose footprints overlap
        min_satellites_per_plane = math.floor(180 / gamma) + 1
        for satellites_per_plane in range(
            min_satellites_per_plane, 3 * min_satellites_per_plane + 1
        ):
            # street half width (degrees)
            c = math.degrees(
                math.acos(
                    math.cos(math.radians(gamma))
                    / math.cos(math.pi / satellites_per_plane)
                )
            )
            if c <= tilt:
                continue  # the street cannot cover the seam
            number_planes = 1 + math.ceil(
                _span_of(c, sin_i) / _spacing_of(gamma + c, sin_i) - 1e-9
            )
            if satellites_per_plane * number_planes < best_satellites:
                best_satellites = satellites_per_plane * number_planes
                scale = _closing_scale(gamma, c, number_planes, sin_i)
                best = (
                    satellites_per_plane,
                    number_planes,
                    _spacing_of((gamma + c) * scale, sin_i),
                    2 * c * scale,
                )
        if best is None:
            raise ValueError(
                "Footprint too small for a streets-of-coverage design that covers "
                + f"the seam at an inclination {tilt:.3g} degrees from polar."
            )
        return best

    def get_satellites_per_plane(self) -> int:
        """
        Gets the number of satellites per plane.

        Returns:
            int: the number of satellites per plane
        """
        if self.is_polar():
            return self.get_polar_design()[0]
        walker = self.generate_walker()
        return walker.number_satellites // walker.number_planes

    def get_number_planes(self) -> int:
        """
        Gets the number of planes.

        Returns:
            int: the number of planes
        """
        if self.is_polar():
            return self.get_polar_design()[1]
        return self.generate_walker().number_planes

    def generate_walker(self) -> WalkerConstellation:
        """
        Generate a WalkerConstellation fitting the Streets of Coverage description
        for inclined orbits (the Walker delta pattern). Polar streets-of-coverage
        designs, whose planes are unequally spaced, are not Walker constellations.

        Returns:
            WalkerConstellation: the member satellites following the Walker pattern.
        """
        if self.is_polar():
            raise ValueError(
                "A polar streets-of-coverage design is not a Walker constellation; "
                + "use generate_members() or set polar=False."
            )
        # satellite footprint radius (m) [Eq. (21) in Anderson et al. (2022)]
        r_foot = EARTH_MEAN_RADIUS * math.sin(math.radians(self.get_footprint_angle()))

        # distance between adjacent footprint centers (m) [cf. Eq. (23) in Anderson
        # et al. (2022)], on the hexagonal covering lattice: footprints overlap
        # along each plane, leaving no gaps with the footprints of adjacent planes
        # (Eq. (23) spaced footprints by their diameter, so that they only touched)
        d_f = math.sqrt(3) * r_foot * self.packing_distance

        # distance between adjacent planes (m) [cf. Eq. (24) in Anderson et al. (2022)]
        d_p = 1.5 * r_foot * self.packing_distance

        # angle (radians) between footprint centers [Eq. (25) in Anderson et al. (2022)]
        gamma_f = 2 * math.asin((0.5 * d_f) / (EARTH_MEAN_RADIUS))

        # number of satellites per plane [Eq. (26) in Anderson et al. (2022)]
        satellites_per_plane = math.ceil((2 * math.pi) / gamma_f)

        # angle (radians) between adjacent planes [Eq. (27) in Anderson et al. (2022)]
        gamma_p = 2 * math.asin((0.5 * d_p) / (EARTH_MEAN_RADIUS))

        # number of planes [Eq. (28) in Anderson et al. (2022)]
        number_planes = math.ceil((2 * math.pi) / gamma_p)

        number_satellites = satellites_per_plane * number_planes

        return WalkerConstellation(
            name=self.name,
            orbit=self.orbit,
            instruments=self.instruments,
            attitude=self.attitude,
            resources=self.resources,
            communications=self.communications,
            number_satellites=number_satellites,
            number_planes=number_planes,
            # offset adjacent planes by half a within-plane satellite
            # spacing, so the d_p row spacing (derived above for the
            # hexagonal covering lattice) actually yields a staggered
            # hexagonal layout rather than a plain rectangular grid of planes
            relative_spacing=number_planes // 2,
        )

    def get_polar_phase_offset(self) -> float:
        """
        Gets the difference (degrees) of the arguments of latitude of the
        satellites of adjacent co-rotating planes of the polar pattern: half
        the in-plane spacing, so that each plane's satellites fill the gaps
        between the footprints of its neighbors. For near-polar inclinations,
        the planes are farthest apart at points of arguments of latitude that
        differ by 2 atan(-cos(i) tan(d / 2)), for right ascensions that differ
        by d (rather than at their ascending nodes, as for polar orbits), which
        is added to the offset.

        Returns:
            float: the phase offset (degrees) between adjacent planes
        """
        satellites_per_plane, _, spacing, _ = self.get_polar_design()
        inclination = math.radians(self.orbit.get_inclination())
        farthest = 2 * math.degrees(
            math.atan(-math.cos(inclination) * math.tan(math.radians(spacing / 2)))
        )
        return 180 / satellites_per_plane + farthest

    def generate_members(self) -> list[Satellite]:
        """
        Generate member satellites for this streets-of-coverage constellation.
        In the polar pattern, adjacent co-rotating planes are offset by half the
        in-plane spacing (see `get_polar_phase_offset`), so that each plane's
        satellites fill the gaps between the footprints of its neighbors.

        Returns:
            list[Satellite]: the member satellites
        """
        if not self.is_polar():
            return self.generate_walker().generate_members()
        satellites_per_plane, number_planes, spacing, _ = self.get_polar_design()
        offset = self.get_polar_phase_offset()
        number_satellites = satellites_per_plane * number_planes
        return [
            Satellite(
                name=zero_pad(self.name, number_satellites, i + 1),
                orbit=self.orbit.get_derived_orbit(
                    (
                        (i % satellites_per_plane) * 360 / satellites_per_plane
                        + (i // satellites_per_plane) * offset
                    )
                    % 360,
                    (i // satellites_per_plane) * spacing,
                ),
                **self._member_fields(),
            )
            for i in range(number_satellites)
        ]
