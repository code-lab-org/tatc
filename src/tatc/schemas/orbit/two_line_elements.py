"""
Object schema for orbits defined by two line elements (TLE).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, Field, model_validator

from .base import _GeneralPerturbationsGetters
from .gp import GeneralPerturbationsOrbit


class TwoLineElements(_GeneralPerturbationsGetters, BaseModel):
    """
    Orbit defined by two line elements (TLE).
    """

    type: Literal["tle"] = Field(default="tle", description="Orbit type discriminator.")
    tle: tuple[str, str] = Field(
        ...,
        description="The two TLE lines.",
        examples=[
            (
                "1 25544U 98067A   21156.30527927  .00003432  00000-0  70541-4 0  9993",
                "2 25544  51.6455  41.4969 0003508  68.0432  78.3395 15.48957534286754",
            )
        ],
    )

    def get_altitude(self) -> float:
        """
        Gets the mean altitude (meters) above the WGS 84 mean radius.
        Alias for `get_mean_altitude()`, retained for backward
        compatibility with older scripts.

        Returns:
            float: the mean altitude
        """
        return self.get_mean_altitude()

    def get_catalog_number(self) -> int:
        """
        Gets the NORAD catalog number.

        Returns:
            int: the NORAD catalog number
        """
        return self.to_gp_orbit().get_catalog_number()

    def get_bstar(self) -> float:
        """
        Gets the starred ballistic coefficient.

        Returns:
            float: the starred ballistic coefficient
        """
        return self.to_gp_orbit().get_bstar()

    def get_mean_motion_dot(self) -> float:
        """
        Gets half the first derivative of mean motion (degrees/second^2), as
        the first line writes it.

        Returns:
            float: half the first derivative of mean motion
        """
        return self.to_gp_orbit().get_mean_motion_dot()

    def get_mean_motion_ddot(self) -> float:
        """
        Gets a sixth of the second derivative of mean motion
        (degrees/second^3), as the first line writes it.

        Returns:
            float: a sixth of the second derivative of mean motion
        """
        return self.to_gp_orbit().get_mean_motion_ddot()

    def get_derived_orbit(
        self, delta_mean_anomaly: float, delta_raan: float
    ) -> TwoLineElements:
        """
        Gets a derived orbit with perturbations to the mean anomaly and right
        ascension of ascending node.

        Args:
            delta_mean_anomaly (float):  Delta mean anomaly (degrees).
            delta_raan (float):  Delta right ascension of ascending node (degrees).

        Returns:
            TwoLineElements: the derived orbit
        """
        derived_element = (
            self.to_gp_orbit()
            .get_derived_orbit(delta_mean_anomaly, delta_raan)
            .elements[0]
        )
        return TwoLineElements(tle=derived_element.to_tle())

    def _compute_gp_orbit(self) -> GeneralPerturbationsOrbit:
        """
        Computes a general perturbations orbit representation of this
        orbit by parsing its TLE lines via SGP4.

        Returns:
            GeneralPerturbationsOrbit: the general perturbations orbit
        """
        return GeneralPerturbationsOrbit.from_tle(list(self.tle))

    @model_validator(mode="after")
    def _validate_tle(self) -> TwoLineElements:
        """
        Validates the TLE lines by parsing them, raising if they cannot
        be converted to a general perturbations orbit. Reuses
        `to_gp_orbit()` (rather than calling `_compute_gp_orbit()`
        directly) so the parsed result is cached, avoiding a redundant
        SGP4 fit the first time this orbit's gp orbit is requested.
        """
        self.to_gp_orbit()
        return self
