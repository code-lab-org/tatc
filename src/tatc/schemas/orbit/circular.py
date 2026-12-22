"""
Object schemas for circular orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Literal

from pydantic import Field

from .base_circular import CircularOrbitBase


class CircularOrbit(CircularOrbitBase):
    """
    Circular orbit, by its mean altitude, inclination, right ascension of
    ascending node, and true anomaly.

    Example:
        An orbit at an altitude of 500 km::

            from datetime import datetime, timezone

            from tatc.schemas import CircularOrbit

            orbit = CircularOrbit(
                mean_altitude=500e3,
                inclination=51.6,
                epoch=datetime(2026, 7, 1, tzinfo=timezone.utc),
            )
    """

    type: Literal["circular"] = Field(
        default="circular", description="Orbit type discriminator."
    )
    inclination: float = Field(
        default=0, description="Inclination (degrees).", ge=0, lt=180
    )
    right_ascension_ascending_node: float = Field(
        default=0,
        description="Right ascension of ascending node (degrees).",
        ge=0,
        lt=360,
    )

    def get_inclination(self) -> float:
        """
        Gets the inclination.

        Returns:
            float: the inclination (degrees)
        """
        return self.inclination

    def get_right_ascension_ascending_node(self) -> float:
        """
        Gets the right ascension of ascending node.

        Returns:
            float: the right ascension of ascending node (degrees)
        """
        return self.right_ascension_ascending_node
