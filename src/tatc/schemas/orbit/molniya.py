"""
Object schemas for Molniya orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta
from typing import Literal

from pydantic import Field

from .base_molniya_tundra import MolniyaTundraOrbitBase


class MolniyaOrbit(MolniyaTundraOrbitBase):
    """
    Highly elliptical orbit with a period of half a day, which dwells over
    high latitudes (a Molniya orbit).
    """

    type: Literal["molniya"] = Field(
        default="molniya", description="Orbit type discriminator."
    )

    def get_orbit_period(self) -> timedelta:
        """
        Gets the orbit period, for which the ground track repeats twice daily and corrected for the Earth's oblateness
        (see `_compute_repeat_orbit_period`).

        Returns:
            timedelta: the orbit period
        """
        return self._compute_repeat_orbit_period(2)
