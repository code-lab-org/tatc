"""
Object schemas for satellite orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta
from typing import Literal

from pydantic import Field

from .base_molniya_tundra import MolniyaTundraOrbitBase


class TundraOrbit(MolniyaTundraOrbitBase):
    """
    Elliptical orbit with a period of a day, which dwells over one region at
    high latitudes (a Tundra orbit).
    """

    type: Literal["tundra"] = Field(
        default="tundra", description="Orbit type discriminator."
    )

    def get_orbit_period(self) -> timedelta:
        """
        Gets the orbit period, for which the ground track repeats once daily and corrected for Earth's J2 oblateness
        perturbation to the true rate of mean anomaly advance.

        Returns:
            timedelta: the orbit period
        """
        return self._compute_repeat_orbit_period(1)
