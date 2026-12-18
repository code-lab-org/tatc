"""
Object schemas for sunsynchronous orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Literal

from pydantic import AliasChoices, Field

from ... import constants
from ._precession import _SUN_RATE
from .base_local_time import LocalTimeOrbitBase


class SunSynchronousOrbit(LocalTimeOrbitBase):
    """
    Orbit defined by sun synchronous parameters: a circular orbit whose
    plane precesses at the rate of the mean Sun (360 degrees per tropical
    year), so that the local mean solar time of its equator crossings stays
    constant.
    """

    type: Literal["sso"] = Field(default="sso", description="Orbit type discriminator.")
    mean_altitude: float = Field(
        ...,
        description="Mean altitude (meters).",
        ge=0,
        lt=12352000 - constants.EARTH_MEAN_RADIUS,
        validation_alias=AliasChoices("mean_altitude", "altitude"),
    )

    def get_rate(self) -> float:
        """
        Gets the precession rate of the orbit plane (radians/second, eastward
        positive): the rate of the mean Sun (a turn per tropical year).

        Returns:
            float: the precession rate
        """
        return _SUN_RATE
