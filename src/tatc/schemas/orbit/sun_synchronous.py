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
    Sun-synchronous orbit, by its mean altitude and the local time at which
    it crosses the equator: a circular orbit whose
    plane precesses at the rate of the mean Sun (360 degrees per tropical
    year), so that the local mean solar time of its equator crossings stays
    constant.

    Example:
        An orbit that crosses the equator southward at 10:30 local time::

            from datetime import datetime, time, timezone

            from tatc.schemas import SunSynchronousOrbit

            orbit = SunSynchronousOrbit(
                mean_altitude=705e3,
                equator_crossing_time=time(10, 30),
                equator_crossing_ascending=False,
                epoch=datetime(2026, 7, 1, tzinfo=timezone.utc),
            )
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
