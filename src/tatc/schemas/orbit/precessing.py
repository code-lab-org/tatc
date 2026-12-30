"""
Object schemas for precessing orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta
from typing import Literal

import numpy as np
from pydantic import Field, model_validator

from ._precession import SUN_RATE, get_first_order_cosine
from .base_local_time import LocalTimeOrbitBase


class PrecessingOrbit(LocalTimeOrbitBase):
    """
    Circular orbit whose plane precesses relative to the mean Sun, so that
    the local solar time of its equator crossings drifts through the day
    once every `local_time_period`: earlier (`local_time_drift="earlier"`,
    as of an orbit less inclined than a sun-synchronous one, such as a polar
    orbit, which drifts through the day once a year) or later (`"later"`, as
    of one more inclined). Its inclination is that for which the plane, as
    propagated by SGP4, precesses at the rate of the mean Sun less (or plus)
    a turn every period. The diurnal cycle is sampled at two local times of
    day, 12 hours apart, on the ascending and descending sides of the orbit,
    so a period of half a year samples it four times a year. A
    sun-synchronous orbit (see `SunSynchronousOrbit`) does not drift.
    """

    type: Literal["precessing"] = Field(
        default="precessing", description="Orbit type discriminator."
    )
    local_time_period: timedelta = Field(
        ...,
        description=(
            "The time for the local solar time of the equator crossings to "
            + "drift through 24 hours."
        ),
        gt=timedelta(0),
    )
    local_time_drift: Literal["earlier", "later"] = Field(
        default="earlier",
        description="The direction in which the equator crossing time drifts.",
    )

    @model_validator(mode="after")
    def check_precession(self) -> "PrecessingOrbit":
        """
        Checks that some inclination precesses fast enough, by the
        first-order precession rate (see `get_inclination`).
        """
        if abs(get_first_order_cosine(self.get_semimajor_axis(), self.get_rate())) > 1:
            raise ValueError(
                f"a local time period of {self.local_time_period} drifting "
                + f"{self.local_time_drift} needs a faster precession than any "
                + f"circular orbit at {self.mean_altitude:.0f} m"
            )
        return self

    def get_rate(self) -> float:
        """
        Gets the precession rate of the orbit plane (radians/second, eastward
        positive): the rate of the mean Sun (a turn per tropical year), less
        a turn per `local_time_period` for a drift earlier, or plus one for
        a drift later.

        Returns:
            float: the precession rate
        """
        drift = 2 * np.pi / self.local_time_period.total_seconds()
        return SUN_RATE + (drift if self.local_time_drift == "later" else -drift)
