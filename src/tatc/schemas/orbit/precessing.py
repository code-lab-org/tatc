"""
Object schemas for precessing orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import time, timedelta
from typing import Literal

import numpy as np
from pydantic import AliasChoices, Field, model_validator

from ... import utils
from ..._core.cache import get_cached
from .base_circular import CircularOrbitBase
from ._precession import (
    _SUN_RATE,
    _crossing_right_ascension,
    _first_order_cosine,
    _shift_crossing_time,
    _solve_precession_inclination,
)


class PrecessingOrbit(CircularOrbitBase):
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
    mean_altitude: float = Field(
        ...,
        description="Mean altitude (meters).",
        ge=0,
        validation_alias=AliasChoices("mean_altitude", "altitude"),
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
    equator_crossing_time: time = Field(
        ..., description="Equator crossing time (local solar time) at the epoch."
    )
    equator_crossing_ascending: bool = Field(
        default=True,
        description="True, if the equator crossing time is ascending (south-to-north).",
    )

    @model_validator(mode="after")
    def check_precession(self) -> "PrecessingOrbit":
        """
        Checks that some inclination precesses fast enough, by the
        first-order precession rate (see `get_inclination`).
        """
        if abs(_first_order_cosine(self.get_semimajor_axis(), self.get_rate())) > 1:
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
        return _SUN_RATE + (drift if self.local_time_drift == "later" else -drift)

    def get_inclination(self) -> float:
        """
        Gets the inclination (decimal degrees) for which the orbit plane, as
        propagated by SGP4, precesses at its rate (see `get_rate`): starting
        from the first-order (J2) estimate, the inclination is refined with
        SGP4's secular precession rate of the ascending node (which includes
        the Earth's J2 and J4 oblateness terms) for the orbit's general
        perturbations elements. The result is cached.

        Returns:
            float: the inclination
        """
        semimajor_axis = self.get_semimajor_axis()
        rate = self.get_rate()
        return get_cached(
            self,
            "precession_inclination",
            (semimajor_axis, rate),
            lambda: _solve_precession_inclination(self.epoch, semimajor_axis, rate),
        )

    def get_right_ascension_ascending_node(self) -> float:
        """
        Gets the right ascension of ascending node (decimal degrees) from
        the equator crossing time at the epoch, as for a
        `SunSynchronousOrbit` (see its `get_right_ascension_ascending_node`).

        Returns:
            float: the right ascension
        """
        return _crossing_right_ascension(
            self.epoch, self.equator_crossing_time, self.equator_crossing_ascending
        )

    def get_derived_orbit(
        self, delta_mean_anomaly: float, delta_raan: float
    ) -> PrecessingOrbit:
        """
        Gets a derived orbit with perturbations to the mean anomaly and right
        ascension of ascending node.

        Args:
            delta_mean_anomaly (float):  Delta mean anomaly (degrees).
            delta_raan (float):  Delta right ascension of ascending node (degrees).

        Returns:
            PrecessingOrbit: the derived orbit
        """
        true_anomaly = utils.orbital.mean_anomaly_to_true_anomaly(
            np.mod(self.get_mean_anomaly() + delta_mean_anomaly, 360)
        )
        return self.model_copy(
            update={
                "equator_crossing_time": _shift_crossing_time(
                    self.equator_crossing_time, delta_raan
                ),
                "true_anomaly": true_anomaly,
            }
        )
