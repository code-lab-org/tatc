"""
Base object schemas for circular orbits defined by the local solar time of
their equator crossings.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import time

import numpy as np
from pydantic import Field

from ... import utils
from ..._core.cache import get_cached
from ._precession import (
    _crossing_right_ascension,
    _shift_crossing_time,
    _solve_precession_inclination,
)
from .base_circular import CircularOrbitBase


class LocalTimeOrbitBase(CircularOrbitBase):  # pylint: disable=abstract-method
    """
    Base class for circular orbits whose planes precess relative to the
    mean Sun at a rate (see `get_rate`), defined by the local solar time of
    their equator crossings at the epoch. Its subclasses define the rate.
    """

    equator_crossing_time: time = Field(
        ..., description="Equator crossing time (local solar time) at the epoch."
    )
    equator_crossing_ascending: bool = Field(
        default=True,
        description="True, if the equator crossing time is ascending (south-to-north).",
    )

    def get_rate(self) -> float:
        """
        Gets the precession rate of the orbit plane (radians/second,
        eastward positive).

        Returns:
            float: the precession rate
        """
        raise NotImplementedError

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
        Gets the right ascension of ascending node (decimal degrees): the
        right ascension at which the ascending node's local mean solar time,
        at the epoch, equals the equator crossing time (or, for a descending
        equator crossing time, the time 12 hours later). Local mean solar
        time at a longitude is the universal time plus the longitude (15
        degrees per hour), so the node's longitude at the epoch is 15 degrees
        per hour of the difference between its local time and the universal
        time, and its right ascension adds the Greenwich mean sidereal time
        (consistent with the frame of the general perturbations elements).

        Returns:
            float: the right ascension of ascending node
        """
        return _crossing_right_ascension(
            self.epoch, self.equator_crossing_time, self.equator_crossing_ascending
        )

    def get_derived_orbit(
        self, delta_mean_anomaly: float, delta_raan: float
    ) -> LocalTimeOrbitBase:
        """
        Gets a derived orbit (of the same kind) with perturbations to the
        mean anomaly and right ascension of ascending node, which shifts the
        equator crossing time by an hour for every 15 degrees.

        Args:
            delta_mean_anomaly (float):  Delta mean anomaly (degrees).
            delta_raan (float):  Delta right ascension of ascending node (degrees).

        Returns:
            LocalTimeOrbitBase: the derived orbit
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
