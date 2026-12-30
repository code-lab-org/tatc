"""
Base object schemas for circular orbits defined by the local solar time of
their equator crossings.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import time
from numbers import Number
from typing import Annotated, Any

from pydantic import BeforeValidator, Field

from ..._core.cache import get_cached
from ._precession import (
    get_crossing_right_ascension,
    shift_crossing_time,
    solve_precession_inclination,
)
from .base_circular import CircularOrbitBase


def _check_time_of_day(value: Any) -> Any:
    """
    Checks that a time of day is not a number, which would be read as seconds
    of the day, although local times are usually written in hours.
    """
    if isinstance(value, Number):
        raise ValueError(
            f"the time of day {value} is a number, whose unit is unclear: give a "
            'time, such as datetime.time(10, 30) or "10:30"'
        )
    return value


TimeOfDay = Annotated[time, BeforeValidator(_check_time_of_day)]
"""A time of day, as a time or its text (such as `"10:30"`), not a number."""


class LocalTimeOrbitBase(CircularOrbitBase):  # pylint: disable=abstract-method
    """
    Base class for circular orbits whose planes precess relative to the
    mean Sun at a rate (see `get_rate`), defined by the local solar time of
    their equator crossings at the epoch. Its subclasses define the rate.
    """

    equator_crossing_time: TimeOfDay = Field(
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
            lambda: solve_precession_inclination(self.epoch, semimajor_axis, rate),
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
        return get_crossing_right_ascension(
            self.epoch, self.equator_crossing_time, self.equator_crossing_ascending
        )

    def _get_shifted_node(self, delta_raan: float) -> dict[str, Any]:
        """
        Gets the equator crossing time shifted by a change in the right
        ascension of ascending node: by an hour for every 15 degrees.
        """
        return {
            "equator_crossing_time": shift_crossing_time(
                self.equator_crossing_time, delta_raan
            )
        }
