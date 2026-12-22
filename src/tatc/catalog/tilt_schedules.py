"""
Schema of the tilt schedules of catalog configurations: attitudes that change by
day, as PACE's tilt does.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copy
import functools
from datetime import date, datetime, time, timedelta, timezone
from typing import Any

import numpy as np
from pydantic import Field, model_validator

from .._core.time import check_aware
from ..schemas import Attitude, AttitudeSchedule
from ..schemas.orbit import AllOrbits
from ..utils import (
    VelocityFrame,
    compute_ascending_argument_of_latitude,
    compute_subsolar_latitude,
)
from ._base import CatalogModel, check_provenance
from .specifications import Provenance


@functools.lru_cache(maxsize=4096)
def _get_noon_subsolar_latitude(day: date) -> float:
    """
    Gets the subsolar latitude (degrees) at noon (UTC) of a day.
    """
    return compute_subsolar_latitude(
        datetime.combine(day, time(12), tzinfo=timezone.utc)
    )


class TiltSchedule(CatalogModel):
    """
    A pitch of the body that changes between aft and fore twice an orbit, on a
    schedule that depends on the day, as OCI's tilt does to avoid sun glint. After
    the ascending node, the pitch changes from aft to fore where the satellite's
    geodetic latitude reaches the subsolar latitude at noon (UTC) of the day plus an
    offset that alternates with the parity of the day of the year (UTC); it changes
    back at a fixed argument of latitude. Each change is linear over an arc of the
    orbit, within an interval in which the instruments do not observe.
    """

    fore_pitch_angle: float = Field(
        ..., ge=-90, le=90, description="The pitch angle (degrees) of the fore tilt."
    )
    aft_pitch_angle: float = Field(
        ..., ge=-90, le=90, description="The pitch angle (degrees) of the aft tilt."
    )
    odd_day_offset: float = Field(
        ...,
        ge=-45,
        le=45,
        description="On days of odd day of the year, the latitude (degrees) of the "
        + "change to fore, from the subsolar latitude.",
    )
    even_day_offset: float = Field(
        ...,
        ge=-45,
        le=45,
        description="On days of even day of the year, the latitude (degrees) of the "
        + "change to fore, from the subsolar latitude.",
    )
    transition: float = Field(
        ...,
        gt=0,
        lt=90,
        description="The arc of argument of latitude (degrees) over which each "
        + "change is linear.",
    )
    return_argument_of_latitude: float = Field(
        ...,
        ge=90,
        le=270,
        description="The argument of latitude (degrees) of the middle of the "
        + "change back to aft.",
    )
    blind_before: float = Field(
        ...,
        ge=0,
        le=600,
        description="The time (seconds) before the middle of each change from "
        + "which the instruments do not observe.",
    )
    blind_after: float = Field(
        ...,
        ge=0,
        le=600,
        description="The time (seconds) after the middle of each change at which "
        + "the instruments observe again.",
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value."
    )

    @model_validator(mode="after")
    def _check_provenance(self) -> "TiltSchedule":
        check_provenance(set(type(self).model_fields) - {"provenance"}, self.provenance)
        return self

    def get_switch_latitude(self, day: date) -> float:
        """
        Gets the geodetic latitude (degrees) at which the pitch changes from aft to
        fore on a day.

        Args:
            day (datetime.date): The day (UTC).

        Returns:
            float: The latitude (degrees).
        """
        offset = (
            self.odd_day_offset
            if day.timetuple().tm_yday % 2 == 1
            else self.even_day_offset
        )
        return _get_noon_subsolar_latitude(day) + offset

    def get_pitch_angle_profile(
        self, day: date, orbit: AllOrbits
    ) -> list[tuple[float, float]]:
        """
        Gets the pitch angle profile of a day, as (argument of latitude, pitch angle)
        pairs.

        Args:
            day (datetime.date): The day (UTC).
            orbit (AllOrbits): The orbit.

        Returns:
            list[tuple[float, float]]: The profile.
        """
        switch = self._get_switch_argument_of_latitude(day, orbit)
        half = self.transition / 2
        back = self.return_argument_of_latitude
        return sorted(
            (float(np.mod(argument, 360)), angle)
            for argument, angle in (
                (switch - half, self.aft_pitch_angle),
                (switch + half, self.fore_pitch_angle),
                (back - half, self.fore_pitch_angle),
                (back + half, self.aft_pitch_angle),
            )
        )

    def get_blind_intervals(
        self, day: date, orbit: AllOrbits
    ) -> list[tuple[float, float]] | None:
        """
        Gets the intervals of argument of latitude (degrees) of a day in which the
        instruments do not observe, around each change, at the orbit's mean rate.

        Args:
            day (datetime.date): The day (UTC).
            orbit (AllOrbits): The orbit.

        Returns:
            list[tuple[float, float]] | None: The (start, end) pairs, or `None` if
                the instruments always observe.
        """
        if self.blind_before + self.blind_after == 0:
            return None
        rate = 360 / orbit.get_orbit_period().total_seconds()
        return sorted(
            (
                float(np.mod(middle - self.blind_before * rate, 360)),
                float(np.mod(middle + self.blind_after * rate, 360)),
            )
            for middle in (
                self._get_switch_argument_of_latitude(day, orbit),
                self.return_argument_of_latitude,
            )
        )

    def _get_switch_argument_of_latitude(self, day: date, orbit: AllOrbits) -> float:
        """
        Gets the argument of latitude (degrees) of the middle of the change from aft
        to fore on a day.
        """
        return compute_ascending_argument_of_latitude(
            self.get_switch_latitude(day),
            orbit.get_mean_altitude(),
            orbit.get_inclination(),
        )

    def build_schedule(
        self,
        orbit: AllOrbits,
        start: datetime,
        end: datetime,
        velocity_frame: VelocityFrame,
        attitude: dict[str, Any],
    ) -> AttitudeSchedule:
        """
        Builds a schedule of attitudes, one for each day (UTC) from the start to the
        end of an analysis.

        Args:
            orbit (AllOrbits): The orbit.
            start (datetime.datetime): The start of the analysis (timezone-aware).
            end (datetime.datetime): The end of the analysis (timezone-aware).
            velocity_frame (VelocityFrame): The velocity frame of the attitude.
            attitude (dict[str, Any]): Other fields of the attitude.

        Returns:
            AttitudeSchedule: The schedule.

        Raises:
            ValueError: If the start or end is not timezone-aware, or the end
                precedes the start.
        """
        check_aware("start", start)
        check_aware("end", end)
        first, last = (t.astimezone(timezone.utc).date() for t in (start, end))
        if end < start:
            raise ValueError("the end of the analysis precedes its start")
        days = [first + timedelta(days=i) for i in range((last - first).days + 1)]
        return AttitudeSchedule.from_attitudes(
            [datetime.combine(day, time(0), tzinfo=timezone.utc) for day in days],
            [
                Attitude(
                    velocity_frame=velocity_frame,
                    pitch_angle_profile=self.get_pitch_angle_profile(day, orbit),
                    blind_intervals=self.get_blind_intervals(day, orbit),
                    **copy.deepcopy(attitude),
                )
                for day in days
            ],
        )
