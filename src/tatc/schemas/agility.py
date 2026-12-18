"""
Object schemas for the agility of spacecraft: how quickly they turn to point
their instruments at targets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, model_validator


class Agility(BaseModel):
    """
    The agility of a spacecraft: the time it takes to turn (slew) its body
    through an angle and settle before it observes, by its rates or by a
    table of slew times.

    With rates, a slew with a maximum acceleration accelerates to the maximum
    rate, coasts, and decelerates (a trapezoidal profile of rate), or, if too
    short to reach the maximum rate, accelerates and decelerates (a
    triangular profile): it takes `2 * sqrt(angle / acceleration)` for angles
    up to `rate ** 2 / acceleration`, and otherwise `angle / rate + rate /
    acceleration`. Without one, a slew turns at the maximum rate throughout
    (`angle / rate`). With a table of slew times (as in many studies of the
    scheduling of agile satellites), a slew takes the time interpolated in
    the table. The settle time is added to either.

    The angle of a slew is that between the attitudes, turning about the
    axis between them (`eigenaxis`), or the sum of the changes of the roll,
    pitch, and yaw angles, turning about each axis in turn (`axes`), a
    conservative measure of the same slew common in studies of scheduling.

    Agile small satellites of Earth observation turn at about 1 to 4 degrees
    per second; large agile imagers, with control moment gyroscopes, at up
    to 4 or more, with accelerations of about 0.5 to 2 degrees per second
    squared and settle times of a few seconds. A common table in studies of
    scheduling (that of EOS-Bench, Yin et al., 2026, arXiv:2604.25782, after
    Liu et al., 2017, Computers & Operations Research 86, 41-53) takes 11.66
    seconds for slews of up to 10 degrees, then turns at 1.5, 2, 2.5, and 3
    degrees per second beyond 10, 30, 60, and 90 degrees, measured by axes:
    `slew_times=[(10, 11.66), (30, 25), (60, 40), (90, 52), (180, 82)]`.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    max_rate: float | None = Field(
        None,
        gt=0,
        description="The maximum rate (degrees per second) of a slew, or `None` "
        + "for a table of slew times.",
    )
    max_acceleration: float | None = Field(
        None,
        gt=0,
        description="The maximum acceleration (degrees per second squared) of a "
        + "slew, or `None` to turn at the maximum rate throughout.",
    )
    slew_times: tuple[tuple[float, float], ...] | None = Field(
        None,
        description="A table of the times (seconds) to slew through angles "
        + "(degrees), as pairs of angle and time in order of angle, without a "
        + "maximum rate: interpolated linearly between angles, the first time "
        + "below the first angle, and extended beyond the last angle at the "
        + "slope of the last two.",
    )
    slew_angle: Literal["eigenaxis", "axes"] = Field(
        "eigenaxis",
        description="The angle of a slew: that between the attitudes "
        + "(`eigenaxis`), or the sum of the changes of the roll, pitch, and yaw "
        + "angles (`axes`).",
    )
    settle_time: float = Field(
        0.0,
        ge=0,
        description="The time (seconds) to settle after a slew before observing.",
    )

    @model_validator(mode="after")
    def _validate_slews(self) -> Agility:
        """
        Validates that a slew has either a maximum rate (and optionally an
        acceleration) or a table of slew times, and that the table's angles
        increase and its times are not negative and do not decrease.
        """
        if (self.max_rate is None) == (self.slew_times is None):
            raise ValueError("give either a maximum rate or a table of slew times")
        if self.slew_times is not None:
            if self.max_acceleration is not None:
                raise ValueError("a table of slew times takes no maximum acceleration")
            if len(self.slew_times) < 2:
                raise ValueError("a table of slew times needs at least two angles")
            angles, times = np.array(self.slew_times, dtype=float).T
            if angles[0] < 0 or np.any(np.diff(angles) <= 0):
                raise ValueError(
                    "the angles of a table of slew times must not be negative "
                    + "and must increase"
                )
            if times[0] < 0 or np.any(np.diff(times) < 0):
                raise ValueError(
                    "the times of a table of slew times must not be negative "
                    + "or decrease"
                )
        return self

    def get_slew_time(self, angle: float | npt.ArrayLike) -> float | npt.NDArray:
        """
        Gets the time to slew through an angle and settle (see `Agility`).
        No slew (an angle of zero) takes no time, not even to settle.

        Args:
            angle (float | numpy.typing.ArrayLike): The angle(s) (degrees).

        Returns:
            float | numpy.typing.NDArray: The time(s) (seconds).

        Raises:
            ValueError: If an angle is negative.
        """
        angle = np.asarray(angle, dtype=float)
        if np.any(angle < 0):
            raise ValueError("slew angles must not be negative")
        if self.slew_times is not None:
            angles, times = np.array(self.slew_times, dtype=float).T
            slope = (times[-1] - times[-2]) / (angles[-1] - angles[-2])
            turn = np.where(
                angle > angles[-1],
                times[-1] + slope * (angle - angles[-1]),
                np.interp(angle, angles, times),
            )
        elif self.max_acceleration is None:
            turn = angle / self.max_rate
        else:
            rate, acceleration = self.max_rate, self.max_acceleration
            turn = np.where(
                angle <= rate**2 / acceleration,
                2 * np.sqrt(angle / acceleration),
                angle / rate + rate / acceleration,
            )
        time = np.where(angle > 0, turn + self.settle_time, 0.0)
        return float(time) if np.ndim(time) == 0 else time
