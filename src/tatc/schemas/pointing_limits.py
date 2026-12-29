"""
Object schemas for the limits to the pointing of spacecraft: the angles to
which they may turn their bodies to view targets, and at which they may view
them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, model_validator


class PointingLimits(BaseModel):
    """
    The limits to the pointing of an agile spacecraft at a target, within
    the field of regard of its instrument (a cone about nadir): the roll and
    pitch angles of its body, the side to which it looks, and the incidence
    angle of its view at the target. Each limit applies throughout an image.

    The roll and pitch angles are those that point the view's center at the
    target, first by the roll angle about the direction of motion (positive
    left) and then by the pitch angle about the rolled cross-track axis
    (positive forward), see `tatc.utils.compute_view_angles`. The incidence
    angle is that at the target between its vertical and the direction to
    the satellite.

    A side-looking synthetic aperture radar images neither beneath it nor
    far ahead or behind: `PointingLimits(max_pitch=2, min_incidence=20,
    max_incidence=45)` images to either side, near broadside. An optical
    imager may take images of a limited obliqueness (`max_incidence`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    min_roll: float = Field(
        0.0,
        ge=0,
        lt=90,
        description="The minimum roll angle (degrees), to either side.",
    )
    max_roll: float | None = Field(
        None,
        gt=0,
        le=90,
        description="The maximum roll angle (degrees), to either side, or `None` "
        + "for no limit.",
    )
    max_pitch: float | None = Field(
        None,
        gt=0,
        le=90,
        description="The maximum pitch angle (degrees), forward or backward, or "
        + "`None` for no limit.",
    )
    min_incidence: float = Field(
        0.0,
        ge=0,
        lt=90,
        description="The minimum incidence angle (degrees) at the target.",
    )
    max_incidence: float | None = Field(
        None,
        gt=0,
        le=90,
        description="The maximum incidence angle (degrees) at the target, or "
        + "`None` for no limit.",
    )
    side: Literal["either", "left", "right"] = Field(
        "either",
        description="The side of the direction of motion to which the spacecraft "
        + "looks.",
    )

    @model_validator(mode="after")
    def _validate_ranges(self) -> PointingLimits:
        """
        Validates that each minimum is less than its maximum.
        """
        for name in ("roll", "incidence"):
            least, most = getattr(self, f"min_{name}"), getattr(self, f"max_{name}")
            if most is not None and least >= most:
                raise ValueError(
                    f"min_{name} ({least:g}) must be less than max_{name} ({most:g})"
                )
        return self

    def compute_margins(
        self, roll: npt.ArrayLike, pitch: npt.ArrayLike, incidence: npt.ArrayLike
    ) -> npt.NDArray:
        """
        Computes the margins (degrees) of views to each limit: how far their
        angles are within it, negative beyond it.

        Args:
            roll (numpy.typing.ArrayLike): The roll angles (degrees, positive
                left).
            pitch (numpy.typing.ArrayLike): The pitch angles (degrees).
            incidence (numpy.typing.ArrayLike): The incidence angles (degrees).

        Returns:
            numpy.typing.NDArray: The margins, a row for each limit that is
            given (or two, one for each direction, for a maximum angle in
            either) and a column for each view.
        """
        roll, pitch, incidence = np.broadcast_arrays(
            *(
                np.atleast_1d(np.asarray(v, dtype=float))
                for v in (roll, pitch, incidence)
            )
        )
        turn = {"either": np.abs(roll), "left": roll, "right": -roll}[self.side]
        margins = []
        if self.min_roll > 0 or self.side != "either":
            margins.append(turn - self.min_roll)
        # a margin in each direction, rather than of the absolute angle, varies
        # as smoothly as the angle does where it changes sign
        if self.max_roll is not None:
            turns = [roll, -roll] if self.side == "either" else [turn]
            margins.extend(self.max_roll - angle for angle in turns)
        if self.max_pitch is not None:
            margins.extend([self.max_pitch - pitch, self.max_pitch + pitch])
        if self.min_incidence > 0:
            margins.append(incidence - self.min_incidence)
        if self.max_incidence is not None:
            margins.append(self.max_incidence - incidence)
        return np.array(margins).reshape(len(margins), len(roll))
