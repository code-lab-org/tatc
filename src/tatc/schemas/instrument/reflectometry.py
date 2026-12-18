"""
Object schemas for GNSS reflectometry receivers, which receive the signals of
navigation satellites reflected by the Earth's surface at specular points.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import ClassVar, Literal

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from .sounder import _Sounder


class GainPattern(BaseModel):
    """
    The gain of a receiving antenna tabulated in the directions of its
    satellite's body: by the angle off nadir (of the body's nadir axis, from 0
    to 180 degrees) and the azimuth (from the body's forward axis, along the
    velocity, toward its starboard axis, from 0 to 360 degrees), such as a
    measured pattern. The gain between the tabulated directions is
    interpolated linearly (around the azimuths), and is the antenna's
    `min_gain` where a value is missing (`NaN`) or outside the angles off
    nadir.
    """

    model_config = ConfigDict(extra="forbid")

    off_nadir: list[float] = Field(
        ...,
        min_length=2,
        description="The angles off nadir (degrees), increasing, from 0 to 180.",
    )
    azimuth: list[float] = Field(
        ...,
        min_length=2,
        description="The azimuths (degrees), increasing, from 0 to less than 360.",
    )
    gain: list[list[float | None]] = Field(
        ...,
        description="The gain (dBi) of each angle off nadir (rows) and azimuth "
        + "(columns), or `NaN` where unknown (`None`, or `null` in JSON, is read "
        + "as `NaN`).",
    )

    @field_validator("gain", mode="after")
    @classmethod
    def _read_missing(cls, value: list[list[float | None]]) -> list[list[float]]:
        # JSON writes NaN as null, which is read back as NaN
        return [[np.nan if x is None else x for x in row] for row in value]

    @model_validator(mode="after")
    def _check_grid(self) -> "GainPattern":
        off_nadir = np.asarray(self.off_nadir)
        azimuth = np.asarray(self.azimuth)
        if np.any(np.diff(off_nadir) <= 0) or off_nadir[0] < 0 or off_nadir[-1] > 180:
            raise ValueError("the angles off nadir increase from 0 to 180 degrees")
        if np.any(np.diff(azimuth) <= 0) or azimuth[0] < 0 or azimuth[-1] >= 360:
            raise ValueError("the azimuths increase from 0 to less than 360 degrees")
        if np.shape(self.gain) != (len(off_nadir), len(azimuth)):
            raise ValueError(
                "the gain has a row of each angle off nadir and a column of each "
                f"azimuth ({len(off_nadir)} by {len(azimuth)}), not "
                f"{np.shape(self.gain)}"
            )
        return self

    def get_gain(
        self, off_nadir: npt.ArrayLike, azimuth: npt.ArrayLike, missing: float
    ) -> npt.NDArray:
        """
        Gets the gain in directions of the body.

        Args:
            off_nadir (numpy.typing.ArrayLike): The angles off nadir (degrees).
            azimuth (numpy.typing.ArrayLike): The azimuths (degrees).
            missing (float): The gain (dBi) where the pattern has no value.

        Returns:
            numpy.typing.NDArray: The gains (dBi).
        """
        off_nadir = np.asarray(off_nadir, dtype=float)
        azimuth = np.asarray(azimuth, dtype=float) % 360
        rows = np.asarray(self.off_nadir, dtype=float)
        # the azimuths wrapped around, with the first repeated after the last
        columns = np.append(self.azimuth, self.azimuth[0] + 360.0)
        values = np.asarray(self.gain, dtype=float)
        values = np.concatenate([values, values[:, :1]], axis=1)
        azimuth = np.where(azimuth < columns[0], azimuth + 360, azimuth)
        row = np.clip(
            np.searchsorted(rows, off_nadir, side="right") - 1, 0, len(rows) - 2
        )
        column = np.clip(
            np.searchsorted(columns, azimuth, side="right") - 1, 0, len(columns) - 2
        )
        u = (off_nadir - rows[row]) / (rows[row + 1] - rows[row])
        v = (azimuth - columns[column]) / (columns[column + 1] - columns[column])
        corners = np.stack(
            [
                values[row, column],
                values[row, column + 1],
                values[row + 1, column],
                values[row + 1, column + 1],
            ]
        )
        weights = np.stack([(1 - u) * (1 - v), (1 - u) * v, u * (1 - v), u * v])
        known = np.isfinite(corners) & (weights > 0)
        # the weighted mean of the known corners (missing where none is)
        total = np.sum(np.where(known, weights, 0), axis=0)
        gain = np.sum(np.where(known, weights * np.nan_to_num(corners), 0), axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            gain = np.where(total > 0, gain / total, missing)
        outside = (off_nadir < rows[0]) | (off_nadir > rows[-1])
        return np.where(outside, missing, gain)


class ReceiverAntenna(BaseModel):
    """
    A receiving antenna of a GNSS reflectometry receiver, fixed in its
    satellite's body: a beam of a peak gain about a boresight, whose gain
    falls with the angle from the boresight as a parabola in decibels (3 dB
    below the peak at half the beamwidth) down to a minimum gain, or a gain
    tabulated in the body's directions (`pattern`).
    """

    model_config = ConfigDict(extra="forbid")

    name: str = Field(default="nadir", description="The antenna's name.")
    peak_gain: float = Field(default=13, description="The gain (dBi) at the boresight.")
    beamwidth: float = Field(
        default=60,
        gt=0,
        le=360,
        description="The full width (degrees) of the beam at half power (3 dB "
        + "below the peak).",
    )
    boresight_off_nadir: float = Field(
        default=0,
        ge=0,
        le=180,
        description="The angle (degrees) of the boresight off the body's nadir.",
    )
    boresight_azimuth: float = Field(
        default=0,
        ge=0,
        lt=360,
        description="The azimuth (degrees) of the boresight from the body's "
        + "forward axis (along the velocity) toward its starboard axis.",
    )
    min_gain: float = Field(
        default=-10,
        description="The least gain (dBi), such as of the sidelobes, and the gain "
        + "where a pattern has no value.",
    )
    pattern: GainPattern | None = Field(
        default=None,
        description="The gain tabulated in the body's directions, in place of "
        + "the beam (whose peak gain, beamwidth, and boresight are then unused).",
    )

    @model_validator(mode="after")
    def _check_gains(self) -> "ReceiverAntenna":
        if self.pattern is None and self.min_gain > self.peak_gain:
            raise ValueError("the minimum gain is at most the peak gain")
        return self

    def get_gain(self, off_nadir: npt.ArrayLike, azimuth: npt.ArrayLike) -> npt.NDArray:
        """
        Gets the gain in directions of the body.

        Args:
            off_nadir (numpy.typing.ArrayLike): The angles (degrees) off the
                body's nadir.
            azimuth (numpy.typing.ArrayLike): The azimuths (degrees) from the
                body's forward axis toward its starboard axis.

        Returns:
            numpy.typing.NDArray: The gains (dBi).
        """
        if self.pattern is not None:
            return self.pattern.get_gain(off_nadir, azimuth, self.min_gain)
        direction = _get_body_direction(off_nadir, azimuth)
        boresight = _get_body_direction(
            self.boresight_off_nadir, self.boresight_azimuth
        )
        angle = np.degrees(
            np.arccos(np.clip(np.einsum("i...,i...->...", direction, boresight), -1, 1))
        )
        return np.maximum(
            self.peak_gain - 12 * (angle / self.beamwidth) ** 2, self.min_gain
        )


def _get_body_direction(
    off_nadir: npt.ArrayLike, azimuth: npt.ArrayLike
) -> npt.NDArray:
    """
    Gets the unit vectors (shape (3, ...)) of directions of a body (forward,
    starboard, and nadir components) at angles off nadir and azimuths
    (degrees).
    """
    off_nadir = np.radians(off_nadir)
    azimuth = np.radians(azimuth)
    return np.array(
        [
            np.sin(off_nadir) * np.cos(azimuth),
            np.sin(off_nadir) * np.sin(azimuth),
            np.cos(off_nadir) * np.ones_like(azimuth),
        ]
    )


class ReflectometryReceiver(_Sounder):
    """
    GNSS reflectometry receiver, which receives the signals of navigation
    satellites (the transmitters of an analysis) reflected by the Earth's
    surface at their specular points (see `tatc.analysis.collect_reflections`).
    It tracks at most `max_reflections` reflections at once: those of the
    greatest range-corrected gain (its antennas' gain toward the specular
    point over the squares of the ranges from the specular point to the
    transmitter and to the receiver), as CYGNSS's receivers rank them. Its
    antennas are fixed in its satellite's body, whose axes are those of the
    satellite's attitude (`tatc.schemas.Attitude`, such as a roll, or an
    `tatc.schemas.AttitudeSchedule` of them) or, without one, of the inertial
    velocity (forward), the nadir, and the starboard side; give an attitude's
    `velocity_frame` as `inertial` for a roll from that frame, as an
    `tatc.schemas.Attitude` is by default in the Earth-fixed velocity frame.
    Only a satellite carries it.
    """

    _analysis: ClassVar[str] = "collect_reflections"

    type: Literal["reflectometry"] = Field(  # type: ignore[assignment]
        default="reflectometry", description="Instrument type discriminator."
    )
    constellations: list[str] = Field(
        default=[],
        description="The constellations of transmitters tracked (such as `gps` or "
        + "`galileo`, the identifiers of the catalog's navigation systems; see "
        + "`tatc.catalog.get_transmitters`). An analysis is given its "
        + "transmitters, so these do not affect it.",
        examples=[["gps", "galileo"]],
    )
    antennas: list[ReceiverAntenna] = Field(
        default_factory=lambda: [ReceiverAntenna()],
        min_length=1,
        description="The receiving antennas, of distinct names. A reflection is "
        + "received by the antenna of the greatest gain toward its specular point.",
    )
    max_reflections: int | None = Field(
        default=4,
        ge=1,
        description="The most reflections tracked at once (the receiver's "
        + "channels), or `None` for every reflection that the thresholds allow.",
    )
    min_range_corrected_gain: float = Field(
        default=0,
        ge=0,
        description="The least range-corrected gain of a reflection tracked: the "
        + "linear gain toward the specular point over the squares of its ranges "
        + "(meters) to the transmitter and to the receiver, times 10^27 (as "
        + "CYGNSS defines it).",
    )
    max_incidence_angle: float = Field(
        default=90,
        gt=0,
        le=90,
        description="The largest incidence angle (degrees, from the surface "
        + "normal) of a reflection tracked.",
    )

    @field_validator("antennas")
    @classmethod
    def _check_antenna_names(
        cls, antennas: list[ReceiverAntenna]
    ) -> list[ReceiverAntenna]:
        """
        Checks that the antennas' names are distinct.
        """
        names = [antenna.name for antenna in antennas]
        if len(set(names)) != len(names):
            raise ValueError(f"antenna names must be unique: {names}")
        return antennas

    def get_gain(
        self, off_nadir: npt.ArrayLike, azimuth: npt.ArrayLike
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Gets the gain of the antenna of the greatest gain in directions of the
        body.

        Args:
            off_nadir (numpy.typing.ArrayLike): The angles (degrees) off the
                body's nadir.
            azimuth (numpy.typing.ArrayLike): The azimuths (degrees) from the
                body's forward axis toward its starboard axis.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: The gains
                (dBi) and the indices of the antennas.
        """
        gains = np.stack(
            [antenna.get_gain(off_nadir, azimuth) for antenna in self.antennas]
        )
        index = np.argmax(gains, axis=0)
        return np.take_along_axis(gains, index[np.newaxis], axis=0)[0], index
