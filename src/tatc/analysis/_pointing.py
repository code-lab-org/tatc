"""
The pointing of agile satellites at targets (see `tatc.analysis.tasking`):
the directions and angles of their views, and the angles of slews between
them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import timedelta

import numpy as np
import numpy.typing as npt
import pandas as pd
from skyfield.api import wgs84

from ..schemas.agility import Agility
from ..schemas.instrument import Instrument
from ..schemas.space import Satellite
from ..utils.projection import compute_view_angles
from .._core.time import to_time


def _get_direction(roll: npt.ArrayLike, pitch: npt.ArrayLike) -> npt.NDArray:
    """
    Gets the unit vector of a view's center in the nadir frame (along-track,
    cross-track, nadir) of its roll and pitch angles (degrees, see
    `tatc.utils.compute_view_angles`): rolled about the along-track axis, then
    pitched about the rolled cross-track axis.
    """
    r, p = np.radians(roll), np.radians(pitch)
    return np.stack([np.sin(p), -np.sin(r) * np.cos(p), np.cos(r) * np.cos(p)], axis=-1)


def compute_off_nadir(roll: npt.ArrayLike, pitch: npt.ArrayLike) -> npt.NDArray:
    """
    Computes the angles (degrees) from nadir of the centers of views of roll
    and pitch angles (degrees, see `_get_direction`).
    """
    cosine = np.cos(np.radians(roll)) * np.cos(np.radians(pitch))
    return np.degrees(np.arccos(np.clip(cosine, -1, 1)))


NADIR = np.array([0.0, 0.0, 1.0])
"""The direction of nadir in the nadir frame."""


def _get_angle(first: npt.NDArray, second: npt.NDArray) -> float:
    """
    Gets the angle (degrees) between two unit vectors.
    """
    return float(np.degrees(np.arccos(np.clip(np.dot(first, second), -1, 1))))


@dataclass(frozen=True)
class _View:
    """
    The pointing of a view at a time: the direction of its center in the
    nadir frame, and the roll, pitch, and yaw angles (degrees) of the body.
    """

    direction: npt.NDArray
    angles: npt.NDArray

    @property
    def off_nadir(self) -> float:
        """float: The angle (degrees) of the view's center from nadir."""
        return _get_angle(NADIR, self.direction)


NADIR_VIEW = _View(NADIR, np.zeros(3))
"""The view at nadir, without roll, pitch, or yaw."""


def _get_slew_angle(agility: Agility, before: _View, after: _View) -> float:
    """
    Gets the angle (degrees) of a slew between views, as the agility measures
    it: between their directions (`eigenaxis`), or the sum of the changes of
    their roll, pitch, and yaw angles (`axes`).
    """
    if agility.slew_angle == "axes":
        return float(np.abs(after.angles - before.angles).sum())
    return _get_angle(before.direction, after.direction)


class _Pointing:
    """
    The pointing of a satellite's instrument at a target over a period:
    the roll, pitch, and yaw angles of the body that point its view at the
    target, sampled over the period and interpolated between (and held
    beyond the samples), and the elevation angle of the satellite seen from
    the target (90 degrees, if the angles are given).
    """

    def __init__(
        self,
        satellite: Satellite,
        instrument: Instrument,
        target,
        start: pd.Timestamp,
        end: pd.Timestamp,
        step: timedelta,
    ):
        count = max(2, int(np.ceil((end - start) / step)) + 1)
        times = pd.date_range(start, end, periods=count)
        track = satellite.get_track(to_time(times.to_pydatetime()))
        position = wgs84.latlon(target.y, target.x, target.z if target.has_z else 0)
        roll, pitch = compute_view_angles(
            track, position, nadir_reference=instrument.nadir_reference
        )
        self._set(start, (times - start).total_seconds(), roll, pitch, None)
        self.elevation = (track - position.at(track.t)).altaz()[0].degrees

    @classmethod
    def from_samples(
        cls,
        start: pd.Timestamp,
        step: timedelta,
        roll: npt.ArrayLike,
        pitch: npt.ArrayLike,
        yaw: npt.ArrayLike | None = None,
    ) -> _Pointing:
        """
        Gets the pointing of given angles (degrees), sampled at a step from
        the start of a period.
        """
        pointing = cls.__new__(cls)
        roll = np.atleast_1d(np.asarray(roll, dtype=float))
        seconds = np.arange(len(roll)) * step.total_seconds()
        pointing._set(start, seconds, roll, pitch, yaw)
        return pointing

    def _set(self, start, seconds, roll, pitch, yaw) -> None:
        self.start = start
        self.seconds = np.asarray(seconds, dtype=float)
        self.roll = np.atleast_1d(np.asarray(roll, dtype=float))
        self.pitch = np.atleast_1d(np.asarray(pitch, dtype=float))
        self.yaw = (
            np.zeros_like(self.roll)
            if yaw is None
            else np.atleast_1d(np.asarray(yaw, dtype=float))
        )
        self.elevation = np.full_like(self.roll, 90.0)
        if not len(self.seconds) == len(self.roll) == len(self.pitch) == len(self.yaw):
            raise ValueError(
                "the roll, pitch, and yaw angles of an opportunity must have "
                + "as many samples"
            )

    def at(self, time: pd.Timestamp) -> tuple[float, float]:
        """
        Gets the roll and pitch angles (degrees) at a time.
        """
        second = (time - self.start).total_seconds()
        return (
            float(np.interp(second, self.seconds, self.roll)),
            float(np.interp(second, self.seconds, self.pitch)),
        )

    def view(self, time: pd.Timestamp) -> _View:
        """
        Gets the view at a time.
        """
        roll, pitch = self.at(time)
        second = (time - self.start).total_seconds()
        yaw = float(np.interp(second, self.seconds, self.yaw))
        return _View(_get_direction(roll, pitch), np.array([roll, pitch, yaw]))

    def get_off_nadir(self, seconds: npt.ArrayLike) -> npt.NDArray:
        """
        Gets the angles (degrees) of the view's center from nadir at times
        (seconds from the start of the period).
        """
        return compute_off_nadir(
            np.interp(seconds, self.seconds, self.roll),
            np.interp(seconds, self.seconds, self.pitch),
        )

    def is_within(
        self, reach: float, seconds: npt.ArrayLike, tolerance: float
    ) -> npt.NDArray:
        """
        Gets whether the target is within a reach (degrees from nadir) and
        above the horizon at times (seconds from the start of the period), to
        a tolerance (degrees). The angle from nadir alone does not tell, as
        it is small again toward a target on the other side of the Earth.
        """
        elevation = np.interp(seconds, self.seconds, self.elevation)
        return (self.get_off_nadir(seconds) <= reach + tolerance) & (
            elevation >= -tolerance
        )

    def get_slew_angles(
        self, agility: Agility, other: _View, seconds: npt.NDArray
    ) -> npt.NDArray:
        """
        Gets the angles (degrees) of slews between a view and those of the
        target at times (seconds from the start of the period), as the
        agility measures them (see `_get_slew_angle`).
        """
        roll = np.interp(seconds, self.seconds, self.roll)
        pitch = np.interp(seconds, self.seconds, self.pitch)
        if agility.slew_angle == "axes":
            yaw = np.interp(seconds, self.seconds, self.yaw)
            angles = np.stack([roll, pitch, yaw], axis=-1)
            return np.abs(angles - other.angles).sum(axis=-1)
        cosine = _get_direction(roll, pitch) @ other.direction
        return np.degrees(np.arccos(np.clip(cosine, -1, 1)))
