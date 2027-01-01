"""
Passes of near-circular orbits over a place: when the plane of an orbit passes
over it, and where along the orbit a satellite must then be.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from datetime import datetime
from typing import NamedTuple

import numpy as np
import numpy.typing as npt

from .._core.time import to_time
from ..constants import (
    EARTH_EQUATORIAL_RADIUS,
    EARTH_FLATTENING,
    EARTH_MEAN_RADIUS,
    EARTH_ROTATION_RATE,
)
from ..schemas import GroundStation, Point
from .eclipses import get_sun_directions

_STEP = 1.0
"""The most change of the longitude (degrees) between the samples of a window."""


class Window(NamedTuple):
    """
    A window in which the plane of an orbit passes over a place, sampled from its
    start to its end.
    """

    seconds: npt.NDArray
    """The times (seconds)."""
    latitudes: npt.NDArray
    """The argument of latitude (degrees, unwrapped) at which a satellite of the
    orbit is nearest to the place, at each time."""


@dataclass(frozen=True)
class Ground:
    """
    A place on the ground, to be passed by satellites at an altitude within a
    distance.
    """

    latitude: float
    """The geocentric latitude (degrees) of a satellite above the place."""
    longitude: float
    """The longitude (degrees)."""
    reach: float
    """The greatest angle (degrees) at the center of the Earth between the place and
    the plane of an orbit that passes over it."""

    @classmethod
    def at(
        cls, place: Point | GroundStation, altitude: float, swath_width: float
    ) -> "Ground":
        """Gets a place passed at an altitude within half a swath width (meters)."""
        if swath_width <= 0:
            raise ValueError("the swath width must be positive")
        latitude = math.radians(place.latitude)
        squared = EARTH_FLATTENING * (2 - EARTH_FLATTENING)
        radius = EARTH_EQUATORIAL_RADIUS / math.sqrt(
            1 - squared * math.sin(latitude) ** 2
        )
        return cls(
            latitude=math.degrees(
                math.atan2(
                    (radius * (1 - squared) + altitude) * math.sin(latitude),
                    (radius + altitude) * math.cos(latitude),
                )
            ),
            longitude=place.longitude,
            reach=min(math.degrees(swath_width / 2 / EARTH_MEAN_RADIUS), 90.0),
        )

    def get_right_ascension(self, time: datetime) -> float:
        """Gets the right ascension (degrees) of the place at a time."""
        return float(to_time(time).gmst) * 15 + self.longitude

    def get_offset(self, inclination: float, angle: npt.ArrayLike) -> npt.NDArray:
        """
        Gets the angle (degrees) of the place from the plane of an orbit, by its
        right ascension from the ascending node (degrees).
        """
        i, d = math.radians(inclination), math.radians(self.latitude)
        sine = math.cos(i) * math.sin(d) - math.sin(i) * math.cos(d) * np.sin(
            np.radians(angle)
        )
        return np.degrees(np.arcsin(np.clip(sine, -1, 1)))

    def get_argument_of_latitude(
        self, inclination: float, angle: npt.ArrayLike
    ) -> npt.NDArray:
        """
        Gets the argument of latitude (degrees) at which an orbit is nearest to the
        place, by its right ascension from the ascending node (degrees).
        """
        i, d, a = math.radians(inclination), math.radians(self.latitude), angle
        return np.degrees(
            np.arctan2(
                math.cos(i) * math.cos(d) * np.sin(np.radians(a))
                + math.sin(i) * math.sin(d),
                math.cos(d) * np.cos(np.radians(a)),
            )
        )

    def get_angles(self, inclination: float) -> list[tuple[float, float]]:
        """
        Gets the ranges of the right ascension of the place from the ascending node
        (degrees) in which the plane of an orbit passes over it: one as it ascends
        and one as it descends, or one for both near its highest latitudes.
        """
        i, d = math.radians(inclination), math.radians(self.latitude)
        height, width = math.cos(i) * math.sin(d), math.sin(i) * math.cos(d)
        reach = math.sin(math.radians(self.reach))
        if width < 1e-9:
            # (an equatorial orbit, or a pole)
            return [(0.0, 360.0)] if abs(height) <= reach else []
        low, high = (height - reach) / width, (height + reach) / width
        if low > 1 or high < -1:
            return []
        first = math.degrees(math.asin(max(low, -1)))
        last = math.degrees(math.asin(min(high, 1)))
        if low <= -1 and high >= 1:
            return [(0.0, 360.0)]
        if high >= 1:
            return [(first, 180 - first)]
        if low <= -1:
            return [(-180 - last, last)]
        return [(first, last), (180 - last, 180 - first)]

    def get_samples(self, inclination: float) -> list[tuple[npt.NDArray, npt.NDArray]]:
        """
        Gets samples of each range of `get_angles`, and the argument of latitude
        (degrees, unwrapped) at each.
        """
        samples = []
        for first, last in self.get_angles(inclination):
            angles = np.linspace(
                first, last, max(3, int(math.ceil((last - first) / _STEP)) + 1)
            )
            latitudes = np.unwrap(
                self.get_argument_of_latitude(inclination, angles), period=360
            )
            samples.append((angles, latitudes))
        return samples

    def get_windows(
        self, inclination: float, angle: float, rate: float, start: float, end: float
    ) -> list[Window]:
        """
        Gets the windows in which the plane of an orbit passes over the place from a
        start to an end (seconds), by the right ascension of the place from the
        node at zero (degrees), and its rate (degrees per second).
        """
        windows = []
        for angles, latitudes in self.get_samples(inclination):
            turn = math.floor((angle + rate * start - angles[-1]) / 360)
            while True:
                seconds = (angles + 360 * turn - angle) / rate
                turn += 1
                if seconds[0] >= end:
                    break
                first, last = max(seconds[0], start), min(seconds[-1], end)
                if last <= first:
                    continue
                inside = (seconds > first) & (seconds < last)
                times = np.concatenate([[first], seconds[inside], [last]])
                windows.append(Window(times, np.interp(times, seconds, latitudes)))
        return sorted(windows, key=lambda window: float(window.seconds[0]))


def find_passes(windows: list[Window], latitude: float, motion: float) -> list[float]:
    """
    Finds the times (seconds) in windows at which a satellite passes the place: that
    which is at an argument of latitude at zero (degrees), which changes at a rate
    (degrees per second).
    """
    passes = []
    for window in windows:
        # the phase by which the satellite is behind, which decreases with time
        behind = window.latitudes - latitude - motion * window.seconds
        turns = np.arange(
            math.floor(behind[0] / 360), math.ceil(behind[-1] / 360) - 1, -1
        )
        passes += np.interp(-360.0 * turns, -behind, window.seconds).tolist()
    return passes


def get_node_rate(node_rate: float) -> float:
    """
    Gets the rate of the right ascension of a place from the node of an orbit
    (degrees per second), by the rate of the node.
    """
    return math.degrees(EARTH_ROTATION_RATE) - node_rate


def get_solar_elevation(
    place: Point | GroundStation, start: datetime, seconds: npt.ArrayLike
) -> npt.NDArray:
    """
    Gets the elevation of the sun (degrees) at a place, to within some hundredths of a
    degree, at times (seconds) from a start.
    """
    elapsed = np.asarray(seconds, dtype=float)
    days = elapsed / 86400
    count = max(int(math.ceil(np.max(days, initial=0))), 1)
    sun = [
        np.interp(days, np.arange(count + 1), axis)
        for axis in get_sun_directions(start, count)
    ]
    latitude = math.radians(place.latitude)
    ascension = (
        math.radians(float(to_time(start).gmst) * 15 + place.longitude)
        + EARTH_ROTATION_RATE * elapsed
    )
    return np.degrees(
        np.arcsin(
            math.cos(latitude)
            * (np.cos(ascension) * sun[0] + np.sin(ascension) * sun[1])
            + math.sin(latitude) * sun[2]
        )
    )


def select_daylight(
    windows: list[Window], place: Point | GroundStation, start: datetime
) -> list[Window]:
    """Gets the parts of windows in which a place is in sunlight."""
    kept = []
    for window in windows:
        lit = get_solar_elevation(place, start, window.seconds) > 0
        breaks = np.flatnonzero(np.diff(lit.astype(int))) + 1
        for run, times, latitudes in zip(
            np.split(lit, breaks),
            np.split(window.seconds, breaks),
            np.split(window.latitudes, breaks),
        ):
            if run[0] and len(times) > 1:
                kept.append(Window(times, latitudes))
    return kept
