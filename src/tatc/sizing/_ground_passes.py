"""
Passes of near-circular orbits over a place: when the plane of an orbit passes
over it, and where along the orbit a satellite must then be.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable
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

    def clip(self, start: float, end: float) -> Window:
        """Gets the part of the window from a start to an end (seconds) within it."""
        inside = (self.seconds > start) & (self.seconds < end)
        seconds = np.concatenate([[start], self.seconds[inside], [end]])
        return Window(seconds, np.interp(seconds, self.seconds, self.latitudes))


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
    low: float
    """The least angle (degrees) at the center of the Earth from the plane of an orbit
    that passes over the place to the place, positive to the left of the direction of
    motion."""
    high: float
    """The greatest of these angles (degrees)."""

    @classmethod
    def at(
        cls,
        place: Point | GroundStation,
        altitude: float,
        swath_width: float,
        swath_offset: float = 0.0,
    ) -> "Ground":
        """
        Gets a place passed at an altitude within a swath of a width, whose center is
        at an offset to the left of the ground track (meters).
        """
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
            low=max(
                math.degrees((swath_offset - swath_width / 2) / EARTH_MEAN_RADIUS),
                -90.0,
            ),
            high=min(
                math.degrees((swath_offset + swath_width / 2) / EARTH_MEAN_RADIUS),
                90.0,
            ),
        )

    def get_right_ascension(self, time: datetime) -> float:
        """Gets the right ascension (degrees) of the place at a time."""
        return float(to_time(time).gmst) * 15 + self.longitude

    def get_offset(self, inclination: float, angle: npt.ArrayLike) -> npt.NDArray:
        """
        Gets the angle (degrees) of the place from the plane of an orbit, positive to
        the left of the direction of motion, by its right ascension from the ascending
        node (degrees).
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
        least, most = (math.sin(math.radians(x)) for x in (self.low, self.high))
        if width < 1e-9:
            # (an equatorial orbit, or a pole)
            return [(0.0, 360.0)] if least <= height <= most else []
        low, high = (height - most) / width, (height - least) / width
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
                windows.append(Window(seconds, latitudes).clip(first, last))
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
    return _get_solar_elevation(place.latitude, place.longitude, start, seconds)


def _get_solar_elevation(
    latitude: npt.ArrayLike,
    longitude: npt.ArrayLike,
    start: datetime,
    seconds: npt.ArrayLike,
) -> npt.NDArray:
    """
    Gets the elevation of the sun (degrees) at a latitude and longitude (degrees), or
    one for each time.
    """
    elapsed = np.asarray(seconds, dtype=float)
    days = elapsed / 86400
    count = max(int(math.ceil(np.max(days, initial=0))), 1)
    sun = [
        np.interp(days, np.arange(count + 1), axis)
        for axis in get_sun_directions(start, count)
    ]
    latitude = np.radians(latitude)
    ascension = (
        np.radians(float(to_time(start).gmst) * 15 + np.asarray(longitude))
        + EARTH_ROTATION_RATE * elapsed
    )
    return np.degrees(
        np.arcsin(
            np.cos(latitude) * (np.cos(ascension) * sun[0] + np.sin(ascension) * sun[1])
            + np.sin(latitude) * sun[2]
        )
    )


def get_solar_elevation_below(
    ground: Ground,
    inclination: float,
    angle: npt.ArrayLike,
    argument: npt.ArrayLike,
    start: datetime,
    seconds: npt.ArrayLike,
) -> npt.NDArray:
    """
    Gets the elevation of the sun (degrees) at the point below a satellite at an
    argument of latitude (degrees), at times (seconds) from a start, by the right
    ascension of a place from the node (degrees).
    """
    i, u = math.radians(inclination), np.radians(argument)
    ahead = np.degrees(np.arctan2(math.cos(i) * np.sin(u), np.cos(u)))
    return _get_solar_elevation(
        np.degrees(np.arcsin(math.sin(i) * np.sin(u))),
        ground.longitude + ahead - np.asarray(angle),
        start,
        seconds,
    )


class SolarLimits(NamedTuple):
    """The elevations of the sun at a place (degrees) between which it is observed."""

    low: float
    """The least elevation."""
    high: float
    """The greatest elevation."""

    @classmethod
    def of(
        cls,
        sunlit: bool | None,
        min_solar_elevation: float | None,
        max_solar_elevation: float | None,
    ) -> "SolarLimits":
        """
        Gets the limits that meet all requirements: a place in sunlight (`True`) or in
        darkness (`False`), and the least and greatest elevation of the sun (`None` for
        no requirement).
        """
        if (
            min_solar_elevation is not None
            and max_solar_elevation is not None
            and min_solar_elevation > max_solar_elevation
        ):
            raise ValueError("the least solar elevation must not exceed the greatest")
        return cls(
            max(
                -math.inf if min_solar_elevation is None else min_solar_elevation,
                0.0 if sunlit is True else -math.inf,
            ),
            min(
                math.inf if max_solar_elevation is None else max_solar_elevation,
                0.0 if sunlit is False else math.inf,
            ),
        )

    @classmethod
    def of_satellite(
        cls, sunlit: bool | None, altitude: float, margin: float
    ) -> "SolarLimits":
        """
        Gets the limits at the point below a satellite at an altitude (meters) that is
        in sunlight (`True`), in the shadow of the Earth (`False`), or either (`None`),
        by a margin (degrees), as the satellite moves into the other within minutes.
        """
        edge = -math.degrees(
            math.acos(EARTH_MEAN_RADIUS / (EARTH_MEAN_RADIUS + altitude))
        )
        return cls(
            edge + margin if sunlit is True else -math.inf,
            edge - margin if sunlit is False else math.inf,
        )

    @property
    def is_any(self) -> bool:
        """Whether a place is observed at any elevation of the sun."""
        return math.isinf(self.low) and math.isinf(self.high)

    def contain(self, elevation: npt.ArrayLike) -> npt.NDArray[np.bool_]:
        """Gets whether elevations of the sun (degrees) are within the limits."""
        values = np.asarray(elevation)
        return (values >= self.low) & (values <= self.high)


def select_light(
    windows: list[Window],
    get_elevation: Callable[[Window], npt.NDArray],
    limits: SolarLimits,
) -> list[Window]:
    """
    Gets the parts of windows in which the elevation of the sun (degrees), given at the
    samples of each, is within limits, from and to the times at which it crosses them.
    """
    if limits.is_any:
        return windows
    kept = []
    for window in windows:
        elevation = get_elevation(window)
        # the samples, and the times between them at which the sun crosses a limit
        times = [window.seconds]
        for limit in limits:
            above = elevation > limit
            k = np.flatnonzero(above[1:] != above[:-1])
            share = (limit - elevation[k]) / (elevation[k + 1] - elevation[k])
            times.append(
                window.seconds[k] + share * (window.seconds[k + 1] - window.seconds[k])
            )
        seconds = np.unique(np.concatenate(times))
        # no limit is crossed within a step
        middle = (seconds[1:] + seconds[:-1]) / 2
        lit = limits.contain(np.interp(middle, window.seconds, elevation))
        edges = np.flatnonzero(np.diff(np.concatenate([[False], lit, [False]])))
        for first, last in zip(edges[::2], edges[1::2]):
            part = seconds[first : last + 1]
            kept.append(Window(part, np.interp(part, window.seconds, window.latitudes)))
    return kept
