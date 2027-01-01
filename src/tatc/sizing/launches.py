"""
Launches of satellites on demand: the orbit that a launch from a site reaches, by its
time, and the launch whose satellite passes over a place the soonest.

A launch without a change of plane places a satellite in an orbit whose plane passes
over the launch site shortly after the liftoff. As the site and every other place turn together
with the Earth, the ground track of the satellite does not depend on when it is
launched: it passes over a place as long after the liftoff at any time of the day,
which depends only on the inclination and the direction of the launch.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta

import numpy as np

from .._core.angles import wrap_degrees
from .._core.time import check_aware, shift_time
from ..constants import EARTH_MEAN_RADIUS
from ..schemas import CircularOrbit, GroundStation, Point
from ._ground_passes import (
    Ground,
    find_passes,
    get_node_rate,
    get_solar_elevation,
)
from .transfers import _get_rates

_STEP_S = 60.0
"""The step (seconds) of the delays of a launch for a flyover in sunlight."""


@dataclass(frozen=True)
class LaunchPlan:
    """
    A launch of a satellite to pass over a place (see `plan_launch`).
    """

    liftoff: datetime
    """datetime.datetime: The time of the liftoff."""
    ready: datetime
    """datetime.datetime: The time from which the satellite can observe."""
    flyover: datetime
    """datetime.datetime: The time at which the satellite first passes the place once
    it is ready."""
    orbit: CircularOrbit
    """CircularOrbit: The orbit of the satellite."""
    ascending: bool
    """bool: Whether the launch is northward."""
    distance: float
    """float: The distance (meters) of the place from the ground track then."""


def _get_site_angles(
    latitude: float, inclination: float, ascending: bool
) -> tuple[float, float]:
    """
    Gets the right ascension from the node (degrees) and the argument of latitude
    (degrees) at which an orbit passes over a launch site at a (geocentric) latitude.
    """
    ground = Ground(latitude=latitude, longitude=0.0, reach=90.0)
    i, d = math.radians(inclination), math.radians(latitude)
    sine = math.cos(i) * math.sin(d), math.sin(i) * math.cos(d)
    if abs(sine[0]) > abs(sine[1]) + 1e-12:
        least = min(abs(latitude), 180 - abs(latitude))
        raise ValueError(
            f"a launch from a latitude of {latitude:.4g} degrees reaches inclinations "
            f"from {least:.4g} to {180 - least:.4g} degrees without a change of plane, "
            f"not {inclination:.4g}"
        )
    angle = 0.0
    if sine[1] > 1e-12:
        angle = math.degrees(math.asin(max(-1.0, min(1.0, sine[0] / sine[1]))))
    if not ascending:
        angle = 180 - angle
    return angle, float(ground.get_argument_of_latitude(inclination, angle))


def _get_geocentric_latitude(site: Point | GroundStation) -> float:
    """Gets the geocentric latitude (degrees) of a site on the surface."""
    return Ground.at(site, 0.0, 1.0).latitude


def compute_launch_orbit(
    site: Point | GroundStation,
    liftoff: datetime,
    *,
    altitude: float,
    inclination: float,
    ascending: bool = True,
    ascent_lag: timedelta = timedelta(minutes=4),
) -> CircularOrbit:
    """
    Computes the orbit that a launch reaches without a change of plane: that of a
    satellite that passes over the launch site some minutes after the liftoff (the
    `ascent_lag`), as a launch vehicle takes time to gain the speed of its orbit.

    A launch from a latitude reaches inclinations no less than it (and no more than
    180 degrees less it). To each, it may be launched northward or southward,
    of which the safety of the range often allows one. Launches that turn to another
    plane as they ascend, or wait in a parking orbit to change it, as to lower
    inclinations, are not modeled.

    Args:
        site (Point | GroundStation): The launch site.
        liftoff (datetime.datetime): The time of the liftoff.
        altitude (float): The mean altitude (meters) of the orbit.
        inclination (float): The inclination (degrees).
        ascending (bool): Whether the launch is northward.
        ascent_lag (datetime.timedelta): The time from the liftoff to when a satellite
            already in the orbit would pass over the site. The position along the orbit
            also depends on how a satellite reaches its altitude, such as from a lower
            orbit.

    Returns:
        CircularOrbit: the orbit

    Raises:
        ValueError: If the inclination is out of reach of the site, or the time has no
            time zone.

    Example:
        A launch from Vandenberg to a sun-synchronous orbit::

            from datetime import datetime, timezone

            from tatc.schemas import Point
            from tatc.sizing import compute_launch_orbit

            orbit = compute_launch_orbit(
                Point(latitude=34.63, longitude=-120.61),
                datetime(2026, 1, 1, 18, tzinfo=timezone.utc),
                altitude=500e3,
                inclination=97.4,
                ascending=False,
            )
            orbit.right_ascension_ascending_node
    """
    check_aware("liftoff", liftoff)
    angle, latitude = _get_site_angles(
        _get_geocentric_latitude(site), inclination, ascending
    )
    ground = Ground.at(site, 0.0, 1.0)
    passed = shift_time(liftoff, ascent_lag)
    return CircularOrbit(
        mean_altitude=altitude,
        inclination=inclination,
        right_ascension_ascending_node=wrap_degrees(
            ground.get_right_ascension(passed) - angle
        ),
        true_anomaly=wrap_degrees(latitude),
        epoch=passed,
    )


def plan_launch(
    site: Point | GroundStation,
    place: Point | GroundStation,
    start: datetime,
    *,
    altitude: float,
    inclination: float | Sequence[float],
    swath_width: float,
    window: timedelta = timedelta(days=1),
    checkout: timedelta = timedelta(0),
    horizon: timedelta = timedelta(days=7),
    directions: Sequence[bool] = (True, False),
    ascent_lag: timedelta = timedelta(minutes=4),
    sunlit: bool = False,
) -> LaunchPlan | None:
    """
    Plans the launch whose satellite passes over a place the soonest: its inclination,
    of those given, its direction, and its time.

    The satellite can observe after a `checkout` from its liftoff, which includes the
    ascent, the separation, and the time to make it ready. From a site, its ground
    track is the same whenever it is launched, so that the soonest launch makes the
    soonest flyover, at a time after the liftoff that depends on the inclination and
    the direction. Give many inclinations to choose one of which an early revolution
    passes over the place. With `sunlit`, the launch waits (within a `window`) for the
    flyover to be in daylight, if that is sooner than a later flyover.

    The orbit is that of `compute_launch_orbit`, and the flyovers follow from its mean
    motion, as for `find_flyovers`: give a swath somewhat narrower than that of the
    instrument.

    Args:
        site (Point | GroundStation): The launch site.
        place (Point | GroundStation): The place.
        start (datetime.datetime): The earliest time of the liftoff.
        altitude (float): The mean altitude (meters) of the orbit.
        inclination (float | Sequence[float]): The inclination (degrees), or those
            among which to choose. Those out of reach of the site are left out.
        swath_width (float): The width (meters) of the swath, centered on the ground
            track, in which the place is to be.
        window (datetime.timedelta): The most time for which a launch may wait for a
            flyover in sunlight.
        checkout (datetime.timedelta): The time from the liftoff to when the satellite
            can observe, at least the `ascent_lag`.
        horizon (datetime.timedelta): The most time from the start to the flyover.
        directions (Sequence[bool]): Whether a launch may be northward (`True`),
            southward (`False`), or either.
        ascent_lag (datetime.timedelta): The time from the liftoff to when a satellite
            already in the orbit would pass over the site (see `compute_launch_orbit`).
        sunlit (bool): Whether the place must be in sunlight at the flyover.

    Returns:
        LaunchPlan | None: the launch, or `None` if none passes over the place in time

    Raises:
        ValueError: If no inclination is within reach of the site, or a time, the swath
            width, or a duration is invalid.

    Example:
        A launch from Wallops on a day's notice to observe Houston::

            from datetime import datetime, timedelta, timezone

            from tatc.schemas import Point
            from tatc.sizing import plan_launch

            launch = plan_launch(
                Point(latitude=37.83, longitude=-75.49),
                Point(latitude=29.76, longitude=-95.37),
                datetime(2026, 1, 2, tzinfo=timezone.utc),
                altitude=500e3,
                inclination=[38, 45, 60],
                swath_width=100e3,
                checkout=timedelta(hours=10),
            )
            launch.liftoff, launch.flyover
    """
    check_aware("start", start)
    for name, value in (("window", window), ("checkout", checkout)):
        if value < timedelta(0):
            raise ValueError(f"the {name} must not be negative")
    # (a satellite is not in its orbit before it would pass over the site)
    checkout = max(checkout, ascent_lag)
    if horizon <= timedelta(0):
        raise ValueError("the horizon must be positive")
    given = (
        [float(inclination)]
        if isinstance(inclination, (int, float))
        else [float(value) for value in inclination]
    )
    least = abs(_get_geocentric_latitude(site))
    reached = [value for value in given if least <= value <= 180 - least]
    if not reached:
        # (raises an error that gives the inclinations within reach)
        for value in given:
            _get_site_angles(_get_geocentric_latitude(site), value, True)
        raise ValueError("give at least one inclination")
    ground = Ground.at(place, altitude, swath_width)
    origin = Ground.at(site, 0.0, 1.0)
    lag = ascent_lag.total_seconds()
    waits = np.arange(0.0, window.total_seconds() + _STEP_S / 2, _STEP_S)
    best: tuple[float, float, float, bool, float] | None = None
    for value in reached:
        rates = _get_rates(EARTH_MEAN_RADIUS + altitude, value, 0.0)
        turning = get_node_rate(rates.node)
        for ascending in directions:
            angle, latitude = _get_site_angles(origin.latitude, value, ascending)
            # the right ascension of the place from the node when the satellite is at
            # the argument of latitude of the site, the lag after the liftoff
            east = ground.longitude - origin.longitude + angle
            windows = ground.get_windows(
                value,
                east,
                turning,
                checkout.total_seconds() - lag,
                horizon.total_seconds() - lag,
            )
            for passed in find_passes(windows, latitude, rates.latitude):
                wait = 0.0
                if sunlit:
                    lit = get_solar_elevation(place, start, waits + lag + passed) > 0
                    if not lit.any():
                        continue
                    wait = float(waits[np.argmax(lit)])
                flyover = wait + lag + passed
                if flyover <= horizon.total_seconds() and (
                    best is None or flyover < best[0]
                ):
                    offset = ground.get_offset(value, east + turning * passed)
                    best = (flyover, wait, value, ascending, float(offset))
                if not sunlit:
                    break
    if best is None:
        return None
    flyover, wait, value, ascending, offset = best
    liftoff = shift_time(start, timedelta(seconds=wait))
    return LaunchPlan(
        liftoff=liftoff,
        ready=shift_time(liftoff, checkout),
        flyover=shift_time(start, timedelta(seconds=flyover)),
        orbit=compute_launch_orbit(
            site,
            liftoff,
            altitude=altitude,
            inclination=value,
            ascending=ascending,
            ascent_lag=ascent_lag,
        ),
        ascending=ascending,
        distance=math.radians(abs(offset)) * EARTH_MEAN_RADIUS,
    )
