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
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta
from numbers import Real
from typing import NamedTuple

import numpy as np

from .._core.angles import wrap_degrees
from .._core.time import check_aware, get_elapsed_time, shift_time
from ..constants import EARTH_MEAN_RADIUS
from ..schemas import CircularOrbit, GroundStation, Point
from ._ground_passes import (
    Ground,
    SolarLimits,
    find_passes,
    get_node_rate,
    get_solar_elevation,
    get_solar_elevation_below,
)
from .transfers import _get_rates

_STEP_S = 60.0
"""The step (seconds) of the delays of a launch for the light of its flyover."""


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
    ground = Ground(latitude=latitude, longitude=0.0, low=-90.0, high=90.0)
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
    swath_offset: float = 0.0,
    sunlit: bool | None = None,
    min_solar_elevation: float | None = None,
    max_solar_elevation: float | None = None,
) -> LaunchPlan | None:
    """
    Plans the launch whose satellite passes over a place the soonest: its inclination,
    of those given, its direction, and its time.

    The satellite can observe after a `checkout` from its liftoff, which includes the
    ascent, the separation, and the time to make it ready. From a site, its ground
    track is the same whenever it is launched, so that the soonest launch makes the
    soonest flyover, at a time after the liftoff that depends on the inclination and
    the direction. Give many inclinations to choose one of which an early revolution
    passes over the place. With limits of light (`sunlit`, or the elevation of the
    sun), the launch waits (within a `window`) for the flyover to be within them, if
    that is sooner than a later flyover.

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
        swath_width (float): The width (meters) of the swath in which the place is to
            be, centered on the ground track (but for a `swath_offset`).
        window (datetime.timedelta): The most time for which a launch may wait for the
            light of its flyover.
        checkout (datetime.timedelta): The time from the liftoff to when the satellite
            can observe, at least the `ascent_lag`.
        horizon (datetime.timedelta): The most time from the start to the flyover.
        directions (Sequence[bool]): Whether a launch may be northward (`True`),
            southward (`False`), or either.
        ascent_lag (datetime.timedelta): The time from the liftoff to when a satellite
            already in the orbit would pass over the site (see `compute_launch_orbit`).
        swath_offset (float): The distance (meters) of the center of the swath from the
            ground track, positive to the left of the direction of motion, such as of
            an instrument with a roll angle.
        sunlit (bool | None): Whether the place must be in sunlight (`True`), in
            darkness (`False`), or either (`None`) at the flyover.
        min_solar_elevation (float | None): The least elevation of the sun (degrees) at
            the place at the flyover, or `None`.
        max_solar_elevation (float | None): The greatest elevation of the sun (degrees)
            at the place at the flyover, or `None`.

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
    return next(
        find_launches(
            site,
            place,
            start,
            altitude=altitude,
            inclination=inclination,
            swath_width=swath_width,
            window=window,
            checkout=checkout,
            horizon=horizon,
            directions=directions,
            ascent_lag=ascent_lag,
            swath_offset=swath_offset,
            light=SolarLimits.of(sunlit, min_solar_elevation, max_solar_elevation),
        ),
        None,
    )


class _Launch(NamedTuple):
    """A launch and one of the flyovers of its satellite (see `LaunchPlan`)."""

    flyover: float
    """The time (seconds) from the earliest liftoff to the flyover."""
    wait: float
    """The time (seconds) from the earliest liftoff to the liftoff."""
    inclination: float
    ascending: bool
    offset: float
    """The angle (degrees) of the place from the plane of the orbit."""


def select_inclinations(
    site: Point | GroundStation, inclination: float | Sequence[float]
) -> list[float]:
    """
    Gets the inclinations (degrees) of those given that a launch from a site reaches
    without a change of plane, or raises an error if there are none.
    """
    given = (
        [float(inclination)]
        if isinstance(inclination, Real)
        else [float(value) for value in inclination]
    )
    latitude = _get_geocentric_latitude(site)
    reached = [
        value for value in given if abs(latitude) <= value <= 180 - abs(latitude)
    ]
    if not reached:
        # (raises an error that gives the inclinations within reach)
        for value in given:
            _get_site_angles(latitude, value, True)
        raise ValueError("give at least one inclination")
    return reached


def find_launches(
    site: Point | GroundStation,
    place: Point | GroundStation,
    start: datetime,
    *,
    altitude: float,
    inclination: float | Sequence[float],
    swath_width: float,
    window: timedelta,
    checkout: timedelta,
    horizon: timedelta,
    light: SolarLimits,
    directions: Sequence[bool] = (True, False),
    ascent_lag: timedelta = timedelta(minutes=4),
    swath_offset: float = 0.0,
    below: SolarLimits = SolarLimits.of(None, None, None),
    lag: float = 0.0,
    periods: Sequence[tuple[datetime, datetime]] | None = None,
    repeat: timedelta | None = None,
) -> Iterator[LaunchPlan]:
    """
    Finds the launches whose satellites pass over a place, in order of the time of the
    flyover: one for each flyover of each inclination and direction, at the earliest
    liftoff for which the sun is then within limits (see `plan_launch`, which gives the
    first) as the instrument sees it, a lag (seconds) before the flyover, as it must be
    at the point below the satellite, and the flyover within any of some periods. Later
    liftoffs are also given, each later than the one before by the time to `repeat`, if
    any.
    """
    check_aware("start", start)
    for name, value in (("window", window), ("checkout", checkout)):
        if value < timedelta(0):
            raise ValueError(f"the {name} must not be negative")
    # (a satellite is not in its orbit before it would pass over the site)
    checkout = max(checkout, ascent_lag)
    if horizon <= timedelta(0):
        raise ValueError("the horizon must be positive")
    reached = select_inclinations(site, inclination)
    ground = Ground.at(place, altitude, swath_width, swath_offset)
    origin = Ground.at(site, 0.0, 1.0)
    ascent = ascent_lag.total_seconds()
    latest = horizon.total_seconds()
    waits = np.zeros(1)
    if not (light.is_any and below.is_any and periods is None and repeat is None):
        waits = np.arange(0.0, window.total_seconds() + _STEP_S / 2, _STEP_S)
    times = np.arange(0.0, waits[-1] + latest + _STEP_S, _STEP_S)
    elevations = get_solar_elevation(place, start, times)
    bounds = None
    if periods is not None:
        bounds = [
            [get_elapsed_time(start, time).total_seconds() for time in period]
            for period in periods
        ]
    found = []
    for value in reached:
        rates = _get_rates(EARTH_MEAN_RADIUS + altitude, value, 0.0)
        turning = get_node_rate(rates.node)
        for ascending in directions:
            angle, latitude = _get_site_angles(origin.latitude, value, ascending)
            # the right ascension of the place from the node when the satellite is at
            # the argument of latitude of the site, the lag after the liftoff
            east = ground.longitude - origin.longitude + angle
            windows = ground.get_windows(
                value, east, turning, checkout.total_seconds() - ascent, latest - ascent
            )
            for passed in find_passes(windows, latitude, rates.latitude):
                flyovers = waits + ascent + passed
                fits = flyovers <= latest
                if not light.is_any:
                    fits &= light.contain(np.interp(flyovers - lag, times, elevations))
                if not below.is_any:
                    fits &= below.contain(
                        get_solar_elevation_below(
                            ground,
                            value,
                            east + turning * (passed - lag),
                            latitude + rates.latitude * (passed - lag),
                            start,
                            flyovers - lag,
                        )
                    )
                if bounds is not None:
                    fits &= np.any(
                        [(flyovers >= a) & (flyovers <= b) for a, b in bounds], axis=0
                    )
                offset = float(ground.get_offset(value, east + turning * passed))
                wait = -math.inf
                while True:
                    later = np.flatnonzero(fits & (waits >= wait))
                    if len(later) == 0:
                        break
                    wait = float(waits[later[0]])
                    found.append(
                        _Launch(wait + ascent + passed, wait, value, ascending, offset)
                    )
                    if repeat is None:
                        break
                    wait += repeat.total_seconds()
    for item in sorted(found, key=lambda launch: launch.flyover):
        liftoff = shift_time(start, timedelta(seconds=item.wait))
        yield LaunchPlan(
            liftoff=liftoff,
            ready=shift_time(liftoff, checkout),
            flyover=shift_time(start, timedelta(seconds=item.flyover)),
            orbit=compute_launch_orbit(
                site,
                liftoff,
                altitude=altitude,
                inclination=item.inclination,
                ascending=item.ascending,
                ascent_lag=ascent_lag,
            ),
            ascending=item.ascending,
            distance=math.radians(abs(item.offset)) * EARTH_MEAN_RADIUS,
        )
