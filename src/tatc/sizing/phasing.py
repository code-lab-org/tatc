"""
Phasing of satellites along their orbit by differential drag, without propellant,
as by satellites that turn to change the area that they present to the air.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime

import numpy as np

from ..constants import EARTH_MEAN_RADIUS, EARTH_MU, JULIAN_YEAR_S
from ..utils import SolarActivity, compute_orbit_decay

_STEPS = 4000
"""The steps by which the time of the phasing is resolved."""

_SHORTEST_YEARS = 0.25
"""The first time (years) within which a phasing is sought, doubled until found."""


def _get_time(
    times: np.ndarray, gains: np.ndarray, change: float, rate: float
) -> float:
    """
    Gets the first time at which a satellite is ahead of another by a change
    (radians) and at rest relative to it, from a relative rate (radians per
    second), if one of them and then the other has the higher drag, which gains by
    each of the times (seconds) a relative rate (from zero, increasing); or NaN if
    there is none within the times.
    """
    if 0 < abs(rate) < gains[-1]:
        # the first rest, after one of them has the higher drag throughout, from
        # which the changes that follow each order of the drags are apart
        index = np.searchsorted(gains, abs(rate))
        times = np.insert(times, index, np.interp(abs(rate), gains, times))
        gains = np.insert(gains, index, abs(rate))
    angles = np.concatenate(
        [[0], np.cumsum(np.diff(times) * (gains[1:] + gains[:-1]) / 2)]
    )
    for sign in (1, -1):
        # the rate gained by the time of the switch, for a rest at each time
        switch = (gains - sign * rate) / 2
        at_rest = (switch >= -1e-18) & (switch <= gains + 1e-18)
        if not at_rest.any():
            continue
        ends, switch = times[at_rest], switch[at_rest]
        turned = np.interp(switch, gains, times)
        before = np.interp(turned, times, angles)
        reached = rate * ends + sign * (
            2 * before + 2 * switch * (ends - turned) - angles[at_rest]
        )
        missing = sign * (change - reached)  # (decreasing from the first rest)
        if missing[0] < -1e-9:
            continue  # (first the other has the higher drag)
        if missing[-1] <= 0:
            return float(np.interp(0, -missing, ends))
    return math.nan


def compute_drag_phasing_time(
    altitude: float,
    inclination: float,
    phase_change: float,
    ballistic_coefficients: tuple[float, float],
    *,
    drift_rate: float = 0.0,
    activity: SolarActivity = "moderate",
    start: datetime | None = None,
    horizon: float = 25.0,
) -> float:
    """
    Computes the least time in which two satellites of one circular orbit change
    their relative position along it by differential drag: one presents more area
    to the air, sinks, and moves ahead, and then the other does until they are at
    the same altitude and drift no more (Foster et al., "Constellation Phasing with
    Differential Drag on Planet Labs Satellites", 2018).

    A flock of satellites deployed together is spread evenly around its orbit when
    its first and last satellites are, nearly a revolution apart: a `phase_change`
    of `360 * (n - 1) / n` degrees for `n` satellites, less if they separate in
    that order (see `drift_rate`). The satellites left in a plane after one fails
    spread over smaller changes, whose time may be that of a mission's policy (see
    `RestorationPolicy.respace_years` of `tatc.tradespace`).

    Meanwhile, the orbit decays with the mean of the drags of the two attitudes
    (see `compute_orbit_decay`, also for the accuracy of its density, to which the
    square of the time is inversely proportional). A phasing that alternates more
    often, avoids other satellites, or is interrupted takes longer.

    Args:
        altitude (float): The initial altitude (meters) above the mean radius.
        inclination (float): The inclination (degrees).
        phase_change (float): The change (degrees) of the position of one satellite
            relative to the other, positive ahead, more than a revolution if
            beyond 360.
        ballistic_coefficients (tuple[float, float]): The ballistic coefficients
            (kg/m^2, the mass over the drag coefficient times the drag area) of
            the attitudes of higher and lower drag, in either order.
        drift_rate (float): The initial rate of change (degrees per day) of the
            relative position, `-3 * v / a` radians per second for a relative
            velocity `v` along the orbit, of semimajor axis `a`, at which they
            separate.
        activity (SolarActivity): The solar activity: a reference level, an index
            from 0 (low) to 1 (high), a solar cycle, or a history.
        start (datetime.datetime | None): The start, required for a solar cycle or
            a history.
        horizon (float): The longest time (years) to compute.

    Returns:
        float: The time (years), infinite if the change is not reached before the
            satellites reenter or the horizon.

    Raises:
        ValueError: If the altitude is below 100 km, a ballistic coefficient is not
            positive, or a solar cycle or a history has no start (or one without a
            time zone).

    Example:
        A dozen satellites at 510 km that spread by an area ratio of three::

            from tatc.sizing import compute_drag_phasing_time

            years = compute_drag_phasing_time(510e3, 97.4, 330, (20, 60))
    """
    low, high = sorted(ballistic_coefficients)
    if low <= 0:
        raise ValueError("the ballistic coefficients must be positive")
    change, rate = math.radians(phase_change), math.radians(drift_rate) / 86400
    if change == 0 and rate == 0:
        return 0.0
    # each satellite has the mean drag of the attitudes, and the rate that one gains
    # on the other is a part of the change of the mean motion of the decay
    mean = 2 / (1 / low + 1 / high)
    share = mean * (1 / low - 1 / high)
    if share == 0:
        return math.inf
    years = min(_SHORTEST_YEARS, horizon)
    while True:
        decay = compute_orbit_decay(
            EARTH_MEAN_RADIUS + altitude,
            0.0,
            inclination,
            mean,
            activity=activity,
            start=start,
            horizon=years,
        )
        motion = np.sqrt(EARTH_MU / decay.semimajor_axis.to_numpy() ** 3)
        times = np.linspace(0, decay.time.iloc[-1], _STEPS + 1)
        gains = share * np.interp(times, decay.time, motion - motion[0])
        time = _get_time(times * JULIAN_YEAR_S, gains, change, rate)
        if not math.isnan(time):
            return time / JULIAN_YEAR_S
        if years >= horizon or decay.time.iloc[-1] < years:
            return math.inf
        years = min(2 * years, horizon)
