"""
Precession of circular orbits relative to the mean Sun, shared by
`SunSynchronousOrbit` and `PrecessingOrbit` (see `LocalTimeOrbitBase`): the
inclination for a rate of precession, and the right ascension of the
ascending node for an equator crossing time.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import date, datetime, time, timedelta

import numpy as np

from ... import constants, utils
from ..._core.angles import wrap_degrees
from ..._core.time import to_time
from .gp_elements import _init_satrec

SUN_RATE = 2 * np.pi / constants.TROPICAL_YEAR_S
"""The rate of the mean Sun (radians/second, eastward): a turn per tropical
year."""


def get_first_order_cosine(semimajor_axis: float, rate: float) -> float:
    """
    Gets the cosine of the inclination of a circular orbit whose plane
    precesses at a rate (radians/second, eastward positive), by the
    first-order (J2) precession rate (see
    `tatc.utils.orbital.compute_j2_raan_rate`), which is proportional to the
    cosine.
    """
    equatorial = np.radians(
        utils.orbital.compute_j2_raan_rate(semimajor_axis, 0.0, 0.0)
    )
    return float(rate / equatorial)


def solve_precession_inclination(
    epoch: datetime, semimajor_axis: float, rate: float
) -> float:
    """
    Solves for the inclination (degrees) of a circular orbit whose plane, as
    propagated by SGP4, precesses at a rate (radians/second, eastward
    positive): from the first-order (J2) estimate, refined with SGP4's
    secular precession rate of the ascending node (which includes the
    Earth's J2 and J4 oblateness terms, and is proportional to the cosine of
    the inclination) for the orbit's general perturbations elements.

    Args:
        epoch (datetime.datetime): The epoch of the elements.
        semimajor_axis (float): The semimajor axis (meters).
        rate (float): The precession rate (radians/second).

    Returns:
        float: the inclination (degrees)

    Raises:
        ValueError: if no inclination precesses at the rate (faster than
            an equatorial orbit's)
    """
    # mean motion (radians/minute), as for the general perturbations elements
    mean_motion = (
        np.radians(utils.orbital.semimajor_axis_to_mean_motion(semimajor_axis)) * 60
    )
    if rate == 0:
        # a polar orbit does not precess
        return 90.0
    cosine = get_first_order_cosine(semimajor_axis, rate)
    # the first-order rate per unit cosine (radians/minute), as the slope of
    # a fixed-point refinement (robust near a polar orbit, unlike Newton's
    # method on the inclination)
    slope = rate * 60 / cosine
    for _ in range(12):
        if abs(cosine) > 1:
            raise ValueError(
                f"no circular orbit at a semimajor axis of {semimajor_axis:.0f} m "
                + f"precesses at {np.degrees(rate) * 86400:.4f} degrees per day"
            )
        satrec = _init_satrec(
            epoch, inclination=np.arccos(cosine), mean_motion=mean_motion
        )
        step = (rate * 60 - satrec.nodedot) / slope
        cosine += step
        if abs(step) < 1e-15:
            break
    return float(np.degrees(np.arccos(np.clip(cosine, -1, 1))))


def get_crossing_right_ascension(
    epoch: datetime, equator_crossing_time: time, ascending: bool
) -> float:
    """
    Gets the right ascension (degrees) of the ascending node whose local mean
    solar time, at the epoch, is an equator crossing time (or, of a
    descending crossing, the time 12 hours later). Local mean solar time at
    a longitude is the universal time plus the longitude (15 degrees per
    hour), so the node's longitude at the epoch is 15 degrees per hour of
    the difference between its local time and the universal time, and its
    right ascension adds the Greenwich mean sidereal time (consistent with
    the frame of the general perturbations elements).
    """
    ect_hours = timedelta(
        hours=equator_crossing_time.hour,
        minutes=equator_crossing_time.minute,
        seconds=equator_crossing_time.second,
        microseconds=equator_crossing_time.microsecond,
    ) / timedelta(hours=1)
    # local mean solar time of the ascending node
    node_hours = ect_hours + (0 if ascending else 12)
    epoch_time = to_time(epoch)
    universal_hours = np.mod(epoch_time.ut1 + 0.5, 1) * 24
    return wrap_degrees(15 * (epoch_time.gmst + node_hours - universal_hours))


def shift_crossing_time(equator_crossing_time: time, delta_raan: float) -> time:
    """
    Shifts an equator crossing time by an hour for every 15 degrees of a
    change in the right ascension of ascending node.
    """
    return (
        datetime.combine(date(2000, 1, 1), equator_crossing_time)
        + timedelta(hours=delta_raan / 15)
    ).time()
