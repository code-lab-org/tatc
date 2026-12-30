"""
Methods to find the orbits that repeat their ground tracks.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from math import ceil, floor, gcd

import numpy as np
import pandas as pd

from .. import constants
from ..schemas import CircularOrbit
from ..schemas.orbit.repeat_ground_track import compute_repeat_ground_track

_MARGIN = 0.01
"""The margin of the orbits per day searched, as a fraction, for the difference
between those of a repeat ground track and of a circular orbit of an estimated
inclination. Repeats beyond the altitudes are left out by their own."""


def _get_orbits_per_day(altitude: float, inclination: float | None) -> float:
    """
    Gets the number of orbits in a nodal day at a mean altitude (meters) and an
    inclination (degrees), or that of a sun-synchronous orbit (estimated), if
    `None`.
    """
    if inclination is None:
        ratio = (constants.EARTH_MEAN_RADIUS + altitude) / 12352000
        inclination = float(np.degrees(np.arccos(-min(ratio, 0.999) ** 3.5)))
    orbit = CircularOrbit(mean_altitude=altitude, inclination=inclination)
    period, day = orbit.to_gp_orbit().elements[0].get_nodal_period_and_day()
    return day / period


def _get_neighbor_days(revolutions: int, days: int) -> int:
    """
    Gets the days from a pass on a ground track until one on a track next to it
    (on either side), of a repeat in lowest terms.
    """
    if days == 1:
        return 0
    later = pow(revolutions, -1, days)
    return min(later, days - later)


def _describe_track(revolutions: int, days: int, inclination: float | None) -> dict:
    """Describes a repeat ground track (see `find_repeat_ground_tracks`)."""
    element = compute_repeat_ground_track(revolutions, days, inclination)
    period, day = element.get_nodal_period_and_day()
    spacing = 2 * np.pi * constants.EARTH_EQUATORIAL_RADIUS / revolutions
    # the angle at which tracks cross the equator, with the Earth's rotation
    tilt = np.radians(element.inclination)
    crossing = np.arctan2(np.sin(tilt), np.cos(tilt) - period / day)
    satrec = element.to_satrec()
    return {
        "revolutions": revolutions,
        "days": days,
        "inclination": element.inclination,
        "is_sun_synchronous": inclination is None,
        "altitude": element.get_mean_altitude(),
        "mean_semimajor_axis": satrec.a * satrec.radiusearthkm * 1e3,
        "repeat_cycle": pd.Timedelta(microseconds=round(days * day * 1e6)),
        "track_spacing": spacing,
        "min_swath_width": spacing * np.sin(crossing),
        "neighbor_days": _get_neighbor_days(revolutions, days),
    }


def find_repeat_ground_tracks(
    altitudes: tuple[float, float],
    max_days: int,
    inclination: float | None | Sequence[float | None] = None,
    min_days: int = 1,
) -> pd.DataFrame:
    """
    Finds the circular orbits in a range of altitudes that repeat their ground
    tracks within a number of days, each after a whole number of revolutions:
    the choices of `revolutions` and `days` of a `RepeatGroundTrackOrbit`, or of
    the tracks of a trade study (see `tatc.tradespace.repeat_track_space`).

    A longer cycle has tracks closer together, so that a narrower swath covers
    the Earth, but takes longer to do so. Orbits of similar altitudes may have
    very different cycles.

    Args:
        altitudes (tuple[float, float]): The lowest and highest mean altitude
            (meters).
        max_days (int): The longest repeat cycle (nodal days, for a
            sun-synchronous orbit mean solar days).
        inclination (float | None | Sequence[float | None]): The inclination
            (degrees), `None` (default) for that of a sun-synchronous orbit at
            each altitude, or several of them.
        min_days (int): The shortest repeat cycle.

    Returns:
        pandas.DataFrame: A row for each orbit, by inclination (as given), days,
        and altitude, with columns:

        - `revolutions` and `days`: the number of orbits, and of nodal (or mean
          solar) days, in the repeat cycle, without a common factor
        - `inclination`: the inclination (degrees)
        - `is_sun_synchronous`: whether the orbit is found as sun-synchronous
          (for which a `RepeatGroundTrackOrbit` takes no `inclination`)
        - `altitude`: the mean altitude (meters) as TAT-C's orbits take it (such
          as the `mean_altitude` of a `CircularOrbit`), by the mean motion of a
          two-line element set
        - `mean_semimajor_axis`: the semimajor axis (meters) averaged over an
          orbit, as missions publish it. In low Earth orbit, less the mean
          radius of the Earth, it differs from `altitude` by up to several
          kilometers (3 km below it for a sun-synchronous orbit)
        - `repeat_cycle`: the duration of the repeat cycle
        - `track_spacing`: the distance (meters) along the equator between
          ascending tracks next to each other
        - `min_swath_width`: the narrowest swath (meters) whose ascending passes
          alone cover the equator in a repeat cycle (and so every latitude below
          that which the ground track reaches)
        - `neighbor_days`: the days from a pass until one on a track next to it
          (0 if on the same day)

    Raises:
        ValueError: If the altitudes or days are not a range, or an inclination
            is not from 0 to 180 degrees.

    Example:
        Sun-synchronous orbits between 700 and 800 km that repeat within 16
        days::

            from tatc.analysis import find_repeat_ground_tracks

            tracks = find_repeat_ground_tracks((700e3, 800e3), max_days=16)
            # those whose ascending passes cover the Earth with a 290 km swath
            tracks = tracks[tracks.min_swath_width <= 290e3]
    """
    lowest, highest = altitudes
    if not 0 < lowest <= highest:
        raise ValueError("altitudes must be positive, the lowest first")
    if not 1 <= min_days <= max_days:
        raise ValueError("min_days must be from 1 to max_days")
    several = isinstance(inclination, (Sequence, np.ndarray))
    inclinations = [
        None if i is None else float(i)
        for i in (inclination if several else [inclination])
    ]
    for i in inclinations:
        if i is not None and not 0 < i < 180:
            raise ValueError(
                f"an inclination must be between 0 and 180 degrees, not {i}"
            )
    rows = []
    for i in dict.fromkeys(inclinations):
        fewest = _get_orbits_per_day(highest, i) * (1 - _MARGIN)
        most = _get_orbits_per_day(lowest, i) * (1 + _MARGIN)
        found = []
        for days in range(min_days, max_days + 1):
            for revolutions in range(
                max(ceil(fewest * days), days), floor(most * days) + 1
            ):
                if gcd(revolutions, days) > 1:
                    continue
                try:
                    found.append(_describe_track(revolutions, days, i))
                except ValueError:  # (too high to be sun-synchronous)
                    continue
        rows.extend(
            sorted(
                (row for row in found if lowest <= row["altitude"] <= highest),
                key=lambda row: (row["days"], row["altitude"]),
            )
        )
    if not rows:
        return pd.DataFrame([_describe_track(15, 1, 50.0)]).iloc[:0]
    return pd.DataFrame(rows)
