"""
Orbits in sizing: those that sizing models, their altitudes, and their
lifetimes, which the many designs of a study share.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime
from functools import lru_cache

from .._core.warnings import warn
from ..constants import EARTH_MEAN_RADIUS
from ..schemas.orbit import AllOrbits
from ..utils.atmosphere import SolarActivity, varies_over_time
from ..utils.decay import compute_orbit_lifetime

LIFETIME_HORIZON = 200.0
"""float: The longest orbit lifetime (years) that sizing computes; longer
lifetimes are infinite (unless a design life or a disposal rule needs a
longer horizon, see `size_spacecraft`)."""

MAX_ECCENTRICITY = 0.01
"""float: The largest eccentricity of the near-circular orbits whose
velocity budgets are computed (see `compute_delta_v_budget`)."""


class OrbitError(ValueError):
    """
    Raised when sizing a spacecraft in an orbit that sizing does not model:
    a perigee below 100 km (see `tatc.utils.MIN_DENSITY_ALTITUDE`), or, with
    propulsion, an orbit that is not near-circular (an eccentricity above
    0.01, see `tatc.sizing.MAX_ECCENTRICITY`), or in which no spacecraft of
    its assumptions can be sized (see `size_spacecraft`). A trade study
    records designs in such orbits as infeasible (see
    `tatc.tradespace.MissionPlan`).
    """


def get_mean_altitude(orbit: AllOrbits) -> float:
    """
    Gets the mean altitude of an orbit: its semimajor axis above the Earth's
    mean radius.

    Args:
        orbit (AllOrbits): The orbit.

    Returns:
        float: The altitude (meters).
    """
    return float(orbit.get_semimajor_axis()) - EARTH_MEAN_RADIUS


def check_near_circular(orbit: AllOrbits) -> None:
    """
    Checks that an orbit is near-circular, as those of velocity budgets are,
    raising an `OrbitError` otherwise.

    Args:
        orbit (AllOrbits): The orbit.
    """
    eccentricity = orbit.get_eccentricity()
    if eccentricity > MAX_ECCENTRICITY:
        raise OrbitError(
            "velocity budgets (of propulsion) are of near-circular orbits "
            + f"(eccentricity at most {MAX_ECCENTRICITY}), not {eccentricity:.4f}"
        )


def warn_if_eccentric(orbit: AllOrbits) -> None:
    """
    Warns if an orbit is not near-circular, as those of eclipses are: the
    fraction of an eccentric orbit in eclipse depends on where its perigee
    is relative to the Earth's shadow, and may be much more than that of the
    circular orbit of its mean altitude.

    Args:
        orbit (AllOrbits): The orbit.
    """
    eccentricity = orbit.get_eccentricity()
    if eccentricity > MAX_ECCENTRICITY:
        warn(
            f"the eclipses of an orbit with an eccentricity of {eccentricity:.4g} "
            + "are computed as those of a circular orbit of its mean altitude, and "
            + "may be much longer (or shorter), as may the battery and arrays "
            + "sized for them: find them from the orbit's track (see sat_sunlit of "
            + "tatc.analysis.collect_orbit_track)"
        )


def compute_lifetime(
    semimajor_axis: float,
    eccentricity: float,
    inclination: float,
    ballistic_coefficient: float,
    *,
    activity: SolarActivity,
    start: datetime | None,
    horizon: float,
) -> float:
    """
    Computes the lifetime of an orbit (see
    `tatc.utils.compute_orbit_lifetime`), cached for the many spacecraft
    that share orbits. Under a constant level of activity, the rates of decay
    are inversely proportional to the ballistic coefficient, so that the
    lifetime at any coefficient is it times that at a coefficient of 1, which
    spacecraft of every mass share.

    Args:
        semimajor_axis (float): The semimajor axis (meters).
        eccentricity (float): The eccentricity.
        inclination (float): The inclination (degrees).
        ballistic_coefficient (float): The ballistic coefficient (kg/m^2).
        activity (SolarActivity): The solar activity.
        start (datetime.datetime | None): The start of the decay, required
            for a solar cycle or a history.
        horizon (float): The longest lifetime (years) to compute.

    Returns:
        float: The lifetime (years), infinite if longer than the horizon.
    """
    if ballistic_coefficient <= 0:
        raise ValueError("the ballistic coefficient must be positive")
    elements = (float(semimajor_axis), float(eccentricity), float(inclination))
    if varies_over_time(activity):
        return _compute_lifetime(
            *elements, float(ballistic_coefficient), activity, start, float(horizon)
        )
    # the horizon at a coefficient of 1, up to a power of 2, so that spacecraft
    # of similar masses share it
    unit_horizon = 2.0 ** math.ceil(math.log2(horizon / ballistic_coefficient))
    lifetime = ballistic_coefficient * _compute_lifetime(
        *elements, 1.0, activity, None, unit_horizon
    )
    return lifetime if lifetime <= horizon else math.inf


@lru_cache(maxsize=4096)
def _compute_lifetime(
    semimajor_axis: float,
    eccentricity: float,
    inclination: float,
    ballistic_coefficient: float,
    activity: SolarActivity,
    start: datetime | None,
    horizon: float,
) -> float:
    """
    Computes the lifetime of an orbit (see `compute_lifetime`), cached.
    """
    # pylint: disable=too-many-positional-arguments
    return compute_orbit_lifetime(
        semimajor_axis,
        eccentricity,
        inclination,
        ballistic_coefficient,
        activity=activity,
        start=start,
        horizon=horizon,
    )
