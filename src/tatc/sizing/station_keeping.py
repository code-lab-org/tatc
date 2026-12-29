"""
Station-keeping: the velocity to hold orbits against the pull of the Moon and
the Sun and the shape of the Earth, which dominate above low Earth orbit.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime
from functools import lru_cache

from pydantic import BaseModel, ConfigDict, Field, computed_field

from .._core.time import as_aware, get_elapsed_time
from ..constants import (
    EARTH_EQUATORIAL_RADIUS,
    EARTH_J2,
    EARTH_MEAN_RADIUS,
    EARTH_MU,
    EARTH_SIDEREAL_DAY_S,
)
from ..schemas.orbit import AllOrbits
from ..utils.atmosphere import YEAR_S
from ..utils.orbital import mean_motion_to_semimajor_axis
from .orbits import MAX_ECCENTRICITY

GEOSYNCHRONOUS_ALTITUDE = (
    float(mean_motion_to_semimajor_axis(360 / EARTH_SIDEREAL_DAY_S)) - EARTH_MEAN_RADIUS
)
"""float: The altitude (meters above the mean radius) of a circular orbit whose
period is that of the Earth's rotation."""

GEOSYNCHRONOUS_TOLERANCE = 200e3
"""float: The largest difference (meters) of the mean altitude of a geosynchronous
orbit from `GEOSYNCHRONOUS_ALTITUDE`: that of the region protected from debris
(ITU-R S.1003-2)."""

_SUN_MU = 1.32712440018e20
"""The gravitational parameter (m^3/s^2) of the Sun."""

_MOON_MU = 4.9028e12
"""The gravitational parameter (m^3/s^2) of the Moon."""

_ASTRONOMICAL_UNIT = 1.495978707e11
"""The astronomical unit (meters)."""

_MOON_SEMIMAJOR_AXIS, _MOON_ECCENTRICITY = 384.399e6, 0.0549
"""The semimajor axis (meters) and eccentricity of the Moon's orbit."""

_MOON_INCLINATION = math.radians(5.145)
"""The inclination (radians) of the Moon's orbit to the ecliptic."""

_OBLIQUITY = math.radians(23.4393)
"""The obliquity (radians) of the ecliptic."""

_J2000_TIMESTAMP = 946728000.0
"""The POSIX timestamp (seconds) of the epoch J2000."""

_STEP = 5.0
"""The longest step (days) of drifts, short beside the half year over which the
pull of the Sun varies."""

_STEP_ANGLE = 10.0
"""The largest angle (degrees) that the Earth's oblateness turns the node or the
perigee in a step."""

_FLAT_INCLINATION = math.radians(0.5)
"""The inclination (radians) below which an orbit is held as an equatorial one: any
tilt of its plane is corrected, rather than the change of its inclination alone, as
its node would drift fast to where its inclination grows the most."""

_HARMONICS = {
    # degree, order: normalized C and S (EGM2008), and the associated Legendre
    # function at the equator
    (2, 2): (2.43938e-6, -1.40027e-6, 3.0),
    (3, 1): (2.03046e-6, 2.48200e-7, -1.5),
    (3, 3): (7.21321e-7, 1.41435e-6, 15.0),
    (4, 2): (3.50670e-7, 6.62571e-7, -7.5),
    (4, 4): (-1.88482e-7, 3.08827e-7, 105.0),
}
"""The harmonics of the Earth's gravity that vary with longitude and move
geostationary satellites (N. K. Pavlis et al., "The development and evaluation of
the Earth Gravitational Model 2008", 2012)."""

_Vector = tuple[float, float, float]


class StationKeeping(BaseModel):
    """
    Which elements of an orbit a spacecraft holds over its life, against the
    pull of the Moon and the Sun and the Earth's oblateness (see
    `compute_station_keeping`). Drag is apart (see `compute_delta_v_budget`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    inclination: bool = Field(
        True,
        description="Whether to hold the inclination (as the north-south "
        + "station-keeping of a geostationary satellite does). The node is left "
        + "to drift.",
    )
    perigee: bool = Field(
        True,
        description="Whether to hold the eccentricity and the argument of perigee "
        + "of an orbit that is not near-circular (such as a Molniya orbit, to keep "
        + "its apogee over its latitude). Away from the critical inclination, the "
        + "Earth's oblateness turns the perigee fast, and holding it may need more "
        + "velocity than is practical.",
    )
    longitude: bool = Field(
        True,
        description="Whether to hold the longitude of a near-circular "
        + "geosynchronous orbit (east-west station-keeping).",
    )
    other: float = Field(
        0.0,
        ge=0,
        description="The velocity (meters per second) each year of other "
        + "station-keeping, such as against the pressure of sunlight.",
    )


class StationKeepingBudget(BaseModel):
    """
    The velocity (meters per second) of the station-keeping of a spacecraft
    over its life (see `compute_station_keeping`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    inclination: float = Field(0.0, ge=0, description="To hold its inclination.")
    perigee: float = Field(
        0.0, ge=0, description="To hold its eccentricity and argument of perigee."
    )
    longitude: float = Field(0.0, ge=0, description="To hold its longitude.")
    other: float = Field(0.0, ge=0, description="For other station-keeping.")

    @computed_field  # type: ignore[prop-decorator]
    @property
    def total(self) -> float:
        """float: The total velocity (meters per second)."""
        return self.inclination + self.perigee + self.longitude + self.other


def is_geosynchronous(orbit: AllOrbits) -> bool:
    """
    Gets whether an orbit is near-circular (see `MAX_ECCENTRICITY`) and within
    200 km of the altitude of geosynchronous orbits.

    Args:
        orbit (AllOrbits): The orbit.

    Returns:
        bool: Whether it is geosynchronous.
    """
    altitude = orbit.get_semimajor_axis() - EARTH_MEAN_RADIUS
    return bool(
        orbit.get_eccentricity() <= MAX_ECCENTRICITY
        and abs(altitude - GEOSYNCHRONOUS_ALTITUDE) <= GEOSYNCHRONOUS_TOLERANCE
    )


def compute_station_keeping(
    orbit: AllOrbits,
    duration: float,
    station_keeping: StationKeeping | None = None,
    start: datetime | None = None,
) -> StationKeepingBudget:
    """
    Computes the velocity to hold an orbit for a duration against the
    perturbations that move it steadily: the pull of the Moon and the Sun and
    the Earth's oblateness (J2), averaged over revolutions (and that of the Moon
    over its month), and for a geosynchronous orbit, the variation of the Earth's
    gravity with longitude. The node drifts freely, as does the argument of perigee
    if it is not held (the eccentricity is taken as it is), and the drift of the
    elements held is corrected each year. An orbit inclined by less than 0.5 degrees
    is held as an equatorial one, against a tilt of its plane in any direction, whose
    nodes are where its plane tilts.

    A drift of the inclination by `di` takes `h di / r`, for the orbit's specific
    angular momentum `h` and the farther of its nodes at radius `r` (which varies
    as a perigee that is not held turns). A drift of
    the eccentricity by `de` and of the argument of perigee by `dw` takes
    `sqrt(mu / p) hypot(de, e dw) / 2`, for its semilatus rectum `p`, by pairs of
    burns along the velocity that leave its period as it is: the least possible
    for a change of eccentricity, and at most 15% above the least for one of the
    perigee at the eccentricity of a Molniya orbit (0.72). The longitude of a
    geosynchronous orbit takes the acceleration along the equator there, up to 2
    meters per second each year, reduced for the inclination by the square of
    `(1 + cos(i)) / 2`, which is that of its largest term. The longitude of an
    eccentric orbit is not included: for a semisynchronous or geosynchronous
    orbit it is a few meters per second each year at most (see
    `StationKeeping.other`).

    The drift of the inclination of a geostationary orbit varies from 0.75 to
    0.95 degrees each year with the Moon's node, over 18.6 years, as ITU-R S.484-3
    gives.

    Args:
        orbit (AllOrbits): The orbit.
        duration (float): The duration (years).
        station_keeping (StationKeeping | None): Which elements to hold, or
            `None` for all.
        start (datetime.datetime | None): The start, by default the epoch of the
            orbit.

    Returns:
        StationKeepingBudget: The velocity.

    Raises:
        ValueError: If the duration is negative or not finite.

    Example:
        A geostationary satellite for 15 years::

            from tatc.schemas import GeosynchronousOrbit
            from tatc.sizing import compute_station_keeping

            budget = compute_station_keeping(GeosynchronousOrbit(longitude=-75), 15)
            print(budget.inclination, budget.longitude)  # meters per second
    """
    if not 0 <= duration < math.inf:
        raise ValueError(
            f"the duration must be finite and not negative, not {duration}"
        )
    held = StationKeeping() if station_keeping is None else station_keeping
    epoch = orbit.get_epoch()
    start = epoch if start is None else as_aware(start, "start")
    eccentricity = float(orbit.get_eccentricity())
    inclination_delta_v = perigee_delta_v = 0.0
    perigee = held.perigee and eccentricity > MAX_ECCENTRICITY
    if held.inclination or perigee:
        inclination_delta_v, perigee_delta_v = _compute_holding_delta_v(
            float(orbit.get_semimajor_axis()),
            eccentricity,
            float(orbit.get_inclination()),
            float(orbit.get_right_ascension_ascending_node()),
            float(orbit.get_perigee_argument()),
            epoch,
            start,
            float(duration),
            perigee,
        )
    longitude_delta_v = 0.0
    if held.longitude and is_geosynchronous(orbit):
        longitude_delta_v = (
            abs(_get_longitude_acceleration(_get_mean_longitude(orbit)))
            * ((1 + math.cos(math.radians(orbit.get_inclination()))) / 2) ** 2
            * duration
            * YEAR_S
        )
    return StationKeepingBudget(
        inclination=inclination_delta_v if held.inclination else 0.0,
        perigee=perigee_delta_v if perigee else 0.0,
        longitude=longitude_delta_v,
        other=held.other * duration,
    )


def _get_mean_longitude(orbit: AllOrbits) -> float:
    """
    Gets the mean longitude (degrees) of a geosynchronous orbit at its epoch:
    its mean argument of latitude and node, from the Earth's rotation.
    """
    days = (orbit.get_epoch().timestamp() - _J2000_TIMESTAMP) / 86400
    rotation = 280.46061837 + 360.98564736629 * days
    return (
        float(
            orbit.get_right_ascension_ascending_node()
            + orbit.get_perigee_argument()
            + orbit.get_mean_anomaly()
            - rotation
        )
        % 360
    )


def _get_longitude_acceleration(longitude: float) -> float:
    """
    Gets the eastward acceleration (m/s^2) of a geostationary satellite at a
    longitude (degrees) by the harmonics of the Earth's gravity.
    """
    radius = EARTH_MEAN_RADIUS + GEOSYNCHRONOUS_ALTITUDE
    angle = math.radians(longitude)
    total = 0.0
    for (degree, order), (cosine, sine, legendre) in _HARMONICS.items():
        norm = math.sqrt(
            2
            * (2 * degree + 1)
            * math.factorial(degree - order)
            / math.factorial(degree + order)
        )
        total += (
            (EARTH_EQUATORIAL_RADIUS / radius) ** degree
            * legendre
            * norm
            * order
            * (sine * math.cos(order * angle) - cosine * math.sin(order * angle))
        )
    return EARTH_MU / radius**2 * total


def _cross(u: _Vector, v: _Vector) -> _Vector:
    """Gets the cross product of vectors."""
    return (
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    )


def _dot(u: _Vector, v: _Vector) -> float:
    """Gets the dot product of vectors."""
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def _get_attractors(days: float) -> tuple[tuple[float, float, _Vector], ...]:
    """
    Gets the pull of the Sun, and of the Moon averaged over its month, at a
    number of days from J2000, as the terms `(p, q, u)` of the matrix `p I + q u
    u'`: the mean of `mu n n' / r ** 3`, for the direction `n` and distance `r` of
    a body of gravitational parameter `mu`.
    """
    # the Sun: Vallado, "Fundamentals of Astrodynamics and Applications", 4th
    # ed., 2013, algorithm 29
    centuries = days / 36525
    anomaly = math.radians(357.5291092 + 35999.05034 * centuries)
    longitude = math.radians(
        280.460
        + 36000.771 * centuries
        + 1.914666471 * math.sin(anomaly)
        + 0.019994643 * math.sin(2 * anomaly)
    )
    distance = _ASTRONOMICAL_UNIT * (
        1.000140612
        - 0.016708617 * math.cos(anomaly)
        - 0.000139589 * math.cos(2 * anomaly)
    )
    cosine, sine = math.cos(_OBLIQUITY), math.sin(_OBLIQUITY)
    sun = (
        math.cos(longitude),
        cosine * math.sin(longitude),
        sine * math.sin(longitude),
    )
    # the normal of the Moon's orbit, whose node on the ecliptic regresses
    node = math.radians(125.0445 - 0.0529538083 * days)
    x = math.sin(_MOON_INCLINATION) * math.sin(node)
    y = -math.sin(_MOON_INCLINATION) * math.cos(node)
    z = math.cos(_MOON_INCLINATION)
    moon = (x, cosine * y - sine * z, sine * y + cosine * z)
    pull = _MOON_MU / (2 * _MOON_SEMIMAJOR_AXIS**3 * (1 - _MOON_ECCENTRICITY**2) ** 1.5)
    return (0.0, _SUN_MU / distance**3, sun), (pull, -pull, moon)


def _get_vector_rates(
    semimajor_axis: float, momentum: _Vector, eccentricity: _Vector, days: float
) -> tuple[_Vector, _Vector]:
    """
    Gets the rates (per second), averaged over a revolution, of the vectors of an
    orbit: along its angular momentum, of magnitude `sqrt(1 - e ** 2)`, and toward
    its perigee, of magnitude `e`. They are those of the averaged disturbing
    function `R` of the Earth's oblateness and the pull of the Moon and the Sun
    (to the second degree of the ratio of distances): `(j x dR/dj + e x dR/de) /
    sqrt(mu a)` and `(e x dR/dj + j x dR/de) / sqrt(mu a)` (S. Tremaine, J. Touma,
    and F. Namouni, "Satellite dynamics on the Laplace surface", 2009).
    """
    size = math.sqrt(_dot(momentum, momentum))
    scale = EARTH_MU * EARTH_J2 * EARTH_EQUATORIAL_RADIUS**2 / (4 * semimajor_axis**3)
    along = scale * (3 / size**5 - 15 * momentum[2] ** 2 / size**7)
    by_momentum = [along * value for value in momentum]
    by_momentum[2] += scale * 6 * momentum[2] / size**5
    by_eccentricity = [0.0, 0.0, 0.0]
    square = semimajor_axis**2
    for constant, factor, direction in _get_attractors(days):
        trace = 3 * constant + factor
        momentum_part = factor * _dot(direction, momentum)
        eccentricity_part = factor * _dot(direction, eccentricity)
        for k in range(3):
            by_momentum[k] -= (
                1.5 * square * (constant * momentum[k] + momentum_part * direction[k])
            )
            by_eccentricity[k] += square * (
                7.5 * (constant * eccentricity[k] + eccentricity_part * direction[k])
                - 3 * trace * eccentricity[k]
            )
    to_momentum = (by_momentum[0], by_momentum[1], by_momentum[2])
    to_eccentricity = (by_eccentricity[0], by_eccentricity[1], by_eccentricity[2])
    unit = math.sqrt(EARTH_MU * semimajor_axis)
    first, second = _cross(momentum, to_momentum), _cross(eccentricity, to_eccentricity)
    third, fourth = _cross(eccentricity, to_momentum), _cross(momentum, to_eccentricity)
    return (
        (
            (first[0] + second[0]) / unit,
            (first[1] + second[1]) / unit,
            (first[2] + second[2]) / unit,
        ),
        (
            (third[0] + fourth[0]) / unit,
            (third[1] + fourth[1]) / unit,
            (third[2] + fourth[2]) / unit,
        ),
    )


def _get_drift_rates(
    elements: tuple[float, float, float, float, float], days: float
) -> tuple[float, float, float, float]:
    """
    Gets the rates (radians, or eccentricity, per second) at which an orbit's
    (semimajor axis in meters, eccentricity, inclination, node, and argument of
    perigee in radians) plane tilts about its line of nodes and across it, and of
    its eccentricity, and perigee in its plane (from a fixed direction), at a
    number of days from J2000.
    """
    semimajor_axis, eccentricity, inclination, node, perigee = elements
    cos_i, sin_i = math.cos(inclination), math.sin(inclination)
    to_node = (math.cos(node), math.sin(node), 0.0)
    normal = (sin_i * to_node[1], -sin_i * to_node[0], cos_i)
    ahead = _cross(normal, to_node)  # of the node, by a right angle
    cos_w, sin_w = math.cos(perigee), math.sin(perigee)
    to_perigee = tuple(cos_w * to_node[k] + sin_w * ahead[k] for k in range(3))
    across = _cross(normal, to_perigee)  # type: ignore[arg-type]
    size = math.sqrt(1 - eccentricity**2)
    momentum_rate, eccentricity_rate = _get_vector_rates(
        semimajor_axis,
        (size * normal[0], size * normal[1], size * normal[2]),
        tuple(eccentricity * value for value in to_perigee),  # type: ignore[arg-type]
        days,
    )
    return (
        # the normal moves away from the direction ahead of the node
        -_dot(momentum_rate, ahead) / size,
        _dot(momentum_rate, to_node) / size,
        _dot(eccentricity_rate, to_perigee),  # type: ignore[arg-type]
        _dot(eccentricity_rate, across) / eccentricity if eccentricity > 0 else 0.0,
    )


@lru_cache(maxsize=4096)
def _compute_holding_delta_v(
    semimajor_axis: float,
    eccentricity: float,
    inclination: float,
    node: float,
    perigee: float,
    epoch: datetime,
    start: datetime,
    duration: float,
    hold_perigee: bool,
) -> tuple[float, float]:
    """
    Computes the velocities to hold the inclination, and the eccentricity and
    argument of perigee, of an orbit (in degrees) over a duration (see
    `compute_station_keeping`), cached for the many spacecraft that share orbits.
    The argument of perigee turns (from the epoch) unless it is held.
    """
    # pylint: disable=too-many-positional-arguments,too-many-locals
    tilt, turn = math.radians(inclination), math.radians(perigee)
    is_flat = tilt < _FLAT_INCLINATION
    if is_flat:
        tilt = 0.0
    momentum = 1 - eccentricity**2
    oblateness = (
        1.5
        * EARTH_J2
        * math.sqrt(EARTH_MU / semimajor_axis**3)
        * (EARTH_EQUATORIAL_RADIUS / (semimajor_axis * momentum)) ** 2
    )
    precession = -oblateness * math.cos(tilt)
    elapsed = get_elapsed_time(epoch, start).total_seconds()
    angle = math.radians(node) + precession * elapsed
    if not hold_perigee:
        turn += oblateness * (2 - 2.5 * math.sin(tilt) ** 2) * elapsed
    days = (start.timestamp() - _J2000_TIMESTAMP) / 86400
    # the speed scale of its burns
    speed = math.sqrt(EARTH_MU / (semimajor_axis * momentum))
    longest = min(_STEP, math.radians(_STEP_ANGLE) / max(2 * oblateness, 1e-12) / 86400)
    total_tilt = total_perigee = 0.0
    years = math.ceil(duration)
    for year in range(years):
        length = min(1.0, duration - year) * YEAR_S / 86400
        steps = max(1, math.ceil(length / longest))
        step = length / steps
        # the drift of the year: of the plane, eccentricity, and perigee
        drift_x = drift_y = drift_e = drift_w = 0.0
        for k in range(steps):
            middle = days + (k + 0.5) * step
            about, over, stretch, turning = _get_drift_rates(
                (semimajor_axis, eccentricity, tilt, angle, turn), middle
            )
            seconds = step * 86400
            if is_flat:
                # its normal moves from near the pole in any direction, about which
                # the oblateness turns it as it does the node: its drift adds up
                # in axes that turn with the node
                drift_x += about * seconds
                drift_y += over * seconds
                node_change = precession * seconds
            else:
                # by a burn at the farther of its nodes
                farther = 1 - eccentricity * abs(math.cos(turn))
                drift_x += about * seconds * farther
                node_change = over * seconds / math.sin(tilt)
            angle += node_change
            perigee_change = turning * seconds - math.cos(tilt) * node_change
            if not hold_perigee:
                turn += perigee_change
            drift_e += stretch * seconds
            drift_w += perigee_change
        days += length
        if is_flat:
            # by a burn on the axis of its tilt, whose angle from the node is
            # arbitrary, as its node is
            axis = math.atan2(drift_y, drift_x)
            farther = 1 - eccentricity * abs(math.cos(axis - turn))
            total_tilt += farther * math.hypot(drift_x, drift_y)
        else:
            total_tilt += abs(drift_x)
        total_perigee += math.hypot(drift_e, eccentricity * drift_w)
    return speed * total_tilt, speed / 2 * total_perigee
