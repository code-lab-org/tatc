"""
The parking orbits of the spares of a mission (see `SparesPolicy` and `JointResupply`): how
they drift under the planes of a deployment, and when they are in line with each.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime
from itertools import accumulate
from typing import TYPE_CHECKING, Any, NamedTuple

from ...constants import EARTH_MEAN_RADIUS, JULIAN_YEAR_S
from ...schemas import Satellite
from ...sizing.orbits import MAX_ECCENTRICITY
from ...sizing.transfers import SAME_INCLINATION
from ...utils.orbital import compute_j2_raan_rate, semimajor_axis_to_orbit_period
from ..nodes import Infeasible
from .resupply import SparesPolicy

if TYPE_CHECKING:
    from .events import PlannedPlane
    from .mission import Capability

_TURN = 2 * math.pi


def get_parking_drift(
    altitude: float,
    inclination: float,
    parking_altitude: float,
    eccentricity: float = 0.0,
) -> tuple[float, float]:
    """
    Gets how spares reach a plane from a parking orbit of its inclination.

    Args:
        altitude (float): The altitude of the plane (meters).
        inclination (float): Its inclination (degrees).
        parking_altitude (float): The altitude of the parking orbit (meters), which is
            circular.
        eccentricity (float): The eccentricity of the plane, which is near circular.

    Returns:
        tuple[float, float]: the rate of the right ascension of the parking orbit
            relative to the plane (radians per year), and the time of flight of a
            Hohmann transfer (years), half the period of its ellipse

    Raises:
        Infeasible: If the parking orbit does not drift relative to the plane.
    """
    radius, parking = EARTH_MEAN_RADIUS + altitude, EARTH_MEAN_RADIUS + parking_altitude
    drift = math.radians(
        compute_j2_raan_rate(parking, inclination, 0.0)
        - compute_j2_raan_rate(radius, inclination, eccentricity)
    )
    if abs(drift) * JULIAN_YEAR_S < 1e-9:
        raise Infeasible("the parking orbits do not drift relative to the planes")
    flight = semimajor_axis_to_orbit_period((radius + parking) / 2) / 2
    return drift * JULIAN_YEAR_S, flight / JULIAN_YEAR_S


class Resupply(NamedTuple):
    """Spares that a parking orbit sends to a plane of a mission."""

    time: float
    """float: When they were sent: when they are ordered, if the parking orbit
    reserves them, or else when it is in line with the plane (years from the start
    of development)."""
    arrival: float
    """float: When they arrive in the plane (years)."""
    parking: int
    """int: The parking orbit (its index, in the order of the types)."""
    plane: int
    """int: The plane (its index)."""
    satellites: int
    """int: The number of spares."""


@dataclass(frozen=True)
class ParkingOrbit:
    """A parking orbit of a deployment, and how it drifts under its planes."""

    kind: Any
    """Any: The type of its satellites."""
    plane: int
    """int: The first plane of the type (its index)."""
    policy: SparesPolicy
    """SparesPolicy: The policy of its spares."""
    offsets: dict[int, float]
    """dict[int, float]: Its right ascension relative to each plane at the first
    launch (radians), by plane."""
    drifts: dict[int, float]
    """dict[int, float]: The rate of its right ascension relative to each plane
    (radians per year), by plane."""
    flights: dict[int, float]
    """dict[int, float]: The time of flight to each plane (years), by plane."""
    orbit: int = 0
    """int: The index of its orbit, which the types of a `JointResupply` share, each with
    a stock of its own there."""

    def wait(self, plane: int, time: float, again: bool = False) -> float:
        """
        Gets the time until it is in line with a plane.

        Args:
            plane (int): The plane.
            time (float): The time (years after the first launch).
            again (bool): Whether it is in line with the plane now, for the next
                time.

        Returns:
            float: the time (years)
        """
        drift = self.drifts[plane]
        cycle = _TURN / abs(drift)
        if again:
            return cycle
        angle = self.offsets[plane] + drift * time
        return ((-math.copysign(1.0, drift) * angle) % _TURN) / abs(drift)


def _get_node(elements: Any, date: datetime) -> float:
    """Gets the right ascension of an orbit at a date (radians)."""
    rate = compute_j2_raan_rate(
        float(elements.get_semimajor_axis()),
        elements.inclination,
        elements.eccentricity,
    )
    since = (date - elements.epoch).total_seconds()
    return math.radians(elements.ra_of_asc_node + rate * since)


def _get_parking(
    kind: Any,
    policy: SparesPolicy,
    orbits: dict[int, Any],
    date: datetime,
    lead: Any = None,
    orbit: int = 0,
) -> list[ParkingOrbit]:
    """
    Gets the parking orbits of a type of satellite, equally spaced in right ascension
    from its first plane at the first launch, whose planes have given orbits, or from that
    of another type with which it shares them (the lead), from an index.
    """
    elements = {
        plane: orbit.to_gp_orbit().elements[0] for plane, orbit in orbits.items()
    }
    first = min(elements)
    lead = elements[first] if lead is None else lead.to_gp_orbit().elements[0]
    inclination = lead.inclination
    start = _get_node(lead, date)
    nodes, drifts, flights = {}, {}, {}
    for plane, item in elements.items():
        if abs(item.inclination - inclination) > SAME_INCLINATION:
            raise ValueError(
                "parking orbits need planes of one inclination (of every type that "
                + f"shares them), and those of type {kind!r} are not"
            )
        if item.eccentricity > MAX_ECCENTRICITY:
            raise ValueError(
                "parking orbits need planes of near-circular orbits, and those of "
                + f"type {kind!r} are not"
            )
        radius = float(item.get_semimajor_axis())
        drifts[plane], flights[plane] = get_parking_drift(
            radius - EARTH_MEAN_RADIUS,
            item.inclination,
            policy.parking_altitude,
            item.eccentricity,
        )
        if policy.flight_years is not None:
            flights[plane] = policy.flight_years
        nodes[plane] = _get_node(item, date)
    count = policy.parking_orbits
    return [
        ParkingOrbit(
            kind,
            first,
            policy,
            {
                plane: start + _TURN * index / count - node
                for plane, node in nodes.items()
            },
            drifts,
            flights,
            orbit=orbit + index,
        )
        for index in range(count)
    ]


def plan_parking(
    policies: dict[Any, SparesPolicy],
    planes: Sequence[PlannedPlane],
    capability: Capability | None,
    shared: bool = False,
) -> list[ParkingOrbit]:
    """
    Plans the parking orbits of a deployment.

    Args:
        policies (dict[Any, SparesPolicy]): The policy of each type of satellite.
        planes (Sequence[PlannedPlane]): The planes.
        capability (Capability | None): The capability of their satellites, whose
            orbits are those of the planes.
        shared (bool): Whether the types share the parking orbits (see
            `JointResupply`), which are then from the first plane of the first type.

    Returns:
        list[ParkingOrbit]: the parking orbits of each type (that has satellites) in
            turn (also if they share them)

    Raises:
        ValueError: If the satellites are not given, or the planes of a type differ
            in inclination or are not near circular.
        Infeasible: If the parking orbits do not drift relative to the planes.
    """
    if not any(policy.parking_orbits for policy in policies.values()):
        return []
    if capability is None or not all(
        isinstance(satellite, Satellite) for satellite in capability.satellites
    ):
        raise ValueError(
            "parking orbits need the satellites of a capability, not their names"
        )
    if len(capability.satellites) != sum(plane.satellites for plane in planes):
        raise ValueError("the satellites are not those of the planes")
    starts = [0, *accumulate(plane.satellites for plane in planes)]
    date = (
        capability.period[0]
        if capability.period is not None
        else capability.satellites[0].orbit.to_gp_orbit().elements[0].epoch
    )
    parking: list[ParkingOrbit] = []
    lead = None
    for kind, policy in policies.items():
        if policy.parking_orbits:
            orbits = {
                index: capability.satellites[starts[index]].orbit
                for index, plane in enumerate(planes)
                if plane.kind == kind and plane.satellites > 0
            }
            if orbits:
                first = 0 if shared else len(parking)
                parking.extend(_get_parking(kind, policy, orbits, date, lead, first))
                if shared and lead is None:
                    lead = orbits[min(orbits)]
    return parking
