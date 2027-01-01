"""
The spares of a mission by reorder points: those of each plane, resupplied in orders
from the ground or from parking orbits that drift under the planes (see
`RestorationPolicy.resupply` and `SparesPolicy`), as a part of the simulation of the
mission (see `Deployment.simulate`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections import deque
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime
from itertools import accumulate
from typing import TYPE_CHECKING, Any, NamedTuple

from ...constants import EARTH_MEAN_RADIUS, JULIAN_YEAR_S
from ...schemas import Satellite
from ...sizing.transfers import SAME_INCLINATION
from ...utils.orbital import compute_j2_raan_rate, semimajor_axis_to_orbit_period
from ..nodes import Infeasible

if TYPE_CHECKING:
    from .deployment import Deployment
    from .events import Launch, PlannedPlane
    from .mission import Capability
    from .spares import SparesPolicy

_TURN = 2 * math.pi


def get_parking_drift(
    altitude: float, inclination: float, parking_altitude: float
) -> tuple[float, float]:
    """
    Gets how spares reach a plane from a parking orbit of its inclination.

    Args:
        altitude (float): The altitude of the plane (meters).
        inclination (float): Its inclination (degrees).
        parking_altitude (float): The altitude of the parking orbit (meters).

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
        - compute_j2_raan_rate(radius, inclination, 0.0)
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


def _get_parking(
    kind: Any, policy: SparesPolicy, orbits: dict[int, Any], date: datetime
) -> list[ParkingOrbit]:
    """
    Gets the parking orbits of a type of satellite, equally spaced in right ascension
    from its first plane at the first launch, whose planes have given orbits.
    """
    elements = {
        plane: orbit.to_gp_orbit().elements[0] for plane, orbit in orbits.items()
    }
    first = min(elements)
    inclination = elements[first].inclination
    nodes, drifts, flights = {}, {}, {}
    for plane, item in elements.items():
        if abs(item.inclination - inclination) > SAME_INCLINATION:
            raise ValueError(
                "parking orbits need planes of one inclination, and those of type "
                + f"{kind!r} are not"
            )
        radius = float(item.get_semimajor_axis())
        drifts[plane], flights[plane] = get_parking_drift(
            radius - EARTH_MEAN_RADIUS, item.inclination, policy.parking_altitude
        )
        rate = compute_j2_raan_rate(radius, item.inclination, item.eccentricity)
        since = (date - item.epoch).total_seconds()
        nodes[plane] = math.radians(item.ra_of_asc_node + rate * since)
    count = policy.parking_orbits
    return [
        ParkingOrbit(
            kind,
            first,
            policy,
            {
                plane: nodes[first] + _TURN * index / count - node
                for plane, node in nodes.items()
            },
            drifts,
            flights,
        )
        for index in range(count)
    ]


def plan_parking(
    policies: dict[Any, SparesPolicy],
    planes: Sequence[PlannedPlane],
    capability: Capability | None,
) -> list[ParkingOrbit]:
    """
    Plans the parking orbits of a deployment.

    Args:
        policies (dict[Any, SparesPolicy]): The policy of each type of satellite.
        planes (Sequence[PlannedPlane]): The planes.
        capability (Capability | None): The capability of their satellites, whose
            orbits are those of the planes.

    Returns:
        list[ParkingOrbit]: the parking orbits of each type in turn

    Raises:
        ValueError: If the satellites are not given, or the planes of a type differ
            in inclination.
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
    parking = []
    for kind, policy in policies.items():
        if policy.parking_orbits:
            orbits = {
                index: capability.satellites[starts[index]].orbit
                for index, plane in enumerate(planes)
                if plane.kind == kind and plane.satellites > 0
            }
            parking.extend(_get_parking(kind, policy, orbits, date))
    return parking


def check_orders(
    policy: SparesPolicy, plane: int, satellites: int, capacity: float
) -> None:
    """
    Checks the orders of spares of a plane.

    Args:
        policy (SparesPolicy): The policy.
        plane (int): The plane.
        satellites (int): Its satellites.
        capacity (float): The most satellites of a launch.

    Raises:
        ValueError: If the plane orders spares only without satellites.
        Infeasible: If an order from the ground exceeds the capacity of a launch.
    """
    if policy.reorder <= -satellites:
        raise ValueError(
            f"plane {plane} must order spares before all its satellites fail"
        )
    if policy.launch_size > capacity:
        raise Infeasible(
            f"orders of {policy.launch_size} spares exceed the capacity of a launch "
            + f"({capacity:g})",
            violation=policy.launch_size - capacity,
        )


class Stocks:
    """
    The spares of a mission as it is simulated: in its planes and parking orbits,
    ordered, and needed. An inventory position is the spares on hand, less the
    failures (or orders) that wait for them, plus those ordered.

    Args:
        simulation (Any): The simulation of the mission, which produces, books, and
            launches what they order.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(self, simulation: Any):
        self.simulation = simulation
        deployment: Deployment = simulation.deployment
        self.begin, self.end = deployment.begin, simulation.end
        self.history = simulation.history
        self.policies = [
            deployment.policy.resupply_of(plane.kind) for plane in deployment.planes
        ]
        count = len(deployment.planes)
        # the positions of each plane that wait for a spare (and when they failed), the
        # spares ordered (or launched with the plane) that have not arrived, and the
        # orders that wait for a parking orbit in line with the plane
        self.waiting: list[deque[tuple[int, float]]] = [deque() for _ in range(count)]
        self.ordered = [0] * count
        self.seeking = [0] * count
        # the orders of planes on hand in each parking orbit, those that wait for
        # them (by plane), and the orders of the parking orbit from the ground
        self.parking = deployment.parking
        self.units = [0] * len(self.parking)
        self.since = [self.begin] * len(self.parking)
        self.owed: list[deque[int]] = [deque() for _ in self.parking]
        self.coming = [0] * len(self.parking)

    # --- planes

    def start(self, time: float) -> None:
        """The parking orbits order their first spares, at the first launch."""
        for parking in range(len(self.parking)):
            self.order_parking(time, parking)

    def expect(self, launches: Sequence[Launch]) -> None:
        """Planned launches carry the first spares of planes."""
        for launch in launches:
            built = self.simulation.deployment.planes[launch.plane].satellites
            spares = launch.first + launch.satellites - max(built, launch.first)
            if launch.purpose == "deployment" and spares > 0:
                self.ordered[launch.plane] += spares

    def request(self, time: float, plane: int, position: int) -> None:
        """The satellite of a position is known to have failed, which takes a spare
        of its plane, or waits for one."""
        self.waiting[plane].append(
            (position, self.simulation.failed_at(plane, position))
        )
        self.fill(time, plane)
        self.order(time, plane)

    def fill(self, time: float, plane: int) -> None:
        """The spares of a plane take the places that wait for them."""
        self._forget(plane)
        waiting = self.waiting[plane]
        while waiting and self.simulation.spares[plane] > 0:
            self.simulation.use_spare(time, plane, waiting.popleft()[0])

    def _forget(self, plane: int) -> None:
        """Positions that were restored otherwise, as by their planned replacement,
        no longer wait."""
        self.waiting[plane] = deque(
            (position, failed)
            for position, failed in self.waiting[plane]
            if self.simulation.failed_at(plane, position) == failed
        )

    def order(self, time: float, plane: int) -> None:
        """A plane orders spares while its inventory position is at its reorder
        point, unless they would be launched after the end of the mission."""
        if plane in self.simulation.retired:
            return
        policy = self.policies[plane]
        self._forget(plane)
        while (
            self.simulation.spares[plane]
            - len(self.waiting[plane])
            + self.ordered[plane]
            <= policy.reorder
        ):
            if not policy.parking_orbits:
                if not self.simulation.order_spares(time, plane, policy.order):
                    return
                self.ordered[plane] += policy.order
                continue
            self.ordered[plane] += policy.order
            if policy.reserve:
                self._reserve(time, plane)
            else:
                self.seeking[plane] += 1
                if self.seeking[plane] == 1:
                    self._seek(time, plane)

    def arrive(self, time: float, plane: int, count: int) -> None:
        """Spares ordered arrive in a plane."""
        self.ordered[plane] -= count
        self.simulation.store_spares(time, plane, count)

    def lose(self, time: float, plane: int, count: int) -> None:
        """The launch of spares to a plane fails, which orders others once it is
        known."""
        self.ordered[plane] -= count
        self._later(time, "order", plane)

    def _later(self, time: float, action: str, *payload: Any) -> None:
        known = time + max(self.simulation.policy.detection_years, 1e-6)
        self.simulation.push_stocks(known, action, *payload)

    # --- parking orbits

    def _wait(self, time: float, plane: int, parking: int, again: bool = False):
        """The time for a parking orbit to drift to a plane."""
        return self.parking[parking].wait(plane, time - self.begin, again)

    def _of(self, plane: int) -> list[int]:
        """The parking orbits of a plane."""
        kind = self.simulation.deployment.planes[plane].kind
        return [k for k, item in enumerate(self.parking) if item.kind == kind]

    def _reserve(self, time: float, plane: int) -> None:
        """An order of a plane reserves spares of the parking orbit with any that
        first drifts to it, or waits for those of the first."""
        orbits = sorted(self._of(plane), key=lambda k: self._wait(time, plane, k))
        parking = next((k for k in orbits if self.units[k] > 0), None)
        if parking is None:
            parking = orbits[0]
            self.owed[parking].append(plane)
        else:
            self._send(time, parking, plane, self._wait(time, plane, parking))
        self.order_parking(time, parking)

    def _seek(self, time: float, plane: int, after: int | None = None) -> None:
        """The orders of a plane wait for the next parking orbit in line with it."""
        waits = {k: self._wait(time, plane, k, k == after) for k in self._of(plane)}
        parking = min(waits, key=waits.__getitem__)
        self.simulation.push_stocks(time + waits[parking], "align", plane, parking)

    def align(self, time: float, plane: int, parking: int) -> None:
        """A parking orbit in line with a plane sends the spares that it has."""
        if plane in self.simulation.retired:
            return
        while self.seeking[plane] > 0 and self.units[parking] > 0:
            self.seeking[plane] -= 1
            self._send(time, parking, plane, 0.0)
        if self.seeking[plane] > 0:
            self._seek(time, plane, parking)
        self.order_parking(time, parking)

    def _send(self, time: float, parking: int, plane: int, wait: float) -> None:
        """A parking orbit sends an order to a plane, after its drift to it."""
        self._keep(time, parking, -1)
        arrival = time + wait + self.parking[parking].flights[plane]
        count = self.policies[plane].order
        self.history.resupplies.append(Resupply(time, arrival, parking, plane, count))
        self.history.transits.append((time, min(arrival, self.end), count))
        self.simulation.push_stocks(arrival, "arrive", plane, count)

    def order_parking(self, time: float, parking: int) -> None:
        """A parking orbit orders spares from the ground while its inventory position
        is at its reorder point, unless they would be launched after the end."""
        item = self.parking[parking]
        policy = item.policy
        while (
            self.units[parking]
            - len(self.owed[parking])
            + policy.parking_order * self.coming[parking]
            <= policy.parking_reorder
        ):
            if not self.simulation.order_spares(
                time, item.plane, policy.launch_size, parking
            ):
                return
            self.coming[parking] += 1

    def arrive_parking(
        self, time: float, parking: int, count: int, failed: bool
    ) -> None:
        """A launch of spares reaches a parking orbit, or fails."""
        policy = self.parking[parking].policy
        orders = count // policy.launch_size
        self.coming[parking] -= orders
        if failed:
            self._later(time, "order_parking", parking)
            return
        self._keep(time, parking, orders * policy.parking_order)
        owed = self.owed[parking]
        while owed and self.units[parking] > 0:
            plane = owed.popleft()
            if plane not in self.simulation.retired:
                self._send(time, parking, plane, self._wait(time, plane, parking))

    def _keep(self, time: float, parking: int, change: int) -> None:
        """Changes the orders of planes on hand in a parking orbit."""
        size = self.parking[parking].policy.order
        since, held = self.since[parking], self.units[parking]
        if time > since:
            self.history.stocks.append((since, time, parking, held * size))
            if held > 0:
                self.history.parked.append((since, time, held * size))
        self.units[parking] += change
        self.since[parking] = time

    def finish(self) -> None:
        """Ends the mission."""
        for parking in range(len(self.parking)):
            self._keep(self.end, parking, 0)
