"""
The spares of a mission by reorder points, or by a rule (see `SparesPolicy`,
`OrderPolicy`, and `RestorationPolicy.resupply`): those of each plane, resupplied in orders from the
ground or from parking orbits that drift under the planes, as a part of the
simulation of the mission (see `Deployment.simulate`).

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
from ...sizing.orbits import MAX_ECCENTRICITY
from ...sizing.transfers import SAME_INCLINATION
from ...utils.orbital import compute_j2_raan_rate, semimajor_axis_to_orbit_period
from ..nodes import Infeasible
from .ordering import OrderPolicy, OrderState, PlaneOrder, PlaneStock

if TYPE_CHECKING:
    from .deployment import Deployment
    from .events import Launch, PlannedPlane
    from .mission import Capability

_TURN = 2 * math.pi


def set_counts(instance: Any, *names: str) -> None:
    """
    Sets the fields of counts of a frozen dataclass to integers, as of the
    values of a design (which may be floats).

    Raises:
        ValueError: if a count is not an integer.
    """
    for name in names:
        value = getattr(instance, name)
        if value != int(value):
            raise ValueError(f"{name} must be an integer, not {value}")
        object.__setattr__(instance, name, int(value))


@dataclass(frozen=True)
class SparesPolicy:
    """
    The (s, Q) policies of the spares of a constellation: in each plane, an
    order of `order` spares when its inventory position (spares on hand,
    less failures waiting for them, plus spares ordered) falls to
    `reorder`; and, with parking orbits, in each parking orbit an order of
    `parking_order` orders of the planes when its inventory position (in
    orders of the planes) falls to `parking_reorder`. Without parking orbits
    the planes order from the ground; with them, each order of a plane is
    filled by the parking orbit with spares that first drifts to the plane,
    and the parking orbits order from the ground.

    A reorder point of a plane may be negative, to order only once failures wait
    for spares: with -1 and orders of two, a plane holds at most one spare, and
    orders two when a satellite fails without one.

    A parking orbit reserves the spares of an order of a plane when it is ordered
    (`reserve`), so that it also orders sooner from the ground, as in the study. Or
    else the spares are in its stock until it is in line with the plane, which takes
    what the parking orbit then has (as in Han et al., 2025, "Spare Strategy Analysis
    and Design for Mega Satellite Constellations Using Markov Chain").

    A mission may restore its satellites by such a policy, for what they observe
    with it (see `RestorationPolicy.resupply`).

    Args:
        order (int): The order quantity of each plane (satellites).
        reorder (int): The reorder point of each plane (satellites).
        parking_orbits (int): The parking orbits, equally spaced in right
            ascension, or 0 for none.
        parking_altitude (float | None): The altitude of the parking orbits
            (meters), at the inclination of the planes.
        parking_order (int): The order quantity of each parking orbit (in
            orders of the planes).
        parking_reorder (int): The reorder point of each parking orbit (in
            orders of the planes).
        reserve (bool): Whether the parking orbits reserve the spares of an order
            when it is ordered, or else send those they have once in line with the
            plane.
        flight_years (float | None): The time for spares to rise from a parking orbit
            to a plane in line with it, such as by low thrust, or `None` for that of a
            Hohmann transfer.
    """

    order: int = 1
    reorder: int = 0
    parking_orbits: int = 0
    parking_altitude: float | None = None
    parking_order: int = 1
    parking_reorder: int = 0
    reserve: bool = True
    flight_years: float | None = None

    def __post_init__(self):
        if self.flight_years is not None and not self.flight_years >= 0:
            raise ValueError("flight_years must not be negative")
        set_counts(
            self,
            "order",
            "reorder",
            "parking_orbits",
            "parking_order",
            "parking_reorder",
        )
        if self.order < 1 or self.parking_order < 1:
            raise ValueError("the order quantities must be at least 1")
        if self.parking_reorder < 0:
            raise ValueError("the parking reorder point must not be negative")
        if self.parking_orbits < 0:
            raise ValueError("the parking orbits must not be negative")
        if self.parking_orbits and self.parking_altitude is None:
            raise ValueError("parking orbits need an altitude")
        if self.parking_altitude is not None and self.parking_altitude < 0:
            raise ValueError("the parking altitude must not be negative")

    @property
    def most_spares(self) -> int:
        """int: The most spares of each plane, which has them at its start."""
        return max(self.order + self.reorder, 0)

    @property
    def launch_size(self) -> int:
        """int: The satellites of each launch from the ground."""
        return self.order * (self.parking_order if self.parking_orbits else 1)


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
        list[ParkingOrbit]: the parking orbits of each type (that has satellites) in
            turn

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
    parking = []
    for kind, policy in policies.items():
        if policy.parking_orbits:
            orbits = {
                index: capability.satellites[starts[index]].orbit
                for index, plane in enumerate(planes)
                if plane.kind == kind and plane.satellites > 0
            }
            if orbits:
                parking.extend(_get_parking(kind, policy, orbits, date))
    return parking


def check_orders(
    policy: SparesPolicy | OrderPolicy, plane: int, satellites: int, capacity: float
) -> None:
    """
    Checks the orders of spares of a plane.

    Args:
        policy (SparesPolicy | OrderPolicy): The policy.
        plane (int): The plane.
        satellites (int): Its satellites.
        capacity (float): The most satellites of a launch.

    Raises:
        ValueError: If the plane orders spares only without satellites.
        Infeasible: If an order from the ground exceeds the capacity of a launch.
    """
    if isinstance(policy, OrderPolicy):
        return  # (its orders are split over launches)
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
        # when those of an `OrderPolicy` are expected, the soonest first
        self.expected: list[list[float]] = [[] for _ in range(count)]
        self.reviewed: set[int] = set()
        self.deciding: set[int] = set()  # (those launched)
        # the satellites of each plane on the ground and since when, and when those in
        # production for it are ready, the soonest first: by the index of their stock,
        # which is the first plane of those that share it
        kinds = [plane.kind for plane in deployment.planes]
        self.stocks = [
            kinds.index(kind) if getattr(policy, "shared_ground", False) else plane
            for plane, (kind, policy) in enumerate(zip(kinds, self.policies))
        ]
        self.ground = [0] * count
        self.grounded = [self.begin] * count
        self.building: list[list[float]] = [[] for _ in range(count)]
        self.ready: set[int] = set()  # (planes that have not decided since any were)
        self.seeking = [0] * count
        # the spares on hand in each parking orbit, the orders of planes that wait for
        # them (by plane), and the orders of the parking orbit from the ground; and
        # since when it has those on hand (`None` before its type is launched)
        self.parking = deployment.parking
        self.parked = [0] * len(self.parking)
        self.since: list[float | None] = [None] * len(self.parking)
        self.owed: list[deque[int]] = [deque() for _ in self.parking]
        self.coming = [0] * len(self.parking)

    # --- planes

    def start(self, time: float, parking: int) -> None:
        """A parking orbit orders its first spares, at the first launch of its type."""
        if self.since[parking] is None:
            self.since[parking] = time
            self.order_parking(time, parking)

    def expect(self, launches: Sequence[Launch], time: float = 0.0) -> None:
        """Planned launches, whose production may start at a time, carry the first spares
        of planes, and the first of a type starts its parking orbits."""
        for parking, item in enumerate(self.parking):
            times = [launch.time for launch in launches if launch.kind == item.kind]
            if times and self.since[parking] is None:
                self.simulation.push_stocks(min(times), "start", parking)
        for launch in launches:
            built = self.simulation.deployment.planes[launch.plane].satellites
            spares = launch.first + launch.satellites - max(built, launch.first)
            if launch.purpose == "deployment" and spares > 0:
                self.ordered[launch.plane] += spares
                for arrival in launch.arrivals[-spares:]:
                    self._await(launch.plane, arrival, 1)
        for launch in launches:
            self.watch(launch.time, launch.plane, time)

    def watch(self, time: float, plane: int, start: float) -> None:
        """A plane that orders spares by a rule first decides at a time, if it does not
        already: once it is launched, or filled by satellites of other planes. Its first
        satellites on the ground are produced from the start of its production, after
        those launched (which are to be produced before), or those that it shares with
        others, from the start of the first of these."""
        policy = self.policies[plane]
        if plane not in self.reviewed and isinstance(policy, OrderPolicy):
            first = not any(self._shares(plane, other) for other in self.reviewed)
            self.reviewed.add(plane)
            if policy.ground_spares > 0 and first:
                count = policy.ground_spares
                ready = self.simulation.stock_spares(start, plane, count)
                self._build(plane, ready, count)
            self.simulation.push_stocks(time, "review", plane, last=True)

    def request(self, time: float, plane: int, position: int) -> bool:
        """The satellite of a position is known to have failed, which takes a spare
        of its plane, or waits for one: returns whether one is there or ordered."""
        self.waiting[plane].append(
            (position, self.simulation.failed_at(plane, position))
        )
        self.fill(time, plane)
        self.order(time, plane)
        # (those ordered go to the positions that wait in order, of which it is last)
        waiting = self.waiting[plane]
        waits = bool(waiting) and waiting[-1][0] == position
        return not waits or len(waiting) <= self.ordered[plane]

    def fill(self, time: float, plane: int) -> None:
        """The spares of a plane take the places that wait for them."""
        self._forget(plane)
        waiting = self.waiting[plane]
        while waiting and self.simulation.spares[plane] > 0:
            self.simulation.use_spare(time, plane, waiting.popleft()[0])
        if waiting and self.simulation.storage is not None:
            # (those that failed are known as the plane needs them)
            self.simulation.storage.discover(time, plane, None)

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
        if isinstance(policy, OrderPolicy):
            if policy.review_years is None:
                self._decide(time, plane)
            return
        self._forget(plane)
        while (
            self.simulation.known_spares(plane)
            - len(self.waiting[plane])
            + self.ordered[plane]
            <= policy.reorder
        ):
            if not policy.parking_orbits:
                if self.simulation.order_spares(time, plane, policy.order) is None:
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

    def _await(self, plane: int, arrival: float, count: int) -> None:
        """Spares ordered for a plane are expected."""
        self.expected[plane] = sorted([*self.expected[plane], *[arrival] * count])

    def _shares(self, plane: int, other: int) -> bool:
        """Whether two planes have the same satellites on the ground."""
        return self.stocks[plane] == self.stocks[other]

    def _build(self, plane: int, ready: float, count: int) -> None:
        """Satellites are in production for the ground."""
        stock = self.stocks[plane]
        self.building[stock] = sorted([*self.building[stock], *[ready] * count])
        self.simulation.push_stocks(ready, "stock", stock)

    def _stock(self, time: float, stock: int, change: int) -> None:
        """Changes the satellites of a stock on the ground."""
        if self.ground[stock] > 0 and time > self.grounded[stock]:
            self.history.stored.append((self.grounded[stock], time, self.ground[stock]))
        self.ground[stock] += change
        self.grounded[stock] = time

    def _collect(self, time: float, stock: int) -> None:
        """The satellites in production that are ready are on the ground."""
        building = self.building[stock]
        count = sum(ready <= time for ready in building)
        if count > 0:
            del building[:count]
            self._stock(time, stock, count)
            self.ready.update(k for k, item in enumerate(self.stocks) if item == stock)

    def stock(self, time: float, stock: int) -> None:
        """Satellites bought for a stock are ready, for which its planes decide again,
        unless they do at reviews, or did at the same time."""
        retired = self.simulation.retired
        planes = [
            plane
            for plane, item in enumerate(self.stocks)
            if item == stock and plane not in retired
        ]
        if not planes:
            return
        self._collect(time, stock)
        # (which the decision of another plane may have done, see `_state`)
        for plane in planes:
            if plane in self.ready and plane in self.deciding:
                if self.policies[plane].review_years is None:
                    self._decide(time, plane)

    def review(self, time: float, plane: int) -> None:
        """A plane that orders spares by a rule decides as it is launched (or filled),
        and then at each review, if it has any."""
        if plane in self.simulation.retired:
            return
        due = self.simulation.next_due(time)
        if due is not None:
            # (at the same time but for rounding, such as the arrival of an order)
            self.simulation.push_stocks(due, "review", plane, last=True)
            return
        self.deciding.add(plane)
        self._decide(time, plane)
        years = self.policies[plane].review_years
        if years is not None:
            self.simulation.push_stocks(time + years, "review", plane, last=True)

    def _state(self, time: float, plane: int) -> OrderState:
        """What the rule of a plane knows."""
        deployment = self.simulation.deployment
        for other in range(len(deployment.planes)):
            self._forget(other)
            self._collect(time, other)
        stock = self.stocks[plane]
        sharing = getattr(self.policies[plane], "shared_ground", False)
        others = self.reviewed - self.simulation.retired
        return OrderState(
            time=time - self.begin,
            remaining=self.end - time,
            plane=plane,
            satellites=deployment.planes[plane].satellites,
            missing=len(self.waiting[plane]),
            spares=self.simulation.known_spares(plane),
            ordered=self._times(time, self.expected[plane]),
            ages=self.simulation.get_ages(time, plane),
            planes=tuple(
                PlaneStock(
                    item.satellites - len(self.waiting[other]),
                    self.simulation.known_spares(other),
                    self.ordered[other],
                    self.ground[self.stocks[other]]
                    + len(self.building[self.stocks[other]]),
                    sharing and other in others and self._shares(plane, other),
                    self._times(time, self.expected[other]),
                )
                for other, item in enumerate(deployment.planes)
            ),
            ground=self.ground[stock],
            building=self._times(time, self.building[stock]),
        )

    @staticmethod
    def _times(time: float, later: Sequence[float]) -> tuple[float, ...]:
        """The time left until each of some later ones."""
        return tuple(max(when - time, 0.0) for when in later)

    def _decide(self, time: float, plane: int) -> None:
        """A plane orders as many spares as its rule decides."""
        policy = self.policies[plane]
        state = self._state(time, plane)
        self.ready.discard(plane)
        count = policy.decide(state)
        capacity = self.simulation.manifest.capacity(plane)
        if isinstance(count, PlaneOrder):
            self._launch(time, plane, count.launch, capacity)
            if count.buy > 0:
                ready = self.simulation.build_spares(
                    time, plane, count.buy, policy.launch_years
                )
                if ready is not None:
                    self._build(plane, ready, count.buy)
            return
        while count > 0:
            size = int(min(count, capacity))
            arrival = self.simulation.order_spares(time, plane, size)
            if arrival is None:
                return
            self.ordered[plane] += size
            self._await(plane, arrival, size)
            count -= size

    def _launch(self, time: float, plane: int, count: int, capacity: float) -> None:
        """A plane launches satellites from the ground, in as few launches as have room
        for them, unless they would arrive after the end of the mission."""
        while count > 0:
            size = int(min(count, capacity))
            arrival = self.simulation.launch_spares(
                time + self.policies[plane].launch_years, plane, size
            )
            if arrival is None:
                return
            self._stock(time, self.stocks[plane], -size)
            self.ordered[plane] += size
            self._await(plane, arrival, size)
            count -= size

    def arrive(self, time: float, plane: int, spares: Sequence[Any]) -> None:
        """Spares ordered arrive in a plane, unless it is retired meanwhile: new ones,
        or those given (see `_Simulation.store_spares`)."""
        count = len(spares)
        self.ordered[plane] -= count
        del self.expected[plane][:count]
        if plane in self.simulation.retired:
            return
        self.simulation.store_spares(time, plane, spares)

    def miss(self, plane: int, arrival: float) -> None:
        """A spare ordered, which was to arrive at a time, is known to have failed on the
        way."""
        self.ordered[plane] -= 1
        expected = self.expected[plane]
        if expected:
            expected.remove(min(expected, key=lambda when: abs(when - arrival)))

    def lose(self, time: float, plane: int, count: int) -> None:
        """The launch of spares to a plane fails, which orders others once it is
        known (and expects them until then)."""
        policy = self.policies[plane]
        if isinstance(policy, OrderPolicy) and policy.review_years is not None:
            # (known to a review at the same time, which orders others)
            known = time + self.simulation.policy.detection_years
            self.simulation.push_stocks(known, "replace", plane, count)
            return
        self._later(time, "replace", plane, count)

    def replace(self, time: float, plane: int, count: int) -> None:
        """The spares of a plane are known to be lost in their launch."""
        self.ordered[plane] -= count
        del self.expected[plane][:count]
        self.order(time, plane)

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

    def _can_fill(self, time: float, parking: int) -> bool:
        """Whether a parking orbit has the spares of an order of a plane. If not, those
        that failed are known, as it needs them."""
        if self.parked[parking] >= self.parking[parking].policy.order:
            return True
        self.simulation.find_parked(time, parking)
        return False

    def _reserve(self, time: float, plane: int) -> None:
        """An order of a plane reserves spares of the parking orbit with any that
        first drifts to it, or waits for those of the first."""
        orbits = sorted(self._of(plane), key=lambda k: self._wait(time, plane, k))
        parking = next((k for k in orbits if self._can_fill(time, k)), None)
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
        while self.seeking[plane] > 0 and self._can_fill(time, parking):
            self.seeking[plane] -= 1
            self._send(time, parking, plane, 0.0)
        if self.seeking[plane] > 0:
            self._seek(time, plane, parking)
        self.order_parking(time, parking)

    def _send(self, time: float, parking: int, plane: int, wait: float) -> None:
        """A parking orbit sends an order to a plane, after its drift to it."""
        arrival = time + wait + self.parking[parking].flights[plane]
        count = self.policies[plane].order
        self.keep(time, parking, -count)
        self.history.resupplies.append(Resupply(time, arrival, parking, plane, count))
        self.simulation.send_parked(time, arrival, parking, plane, count)

    def order_parking(self, time: float, parking: int) -> None:
        """A parking orbit orders spares from the ground while its inventory position
        (of the orders of planes that its spares fill, with those not yet known to have
        failed) is at its reorder point, unless they would be launched after the end."""
        item = self.parking[parking]
        policy = item.policy
        while (
            self.parked[parking] + self.simulation.unknown_parked(parking)
        ) // policy.order - len(
            self.owed[parking]
        ) + policy.parking_order * self.coming[
            parking
        ] <= policy.parking_reorder:
            arrival = self.simulation.order_spares(
                time, item.plane, policy.launch_size, parking
            )
            if arrival is None:
                return
            self.coming[parking] += 1

    def arrive_parking(
        self, time: float, parking: int, count: int, failed: bool
    ) -> None:
        """A launch of spares reaches a parking orbit, or fails."""
        policy = self.parking[parking].policy
        orders = count // policy.launch_size
        if failed:
            self._later(time, "replace_parking", parking, orders)
            return
        self.coming[parking] -= orders
        self.keep(time, parking, count)
        self.simulation.store_parked(time, parking, count)
        owed = self.owed[parking]
        while owed and self.parked[parking] >= policy.order:
            plane = owed.popleft()
            if plane not in self.simulation.retired:
                self._send(time, parking, plane, self._wait(time, plane, parking))

    def replace_parking(self, time: float, parking: int, orders: int) -> None:
        """The orders of a parking orbit are known to be lost in their launch."""
        self.coming[parking] -= orders
        self.order_parking(time, parking)

    def keep(self, time: float, parking: int, change: int) -> None:
        """Changes the spares on hand in a parking orbit."""
        since, held = self.since[parking], self.parked[parking]
        if since is not None and time > since:
            self.history.stocks.append((since, time, parking, held))
            if held > 0:
                self.history.parked.append((since, time, held))
        self.parked[parking] += change
        self.since[parking] = time

    def finish(self) -> None:
        """Ends the mission."""
        for stock in range(len(self.ground)):
            self._stock(self.end, stock, 0)
        for parking in range(len(self.parking)):
            self.keep(self.end, parking, 0)
