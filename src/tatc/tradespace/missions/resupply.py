"""
Policies of the spares of a mission by reorder points (see `SparesPolicy`,
`JointSparesPolicy`, and `RestorationPolicy.resupply`): those of each plane, resupplied in
orders from the ground or from parking orbits (see `ParkingOrbit`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import Any

from ..nodes import Infeasible
from .ordering import OrderPolicy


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


def to_counts(name: str, values: Sequence[Any]) -> tuple[int, ...]:
    """Gets whole numbers from values, one for each constellation."""
    if any(value != int(value) for value in values):
        raise ValueError(f"{name} must be whole numbers")
    return tuple(int(value) for value in values)


@dataclass(frozen=True)
class JointSparesPolicy:
    """
    The policy of the spares of constellations that share launches and parking orbits. Each
    plane of a constellation orders `orders` spares once its inventory position falls to
    `reorders`, from the parking orbit with spares of its constellation that first drifts
    to it, as with a `SparesPolicy`. Each parking orbit holds spares of every
    constellation, up to `parking_levels` orders of its planes. It lacks those that the
    planes have ordered since, and once all that it lacks takes `launch_slots` of a launch
    or more, a launch replaces all of it, unless the last order no longer fits, which then
    waits for the next launch: a (U, S) policy.

    With one constellation, it is a `SparesPolicy` with launches of as many orders as
    reach `launch_slots`.

    Args:
        orders (Sequence[int]): The order quantity of each plane of each constellation
            (satellites).
        reorders (Sequence[int]): The reorder point of each plane of each constellation
            (satellites).
        parking_levels (Sequence[int]): The most spares of each constellation in each
            parking orbit, with those ordered (in orders of its planes).
        launch_slots (int): The slots of a launch that are ordered at least, but for the
            last order if it does not fit. The parking levels of all constellations take
            as many at least, as a launch is otherwise ordered only once orders wait for
            spares, if ever.
        parking_altitude (float): The altitude of the parking orbits (meters), at the
            inclination of the planes.
        parking_orbits (int): The parking orbits, equally spaced in right ascension.
        flight_years (Sequence[float | None] | None): The time for spares of each
            constellation to rise from a parking orbit to a plane in line with it, such as
            by low thrust, or `None` for that of a Hohmann transfer.
    """

    orders: Sequence[int]
    reorders: Sequence[int]
    parking_levels: Sequence[int]
    launch_slots: int
    parking_altitude: float
    parking_orbits: int = 1
    flight_years: Sequence[float | None] | None = None

    def __post_init__(self):
        for name in ("orders", "reorders", "parking_levels"):
            object.__setattr__(self, name, to_counts(name, getattr(self, name)))
        for name in ("launch_slots", "parking_orbits"):
            object.__setattr__(self, name, to_counts(name, [getattr(self, name)])[0])
        flights = self.flight_years
        flights = (None,) * len(self.orders) if flights is None else tuple(flights)
        object.__setattr__(self, "flight_years", flights)
        count = len(self.orders)
        if not count == len(self.reorders) == len(self.parking_levels) == len(flights):
            raise ValueError("give the policy of each constellation")
        if min(self.parking_levels, default=1) < 1:
            raise ValueError("the parking levels must be at least 1")
        if self.launch_slots < 1 or self.parking_orbits < 1:
            raise ValueError("the launch slots and parking orbits must be at least 1")
        self.get_policies()  # (which checks the others)

    def get_policies(self) -> list[SparesPolicy]:
        """
        Gets the policy of the planes of each constellation. Those of its parking orbits
        (`SparesPolicy.parking_order` and `SparesPolicy.parking_reorder`) are not used.

        Returns:
            list[SparesPolicy]: the policies
        """
        return [
            SparesPolicy(
                order=order,
                reorder=reorder,
                parking_orbits=self.parking_orbits,
                parking_altitude=self.parking_altitude,
                flight_years=flight,
            )
            for order, reorder, flight in zip(
                self.orders, self.reorders, self.flight_years
            )
        ]

    def get_slots(self, sizes: Sequence[int], capacity: int) -> tuple[int, ...]:
        """
        Gets the slots of a launch that an order of a plane of each constellation takes.

        Args:
            sizes (Sequence[int]): The slots of a satellite of each constellation.
            capacity (int): The slots of a launch.

        Returns:
            tuple[int, ...]: the slots

        Raises:
            Infeasible: If a launch exceeds its capacity, an order of a plane fills a
                launch by itself, or the parking levels take fewer slots than a launch.
        """
        if self.launch_slots > capacity:
            raise Infeasible(
                f"launches of {self.launch_slots} slots exceed the capacity of {capacity}",
                violation=self.launch_slots - capacity,
            )
        slots = tuple(size * order for size, order in zip(sizes, self.orders))
        if max(slots) >= self.launch_slots:
            raise Infeasible(
                f"an order of a plane of {max(slots)} slots is a launch of its own: orders "
                + f"of less than the {self.launch_slots} slots of a launch share it",
                violation=max(slots) - self.launch_slots + 1,
            )
        held = sum(level * size for level, size in zip(self.parking_levels, slots))
        if held < self.launch_slots:
            raise Infeasible(
                f"parking orbits with spares of at most {held} slots run out of them "
                + f"before they lack the {self.launch_slots} slots of a launch",
                violation=self.launch_slots - held,
            )
        return slots


@dataclass(frozen=True)
class JointResupply:
    """
    The spares of types of satellite of a mission that share launches and parking orbits
    (see `RestorationPolicy.resupply`), by a policy for all of them. The parking orbits are
    equally spaced from the first plane of the first type that has satellites, and the planes
    of every type have one inclination. Each parking orbit orders its first spares once
    satellites of a type are launched: those of the type, up to its level, in as many
    launches as they fill.

    A shared launch flies once the spares of every type aboard are produced, without waiting
    for others (`RestorationPolicy.batch_years`), and is late as those of the first type
    aboard are (`FailureModel.launch_delay_years`). Its cost is paid once (see
    `Launch.vehicle`), and all its spares are lost if it fails.

    Args:
        policy (JointSparesPolicy): The policy, in which each type is a constellation.
        kinds (Sequence[Any]): The types, in the order of the policy: every type of the
            deployment. Those without satellites in it have no spares, so that the others
            need to fill its launches.
        launch_capacity (int): The slots of a shared launch. That of the other launches of
            the mission is not used (see `DeploymentSchedule.launch_capacity`).
        sizes (Sequence[int] | None): The slots that a satellite of each type takes, or
            `None` for 1 each.

    Example:
        Two types whose spares share launches of 12::

            from tatc.tradespace import JointResupply, JointSparesPolicy, RestorationPolicy

            policy = RestorationPolicy(
                resupply=JointResupply(
                    JointSparesPolicy(
                        orders=[2, 1],
                        reorders=[0, 0],
                        parking_levels=[5, 6],
                        launch_slots=11,
                        parking_altitude=500e3,
                    ),
                    kinds=["radar", "imager"],
                    launch_capacity=12,
                )
            )
    """

    policy: JointSparesPolicy
    kinds: Sequence[Any]
    launch_capacity: int
    sizes: Sequence[int] | None = None

    def __post_init__(self):
        kinds = tuple(self.kinds)
        sizes = (1,) * len(kinds) if self.sizes is None else tuple(self.sizes)
        if not len(kinds) == len(sizes) == len(self.policy.orders):
            raise ValueError("give the policy and the size of each type of satellite")
        if len(set(kinds)) < len(kinds):
            raise ValueError("give each type of satellite once")
        object.__setattr__(self, "kinds", kinds)
        object.__setattr__(self, "sizes", to_counts("sizes", sizes))
        capacity = to_counts("launch_capacity", [self.launch_capacity])[0]
        object.__setattr__(self, "launch_capacity", capacity)
        if min(self.sizes) < 1 or capacity < 1:
            raise ValueError("the sizes and the launch capacity must be at least 1")

    def _index(self, kind: Any) -> int:
        """Gets the index of a type."""
        if kind not in self.kinds:
            raise ValueError(f"no resupply of satellites of type {kind!r}")
        return self.kinds.index(kind)

    def policy_of(self, kind: Any) -> SparesPolicy:
        """
        Gets the policy of the planes of a type (see `JointSparesPolicy.get_policies`).

        Args:
            kind (Any): The type.

        Returns:
            SparesPolicy: the policy
        """
        return self.policy.get_policies()[self._index(kind)]

    def level_of(self, kind: Any) -> int:
        """
        Gets the most spares of a type in each parking orbit, with those ordered.

        Args:
            kind (Any): The type.

        Returns:
            int: the orders of its planes
        """
        return self.policy.parking_levels[self._index(kind)]

    def size_of(self, kind: Any) -> int:
        """
        Gets the slots of a launch that a satellite of a type takes.

        Args:
            kind (Any): The type.

        Returns:
            int: the slots
        """
        return self.sizes[self._index(kind)]

    def slots_of(self, kind: Any) -> int:
        """
        Gets the slots of a launch that an order of a plane of a type takes.

        Args:
            kind (Any): The type.

        Returns:
            int: the slots
        """
        return self.size_of(kind) * self.policy.orders[self._index(kind)]

    def check(self, kinds: Sequence[Any]) -> None:
        """
        Checks the policy of the types that a deployment has satellites of.

        Args:
            kinds (Sequence[Any]): The types.

        Raises:
            ValueError: If a type has no policy.
            Infeasible: If the policy of these types alone does not suit the launches (see
                `JointSparesPolicy.get_slots`).
        """
        used = [self._index(kind) for kind in kinds]
        names = ("orders", "reorders", "parking_levels", "flight_years")
        values = {
            name: [getattr(self.policy, name)[index] for index in used]
            for name in names
        }
        sizes = [self.sizes[index] for index in used]
        replace(self.policy, **values).get_slots(sizes, self.launch_capacity)


def fill_launch(
    lacking: Sequence[int], slots: Sequence[int], least: int, capacity: int, last: int
) -> list[int]:
    """
    Gets the orders of a shared launch to a parking orbit: all that it lacks, if it takes
    enough slots. If they do not fit, the last one waits; if they still do not, as for the
    first spares of a mission, each order in turn is of the constellation that has the
    largest share of its own left, of those that fit.

    Args:
        lacking (Sequence[int]): The orders of planes that it lacks of each constellation.
        slots (Sequence[int]): The slots of an order of each.
        least (int): The slots at which a launch is ordered.
        capacity (int): The slots of a launch.
        last (int): The constellation of the last order.

    Returns:
        list[int]: the orders of each constellation, or none without a launch
    """

    def count(orders: Sequence[int]) -> int:
        """Counts the slots of orders."""
        return sum(size * order for size, order in zip(slots, orders))

    if count(lacking) < least:
        return []
    if count(lacking) <= capacity:
        return list(lacking)
    orders = [order - (index == last) for index, order in enumerate(lacking)]
    if orders[last] >= 0 and count(orders) <= capacity:
        return orders
    orders = [0] * len(lacking)
    while True:
        room = capacity - count(orders)
        left = {
            index: 1 - orders[index] / most
            for index, most in enumerate(lacking)
            if orders[index] < most and slots[index] <= room
        }
        if not left:
            return orders
        orders[max(left, key=left.__getitem__)] += 1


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
