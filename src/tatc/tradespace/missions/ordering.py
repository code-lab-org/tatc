"""
The spares of a mission ordered by a rule that knows the state of its constellation
(see `OrderPolicy`), such as how many satellites each plane has, those on order, and the
time left: a policy that adapts to each of them, where reorder points (see
`SparesPolicy`) are the same throughout the mission.

`ReplenishmentModel` finds the rule of least expected cost.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any, NamedTuple

import numpy as np


class PlaneStock(NamedTuple):
    """The satellites of a plane, as far as is known."""

    operating: int
    """int: Its satellites that are not known to have failed, other than spares."""
    spares: int
    """int: Its spares in orbit."""
    ordered: int
    """int: The satellites ordered for it that have not arrived."""
    ground: int = 0
    """int: Its satellites on the ground, or in production for it, that are not to be
    launched yet. If planes share these, each has all of them."""
    shared: bool = False
    """bool: Whether it shares its satellites on the ground with the plane that decides
    (see `OrderPolicy.shared_ground`), which also does with itself: not if it is retired,
    or its launch is not planned yet."""
    expected: tuple[float, ...] = ()
    """tuple[float, ...]: The time until each satellite ordered for it is expected
    (years), as those of `OrderState.ordered`."""


class PlaneOrder(NamedTuple):
    """
    What the rule of an `OrderPolicy` decides for a plane that keeps satellites on the
    ground: how many of them to launch, and how many to buy, which then wait on the
    ground to be launched by a later decision.
    """

    launch: int = 0
    """int: The satellites to launch, of those on the ground."""
    buy: int = 0
    """int: The satellites to buy."""


@dataclass(frozen=True)
class OrderState:  # pylint: disable=too-many-instance-attributes
    """
    What the rule of an `OrderPolicy` knows when it decides how many satellites to order
    for a plane. Failures, of satellites and of launches, are known
    `RestorationPolicy.detection_years` after them.
    """

    time: float
    """float: The time after the first launch (years)."""
    remaining: float
    """float: The time to the end of the mission (years)."""
    plane: int
    """int: The plane (its index)."""
    satellites: int
    """int: The satellites of the plane by design, without spares."""
    missing: int
    """int: The satellites that failed, or need a replacement while they operate (see
    `RestorationPolicy.anticipation_years`), and that no spare replaces yet."""
    spares: int
    """int: The spares in orbit in the plane."""
    ordered: tuple[float, ...] = ()
    """tuple[float, ...]: The time until each satellite on order is expected (years),
    the soonest first (0 for those that are late), without planned replacements."""
    ages: tuple[float, ...] = ()
    """tuple[float, ...]: The time since the launch of each satellite that operates in
    the plane, or is not known to have failed (years), in no order."""
    planes: tuple[PlaneStock, ...] = ()
    """tuple[PlaneStock, ...]: The satellites of every plane of the mission."""
    ground: int = 0
    """int: The satellites on the ground, ready to be launched: those of the plane, or
    those that it shares with others (see `OrderPolicy.shared_ground`)."""
    building: tuple[float, ...] = ()
    """tuple[float, ...]: The time until each satellite bought for the same stock on the
    ground is ready (years), the soonest first (0 for those that are late)."""

    @property
    def operating(self) -> int:
        """int: The satellites of the plane that are not known to have failed, or whose
        places spares are taking."""
        return self.satellites - self.missing

    @property
    def position(self) -> int:
        """int: The inventory position: the spares in orbit, less the satellites
        missing, plus those on order."""
        return self.spares - self.missing + len(self.ordered)

    @property
    def supply(self) -> int:
        """int: The inventory position, plus the satellites on the ground and in
        production for it."""
        return self.position + self.ground + len(self.building)


@dataclass(frozen=True)
class ReorderRule:
    """
    A rule of an `OrderPolicy` with a reorder point: to order once the spares in orbit
    and on order, less the satellites missing, fall to it, as a `SparesPolicy` does, but
    only until some years before the end of the mission.

    Args:
        order (int): The satellites of each order.
        reorder (int): The reorder point.
        stop_years (float): The time before the end of the mission at which orders stop.
    """

    order: int = 1
    reorder: int = 0
    stop_years: float = 0.0

    def __post_init__(self):
        for name in ("order", "reorder"):
            value = getattr(self, name)
            if value != int(value):
                raise ValueError(f"{name} must be an integer, not {value}")
            object.__setattr__(self, name, int(value))
        if self.order < 1:
            raise ValueError("the order quantity must be at least 1")

    def get_count(self, position: Any) -> Any:
        """
        Gets how many satellites to order, in as many orders as raise the inventory
        position above the reorder point.

        Args:
            position (int | numpy.ndarray): The inventory position.

        Returns:
            int | numpy.ndarray: the number of satellites
        """
        return self.order * np.maximum((self.reorder - position) // self.order + 1, 0)

    def __call__(self, state: OrderState) -> int:
        """
        Gets how many satellites to order.

        Args:
            state (OrderState): The state of the plane.

        Returns:
            int: the number of satellites
        """
        if state.remaining <= self.stop_years + 1e-9:
            return 0
        return int(self.get_count(state.position))


@dataclass(frozen=True)
class OrderPolicy:
    """
    Spares that each plane orders from the ground by a rule (see
    `RestorationPolicy.resupply`).

    The rule is a function of an `OrderState` that returns how many satellites to order.
    It decides for each plane when the plane is launched, or filled by satellites of
    other planes (see `Stage.reconfigure`), and then either each time that
    a failure of one of its satellites, or of a launch of spares to it, is known, or at
    regular reviews (`review_years`). Satellites ordered together share as few launches
    as the capacity of these allows, take the places of those that are missing when they
    arrive, and wait as spares otherwise. None are ordered that would be launched after
    the end of the mission (but of a sustained constellation, see `DeploymentSchedule`).

    Or the rule returns a `PlaneOrder`, to buy satellites before they are needed and keep
    them on the ground, where they do not fail, until it decides to launch them. They are
    ready `RestorationPolicy.procurement_years` and their production after they are
    bought, and those launched take the first slot after `launch_years`. Each plane has
    its own, which are not launched to others, even if it is retired by a stage. Or the
    planes of a type of satellite share theirs (`shared_ground`): each then decides, for
    all, how many to launch to itself and how many to buy, in the order of their indices
    if they decide at the same time. A rule that decides when failures are known then
    also decides once satellites that were bought are ready.

    Args:
        rule (Callable[[OrderState], int | PlaneOrder]): The rule.
        spares (int): The spares launched with each plane.
        review_years (float | None): The time between decisions, or `None` to decide
            when failures are known.
        ground_spares (int): The satellites on the ground for each plane at first,
            or for all that share them, produced after those launched (of the first
            plane).
        launch_years (float): The time to prepare the launch of satellites on the
            ground, before the slot that they take.
        shared_ground (bool): Whether the planes of a type of satellite share those on
            the ground, rather than each having its own (see `SharedStockModel` for the
            best rule).

    Example:
        Planes that order two satellites once one is missing, but none in the last two
        years of the mission, others that keep a satellite on the ground, launched once
        one is missing, and others that share the satellites on the ground, of which two
        are there or in production::

            from tatc.tradespace import OrderPolicy, PlaneOrder, RestorationPolicy

            def rule(state):
                return 2 if state.position < 0 and state.remaining > 2 else 0

            policy = RestorationPolicy(resupply=OrderPolicy(rule))

            def keep_one(state):
                launch = min(state.ground, max(-state.position, 0))
                return PlaneOrder(launch, buy=max(1 - state.supply, 0))

            resupply = OrderPolicy(keep_one, ground_spares=1, launch_years=0.25)
            policy = RestorationPolicy(resupply=resupply)

            def share_two(state):
                launch = min(state.ground, max(-state.position, 0))
                left = state.ground - launch + len(state.building)
                return PlaneOrder(launch, buy=max(2 - left, 0))

            resupply = OrderPolicy(share_two, ground_spares=2, shared_ground=True)
            policy = RestorationPolicy(resupply=resupply)
    """

    rule: Callable[[OrderState], int | PlaneOrder]
    spares: int = 0
    review_years: float | None = None
    ground_spares: int = 0
    launch_years: float = 0.0
    shared_ground: bool = False

    def __post_init__(self):
        if not callable(self.rule):
            raise TypeError("rule must be a function of an OrderState")
        for name in ("spares", "ground_spares"):
            value = getattr(self, name)
            if value != int(value) or value < 0:
                raise ValueError(f"{name} must be a number of them, not {value}")
            object.__setattr__(self, name, int(value))
        if not self.launch_years >= 0:
            raise ValueError("launch_years must not be negative")
        if self.review_years is not None and not self.review_years > 0:
            raise ValueError("review_years must be positive")

    @property
    def most_spares(self) -> int:
        """int: The spares of each plane at its start."""
        return self.spares

    @property
    def parking_orbits(self) -> int:
        """int: The parking orbits of its spares: none, as they are launched to their
        planes."""
        return 0

    def decide(self, state: OrderState) -> int | PlaneOrder:
        """
        Gets how many satellites to order, or to launch and to buy.

        Args:
            state (OrderState): The state of the plane.

        Returns:
            int | PlaneOrder: the number of satellites ordered, to be launched once
                built, or those launched from the ground and those bought for it

        Raises:
            ValueError: If the rule does not return numbers of satellites, or launches
                more than are on the ground.
        """
        found = self.rule(state)
        counts = found if isinstance(found, PlaneOrder) else (found,)
        for count in counts:
            if count is None or count != int(count) or count < 0:
                raise ValueError(
                    f"the rule of an OrderPolicy must return a number, not {found!r}"
                )
        if not isinstance(found, PlaneOrder):
            return int(found)
        if found.launch > state.ground:
            raise ValueError(
                f"the rule launches {found.launch} satellites of the {state.ground} "
                + "that the plane has on the ground"
            )
        return PlaneOrder(int(found.launch), int(found.buy))
