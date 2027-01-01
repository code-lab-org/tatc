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

    Args:
        rule (Callable[[OrderState], int]): The rule.
        spares (int): The spares launched with each plane.
        review_years (float | None): The time between decisions, or `None` to decide
            when failures are known.

    Example:
        Planes that order two satellites once one is missing, but none in the last two
        years of the mission::

            from tatc.tradespace import OrderPolicy, RestorationPolicy

            def rule(state):
                return 2 if state.position < 0 and state.remaining > 2 else 0

            policy = RestorationPolicy(resupply=OrderPolicy(rule))
    """

    rule: Callable[[OrderState], int]
    spares: int = 0
    review_years: float | None = None

    def __post_init__(self):
        if not callable(self.rule):
            raise TypeError("rule must be a function of an OrderState")
        if self.spares != int(self.spares) or self.spares < 0:
            raise ValueError(f"spares must be a number of them, not {self.spares}")
        object.__setattr__(self, "spares", int(self.spares))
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

    def decide(self, state: OrderState) -> int:
        """
        Gets how many satellites to order.

        Args:
            state (OrderState): The state of the plane.

        Returns:
            int: the number of satellites

        Raises:
            ValueError: If the rule does not return a number of satellites.
        """
        count = self.rule(state)
        if count is None or count != int(count) or count < 0:
            raise ValueError(
                f"the rule of an OrderPolicy must return a number, not {count!r}"
            )
        return int(count)
