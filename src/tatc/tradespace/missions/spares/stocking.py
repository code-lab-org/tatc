"""
The satellites of a plane that are bought before they are needed, kept on the ground, and
launched when they are, as a Markov decision process with two decisions at each review
(see `solve_stocks`). `ReplenishmentModel` uses it if the plane may keep satellites on
the ground (`max_ground`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterator, Sequence
from dataclasses import dataclass, fields
from typing import Any

import numpy as np

from ...hashing import digest
from ..ordering import OrderState, PlaneOrder

_MOST_STATES = 20_000_000
"""int: The most numbers of a step of a dynamic program."""

METRICS = ("cost", "satellites", "launches", "missing", "spares", "ground")
"""tuple[str, ...]: The measures of the results of a policy."""


def check_size(
    states: int, sizes: int, periods: int, measures: int, tables: int = 1
) -> None:
    """
    Checks that a problem is small enough to solve (see `solve_orders` and
    `solve_stocks`), before any array of its states is made.

    Args:
        states (int): Its states at a review.
        sizes (int): The numbers of satellites that may be ordered (or launched), and of
            none.
        periods (int): The number of reviews.
        measures (int): The measures of its costs.
        tables (int): The tables of decisions found.

    Raises:
        ValueError: If it is not.
    """
    if states * sizes * max(measures, periods * tables / 4) > _MOST_STATES:
        raise ValueError(
            f"{states:,} states of {sizes} orders are too many: use longer "
            + "periods between reviews, or smaller orders or stocks"
        )


def get_steps(
    transitions: np.ndarray,
    period_costs: np.ndarray,
    discount: np.ndarray,
    sizes: int,
    arrivals: np.ndarray | None,
) -> tuple[Callable[[np.ndarray], np.ndarray], Callable[[np.ndarray], np.ndarray]]:
    """
    Gets the two steps of the values of a stock from one review to the one before, of
    arrays by measure, level, and the rest of the state (see `solve_orders`): `receive`,
    the values by level and number of satellites that arrive, and `pass_period`, the
    costs of a period and of the values after it.
    """
    count, levels = period_costs.shape
    raised = np.minimum(np.arange(levels)[:, None] + np.arange(sizes), levels - 1)
    chances = None if arrivals is None else np.asarray(arrivals).T

    def receive(values: np.ndarray) -> np.ndarray:
        found = np.moveaxis(values[:, raised], 2, -1)  # (the arrival last)
        if chances is not None:
            found = found @ chances
        return np.moveaxis(found, -1, 2)

    def pass_period(values: np.ndarray) -> np.ndarray:
        later = np.moveaxis(np.tensordot(transitions, values, axes=(1, 1)), 0, 1)
        spent = period_costs.reshape(count, levels, *[1] * (values.ndim - 2))
        return spent + discount.reshape(count, *[1] * (values.ndim - 1)) * later

    return receive, pass_period


def place_arrivals(
    times: Sequence[float], sizes: Sequence[int], review_years: float
) -> tuple[list[int], int] | None:
    """
    Places the satellites on their way in the reviews at which they arrive, each near
    its own if it has too many.

    Args:
        times (Sequence[float]): The time until each arrives (years).
        sizes (Sequence[int]): The most of each of the next reviews, and one.
        review_years (float): The time between reviews (years).

    Returns:
        tuple[list[int], int] | None: the satellites at each review, and those of no
            review as there are none, or `None` if they have too many
    """
    slots, others = [0] * len(sizes), 0
    for time in times:
        if not slots:
            others += 1
            continue
        index = math.ceil(time / review_years - 1e-6)
        index = min(max(index, 1), len(slots)) - 1
        index = min(
            (k for k, size in enumerate(sizes) if slots[k] < size - 1),
            key=lambda k, near=index: abs(k - near),
            default=None,
        )
        if index is None:
            return None
        slots[index] += 1
    return slots, others


class PolicyTable:
    """
    A rule of an `OrderPolicy` as tables by the state of a plane: a frozen dataclass,
    compared by all of the numbers of its arrays, whatever their types.
    """

    satellites: int
    review_years: float

    def _key(self) -> tuple[tuple[str, Any], ...]:
        """The names and values by which tables are compared."""
        key: list[tuple[str, Any]] = []
        for item in fields(self):
            value = getattr(self, item.name)
            if isinstance(value, np.ndarray):
                numbers = np.ascontiguousarray(value, dtype=np.int32).tobytes()
                value = (*value.shape, digest(numbers, 16))
            key.append((item.name, value))
        return tuple(key)

    def __repr__(self) -> str:
        # (with a hash of all numbers, which identifies the policy in a design)
        values = ", ".join(f"{name}={value!r}" for name, value in self._key())
        return f"{type(self).__name__}({values})"

    def __eq__(self, other: object) -> bool:
        if type(other) is not type(self):
            return NotImplemented
        return self._key() == other._key()

    def __hash__(self) -> int:
        return hash(self._key())

    def count_reviews(self, state: OrderState) -> int:
        """
        Counts the reviews left at the state of a plane, and this one.

        Raises:
            ValueError: If the plane has another number of satellites than the tables.
        """
        if state.satellites != self.satellites:
            raise ValueError(
                f"the orders are for planes of {self.satellites} satellites, not "
                + f"{state.satellites} (see ReplenishmentModel.satellites)"
            )
        return math.ceil(state.remaining / self.review_years - 1e-6)


@dataclass(frozen=True, eq=False, repr=False)
class StockTable(PolicyTable):
    """
    The rule of a policy that launches satellites from the ground and buys others, by the
    state of a plane (see `OrderPolicy.rule`): two tables by time left, satellites in
    orbit, those launched, those on the ground, and those in production.

    A mission whose state is not in the tables uses the nearest one, as with an
    `OrderTable`, and launches no more than the plane has on the ground. Its planes must
    have the number of satellites of the table.
    """

    launches: np.ndarray
    """numpy.ndarray: The satellites to launch, by review (the first at the start),
    satellites in orbit (with spares), those that arrive at each of the next reviews
    before one launched now would, satellites on the ground, and those ready at each of
    the next reviews before one bought now would be."""
    purchases: np.ndarray
    """numpy.ndarray: The satellites to buy, in the same states."""
    satellites: int
    """int: The satellites of the plane, without spares."""
    review_years: float
    """float: The time between reviews (years)."""
    flight: int = 1
    """int: The reviews from a launch decided to its arrival."""

    def __call__(self, state: OrderState) -> PlaneOrder:
        """
        Gets how many satellites to launch and to buy.

        Args:
            state (OrderState): The state of the plane.

        Returns:
            PlaneOrder: the numbers of satellites

        Raises:
            ValueError: If the plane has another number of satellites than the tables.
        """
        left = self.count_reviews(state)
        reviews, levels, *sizes = self.launches.shape
        split = max(self.flight - 1, 0)
        flown = place_arrivals(state.ordered, sizes[:split], self.review_years)
        built = place_arrivals(state.building, sizes[split + 1 :], self.review_years)
        if left < 1 or flown is None or built is None:
            return PlaneOrder()
        level = min(max(state.operating + state.spares + flown[1], 0), levels - 1)
        ground = min(state.ground + built[1], sizes[split] - 1)
        index = (max(reviews - left, 0), level, *flown[0], ground, *built[0])
        return PlaneOrder(
            launch=min(int(self.launches[index]), state.ground),
            buy=int(self.purchases[index]),
        )


def compute_full_chance(
    transitions: np.ndarray,
    decisions: tuple[np.ndarray, np.ndarray],
    start: tuple[int, int],
    flight: int = 1,
    arrivals: np.ndarray | None = None,
    in_orbit: bool = False,
) -> float:
    """
    Computes the probability that a stock is at its limit of satellites on the ground
    and in production (or in orbit and on their way there) at any review, once it has
    launched and bought some.

    Args:
        transitions (numpy.ndarray): The probability that the stock in orbit falls from
            each level (rows) to each other (columns) over a period.
        decisions (tuple[numpy.ndarray, numpy.ndarray]): The launches and the purchases,
            as those of `solve_stocks`.
        start (tuple[int, int]): The level in orbit and the satellites on the ground at
            the first review.
        flight (int): The periods from a launch to its arrival.
        arrivals (numpy.ndarray | None): The probability that each number of satellites
            (columns) arrives of each number launched (rows), or `None` if all do.
        in_orbit (bool): Whether the limit is that of the satellites in orbit, and on
            their way there, rather than on the ground. A stock without any on the
            ground, which launches those that it orders, has a limit of none there.

    Returns:
        float: the probability
    """
    launches, purchases = decisions
    shape, slots = launches.shape[1:], max(flight - 1, 0)
    levels, grounds = shape[0], shape[slots + 1]
    flown = len(arrivals) if arrivals is not None else int(launches.max()) + 1
    flown = max(flown, *shape[1 : slots + 1], 1)
    bought = max(int(purchases.max()) + 1, *shape[slots + 2 :], 1)
    arrivals = np.eye(flown) if arrivals is None else np.asarray(arrivals)
    production = len(shape) - slots - 1
    later = (levels, *[flown] * max(flight, 1), grounds, *[bought] * (production - 1))

    def receive(chance: np.ndarray) -> np.ndarray:
        """The chances once the first of those launched arrive."""
        landed = np.moveaxis(np.tensordot(arrivals, chance, axes=(0, 1)), 0, 1)
        found = np.zeros((levels, *chance.shape[2:]))
        for level, count in np.ndindex(levels, flown):
            found[min(level + count, levels - 1)] += landed[level, count]
        return found

    chance, full = np.zeros(shape), 0.0
    chance[(start[0], *[0] * slots, start[1], *[0] * (production - 1))] = 1.0
    for launched, added in zip(launches, purchases):
        states = np.nonzero(chance)
        chances, launch, buy = chance[states], launched[states], added[states]
        ground = np.maximum(states[slots + 1] - launch, 0)
        building = [*states[slots + 2 :], buy]
        most = ground + sum(building) >= grounds - 1
        if in_orbit:
            most = sum(states[: slots + 1]) + launch >= levels - 1
        full += float(chances[most].sum())
        # (each history counts once)
        chances = np.where(most, 0.0, chances)
        ground = np.minimum(ground + building[0], grounds - 1)
        then = (states[0], *states[1 : slots + 1], launch, ground, *building[1:])
        chance = np.zeros(later)
        np.add.at(chance, then, chances)
        if flight == 0:
            chance = np.tensordot(transitions, receive(chance), axes=(0, 0))
        else:
            chance = receive(np.tensordot(transitions, chance, axes=(0, 0)))
    return full


def solve_stocks(
    transitions: np.ndarray,
    period_costs: np.ndarray,
    launch_costs: np.ndarray,
    purchase_costs: np.ndarray,
    ground_costs: np.ndarray,
    periods: int,
    *,
    flight: int = 1,
    production: int = 1,
    discount: float | np.ndarray = 1.0,
    arrivals: np.ndarray | None = None,
    decisions: tuple[np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Finds the launches and purchases of least expected cost of a stock in orbit that is
    supplied from another on the ground, both reviewed periodically, by dynamic
    programming, or evaluates given ones.

    At each review, the satellites launched `flight` periods before arrive in orbit, and
    those bought `production` periods before on the ground. Some of those on the ground
    are then launched, and others bought. The level in orbit then falls at random until
    the next review, as with `solve_orders`, whose orders are launched once built. None
    are launched or bought that could only arrive after the last review.

    Args:
        transitions (numpy.ndarray): The probability that the stock in orbit falls from
            each level (rows) to each other (columns) over a period.
        period_costs (numpy.ndarray): The expected cost of a period that starts at each
            level, once satellites have arrived. Or several measures of it (rows), of
            which the first is minimized.
        launch_costs (numpy.ndarray): The cost of launching each number of satellites
            from 0 (or several measures).
        purchase_costs (numpy.ndarray): The cost of buying each number from 0 (or
            several measures).
        ground_costs (numpy.ndarray): The cost of a period of each number of satellites
            that stay on the ground, from 0 (or several measures). The highest is also
            the most on the ground and in production.
        periods (int): The number of reviews.
        flight (int): The periods from a launch to its arrival.
        production (int): The periods from a purchase until the satellites are on the
            ground, at least 1.
        discount (float | numpy.ndarray): The factor of the costs of each period
            relative to those of the one before (or that of each measure).
        arrivals (numpy.ndarray | None): The probability that each number of satellites
            (columns) arrives of each number launched (rows), or `None` if all do.
        decisions (tuple[numpy.ndarray, numpy.ndarray] | None): The launches and the
            purchases to evaluate, as those returned, or `None` for those of least cost
            (the fewest launches, and then purchases, of equal cost).

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: the expected cost from the
            first review on, by measure, level in orbit, satellites that arrive there at
            each of the next `flight - 1` reviews, satellites on the ground, and those
            ready at each of the next `production - 1` reviews; and the launches and the
            purchases, by review and the same state
    """
    # pylint: disable=too-many-locals
    if production < 1:
        raise ValueError("satellites bought must be ready at a later review")
    period_costs, launch_costs, purchase_costs, ground_costs = (
        np.atleast_2d(costs)
        for costs in (period_costs, launch_costs, purchase_costs, ground_costs)
    )
    count, levels = period_costs.shape
    flown, bought, grounds = (
        costs.shape[1] for costs in (launch_costs, purchase_costs, ground_costs)
    )
    slots = max(flight - 1, 0)
    shape = (levels, *[flown] * slots, grounds, *[bought] * (production - 1))
    check_size(math.prod(shape), flown, periods, count, tables=2)
    discount = np.broadcast_to(np.asarray(discount, dtype=float), (count,))
    receive, pass_period = get_steps(
        transitions, period_costs, discount, flown, arrivals
    )
    grids = np.indices(shape)
    above, ground = grids[: slots + 1].sum(axis=0), grids[slots + 1]
    supply = grids[slots + 1 :].sum(axis=0)
    # the satellites on the ground at the next review, without those bought or launched
    kept = np.arange(grounds)
    if production > 1:
        kept = kept[:, None] + np.arange(bought)

    def options(values: np.ndarray) -> Iterator[tuple[int, int, np.ndarray]]:
        """The costs of each number launched and bought, in every state."""
        # (by level, arrivals at the next reviews of which those launched now are the
        # last, satellites on the ground then, and those ready at the next reviews, of
        # which those bought now are the last)
        later = receive(pass_period(values)) if flight == 0 else None
        later = pass_period(receive(values)) if later is None else later
        for launch in range(flown):
            left = np.take(later, launch, axis=slots + 2)
            stays = np.maximum(ground - launch, 0)
            spent = ground_costs[:, stays] + launch_costs[:, launch].reshape(
                count, *[1] * len(shape)
            )
            for buy in range(bought):
                then = left[..., buy] if production > 1 else left
                now = kept - launch + (buy if production == 1 else 0)
                then = np.take(then, np.clip(now, 0, grounds - 1), axis=slots + 2)
                price = purchase_costs[:, buy].reshape(count, *[1] * len(shape))
                yield launch, buy, then + spent + price

    values = np.zeros((count, *shape))
    dtype = np.int16 if max(flown, bought) > 127 else np.int8
    tables = np.zeros((2, periods, *shape), dtype=dtype)
    for review in reversed(range(periods)):
        found = np.full_like(values, np.inf)
        flies = review + flight < periods
        builds = review + flight + production < periods
        for launch, buy, costs in options(values):
            if decisions is None:
                if (launch > 0 and not flies) or (buy > 0 and not builds):
                    continue
                possible = (launch == 0) | (
                    (launch <= ground) & (above + launch < levels)
                )
                possible &= (buy == 0) | (supply - launch + buy < grounds)
                margin = 1e-9 * np.maximum(np.abs(costs[0]), 1)
                chosen = possible & (costs[0] < found[0] - margin)
            else:
                chosen = (decisions[0][review] == launch) & (
                    decisions[1][review] == buy
                )
            found[:, chosen] = costs[:, chosen]
            tables[0, review][chosen], tables[1, review][chosen] = launch, buy
        values = found
    return values, tables[0], tables[1]
