"""
The replenishment of a plane of satellites that fail at random, as a Markov decision
process: how many to order at each review, given the satellites in orbit, those on order,
and the time left, for the least expected cost of satellites, launches, and the service
lost while satellites are missing (see `ReplenishmentModel`). Or how many to launch of
those kept on the ground, and how many to buy.

Dynamic programming finds the policy exactly (see `solve_orders` and `solve_stocks`),
which a mission then follows (see `OrderPolicy`)::

    model = ReplenishmentModel(
        satellites=6, failure_rate=0.1, years=12, lead_years=1, satellite_cost=20,
        launch_cost=15, shortage_cost=30,
    )
    plan = model.optimize()
    policy = RestorationPolicy(resupply=plan.policy(), detection_years=0)

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from typing import Any

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_array

from ...hashing import digest
from ..ordering import OrderPolicy, OrderState, PlaneOrder, ReorderRule
from ..resupply import SparesPolicy, set_counts
from .stocking import (
    MOST_STATES,
    StockTable,
    check_size,
    compute_full_chance,
    place_arrivals,
    solve_stocks,
)

_TOO_MANY = (
    "the policy orders more satellites than the model allows (see max_order, "
    + "max_spares, and max_ground)"
)
_LIKELY = 0.01  # (the probability that a limit is reached of which to warn)
_METRICS = ("cost", "satellites", "launches", "missing", "spares", "ground")


def _check_states(
    levels: int, sizes: int, lead: int, periods: int, measures: int
) -> None:
    """Checks that a problem is small enough to solve (see `solve_orders`), before any
    array of its states is made."""
    states = levels * sizes ** max(lead - 1, 0)
    if states * sizes * max(measures, periods / 4) > MOST_STATES:
        raise ValueError(
            f"{states:,} states of {sizes} orders are too many: use longer "
            + "periods between reviews, or smaller orders or stocks"
        )


@dataclass(frozen=True)
class OrderTable:
    """
    The rule of a policy of orders that depends on the state of a plane (see
    `OrderPolicy.rule`): a table by time left, satellites in orbit, and orders.

    A mission whose state is not in the table uses the nearest one: with more time left,
    the first review, and with an order later than the lead time, the latest slot. Its
    planes must have the number of satellites of the table.
    """

    orders: np.ndarray
    """numpy.ndarray: The satellites to order, by review (the first at the start),
    satellites in orbit (with spares), and satellites that arrive at each of the next
    reviews before an order placed now would."""
    satellites: int
    """int: The satellites of the plane, without spares."""
    review_years: float
    """float: The time between reviews (years)."""

    @property
    def most(self) -> int:
        """int: The most satellites in orbit and on order."""
        return self.orders.shape[1] - 1

    def __repr__(self) -> str:
        # (with all of the orders, which identify the policy in a design)
        return (
            f"OrderTable(satellites={self.satellites}, review_years="
            + f"{self.review_years}, shape={self.orders.shape}, orders="
            + f"{self._digest()})"
        )

    def _digest(self) -> str:
        """A hash of the orders, whatever the type of their array."""
        orders = np.ascontiguousarray(self.orders, dtype=np.int32)
        return digest(orders.tobytes(), 16)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, OrderTable):
            return NotImplemented
        return (
            self.satellites == other.satellites
            and self.review_years == other.review_years
            and np.array_equal(self.orders, other.orders)
        )

    def __hash__(self) -> int:
        return hash((self.satellites, self.review_years, self._digest()))

    def __call__(self, state: OrderState) -> int:
        """
        Gets how many satellites to order.

        Args:
            state (OrderState): The state of the plane.

        Returns:
            int: the number of satellites

        Raises:
            ValueError: If the plane has another number of satellites than the table.
        """
        if state.satellites != self.satellites:
            raise ValueError(
                f"the orders are for planes of {self.satellites} satellites, not "
                + f"{state.satellites} (see ReplenishmentModel.satellites)"
            )
        reviews, _, *sizes = self.orders.shape
        left = math.ceil(state.remaining / self.review_years - 1e-6)
        if left < 1:
            return 0
        placed = place_arrivals(state.ordered, sizes, self.review_years)
        if placed is None:
            return 0
        slots, others = placed  # (others late, or ordered for the next review)
        level = max(state.operating + state.spares + others, 0)
        if level + sum(slots) >= self.most:
            return 0
        return int(self.orders[(max(reviews - left, 0), level, *slots)])


def solve_orders(
    transitions: np.ndarray,
    period_costs: np.ndarray,
    order_costs: np.ndarray,
    periods: int,
    *,
    lead: int = 0,
    discount: float | np.ndarray = 1.0,
    arrivals: np.ndarray | None = None,
    orders: np.ndarray | None = None,
    supply: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Finds the orders of least expected cost of a stock that is reviewed periodically,
    by dynamic programming, or evaluates given ones.

    At each review, the orders that are due arrive, and then an order of `q` is placed,
    which raises the level of the stock by `q` at a review `lead` periods later. The
    level then falls at random until the next review. A level is an index, such as the
    satellites in orbit, and the highest is also the most on hand and on order.

    Args:
        transitions (numpy.ndarray): The probability that the stock falls from each level
            (rows) to each other (columns) over a period.
        period_costs (numpy.ndarray): The expected cost of a period that starts at each
            level, once orders have arrived. Or several measures of it (rows), of which
            the first is minimized.
        order_costs (numpy.ndarray): The cost of an order of each size from 0 (or several
            measures).
        periods (int): The number of reviews.
        lead (int): The periods from an order to its arrival.
        discount (float | numpy.ndarray): The factor of the costs of each period
            relative to those of the one before (or that of each measure).
        arrivals (numpy.ndarray | None): The probability that each number of satellites
            (columns) arrives of an order of each size (rows), or `None` if all do.
        orders (numpy.ndarray | None): The orders to evaluate, as those returned, or
            `None` for those of least cost (the smallest of equal cost).
        supply (numpy.ndarray | None): The probability that each number of satellites
            from 0 is there to be ordered (columns; the last, that number or more), at
            each review (rows), or `None` if any number is. The orders of least cost
            then depend on it, which is known at the review.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the expected cost from the first review on,
            by measure, level, and orders that arrive at each of the next `lead - 1`
            reviews; and the orders, by review and the same state (and with a `supply`,
            by the number there, last)
    """
    if orders is not None and supply is not None:
        raise ValueError("orders are evaluated without a supply")
    period_costs, order_costs = np.atleast_2d(period_costs), np.atleast_2d(order_costs)
    count, levels = period_costs.shape
    sizes = order_costs.shape[1]
    slots = max(lead - 1, 0)
    shape = (levels, *[sizes] * slots)
    _check_states(levels, sizes, lead, periods, count)
    discount = np.broadcast_to(np.asarray(discount, dtype=float), (count,))
    raised = np.minimum(np.arange(levels)[:, None] + np.arange(sizes), levels - 1)
    grids = np.indices((*shape, sizes))
    ordered = grids[-1]
    allowed = (grids.sum(axis=0) < levels) | (ordered == 0)
    placed = order_costs.reshape(count, *[1] * len(shape), sizes)
    spent = period_costs.reshape(count, levels, *[1] * (slots + (lead > 0)))
    factor = discount.reshape(count, *[1] * (len(shape) + (lead > 0)))

    def receive(values: np.ndarray) -> np.ndarray:
        """Values by level (the second axis) as those by level and arrival."""
        found = np.moveaxis(values[:, raised], 2, -1)  # (the arrival last)
        if arrivals is not None:
            found = found @ np.asarray(arrivals).T
        return np.moveaxis(found, -1, 2)

    def pass_period(values: np.ndarray) -> np.ndarray:
        """The costs of a period and of the values by level after it."""
        later = np.moveaxis(np.tensordot(transitions, values, axes=(1, 1)), 0, 1)
        return spent + factor * later

    values = np.zeros((count, *shape))
    dtype = np.int16 if sizes > 127 else np.int8
    table = np.zeros((periods, *shape, *[sizes] * (supply is not None)), dtype=dtype)

    def choose(totals: np.ndarray, most: int | None = None) -> np.ndarray:
        """The orders of least cost, of at most a number of satellites."""
        first = np.where(allowed, totals[0], np.inf)[..., :most]
        least = first.min(axis=-1, keepdims=True)
        return np.argmax(first <= least + 1e-9 * np.maximum(np.abs(least), 1), -1)

    def take(totals: np.ndarray, best: np.ndarray) -> np.ndarray:
        """The costs of some orders."""
        return np.take_along_axis(totals, best[None, ..., None], axis=-1)[..., 0]

    for review in reversed(range(periods)):
        if lead == 0:
            totals = placed + receive(pass_period(values))
        else:
            # (the first slot arrives, and the order of this review takes the last)
            totals = placed + pass_period(receive(values))
        if supply is not None:
            best = [choose(totals, most + 1) for most in range(sizes)]
            table[review] = np.stack(best, axis=-1)
            values = sum(
                chance * take(totals, found)
                for chance, found in zip(supply[review], best)
            )
            continue
        best = choose(totals) if orders is None else np.asarray(orders[review])
        table[review] = best
        values = take(totals, best)
    return values, table


class _Chain:
    """
    The Markov chain of a stock whose orders depend only on its state, from one review
    to the next, for the first measure of a problem (see `solve_orders`).

    Args:
        problem (dict[str, Any]): The arguments of `solve_orders`.
        counts (int | numpy.ndarray): The order in each state.
    """

    def __init__(self, problem: dict[str, Any], counts: int | np.ndarray):
        falls, lead = problem["transitions"], problem["lead"]
        costs, prices = problem["period_costs"][0], problem["order_costs"][0]
        levels, sizes = len(costs), len(prices)
        self.shape = (levels, *[sizes] * max(lead - 1, 0))
        self.discount = problem["discount"][0]
        level, *slots = (grid.ravel() for grid in np.indices(self.shape))
        counts = np.broadcast_to(counts, self.shape).ravel()
        coming = [*slots, counts]  # (those that arrive first, first)
        arrivals = problem["arrivals"]
        arrivals = np.eye(sizes) if arrivals is None else arrivals
        self.costs = prices[counts].astype(float)
        rows, columns, chances = [], [], []
        for count in range(sizes):
            chance = arrivals[coming[0], count]
            if not chance.any():
                continue
            raised = np.minimum(level + count, levels - 1)
            before = raised if lead == 0 else level
            self.costs += chance * costs[before]
            for after in range(levels):
                then = after if lead == 0 else min(after + count, levels - 1)
                rows.append(np.arange(len(level)))
                columns.append(self.get_index(then, coming[1:] if slots else []))
                chances.append(chance * falls[before, after])
        size = len(level)
        columns = [np.broadcast_to(column, size) for column in columns]
        found = [np.concatenate(values) for values in (chances, rows, columns)]
        used = found[0] > 0
        self.matrix = csr_array(
            (found[0][used], (found[1][used], found[2][used])), (size, size)
        )

    def get_index(self, level: Any, slots: Sequence[np.ndarray] = ()) -> Any:
        """The index of states, without orders unless given."""
        slots = slots or [0] * (len(self.shape) - 1)
        index = level
        for size, slot in zip(self.shape[1:], slots):
            index = index * size + slot
        return index

    def get_values(self, periods: int) -> np.ndarray:
        """The expected cost from each review (rows, the last at the end) to the end."""
        values = np.zeros((periods + 1, len(self.costs)))
        for review in reversed(range(periods)):
            later = self.matrix @ values[review + 1]
            values[review] = self.costs + self.discount * later
        return values

    def get_costs(self, starts: np.ndarray, later: np.ndarray) -> np.ndarray:
        """The expected cost of following the chain from each start (columns) to each
        review (rows), and then having values from it on."""
        chance = np.zeros((len(starts), len(self.costs)))
        chance[np.arange(len(starts)), starts] = 1.0
        spent, factor, found = np.zeros(len(starts)), 1.0, []
        for values in later:
            found.append(spent + factor * (chance @ values))
            spent = spent + factor * (chance @ self.costs)
            chance = (self.matrix.T @ chance.T).T
            factor *= self.discount
        return np.array(found)


@dataclass(frozen=True)
class OrderPlan:
    """
    A policy of orders and its expected results (see `ReplenishmentModel`).
    """

    table: OrderTable | StockTable
    """OrderTable | StockTable: The orders, or the launches and purchases of a plane that
    keeps satellites on the ground."""
    values: np.ndarray
    """numpy.ndarray: The expected results from the start, by measure, satellites in
    orbit, and satellites on the ground then, without any on order."""
    satellite_cost: float
    """float: The cost of a satellite, as of the spares at the start."""
    years: float
    """float: The time of the mission (years)."""
    first_spares: int | None = None
    """int | None: The spares launched with the plane by the policy evaluated (see
    `ReplenishmentModel.evaluate`), or `None` for those of least expected cost."""
    first_ground: int | None = None
    """int | None: The spares on the ground at the start of the policy evaluated, or
    `None` for those of least expected cost."""
    launch_years: float = 0.0
    """float: The time from a launch of satellites on the ground to its arrival
    (years)."""

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, OrderPlan):
            return NotImplemented
        return self._key() == other._key() and np.array_equal(self.values, other.values)

    def __hash__(self) -> int:
        return hash(self._key())

    def _key(self) -> tuple:
        """The fields other than the values, by which plans are compared."""
        return (
            self.table,
            self.satellite_cost,
            self.years,
            self.first_spares,
            self.first_ground,
            self.launch_years,
        )

    def _get_start(
        self, spares: int | None = None, ground_spares: int | None = None
    ) -> tuple[int, int]:
        """The spares in orbit and on the ground at the start, if not given those of the
        policy evaluated, or else of least expected cost."""
        spares = self.first_spares if spares is None else spares
        ground_spares = self.first_ground if ground_spares is None else ground_spares
        costs = self.values[0, self.table.satellites :]
        orbit, ground = np.indices(costs.shape)
        costs = costs + self.satellite_cost * (orbit + ground)
        for number, found in ((spares, orbit), (ground_spares, ground)):
            if number is not None:
                if not 0 <= number <= found.max():
                    raise ValueError(
                        f"the plan has at most {found.max()} spares, not {number}"
                    )
                costs = np.where(found == number, costs, np.inf)
        found = np.unravel_index(np.argmin(costs), costs.shape)
        return int(found[0]), int(found[1])

    def metrics(
        self, spares: int | None = None, ground_spares: int | None = None
    ) -> dict[str, float]:
        """
        Gets the expected results of a plane.

        Args:
            spares (int | None): The spares launched with the plane, or `None` for those
                of the plan (see `spares`).
            ground_spares (int | None): The spares on the ground at the start, or `None`
                for those of the plan (see `ground_spares`).

        Returns:
            dict[str, float]: the present `cost` (of the spares at the start, the
                satellites ordered, their launches, and the satellites missing, but not
                of the first satellites and their launch), the `satellites` and the
                `launches` ordered, and the mean satellites `missing`, `spares` in
                orbit, and on the `ground`
        """
        spares, ground = self._get_start(spares, ground_spares)
        values = self.values[:, self.table.satellites + spares, ground]
        found = dict(zip(_METRICS, values))
        found["cost"] += self.satellite_cost * (spares + ground)
        for name in ("missing", "spares", "ground"):
            found[name] /= self.years
        return {name: float(value) for name, value in found.items()}

    @property
    def spares(self) -> int:
        """int: The spares launched with the plane: those of the policy evaluated, if
        it has any number of them, or else those of the least expected cost."""
        return self._get_start()[0]

    @property
    def ground_spares(self) -> int:
        """int: The spares on the ground at the start: those of the policy evaluated, if
        it has any number of them, or else those of the least expected cost."""
        return self._get_start()[1]

    def policy(
        self, spares: int | None = None, ground_spares: int | None = None
    ) -> OrderPolicy:
        """
        Gets the policy for a mission (see `RestorationPolicy.resupply`). If planes keep
        satellites on the ground, the lead time of the model is that of their launch, as
        in the policy, and of their production, to be given to the mission (such as by
        `RestorationPolicy.procurement_years`).

        Args:
            spares (int | None): The spares launched with each plane, or `None` for
                those of the plan (see `spares`).
            ground_spares (int | None): The spares on the ground for each plane at the
                start, or `None` for those of the plan (see `ground_spares`).

        Returns:
            OrderPolicy: the policy
        """
        spares, ground_spares = self._get_start(spares, ground_spares)
        return OrderPolicy(
            self.table,
            spares,
            self.table.review_years,
            ground_spares=ground_spares,
            launch_years=self.launch_years,
        )


@dataclass(frozen=True)
class ReplenishmentModel:  # pylint: disable=too-many-instance-attributes
    """
    A plane of satellites that fail at random, which orders others at regular reviews.

    Each satellite that operates fails at a constant rate, and each spare in orbit at
    another (`spare_failure_rate`, by default none) until it takes the place of one,
    which is known at once. Satellites ordered arrive together after a given
    time, or are lost with their launch, which is known then. The service lost depends
    on how many satellites of the plane are missing, whatever those of other planes: a
    constellation is planned one plane at a time, unless its planes share satellites on
    the ground (see `SharedStockModel`).

    Satellites ordered are launched once built, unless the plane may keep some on the
    ground (`max_ground`). It then decides at each review how many to buy, which are
    ready after a part of the lead time, and how many of those on the ground to launch,
    which arrive after the rest of it (`launch_years`). Satellites on the ground do not
    fail, and replace those in orbit sooner than others that are still to be built.

    Costs are in one unit, such as millions of dollars. The cost of a shortage sets what
    the satellites are worth: such as the value of a point of coverage for a year times
    the points lost with each number of satellites missing.

    Args:
        satellites (int): The satellites of the plane, without spares.
        failure_rate (float): The failures of a satellite in a year.
        years (float): The time of the mission, from the launch of the plane.
        lead_years (float): The time from an order to its arrival, as of detection,
            production, and the wait for a launch, rounded to whole reviews.
        satellite_cost (float): The cost of a satellite.
        launch_cost (float): The cost of each launch.
        shortage_cost (float | Sequence[float] | Callable[[int], float]): The cost of a
            year with satellites missing: of each (a number), by how many are missing
            (from 0 to all), or a function of it.
        holding_cost (float): The cost of a year of each spare in orbit.
        launch_capacity (int | None): The most satellites of a launch, or `None` for any.
        launch_failure (float): The probability that a launch fails.
        discount_rate (float): The annual discount rate.
        review_years (float): The time between reviews.
        max_spares (int): The most spares in orbit and on order, beyond the satellites
            missing. A warning tells if the best policy is likely to reach this limit, as
            others that it leaves out may then cost less.
        max_order (int | None): The most satellites ordered at a review, or `None` for
            those of a launch.
        max_ground (int): The most satellites on the ground and in production, or 0 to
            launch each once it is built. This also limits each purchase. A warning tells
            if the best policy is likely to reach the limit, or costs more than one that
            launches each satellite once it is built.
        launch_years (float): The part of the lead time from the decision to launch a
            satellite on the ground to its arrival, rounded to whole reviews.
        ground_cost (float): The cost of a year of each satellite on the ground.
        spare_failure_rate (float): The failures of a spare in orbit in a year: a
            share of `failure_rate` (see `FailureModel.spare_aging` for its values).

    Example:
        What adapting orders to the state of a plane saves over the best reorder
        point, and what keeping spares on the ground then saves, which are launched in
        a quarter of a year::

            import dataclasses

            from tatc.tradespace import ReplenishmentModel

            model = ReplenishmentModel(
                satellites=6, failure_rate=0.1, years=12, lead_years=1,
                satellite_cost=20, launch_cost=15, shortage_cost=30, launch_capacity=3,
                max_spares=8,
            )
            plan = model.optimize()
            policy, fixed = model.optimize_reorder()
            saving = fixed.metrics()["cost"] - plan.metrics()["cost"]

            model = dataclasses.replace(model, max_ground=3, launch_years=0.25)
            ground = model.optimize()
            saving = plan.metrics()["cost"] - ground.metrics()["cost"]
            spares = ground.spares, ground.ground_spares  # (at the start)
    """

    satellites: int
    failure_rate: float
    years: float
    lead_years: float
    satellite_cost: float
    launch_cost: float
    shortage_cost: float | Sequence[float] | Callable[[int], float]
    holding_cost: float = 0.0
    launch_capacity: int | None = None
    launch_failure: float = 0.0
    discount_rate: float = 0.0
    review_years: float = 0.25
    max_spares: int = 4
    max_order: int | None = None
    max_ground: int = 0
    launch_years: float = 0.0
    ground_cost: float = 0.0
    spare_failure_rate: float = 0.0

    def __post_init__(self):
        for name in (
            "failure_rate",
            "lead_years",
            "satellite_cost",
            "launch_cost",
            "max_ground",
            "launch_years",
            "spare_failure_rate",
        ):
            if not getattr(self, name) >= 0:
                raise ValueError(f"{name} must not be negative")
        for name in ("years", "review_years"):
            if not getattr(self, name) > 0:
                raise ValueError(f"{name} must be positive")
        set_counts(self, "satellites", "max_spares", "max_ground")
        for name in ("launch_capacity", "max_order"):
            if getattr(self, name) is not None:
                set_counts(self, name)
        if self.satellites < 1 or self.max_spares < 0:
            raise ValueError("a plane needs satellites, and max_spares not negative")
        if not 0 <= self.launch_failure < 1:
            raise ValueError("launch_failure must be a probability below 1")
        if not self.discount_rate > -1:
            raise ValueError("the discount rate must be greater than -1")
        for name in ("launch_capacity", "max_order"):
            value = getattr(self, name)
            if value is not None and value < 1:
                raise ValueError(f"{name} must be at least 1")
        if self.max_ground and self.flight >= self.lead:
            raise ValueError(
                "satellites on the ground need a lead time longer than that of their "
                + "launch, by a review or more"
            )
        self.shortages()

    @property
    def periods(self) -> int:
        """int: The number of reviews."""
        return max(round(self.years / self.review_years), 1)

    @property
    def lead(self) -> int:
        """int: The reviews from an order to its arrival."""
        # (whose number is whole in the mission, so that they may not be
        # `review_years` apart)
        return round(self.lead_years / (self.years / self.periods))

    @property
    def flight(self) -> int:
        """int: The reviews from a launch of satellites on the ground to its arrival."""
        return round(self.launch_years / (self.years / self.periods))

    @property
    def largest(self) -> int:
        """int: The most satellites ordered, or launched, at a review."""
        most = self.satellites + self.max_spares
        return min(most, self.max_order or self.launch_capacity or most)

    def shortages(self) -> np.ndarray:
        """
        Gets the cost of a year with each number of satellites missing.

        Returns:
            numpy.ndarray: the costs, from none to all missing

        Raises:
            ValueError: If the costs given are not one for each number.
        """
        missing = np.arange(self.satellites + 1)
        if callable(self.shortage_cost):
            return np.array([float(self.shortage_cost(int(n))) for n in missing])
        if np.ndim(self.shortage_cost) == 0:
            return float(self.shortage_cost) * missing
        costs = np.asarray(self.shortage_cost, dtype=float)
        if costs.shape != missing.shape:
            raise ValueError(
                f"shortage_cost needs {len(missing)} values, with none to all of the "
                + f"satellites missing, not {costs.shape}"
            )
        return costs

    def _get_problem(self) -> dict[str, Any]:
        """Gets the arguments of `solve_orders`, for the measures in turn."""
        levels = np.arange(self.satellites + self.max_spares + 1)
        operating = np.minimum(levels, self.satellites)
        spares = levels - operating
        missing = self.satellites - operating
        step = self.years / self.periods
        # each level falls to the next as one of its satellites fails: the matrix
        # exponential with the identity beside gives the time at each level, too
        falls = self.failure_rate * operating + self.spare_failure_rate * spares
        rates = np.diag(-falls) + np.diag(falls[1:].astype(float), -1)
        rate = math.log1p(self.discount_rate)

        def at_levels(force: float) -> tuple[np.ndarray, np.ndarray]:
            size = len(levels)
            block = np.zeros((2 * size, 2 * size))
            block[:size, :size] = rates - force * np.eye(size)
            block[:size, size:] = np.eye(size)
            found = expm(block * step)
            return found[:size, :size], found[:size, size:]

        transitions, times = at_levels(0.0)
        _, discounted = at_levels(rate)
        nothing = np.zeros(len(levels))
        costs = self.shortages()[missing] + self.holding_cost * spares
        sizes = np.arange(self.largest + 1)
        capacity = self.launch_capacity or max(len(levels), 1)
        launches = -(-sizes // capacity)
        return {
            "transitions": transitions,
            "period_costs": np.array(
                [discounted @ costs, nothing, nothing, times @ missing, times @ spares]
            ),
            "order_costs": np.array(
                [
                    self.satellite_cost * sizes + self.launch_cost * launches,
                    sizes,
                    launches,
                    0 * sizes,
                    0 * sizes,
                ]
            ),
            "periods": self.periods,
            "lead": self.lead,
            "discount": np.array([math.exp(-rate * step), 1, 1, 1, 1]),
            "arrivals": self._get_arrivals(sizes, capacity),
        }

    def _get_arrivals(self, sizes: np.ndarray, capacity: int) -> np.ndarray | None:
        """The probability that each number of satellites arrives of each order, whose
        launches fail independently, full but for the last."""
        if self.launch_failure == 0:
            return None
        found = np.zeros((len(sizes), len(sizes)))
        for size in sizes:
            chances = np.zeros(len(sizes))
            chances[0] = 1.0
            left = size
            while left > 0:
                aboard = min(left, capacity)
                flown = np.zeros(len(sizes))
                flown[aboard:] = chances[: len(sizes) - aboard]
                chances = self.launch_failure * chances
                chances += (1 - self.launch_failure) * flown
                left -= aboard
            found[size] = chances
        return found

    def _check(self) -> None:
        """Checks that the plane does not have too many states (see `solve_orders`)."""
        _check_states(
            self.satellites + self.max_spares + 1,
            self.largest + 1,
            self.lead,
            self.periods,
            len(_METRICS),
        )

    def _warn(self, most: int, chance: float = 0.0) -> None:
        """Warns if the best policy has the most spares that the model allows, or has
        them on order during the mission with a probability."""
        if most >= self.max_spares or chance > _LIKELY:
            warnings.warn(
                f"the best policy has max_spares ({self.max_spares}) spares in orbit "
                + "and on order, and may cost less with more: increase max_spares, unless "
                + "a plane cannot have more",
                stacklevel=3,
            )

    def _get_spares_chance(
        self, table: OrderTable | StockTable, spares: int, ground: int = 0
    ) -> float:
        """Gets the probability that a policy has the most spares that the model allows,
        in orbit and on order, at any review, from those in orbit and on the ground at
        the start."""
        problem = self._get_problem()
        if isinstance(table, StockTable):
            decisions, flight = (table.launches, table.purchases), self.flight
        else:
            launches = table.orders[..., None]  # (with none on the ground)
            decisions, flight = (launches, np.zeros_like(launches)), self.lead
        return compute_full_chance(
            problem["transitions"],
            decisions,
            (self.satellites + spares, ground),
            flight,
            problem["arrivals"],
            in_orbit=True,
        )

    def _warn_ground(self, plan: OrderPlan) -> None:
        """Warns if the limit of the satellites on the ground and in production is likely
        to matter to the best plan: if it reaches the limit (also during the mission), or
        costs more than launching each satellite once it is built, which it could do with
        a higher one."""
        problem, table = self._get_problem(), plan.table
        chance = compute_full_chance(
            problem["transitions"],
            (table.launches, table.purchases),
            (self.satellites + plan.spares, plan.ground_spares),
            self.flight,
            problem["arrivals"],
        )
        found = f"reaches max_ground ({self.max_ground})" if chance > _LIKELY else None
        if found is None:
            try:
                # pylint: disable-next=protected-access
                without = replace(self, max_ground=0)._get_plan(None)
            except ValueError:  # (too many states, as it has no smaller stocks)
                return
            least, cost = (item.metrics()["cost"] for item in (without, plan))
            if cost <= least + 1e-6 * max(abs(least), 1):
                return
            found = f"costs more with max_ground ({self.max_ground}) than without"
        warnings.warn(
            f"the best policy {found} satellites on the ground and in production, and "
            + "may cost less with more: increase max_ground, unless a plane cannot have "
            + "more",
            stacklevel=3,
        )

    def _get_stock_plan(
        self,
        decisions: tuple[np.ndarray, np.ndarray] | None = None,
        spares: int | None = None,
        ground: int | None = None,
    ) -> OrderPlan:
        """Gets the plan of some launches and purchases of a plane that keeps satellites
        on the ground (but those that would arrive after the end of the mission), or of
        those of least expected cost, with the spares at the start, if they are given.
        """
        problem = self._get_problem()
        step, rate = self.years / self.periods, math.log1p(self.discount_rate)
        held = np.arange(self.max_ground + 1)
        bought = np.arange(min(self.max_ground, self.max_order or self.max_ground) + 1)
        discounted = step if rate == 0 else -math.expm1(-rate * step) / rate
        launches = problem["order_costs"][2]
        unused, none = 0.0 * launches, 0.0 * held
        if decisions is not None:
            decisions = tuple(numbers.copy() for numbers in decisions)
            for numbers, lead in zip(decisions, (self.flight, self.lead)):
                numbers[max(self.periods - lead, 0) :] = 0
        values, *tables = solve_stocks(
            problem["transitions"],
            np.vstack([problem["period_costs"], np.zeros(len(problem["transitions"]))]),
            np.array([self.launch_cost * launches, unused, launches, *[unused] * 3]),
            np.array([self.satellite_cost * bought, bought, *[0.0 * bought] * 4]),
            np.array([self.ground_cost * discounted * held, *[none] * 4, step * held]),
            self.periods,
            flight=self.flight,
            production=self.lead - self.flight,
            discount=np.append(problem["discount"], 1.0),
            arrivals=problem["arrivals"],
            decisions=decisions,
        )
        slots = max(self.flight - 1, 0)
        empty = [0] * (values.ndim - 3 - slots)
        return OrderPlan(
            StockTable(*tables, self.satellites, step, self.flight),
            values[(slice(None), slice(None), *[0] * slots, slice(None), *empty)],
            self.satellite_cost,
            self.years,
            spares,
            ground,
            self.flight * step,
        )

    def _get_plan(
        self, orders: np.ndarray | None, spares: int | None = None
    ) -> OrderPlan:
        """Gets the plan of some orders (but those that would arrive after the end of
        the mission), or of those of least expected cost, with the spares launched with
        the plane, if they are given."""
        if orders is not None:
            orders = orders.copy()
            orders[max(self.periods - self.lead, 0) :] = 0
        values, table = solve_orders(**self._get_problem(), orders=orders)
        values = values[(slice(None), slice(None), *[0] * (values.ndim - 2))]
        values = np.vstack([values, np.zeros(len(values[0]))])  # (none on the ground)
        return OrderPlan(
            OrderTable(table, self.satellites, self.years / self.periods),
            values[..., None],
            self.satellite_cost,
            self.years,
            spares,
        )

    def optimize(self) -> OrderPlan:
        """
        Finds the orders of least expected cost in every state of the plane, or the
        launches and purchases if it may keep satellites on the ground.

        Returns:
            OrderPlan: the orders, and their expected results
        """
        plan = self._get_stock_plan() if self.max_ground else self._get_plan(None)
        start = plan.spares, plan.ground_spares
        self._warn(plan.spares, self._get_spares_chance(plan.table, *start))
        if self.max_ground:
            self._warn_ground(plan)
        return plan

    def evaluate(
        self, policy: SparesPolicy | OrderPolicy | Callable[[OrderState], int]
    ) -> OrderPlan:
        """
        Evaluates a policy whose orders are decided at the reviews. One of reorder
        points that needs more satellites than the largest order at a review orders the
        others at the next. None are ordered that would arrive after the end of the
        mission, as in missions. If the plane may keep satellites on the ground, a rule
        of another kind returns a `PlaneOrder` in every state.

        Args:
            policy (SparesPolicy | OrderPolicy | Callable[[OrderState], int]): The
                policy, without parking orbits, or its rule, which does not depend on
                the ages of satellites or on other planes.

        Returns:
            OrderPlan: its orders, and their expected results, with the spares that the
                policy launches with each plane, or for a rule, those of least expected
                cost

        Raises:
            ValueError: If it orders, or launches with the plane, more satellites than
                the model allows, launches those on the ground in another time, or has
                another time between its reviews.
        """
        reviews = getattr(policy, "review_years", None)
        if reviews is not None and not any(
            math.isclose(reviews, years, rel_tol=1e-6)
            for years in (self.review_years, self.years / self.periods)
        ):
            raise ValueError(
                f"the policy is reviewed every {reviews} years, and the model every "
                + f"{self.review_years} (see review_years)"
            )
        rule = policy.rule if isinstance(policy, OrderPolicy) else policy
        keeps = self.max_ground > 0 and not isinstance(
            rule, (ReorderRule, SparesPolicy)
        )
        spares = getattr(policy, "most_spares", None)
        ground = getattr(policy, "ground_spares", None)
        if (spares or 0) > self.max_spares or (ground or 0) > self.max_ground * keeps:
            raise ValueError(_TOO_MANY)
        if keeps:
            if isinstance(policy, OrderPolicy):
                step = self.years / self.periods
                if round(policy.launch_years / step) != self.flight:
                    raise ValueError(
                        f"the policy launches satellites in {policy.launch_years} years, "
                        + f"and the model in {self.launch_years} (see launch_years)"
                    )
            return self._evaluate_stocks(OrderPolicy(rule).decide, spares, ground)
        self._check()
        levels, size = self.satellites + self.max_spares + 1, self.largest + 1
        slots = max(self.lead - 1, 0)
        shape = (levels, *[size] * slots)
        grids = np.indices(shape)
        held = grids.sum(axis=0)
        if isinstance(policy, SparesPolicy):
            if policy.parking_orbits:
                raise ValueError("the policy must not have parking orbits")
            rule = ReorderRule(policy.order, policy.reorder)
        step = self.years / self.periods
        left = self.years - step * np.arange(self.periods)
        orders = np.zeros((self.periods, *shape), dtype=int)
        if isinstance(rule, ReorderRule):
            if rule.order > self.largest or rule.order + rule.reorder > self.max_spares:
                raise ValueError(_TOO_MANY)
            orders[left > rule.stop_years + 1e-9] = self._get_counts(rule)
            return self._get_plan(orders, spares)
        decide = OrderPolicy(rule).decide
        for state in zip(*(grid[held < levels] for grid in grids)):
            level, *coming = (int(n) for n in state)
            known = {
                "plane": 0,
                "satellites": self.satellites,
                "missing": max(self.satellites - level, 0),
                "spares": max(level - self.satellites, 0),
                "ordered": tuple(
                    (slot + 1) * step for slot, n in enumerate(coming) for _ in range(n)
                ),
            }
            for review in range(self.periods):
                time = review * step
                orders[(review, *state)] = decide(
                    OrderState(time=time, remaining=self.years - time, **known)
                )
            counts = orders[(slice(None), *state)]
            most = min(self.largest, self.satellites + self.max_spares - sum(state))
            if np.any(counts > max(most, 0)):
                raise ValueError(_TOO_MANY)
        return self._get_plan(orders, spares)

    def _evaluate_stocks(
        self,
        decide: Callable[[OrderState], int | PlaneOrder],
        spares: int | None,
        ground_spares: int | None,
    ) -> OrderPlan:
        """Evaluates a rule of a plane that keeps satellites on the ground."""
        # pylint: disable=too-many-locals
        step, most = self.years / self.periods, self.satellites + self.max_spares
        largest = min(self.max_ground, self.max_order or self.max_ground)
        slots = max(self.flight - 1, 0)
        shape = (
            most + 1,
            *[self.largest + 1] * slots,
            self.max_ground + 1,
            *[largest + 1] * (self.lead - self.flight - 1),
        )
        check_size(math.prod(shape), self.largest + 1, self.periods, len(_METRICS))
        found = np.zeros((2, self.periods, *shape), dtype=int)
        for state in np.ndindex(shape):
            level, *coming = state[: slots + 1]
            ground, *building = state[slots + 1 :]
            if level + sum(coming) > most or ground + sum(building) > self.max_ground:
                continue
            known = {
                "plane": 0,
                "satellites": self.satellites,
                "missing": max(self.satellites - level, 0),
                "spares": max(level - self.satellites, 0),
                "ground": ground,
            }
            for name, numbers in (("ordered", coming), ("building", building)):
                known[name] = tuple(
                    (slot + 1) * step
                    for slot, n in enumerate(numbers)
                    for _ in range(n)
                )
            for review in range(self.periods):
                time = review * step
                order = decide(
                    OrderState(time=time, remaining=self.years - time, **known)
                )
                if not isinstance(order, PlaneOrder):
                    raise ValueError(
                        "the rule of a plane that keeps satellites on the ground must "
                        + f"return a PlaneOrder, not {order!r}"
                    )
                held = ground + sum(building) - order.launch + order.buy
                if (
                    order.launch > min(self.largest, most - level - sum(coming))
                    or order.buy > largest
                    or held > self.max_ground
                ) and order != PlaneOrder():
                    raise ValueError(_TOO_MANY)
                found[(slice(None), review, *state)] = order
        return self._get_stock_plan((found[0], found[1]), spares, ground_spares)

    def _get_counts(self, rule: ReorderRule) -> np.ndarray:
        """The orders of a rule in each state, at most the largest order."""
        most = self.satellites + self.max_spares
        shape = (most + 1, *[self.largest + 1] * max(self.lead - 1, 0))
        held = np.indices(shape).sum(axis=0)
        counts = rule.get_count(held - self.satellites)
        counts = np.minimum(counts, self.largest // rule.order * rule.order)
        return np.where(held <= most, counts, 0)

    def optimize_reorder(self, *, stop: bool = False) -> tuple[OrderPolicy, OrderPlan]:
        """
        Finds the reorder point and order quantity of least expected cost, the same
        throughout the mission (see `ReorderRule`), decided at the reviews. Satellites
        ordered are launched once built, without any kept on the ground.

        Args:
            stop (bool): Whether to also find when to stop ordering before the end of
                the mission.

        Returns:
            tuple[OrderPolicy, OrderPlan]: the policy, with the spares launched with
                each plane of least expected cost, and its expected results
        """
        self._check()
        step = self.years / self.periods
        problem = self._get_problem()
        idle = _Chain(problem, 0)
        later = idle.get_values(self.periods)
        spares = np.arange(self.max_spares + 1)
        starts = idle.get_index(self.satellites + spares)
        rows = max(self.periods - self.lead, 0) + 1  # (the last, if it never stops)
        best = (math.inf, ReorderRule())
        for order in range(1, self.largest + 1):
            for reorder in range(-self.satellites, self.max_spares - order + 1):
                rule = ReorderRule(order, reorder)
                chain = _Chain(problem, self._get_counts(rule))
                costs = chain.get_costs(starts, later)[:rows]
                costs = (costs if stop else costs[-1:]) + self.satellite_cost * spares
                least = float(costs.min())
                if least < best[0] - 1e-9:
                    # (the latest of equal cost)
                    last = np.flatnonzero(costs.min(axis=1) <= least + 1e-9)[-1]
                    left = self.years - step * last if stop else 0.0
                    best = (least, ReorderRule(order, reorder, float(left)))
        plan = self.evaluate(best[1])
        self._warn(max(plan.spares, best[1].order + best[1].reorder))
        return OrderPolicy(best[1], plan.spares, step), plan
