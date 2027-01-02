"""
The satellites on the ground that the planes of a constellation share: how many to buy for
all of them, and how many to launch to each plane, for the least expected cost (see
`SharedStockModel`).

The states of several planes are too many to solve exactly. Each plane instead decides
what to launch by its own dynamic program (see `solve_orders`), given the chance that a
satellite is on the ground, and satellites are bought up to a target for all planes at
each review, from another one, of the satellites on the ground. Simulations give that
chance, and choose what the second one pays for the satellites that planes wait for.
This is not the best policy of all, but `SharedStockModel.compute_bound` gives a cost that
none is below::

    plane = ReplenishmentModel(
        satellites=2, failure_rate=0.05, years=10, lead_years=1, satellite_cost=50,
        launch_cost=20, shortage_cost=100, max_spares=0, launch_years=0.25,
    )
    plan = SharedStockModel(plane, planes=8).optimize()
    policy = RestorationPolicy(resupply=plan.policy(), detection_years=0)

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from typing import Any, NamedTuple

import numpy as np

from ...hashing import digest
from ..ordering import OrderPolicy, OrderState, PlaneOrder, PlaneStock
from .replenishment import OrderTable, ReplenishmentModel, solve_orders
from .stocking import place_arrivals

_PRICES = (0.025, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6)
"""The costs of a satellite waited for of which to try each, relative to the cost of a
satellite missing for the same time."""
_ROUNDS = 4  # (the chances of satellites on the ground, each from the policy before)
_TRIALS = 1000  # (the most simulations of each policy compared)
_NEVER = -(10**6)  # (a target at which none are bought)
_METRICS = ("cost", "satellites", "launches", "missing", "spares", "ground")


@dataclass(frozen=True)
class SharedTable:
    """
    The rule of a policy of planes that share the satellites on the ground (see
    `OrderPolicy.shared_ground`): tables of what each launches, and of how many
    satellites to have on the ground and in production, by the time left.

    A plane that decides leaves satellites on the ground to those with fewer satellites
    that want them, too. It buys as many as the target lacks, beyond what all planes want,
    of which the next plane buys those above the most of an order.
    """

    launches: np.ndarray
    """numpy.ndarray: The satellites that a plane launches, by review (the first at the
    start), satellites in orbit (with spares), those that arrive at each of the next
    reviews before one launched now would, and satellites on the ground (the last, that
    number or more)."""
    targets: np.ndarray
    """numpy.ndarray: The satellites to have on the ground and in production, without
    those that planes want now, by review."""
    satellites: int
    """int: The satellites of each plane, without spares."""
    review_years: float
    """float: The time between reviews (years)."""
    max_order: int | None = None
    """int | None: The most satellites that a plane buys at a review, or `None` for
    any."""

    def _key(self) -> tuple:
        """What tables are compared by: with all of their numbers, whatever the types of
        their arrays."""
        tables = (self.launches, self.targets)
        hashes = (
            digest(np.ascontiguousarray(table, dtype=np.int32).tobytes(), 16)
            for table in tables
        )
        years = float(self.review_years)
        return self.satellites, years, self.max_order, self.launches.shape, *hashes

    def __repr__(self) -> str:
        satellites, years, most, shape, launches, targets = self._key()
        return (
            f"SharedTable(satellites={satellites}, review_years={years}, "
            + f"max_order={most}, shape={shape}, launches={launches}, "
            + f"targets={targets})"
        )

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, SharedTable):
            return NotImplemented
        return self._key() == other._key()

    def __hash__(self) -> int:
        return hash(self._key())

    def _get_launches(self, review: int, stock: PlaneStock) -> tuple[int, np.ndarray]:
        """Gets the satellites of a plane, in orbit and on the way, and how many it
        launches by the number on the ground."""
        _, levels, *sizes, _ = self.launches.shape
        held = stock.operating + stock.spares
        placed = place_arrivals(stock.expected, sizes, self.review_years)
        if placed is None:
            return held + len(stock.expected), np.zeros(1, dtype=int)
        slots, others = placed  # (others late, or launched for the next review)
        level = min(max(held + others, 0), levels - 1)
        return held + len(stock.expected), self.launches[(review, level, *slots)]

    def __call__(self, state: OrderState) -> PlaneOrder:
        """
        Gets how many satellites to launch to a plane, and to buy for all.

        Args:
            state (OrderState): The state of the plane.

        Returns:
            PlaneOrder: the numbers of satellites

        Raises:
            ValueError: If the plane has another number of satellites than the table, or
                does not share those on the ground.
        """
        if state.satellites != self.satellites:
            raise ValueError(
                f"the orders are for planes of {self.satellites} satellites, not "
                + f"{state.satellites} (see ReplenishmentModel.satellites)"
            )
        if not any(stock.shared for stock in state.planes):
            raise ValueError(
                "the orders are for planes that share the satellites on the ground (see "
                + "OrderPolicy.shared_ground)"
            )
        left = math.ceil(state.remaining / self.review_years - 1e-6)
        if left < 1:
            return PlaneOrder()
        review = max(len(self.targets) - left, 0)
        planes = [
            (*self._get_launches(review, stock), index)
            for index, stock in enumerate(state.planes)
            if stock.shared
        ]
        ground, launch = state.ground, 0
        for _, launches, index in sorted(planes, key=lambda item: (item[0], item[2])):
            launch = int(launches[min(ground, len(launches) - 1)])
            if index == state.plane:
                break
            ground -= launch
        wanted = sum(int(launches[-1]) for _, launches, _ in planes)
        supply = state.ground + len(state.building) - wanted
        buy = max(int(self.targets[review]) - supply, 0)
        return PlaneOrder(launch, min(buy, self.max_order or buy))


class _Draw(NamedTuple):
    """What simulations of a policy give."""

    metrics: np.ndarray
    """The results of each simulation (columns), by measure."""
    supply: np.ndarray
    """The share of decisions of a plane with each number of satellites on the ground
    (columns; the last, that number or more), by review."""
    wanted: np.ndarray
    """The satellites launched at each review (rows) of each simulation."""


@dataclass(frozen=True)
class SharedPlan:
    """
    A policy of planes that share the satellites on the ground, and its expected results
    (see `SharedStockModel`).
    """

    table: SharedTable
    """SharedTable: The launches of each plane, and the targets of those to buy."""
    spares: int
    """int: The spares launched with each plane."""
    ground_spares: int
    """int: The spares on the ground at the start, for all planes."""
    launch_years: float
    """float: The time from a launch of satellites on the ground to its arrival
    (years)."""
    results: tuple[float, ...]
    """tuple[float, ...]: The mean results of the simulations, as `metrics` names
    them."""
    error: float
    """float: The standard error of the mean cost."""

    def metrics(self) -> dict[str, float]:
        """
        Gets the expected results of all planes together, which are means of simulations.

        Returns:
            dict[str, float]: the present `cost` (of the spares at the start, the
                satellites bought, their launches, and the satellites missing, but not
                of the first satellites and their launches), the `satellites` bought
                and the `launches` after the start, and the mean satellites `missing`,
                `spares` in orbit, and on the `ground`
        """
        return dict(zip(_METRICS, self.results))

    def policy(self) -> OrderPolicy:
        """
        Gets the policy for a mission (see `RestorationPolicy.resupply`). The lead time of
        the model is that of the launch, as in the policy, and of the production of
        satellites, to be given to the mission (such as by
        `RestorationPolicy.procurement_years`).

        Returns:
            OrderPolicy: the policy
        """
        return OrderPolicy(
            self.table,
            self.spares,
            self.table.review_years,
            ground_spares=self.ground_spares,
            launch_years=self.launch_years,
            shared_ground=True,
        )


@dataclass(frozen=True)
class SharedStockModel:
    """
    Planes alike that share the satellites on the ground, each of which is launched to
    the plane that needs it.

    A plane that seldom loses a satellite has little use for one of its own on the ground,
    which several planes may share. What this saves is at most the difference between the
    cost of planes that each have their own (`ReplenishmentModel.optimize`, with
    `max_ground`) and that of `compute_bound`, both of which are soon found. It is small if
    planes are large, or have enough spares in orbit.

    The policy found is close to the best, but not the best: in cases with two planes that
    can be solved exactly, it costs up to a few percent more (see the validation notebook
    `ValidateSharedSpares`). For few planes it may therefore cost more than satellites on
    the ground that are not shared, which then are the better plan.

    Args:
        plane (ReplenishmentModel): Each plane, with the time to launch satellites on the
            ground (`launch_years`) and their cost (`ground_cost`). Its `max_ground` is
            not used: as many are on the ground as cost the least. Its `max_order` limits
            what each plane launches and what it buys at a review, so that all planes buy
            at most `planes` times as many.
        planes (int): The planes.

    Example:
        What eight planes of two satellites save if they share the satellites on the
        ground, and the most that any policy could::

            import dataclasses

            from tatc.tradespace import ReplenishmentModel, SharedStockModel

            plane = ReplenishmentModel(
                satellites=2, failure_rate=0.05, years=10, lead_years=1,
                satellite_cost=50, launch_cost=20, shortage_cost=100, max_spares=0,
                launch_years=0.25, max_ground=3,
            )
            separate = 8 * plane.optimize().metrics()["cost"]
            model = SharedStockModel(plane, planes=8)
            plan = model.optimize(runs=500)
            saving = separate - plan.metrics()["cost"]
            most = separate - model.compute_bound()
    """

    plane: ReplenishmentModel
    planes: int

    def __post_init__(self):
        if self.planes != int(self.planes) or self.planes < 1:
            raise ValueError(f"planes must be a number of them, not {self.planes}")
        object.__setattr__(self, "planes", int(self.planes))
        if self.plane.flight >= self.plane.lead:
            raise ValueError(
                "satellites on the ground need a lead time longer than that of their "
                + "launch, by a review or more"
            )
        if self.plane.discount_rate < 0:
            raise ValueError("the discount rate must not be negative")

    def _get_supplied(self) -> ReplenishmentModel:
        """The model of a plane for which satellites are always on the ground."""
        return replace(self.plane, lead_years=self.plane.launch_years, max_ground=0)

    def compute_bound(self) -> float:
        """
        Computes a cost of all planes that no policy is below: that of planes for which
        a satellite is always on the ground, bought as it is launched. This is of
        policies with at most the `max_spares` of each plane, of which others with more
        may cost less: a warning tells if it is likely to matter.

        Returns:
            float: the expected present cost (see `SharedPlan.metrics`)
        """
        # pylint: disable=protected-access
        model = self._get_supplied()
        plan = model._get_plan(None)
        model._warn(plan.spares, model._get_spares_chance(plan.table, plan.spares))
        return self.planes * plan.metrics()["cost"]

    def optimize(self, *, runs: int = 4000, seed: int = 0) -> SharedPlan:
        """
        Finds a policy of low expected cost by dynamic programs and simulations.

        Args:
            runs (int): The simulations of the expected results of the policy, and of
                each of those compared up to 1000.
            seed (int): The seed of the simulations.

        Returns:
            SharedPlan: the policy, and its expected results, of other simulations than
                those that chose it
        """
        if runs < 2:
            raise ValueError("runs must be at least 2")
        search, trials = _Search(self), min(runs, _TRIALS)
        seeds = np.random.SeedSequence(seed).spawn(3)
        worth = float(np.max(np.diff(self.plane.shortages()), initial=0.0))
        best = None
        for price in _PRICES:
            supply = None
            for _ in range(_ROUNDS):
                spares, launches = search.solve_planes(supply)
                wanted = search.draw(spares, launches, None, 0, trials, seeds[0]).wanted
                targets, ground = search.solve_ground(wanted, price * worth)
                found = search.draw(spares, launches, targets, ground, trials, seeds[1])
                cost = float(found.metrics[0].mean())
                if best is None or cost < best[0]:
                    best = cost, spares, launches, targets, ground
                # (the mean with those before, as the two may alternate)
                last = found.supply if supply is None else supply
                supply = (found.supply + last) / 2
        _, spares, launches, targets, ground = best
        # (of the launches if there are satellites on the ground)
        table = OrderTable(launches[..., -1], self.plane.satellites, search.step)
        # pylint: disable=protected-access
        chance = self._get_supplied()._get_spares_chance(table, spares)
        self.plane._warn(spares, chance)
        found = search.draw(spares, launches, targets, ground, runs, seeds[2]).metrics
        return SharedPlan(
            SharedTable(
                launches,
                targets,
                self.plane.satellites,
                search.step,
                self.plane.max_order,
            ),
            spares,
            ground,
            self.plane.flight * search.step,
            tuple(float(value) for value in found.mean(axis=1)),
            float(found[0].std(ddof=1) / math.sqrt(runs)),
        )


class _Search:
    """
    The dynamic programs and the simulations of planes that share the satellites on the
    ground. At each review, those due arrive, some on the ground are launched, others
    are bought, and satellites in orbit then fail until the next.

    Args:
        model (SharedStockModel): The model.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(self, model: SharedStockModel):
        self.model, self.plane = model, model.plane
        # pylint: disable-next=protected-access
        self.problem: dict[str, Any] = model._get_supplied()._get_problem()
        self.periods, self.flight = self.problem["periods"], self.problem["lead"]
        self.production = self.plane.lead - self.flight
        self.step = self.plane.years / self.periods
        self.last = self.periods - self.flight  # (the reviews with launches in time)
        self.discount = float(self.problem["discount"][0])
        rate = math.log1p(self.plane.discount_rate)
        held = self.step if rate == 0 else -math.expm1(-rate * self.step) / rate
        self.held = held  # (the time of a period, discounted)
        self.sizes = self.problem["order_costs"].shape[1]
        most = self.plane.max_order  # (the most that all planes buy at a review)
        self.largest = None if most is None else most * model.planes

    def solve_planes(self, supply: np.ndarray | None) -> tuple[int, np.ndarray]:
        """Finds the spares launched with each plane, and its later launches, given the
        probability of each number of satellites on the ground at each review."""
        if supply is None:
            supply = np.zeros((self.periods, self.sizes))
            supply[:, -1] = 1.0
        problem = dict(self.problem)
        for name in ("period_costs", "order_costs", "discount"):
            problem[name] = problem[name][:1]
        values, launches = solve_orders(**problem, supply=supply)
        costs = values[(0, slice(None), *[0] * (values.ndim - 2))]
        costs = costs[self.plane.satellites :]
        costs = costs + self.plane.satellite_cost * np.arange(len(costs))
        return int(np.argmin(costs)), launches

    def solve_ground(self, wanted: np.ndarray, price: float) -> tuple[np.ndarray, int]:
        """Finds the satellites to have on the ground and in production after each
        review, and on the ground at the start, without those that planes want, for the
        cost of the satellites bought, those on the ground, and a price of each year that
        planes wait for one, from samples of those wanted at each review."""
        cost, later = self.plane.satellite_cost, self.production
        total = np.vstack([np.zeros((1, wanted.shape[1]), int), wanted.cumsum(axis=0)])
        most = int(total[-1].max()) + 1
        # (levels above `-most` stay on the grid, whatever is wanted later)
        levels = np.arange(-2 * most, most + 1)
        kept = self.plane.ground_cost * levels
        losses = self.held * np.where(levels >= 0, kept, -price * levels)

        def expect(values: np.ndarray, falls: np.ndarray) -> np.ndarray:
            """The mean of values by level once the level falls."""
            counts = np.bincount(falls) / len(falls)
            index = np.arange(len(levels))
            return sum(
                chance * values[np.maximum(index - fall, 0)]
                for fall, chance in enumerate(counts)
                if chance > 0
            )

        targets = np.full(self.periods, _NEVER)
        values = np.zeros(len(levels))
        for review in reversed(range(self.periods)):
            if review + 1 < self.periods:
                values = self.discount * expect(values, wanted[review + 1])
            if review + later >= self.last:
                continue  # (those bought would be too late)
            falls = total[review + later + 1] - total[review + 1]
            totals = values + self.discount**later * expect(losses, falls)
            bought = cost * levels + totals
            best = most + int(np.argmin(np.round(bought[most:], 9)))
            targets[review] = levels[best]
            # (as near to the target as the largest order comes)
            index = np.arange(len(levels))
            raised = index + (len(levels) if self.largest is None else self.largest)
            raised = np.maximum(np.minimum(raised, best), index)
            values = np.where(index < best, bought[raised] - cost * levels, totals)
        start = cost * levels + expect(values, wanted[0])
        for review in range(min(later, self.last)):
            start += self.discount**review * expect(losses, total[review + 1])
        start = start[levels >= 0]
        return targets, int(np.argmin(np.round(start, 9)))

    def draw(
        self,
        spares: int,
        launches: np.ndarray,
        targets: np.ndarray | None,
        ground: int,
        runs: int,
        seed: np.random.SeedSequence,
    ) -> _Draw:
        """Simulates the planes, which launch and buy satellites as `SharedTable` does,
        or without targets, as if those wanted were always on the ground."""
        # pylint: disable=too-many-arguments,too-many-locals
        rng, count = np.random.default_rng(seed), self.model.planes
        falls = self.problem["transitions"].cumsum(axis=1)
        arrivals, most = self.problem["arrivals"], len(falls) - 1
        period_costs = self.problem["period_costs"]
        launch_numbers = self.problem["order_costs"][2]
        each, cost = np.arange(runs), self.plane.satellite_cost
        level = np.full((runs, count), self.plane.satellites + spares)
        coming = [np.zeros_like(level) for _ in range(max(self.flight - 1, 0))]
        held = np.full(runs, ground)
        building = [np.zeros_like(held) for _ in range(self.production - 1)]
        found = np.zeros((len(_METRICS), runs))
        found[0] = cost * (count * spares + ground)
        supply = np.zeros((self.periods, self.sizes))
        wanted = np.zeros((self.periods, runs), dtype=int)
        factor = 1.0

        def pick(chances: np.ndarray, states: np.ndarray) -> np.ndarray:
            """Draws the next of each state from cumulative probabilities (rows)."""
            drawn = rng.random(states.shape)[..., None]
            return (drawn > chances[states][..., :-1]).sum(axis=-1)

        def land(launched: np.ndarray) -> np.ndarray:
            """Draws how many of those launched arrive, which is known only then."""
            if arrivals is None:
                return launched
            return pick(arrivals.cumsum(axis=1), launched)

        for review in range(self.periods):
            if review > 0 and targets is not None:
                held = held + building.pop(0)
            if review > 0 and self.flight > 0:
                level = np.minimum(level + land(coming.pop(0)), most)
            wants = launches[review][(level, *coming)]  # (by the number on the ground)
            launch = wants[..., -1].astype(int)
            wanted[review] = launch.sum(axis=1)
            if targets is not None:
                target = targets[review] - (held + sum(building) - wanted[review])
                order = np.argsort(level + sum(coming), axis=1, kind="stable")
                for plane in order.T:
                    there = np.minimum(held, self.sizes - 1)
                    supply[review] += np.bincount(there, minlength=self.sizes)
                    launch[each, plane] = wants[each, plane, there]
                    held = held - launch[each, plane]
                buy = np.clip(target, 0, self.largest)
                building.append(buy)
                found[0] += factor * cost * buy
                found[0] += factor * self.held * self.plane.ground_cost * held
                found[1] += buy
                found[5] += self.step * held
            flown = launch_numbers[launch].sum(axis=1)
            found[0] += factor * self.plane.launch_cost * flown
            found[2] += flown
            if self.flight == 0:
                level = np.minimum(level + land(launch), most)
            else:
                coming.append(launch)
            found[0] += factor * period_costs[0][level].sum(axis=1)
            found[3] += period_costs[3][level].sum(axis=1)
            found[4] += period_costs[4][level].sum(axis=1)
            level = pick(falls, level)
            factor *= self.discount
        found[3:] /= self.plane.years
        return _Draw(found, supply / (runs * count), wanted)
