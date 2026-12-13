"""
Staged deployment paths under an uncertain process, such as the demand for
a service: sequences of states of a system (such as constellations of
increasing capacity), each deployed when the process first exceeds the
capacity of the one before it (see `Threshold`), and the exact search of
the path of least expected cost.

The expected present cost of such a path decomposes over its consecutive
stages: the deployment of each state is paid at the expected discount of
the time the process first exceeds the capacity before it, and each state
operates from then until the process first exceeds its own capacity (or
the end of the mission). With these expected discounts (see
`expected_discounts`, of every capacity at once), the costs of the paths
over a set of states are those of paths in a graph, whose cheapest path
dynamic programming finds exactly (see `optimal_path`), rather than a
heuristic that decodes paths from a few parameters (such as a jump in
capacity between stages). `ThresholdStaging` builds the graph from the
costs of the states, and `threshold_stages` the stages of a deployment
that follows a path (see `Stage`), whose costs in every scenario
`Economics.scenarios` estimates with the production and launches of a
`DeploymentSchedule`::

    discounts = expected_discounts(demand, capacities, discount_rate=0.1)
    staging = ThresholdStaging(discounts, initial, transitions, operations, final=ends)
    path = staging.search()
    stages = threshold_stages(demand, capacities[list(path.states)], planes, times)

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np

from .deployment import Stage
from ..processes import _TOLERANCE, Paths, Threshold
from ..statistics import Operator

Rule = Literal["continuous", "left"]
"""How operations accrue between times: continuously, or at the start of
each interval of the grid of the paths (a left sum, as models that step in
time count them)."""


@dataclass(frozen=True)
class PassageDiscounts:
    """
    The expected discounts of the first passages of a process across levels
    (see `expected_discounts`).

    Attributes:
        levels (numpy.ndarray): The levels.
        paid (numpy.ndarray): The expected discount factor of an amount paid
            when the process first meets each level (0 in scenarios in which
            it does not before the end).
        operated (numpy.ndarray): The expected present value of 1 a year from
            the start until the process first meets each level (or the end).
        total (float): The present value of 1 a year from the start to the
            end.
        reached (numpy.ndarray): The share of the scenarios in which the
            process meets each level before the end.
        operator (str): The condition (see `Threshold`).
    """

    levels: np.ndarray
    paid: np.ndarray
    operated: np.ndarray
    total: float
    reached: np.ndarray
    operator: Operator = ">"

    def later(self) -> np.ndarray:
        """
        Gets whether the process meets each level (columns) no sooner than
        each other (rows) in every scenario: a level beyond the other (larger,
        of `">"` and `">="`, or smaller), as the first passages of the
        running extremes of the process are.

        Returns:
            numpy.ndarray: a boolean matrix of the levels
        """
        levels = self.levels
        if self.operator in ("<", "<="):
            return levels[None, :] < levels[:, None]
        return levels[None, :] > levels[:, None]


def _first_indices(
    values: np.ndarray, levels: np.ndarray, operator: Operator
) -> np.ndarray:
    """
    The index of the first column of each row of values at which each level
    is met (the number of columns if never), from the running extremes of
    the rows, which are monotone (a row per scenario, a column per level).
    """
    if operator in ("<", "<="):
        values, levels = -values, -levels
        operator = ">" if operator == "<" else ">="
    running = np.maximum.accumulate(values, axis=1)
    side = "right" if operator == ">" else "left"
    return np.stack([np.searchsorted(row, levels, side) for row in running])


def expected_discounts(
    paths: Paths,
    levels: Sequence[float] | np.ndarray,
    discount_rate: float,
    *,
    operator: Operator = ">",
    times: Sequence[float] | None = None,
    end: float | None = None,
    start: float = 0.0,
    rule: Rule = "continuous",
) -> PassageDiscounts:
    # pylint: disable=too-many-arguments,too-many-locals
    """
    Computes the expected discounts of the first passages of a process
    across levels (such as the capacities of the states of a staged
    deployment): the first time of the decisions (`times`) at which the
    condition holds (`Threshold(paths, operator, level)`), in each scenario
    of the paths, and over the scenarios, the expected discount of an amount
    paid then (`paid`, 0 if never before the end) and the expected present
    value of 1 a year until then (`operated`, until the end if never).
    Levels are computed together, from the running extremes of the paths.

    Times are in years after the first launch (as of the paths), and
    discounted from `start` years before the first launch, `(1 + r)^-(start
    + t)`.

    Args:
        paths (Paths): The sample paths of the process.
        levels (Sequence[float] | numpy.ndarray): The levels.
        discount_rate (float): The annual discount rate.
        operator (str): The condition: `">"`, `">="`, `"<"`, or `"<="`.
        times (Sequence[float] | None): The times of the decisions, or `None`
            for those of the grid of the paths before the end.
        end (float | None): The end of the mission, or `None` for the last
            time of the grid.
        start (float): The years from the start of the discounting to the
            first launch.
        rule (str): How operations accrue: `"continuous"`, or `"left"` (at
            the start of each interval of the grid, as models that step in
            time count them).

    Returns:
        PassageDiscounts: the expected discounts of the levels
    """
    if not discount_rate > -1:
        raise ValueError("the discount rate must be greater than -1")
    if rule not in ("continuous", "left"):
        raise ValueError(f"rule must be 'continuous' or 'left', not {rule!r}")
    Threshold(paths, operator)  # (checks the operator)
    grid = paths.grid
    end = float(grid[-1]) if end is None else float(end)
    if times is None:
        times = grid[grid < end - _TOLERANCE]
    times = np.asarray(times, dtype=float)
    if np.any(np.diff(times) <= 0):
        raise ValueError("the times of the decisions must increase")
    times = times[times < end - _TOLERANCE]
    levels = np.asarray(levels, dtype=float)
    values = paths.values[:, paths.index(times)] if len(times) else None
    if values is None:
        found = np.zeros((paths.count, len(levels)), dtype=int)
    else:
        found = _first_indices(values, levels, operator)
    reached = found < len(times)
    when = np.where(reached, times[np.minimum(found, max(len(times) - 1, 0))], end)
    growth = 1.0 + discount_rate
    paid = np.where(reached, growth ** -(start + when), 0.0)
    if rule == "continuous":
        operated = _accrued(when, growth, start)
        total = float(_accrued(np.asarray(end), growth, start))
    else:
        edges = np.append(grid[grid < end - _TOLERANCE], end)
        weights = growth ** -(start + edges[:-1]) * np.diff(edges)
        cumulative = np.concatenate([[0.0], np.cumsum(weights)])
        position = np.searchsorted(edges, when - _TOLERANCE, "left")
        operated = cumulative[np.minimum(position, len(weights))]
        total = float(cumulative[-1])
    return PassageDiscounts(
        levels=levels,
        paid=paid.mean(axis=0),
        operated=operated.mean(axis=0),
        total=total,
        reached=reached.mean(axis=0),
        operator=operator,
    )


def _accrued(time: np.ndarray, growth: float, start: float) -> np.ndarray:
    """The present value of 1 a year, accrued continuously from 0 to times."""
    if growth == 1.0:
        return np.asarray(time, dtype=float)
    log = math.log(growth)
    return (growth**-start - growth ** -(start + np.asarray(time))) / log


@dataclass(frozen=True)
class StagedPath:
    """
    A path of states (see `optimal_path`) and its cost.

    Attributes:
        cost (float): The cost of the path (infinite if none is possible).
        states (tuple[int, ...]): The states, in order (none if no path is
            possible).
    """

    cost: float
    states: tuple[int, ...]

    def __len__(self) -> int:
        return len(self.states)


def _forbidden_nan(values: Any) -> np.ndarray:
    """Costs as floats, with `NaN` (not allowed) as infinite."""
    array = np.asarray(values, dtype=float)
    return np.where(np.isnan(array), np.inf, array)


def optimal_path(
    initial: Sequence[float] | np.ndarray,
    transitions: np.ndarray,
    final: Sequence[float] | np.ndarray,
    *,
    stages: int | None = None,
    max_stages: int | None = None,
) -> StagedPath:
    # pylint: disable=too-many-locals
    """
    Finds the path of states of least cost by dynamic programming: the cost
    of starting in its first state, of each transition between consecutive
    states, and of ending in its last, each infinite where not allowed
    (`NaN` too). The search is exact for costs that depend only on the
    states of each transition (see `ThresholdStaging`, whose expected costs
    of staged deployments do); costs that depend on the number of stages
    (such as of a reconfigurable design) are searched one number at a time
    (`stages`).

    Args:
        initial (array-like): The cost of starting in each state (shape
            (states,)).
        transitions (numpy.ndarray): The cost of each transition, from a
            state (rows) to another (columns).
        final (array-like): The cost of ending in each state.
        stages (int | None): The number of states of the path, or `None` for
            any number up to `max_stages`.
        max_stages (int | None): The most states of a path, or `None` for
            the number of states.

    Returns:
        StagedPath: the cheapest path, with infinite cost if none is possible
    """
    start, end, weights = (
        _forbidden_nan(values) for values in (initial, final, transitions)
    )
    count = len(start)
    if weights.shape != (count, count) or end.shape != (count,):
        raise ValueError(
            f"expected {count} initial and final costs and transitions of shape "
            + f"({count}, {count})"
        )
    if stages is not None and stages < 1:
        raise ValueError("a path has at least one stage")
    limit = stages if stages is not None else (max_stages or count)
    value, backs = start.copy(), []
    best = StagedPath(math.inf, ())
    columns = np.arange(count)
    for length in range(1, limit + 1):
        if length > 1:
            total = value[:, None] + weights
            back = np.argmin(total, axis=0)
            value = total[back, columns]
            backs.append(back)
        if not np.isfinite(value).any():
            break
        if stages is None or length == stages:
            ending = value + end
            last = int(np.argmin(ending))
            if ending[last] < best.cost:
                states = [last]
                for back in reversed(backs):
                    states.append(int(back[states[-1]]))
                best = StagedPath(float(ending[last]), tuple(reversed(states)))
    return best


@dataclass(frozen=True)
class ThresholdStaging:
    """
    The expected present costs of the staged deployment paths over a set of
    states (such as constellations), each deployed when an uncertain process
    first exceeds the capacity of the one before it (the levels of the
    expected discounts, see `expected_discounts`): a path starts in a state
    at the start (paying its `initial` cost), moves from a state to another
    of larger capacity when the process first exceeds the capacity of the
    first (paying the `transitions` cost of the pair then), and operates
    each state (at its `operations` cost a year) until it moves on or the
    mission ends; it may end only in the `final` states (such as those of
    capacity above the expected demand).

    The expected cost of a path is then a sum over its transitions (see
    `expected_cost`), whose least `search` finds exactly (see
    `optimal_path`). The costs are of the states and their pairs alone: a
    cost that depends on the history of a path (such as the units built
    before, on a learning curve) is given by the states of the pair, as the
    units of a state are those of the path to it if they never decrease.

    Args:
        discounts (PassageDiscounts): The expected discounts of the
            capacities of the states (in order).
        initial (array-like): The cost of deploying each state at the start
            (infinite where a path may not start).
        transitions (numpy.ndarray): The cost of moving from each state (rows)
            to each other (columns), when paid (infinite where not allowed).
            Transitions to states of no larger capacity (beyond, see
            `PassageDiscounts.later`) are not allowed.
        operations (array-like): The cost a year of operating each state.
        final (array-like | None): Whether a path may end in each state, or
            `None` for every state.
    """

    discounts: PassageDiscounts
    initial: Any
    transitions: Any
    operations: Any
    final: Any = None

    def __post_init__(self):
        count = len(self.discounts.levels)
        for name in ("initial", "operations"):
            array = np.asarray(getattr(self, name), dtype=float)
            object.__setattr__(self, name, np.broadcast_to(array, (count,)))
        transitions = np.asarray(self.transitions, dtype=float)
        if transitions.shape != (count, count):
            raise ValueError(f"transitions must have shape ({count}, {count})")
        object.__setattr__(self, "transitions", transitions)
        final = np.ones(count, dtype=bool) if self.final is None else self.final
        final = np.broadcast_to(np.asarray(final, dtype=bool), (count,))
        object.__setattr__(self, "final", final)

    def weights(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Gets the expected costs of the graph of paths (see `optimal_path`):
        of starting in each state (its initial cost, and its operations until
        the process first exceeds its capacity), of each transition (paid at
        the expected discount of leaving the first state, and the operations
        of the second until it is left), and of ending in each state (its
        operations from then to the end).

        Returns:
            tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: the initial,
                transition, and final costs
        """
        d = self.discounts
        start = self.initial + self.operations * d.operated
        allowed = d.later() & np.isfinite(self.transitions)
        costs = np.where(allowed, self.transitions, 0.0)
        moves = d.paid[:, None] * costs + self.operations[None, :] * (
            d.operated[None, :] - d.operated[:, None]
        )
        moves = np.where(allowed, moves, np.inf)
        end = np.where(self.final, self.operations * (d.total - d.operated), np.inf)
        return start, moves, end

    def expected_cost(self, states: Sequence[int]) -> float:
        """
        Computes the expected present cost of a path of states.

        Args:
            states (Sequence[int]): The states, in order.

        Returns:
            float: the expected cost (infinite if the path is not allowed)
        """
        start, moves, end = self.weights()
        states = [int(state) for state in states]
        if not states:
            raise ValueError("a path has at least one state")
        cost = start[states[0]] + end[states[-1]]
        for a, b in zip(states[:-1], states[1:]):
            cost += moves[a, b]
        return float(_forbidden_nan(cost))

    def search(
        self, *, stages: int | None = None, max_stages: int | None = None
    ) -> StagedPath:
        """
        Finds the path of least expected cost (see `optimal_path`).

        Args:
            stages (int | None): The number of states of the path, or `None`
                for any number.
            max_stages (int | None): The most states of a path.

        Returns:
            StagedPath: the cheapest path
        """
        return optimal_path(*self.weights(), stages=stages, max_stages=max_stages)


def threshold_stages(
    paths: Paths,
    capacities: Sequence[float],
    planes: Sequence[Sequence[int] | int],
    times: float | Sequence[float],
    *,
    operator: Operator = ">",
    trigger: float = 1.0,
    lead_years: float = 0.0,
) -> list[Stage]:
    # pylint: disable=too-many-arguments
    """
    Gets the stages of a deployment that follows a path (see `Stage` and
    `DeploymentSchedule.plan`): the planes of each stage after the first,
    deployed at the first decision at which the process exceeds the
    capacity of the stages before it (times a `trigger`, such as 0.8 to
    deploy ahead of demand), for the costs of the path in every scenario,
    with the production and launches of a schedule (see
    `Economics.scenarios`).

    Args:
        paths (Paths): The sample paths of the process.
        capacities (Sequence[float]): The capacity of each state of the path
            (all of its stages so far).
        planes (Sequence[Sequence[int] | int]): The planes that each stage
            after the first adds (in the order of the layouts' planes).
        times (float | Sequence[float]): The times of the decisions (years
            after the first launch).
        operator (str): The condition (see `Threshold`).
        trigger (float): The share of the capacity at which to deploy.
        lead_years (float): The time from a decision to the production of a
            stage (see `Stage`).

    Returns:
        list[Stage]: the stages after the first
    """
    if len(planes) != len(capacities) - 1:
        raise ValueError(
            f"expected the planes of {len(capacities) - 1} stages after the first, "
            + f"not {len(planes)}"
        )
    return [
        Stage(added, times, Threshold(paths, operator, trigger * capacity), lead_years)
        for capacity, added in zip(capacities[:-1], planes)
    ]
