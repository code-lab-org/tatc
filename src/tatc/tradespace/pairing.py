"""
Judgments of designs in pairs, over the replicates that both have: designs
with different numbers of replicates (as after `tatc.tradespace.refine`) then
differ by their decisions, rather than also by the uncertain parameters of the
replicates that only one of them has (with common random numbers, see
`Design.realize`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
from collections.abc import Iterator, Mapping
from typing import Any

import numpy as np

from .criteria import Criteria
from .dominance import BLOCK_ELEMENTS, CHUNK, dominated_by, dominated_plain, efficient

_FEW_COMPARISONS = 50_000
"""The most comparisons of designs in pairs that are made without first leaving
out the designs that others dominate."""


class Pairing:
    """
    The designs of a group of results, judged in pairs by criteria: a design
    dominates another by the statistics of both over the replicates in which
    both have values of the objectives (that both have, and in which both are
    feasible). Two designs without such a replicate are compared over all of
    the replicates of each. Requirements are of each design on its own, over
    all of its replicates.

    Such dominance is not transitive, as each pair has its own replicates. A
    design that is dominated over its few replicates could dominate one with
    many over those few, and leave none efficient. The designs are therefore
    judged by their sets of replicates (with values), the fewest first: a
    design is dominated by any design with the same or more replicates, but, of
    those with fewer, only by the efficient ones (different sets of as many
    replicates are judged in a fixed order, as if the later had more). Some
    design is then always efficient (if any meets the requirements).

    Comparisons are by tables of costs: `tables[k][i]` are the costs of design
    `i` over the replicates that it shares with designs of the set of
    replicates `k`.

    Args:
        table (Any): The statistics of the designs (`_Statistics` of
            `tatc.tradespace.summary`).
        criteria (Criteria): The criteria.
    """

    def __init__(self, table: Any, criteria: Criteria):
        self.table, self.criteria = table, criteria
        # whether each design has a value of each objective in each replicate
        # (of each group that the criteria combine)
        known = [
            ~np.isnan(values[name])
            for values in table.values
            for name in criteria.objectives
        ]
        sets, first, members = np.unique(
            np.hstack(known), axis=0, return_index=True, return_inverse=True
        )
        # the sets of replicates, the fewest first
        order = np.argsort(sets.sum(axis=1), kind="stable")
        ranks = np.empty(len(order), dtype=int)
        ranks[order] = np.arange(len(order))
        self.ranks = ranks[members.reshape(-1)]
        """numpy.ndarray: The number of the set of replicates of each design,
        in the order of their sizes."""
        self.sets = sets[order]
        """numpy.ndarray: Whether each set (row) has each replicate (column),
        for each objective (and group) in turn."""
        self.first = first[order]
        """numpy.ndarray: A design of each set."""
        self.by_set = np.argsort(self.ranks, kind="stable")
        """numpy.ndarray: The designs, in the order of their sets."""
        self.starts = np.searchsorted(
            self.ranks[self.by_set], np.arange(len(self.sets))
        )
        """numpy.ndarray: The position of the first design of each set (in the
        order of `by_set`)."""
        self._numbers: dict[int, np.ndarray] = {}

    def judge(
        self, costs: np.ndarray, meets: np.ndarray, drawn: np.ndarray | None = None
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Finds the efficient designs of all of the replicates or a resample.

        Args:
            costs (numpy.ndarray): The costs of each design (a row each) over
                all of its replicates (of the resample), by which designs that
                share no replicate are compared.
            meets (numpy.ndarray): Whether each design is judged and meets the
                requirements.
            drawn (numpy.ndarray | None): The replicates of the resample
                (their positions), or `None` for each once.

        Returns:
            tuple: whether each design is efficient, and the costs of the
                designs over the replicates that they share with those of each
                set (shape (sets, designs, objectives))
        """
        tolerances = self.criteria.tolerance_values
        known = meets & ~np.isnan(costs).any(axis=1)
        if len(self.sets) <= 1:  # (none without a design to judge)
            return efficient(costs, known, tolerances), costs[None]
        tables = self._tables(costs, known, drawn)
        beaten = ~known
        for k, table in enumerate(tables):
            own = np.flatnonzero(known & (self.ranks == k))
            if len(own) == 0:
                continue
            others = np.flatnonzero(np.where(self.ranks >= k, known, ~beaten))
            if len(own) * len(others) > _FEW_COMPARISONS:
                others = self._undominated(k, others, table)
            size = max(1, BLOCK_ELEMENTS // (len(others) * costs.shape[1]))
            for part in np.split(own, range(size, len(own), size)):
                mine = tables[self.ranks[others][None, :], part[:, None]]
                beaten[part] |= dominated_by(mine, table[others], tolerances)
        return ~beaten, tables

    def between(
        self, rows: np.ndarray, others: np.ndarray, tables: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets the costs by which designs are compared with others.

        Args:
            rows (numpy.ndarray): The designs (their positions).
            others (numpy.ndarray): The others (their positions).
            tables (numpy.ndarray): The costs over shared replicates (see
                `judge`).

        Returns:
            tuple: the costs of each design, and those of each other (each of
                shape (rows, others, objectives))
        """
        return (
            tables[self.ranks[others][None, :], rows[:, None]],
            tables[self.ranks[rows][:, None], others[None, :]],
        )

    def count_shared(self, rows: np.ndarray, others: np.ndarray) -> np.ndarray:
        """
        Counts the replicates over which designs are compared with others (the
        fewest of any objective, and of any group that the criteria combine).

        Args:
            rows (numpy.ndarray): The designs (their positions).
            others (numpy.ndarray): The others (their positions).

        Returns:
            numpy.ndarray: the replicates that each design (row) shares with
                each other (column)
        """
        parts = [
            part.astype(int)
            for part in np.split(
                self.sets, self.sets.shape[1] // len(self.table.replicates), axis=1
            )
        ]
        counts = np.min([part @ part.T for part in parts], axis=0)
        return counts[np.ix_(self.ranks[rows], self.ranks[others])]

    @functools.cached_property
    def _over_every(self) -> np.ndarray:
        """
        The costs over every replicate that designs share (see `judge`).
        """
        return self._over(None)

    def _over(self, columns: np.ndarray | None) -> np.ndarray:
        """
        Computes the costs of the designs over the replicates (`columns`, or
        all) that they share with those of each set (`NaN` without one).
        """
        objectives = self.criteria.objectives
        return np.stack(
            [
                self.criteria.costs_of(self.table.compute(objectives, columns, row))
                for row in self.first
            ]
        )

    def _lacking(self, tables: np.ndarray, known: np.ndarray) -> np.ndarray:
        """
        Gets whether designs cannot be compared by tables of costs with those
        of each set (shape (sets, designs)), as either lacks a cost.
        """
        missing = np.isnan(tables).any(axis=2) & known
        lacking = np.logical_or.reduceat(missing[:, self.by_set], self.starts, axis=1)
        return (lacking | lacking.T)[:, self.ranks]

    def _tables(
        self, costs: np.ndarray, known: np.ndarray, drawn: np.ndarray | None
    ) -> np.ndarray:
        """
        Gets the costs of the designs over the replicates that they share with
        those of each set: those of a resample, or, for two sets that share
        none of these, every one that they share, or, for two that share none,
        all of the replicates of each (`costs`). Two designs are always
        compared in the same way.
        """
        tables = self._over(drawn) if drawn is not None else self._over_every
        lacking = self._lacking(tables, known)
        if not lacking.any():
            return tables
        others = np.broadcast_to(costs, tables.shape)
        if drawn is not None:
            every = self._over_every
            others = np.where(self._lacking(every, known)[..., None], others, every)
        return np.where(lacking[..., None], others, tables)

    def _undominated(self, k: int, others: np.ndarray, table: np.ndarray) -> np.ndarray:
        """
        Leaves out designs with which those of a set (`k`) need not be
        compared: those that another dominates over the same shared replicates
        (a design that one dominates, an undominated one of them does).
        """
        shared = self._alike(k)[self.ranks[others]]
        kept = np.ones(len(others), dtype=bool)
        for group in np.unique(shared):
            rows = np.flatnonzero(shared == group)
            if len(rows) > CHUNK:
                kept[rows] = ~dominated_plain(table[others[rows]])
        return others[kept]

    def _alike(self, k: int) -> np.ndarray:
        """
        Gets a number for each set of replicates, the same for those that share
        the same replicates with a set (`k`).
        """
        if k not in self._numbers:
            shared = self.sets & self.sets[k]
            numbers = np.unique(shared, axis=0, return_inverse=True)[1]
            self._numbers[k] = numbers.reshape(-1)
        return self._numbers[k]


def resampled(
    table: Any, criteria: Criteria, draws: np.ndarray, pairing: Pairing | None = None
) -> Iterator[tuple[Mapping[str, np.ndarray], np.ndarray, np.ndarray, Any]]:
    """
    Judges designs over each resample of their replicates (see
    `tatc.tradespace.pareto_probability`).

    Args:
        table (Any): The statistics of the designs (`_Statistics` of
            `tatc.tradespace.summary`).
        criteria (Criteria): The criteria.
        draws (numpy.ndarray): The replicates of each resample (a row each).
        pairing (Pairing | None): The pairing by which to judge designs over
            the replicates that both share, or `None` to compare each over all
            of its own.

    Yields:
        tuple: the statistics of the designs, whether each meets the
            requirements, whether each is efficient, and the costs of a
            pairing (see `Pairing.judge`)
    """
    values, violation = table.evaluate()
    for drawn in draws:
        sample, sample_violation = table.evaluate(drawn)
        # designs without a drawn replicate keep the statistics of all of
        # theirs, and those without a feasible one are not judged
        undrawn = ~table.recorded(drawn)
        for name in sample:
            sample[name][undrawn] = values[name][undrawn]
        sample_violation[undrawn] = violation[undrawn]
        judged = table.judged(drawn) | undrawn
        meets = (sample_violation == 0) & judged
        costs, tables = criteria.costs_of(sample), None
        if pairing is None:
            front = efficient(costs, meets, criteria.tolerance_values)
        else:
            front, tables = pairing.judge(costs, meets, drawn)
        yield sample, meets, front, tables
