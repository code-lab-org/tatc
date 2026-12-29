"""
Judgments of designs in pairs, over the replicates that both have: designs
with different numbers of replicates (as after `tatc.tradespace.refine`) then
differ by their decisions, rather than also by the uncertain parameters of the
replicates that only one of them has (with common random numbers, see
`Design.realize`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from .criteria import Criteria
from .dominance import (
    dominance_matrix,
    dominated_by,
    dominated_plain,
    efficient,
)


@dataclass(frozen=True)
class _Shared:
    """
    Replicates (`columns`, whether each is one of them) that the designs of
    pairs of sets of replicates (`pairs`, of the numbers of the sets, the
    fewest replicates first) share.
    """

    columns: np.ndarray
    pairs: list[tuple[int, int]]


class Pairing:
    """
    The designs of a group of results, judged in pairs by criteria: a design
    dominates another by the statistics of both over the replicates that both
    have. Requirements are of each design on its own, over all of its
    replicates.

    Such dominance is not transitive, as each pair has its own replicates. A
    design that is dominated over its few replicates could dominate one with
    many over those few, and leave none efficient. The designs are therefore
    judged by their sets of replicates, the fewest first: a design is
    dominated by any design with as many replicates or more, but, of those with
    fewer, only by the efficient ones. Some design is then always efficient
    (if any meets the requirements).

    Args:
        table (Any): The statistics of the designs (`_Statistics` of
            `tatc.tradespace.summary`).
        criteria (Criteria): The criteria.
    """

    def __init__(self, table: Any, criteria: Criteria):
        self.table, self.criteria = table, criteria
        sets, members = np.unique(table.records, axis=0, return_inverse=True)
        # the sets of replicates, the fewest first
        order = np.argsort(sets.sum(axis=1), kind="stable")
        ranks = np.empty(len(order), dtype=int)
        ranks[order] = np.arange(len(order))
        sets = sets[order]
        self.ranks = ranks[members.reshape(-1)]
        """numpy.ndarray: The number of the set of replicates of each design,
        in the order of their sizes."""
        found: dict[bytes, _Shared] = {}
        for a, first in enumerate(sets):
            for b in range(a, len(sets)):
                both = first & sets[b]
                shared = found.setdefault(both.tobytes(), _Shared(both, []))
                shared.pairs.append((a, b))
        self.shared = list(found.values())
        """list: The replicates that designs of each pair of sets share."""
        self.sets = [self.ranks == a for a in range(len(sets))]
        """list: Whether each design has each set of replicates."""
        # for each set, the designs with which to compare its designs over
        # each of the shared replicates: those of sets of as many replicates
        # or more, and those of fewer
        self.steps: list[list[tuple[int, np.ndarray, bool]]] = [[] for _ in sets]
        for k, shared in enumerate(self.shared):
            for a in range(len(sets)):
                more = [d for c, d in shared.pairs if c == a]
                fewer = [c for c, d in shared.pairs if d == a and c < a]
                if more:
                    self.steps[a].append((k, np.isin(self.ranks, more), True))
                if fewer:
                    self.steps[a].append((k, np.isin(self.ranks, fewer), False))

    def judge(
        self, costs: np.ndarray, meets: np.ndarray, drawn: np.ndarray | None = None
    ) -> tuple[np.ndarray, list[np.ndarray]]:
        """
        Finds the efficient designs of all of the replicates or a resample.

        Args:
            costs (numpy.ndarray): The costs of each design (a row each) over
                all of its replicates (of the resample), by which it is
                compared with designs with which it shares no feasible
                replicate.
            meets (numpy.ndarray): Whether each design is judged and meets the
                requirements.
            drawn (numpy.ndarray | None): The replicates of the resample
                (their positions), or `None` for each once.

        Returns:
            tuple: whether each design is efficient, and the costs of the
                designs over each set of shared replicates (`shared`)
        """
        tolerances = self.criteria.tolerance_values
        known = meets & ~np.isnan(costs).any(axis=1)
        if len(self.sets) == 1:
            return efficient(costs, known, tolerances), [costs]
        tables = [self._costs(shared, costs, drawn) for shared in self.shared]
        beaten = ~known
        for members, steps in zip(self.sets, self.steps):
            own = np.flatnonzero(known & members)
            if len(own) == 0:
                continue
            for k, others, more in steps:
                table = tables[k]
                if more:
                    # (a design that any dominates, an efficient one of them does)
                    front = table[known & others]
                    front = front[~dominated_plain(front)]
                else:
                    front = table[~beaten & others]
                beaten[own] |= dominated_by(table[own], front, tolerances)
        return ~beaten, tables

    def _costs(
        self, shared: _Shared, costs: np.ndarray, drawn: np.ndarray | None
    ) -> np.ndarray:
        """
        Gets the costs of the designs over shared replicates (those of a
        resample, or all of them if it draws none), or, for designs without a
        feasible one of them, their `costs` over all of their replicates.
        """
        columns = np.flatnonzero(shared.columns)
        if len(columns) == 0:
            return costs
        if drawn is not None:
            of_both = drawn[shared.columns[drawn]]
            columns = of_both if len(of_both) > 0 else columns
        found = self.criteria.costs_of(
            self.table.compute(self.criteria.objectives, columns)
        )
        missing = np.isnan(found).any(axis=1) | ~self.table.judged(columns)
        found[missing] = costs[missing]
        return found

    def dominators(
        self, rows: np.ndarray, front: np.ndarray, tables: list[np.ndarray]
    ) -> np.ndarray:
        """
        Finds which efficient designs dominate designs in pairs.

        Args:
            rows (numpy.ndarray): The designs (their positions).
            front (numpy.ndarray): Whether each design is efficient.
            tables (list[numpy.ndarray]): The costs over each set of shared
                replicates (see `judge`).

        Returns:
            numpy.ndarray: whether each design (a row for each of `rows`) is
                dominated by each efficient design (a column for each design)
        """
        found = np.zeros((len(rows), len(front)), dtype=bool)
        tolerances = self.criteria.tolerance_values
        for table, shared in zip(tables, self.shared):
            for a, b in shared.pairs:
                for own, other in dict.fromkeys([(a, b), (b, a)]):
                    mine = np.flatnonzero(self.sets[own][rows])
                    theirs = np.flatnonzero(front & self.sets[other])
                    if len(mine) == 0 or len(theirs) == 0:
                        continue
                    found[np.ix_(mine, theirs)] = dominance_matrix(
                        table[rows[mine]], table[theirs], tolerances
                    )
        return found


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
