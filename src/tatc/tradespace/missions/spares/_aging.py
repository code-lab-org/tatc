"""
How often a stock of spares that fail as they wait is at each level, by a Markov chain,
for the analytic model of the spares of a constellation (see `evaluate_spares`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from scipy.special import gammainc, gammaincc

from ...._core.warnings import warn

_TAIL = 1e-9
"""float: The probability left out of the distributions."""
_ITERATIONS = 100
"""int: The most iterations to find a fixed point (see `find_fixed_point`)."""
_LONG_YEARS = 100.0
"""float: Longer than missions last (years): spares that fail less than once in it leave
a parking orbit with whole orders."""
_GROUPS = 16
"""int: The most groups of inventory positions, by their spares on the ground."""


def find_fixed_point(
    update: Callable[[np.ndarray], np.ndarray], start: np.ndarray
) -> np.ndarray:
    """
    Finds the values that an update leaves as they are, by iteration. Where more of a
    value leads to less of it, the updates may alternate between two sides of it, or
    even move away: each that turns back without coming much closer halves the steps.

    Args:
        update (Callable[[numpy.ndarray], numpy.ndarray]): Gets the values from others.
        start (numpy.ndarray): The first values.

    Returns:
        numpy.ndarray: the values, with a warning if they are not found
    """
    values, step = start, 1.0
    last = np.zeros(len(start))
    for _ in range(_ITERATIONS):
        change = update(values) - values
        if (np.abs(change) <= 1e-9 + 1e-6 * np.abs(values)).all():
            return values + step * change
        if change @ last < -0.5 * (last @ last):
            step /= 2
        values, last = values + step * change, change
    warn(
        "the mean stocks of spares that fail were not found, and are approximate: "
        + "simulate the policy (see simulate_spares)"
    )
    return values


@dataclass(frozen=True)
class AgingStock:
    """
    A stock of spares in orbit that fail as they wait, each at a rate, which is ordered
    once its inventory position falls below a level. It changes by the demand for it, and
    by the spares that are repaired.

    Args:
        lowest (int): The lowest inventory position: one above its reorder point.
        order (int): The spares of an order, at least as many as a demand takes.
        demand (float): The demands each year.
        aging (float): The failures of each spare each year.
        size (int): The spares of a demand.
        repaired (float): The spares repaired each year.
        extra (int): The positions above those that orders reach, if any are repaired
            (one at a time, from a stock with demands of one).
    """

    lowest: int
    order: int
    demand: float
    aging: float
    size: int = 1
    repaired: float = 0.0
    extra: int = 0

    def get_on_hand(self, levels: np.ndarray) -> np.ndarray:
        """
        Gets the spares on hand, of levels less the demands that wait for them: if any
        do, there are too few for one.

        Args:
            levels (numpy.ndarray): The levels.

        Returns:
            numpy.ndarray: the spares
        """
        return np.where(levels >= 0, levels, levels % self.size)

    def _get_moves(
        self, levels: np.ndarray, ground: np.ndarray | float
    ) -> list[tuple[int, np.ndarray]]:
        """Gets the changes of the level, and the rate of each at levels, of which spares
        on the ground do not fail."""
        # (never none, as the spares on the ground are a mean)
        on_hand = self.get_on_hand(levels)
        failing = np.where(on_hand > 0, np.maximum(on_hand - ground, 1e-3), 0.0)
        failing = self.aging * failing
        moves = [(-self.size, np.full(failing.shape, self.demand)), (-1, failing)]
        if self.repaired > 0:
            moves.append((1, np.full(failing.shape, self.repaired)))
        return moves

    def _get_positions(self, ground: np.ndarray | float) -> np.ndarray:
        """Gets how often the inventory position is at each level from the lowest."""
        index = np.arange(self.order)
        highest = self.lowest + self.order - 1
        if self.size > 1 and self.aging * highest * _LONG_YEARS < 1:
            # (spares hardly ever fail, which would leave too few for a demand)
            whole = (index % self.size == 0).astype(float)
            return whole / whole.sum()
        flows = np.zeros((self.order, self.order))
        levels = self.lowest + np.arange(self.order + self.extra)
        moves = self._get_moves(levels, ground)
        for change, rate in moves:
            target = index + change
            # (those above the highest return to it, and so leave the others as they are)
            target = np.where(
                target < 0, target + self.order, np.minimum(target, self.order - 1)
            )
            np.add.at(flows, (index, target), rate[: self.order])
        positions = _balance(flows, self.size)
        if self.extra > 0:
            # (as many rise to each position above as fall from it)
            falls = sum(rate for change, rate in moves if change < 0)
            above = np.cumprod(self.repaired / falls[self.order :])
            positions = np.append(positions, positions[-1] * above)
        return positions / positions.sum()

    def _get_ground(
        self, fixed: float, wait: float, ground: np.ndarray | float
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets the mean spares ordered that are still on the ground at each inventory
        position, and on average over the lead time after it, by the time since each
        order: that of the position to fall from where the last one raised it, and of
        whole cycles for those before, taken as gamma distributions.
        """
        levels = self.lowest + np.arange(self.order + self.extra)
        fall = -sum(change * rate for change, rate in self._get_moves(levels, ground))
        fall = np.maximum(fall, 1e-12)
        # (the mean and the variance of the time to fall past each level)
        means, variances = 1 / fall, self.size / fall**2
        means[self.order :] = variances[self.order :] = 0.0
        since = np.cumsum(means[::-1])[::-1] - means + self.size / fall
        spread = np.cumsum(variances[::-1])[::-1] - variances + (self.size / fall) ** 2
        waiting, left = np.zeros(len(levels)), np.zeros(len(levels))
        while (since - 8 * np.sqrt(spread)).min() < fixed + 30 * wait:
            shape, scale = since**2 / spread, spread / since
            soon = gammainc(shape, fixed / scale)
            late = np.zeros(len(levels))
            if wait > 0 and fixed / wait < 500:
                late = np.exp(fixed / wait - shape * np.log1p(scale / wait))
                late = late * gammaincc(shape, fixed * (1 / scale + 1 / wait))
            waiting += soon + late
            left += (fixed + wait) * soon + wait * late
            left -= since * gammainc(shape + 1, fixed / scale)
            since, spread = since + means.sum(), spread + variances.sum()
        return self.order * waiting, self.order * left / (fixed + wait)

    def get_levels(
        self,
        times: np.ndarray,
        weights: np.ndarray,
        launch: tuple[float, float] | None = None,
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Gets how often the spares on hand, less those that wait for them, are at each
        level: the inventory position before a lead time, with the changes in it (by
        uniformization of their Markov chain).

        Args:
            times (numpy.ndarray): The lead times (years), nodes of a quadrature.
            weights (numpy.ndarray): The weight of each.
            launch (tuple[float, float] | None): The constant and the mean exponential
                part of the lead times (years) of spares that wait for them on the
                ground, where they do not fail, or `None` if they are in orbit.

        Returns:
            tuple[numpy.ndarray, numpy.ndarray]: the levels, and the probability of each
        """
        count = self.order + self.extra
        before = within = np.zeros(count)
        if launch is not None and sum(launch) > 0:
            before = find_fixed_point(
                lambda ground: self._get_ground(*launch, ground)[0], before
            )
            _, within = self._get_ground(*launch, before)
        positions = self._get_positions(before)
        # (without the highest positions, which are hardly ever reached)
        above = np.cumsum(positions[::-1])[::-1]
        count = max(int(np.count_nonzero(above > 1e-4 * _TAIL)), self.order)
        positions, within = positions[:count], within[:count]
        highest = self.lowest + count - 1
        most = self.aging * max(highest, self.size - 1)
        total = self.demand + most + self.repaired
        events = _count_events(total, times, weights)
        # (spares that fail do not take it below zero, but demands do)
        demands = len(_count_events(self.demand, times, weights))
        levels = np.arange(min(self.lowest, 0) - self.size * demands, highest + 1)
        # (from groups of positions with about as many spares on the ground)
        share = within / max(float(within.max()), 1e-300)
        group = np.round(share * (_GROUPS - 1)).astype(int)
        used = np.maximum(np.bincount(group, positions), 1e-300)
        within = (np.bincount(group, positions * within) / used)[:, None]
        now = np.zeros((group.max() + 1, len(levels)))
        now[group, np.arange(-count, 0)] = positions
        moves = [
            (change, rate / total) for change, rate in self._get_moves(levels, within)
        ]
        stays = 1 - sum(rate for _, rate in moves)
        result = events[0] * now.sum(axis=0)
        for share in events[1:]:
            after = now * stays
            for change, rate in moves:
                moved = now * rate
                if change < 0:
                    after[:, :change] += moved[:, -change:]
                else:
                    after[:, change:] += moved[:, :-change]
                    after[:, -1] += moved[:, -1]
            now = after
            result += share * now.sum(axis=0)
        return levels, result / result.sum()


def _balance(flows: np.ndarray, fall: int) -> np.ndarray:
    """Gets how often a Markov chain is in each state, by the rates of its changes from
    each state (rows) to each other, which are to higher states or at most a number of
    states lower: by elimination without subtraction (Grassmann, Taksar, and Heyman,
    1985), which also holds if some are very rare."""
    flows = flows.copy()
    count = len(flows)
    for last in range(count - 1, 0, -1):
        near = slice(max(last - fall, 0), last)
        flows[:last, last] /= flows[last, near].sum()
        flows[:last, near] += np.outer(flows[:last, last], flows[last, near])
    shares = np.ones(count)
    for state in range(1, count):
        shares[state] = shares[:state] @ flows[:state, state]
    return shares / shares.sum()


def _count_events(rate: float, times: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Gets the probability of each number of events, of a rate, in lead times (the
    nodes and weights of a quadrature)."""
    used = weights > _TAIL
    means, weights = np.maximum(rate * times[used], 1e-300), weights[used]
    counts = np.arange(int(means.max() + 10 * np.sqrt(means.max())) + 20)
    factorials = np.concatenate([[0.0], np.cumsum(np.log(counts[1:]))])
    powers = counts[:, None] * np.log(means)
    shares = np.exp(powers - means - factorials[:, None]) @ weights
    kept = int(np.searchsorted(np.cumsum(shares), (1 - _TAIL) * shares.sum())) + 1
    return shares[:kept] / shares[:kept].sum()
