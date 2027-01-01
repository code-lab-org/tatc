"""
The random numbers of simulations of missions (see `Draws`), and the samplings of the
histories of a replicate (see `Deployment.simulate_many`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from typing import Any, Literal, get_args

import numpy as np

from ..delays import Delay
from ..failures import _BELOW_ONE


class Draws:
    """
    The random numbers of the failures of a history: uniform numbers of each
    draw (by its key), of a sampler of the histories of a replicate (such as
    `Sampler`) or from the seed of the history, from which the lives of
    satellites and the failures of launches are drawn, stressed (with their
    likelihood ratio) or not.
    """

    def __init__(
        self,
        seed: int | Sequence[int] | None,
        uniforms: Callable[[tuple, int], np.ndarray] | None = None,
        stress: float = 1.0,
        launch_stress: float = 1.0,
    ):
        self.seed, self.stress, self.launch_stress = seed, stress, launch_stress
        self.uniforms = self._from_seed if uniforms is None else uniforms
        self.log_weight = 0.0

    def _from_seed(self, key: tuple, dimensions: int) -> np.ndarray:
        """The uniform numbers of a draw, from the seed and its key."""
        seed = list(self.seed) if isinstance(self.seed, Sequence) else [self.seed]
        return np.random.default_rng([*seed, *key]).random(dimensions)

    @property
    def weight(self) -> float:
        """float: The likelihood ratio of the draws (1 without stress)."""
        return math.exp(self.log_weight)

    def life(self, life: Any, key: tuple, remaining: float) -> float:
        """
        Draws a life (years, infinite without a seed or a life), stressed
        over the time remaining in the mission, if the draws are.
        """
        if self.seed is None or life is None:
            return math.inf
        uniform = self.uniforms(key, life.dimensions)
        if self.stress == 1.0:
            return life.from_uniform(uniform)
        value, log_ratio = life.stressed(uniform, self.stress, remaining)
        self.log_weight += log_ratio
        return value

    def delay(self, delay: float | Delay, key: tuple) -> float:
        """Draws a delay (years), none without a seed, and never stressed."""
        if self.seed is None:
            return 0.0
        if isinstance(delay, Delay):
            return delay.from_uniform(float(self.uniforms(key, 1)[0]))
        return float(delay)

    def launch_fails(self, probability: float, key: tuple) -> bool:
        """Draws whether a launch fails (stressed, if the draws are)."""
        if self.seed is None or probability == 0:
            return False
        uniform = self.uniforms(key, 1)[0]
        if self.launch_stress == 1.0:
            return bool(uniform < probability)
        stressed = min(probability * self.launch_stress, 0.5)
        failed = bool(uniform < stressed)
        ratio = probability / stressed if failed else (1 - probability) / (1 - stressed)
        self.log_weight += math.log(ratio)
        return failed


class Sampler:
    """
    The uniform numbers of the failures of a history of a replicate,
    stratified over the histories of the replicate (see
    `Deployment.simulate_many`): a Latin hypercube in which, for each draw
    (each life and launch), history `k` of `K` takes a uniform number in its
    stratum of a permutation of the `K` strata of [0, 1). Each draw is keyed
    by its key, so that the same draw of the same history of a replicate
    takes the same number in every design (common random numbers).

    The permutations of a draw are the same for every history of the
    replicate, so the samplers of its histories share them in `orders` (by
    the key and dimensions of the draw), computing each once rather than once
    for each history.
    """

    def __init__(
        self,
        seed: int,
        index: int,
        histories: int,
        orders: dict[tuple, list[np.ndarray]] | None = None,
    ):
        self.seed, self.index, self.histories = seed, index, histories
        self.orders = {} if orders is None else orders

    def __call__(self, key: tuple, dimensions: int) -> np.ndarray:
        orders = self.orders.get((key, dimensions))
        if orders is None:
            strata = np.random.default_rng([self.seed, 1, self.histories, *key])
            orders = [strata.permutation(self.histories) for _ in range(dimensions)]
            self.orders[key, dimensions] = orders
        jitter = np.random.default_rng([self.seed, 2, self.index, *key])
        strata = np.array([order[self.index] for order in orders])
        numbers = (strata + jitter.random(dimensions)) / self.histories
        return np.minimum(numbers, _BELOW_ONE)


Sampling = Literal["random", "stratified"]
"""The sampling of the histories of a deployment (see
`Deployment.simulate_many`)."""

_SAMPLINGS = get_args(Sampling)
"""The samplings of the failures of histories (see `Deployment.simulate_many`)."""


def check_sampling(
    histories: int,
    sampling: Sampling,
    stress: float,
    launch_stress: float | None = None,
) -> None:
    """
    Checks the sampling of histories (see `Deployment.simulate_many`),
    raising a `ValueError` if the histories are fewer than 1, the sampling is
    unknown, or a stress is not positive.
    """
    if histories < 1:
        raise ValueError("histories must be at least 1")
    if sampling not in _SAMPLINGS:
        raise ValueError(f"sampling must be one of {_SAMPLINGS}, not {sampling!r}")
    if stress <= 0 or (launch_stress is not None and launch_stress <= 0):
        raise ValueError("stress must be positive")
