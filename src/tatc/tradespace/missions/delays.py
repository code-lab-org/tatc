"""
Delays of the supply of missions: how late launches fly and satellites are
produced, and how long launches stand down after one fails (see
`FailureModel`). A delay is a number of years, or a distribution of them:
exponential (`ExponentialDelay`, as the wait for a launch opportunity),
triangular (`TriangularDelay`, as from the judgment of experts), or recorded
(`RecordedDelay`, as from the history of a launcher).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import numbers
from collections.abc import Sequence
from dataclasses import dataclass


class Delay:
    """
    Base class of distributions of a delay (years). A subclass gives the delay of
    a uniform number (`from_uniform`), from which simulations draw every delay (see
    `Deployment.simulate`), and its `mean`.
    """

    @property
    def mean(self) -> float:
        """float: The mean delay (years)."""
        raise NotImplementedError

    def from_uniform(self, uniform: float) -> float:
        """
        Gets the delay whose cumulative distribution is a uniform number in
        [0, 1).

        Args:
            uniform (float): The uniform number.

        Returns:
            float: the delay (years)
        """
        raise NotImplementedError


@dataclass(frozen=True)
class ExponentialDelay(Delay):
    """
    A delay of an exponential distribution after the least one, as of a launch that
    waits for an opportunity that may come at any time.

    Args:
        scale (float): The mean delay beyond the least (years).
        least (float): The least delay (years).
    """

    scale: float
    least: float = 0.0

    def __post_init__(self):
        if self.scale < 0 or self.least < 0:
            raise ValueError("scale and least must not be negative")

    @property
    def mean(self) -> float:
        return self.least + self.scale

    def from_uniform(self, uniform):
        return self.least - self.scale * math.log1p(-float(uniform))


@dataclass(frozen=True)
class TriangularDelay(Delay):
    """
    A delay of a triangular distribution.

    Args:
        low (float): The least delay (years).
        mode (float): The most likely delay (years).
        high (float): The greatest delay (years).
    """

    low: float
    mode: float
    high: float

    def __post_init__(self):
        if not 0 <= self.low <= self.mode <= self.high or self.low == self.high:
            raise ValueError("a triangular delay needs 0 <= low <= mode <= high")

    @property
    def mean(self) -> float:
        return (self.low + self.mode + self.high) / 3

    def from_uniform(self, uniform):
        span, rise = self.high - self.low, self.mode - self.low
        if uniform * span < rise:
            return self.low + math.sqrt(uniform * span * rise)
        return self.high - math.sqrt((1 - uniform) * span * (span - rise))


@dataclass(frozen=True)
class RecordedDelay(Delay):
    """
    A delay that is one of those recorded, each as likely as the others.

    Args:
        years (Sequence[float]): The delays recorded (years).
    """

    years: Sequence[float]

    def __post_init__(self):
        years = tuple(sorted(float(value) for value in self.years))
        if not years or not all(0 <= value < math.inf for value in years):
            raise ValueError("recorded delays must be finite, and not negative")
        object.__setattr__(self, "years", years)

    @property
    def mean(self) -> float:
        return sum(self.years) / len(self.years)

    def from_uniform(self, uniform):
        return self.years[min(int(uniform * len(self.years)), len(self.years) - 1)]


def check_delay(value: float | Delay, name: str) -> None:
    """
    Checks a delay, raising a `TypeError` if it is neither a number nor a
    distribution, and a `ValueError` if negative or not finite.

    Args:
        value (float | Delay): The delay.
        name (str): Its name.
    """
    if isinstance(value, Delay):
        return
    if not isinstance(value, numbers.Real):
        raise TypeError(f"{name} must be a number of years or a Delay, not {value!r}")
    if not 0 <= value < math.inf:
        raise ValueError(f"{name} must be finite, and not negative")
