"""
Uncertain processes in time: values that evolve over a mission, such as the
demand for a service, a price, or the events that change an actor's
strategy (such as a partner that defects from a federation), drawn as
sample paths on a time grid (see `Paths`), the scenarios of a study.

A process (`GeometricBrownianMotion`, with jumps or not,
`OrnsteinUhlenbeck`, `PoissonProcess`, or a deterministic `LogisticGrowth`)
is drawn for each replicate as an uncertain parameter (see
`Uncertain.process`): many paths of it at once,
which every design of a replicate shares (with common random numbers, see
`Design.realize`), drawn only once in each process however many designs
read them. A deployment's stages are then decided by rules that read the
process at their decisions (see `Threshold` and `Stage`), resolved for
every scenario at once (see `Deployment.planned_scenarios`), and the
income of a mission may follow it (see `Revenue`)::

    demand = GeometricBrownianMotion.from_growth(0.05e6, 15e6, 10, volatility=0.3)
    space = space.extend(demand=Uncertain.process(demand, 10, 1 / 48, paths=10_000))

    def stages(design):
        return [
            Stage([k], DECISIONS, Threshold(design.demand, ">", 0.6 * CAPACITY[k - 1]))
            for k in (1, 2, 3)
        ]

The times of a process are in years from the beginning of its mission (its
first launch), as the times of stages (see `Stage`): its value at a time is
the value drawn at the last time of its grid at or before it (and its
initial value before the mission).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
import math
from collections.abc import Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

import numpy as np

from .statistics import _OPERATORS, Operator

if TYPE_CHECKING:
    from .missions.mission import Decision

_TOLERANCE = 1e-9
"""The tolerance (years) by which a time reads the value drawn at a time of
the grid (see `Paths.index`)."""


@dataclass(frozen=True)
class Process:
    """
    An uncertain process in time, drawn as sample paths on a time grid (see
    `Paths` and `Uncertain.process`).
    """

    def sample(
        self, times: np.ndarray, paths: int, rng: np.random.Generator
    ) -> np.ndarray:
        """
        Draws sample paths of the process.

        Args:
            times (numpy.ndarray): The times of the grid (years, increasing,
                from 0).
            paths (int): The number of paths.
            rng (numpy.random.Generator): The random number generator.

        Returns:
            numpy.ndarray: the values, a row per path and a column per time
        """
        raise NotImplementedError

    def expected(self, times: np.ndarray) -> np.ndarray:
        """
        Gets the expected value of the process at times.

        Args:
            times (numpy.ndarray): The times (years).

        Returns:
            numpy.ndarray: the expected values
        """
        raise NotImplementedError


def _steps(times: np.ndarray) -> np.ndarray:
    """The durations between the times of a grid (after the first)."""
    return np.diff(times)


@dataclass(frozen=True)
class GeometricBrownianMotion(Process):
    """
    A geometric Brownian motion, such as the demand for a service: a
    positive value whose logarithm moves as a Brownian motion with drift,
    so that its expected value grows exponentially at the `drift` rate (a
    year), `x0 exp(drift t)`, and its relative changes over a year have a
    standard deviation of about `volatility`.

    With jumps (as a jump diffusion), the logarithm also jumps by normal
    amounts (of mean `jump_mean` and standard deviation `jump_std`) at the
    times of a Poisson process (of `jump_rate` jumps a year), such as the
    entry of a competitor or a disruptive event, compensated so that the
    expected value still grows at the drift rate.

    Args:
        initial (float): The value at time 0 (positive).
        drift (float): The rate of growth of the expected value (a year).
        volatility (float): The volatility (a year), not negative.
        jump_rate (float): The jumps a year, not negative.
        jump_mean (float): The mean of a jump of the logarithm.
        jump_std (float): The standard deviation of a jump of the
            logarithm, not negative.
    """

    initial: float
    drift: float = 0.0
    volatility: float = 0.0
    jump_rate: float = 0.0
    jump_mean: float = 0.0
    jump_std: float = 0.0

    def __post_init__(self):
        # (as the negation rejects NaN)
        if not self.initial > 0:  # pylint: disable=unnecessary-negation
            raise ValueError(
                "the initial value of a geometric Brownian motion must be positive"
            )
        if self.volatility < 0 or self.jump_rate < 0 or self.jump_std < 0:
            raise ValueError("volatility, jump_rate, and jump_std must not be negative")

    @classmethod
    def from_growth(
        cls,
        initial: float,
        expected: float,
        years: float,
        volatility: float = 0.0,
        **jumps: float,
    ) -> GeometricBrownianMotion:
        """
        A geometric Brownian motion whose expected value grows from `initial`
        to `expected` in `years` (as the demand of a market forecast).

        Args:
            initial (float): The value at time 0.
            expected (float): The expected value after `years`.
            years (float): The years.
            volatility (float): The volatility (a year).
            **jumps (float): The `jump_rate`, `jump_mean`, and `jump_std`.

        Returns:
            GeometricBrownianMotion: the process
        """
        if not expected > 0 or not years > 0:
            raise ValueError("the expected value and years must be positive")
        return cls(initial, math.log(expected / initial) / years, volatility, **jumps)

    @property
    def _compensation(self) -> float:
        """The expected relative change of the value by a jump."""
        return math.exp(self.jump_mean + self.jump_std**2 / 2) - 1

    def sample(
        self, times: np.ndarray, paths: int, rng: np.random.Generator
    ) -> np.ndarray:
        dt = _steps(times)
        trend = (
            self.drift - self.volatility**2 / 2 - self.jump_rate * self._compensation
        )
        increments = trend * dt + self.volatility * np.sqrt(dt) * rng.standard_normal(
            (paths, len(dt))
        )
        if self.jump_rate > 0:
            counts = rng.poisson(self.jump_rate * dt, (paths, len(dt)))
            increments += self.jump_mean * counts + self.jump_std * np.sqrt(
                counts
            ) * rng.standard_normal((paths, len(dt)))
        logs = np.concatenate(
            [np.zeros((paths, 1)), np.cumsum(increments, axis=1)], axis=1
        )
        return self.initial * np.exp(logs)

    def expected(self, times: np.ndarray) -> np.ndarray:
        return self.initial * np.exp(self.drift * np.asarray(times, dtype=float))


@dataclass(frozen=True)
class OrnsteinUhlenbeck(Process):
    """
    A mean-reverting process (Ornstein-Uhlenbeck), such as a price that
    returns toward a long-run level: its deviation from the level `mean`
    decays at the `reversion` rate (a year, so that half of it remains after
    `log(2) / reversion` years) while it moves randomly with a `volatility`
    (a year). Drawn exactly on its grid. Of the logarithm of the value if
    `log` (a positive value that reverts to `mean` in proportion, such as a
    price), with a volatility of its relative changes.

    Args:
        initial (float): The value at time 0.
        mean (float): The long-run level.
        reversion (float): The rate of reversion (a year), not negative (0
            for a Brownian motion without drift).
        volatility (float): The volatility (a year), not negative.
        log (bool): Whether the logarithm of the value reverts (the initial
            value and level then positive).
    """

    initial: float
    mean: float
    reversion: float = 1.0
    volatility: float = 0.0
    log: bool = False

    def __post_init__(self):
        if self.reversion < 0 or self.volatility < 0:
            raise ValueError("reversion and volatility must not be negative")
        if self.log and not (self.initial > 0 and self.mean > 0):
            raise ValueError(
                "a logarithmic process needs a positive initial value and mean"
            )

    def _decay(self, dt: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """The decay of the deviation over durations, and the standard
        deviation of the change."""
        k = self.reversion
        decay = np.exp(-k * dt)
        if k > 0:
            spread = self.volatility * np.sqrt(-np.expm1(-2 * k * dt) / (2 * k))
        else:
            spread = self.volatility * np.sqrt(dt)
        return decay, spread

    def sample(
        self, times: np.ndarray, paths: int, rng: np.random.Generator
    ) -> np.ndarray:
        dt = _steps(times)
        decay, spread = self._decay(dt)
        level = math.log(self.mean) if self.log else self.mean
        start = math.log(self.initial) if self.log else self.initial
        shocks = rng.standard_normal((paths, len(dt)))
        values = np.empty((paths, len(times)))
        values[:, 0] = start
        for j in range(len(dt)):
            values[:, j + 1] = (
                level + (values[:, j] - level) * decay[j] + spread[j] * shocks[:, j]
            )
        return np.exp(values) if self.log else values

    def expected(self, times: np.ndarray) -> np.ndarray:
        times = np.asarray(times, dtype=float)
        decay, spread = self._decay(times)
        if not self.log:
            return self.mean + (self.initial - self.mean) * decay
        level = math.log(self.mean)
        center = level + (math.log(self.initial) - level) * decay
        return np.exp(center + spread**2 / 2)


@dataclass(frozen=True)
class PoissonProcess(Process):
    """
    The count of events that occur at random at a constant rate (a Poisson
    process), such as the failures of a market or the defection of a
    partner: an event has occurred by a time if the count is at least 1
    there (see `Threshold`), after a time that is exponentially distributed
    (of mean `1 / rate` years).

    Args:
        rate (float): The events a year, not negative.
        initial (float): The count at time 0.
    """

    rate: float
    initial: float = 0.0

    def __post_init__(self):
        if self.rate < 0:
            raise ValueError("the rate of a Poisson process must not be negative")

    def sample(
        self, times: np.ndarray, paths: int, rng: np.random.Generator
    ) -> np.ndarray:
        counts = rng.poisson(self.rate * _steps(times), (paths, len(times) - 1))
        return self.initial + np.concatenate(
            [np.zeros((paths, 1)), np.cumsum(counts, axis=1)], axis=1
        )

    def expected(self, times: np.ndarray) -> np.ndarray:
        return self.initial + self.rate * np.asarray(times, dtype=float)


@dataclass(frozen=True)
class LogisticGrowth(Process):
    """
    A market that grows along a logistic curve to its saturation, such as the
    subscribers of a service: `K / (1 + (K / x0 - 1) exp(-rate t))`, from
    the `initial` value at time 0 toward the `saturation` K. Deterministic
    (every path the same), as a forecast whose parameters may themselves be
    uncertain (drawn for each replicate, as values of a design read by its
    process).

    Args:
        initial (float): The value at time 0 (positive).
        saturation (float): The value approached (greater than the initial).
        rate (float): The rate of growth (a year), positive.
    """

    initial: float
    saturation: float
    rate: float

    def __post_init__(self):
        if not 0 < self.initial < self.saturation:
            raise ValueError(
                "a logistic curve grows from a positive value to its saturation"
            )
        if not self.rate > 0:
            raise ValueError("the rate of a logistic curve must be positive")

    @classmethod
    def from_growth(
        cls, initial: float, saturation: float, expected: float, years: float
    ) -> LogisticGrowth:
        """
        A logistic curve that grows from `initial` to `expected` in `years`,
        toward its saturation.

        Args:
            initial (float): The value at time 0.
            saturation (float): The value approached.
            expected (float): The value after `years`, between the two.
            years (float): The years.

        Returns:
            LogisticGrowth: the process
        """
        if not initial < expected < saturation or not years > 0:
            raise ValueError(
                "the curve must grow toward its saturation over positive years"
            )
        rate = (
            -math.log((saturation / expected - 1) / (saturation / initial - 1)) / years
        )
        return cls(initial, saturation, rate)

    def sample(
        self, times: np.ndarray, paths: int, rng: np.random.Generator
    ) -> np.ndarray:
        del rng
        return np.broadcast_to(self.expected(times), (paths, len(times))).copy()

    def expected(self, times: np.ndarray) -> np.ndarray:
        times = np.asarray(times, dtype=float)
        ratio = self.saturation / self.initial - 1
        return self.saturation / (1 + ratio * np.exp(-self.rate * times))


def get_times(
    years: float | None = None,
    step: float | None = None,
    times: Sequence[float] | None = None,
) -> tuple[float, ...]:
    """
    Gets the times of the grid of sample paths: given, or every `step` years
    from 0 to `years` (with `years`, also if it is not a multiple of the
    step).

    Args:
        years (float | None): The duration (years).
        step (float | None): The step (years).
        times (Sequence[float] | None): The times (from 0, increasing).

    Returns:
        tuple[float, ...]: the times

    Raises:
        ValueError: if both or neither of the times and the duration are
            given, or the times do not start at 0 or increase.
    """
    if times is not None:
        if years is not None or step is not None:
            raise ValueError("give the times, or the years and step, not both")
        grid = np.asarray(times, dtype=float)
    else:
        if years is None or step is None or not years > 0 or not step > 0:
            raise ValueError("sample paths need positive years and step (or times)")
        count = int(math.floor(years / step + _TOLERANCE))
        grid = np.arange(count + 1) * step
        if years - grid[-1] > _TOLERANCE:
            grid = np.append(grid, years)
    if grid.ndim != 1 or len(grid) < 2 or grid[0] != 0 or np.any(np.diff(grid) <= 0):
        raise ValueError("the times of sample paths must start at 0 and increase")
    return tuple(float(time) for time in grid)


@functools.lru_cache(maxsize=4)
def _draw(paths: Paths) -> np.ndarray:
    """
    Draws the values of sample paths (once in each process, for the designs
    that share them).
    """
    rng = np.random.default_rng(paths.seed)
    values = paths.process.sample(np.asarray(paths.times), paths.count, rng)
    values = np.asarray(values, dtype=float)
    values.setflags(write=False)
    return values


@dataclass(frozen=True)
class Paths:
    """
    Sample paths of an uncertain process (see `Process`): a number of
    scenarios of its values on a grid of times (years from the beginning of
    the mission), drawn from a seed, as an uncertain parameter draws them
    for each replicate (see `Uncertain.process`). The values are drawn when
    first read (see `values`) and kept for the next designs that read the
    same paths (in each process of a study), so that a design value holds
    only the definition of the paths.

    Args:
        process (Process): The process.
        times (tuple[float, ...]): The times of the grid (see `get_times`).
        count (int): The number of paths (scenarios).
        seed (int): The seed of the paths.
    """

    process: Process
    times: tuple[float, ...]
    count: int = 1
    seed: int = 0

    def __post_init__(self):
        object.__setattr__(self, "times", get_times(times=self.times))
        if self.count < 1:
            raise ValueError("sample paths need at least one path")

    def __len__(self) -> int:
        return self.count

    @property
    def values(self) -> np.ndarray:
        """numpy.ndarray: The values, a row per path (scenario) and a column
        per time (read-only)."""
        return _draw(self)

    @property
    def grid(self) -> np.ndarray:
        """numpy.ndarray: The times of the grid (years)."""
        return np.asarray(self.times)

    def index(self, time: float | np.ndarray) -> Any:
        """
        Gets the index of the time of the grid whose value is known at a time
        (years from the beginning of the mission): the last at or before it
        (within a nanosecond), or the first before the mission.

        Args:
            time (float | numpy.ndarray): The time (or times).

        Returns:
            int | numpy.ndarray: the index (or indices)
        """
        found = np.searchsorted(self.grid, np.asarray(time) + _TOLERANCE, "right") - 1
        found = np.maximum(found, 0)
        return int(found) if np.ndim(found) == 0 else found

    def at(self, time: float, scenario: Any = None) -> Any:
        """
        Gets the values at a time (years from the beginning of the mission,
        see `index`).

        Args:
            time (float): The time.
            scenario (int | numpy.ndarray | None): The scenario (or
                scenarios), or `None` for all.

        Returns:
            float | numpy.ndarray: the value (or values)
        """
        column = self.values[:, self.index(time)]
        if scenario is None:
            return column
        found = column[scenario]
        return float(found) if np.ndim(found) == 0 else found

    def scenario(self, scenario: int | None) -> int:
        """
        Gets the scenario that a rule or income of a mission reads: the one
        given, or the only one of a single path.

        Args:
            scenario (int | None): The scenario, if any.

        Returns:
            int: the scenario

        Raises:
            ValueError: if no scenario is given of several paths, or it is
                not one of them.
        """
        if scenario is None:
            if self.count == 1:
                return 0
            raise ValueError(
                f"the paths have {self.count} scenarios: simulate a scenario "
                + "(Deployment.simulate(scenario=k)), or plan every scenario "
                + "(Deployment.planned_scenarios and Economics.scenarios)"
            )
        if not 0 <= int(scenario) < self.count:
            raise ValueError(f"no scenario {scenario} of {self.count} paths")
        return int(scenario)

    def expected(self) -> np.ndarray:
        """
        Gets the expected value of the process at the times of the grid.

        Returns:
            numpy.ndarray: the expected values
        """
        return self.process.expected(self.grid)

    def __repr__(self) -> str:
        return (
            f"Paths({self.process!r}, {len(self.times)} times to "
            + f"{self.times[-1]:g} years, count={self.count}, seed={self.seed})"
        )


@functools.lru_cache(maxsize=64)
def _first_times(threshold: Threshold) -> np.ndarray:
    """The first time of the grid at which a condition holds in each
    scenario (see `Threshold.first`), kept for the next reads."""
    found = threshold.decide(threshold.paths.times)
    grid = threshold.paths.grid
    times = np.where(found >= 0, grid[np.maximum(found, 0)], np.inf)
    times.setflags(write=False)
    return times


@dataclass(frozen=True)
class Threshold:
    """
    A condition on the value of an uncertain process in a scenario (see
    `Paths`), as a rule of a stage of a deployment (see `Stage`, which
    deploys the stage at its first decision at which the condition holds)
    or an event (the first time it holds, see `first`, as of the income of
    a mission, see `Revenue` and `Payment`)::

        Stage([1], DECISIONS, Threshold(design.demand, ">", capacity))
        defects = Threshold(design.partner, ">=", 1)  # an event of a Poisson process

    The value at a time is that of the grid at or before it (see
    `Paths.index`). A rule that reads only processes decides every scenario
    at once (see `Deployment.planned_scenarios`).

    Args:
        paths (Paths): The sample paths.
        operator (str): `">"`, `">="`, `"<"`, or `"<="`.
        level (float): The level.
    """

    paths: Paths
    operator: Operator = ">"
    level: float = 0.0

    def __post_init__(self):
        if self.operator not in _OPERATORS:
            raise ValueError(f"operator must be one of {list(_OPERATORS)}")

    def met(self, values: Any) -> Any:
        """
        Gets whether values meet the condition.

        Args:
            values (float | numpy.ndarray): The values.

        Returns:
            bool | numpy.ndarray: whether they meet it
        """
        return _OPERATORS[self.operator](values, self.level)

    def __call__(self, decision: Decision) -> bool:
        """
        Decides a stage (see `Stage`): whether the value of the scenario of
        the decision meets the condition at its time.

        Args:
            decision (Decision): The decision.

        Returns:
            bool: whether to deploy the stage
        """
        return bool(self.met(decision.value(self.paths)))

    def decide(self, times: Sequence[float]) -> np.ndarray:
        """
        Gets the first of the times of decisions (years from the beginning of
        the mission) at which the condition holds, in every scenario: its
        index among the times, or -1 if it holds at none.

        Args:
            times (Sequence[float]): The times of the decisions.

        Returns:
            numpy.ndarray: the index of each scenario
        """
        times = np.asarray(times, dtype=float)
        if len(times) == 0:
            return np.full(self.paths.count, -1)
        met = self.met(self.paths.values[:, self.paths.index(times)])
        return np.where(met.any(axis=1), met.argmax(axis=1), -1)

    def first(self, scenario: Any = None) -> Any:
        """
        Gets the first time of the grid (years from the beginning of the
        mission) at which the condition holds (the event), or infinity if it
        never does.

        Args:
            scenario (int | numpy.ndarray | None): The scenario (or
                scenarios), or `None` for all.

        Returns:
            float | numpy.ndarray: the time (or times)
        """
        times = _first_times(self)
        if scenario is None:
            return times
        found = times[scenario]
        return float(found) if np.ndim(found) == 0 else found
