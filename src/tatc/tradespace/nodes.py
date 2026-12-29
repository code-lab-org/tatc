"""
Nodes of design spaces: design variables (including subsets of options),
fixed, derived, and uncertain values, choices, and repetitions (see
`tatc.tradespace.DesignSpace`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import numbers
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np

from .hashing import canonical, digest
from .values import Scope


class Infeasible(Exception):
    """
    Raised while deciding a design that violates a constraint of its design
    space or has a variable without feasible values, and by the build or
    evaluation functions of a study to reject a design, which is then
    recorded as infeasible (see `Study`).

    Args:
        message (str): The reason.
        violation (float): The amount by which the design violates its
            constraint (positive), as for constraint-aware optimizers: the
            value of a constraint that gives one, or 1.
    """

    def __init__(self, message: str = "", violation: float = 1.0):
        super().__init__(message)
        self.violation = violation


# ---------------------------------------------------------------------------
# nodes
# ---------------------------------------------------------------------------


class Node:
    """
    Base class of the nodes of a design space.
    """


Bound = float | Callable[[Scope], float]
"""A bound of a variable: a value, or a callable of the values decided so far."""


def _resolve_bound(bound: Any, scope: Scope) -> Any:
    """
    Resolves a bound that may be a callable of the values decided so far.
    """
    return bound(scope) if callable(bound) else bound


@dataclass(frozen=True)
class _Domain:
    """
    The values a variable may take where it is decided: a finite list of
    levels, or a continuous interval. The kind (`"real"`, `"integer"`, or
    `"categorical"`) and the step between levels inform optimizers, as does
    whether categorical levels depend on earlier decisions (`dynamic`). The
    key of an option of a subset (see `Subset`) is a continuous domain on
    [0, 1] of kind `"subset"`.
    """

    # pylint: disable=too-many-instance-attributes

    levels: list | None = None
    low: float = 0.0
    high: float = 1.0
    log: bool = False
    kind: str = "categorical"
    step: float | None = None
    dynamic: bool = False
    option: Any = None
    """The option whose key a domain of `kind` `"subset"` is (see `Subset`)."""

    def from_unit(self, u: float) -> Any:
        """
        Maps a value in [0, 1] to a value of the domain: a level (each
        level spans an equal part of [0, 1]) or a point of the interval
        (uniform, or uniform in its logarithm).
        """
        u = min(max(float(u), 0.0), 1.0)
        if self.levels is not None:
            return self.levels[min(int(u * len(self.levels)), len(self.levels) - 1)]
        if self.log:
            low, high = math.log(self.low), math.log(self.high)
            value = math.exp(low + u * (high - low))
        else:
            value = self.low + u * (self.high - self.low)
        # within the interval, beyond which rounding may reach
        return float(min(max(value, self.low), self.high))

    def to_unit(self, value: Any) -> float:
        """
        Maps a value of the domain to one in [0, 1] that `from_unit` maps to
        it: the middle of the part of its level, or the point of the interval.
        """
        if self.levels is not None:
            return (self.levels.index(value) + 0.5) / len(self.levels)
        if self.high == self.low:
            return 0.5
        if self.log:
            low, high = math.log(self.low), math.log(self.high)
            return (math.log(value) - low) / (high - low)
        return (value - self.low) / (self.high - self.low)

    def suggest(self, trial: Any, name: str) -> Any:
        """
        Suggests a value of the domain with an Optuna trial. Optuna requires
        the same options of a categorical parameter in every trial, so the
        options of a categorical variable that depend on earlier decisions
        are a parameter of their own for each set of options (named by the
        path and a hash of the options).
        """
        if self.kind == "categorical":
            if self.dynamic:
                name = f"{name}#{digest(canonical(self.levels), 8)}"
            return trial.suggest_categorical(name, self.levels)
        if self.kind == "integer":
            return trial.suggest_int(
                name, self.levels[0], self.levels[-1], step=int(self.step)
            )
        if self.levels is not None:
            value = trial.suggest_float(
                name, self.levels[0], self.levels[-1], step=self.step
            )
            # the level nearest the suggestion, without rounding errors
            index = round((value - self.levels[0]) / self.step)
            return self.levels[min(max(index, 0), len(self.levels) - 1)]
        return trial.suggest_float(name, self.low, self.high, log=self.log)


class Variable(Node):
    """
    Base class of design variables: the leaves of a design space that are
    searched by enumeration, sampling, or optimization.
    """

    def domain(self, scope: Scope) -> _Domain:
        """
        Gets the values this variable may take, given the values decided so
        far.

        Args:
            scope (Scope): The values decided so far.

        Returns:
            _Domain: the domain
        """
        raise NotImplementedError


_ROUNDING = 1e-9
"""The rounding of bounds and steps within which a level is in a range."""


def _levels(low: float, high: float, step: float, integer: bool) -> list:
    """
    Gets the levels from `low` to `high` (inclusive, within a small
    tolerance) at intervals of `step`.
    """
    count = math.floor((high - low) / step + _ROUNDING) + 1
    if integer:
        return [int(low + k * step) for k in range(max(count, 0))]
    return [round(low + k * step, 12) for k in range(max(count, 0))]


class Real(Variable):
    """
    A real-valued design variable on `[low, high]`: continuous, or discrete
    at intervals of `step` from `low`. A continuous variable cannot be
    enumerated and makes every sampled design distinct, so give it a step
    unless a search needs the continuum.

    Args:
        low (float | Callable): The lower bound, or a callable of the values
            decided so far.
        high (float | Callable): The upper bound, or a callable of the values
            decided so far.
        step (float | None): The interval between levels, or `None` for a
            continuous variable.
        log (bool): `True` to sample a continuous variable uniformly in its
            logarithm (requires a positive lower bound).
    """

    def __init__(
        self, low: Bound, high: Bound, step: float | None = None, log: bool = False
    ):
        if step is not None and log:
            raise ValueError("a discrete variable cannot be logarithmic")
        if step is not None and not step > 0:
            raise ValueError("step must be positive")
        self.low, self.high, self.step, self.log = low, high, step, log

    def domain(self, scope: Scope) -> _Domain:
        low = float(_resolve_bound(self.low, scope))
        high = float(_resolve_bound(self.high, scope))
        if high < low:
            raise Infeasible(f"empty range [{low}, {high}]")
        if self.step is not None:
            levels = _levels(low, high, self.step, integer=False)
            return _Domain(levels=levels, kind="real", step=self.step)
        if self.log and low <= 0:
            raise ValueError("a logarithmic variable requires a positive lower bound")
        return _Domain(low=low, high=high, log=self.log, kind="real")

    def __repr__(self) -> str:
        log = ", log=True" if self.log else ""
        return f"Real({self.low!r}, {self.high!r}, step={self.step!r}{log})"


class Integer(Variable):
    """
    An integer design variable from `low` to `high` (inclusive) at intervals
    of `step`. Bounds that are not integers (such as half of another value)
    are those of the integers within them.

    Args:
        low (int | Callable): The lower bound, or a callable of the values
            decided so far.
        high (int | Callable): The upper bound, or a callable of the values
            decided so far.
        step (int): The interval between levels (a positive integer).
    """

    def __init__(self, low: Bound, high: Bound, step: int = 1):
        if not step > 0 or step != int(step):
            raise ValueError(f"step must be a positive integer, not {step!r}")
        self.low, self.high, self.step = low, high, int(step)

    def domain(self, scope: Scope) -> _Domain:
        # the integers within the bounds (but for rounding)
        low = math.ceil(_resolve_bound(self.low, scope) - _ROUNDING)
        high = math.floor(_resolve_bound(self.high, scope) + _ROUNDING)
        if high < low:
            raise Infeasible(f"empty range [{low}, {high}]")
        levels = _levels(low, high, self.step, integer=True)
        return _Domain(levels=levels, kind="integer", step=self.step)

    def __repr__(self) -> str:
        return f"Integer({self.low!r}, {self.high!r}, step={self.step!r})"


class Categorical(Variable):
    """
    A design variable that takes one of a list of unordered options (for
    example, the identifiers of instruments in the catalog). Options should
    be numbers, strings, booleans, or `None` (such as of no instrument),
    which identify designs (see `Design.key`).

    Args:
        options (Sequence | Callable): The options, or a callable of the
            values decided so far.
    """

    def __init__(self, options: Sequence | Callable[[Scope], Sequence]):
        if not callable(options) and len(options) == 0:
            raise ValueError("a categorical variable requires at least one option")
        self.options = options if callable(options) else list(options)

    def domain(self, scope: Scope) -> _Domain:
        options = list(_resolve_bound(self.options, scope))
        if len(options) == 0:
            raise Infeasible("no options")
        return _Domain(levels=options, dynamic=callable(self.options))

    def __repr__(self) -> str:
        return f"Categorical({self.options!r})"


class Subset(Variable):
    """
    A design variable that takes a set of `size` distinct options of a list
    (for example, `n` of the candidate ground stations of a network). Its
    value is a tuple of the chosen options in the order of the list, so that
    sets that differ only in the order of their options are the same design.
    Options should be distinct numbers, strings, or booleans, which identify
    designs (see `Design.key`).

    The number of options may be a design variable of its own (an `Integer`
    or a `Categorical` of integers), which a design decides first, and whose
    value is also given as the column `<path>.size` of a design's values by
    path (see `Design.flat`). A set of more options than the list has is
    infeasible.

    An enumeration walks each set once (`math.comb(len(options), size)`
    sets of each size). Samples and optimizers that encode designs in a unit
    hypercube (see `optimize_pymoo`) give each option a key in [0, 1] and
    choose the `size` options of the largest keys (a random-key encoding), so
    that every point of the hypercube is a set of distinct options, random
    keys give a uniform choice of the sets, and the options of a set change
    gradually with its keys (as by the crossover and mutation of a genetic
    algorithm), also as its size changes. Optuna suggests each option's key
    (see `optimize_optuna`).

    Args:
        options (Sequence): The options, which must be distinct.
        size (int | Integer | Categorical): The number of options of a set: a
            number, or a design variable of integers.
    """

    def __init__(self, options: Sequence, size: int | Integer | Categorical):
        if callable(options) or isinstance(options, (str, bytes)):
            raise TypeError(f"the options of a subset are a sequence, not {options!r}")
        self.options = list(options)
        if len(set(map(canonical, self.options))) < len(self.options):
            raise ValueError("the options of a subset must be distinct")
        if isinstance(size, bool) or not isinstance(
            size, (numbers.Integral, Integer, Categorical)
        ):
            raise TypeError(
                "the size of a subset is a number or an Integer or Categorical "
                + f"design variable, not {size!r}"
            )
        if isinstance(size, numbers.Integral):
            if not 0 <= size <= len(self.options):
                raise ValueError(
                    f"the size of a subset of {len(self.options)} options must be "
                    + f"from 0 to {len(self.options)}, not {size}"
                )
            size = int(size)
        self.size = size

    def domain(self, scope: Scope) -> _Domain:
        """
        Gets the options of the subset, as the levels of a domain (which are
        not the values of the subset, see `Subset`).

        Args:
            scope (Scope): The values decided so far.

        Returns:
            _Domain: the domain
        """
        return _Domain(levels=list(self.options))

    def __repr__(self) -> str:
        return f"Subset({self.options!r}, size={self.size!r})"


class Fixed(Node):
    """
    A fixed value. Plain values given as children of a design space are
    wrapped as fixed values.

    Args:
        value (Any): The value.
    """

    def __init__(self, value: Any):
        self.value = value

    def __repr__(self) -> str:
        return f"Fixed({self.value!r})"


class Derived(Node):
    """
    A value computed from the values decided so far (for example, the
    equator crossing time of an orbit plane from its index). Derived values
    are not searched, and do not identify designs (see `Design.key`). A
    derived value that depends on an uncertain parameter is computed from its
    nominal value (`NaN` or `None`) until a design is realized (see
    `Design.realize`).

    Args:
        function (Callable): The function of the values decided so far.
    """

    def __init__(self, function: Callable[[Scope], Any]):
        self.function = function

    def __repr__(self) -> str:
        return f"Derived({self.function!r})"


class Uncertain(Node):
    """
    An uncertain (nuisance) parameter: a value that is not designed but
    changes the outcome of a design, such as the phase of satellites in
    their orbit planes or the epoch of an analysis. It is drawn for each
    replicate of a design (see `Design.realize`), does not identify designs
    (see `Design.key`), and takes its nominal value until then.

    The constructors of common distributions (`uniform`, `normal`,
    `triangular`, `choice`, and `seed`) name their distributions in their
    representations; their nominal values are `NaN` (or `None`), unless
    given, so that what depends on them before a design is realized is
    plainly unrealized.

    Args:
        sampler (Callable): A function that draws a value from a
            `numpy.random.Generator`.
        nominal (Any): The value before a design is realized.
        label (str | None): A description of the distribution, for the
            representation (`None` for the sampler's).
    """

    def __init__(
        self,
        sampler: Callable[[np.random.Generator], Any],
        nominal: Any = math.nan,
        label: str | None = None,
    ):
        self.sampler, self.nominal, self.label = sampler, nominal, label

    @classmethod
    def uniform(cls, low: float, high: float, nominal: Any = math.nan) -> Uncertain:
        """
        An uncertain parameter distributed uniformly on `[low, high)`.
        """
        return cls(
            lambda rng: float(rng.uniform(low, high)),
            nominal,
            f"uniform({low!r}, {high!r})",
        )

    @classmethod
    def normal(cls, mean: float, std: float, nominal: Any = math.nan) -> Uncertain:
        """
        An uncertain parameter distributed normally.
        """
        return cls(
            lambda rng: float(rng.normal(mean, std)),
            nominal,
            f"normal({mean!r}, {std!r})",
        )

    @classmethod
    def triangular(
        cls, low: float, mode: float, high: float, nominal: Any = math.nan
    ) -> Uncertain:
        """
        An uncertain parameter with a triangular distribution from `low` to
        `high`, most likely at `mode` (such as the growth of a cost).
        """
        if not low <= mode <= high or low == high:
            raise ValueError("a triangular distribution needs low <= mode <= high")
        return cls(
            lambda rng: float(rng.triangular(low, mode, high)),
            nominal,
            f"triangular({low!r}, {mode!r}, {high!r})",
        )

    @classmethod
    def seed(cls) -> Uncertain:
        """
        An uncertain seed of random numbers (an integer), for randomness that
        a build or evaluation function draws itself, such as a sample of
        targets or the failures of satellites (see `remove_failures`). With
        common random numbers, every design draws the same seed in the same
        replicate.
        """
        return cls(lambda rng: int(rng.integers(2**31)), None, "seed()")

    @classmethod
    def process(
        cls,
        process: Any,
        years: float | None = None,
        step: float | None = None,
        *,
        paths: int = 1,
        times: Sequence[float] | None = None,
    ) -> Uncertain:
        """
        Uncertain sample paths of a process in time (see
        `tatc.tradespace.processes`): `paths` scenarios of its values every
        `step` years to `years` (or at `times`, from 0), years from the
        beginning of a mission, drawn from a seed of the replicate (see
        `Paths`, whose values are drawn when first read, and once in each
        process for the designs that share them). With common random
        numbers, every design draws the same paths in the same replicate.
        Its nominal value is `None`.

        Args:
            process (Process): The process (such as a
                `GeometricBrownianMotion`).
            years (float | None): The duration of the paths.
            step (float | None): The step of their grid.
            paths (int): The number of paths (scenarios).
            times (Sequence[float] | None): The times of their grid, instead
                of the years and step.
        """
        # pylint: disable-next=import-outside-toplevel
        from .processes import Paths, get_times

        grid = get_times(years, step, times)
        if paths < 1:
            raise ValueError("an uncertain process needs at least one path")
        label = (
            f"process({process!r}, {len(grid)} times to {grid[-1]:g}, paths={paths})"
        )
        return cls(
            # (seeded as by `seed`, so that a process replaces a seed of paths drawn
            # by a study's own code with the same draws)
            lambda rng: Paths(process, grid, paths, int(rng.integers(2**31))),
            None,
            label,
        )

    @classmethod
    def choice(
        cls, options: Sequence, p: Sequence[float] | None = None, nominal: Any = None
    ) -> Uncertain:
        """
        An uncertain parameter that takes one of `options` (with
        probabilities `p`, or equally likely).
        """
        options = list(options)
        label = f"choice({options!r}" + ("" if p is None else f", p={list(p)!r}") + ")"
        return cls(
            lambda rng: options[int(rng.choice(len(options), p=p))], nominal, label
        )

    def __repr__(self) -> str:
        label = repr(self.sampler) if self.label is None else self.label
        return f"Uncertain({label})"


def _as_node(value: Any) -> Node:
    """
    Wraps a plain value as a fixed value.
    """
    return value if isinstance(value, Node) else Fixed(value)


class Group(Node):
    """
    Base class of groups of nodes (see `tatc.tradespace.DesignSpace`): its
    children, by name, are decided in order, and its constraints are checked
    once they are.
    """

    children: dict[str, Node]
    """dict[str, Node]: The nodes, by name, in the order they are decided."""

    constraints: list[Callable[[Scope], Any]]
    """list[Callable]: The constraints on the values of the group."""


class Choice(Node):
    """
    A choice of exactly one of several alternatives (branches), each a node
    (typically a `DesignSpace`). The nodes of the other branches are
    inactive. The value of a choice gives the name of the chosen branch as
    `choice` (and equals it), and the values of the branch as its attributes
    (see `ChoiceValues`), so that its branches, and the children of branches
    that are groups, may not be named `choice` or `value`.

    Args:
        **branches (Node): The alternatives, by name.
    """

    def __init__(self, **branches: Any):
        if len(branches) == 0:
            raise ValueError("a choice requires at least one branch")
        reserved = sorted({"choice", "value"}.intersection(branches))
        if reserved:
            raise ValueError(f"reserved names of branches: {reserved}")
        self.branches = {name: _as_node(node) for name, node in branches.items()}
        for name, node in self.branches.items():
            children = getattr(node, "children", {})
            reserved = sorted({"choice", "value"}.intersection(children))
            if reserved:
                raise ValueError(
                    f"reserved names of the values of branch {name!r}: {reserved}"
                )

    def __repr__(self) -> str:
        return f"Choice({', '.join(self.branches)})"


class Repeat(Node):
    """
    A node repeated a (variable) number of times, such as the orbit planes of
    a constellation, each with its own design. The value of a repetition is a
    sequence of the values of its items, whose length is also given as
    `count`. Within an item, `index` gives its position.

    The items of an unordered repetition (`ordered=False`) are exchangeable:
    designs whose items are the same up to their order are the same design,
    whose items are sorted by their decisions (so their values must not
    depend on `index`).

    Args:
        item (Node): The repeated node.
        count (int | Integer | Categorical | Fixed | Derived): The number of
            items: fixed (a number, or a `Fixed` one), a design variable of
            integers (`Integer`, or `Categorical` of integers), or derived
            from the values decided before (`Derived`, which a search that
            encodes designs in a unit hypercube cannot encode).
        ordered (bool): `False` if designs that differ only in the order of
            their items are the same.
    """

    def __init__(self, item: Any, count: Any, *, ordered: bool = True):
        self.item = _as_node(item)
        if isinstance(count, bool) or not isinstance(
            count, (numbers.Integral, Integer, Categorical, Fixed, Derived)
        ):
            raise TypeError(
                "the count of a repetition is a number, an Integer or Categorical "
                + f"design variable, or a Fixed or Derived value, not {count!r}"
            )
        if isinstance(count, numbers.Integral):
            if count < 0:
                raise ValueError("count must not be negative")
            count = int(count)
        self.count, self.ordered = count, ordered

    def __repr__(self) -> str:
        return f"Repeat({self.item!r}, count={self.count!r}, ordered={self.ordered})"
