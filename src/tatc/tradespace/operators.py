"""
Operators of genetic algorithms (pymoo's) for design spaces with subsets of
options (see `Subset`): a crossover and a mutation that recombine and
exchange the options of sets, rather than the keys that encode them (see
`make_pymoo_operators`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

# pylint: disable=invalid-name,protected-access
# (pymoo's names of the points of the hypercube, `X`, and its operators' `_do`)

from dataclasses import dataclass
from typing import Any

import numpy as np

from .nodes import Categorical, Integer, Variable, _Domain
from .space import DesignSpace
from .values import _join
from .walks import _subset_paths

_CHOSEN, _UNCHOSEN = (0.51, 0.49), (0.0, 0.49)
"""The keys of chosen options (from 0.51 to 1) and of the others (from 0 to
0.49) of a set that the operators write, which keep the order of the
options' keys within each."""


@dataclass(frozen=True)
class _Block:
    """
    The dimensions of a subset in the unit hypercube that encodes a design
    space (see `DesignSpace._unit_paths`): the keys of its options, and its
    size (fixed, or decided by the dimension `size_index` in `size_domain`).
    """

    keys: np.ndarray
    size: int | None = None
    size_index: int | None = None
    size_domain: _Domain | None = None

    def sizes(self, X: np.ndarray) -> np.ndarray:
        """Gets the sizes of the sets of points (rows) of the hypercube."""
        if self.size_domain is None:
            return np.full(len(X), self.size)
        return np.array(
            [
                min(max(int(self.size_domain.from_unit(u)), 0), len(self.keys))
                for u in X[:, self.size_index]
            ]
        )


def _chosen(keys: np.ndarray, size: int) -> np.ndarray:
    """Gets the options of the largest keys (ties broken by their order)."""
    return np.lexsort((np.arange(len(keys)), -keys))[:size]


def _encode(chosen: Any, reference: np.ndarray) -> np.ndarray:
    """
    Gets the keys of a set: those of the chosen options above those of the
    others, each in the order of the reference keys.
    """
    keys = _UNCHOSEN[0] + _UNCHOSEN[1] * reference
    chosen = np.asarray(chosen, dtype=int)
    keys[chosen] = _CHOSEN[0] + _CHOSEN[1] * reference[chosen]
    return keys


def _get_blocks(space: DesignSpace) -> list[_Block]:
    """
    Gets the subsets of a design space in the unit hypercube that encodes it
    (in every item of a repetition up to its largest count, and every branch
    of a choice), but those whose size is a design variable with bounds or
    options that depend on other decisions.
    """
    index = {path: i for i, path in enumerate(space._unit_paths())}
    blocks = []
    for path, node in _subset_paths(space, ""):
        keys = np.array([index[_join(path, i)] for i in range(len(node.options))])
        size = node.size
        if not isinstance(size, Variable):
            blocks.append(_Block(keys, size=size))
        elif (
            isinstance(size, Integer)
            and not (callable(size.low) or callable(size.high))
        ) or (isinstance(size, Categorical) and not callable(size.options)):
            domain = size.domain(None)  # (bounds that need no values)
            blocks.append(
                _Block(keys, size_index=index[_join(path, "size")], size_domain=domain)
            )
    return blocks


def _cross_sets(
    first: np.ndarray, second: np.ndarray, sizes: Any, rng: np.random.Generator
) -> list[list[int]]:
    """
    Recombines two sets into two of the given sizes: each has the options of
    both, and half of those of either (the other half to the other), in a
    random order, then, if it is smaller, the options of either that the
    other took.
    """
    common = np.intersect1d(first, second)
    pool = rng.permutation(np.setxor1d(first, second))
    half = len(pool) // 2 + int(len(pool) % 2 == 1 and rng.random() < 0.5)
    children = []
    for picks, others in ((pool[:half], pool[half:]), (pool[half:], pool[:half])):
        order = [*rng.permutation(common), *picks, *others]
        children.append([int(i) for i in order])
    return [child[:size] for child, size in zip(children, sizes)]


def make_pymoo_operators(
    space: DesignSpace,
    crossover: Any = None,
    mutation: Any = None,
    *,
    swaps: int = 1,
) -> tuple[Any, Any]:
    """
    Makes a crossover and a mutation of pymoo for the genetic algorithms
    that search a design space with subsets of options (see `Subset` and
    `optimize_pymoo`), whose sets the operators recombine and exchange
    rather than the keys that encode them, as pymoo's operators of real
    variables do (which rarely change the options of a set). The other
    decisions are those of the given operators (SBX and polynomial
    mutation, by default)::

        crossover, mutation = make_pymoo_operators(study.space)
        algorithm = GA(pop_size=40, crossover=crossover, mutation=mutation)

    The crossover of two sets keeps the options of both, and gives each child
    half of the options of only one, at random (and the other half to the
    other child). The mutation exchanges an option of a set for one that is
    not (`swaps` times, and as often as the given mutation mutates a
    design). The sizes of sets that are design variables are recombined and
    mutated by the given operators: a larger set is filled with the options
    of either parent and then those of the largest keys, and a smaller one
    drops the options of one parent before those of both. A subset whose
    size has bounds (or options) that depend on other decisions is
    recombined by the given operators.

    Args:
        space (DesignSpace): The design space.
        crossover (pymoo.core.crossover.Crossover | None): The crossover of
            the other decisions, of two parents and two offspring, or `None`
            for SBX.
        mutation (pymoo.core.mutation.Mutation | None): The mutation of the
            other decisions, or `None` for polynomial mutation.
        swaps (int): The exchanges of options of each set that a mutation
            makes.

    Returns:
        tuple: the crossover and the mutation

    Raises:
        ValueError: if the crossover is not of two parents and two offspring,
            or `swaps` is negative.
    """
    # pylint: disable=import-outside-toplevel
    try:
        from pymoo.core.crossover import Crossover
        from pymoo.core.mutation import Mutation
        from pymoo.operators.crossover.sbx import SBX
        from pymoo.operators.mutation.pm import PM
    except ImportError as error:
        raise ImportError(
            "make_pymoo_operators requires pymoo (pip install pymoo)"
        ) from error

    base_crossover = SBX() if crossover is None else crossover
    base_mutation = PM() if mutation is None else mutation
    if (base_crossover.n_parents, base_crossover.n_offsprings) != (2, 2):
        raise ValueError("the crossover must be of two parents and two offspring")
    if swaps < 0:
        raise ValueError("swaps must not be negative")
    blocks = _get_blocks(space)

    def generator(random_state: Any) -> np.random.Generator:
        """The random state pymoo passes, or one of NumPy's global state
        (which pymoo seeds, without passing one)."""
        if random_state is not None:
            return random_state
        return np.random.default_rng(np.random.randint(0, 2**31 - 1))

    class SubsetCrossover(Crossover):
        """
        A crossover that recombines the sets of subsets (see
        `make_pymoo_operators`).
        """

        def __init__(self):
            super().__init__(2, 2)
            self.prob = base_crossover.prob
            self.base = base_crossover

        def _do(self, problem, X, *args, random_state=None, **kwargs):
            # pylint: disable=too-many-locals
            Q = self.base._do(problem, X, *args, random_state=random_state, **kwargs)
            rng = generator(random_state)
            for block in blocks:
                sizes = [block.sizes(X[k]) for k in (0, 1)]
                children = [block.sizes(Q[k]) for k in (0, 1)]
                for j in range(X.shape[1]):
                    keys = X[:, j][:, block.keys]
                    reference = keys.max(axis=0)
                    sets = _cross_sets(
                        _chosen(keys[0], sizes[0][j]),
                        _chosen(keys[1], sizes[1][j]),
                        (children[0][j], children[1][j]),
                        rng,
                    )
                    for k, chosen in enumerate(sets):
                        Q[k, j, block.keys] = _encode(chosen, reference)
            return Q

    class SubsetMutation(Mutation):
        """
        A mutation that exchanges the options of the sets of subsets (see
        `make_pymoo_operators`).
        """

        def __init__(self):
            super().__init__()
            self.prob = base_mutation.prob
            self.base = base_mutation

        def _do(self, problem, X, *args, random_state=None, **kwargs):
            # pylint: disable=too-many-locals
            Xp = np.array(
                self.base._do(problem, X, *args, random_state=random_state, **kwargs),
                dtype=float,
            )
            rng = generator(random_state)
            for block in blocks:
                sizes = block.sizes(Xp)
                for i, size in enumerate(sizes):
                    keys = np.array(X[i, block.keys], dtype=float)
                    for _ in range(swaps):
                        order = np.lexsort((np.arange(len(keys)), -keys))
                        if not 0 < size < len(keys):
                            break
                        inside = order[rng.integers(size)]
                        outside = order[size + rng.integers(len(keys) - size)]
                        keys[[inside, outside]] = keys[[outside, inside]]
                    Xp[i, block.keys] = keys
            return Xp

    return SubsetCrossover(), SubsetMutation()
