"""
Adaptive replication: replicates added only to the designs whose Pareto
efficiency their replicates do not settle, within a budget of evaluations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from .._core.warnings import warn as _warn
from .criteria import Criteria, Objectives
from .dominance import dominance_matrix
from .space import Design, _designs
from .study import Study
from .pairing import Pairing, resampled
from .summary import (
    _bootstrap_error,
    _summary_groups,
    _with_feasibility,
    pareto_probability,
)
from .tables import draw_resamples, efficient_keys

_RIVAL_RESAMPLES = 100
"""The most resamples by which to find the rivals of designs (see
`_get_rivals`), which need not be as many as for probabilities."""

_NEGLIGIBLE = 1e-9
"""The share of the magnitude of an objective below which the standard error of
a difference is that of rounding."""


@dataclass
class Refinement:
    """
    The outcome of an adaptive replication (see `refine`): as the outcomes of
    other steps of a trade study (see `Confirmation`, `Screening`, and
    `Search`), its `results`, the `summary` of its designs, the `designs` it
    selects for the next step, and its `criteria`::

        refinement = refine(study, criteria, results)
        confirmation = confirm(study, criteria, refinement.results, refinement.designs)

    The designs a refinement selects are those efficient by the criteria after
    its last round (`pareto` of its `summary`: over every replicate of each, or,
    of a paired refinement, by comparisons over the replicates that designs
    share), which a confirmation checks with new replicates. Give them to
    `confirm`, which otherwise selects the designs efficient over every
    replicate of each, which may be others than a paired refinement selects.
    Designs whose efficiency is still uncertain may be
    efficient by more replicates too, those that more replicates would
    settle::

        summary = refinement.summary
        unsettled = summary[summary.uncertain & ~summary.indifferent]
    """

    results: pd.DataFrame
    """pandas.DataFrame: The results of every evaluation, those given and
    those added (see `Study.run`)."""
    summary: pd.DataFrame
    """pandas.DataFrame: A row per design (and group of the criteria's `by`):
    the probability that it is efficient after the last round (see
    `pareto_probability`, with the values of the design), whether its
    efficiency is `uncertain` (its probability is strictly between the
    bounds of `refine`, or it has fewer feasible replicates than the least),
    and whether an uncertain design is `indifferent` (its objectives are
    known to within the precision of their tolerances, or, in a paired
    refinement, their differences from those of its rivals are, so that
    whether it is within the tolerances of the front does not matter, and it
    is not refined). Designs that more replicates would settle are those uncertain
    but not indifferent."""
    designs: list[Design]
    """list[Design]: The designs efficient after the last round (`pareto` of
    `summary`, in any group of the criteria's `by`), for the next step."""
    criteria: Criteria
    """Criteria: The criteria of the refinement."""
    rounds: pd.DataFrame = field(default_factory=pd.DataFrame)
    """pandas.DataFrame: A row per round (`round`, from 0): the number of
    designs whose efficiency is uncertain (`uncertain`, in any group), of
    these, those that are indifferent wherever they are uncertain
    (`indifferent`), the number to which replicates were added (`refined`),
    and the evaluations added (`evaluations`, a design in a replicate in
    each scenario of a study with scenarios)."""
    candidates: list[Design] = field(default_factory=list)
    """list[Design]: The designs that could be refined (those given to
    `refine`)."""

    @property
    def evaluations(self) -> int:
        """int: The number of evaluations added over every round (a design in
        a replicate in a scenario: a study with scenarios evaluates each
        replicate in each scenario)."""
        if "evaluations" not in self.rounds:
            return 0
        return int(self.rounds["evaluations"].sum())


def _precise(
    probability: pd.DataFrame, criteria: Criteria, precision: float | None
) -> np.ndarray:
    """
    Gets whether each design's objectives are known to within the precision
    of their tolerances: the standard error of each objective that varies
    between replicates is less than `precision` times its tolerance (at the
    design's value). Designs whose varying objectives lack a tolerance are
    not precise. An objective without a standard error (which
    `pareto_probability` leaves out where it is zero for every design) does
    not vary, and one whose standard error is unknown (`NaN`) is not precise.
    """
    errors = np.zeros((len(probability), len(criteria.objectives)))
    for i, name in enumerate(criteria.objectives):
        if f"{name} se" in probability:
            errors[:, i] = probability[f"{name} se"].to_numpy(dtype=float)
    values = probability[list(criteria.objectives)].to_numpy(dtype=float)
    return _within(errors, values, criteria, precision)


def _within(
    errors: np.ndarray,
    values: np.ndarray,
    criteria: Criteria,
    precision: float | None,
) -> np.ndarray:
    """
    Gets whether every standard error of objectives (the last axis) that is
    not zero is less than `precision` times the objective's tolerance (at its
    value): never without tolerances or a precision.
    """
    if precision is None or not criteria.tolerances:
        return np.zeros(errors.shape[:-1], dtype=bool)
    absolute, relative = criteria.tolerance_values
    # an unknown (NaN) error may vary, and is not less than any precision
    known = errors < precision * (absolute + relative * np.abs(values))
    return np.all((errors == 0) | known, axis=-1)


def refine(
    study: Study,
    criteria: Criteria | Objectives,
    results: pd.DataFrame,
    designs: Sequence[Design | str] | pd.DataFrame | None = None,
    *,
    bounds: tuple[float, float] = (0.05, 0.95),
    step: int | None = None,
    max_replicates: int | None = None,
    min_replicates: int = 5,
    max_rounds: int = 10,
    precision: float | None = 0.5,
    budget: int | None = None,
    n_resamples: int = 500,
    seed: int = 0,
    paired: bool = False,
) -> Refinement:
    """
    Adds replicates to the designs whose Pareto efficiency (by criteria, see
    `Criteria`) is uncertain, until it is settled: in each round, the
    probability that each design is efficient (and meets the requirements)
    is estimated by a bootstrap (see
    `pareto_probability`), and each design whose probability is strictly
    between the `bounds` gets `step` more replicates, up to
    `max_replicates`. Rounds end when no design is uncertain (or can be
    refined), when the `budget` of evaluations is spent, or after
    `max_rounds`. If a round would spend more than is left of the budget, the
    designs with the fewest replicates (below `min_replicates`) are refined
    first, and then those whose probability is nearest 0.5. A study with
    scenarios evaluates each replicate in each scenario, which spends an
    evaluation of the budget in each.

    A bootstrap of few replicates has few distinct resamples, and can find a
    design surely inefficient (or efficient) by the luck of its replicates:
    with two replicates, designs as good as the front can be efficient in
    none of the resamples. Designs with fewer than `min_replicates` are
    therefore uncertain whatever their probability, and are refined first.

    Replicates are added in order (the next indices after a design's
    replicates), so that designs refined together share their uncertain
    parameters (with common random numbers, see `Design.realize`). Designs
    that are surely efficient or surely not keep their replicates, which
    saves the evaluations that uniform replication would spend on them.

    With `paired`, designs are compared over the replicates that both have (see
    `pareto_probability`). With common random numbers, what uncertain
    parameters add to every design (such as a demand that raises the
    value of all of them) then cancels, and more replicates of one design do
    not make it look better or worse than others by the luck of their draws.
    An uncertain design is refined together with its rivals, the designs that
    make it inefficient in at least the lower of the `bounds` of the resamples
    (or, without one, that which most often does), even if they are surely
    efficient: a comparison of two designs is as precise as the replicates that
    both have. A round gives them up to `step` more replicates in common (and
    none of them more than `step`): first those that some of them have, then
    new ones. A design whose rivals cannot be refined is given only replicates
    that they have, unless its requirements are uncertain (or it has fewer than
    `min_replicates`), which any replicate would help to settle. It is
    `indifferent` by the standard errors of the differences of its objectives
    from those of its rivals (by the bootstrap), rather than of its objectives,
    if it shares at least `min_replicates` with each.

    A paired refinement suits studies whose designs vary together from
    replicate to replicate. If they vary apart, it may spend more evaluations
    than needed, as it does not learn from replicates that only one design has.

    Designs that differ by less than any number of replicates could
    separate (such as designs near saturation) stay uncertain: give the
    criteria a tolerance of the objectives within which differences do not
    matter, so that such designs are all efficient (see
    `pareto_probability`). A design whose distance from the front is about
    its tolerance stays uncertain too, and more replicates settle which side
    of the tolerance it falls on only slowly, though it does not matter: a
    design is `indifferent`, and not refined, once the standard error of each
    objective that varies between its replicates (see `pareto_probability`)
    is less than `precision` times the objective's tolerance (at the
    design's value), which saves the evaluations that would otherwise go to
    such designs until `max_replicates`. A design whose varying objectives
    lack a tolerance is never indifferent. A warning is given if designs
    remain uncertain (but not indifferent) without a tolerance.

    Designs are judged by their feasible replicates (see `summarize`): a
    design has fewer than `min_replicates` if fewer of its replicates are
    feasible, and `max_replicates` limits all of its replicates. Designs
    without a feasible replicate are not refined (and a refinement of results
    without a feasible record adds none).

    The refinement selects the designs efficient after its last round for
    the next step (`Refinement.designs`, such as of `confirm`), and keeps
    those that could be refined (`Refinement.candidates`), its rounds
    (`Refinement.rounds`), and the number of evaluations it added
    (`Refinement.evaluations`).

    Args:
        study (Study): The study that evaluates designs.
        criteria (Criteria | Objectives): The criteria, or the
            objectives (metrics whose means they are) and their directions
            (`"min"` or `"max"`). A design is uncertain if it is in any
            group of the criteria's `by`.
        results (pandas.DataFrame): The results of the designs (see
            `Study.run`), such as those of an enumeration or a search.
        designs (Sequence[Design | str] | pandas.DataFrame | None): The
            designs that may be refined (designs, their keys, or a data
            frame of them, such as rows of a summary, or the `designs` of
            another step), or `None` for every design of the results
            (rebuilt from them, see `DesignSpace.designs_of`).
        bounds (tuple[float, float]): The probabilities between which a
            design is uncertain.
        step (int | None): The replicates added to an uncertain design in a
            round, or `None` for the study's number of replicates.
        max_replicates (int | None): The most replicates of a design, if
            limited.
        min_replicates (int): The fewest feasible replicates with which a
            design's efficiency can be settled.
        max_rounds (int): The most rounds.
        precision (float | None): The standard error of an objective, as a
            share of its tolerance, below which an uncertain design is
            indifferent, or `None` to refine uncertain designs until
            `max_replicates`.
        budget (int | None): The most evaluations to add (a design in a
            replicate in a scenario: a replicate of a study with scenarios
            takes an evaluation in each), if limited.
        n_resamples (int): The number of resamples of each bootstrap.
        seed (int): The seed of the bootstraps.
        paired (bool): `True` to compare designs over the replicates that
            both have, and to refine uncertain designs with their rivals, or
            `False` to compare each over all of its replicates. It requires a
            study with common random numbers.

    Returns:
        Refinement: the results, the final probabilities, the rounds, the
            efficient designs, and the candidates

    Raises:
        ValueError: if an option is out of its range, or the refinement is
            `paired` but the study draws random numbers for each design
            (`common_random_numbers=False`).
    """
    criteria = Criteria.of(criteria)
    if paired and not study.common_random_numbers:
        raise ValueError(
            "a paired refinement compares designs in the same replicates, which "
            + "needs a study with common random numbers"
        )
    low, high = bounds
    if not 0 <= low < high <= 1:
        raise ValueError("bounds must satisfy 0 <= low < high <= 1")
    step = study.replicates if step is None else step
    if step < 1:
        raise ValueError("step must be at least 1")
    if max_replicates is not None and max_replicates < min_replicates:
        raise ValueError("max_replicates must be at least min_replicates")
    if precision is not None and precision <= 0:
        raise ValueError("precision must be positive (or None)")
    if budget is not None and budget < 0:
        raise ValueError("budget must not be negative")
    refined = _designs(study.space, results if designs is None else designs, results)
    by_key = {design.key: design for design in refined}
    # the evaluations of a replicate of a design: one in each scenario
    cost = len(study.scenarios or [None])
    combined, rounds, spent = results, [], 0

    def estimate(round_: int) -> tuple[pd.DataFrame, list[list[str]] | None]:
        probability = pareto_probability(
            combined,
            criteria,
            n_resamples=n_resamples,
            seed=seed + round_,
            paired=paired,
        )
        few = probability["replicates"] < min_replicates
        probability["uncertain"] = (
            (probability["pareto_probability"] > low)
            & (probability["pareto_probability"] < high)
        ) | few
        precise, rivals = _precise(probability, criteria, precision), None
        if paired:
            rivals, precise = _get_rivals(
                combined,
                criteria,
                probability["uncertain"].to_numpy(),
                precise,
                least=low,
                precision=precision,
                min_replicates=min_replicates,
                n_resamples=min(n_resamples, _RIVAL_RESAMPLES),
                seed=seed + round_,
            )
        probability["indifferent"] = probability["uncertain"] & ~few & precise
        return probability, rivals

    for round_ in range(max_rounds):
        probability, rivals = estimate(round_)
        uncertain, indifferent, settling = _settling(probability)
        added_to = _allocate(
            probability,
            settling,
            combined.groupby("design")["replicate"].agg(set),
            list(by_key),
            bounds=bounds,
            step=step,
            min_replicates=min_replicates,
            max_replicates=max_replicates,
            budget=None if budget is None else budget - spent,
            cost=cost,
            rivals=rivals,
        )
        record = {
            "round": round_,
            "uncertain": int(uncertain.sum()),
            "indifferent": int(indifferent.sum()),
            "refined": len(added_to),
            "evaluations": 0,
        }
        if not added_to:
            rounds.append(record)
            break
        added = _evaluate_added(study, by_key, added_to)
        combined = pd.concat([combined, *added], ignore_index=True)
        record["evaluations"] = sum(_count_evaluations(new) for new in added)
        spent += record["evaluations"]
        rounds.append(record)
    else:
        probability, _ = estimate(max_rounds)
    remaining = probability.loc[
        probability["uncertain"] & ~probability["indifferent"], "design"
    ].nunique()
    if remaining > 0 and not criteria.tolerances:
        _warn(
            f"{remaining} designs remain uncertain: designs that differ by less "
            + "than replicates separate stay uncertain without a tolerance of "
            + "the objectives (see Criteria)"
        )
    selected = [by_key.get(key, key) for key in efficient_keys(probability)]
    return Refinement(
        results=combined,
        summary=probability,
        designs=_designs(study.space, selected, combined),
        criteria=criteria,
        rounds=pd.DataFrame(rounds),
        candidates=refined,
    )


def _settling(probability: pd.DataFrame) -> tuple[pd.Series, pd.Series, pd.Series]:
    """
    Gets, by design, whether its efficiency is uncertain (in any group of the
    criteria's `by`), indifferent (uncertain only where its objectives are
    known to within the precision of their tolerances), and settling (more
    replicates would settle it), for a round of `refine`.
    """
    uncertain = probability.groupby("design")["uncertain"].any()
    settling = (
        (probability["uncertain"] & ~probability["indifferent"])
        .groupby(probability["design"])
        .any()
    )
    return uncertain, uncertain & ~settling, settling


def _allocate(
    probability: pd.DataFrame,
    settling: pd.Series,
    held: pd.Series,
    refinable: list[str],
    *,
    bounds: tuple[float, float],
    step: int,
    min_replicates: int,
    max_replicates: int | None,
    budget: int | None,
    cost: int = 1,
    rivals: list[list[str]] | None = None,
) -> dict[str, list[int]]:
    """
    Gets the replicates to add to designs whose efficiency more replicates
    would settle (by key), for a round of `refine`: `step` each (up to
    `max_replicates`), after those that it has (`held`, by key), the fewest
    replicates and the least settled first (nearest a probability of 0.5),
    within a budget of evaluations (if any), of which each replicate spends
    `cost` (one in each scenario). With the `rivals` of each design (of each
    row of the probabilities, of a paired refinement), each design and its
    rivals are given replicates together (see `_allocate_pairs`).
    """
    grouped = probability.groupby("design")
    distance = (probability["pareto_probability"] - 0.5).abs()
    priority = pd.DataFrame(
        {
            "few": grouped["replicates"].min() < min_replicates,
            "distance": distance.groupby(probability["design"]).min(),
            "replicates": grouped["replicates"].min(),
        }
    )
    candidates = priority[settling.reindex(priority.index, fill_value=False)]
    candidates = candidates.sort_values(
        ["few", "distance", "replicates"], ascending=[False, True, True]
    )
    left: int | None = budget
    added: dict[str, list[int]] = {}
    allowed = set(refinable)
    if rivals is not None:
        # the rivals of each design in the groups in which more replicates
        # would settle it, and the designs whose own replicates would do so
        unsettled = probability["uncertain"] & ~probability["indifferent"]
        among: dict[str, list[str]] = {}
        for key, others, use in zip(probability["design"], rivals, unsettled):
            if not use:
                continue
            known = among.setdefault(key, [])
            known += [other for other in others if other not in known]
        met = probability["requirements_probability"]
        own = unsettled & (
            ((met > bounds[0]) & (met < bounds[1]))
            | (probability["replicates"] < min_replicates)
        )
        return _allocate_pairs(
            [key for key in candidates.index if key in allowed],
            among,
            held,
            allowed,
            set(probability["design"][own]),
            step=step,
            max_replicates=max_replicates,
            budget=None if budget is None else budget // cost,
        )
    for key in candidates.index:
        if key not in allowed:
            continue
        count, start = step, int(max(held[key])) + 1
        if max_replicates is not None:
            count = min(count, max_replicates - start)
        if left is not None:
            count = min(count, left // cost)
        if count <= 0:
            continue
        added[key] = list(range(start, start + count))
        if left is not None:
            left -= count * cost
            if left < cost:
                break
    return added


def _allocate_pairs(
    keys: list[str],
    rivals: dict[str, list[str]],
    held: Mapping[str, set[int]],
    allowed: set[str],
    own: set[str],
    *,
    step: int,
    max_replicates: int | None,
    budget: int | None,
) -> dict[str, list[int]]:
    """
    Gets the replicates to add to designs and their rivals (by key), for a
    round of a paired `refine`: each design in turn and its rivals are given
    replicates until they have `step` more in common than before the round,
    of which none is given more than `step` (or has more than
    `max_replicates`), within a budget of replicates (if any).

    The replicates are those that the most of them have (first those of the
    rivals that cannot be refined), then those after every one that they have.
    A design whose rivals cannot be refined is given only replicates that they
    have, as others would not be shared, unless its `own` replicates would
    help to settle it.
    """
    added: dict[str, set[int]] = {}
    left = budget
    for key in keys:
        if left == 0:
            break
        others = rivals.get(key, [])
        group = [key, *(k for k in others if k in allowed)]
        fixed = [held[k] for k in others if k not in allowed]
        has = {k: held[k] | added.get(k, set()) for k in group}
        common = set.intersection(*has.values())
        wanted = len(set.intersection(*(held[k] for k in group))) + step - len(common)
        found = set().union(*has.values(), *fixed)
        if len(group) > 1 or not fixed or key in own:
            following = int(max(found)) + 1
            found.update(range(following, following + step))
        ordered = sorted(
            found - common,
            key=lambda r, has=has, fixed=fixed: (
                sum(r not in other for other in fixed),
                sum(r not in own for own in has.values()),
                r,
            ),
        )
        for replicate in ordered:
            if wanted <= 0:
                break
            lacking = [k for k in group if replicate not in has[k]]
            if (
                (left is not None and len(lacking) > left)
                or any(len(added.get(k, ())) >= step for k in lacking)
                or (
                    max_replicates is not None
                    and any(len(has[k]) >= max_replicates for k in lacking)
                )
            ):
                continue
            for k in lacking:
                has[k].add(replicate)
                added.setdefault(k, set()).add(replicate)
            wanted -= 1
            if left is not None:
                left -= len(lacking)
    return {k: sorted(int(r) for r in new) for k, new in added.items()}


def _get_rivals(
    results: pd.DataFrame,
    criteria: Criteria,
    uncertain: np.ndarray,
    precise: np.ndarray,
    *,
    least: float,
    precision: float | None,
    min_replicates: int,
    n_resamples: int,
    seed: int,
) -> tuple[list[list[str]], np.ndarray]:
    """
    Gets the rivals of each `uncertain` design (of each row of the
    probabilities of `pareto_probability`), for a paired `refine`: the designs
    that are efficient and dominate it in at least the share `least` of the
    resamples of the bootstrap, or, without one, that which most often does.

    Also gets whether each design is known precisely enough (see `_precise`).
    A design with rivals is by its differences from them, over the replicates
    that they share (at least `min_replicates`): with common random numbers, a
    difference can be known far better than either design, or, if they share
    few replicates, far worse. One without rivals is as given (`precise`).
    """
    statistics = _with_feasibility(criteria.resolved_statistics)
    rng = np.random.default_rng(seed)
    found: list[list[str]] = [[] for _ in uncertain]
    precise = precise.copy()
    start = 0
    for _, table in _summary_groups(results, statistics, criteria.by, criteria, []):
        # (the rows of the probabilities are of the same groups, in order)
        rows = np.flatnonzero(uncertain[start : start + len(table.designs)])
        places = start + rows
        start += len(table.designs)
        draws = draw_resamples(len(table.replicates), n_resamples, rng)
        if len(rows) == 0:
            continue
        pairing = Pairing(table, criteria)
        counts, errors = _compare_pairs(table, criteria, pairing, rows, draws)
        often = counts >= max(least * n_resamples, 1)
        most = (counts == counts.max(axis=1)[:, None]) & (counts > 0)
        rivals = np.where(often.any(axis=1)[:, None], often, most)
        costs = criteria.costs_of(table.evaluate()[0])[rows][:, None, :]
        known = _within(errors, costs, criteria, precision)
        known &= pairing.count_shared(rows, np.arange(len(table.designs))) >= (
            min_replicates
        )
        for place, chosen, close in zip(places, rivals, known):
            if chosen.any():
                found[place] = list(table.designs[chosen])
                precise[place] = close[chosen].all()
    return found, precise


def _compare_pairs(
    table: Any,
    criteria: Criteria,
    pairing: Pairing,
    rows: np.ndarray,
    draws: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Compares designs (`rows`) with every design over resamples (`draws`): the
    number in which each other is efficient and dominates the design (shape
    (rows, designs)), and the standard errors of the differences of their
    objectives (shape (rows, designs, objectives)).
    """
    everyone = np.arange(len(table.designs))
    values, violation = table.evaluate()
    costs = criteria.costs_of(values)
    _, tables = pairing.judge(costs, violation == 0)
    counts = np.zeros((len(rows), len(everyone)))
    with np.errstate(invalid="ignore"):  # (inf - inf)
        differences = np.subtract(*pairing.between(rows, everyone, tables))
        # the deviations of the differences in the resamples in which both have
        # costs (are feasible in a drawn replicate), their squares and number
        sums, squares, known = np.zeros((3, *differences.shape))
        for _, _, front, tables in resampled(table, criteria, draws, pairing):
            mine, theirs = pairing.between(rows, everyone, tables)
            chosen = np.flatnonzero(front)
            counts[:, chosen] += dominance_matrix(
                mine[:, chosen], theirs[:, chosen], criteria.tolerance_values
            )
            deviations = mine - theirs - differences
            found = ~np.isnan(deviations)
            sums += np.where(found, deviations, 0.0)
            squares += np.where(found, deviations, 0.0) ** 2
            known += found
        errors = _bootstrap_error(sums, squares, known)
        # (errors of rounding are not of a difference that varies)
        errors[errors <= _NEGLIGIBLE * np.abs(costs[rows])[:, None, :]] = 0.0
    return counts, errors


def _count_evaluations(results: pd.DataFrame) -> int:
    """
    Counts the evaluations of results: a design in a replicate (in a
    scenario, with scenarios), whatever the number of records of each.
    """
    keys = ["design", "replicate", *(["scenario"] if "scenario" in results else [])]
    return results.groupby(keys).ngroups


def _evaluate_added(
    study: Study, designs: dict[str, Design], added: dict[str, list[int]]
) -> list[pd.DataFrame]:
    """
    Evaluates the replicates added to designs (by key): designs with the same
    new replicates together.
    """
    together: dict[tuple[int, ...], list[Design]] = {}
    for key, replicates in added.items():
        together.setdefault(tuple(replicates), []).append(designs[key])
    return [
        study.run(together[replicates], replicate_indices=replicates)
        for replicates in sorted(together, key=lambda r: (r[0], len(r), r))
    ]
