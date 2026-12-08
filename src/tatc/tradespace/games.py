"""
Games between the actors of a collaborative system: the strategic robustness
of designs whose owners each choose to collaborate or to stay independent,
such as the systems of a federation that trade services (Stern and Grogan,
"Federated Space Systems' Trade-Space Exploration for Strategic
Robustness," Journal of Spacecraft and Rockets 59(4), 2022).

Each actor's payoffs (such as its net present value) are those of the
strategic outcomes of a bipolar game: every actor independent, every actor
collaborating, and each actor deviating alone from either (see `Payoffs`).
A game of coordination has both outcomes as equilibria, and the deviation
loss of each actor (see `deviation_loss`) measures the risk it takes by
collaborating: the least probability that its partners collaborate at
which collaborating pays more in expectation. The weighted-average log
measure of risk dominance (see `risk_dominance`, Selten's for bipolar
games) combines them: negative if collaboration risk-dominates
independence, the more strongly the lower it is.

A `Game` names the payoffs of each actor as metrics of the evaluations of a
study (or statistics of them, or values), and gives the deviation losses,
risk dominance, and gains of collaborating as statistics (see
`Statistic`), so that criteria trade them against other objectives and
require viability (that every actor gains)::

    game = Game({
        "EO": Payoffs(independent=819.0, alone="NPV EO alone",
                      defecting=819.0, collaborative="NPV EO"),
        "SATCOM": Payoffs(independent=9035.6, alone=9024.4,
                          defecting="NPV SATCOM defecting", collaborative="NPV SATCOM"),
    })
    criteria = Criteria(
        {"NPV EO": "max", game.risk_dominance(): "min"},
        requirements=game.viability(),
    )
    front = pareto_front(results, criteria)

The statistics of a game are those of its actors' expected payoffs (their
statistics over the replicates of each design: by default, their means),
as the players of a game weigh their expected payoffs.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from numbers import Real
from typing import Any, Literal

import numpy as np
import pandas as pd

from .criteria import Requirement
from .space import STATUS_COLUMNS
from .statistics import Mean, Statistic, _as_statistic, _is_derived
from .tables import _constant_columns, names

Payoff = float | str | Statistic
"""A payoff: a value, a metric (whose statistic is its mean over the
replicates of a design), or a statistic of a metric (such as a quantile)."""

OUTCOMES = ("independent", "alone", "defecting", "collaborative")
"""The strategic outcomes of an actor's payoffs (see `Payoffs`)."""

STRATEGIES = ("independent", "collaborative")
"""The strategies of an actor in a bipolar game."""

_OUTCOME_OF = {
    ("independent", "independent"): "independent",
    ("collaborative", "independent"): "alone",
    ("independent", "collaborative"): "defecting",
    ("collaborative", "collaborative"): "collaborative",
}
"""The outcome of an actor's payoffs by its strategy and its partners'."""

Measure = Literal["risk dominance", "deviation loss", "gain"]
"""A measure of a game (see `GameStatistic`)."""


def _payoff(value: Any, outcome: str) -> Payoff:
    """Checks a payoff: a number (as a float), a metric, or a statistic."""
    if isinstance(value, bool):
        raise TypeError(f"the payoff {outcome!r} is a number, metric, or statistic")
    if isinstance(value, Real):
        return float(value)
    if isinstance(value, (str, Statistic)):
        return value
    if _is_derived(value):
        return _as_statistic(outcome, value)
    raise TypeError(
        f"the payoff {outcome!r} is a number, metric, or statistic, not {value!r}"
    )


@dataclass(frozen=True)
class Payoffs:
    """
    The payoffs of an actor in the strategic outcomes of a bipolar game, in
    which each actor collaborates or stays independent: each a value, a
    metric of the evaluations of a study (whose statistic is its mean over
    the replicates of a design), or a statistic of one.

    In a game of two actors, they are the payoffs by the actor's strategy and
    its partner's: `independent` (both independent), `alone` (collaborating
    while the partner is independent), `defecting` (independent while the
    partner collaborates), and `collaborative` (both collaborate). With more
    actors, the partners are all the others, who are all independent or all
    collaborate.

    Args:
        independent (float | str | Statistic): The payoff if every actor is
            independent, such as of the actor's best independent design.
        alone (float | str | Statistic): The payoff of collaborating while
            the others are independent (whose collaboration fails).
        defecting (float | str | Statistic): The payoff of staying
            independent while the others collaborate.
        collaborative (float | str | Statistic): The payoff if every actor
            collaborates.
    """

    independent: Payoff
    alone: Payoff
    defecting: Payoff
    collaborative: Payoff

    def __post_init__(self):
        for outcome in OUTCOMES:
            object.__setattr__(self, outcome, _payoff(getattr(self, outcome), outcome))

    @classmethod
    def of(cls, metric: str) -> Payoffs:
        """
        Gets the payoffs of a metric in each outcome, as columns named
        `<metric> <outcome>` (such as of `strategic_outcomes`): `<metric>
        independent`, `<metric> alone`, `<metric> defecting`, and `<metric>
        collaborative`.

        Args:
            metric (str): The metric.

        Returns:
            Payoffs: the payoffs
        """
        return cls(*(f"{metric} {outcome}" for outcome in OUTCOMES))


def deviation_loss(
    independent: Any, alone: Any, defecting: Any, collaborative: Any
) -> Any:
    """
    Computes the normalized deviation loss of an actor (eq. 10 of Stern and
    Grogan, 2022) from its payoffs (see `Payoffs`, as numbers or arrays):
    the loss of deviating from independence (`independent - alone`) over
    the sum of the losses of deviating from both equilibria (with
    `collaborative - defecting`). With two actors, it is the least
    probability that the partner collaborates for which collaborating pays
    the actor more in expectation.

    Both outcomes are strict equilibria for the actor if it is in (0, 1); 0
    or less if collaborating pays at least as much whatever the others do,
    and 1 or more if staying independent does (and `NaN` or infinite if the
    actor is indifferent at both equilibria).

    Args:
        independent (float | numpy.ndarray): The payoff if every actor is
            independent.
        alone (float | numpy.ndarray): The payoff of collaborating alone.
        defecting (float | numpy.ndarray): The payoff of defecting alone.
        collaborative (float | numpy.ndarray): The payoff if every actor
            collaborates.

    Returns:
        float | numpy.ndarray: the deviation loss
    """
    to_independence = np.asarray(independent, dtype=float) - np.asarray(
        alone, dtype=float
    )
    to_collaboration = np.asarray(collaborative, dtype=float) - np.asarray(
        defecting, dtype=float
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        loss = to_independence / (to_independence + to_collaboration)
    return loss[()] if loss.ndim == 0 else loss


def risk_dominance(losses: Any, weights: Sequence[float] | None = None) -> Any:
    """
    Computes the weighted-average log measure of risk dominance of a bipolar
    game (eq. 11 of Stern and Grogan, 2022, after Selten): `sum(w log(u / (1
    - u)))` over the actors' deviation losses `u` (see `deviation_loss`),
    with influence weights `w` that sum to 1. It is negative if collaboration
    risk-dominates independence (the more strongly the lower it is), and
    positive if independence does.

    It is `NaN` unless every deviation loss is in (0, 1): a game of
    coordination, in which both outcomes are strict equilibria.

    Args:
        losses (array-like): The deviation losses of the actors (the first
            axis, such as an array of shape (actors, designs)).
        weights (Sequence[float] | None): The influence weights of the
            actors (normalized to sum to 1), or `None` for equal weights.

    Returns:
        float | numpy.ndarray: the risk dominance
    """
    u = np.asarray(losses, dtype=float)
    if u.ndim == 0 or len(u) == 0:
        raise ValueError("risk dominance needs the deviation losses of actors")
    w = _normalized(weights, len(u))
    defined = np.all((u > 0) & (u < 1), axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        logs = np.log(u / (1 - u))
    measure = np.where(
        defined, np.tensordot(w, np.where(defined, logs, 0.0), 1), np.nan
    )
    return measure[()] if measure.ndim == 0 else measure


def _normalized(weights: Sequence[float] | None, count: int) -> np.ndarray:
    """Gets influence weights that sum to 1 (equal, if `None`)."""
    if weights is None:
        return np.full(count, 1.0 / count)
    w = np.asarray(weights, dtype=float)
    if w.shape != (count,):
        raise ValueError(f"expected {count} weights, not {w.shape}")
    if not np.all(np.isfinite(w) & (w > 0)):
        raise ValueError("the weights must be positive")
    return w / w.sum()


@dataclass(frozen=True)
class Game:
    """
    A bipolar game between actors, each of whom collaborates or stays
    independent: the payoffs of each actor in its strategic outcomes (see
    `Payoffs`), and their influence weights in its risk dominance. Its
    measures are statistics of the designs of a study (see
    `GameStatistic`), of its actors' payoffs over the replicates of each
    design: the `risk_dominance` of the game, the `deviation_loss` of each
    actor, and the `gain` of each actor from collaborating, which
    `viability` requires. `evaluate` computes them from the columns of a
    data frame.

    Args:
        payoffs (Mapping[str, Payoffs]): The payoffs of each actor, by name.
        weights (Mapping[str, float] | None): The influence weights of the
            actors (by name, normalized to sum to 1), or `None` for equal
            weights.
    """

    payoffs: Mapping[str, Payoffs]
    weights: Mapping[str, float] | None = None

    def __post_init__(self):
        payoffs = dict(self.payoffs)
        if len(payoffs) < 2:
            raise ValueError("a game needs at least two actors")
        for actor, item in payoffs.items():
            if not isinstance(actor, str) or not actor:
                raise TypeError(f"actors are named by strings, not {actor!r}")
            if not isinstance(item, Payoffs):
                raise TypeError(f"the payoffs of {actor!r} are Payoffs, not {item!r}")
        object.__setattr__(self, "payoffs", payoffs)
        if self.weights is not None:
            weights = {actor: float(w) for actor, w in self.weights.items()}
            if set(weights) != set(payoffs):
                raise ValueError("the weights must be of every actor (and no other)")
            _normalized(list(weights.values()), len(weights))
            object.__setattr__(self, "weights", weights)

    def __hash__(self) -> int:
        weights = None if self.weights is None else tuple(self.weights.items())
        return hash((tuple(self.payoffs.items()), weights))

    @property
    def actors(self) -> tuple[str, ...]:
        """tuple[str, ...]: The actors, in order."""
        return tuple(self.payoffs)

    def influence(self) -> np.ndarray:
        """
        Gets the influence weights of the actors, in order, normalized to sum
        to 1.

        Returns:
            numpy.ndarray: the weights
        """
        if self.weights is None:
            return _normalized(None, len(self.actors))
        return _normalized([self.weights[a] for a in self.actors], len(self.actors))

    def _actor(self, actor: str) -> str:
        if actor not in self.payoffs:
            raise ValueError(f"no actor {actor!r} in the game, of {list(self.actors)}")
        return actor

    def risk_dominance(self) -> GameStatistic:
        """
        Gets the risk dominance of the game (see `risk_dominance`), as a
        statistic of designs named `risk dominance`, which an objective
        minimizes to favor collaboration.

        Returns:
            GameStatistic: the statistic
        """
        return GameStatistic(self, "risk dominance")

    def deviation_loss(self, actor: str) -> GameStatistic:
        """
        Gets the deviation loss of an actor (see `deviation_loss`), as a
        statistic of designs named `deviation loss <actor>`.

        Args:
            actor (str): The actor.

        Returns:
            GameStatistic: the statistic
        """
        return GameStatistic(self, "deviation loss", self._actor(actor))

    def gain(self, actor: str) -> GameStatistic:
        """
        Gets the gain of an actor if every actor collaborates, over its
        payoff if every actor is independent (`collaborative -
        independent`), as a statistic of designs named `gain <actor>`.

        Args:
            actor (str): The actor.

        Returns:
            GameStatistic: the statistic
        """
        return GameStatistic(self, "gain", self._actor(actor))

    def viability(
        self, margin: float = 0.0, *, scale: float | None = None
    ) -> list[Requirement]:
        """
        Gets the requirements of a viable collaboration: that every actor
        gains at least a margin by collaborating (see `gain`), as each would
        otherwise rather stay independent.

        Args:
            margin (float): The least gain of each actor.
            scale (float | None): The scale of violations (see
                `Requirement`), or `None` for that of the margin.

        Returns:
            list[Requirement]: a requirement of each actor
        """
        return [
            Requirement(self.gain(actor), ">=", float(margin), scale)
            for actor in self.actors
        ]

    def evaluate(self, frame: pd.DataFrame | None = None) -> pd.DataFrame:
        """
        Computes the measures of the game for each row of a data frame, of
        payoffs that are values or columns of the frame (such as the
        outcomes of each design and terms of a contract): the `deviation
        loss <actor>` and `gain <actor>` of each actor, and the `risk
        dominance`. Without a frame, it computes those of payoffs that are
        all values, in one row.

        Args:
            frame (pandas.DataFrame | None): The rows, or `None` for one
                row.

        Returns:
            pandas.DataFrame: the measures of each row (with its index)

        Raises:
            TypeError: if a payoff is a statistic (of replicates, whose
                measures `summarize` computes).
        """
        if frame is None:
            frame = pd.DataFrame(index=pd.RangeIndex(1))
        values = {}
        for actor, item in self.payoffs.items():
            for outcome in OUTCOMES:
                payoff = getattr(item, outcome)
                if isinstance(payoff, Statistic):
                    raise TypeError(
                        f"the payoff {outcome!r} of {actor!r} is a statistic of "
                        + "replicates: summarize the results by the game's statistics"
                    )
                if isinstance(payoff, str):
                    values[actor, outcome] = frame[payoff].to_numpy(dtype=float)
                else:
                    values[actor, outcome] = np.full(len(frame), payoff)
        return pd.DataFrame(_measures(self, values, len(frame)), index=frame.index)


def _measures(
    game: Game, values: Mapping[tuple[str, str], np.ndarray], count: int
) -> dict[str, np.ndarray]:
    """The measures of a game from its actors' payoffs in each outcome."""
    measures: dict[str, np.ndarray] = {}
    losses = []
    for actor in game.actors:
        loss = deviation_loss(*(values[actor, outcome] for outcome in OUTCOMES))
        losses.append(np.broadcast_to(loss, (count,)))
        measures[f"deviation loss {actor}"] = losses[-1]
    for actor in game.actors:
        measures[f"gain {actor}"] = (
            values[actor, "collaborative"] - values[actor, "independent"]
        )
    measures["risk dominance"] = np.broadcast_to(
        risk_dominance(np.vstack(losses), game.influence()), (count,)
    )
    return measures


class GameStatistic(Statistic):
    """
    A measure of a game (see `Game`) as a statistic of designs: of the
    statistics of its actors' payoffs over each design's replicates (by
    default, their means), the `risk dominance` of the game, or the
    `deviation loss` or `gain` of an actor. Get one from the game (see
    `Game.risk_dominance`, `Game.deviation_loss`, and `Game.gain`).

    Args:
        game (Game): The game.
        measure (str): The measure: `"risk dominance"`, `"deviation loss"`,
            or `"gain"`.
        actor (str | None): The actor of a deviation loss or gain.
    """

    def __init__(self, game: Game, measure: Measure, actor: str | None = None):
        super().__init__(game)
        if measure not in ("risk dominance", "deviation loss", "gain"):
            raise ValueError(f"no measure {measure!r} of a game")
        if (actor is None) != (measure == "risk dominance"):
            raise ValueError("deviation losses and gains (only) are of an actor")
        self.measure, self.actor = measure, actor

    @property
    def metric(self) -> str:
        return self.name

    @property
    def name(self) -> str:
        if self.actor is None:
            return self.measure
        return f"{self.measure} {self.actor}"

    def _slots(self) -> list[tuple[str, str]]:
        """The payoffs (actor and outcome) that the measure reads."""
        game: Game = self.column
        actors = game.actors if self.actor is None else (self.actor,)
        outcomes = (
            ("independent", "collaborative") if self.measure == "gain" else OUTCOMES
        )
        return [(actor, outcome) for actor in actors for outcome in outcomes]

    def _payoff(self, actor: str, outcome: str) -> Payoff:
        return getattr(self.column.payoffs[actor], outcome)

    @property
    def columns(self) -> tuple[str, ...]:
        found: dict[str, None] = {}
        for actor, outcome in self._slots():
            payoff = self._payoff(actor, outcome)
            if isinstance(payoff, str):
                found[payoff] = None
            elif isinstance(payoff, Statistic):
                found.update(dict.fromkeys(payoff.columns))
        return tuple(found)

    def values_of(self, matrices: Mapping[str, np.ndarray]) -> np.ndarray:
        """
        Gets the values of the payoffs that the measure reads in each
        replicate of each design, from those of the columns of the results.

        Args:
            matrices (Mapping[str, numpy.ndarray]): The values of each column
                (shape (designs, replicates)).

        Returns:
            numpy.ndarray: the values of each payoff (shape (designs,
                replicates, payoffs))
        """
        shape = next(iter(matrices.values())).shape
        layers = []
        for actor, outcome in self._slots():
            payoff = self._payoff(actor, outcome)
            if isinstance(payoff, str):
                layers.append(matrices[payoff])
            elif isinstance(payoff, Statistic):
                layers.append(payoff.values_of(matrices))
            else:
                layers.append(np.full(shape, payoff))
        return np.stack(layers, axis=2)

    def reduce(self, values: np.ndarray) -> np.ndarray:
        if values.ndim != 3:
            raise ValueError(
                "the measures of a game are statistics of the replicates of designs "
                + "(see summarize), of the values of their payoffs"
            )
        reduced = {}
        for k, (actor, outcome) in enumerate(self._slots()):
            payoff = self._payoff(actor, outcome)
            if isinstance(payoff, Statistic):
                reduced[actor, outcome] = payoff.reduce(values[:, :, k])
            elif isinstance(payoff, str):
                reduced[actor, outcome] = Mean(payoff).reduce(values[:, :, k])
            else:
                reduced[actor, outcome] = np.full(len(values), payoff)
        if self.measure == "gain":
            return (
                reduced[self.actor, "collaborative"]
                - reduced[self.actor, "independent"]
            )
        if self.measure == "deviation loss":
            return np.asarray(
                deviation_loss(*(reduced[self.actor, outcome] for outcome in OUTCOMES))
            )
        game: Game = self.column
        losses = [
            deviation_loss(*(reduced[actor, outcome] for outcome in OUTCOMES))
            for actor in game.actors
        ]
        return np.asarray(risk_dominance(np.vstack(losses), game.influence()))

    def __repr__(self) -> str:
        if self.actor is None:
            return f"GameStatistic(..., {self.measure!r})"
        return f"GameStatistic(..., {self.measure!r}, {self.actor!r})"


def strategic_outcomes(  # pylint: disable=too-many-locals,too-many-arguments
    results: pd.DataFrame,
    metrics: str | Sequence[str],
    *,
    strategy: str = "strategy",
    partners: str = "scenario",
    labels: Mapping[str, Mapping[Any, str]] | None = None,
    design_columns: Sequence[str] | None = None,
) -> pd.DataFrame:
    """
    Gets an actor's payoffs in each strategic outcome from the results of a
    study whose designs include the actor's strategy (a value of the
    design, such as `Categorical(["independent", "collaborative"])`) and
    whose scenarios are its partners' strategies (or another column of the
    results), so that the payoffs of a game are paired by design and
    replicate (see `Game`)::

        results = Study(space, build, evaluate, scenarios={
            "independent": {"partner": "independent"},
            "collaborative": {"partner": "collaborative"},
        }).run()
        outcomes = strategic_outcomes(results, "npv")
        game = Game({"EO": Payoffs.of("npv"), "SATCOM": Payoffs(...)})
        summary = summarize(outcomes, Criteria({game.risk_dominance(): "min"}))

    The same results measure the robustness of each design and strategy
    across the scenarios (see `robustness`, which treats the partners'
    strategy as nature's), and the game its risk dominance (which treats it
    as the partners' decision).

    Each technical design (the designs of both strategies with the same
    other values) has a row per replicate (and per scenario, if the
    partners' strategy is another column): the key of its collaborative
    design (`design`), the `replicate`, its values, whether any outcome is
    feasible (`feasible`, as an actor's payoff in an outcome may be another
    design's, such as its best independent design's), each metric in each
    outcome (`<metric> <outcome>`, `NaN` if the outcome is infeasible or not
    evaluated, see `Payoffs.of`), and whether each outcome is feasible
    (`feasible <outcome>`).

    Args:
        results (pandas.DataFrame): The results of a study.
        metrics (str | Sequence[str]): The metrics of the payoffs.
        strategy (str): The column of the actor's strategy.
        partners (str): The column of its partners' strategy (by default,
            the scenario).
        labels (Mapping[str, Mapping[Any, str]] | None): The strategies of
            values of the columns (by column, such as `{"scenario":
            {"SATCOM defects": "independent", ...}}`) that are not named
            `"independent"` or `"collaborative"`.
        design_columns (Sequence[str] | None): The columns that identify a
            technical design (by which the designs of the strategies are
            paired), or `None` for the columns that are the same in every
            feasible record of each design and that its infeasible records
            keep (values of the design, not metrics), but the status columns,
            the strategies, the metrics, and a `description`.

    Returns:
        pandas.DataFrame: a row per technical design and replicate

    Raises:
        ValueError: if the results miss a column, a strategy is not
            labeled, a technical design lacks a design of either strategy
            (give `design_columns`, if values that are not of the design
            differ between them), or an outcome has several records.
    """
    metrics = names(metrics)
    missing = [c for c in (strategy, partners, *metrics) if c not in results.columns]
    if missing:
        raise ValueError(f"the results have no columns {missing}")
    labels = dict(labels or {})

    def strategies(column: str) -> np.ndarray:
        mapping = dict(labels.get(column, {}))
        values = results[column].map(lambda value: mapping.get(value, value))
        unknown = sorted(set(values) - set(STRATEGIES), key=str)
        if unknown:
            raise ValueError(
                f"values of {column!r} that are not strategies: {unknown} (label "
                + f"them as {list(STRATEGIES)}, see `labels`)"
            )
        return values.to_numpy()

    own, others = strategies(strategy), strategies(partners)
    if design_columns is None:
        excluded = {*STATUS_COLUMNS, strategy, partners, *metrics, "description"}
        feasible = results["feasible"].astype(bool).to_numpy()
        failed = results[~feasible]
        # values of designs, which infeasible records keep (unlike metrics)
        design_columns = [
            column
            for column in _constant_columns(results[feasible], excluded)
            if not (
                failed[column].isna().any() and results[column][feasible].notna().all()
            )
        ]
    design_columns = list(design_columns)
    if not design_columns:
        raise ValueError("the technical designs need columns that identify them")
    if strategy in design_columns or partners in design_columns:
        raise ValueError("the design columns may not include the strategies")
    groups = [c for c in ("scenario",) if c in results.columns and c != partners]
    index = [*design_columns, "replicate", *groups]
    frame = results.assign(
        _outcome=[_OUTCOME_OF[a, b] for a, b in zip(own, others)], _own=own
    )
    both = frame.groupby(design_columns, dropna=False, sort=False)["_own"].nunique()
    if (both < 2).any():
        raise ValueError(
            f"{int((both < 2).sum())} technical designs lack a design of either "
            + "strategy: give the `design_columns` that identify them"
        )
    parts = []
    for outcome in OUTCOMES:
        records = frame[frame["_outcome"] == outcome].set_index(index)
        if records.index.has_duplicates:
            raise ValueError(
                f"the outcome {outcome!r} has several records of a design and "
                + "replicate: select the records of one group (such as a sensor)"
            )
        feasible = records["feasible"].astype(bool)
        part = records[metrics].where(feasible.to_numpy()[:, None])
        part.columns = [f"{metric} {outcome}" for metric in metrics]
        part[f"feasible {outcome}"] = feasible
        parts.append(part)
    joined = pd.concat(parts, axis=1)
    flags = [f"feasible {outcome}" for outcome in OUTCOMES]
    joined[flags] = joined[flags].fillna(False).astype(bool)
    joined["feasible"] = joined[flags].any(axis=1)
    joined = joined.reset_index()
    collaborative = frame[frame["_own"] == "collaborative"]
    keys = collaborative.drop_duplicates(design_columns).set_index(design_columns)
    located = (
        pd.Index(joined[design_columns[0]])
        if len(design_columns) == 1
        else pd.MultiIndex.from_frame(joined[design_columns])
    )
    keys = keys["design"].reindex(located)
    joined.insert(0, "design", keys.to_numpy())
    columns = [
        "design",
        "replicate",
        *groups,
        *design_columns,
        "feasible",
        *(f"{m} {o}" for o in OUTCOMES for m in metrics),
        *flags,
    ]
    return joined[columns].reset_index(drop=True)
