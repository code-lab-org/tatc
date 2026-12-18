"""
Benefits of observing systems as the satisfaction of the requirements of
applications, as by NOAA's Advanced Systems Performance Evaluation tool
(ASPEN, Boukabara and Hoffman, 2022): the performance of a system (a sensor,
or a constellation of sensors) for each geophysical variable and attribute
(such as horizontal resolution, temporal refresh, and latency) is scored
from 0 at the least useful value an application requires to 1 at the most
useful, and the scores are weighted by the application's priorities into
its benefit. Portfolios of systems are judged by their benefits against
their costs (`evaluate_portfolios`, whose efficient frontier
`efficient_frontier` finds, with extended dominance), and
benefits translate to outcomes (such as lives saved, see `PowerLawTransfer`)
whose cost effectiveness compares portfolios with a reference
(`compare_cost_effectiveness`, as by Hoffman et al., 2025).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from .utility import _normalized

Table = pd.DataFrame | Mapping[Any, Mapping[Any, Any]]
"""A table of variables (rows) by attributes (columns): a data frame, or a
mapping of each variable to its values by attribute."""

_COLLINEAR = 1e-9
"""The relative difference of slopes within which alternatives of the
efficient frontier are on one line (see `efficient_frontier`)."""


@dataclass(frozen=True)
class UsefulRange:
    """
    The range of the useful values of an attribute of a variable that an
    application requires (ASPEN's requirement range): a performance scores
    0 at (or beyond) the least useful value, 1 at (or beyond) the most
    useful, and linearly between (Boukabara and Hoffman, 2022, Eq. 1), for
    attributes better when larger (`least < most`, such as the fraction of
    a region covered) or smaller (`least > most`, such as latency). An
    intermediate value (`middle`) may be given, as ASPEN collects it, but
    the score is linear between the ends, as of a `LinearUtility` (for a
    score that bends, give an application a function of its own, such as a
    `PiecewiseUtility`).

    Args:
        least (float): The least useful value (score 0).
        most (float): The most useful value (score 1).
        middle (float | None): An intermediate value, not used to score.
    """

    least: float
    most: float
    middle: float | None = None

    def __post_init__(self):
        if self.least == self.most:
            raise ValueError("the least and most useful values must differ")
        if self.middle is not None and not (
            min(self.least, self.most) <= self.middle <= max(self.least, self.most)
        ):
            raise ValueError("the middle value must be between the least and most")

    def __call__(self, values: Any) -> np.ndarray:
        return _normalized(values, self.least, self.most)


def _as_table(table: Table, name: str) -> pd.DataFrame:
    """Gets a table as a data frame of objects (variables by attributes)."""
    if isinstance(table, pd.DataFrame):
        frame = table.astype(object)
    elif isinstance(table, Mapping):
        frame = pd.DataFrame.from_dict(
            {variable: dict(row) for variable, row in table.items()}, orient="index"
        ).astype(object)
    else:
        raise TypeError(f"{name} must be a data frame or a mapping of variables")
    if frame.index.has_duplicates or frame.columns.has_duplicates:
        raise ValueError(f"the variables and attributes of {name} must be distinct")
    return frame.where(frame.notna(), None)


def _as_score(value: Any) -> Callable[[Any], Any] | None:
    """Gets the scoring function of a cell of requirements (`None` for no
    requirement): a function, or a range of (least, most) or (least,
    middle, most) values."""
    if value is None:
        return None
    if callable(value):
        return value
    if isinstance(value, np.ndarray) and value.ndim == 1:
        value = value.tolist()
    if isinstance(value, Sequence) and not isinstance(value, str):
        if len(value) == 2:
            return UsefulRange(float(value[0]), float(value[1]))
        if len(value) == 3:
            return UsefulRange(float(value[0]), float(value[2]), float(value[1]))
    raise ValueError(
        f"a requirement must be a function or a range of 2 or 3 values, not {value!r}"
    )


class Application:
    """
    The requirements of an application (such as global numerical weather
    prediction) for observations: the useful range of each attribute of
    each variable it requires (see `UsefulRange`, or any function of a
    performance that gives a score from 0 to 1), and its priority (Boukabara
    and Hoffman, 2022). The benefit of a system to the application is the
    sum of the scores of its performance weighted by the priorities
    (rescaled to sum to 1, Eq. 2): a requirement that the system does not
    perform (a missing value) scores 0, and attributes that the application
    does not require are ignored. If a system's score of a `fundamental`
    attribute of a variable (such as its geographic coverage) is 0, all its
    scores of the variable are 0, as observations outside the region that
    the application requires are of no use however good they are.

    Args:
        ranges (pandas.DataFrame | Mapping): The requirements: the useful
            range of each attribute of each variable (rows), a range of
            (least, most) or (least, middle, most) values, or a function of
            performance that scores it, and `None` (or missing) for no
            requirement.
        priorities (pandas.DataFrame | Mapping): The priority of each
            requirement (non-negative, and of no other cells).
        fundamental (Sequence[str]): Attributes without which a variable is
            of no use.
        name (str | None): The name of the application.

    Raises:
        TypeError: if the requirements or priorities are not a data frame
            or a mapping of variables.
        ValueError: if a requirement is not a function or a range of 2 or
            3 values (with distinct least and most useful values, and the
            middle between them), the requirements and priorities do not
            match, a priority is negative, or all are 0, or a fundamental
            attribute is not required.
    """

    def __init__(
        self,
        ranges: Table,
        priorities: Table,
        *,
        fundamental: Sequence[Any] = (),
        name: str | None = None,
    ):
        ranges = _as_table(ranges, "ranges")
        priorities = _as_table(priorities, "priorities")
        variables = list(dict.fromkeys([*ranges.index, *priorities.index]))
        attributes = list(dict.fromkeys([*ranges.columns, *priorities.columns]))
        ranges = ranges.reindex(index=variables, columns=attributes)
        ranges = ranges.astype(object).where(ranges.notna(), None)
        priorities = priorities.reindex(index=variables, columns=attributes)
        functions = pd.DataFrame(
            [[_as_score(value) for value in row] for row in ranges.to_numpy()],
            index=variables,
            columns=attributes,
            dtype=object,
        )
        required = functions.notna().to_numpy()
        weights = pd.DataFrame(
            np.where(
                priorities.notna().to_numpy(),
                priorities.to_numpy(dtype=object),
                np.nan,
            ).astype(float),
            index=variables,
            columns=attributes,
        )
        given = weights.notna().to_numpy()
        if (required != given).any():
            cells = [
                (variables[i], attributes[j])
                for i, j in zip(*np.nonzero(required != given))
            ]
            raise ValueError(
                f"each requirement needs a priority, and only they: {cells[:5]}"
            )
        if (weights.to_numpy()[given] < 0).any():
            raise ValueError("priorities must not be negative")
        total = np.nansum(weights.to_numpy())
        # not positive, or NaN (which "total <= 0" would let through)
        if not total > 0:  # pylint: disable=unnecessary-negation
            raise ValueError("the priorities must not all be 0")
        unknown = [a for a in fundamental if a not in attributes]
        if unknown:
            raise ValueError(f"fundamental attributes that are not required: {unknown}")
        self.functions = functions
        self.weights = weights / total
        self.fundamental = tuple(fundamental)
        self.name = name

    @property
    def variables(self) -> list[Any]:
        """list: The variables of the requirements."""
        return list(self.weights.index)

    @property
    def attributes(self) -> list[Any]:
        """list: The attributes of the requirements."""
        return list(self.weights.columns)

    def scores(self, performance: Table) -> pd.DataFrame:
        """
        Scores the performance of a system against the requirements (0 to 1,
        Eq. 1): 0 where a requirement is not performed (or is gated by a
        fundamental attribute), and `NaN` where nothing is required.

        Args:
            performance (pandas.DataFrame | Mapping): The value of each
                attribute (columns) of each variable (rows) that the system
                observes, missing where it does not.

        Returns:
            pandas.DataFrame: the score of each requirement (variables by
                attributes)

        Raises:
            ValueError: if a requirement's function does not give one score
                from 0 to 1.
        """
        values = _as_table(performance, "performance").reindex(
            index=self.variables, columns=self.attributes
        )
        scores = pd.DataFrame(np.nan, index=self.variables, columns=self.attributes)
        for i, j in zip(*np.nonzero(self.functions.notna().to_numpy())):
            scores.iat[i, j] = self._score(i, j, values.iat[i, j])
        for attribute in self.fundamental:
            unusable = scores[attribute] == 0
            scores.loc[unusable] = scores.loc[unusable].where(
                scores.loc[unusable].isna(), 0.0
            )
        return scores

    def _score(self, row: int, column: int, value: Any) -> float:
        """Scores a value of a requirement (by its row and column): 0 if the
        value is missing, or its score is `NaN`."""
        if value is None or (isinstance(value, float) and math.isnan(value)):
            return 0.0
        score = np.asarray(self.functions.iat[row, column](value), dtype=float)
        name = f"{self.variables[row]!r} {self.attributes[column]!r}"
        if score.size != 1:
            raise ValueError(f"the score of {name} must be one value, not {score.size}")
        score = float(score.reshape(()))
        if math.isnan(score):
            return 0.0
        if not 0 <= score <= 1:
            raise ValueError(f"the score of {name} must be from 0 to 1, not {score}")
        return score

    def contributions(self, performance: Table) -> pd.DataFrame:
        """
        Gets the contribution of each requirement to the benefit of a
        system: its score times its weight (the priorities rescaled to sum
        to 1), whose sums over any requirements (such as those of a
        variable) are their contributions.

        Args:
            performance (pandas.DataFrame | Mapping): The performance of the
                system (see `scores`).

        Returns:
            pandas.DataFrame: the contribution of each requirement
        """
        return self.scores(performance) * self.weights

    def variable_benefits(self, performance: Table) -> pd.Series:
        """
        Gets the benefit of a system to the application from each variable
        (the sum of the contributions of its attributes), which sum to its
        benefit.

        Args:
            performance (pandas.DataFrame | Mapping): The performance of the
                system (see `scores`).

        Returns:
            pandas.Series: the benefit from each variable
        """
        return self.contributions(performance).sum(axis=1, min_count=0)

    def benefit(self, performance: Table) -> float:
        """
        Gets the benefit of a system to the application (0 to 1, Eq. 2).

        Args:
            performance (pandas.DataFrame | Mapping): The performance of the
                system (see `scores`).

        Returns:
            float: the benefit
        """
        return float(self.variable_benefits(performance).sum())

    def best_by_variable(self, performances: Mapping[Any, Table]) -> pd.DataFrame:
        """
        Gets the benefit of several systems together by the maximum benefit
        by variable (MBV, Hoffman et al., 2025): each variable is supplied by
        the system that gives the most benefit from it (the first of those
        that tie), without combining the observations of several systems of
        a variable (a lower bound of the benefit of complementary systems).

        Args:
            performances (Mapping): The performance of each system (by name).

        Returns:
            pandas.DataFrame: the `system` that supplies each variable (`None`
                if none gives a benefit) and its `benefit`, which sum to
                the benefit of the systems together
        """
        if not performances:
            raise ValueError("no systems to combine")
        benefits = _get_benefits(self, performances)
        best = benefits.to_numpy().argmax(axis=1)
        values = benefits.to_numpy()[np.arange(len(benefits)), best]
        names = np.array(list(performances), dtype=object)[best]
        systems = pd.Series(
            [name if value > 0 else None for name, value in zip(names, values)],
            index=benefits.index,
            dtype=object,
        )
        return pd.DataFrame({"system": systems, "benefit": values})

    def __repr__(self) -> str:
        required = int(self.weights.notna().to_numpy().sum())
        label = "" if self.name is None else f"{self.name!r}, "
        return f"Application({label}{required} requirements)"


def _get_benefits(
    application: Application, performances: Mapping[Any, Table]
) -> pd.DataFrame:
    """Gets the benefit to an application of each system (columns, by name)
    from each variable (rows)."""
    return pd.DataFrame(
        {
            name: application.variable_benefits(performance)
            for name, performance in performances.items()
        },
        index=application.variables,
    )


def _as_applications(
    applications: Application | Mapping[Any, Application],
) -> dict[Any, Application]:
    """Gets applications by name (a single one named by its own name)."""
    if isinstance(applications, Application):
        return {applications.name or "benefit": applications}
    if not applications:
        raise ValueError("no applications")
    return dict(applications)


def _get_portfolios(
    index: Mapping[Any, int],
    portfolios: Iterable[Iterable[Any]] | None,
    include: Iterable[Any],
    sizes: Iterable[int] | None,
) -> list[tuple[Any, ...]]:
    """Gets the portfolios of systems (tuples of the names of `index`): those
    given, or the combinations of `sizes` with those of `include` (see
    `evaluate_portfolios`)."""
    if isinstance(include, str):
        raise ValueError("include must be a collection of names, not a string")
    include = list(dict.fromkeys(include))
    if portfolios is not None:
        if include or sizes is not None:
            raise ValueError(
                "include and sizes are of combinations: not with portfolios"
            )
        portfolios = list(portfolios)
        if any(isinstance(portfolio, str) for portfolio in portfolios):
            raise ValueError("portfolios must be collections of names, not strings")
        portfolios = [tuple(dict.fromkeys(portfolio)) for portfolio in portfolios]
        unknown = sorted(
            {str(name) for p in portfolios for name in p if name not in index}
        )
        if unknown:
            raise ValueError(f"portfolios name unknown systems: {unknown}")
        return portfolios
    unknown = [name for name in include if name not in index]
    if unknown:
        raise ValueError(f"unknown systems to include: {unknown}")
    others = [name for name in index if name not in include]
    sizes = (
        range(max(len(include), 1), len(index) + 1)
        if sizes is None
        else sorted(set(sizes))
    )
    count = sum(
        math.comb(len(others), size - len(include))
        for size in sizes
        if size >= len(include)
    )
    if count > 2**22:
        raise ValueError(
            f"{count} combinations of systems: give portfolios or fewer sizes"
        )
    return [
        tuple(include) + extra
        for size in sizes
        if size >= len(include) and size > 0
        for extra in itertools.combinations(others, size - len(include))
    ]


def evaluate_portfolios(
    applications: Application | Mapping[Any, Application],
    performances: Mapping[Any, Table],
    costs: Mapping[Any, float],
    *,
    portfolios: Iterable[Iterable[Any]] | None = None,
    include: Iterable[Any] = (),
    sizes: Iterable[int] | None = None,
    weights: Mapping[Any, float] | None = None,
) -> pd.DataFrame:
    """
    Evaluates portfolios of systems (such as sensors, or constellations of
    them): the cost of each (the sum of the costs of its systems), its
    benefit to each application by the maximum benefit by variable of its
    systems (see `Application.best_by_variable`), and their weighted mean
    (by `weights`, such as the priorities of applications, or their products
    with the priorities of their categories, ASPEN's roll-up), with the
    benefit per cost (the cost effectiveness). The portfolios on the
    efficient frontier of benefit against cost are those of `pareto_front`
    (`{"benefit": "max", "cost": "min"}`), or `efficient_frontier` (with
    extended dominance).

    Args:
        applications (Application | Mapping[Any, Application]): The
            application, or the applications by name.
        performances (Mapping): The performance of each system (by name, see
            `Application.scores`).
        costs (Mapping): The cost of each system (by name).
        portfolios (Iterable[Iterable] | None): The portfolios (the names of
            their systems), or `None` for every combination of the systems
            (of `sizes`, with those of `include`).
        include (Iterable): Systems of every combination (such as a
            baseline), not with `portfolios`.
        sizes (Iterable[int] | None): The numbers of systems of the
            combinations, or `None` for any, not with `portfolios`.
        weights (Mapping[Any, float] | None): The weight of each application
            (positive), or `None` for equal weights.

    Returns:
        pandas.DataFrame: a row of each portfolio: its `systems` (a tuple of
            names), `size`, `cost`, benefit to each application (a column
            named by it), `benefit` (their weighted mean), and
            `benefit_per_cost`

    Raises:
        ValueError: if a system has no cost, a portfolio names an unknown
            system, a portfolio or `include` is a string, `include` or
            `sizes` is given with `portfolios`, a weight is not positive,
            an application is named as a column of the result (other than
            a single one named `benefit`), or the combinations are too
            many (more than 2^22).
    """
    applications = _as_applications(applications)
    reserved = {"systems", "size", "cost", "benefit", "benefit_per_cost"}
    clashes = [app for app in applications if app in reserved]
    if clashes and not (len(applications) == 1 and clashes == ["benefit"]):
        raise ValueError(f"applications named as columns of the result: {clashes}")
    names = list(performances)
    missing = [name for name in names if name not in costs]
    if missing:
        raise ValueError(f"systems without costs: {missing}")
    if weights is None:
        weights = {app: 1.0 for app in applications}
    if set(weights) != set(applications) or any(not w > 0 for w in weights.values()):
        raise ValueError("weights must be positive and of each application")
    index = {name: i for i, name in enumerate(names)}
    portfolios = _get_portfolios(index, portfolios, include, sizes)
    members = np.zeros((len(portfolios), len(names)), dtype=bool)
    for row, portfolio in enumerate(portfolios):
        members[row, [index[name] for name in portfolio]] = True
    cost = members @ np.array([float(costs[name]) for name in names])
    frame = pd.DataFrame(
        {
            "systems": pd.Series(portfolios, dtype=object),
            "size": members.sum(axis=1),
            "cost": cost,
        }
    )
    total = sum(weights.values())
    combined = np.zeros(len(portfolios))
    for app, application in applications.items():
        # the benefit of each system from each variable (systems by variables)
        benefits = _get_benefits(application, performances).to_numpy().T
        value = np.zeros(len(portfolios))
        for first in range(0, len(portfolios), 4096):
            chunk = members[first : first + 4096]
            best = np.max(
                np.where(chunk[:, :, np.newaxis], benefits[np.newaxis], 0.0),
                axis=1,
                initial=0.0,
            )
            value[first : first + 4096] = best.sum(axis=1)
        frame[app] = value
        combined += weights[app] / total * value
    frame["benefit"] = combined
    with np.errstate(divide="ignore", invalid="ignore"):
        frame["benefit_per_cost"] = combined / cost
    return frame


@dataclass(frozen=True)
class PowerLawTransfer:
    """
    A transfer function from the benefit of observing systems to an outcome
    (such as deaths in weather-related catastrophes, Hoffman et al., 2025,
    Eq. 1): a power law of `order` through the current benefit and outcome
    and those of a future system (such as a perfect one),
    `(D - D_f) / (D_c - D_f) = ((B - B_f) / (B_c - B_f))^n`. With an order
    above 1, the outcome changes ever less as the benefit nears the future
    benefit (diminishing returns), and its slope at the current benefit is
    the order times the slope of the line through the two points (Eq. 2).
    Benefits beyond the future benefit give its outcome.

    Args:
        current_benefit (float): The current benefit (`B_c`).
        current_outcome (float): The current outcome (`D_c`).
        future_outcome (float): The future outcome (`D_f`).
        future_benefit (float): The future benefit (`B_f`, 1 for a system
            that satisfies every requirement).
        order (float): The order of the power law (`n`, positive: 1 linear,
            2 quadratic).
    """

    current_benefit: float
    current_outcome: float
    future_outcome: float
    future_benefit: float = 1.0
    order: float = 1.0

    def __post_init__(self):
        if self.current_benefit == self.future_benefit:
            raise ValueError("the current and future benefits must differ")
        if not self.order > 0:
            raise ValueError("the order must be positive")

    def _share(self, benefit: Any) -> np.ndarray:
        """The share of the way from the future benefit to the current one
        (negative beyond the future benefit)."""
        return (np.asarray(benefit, dtype=float) - self.future_benefit) / (
            self.current_benefit - self.future_benefit
        )

    def __call__(self, benefit: Any) -> np.ndarray:
        return self.future_outcome + (
            self.current_outcome - self.future_outcome
        ) * np.maximum(self._share(benefit), 0.0) ** float(self.order)

    def slope(self, benefit: Any) -> np.ndarray:
        """
        Gets the slope of the outcome by the benefit (Eq. 2), 0 beyond the
        future benefit (whose outcome is flat).

        Args:
            benefit (Any): The benefits.

        Returns:
            numpy.ndarray: the slope at each benefit
        """
        line = (self.current_outcome - self.future_outcome) / (
            self.current_benefit - self.future_benefit
        )
        share = self._share(benefit)
        with np.errstate(divide="ignore"):
            slope = (
                self.order * line * np.maximum(share, 0.0) ** (float(self.order) - 1)
            )
        return np.where(share < 0, 0.0, slope)

    def linearized(self, benefit: Any) -> np.ndarray:
        """
        Gets the outcome of the transfer function linearized about the
        current benefit (Eq. 3).

        Args:
            benefit (Any): The benefits.

        Returns:
            numpy.ndarray: the linearized outcome of each benefit
        """
        return self.current_outcome + self.slope(self.current_benefit) * (
            np.asarray(benefit, dtype=float) - self.current_benefit
        )


def compare_cost_effectiveness(
    frame: pd.DataFrame,
    reference: Any,
    *,
    effect: str = "effect",
    cost: str = "cost",
    threshold: float = 1.0,
) -> pd.DataFrame:
    """
    Compares the cost effectiveness of alternatives (rows, such as
    portfolios of systems) with a reference (a row, such as the current
    system), as in cost-effectiveness analysis (Hoffman et al., 2025): the
    incremental effect and cost of each (`delta_effect` and `delta_cost`),
    the incremental cost-effectiveness ratio (`icer`, `delta_cost /
    (threshold * delta_effect)`), and the incremental net benefit
    (`net_benefit`, `threshold * delta_effect - delta_cost`), positive for an
    alternative worth its cost at the threshold (the willingness to pay for
    a unit of effect, such as the value of a statistical life).

    Args:
        frame (pandas.DataFrame): The alternatives, with their effect and
            cost.
        reference (Any): The label of the reference row.
        effect (str): The column of the effect (larger is better).
        cost (str): The column of the cost.
        threshold (float): The willingness to pay for a unit of effect.

    Returns:
        pandas.DataFrame: the comparison of each row (with the frame's
            index), `NaN` ratios where the effect does not change

    Raises:
        ValueError: if the reference is not the label of exactly one row,
            or the threshold is not positive.
    """
    if reference not in frame.index:
        raise ValueError(f"no reference row {reference!r}")
    if np.count_nonzero(frame.index == reference) > 1:
        raise ValueError(f"several rows are labeled {reference!r}")
    # not positive, or NaN (which "threshold <= 0" would let through)
    if not threshold > 0:  # pylint: disable=unnecessary-negation
        raise ValueError("the threshold must be positive")
    delta_effect = frame[effect] - frame.at[reference, effect]
    delta_cost = frame[cost] - frame.at[reference, cost]
    valued = threshold * delta_effect
    return pd.DataFrame(
        {
            "delta_effect": delta_effect,
            "delta_cost": delta_cost,
            "icer": delta_cost / valued.where(valued != 0),
            "net_benefit": valued - delta_cost,
        },
        index=frame.index,
    )


def efficient_frontier(
    frame: pd.DataFrame,
    *,
    effect: str = "benefit",
    cost: str = "cost",
) -> pd.Series:
    """
    Finds the alternatives (rows, such as portfolios of systems) on the
    efficient frontier of effect (such as benefit, or lives saved) against
    cost, as in cost-effectiveness analysis: those that no other alternative
    dominates (as cheap and as effective, and better in one, which
    `pareto_front` finds with `{effect: "max", cost: "min"}` and `ties`
    `"first"`), and that no mix of two others dominates either (extended
    dominance). They are on the upper boundary of the convex hull of effect
    against cost, along which no step costs less for each unit of effect
    gained than the step before (incremental cost-effectiveness ratios that
    do not decrease). Alternatives on a line between two others (of the
    same ratio, within rounding) are efficient, as a mix does not dominate
    them. Of alternatives with the same effect and cost, the first is
    efficient.

    Args:
        frame (pandas.DataFrame): The alternatives.
        effect (str): The column of the effect (larger is better).
        cost (str): The column of the cost.

    Returns:
        pandas.Series: whether each row is efficient (boolean, with the
            frame's index)
    """
    effects = frame[effect].to_numpy(dtype=float)
    costs = frame[cost].to_numpy(dtype=float)
    valid = np.flatnonzero(~(np.isnan(effects) | np.isnan(costs)))
    # by cost, then most effective first, keeping each that is more
    # effective than every cheaper one
    order = valid[np.lexsort((-effects[valid], costs[valid]))]
    front: list[int] = []
    for row in order:
        if front and effects[row] <= effects[front[-1]]:
            continue
        # drop the last of the frontier while it lies below the line from
        # the one before it to this one (beyond the rounding of the products)
        while len(front) >= 2:
            a, b = front[-2], front[-1]
            rise = (costs[b] - costs[a]) * (effects[row] - effects[a])
            run = (effects[b] - effects[a]) * (costs[row] - costs[a])
            if rise - run > _COLLINEAR * (abs(rise) + abs(run)):
                front.pop()
            else:
                break
        front.append(row)
    efficient = np.zeros(len(frame), dtype=bool)
    efficient[front] = True
    return pd.Series(efficient, index=frame.index, name="efficient")
