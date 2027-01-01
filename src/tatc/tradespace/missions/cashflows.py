"""
Cash flows of missions: the income of a mission (its revenue, and payments
and transfers between its owner and others, such as the fees and cost
shares of a federation), with its costs (see `CostModel`), dated over the
mission and discounted to its net present value (`Economics`), in one
scenario or in every scenario of the uncertain processes that it follows
(see `tatc.tradespace.processes`) at once.

Income is a rate a year over the periods of a mission (`Revenue`), as a
function of what operates in each (see `Periods`: the satellites operating,
by plane, the capability of those satellites, and the values of uncertain
processes then), such as a price times the demand served by the capacity in
orbit; or a lump sum (`Payment`). Either may start or stop at an event
(see `Threshold`), such as a fee paid while a partner collaborates and a
share of costs repaid when it defects::

    served = Revenue(lambda p: PRICE * np.minimum(p.value(demand), capacity(p)), step=demand)
    fee = Revenue(-12 * FEE, name="fee", until=Threshold(partner, ">=", 1))
    economics = Economics(COST_MODEL, income=[served, fee])
    economics.estimate(deployment).metrics()  # npv, income present, fee present, cost present, ...
    economics.scenarios(deployment)  # a row per scenario

Rates are functions of arrays (with numpy), a row per period and a column
per scenario (see `Periods`), so that the income of every scenario of a
deployment is computed at once.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from typing import Any

import numpy as np
import pandas as pd

from ...schemas import Satellite
from .cost import CostEstimate, CostModel, Growth, _spread
from .deployment import Deployment
from .histories import summarize_scenarios
from .mission import MissionHistory, _operates, _position_names
from ..processes import _TOLERANCE, Paths, Threshold
from ..statistics import Statistic

RESERVED = ("npv", "income", "cost")
"""Names that items of income may not have (of metrics of cash flows)."""


class Periods:
    """
    The periods of a mission in which constant sets of satellites operate
    (split at the times of a grid, such as of an uncertain process), as the
    rates of `Revenue` and of `integrate` read them: arrays with a row per
    period, which broadcast against the values of uncertain processes in
    the scenarios of the mission (a column per scenario, see `value`).
    """

    def __init__(
        self,
        history: MissionHistory,
        bounds: np.ndarray,
        counts: np.ndarray,
        scenarios: np.ndarray | None,
    ):
        self.history = history
        """MissionHistory: The history of the mission."""
        self._bounds, self._counts = bounds, counts
        self.scenarios = scenarios
        """numpy.ndarray | None: The scenarios (the columns of values), or
        `None` for the only one."""

    def __len__(self) -> int:
        return len(self._bounds) - 1

    @property
    def start(self) -> np.ndarray:
        """numpy.ndarray: The start of each period (years from the start of
        development), a column."""
        return self._bounds[:-1, None]

    @property
    def end(self) -> np.ndarray:
        """numpy.ndarray: The end of each period, a column."""
        return self._bounds[1:, None]

    @property
    def duration(self) -> np.ndarray:
        """numpy.ndarray: The duration of each period (years), a column."""
        return self.end - self.start

    @property
    def since_launch(self) -> np.ndarray:
        """numpy.ndarray: The start of each period after the first launch
        (years, as the times of uncertain processes), a column."""
        return self.start - self.history.begin

    @property
    def by_plane(self) -> np.ndarray:
        """numpy.ndarray: The satellites operating in each plane (a column
        per plane of the deployment) in each period."""
        return self._counts

    @property
    def operating(self) -> np.ndarray:
        """numpy.ndarray: The satellites operating in each period, a
        column."""
        return self._counts.sum(axis=1, keepdims=True)

    def plane(self, index: int) -> np.ndarray:
        """
        Gets the satellites operating in a plane in each period.

        Args:
            index (int): The plane (its index, in the order of the layouts'
                planes).

        Returns:
            numpy.ndarray: the number in each period, a column
        """
        return self._counts[:, [index]]

    def value(self, paths: Paths) -> np.ndarray:
        """
        Gets the value of an uncertain process at the start of each period,
        in each scenario (see `Paths.at`).

        Args:
            paths (Paths): The sample paths of the process.

        Returns:
            numpy.ndarray: a row per period and a column per scenario
        """
        scenarios = [paths.scenario(None)] if self.scenarios is None else self.scenarios
        columns = paths.index(self._bounds[:-1] - self.history.begin)
        return paths.values[np.ix_(np.asarray(scenarios), columns)].T

    @cached_property
    def positions(self) -> list[tuple[tuple[int, int], ...]]:
        """list: The positions (plane and position in the plane) of the
        satellites operating in each period."""
        positions = list(self.history.operating)
        return [
            tuple(positions[column] for column in np.flatnonzero(row))
            for row in _operates(self.history.operating, positions, self._bounds)
        ]

    def satellites(
        self, satellites: Sequence[Satellite | str]
    ) -> list[tuple[str, ...]]:
        """
        Gets the names of the satellites operating in each period, as the
        phases of the mission name them (see `MissionHistory.phases`), such
        as for a rate that is a function of the satellites in orbit::

            Revenue(lambda p: [[value(names)] for names in p.satellites(members)])

        Args:
            satellites (Sequence[Satellite | str]): The satellites (or their
                names), in the order of the planes.

        Returns:
            list[tuple[str, ...]]: the names in each period, in the order of
                the satellites
        """
        named = _position_names(self.history.planes, satellites)
        return [
            tuple(name for position, name in named.items() if position in operating)
            for operating in map(set, self.positions)
        ]

    def metric(self, name: str) -> np.ndarray:
        """
        Gets a metric of the capability of the satellites operating in each
        period (see `Decision.capability`), such as their latency, from the
        capability of the deployment (see `Deployment.capability`, which the
        evaluations of an `ObservationStudy` with a `MissionPlan` give).

        Args:
            name (str): The metric.

        Returns:
            numpy.ndarray: its value in each period, a column

        Raises:
            ValueError: if the deployment has no capability.
        """
        capability = self.history.deployment.capability
        if capability is None:
            raise ValueError(
                "metrics of the satellites of periods need a deployment with "
                + "a capability (see Deployment.capability)"
            )
        history = self.history
        middles = (self._bounds[:-1] + self._bounds[1:]) / 2
        return np.array(
            [
                [
                    # pylint: disable-next=protected-access
                    capability._at(
                        history.planes,
                        positions,
                        float(middle) - history.begin,
                        history.in_transfer(float(middle)),
                        history.shifted(float(middle)),
                        history.impaired(float(middle)),
                    )[name]
                ]
                for positions, middle in zip(self.positions, middles)
            ],
            dtype=float,
        )


def _periods(
    history: MissionHistory,
    grid: Iterable[float] = (),
    scenarios: np.ndarray | None = None,
) -> Periods:
    """
    Gets the periods of a mission (from its beginning to its end): between
    the changes of the satellites operating, the arrivals of those that operate
    on the way to their places (see `MissionHistory.transfers`), those of the
    satellites that move after others fail (see `MissionHistory.respaced`), the
    failures of their instruments (see `MissionHistory.impairments`), the
    times of a grid (years after the first launch), and those of the windows of the
    capability of its satellites, if several (see `MissionWindows`).
    """
    begin, end = history.begin, history.end
    capability = history.deployment.capability
    windows = None if capability is None else capability.windows
    plane_ids, starts, stops = [], [], []
    for (plane, _), spans in history.operating.items():
        for a, b in spans:
            plane_ids.append(plane)
            starts.append(a)
            stops.append(b)
    times = np.concatenate(
        [
            [begin, end],
            np.asarray(starts, dtype=float),
            np.asarray(stops, dtype=float),
            np.asarray([item.end for item in history.transfers], dtype=float),
            np.asarray([item.time for item in history.respaced], dtype=float),
            np.asarray([item.end for item in history.respaced], dtype=float),
            np.asarray([item.time for item in history.impairments], dtype=float),
            np.asarray([item.end for item in history.impairments], dtype=float),
            begin + np.asarray(list(grid), dtype=float),
            begin + (np.empty(0) if windows is None else windows.bounds),
        ]
    )
    times = np.unique(times[(times >= begin) & (times <= end)])
    keep = np.concatenate([[True], np.diff(times) > 1e-12])
    keep[-1] = True
    bounds = times[keep]
    if len(bounds) > 1 and bounds[-1] - bounds[-2] <= 1e-12:
        bounds = np.delete(bounds, -2)
    middles = (bounds[:-1] + bounds[1:]) / 2
    counts = np.zeros((len(middles) + 1, len(history.planes)))
    if plane_ids:
        planes = np.asarray(plane_ids)
        for edges, change in ((np.asarray(starts), 1.0), (np.asarray(stops), -1.0)):
            # each change applies to the periods whose middles are at or after it
            np.add.at(counts, (np.searchsorted(middles, edges, "left"), planes), change)
    counts = np.cumsum(counts, axis=0)[:-1]
    return Periods(history, bounds, counts, scenarios)


def _grid(step: float | Paths | None, years: float) -> np.ndarray:
    """The times of a grid of periods (years after the first launch)."""
    if step is None:
        return np.empty(0)
    if isinstance(step, Paths):
        return step.grid
    if not step > 0:
        raise ValueError("the step of periods must be positive")
    return np.arange(1, int(math.floor(years / step + _TOLERANCE)) + 1) * step


def _event_times(event: float | Threshold | None, scenarios: Any, default: float):
    """The time of an event (years after the first launch) in each scenario."""
    if event is None:
        return default
    if isinstance(event, Threshold):
        if scenarios is None:
            return event.first(event.paths.scenario(None))
        return event.first(scenarios)
    return float(event)


def _broadcast(value: Any, shape: tuple[int, int], name: str) -> np.ndarray:
    """A rate or amount broadcast to the periods and scenarios."""
    array = np.asarray(value, dtype=float)
    try:
        return np.broadcast_to(array, shape)
    except ValueError as error:
        raise ValueError(
            f"the rate of {name!r} has shape {array.shape}, which does not "
            + f"broadcast to {shape} (periods, scenarios)"
        ) from error


@dataclass(frozen=True)
class Revenue:
    """
    Income at a rate a year over a mission (from its first launch to its
    end), such as the revenue of a service, or a payment over time (such as
    a fee, a negative rate): a value, or a function of the periods of the
    mission (see `Periods`) that gives the rate in each (and in each
    scenario of the uncertain processes it reads), with numpy::

        Revenue(lambda p: PRICE * np.minimum(p.value(demand), capacity(p)), step=demand)
        Revenue(lambda p: MAX_REVENUE * np.exp(-p.metric("latency") / DECAY))
        Revenue(-12 * FEE, name="fee", until=Threshold(partner, ">=", 1))

    The periods are those in which constant sets of satellites operate,
    split at a `step` (years, or the times of the grid of uncertain paths)
    for rates that change within them (such as with the demand of a
    process). The income starts `after` a time (years after the first
    launch) or event (see `Threshold.first`), and stops `until` one, such as
    the defection of a partner, at which the periods are also split.

    The rate is given in amounts of the present, which grow at an
    `escalation_rate` (as of costs, see `CostModel`) to those received; 0
    for constant-year amounts, as of a price that does not follow inflation.

    Args:
        rate (float | Callable[[Periods], Any]): The rate (amounts a year,
            positive received and negative paid).
        name (str): The name of the income (of its metrics, see
            `CashFlows.metrics`).
        step (float | Paths | None): The step of the periods, if split.
        after (float | Threshold | None): When the income starts, or `None`
            for the first launch.
        until (float | Threshold | None): When it stops, or `None` for the
            end of the mission.
        escalation_rate (float): The annual escalation of the rate.
    """

    rate: float | Callable[[Periods], Any]
    name: str = "revenue"
    step: float | Paths | None = None
    after: float | Threshold | None = None
    until: float | Threshold | None = None
    escalation_rate: float = 0.0


def _split_times(item: Revenue, years: float) -> np.ndarray:
    """The times at which the periods of an income are split (years after
    the first launch): of its step, and of its events."""
    parts = [_grid(item.step, years)]
    for event in (item.after, item.until):
        if isinstance(event, Threshold):
            parts.append(event.paths.grid)
        elif event is not None:
            parts.append([float(event)])
    return np.concatenate(parts)


@dataclass(frozen=True)
class Payment:
    """
    A payment received (positive) or paid (negative) at a time, such as a
    share of the costs of a partner, or a penalty: at a time (years after
    the first launch, negative before it) or at an event (the first time a
    condition holds, see `Threshold.first`, not paid if it never does),
    if before the end of the mission. The amount is a value, or a function
    of the history of the mission (such as a share of its costs), given in
    amounts of the present that grow at an `escalation_rate`.

    Args:
        amount (float | Callable[[MissionHistory], float]): The amount.
        at (float | Threshold): When it is paid.
        name (str): The name of the income (of its metrics).
        escalation_rate (float): The annual escalation of the amount.
    """

    amount: float | Callable[[MissionHistory], float]
    at: float | Threshold = 0.0
    name: str = "payment"
    escalation_rate: float = 0.0


Income = Revenue | Payment
"""An item of the income of a mission."""


@dataclass
class CashFlows:
    """
    The cash flows of a mission (see `Economics.estimate`): its income and
    costs, dated, and their present values.
    """

    cost: CostEstimate | None = None
    """CostEstimate | None: The estimate of the costs, if any."""
    flows: list[tuple[float, str, float]] = field(default_factory=list)
    """list: The dated income: the time (years from the start of
    development), name, and amount (positive received, negative paid) of
    each, in amounts when paid."""
    present: dict[str, float] = field(default_factory=dict)
    """dict: The present value of each item of income, by name."""
    cost_present: float = 0.0
    """float: The present value of the costs."""

    @property
    def income_present(self) -> float:
        """float: The present value of the income."""
        return float(sum(self.present.values()))

    @property
    def npv(self) -> float:
        """float: The net present value: of the income less the costs."""
        return self.income_present - self.cost_present

    def annual(self) -> pd.DataFrame:
        """
        Gets the cash flows of each year (from the start of development):
        each item of income, the `income`, the `cost`, and the `net`.

        Returns:
            pandas.DataFrame: a row per year
        """
        names = list(dict.fromkeys(name for _, name, _ in self.flows))
        rows: dict[int, dict[str, float]] = {}
        for time, name, amount in self.flows:
            row = rows.setdefault(int(math.floor(time)), dict.fromkeys(names, 0.0))
            row[name] += amount
        frame = pd.DataFrame.from_dict(rows, orient="index", columns=names)
        frame["income"] = frame.sum(axis=1) if names else 0.0
        cost = (
            self.cost.annual()["total"]
            if self.cost is not None and self.cost.flows
            else pd.Series(dtype=float)
        )
        frame = frame.join(cost.rename("cost"), how="outer").fillna(0.0)
        frame["net"] = frame["income"] - frame["cost"]
        return frame.sort_index().rename_axis("year")

    def metrics(self) -> dict[str, float]:
        """
        Gets the cash flows as metrics of an evaluation (see `Study`): the
        net present value (`npv`), the present value of the income (`income
        present`) and of each item (`<name> present`), and the metrics of
        the costs (see `CostEstimate.metrics`, whose `cost present` is at
        the discount rate of the cash flows).

        Returns:
            dict[str, float]: the metrics
        """
        metrics = {"npv": self.npv, "income present": self.income_present}
        metrics.update(
            {f"{name} present": value for name, value in self.present.items()}
        )
        if self.cost is not None:
            metrics.update(self.cost.metrics())
        metrics["cost present"] = self.cost_present
        return metrics


@dataclass(frozen=True)
class Economics:
    """
    The economics of a mission: its costs (see `CostModel`) and income (see
    `Revenue` and `Payment`), and the discount rate of their net present
    value, for one actor (such as the owner of a system of a federation,
    whose transfers to and from its partners are items of its income).

    Args:
        cost_model (CostModel | None): The costs, or `None` for none.
        income (Sequence[Revenue | Payment]): The items of income.
        discount_rate (float | None): The annual discount rate, or `None`
            for that of the cost model (or 0 without one).
        start (float | None): The years from the present to the start of
            development, or `None` for that of the cost model (or 0).
    """

    cost_model: CostModel | None = None
    income: Sequence[Income] = ()
    discount_rate: float | None = None
    start: float | None = None

    def __post_init__(self):
        object.__setattr__(self, "income", tuple(self.income))
        for item in self.income:
            if not isinstance(item, (Revenue, Payment)):
                raise TypeError(f"income is a Revenue or Payment, not {item!r}")
            if item.name in RESERVED:
                raise ValueError(f"income may not be named {item.name!r}")
            if item.escalation_rate <= -1:
                raise ValueError("escalation_rate must be greater than -1")
        if self.rate <= -1:
            raise ValueError("discount_rate must be greater than -1")

    @property
    def rate(self) -> float:
        """float: The discount rate."""
        if self.discount_rate is not None:
            return float(self.discount_rate)
        return 0.0 if self.cost_model is None else float(self.cost_model.discount_rate)

    @property
    def years(self) -> float:
        """float: The years from the present to the start of development."""
        if self.start is not None:
            return float(self.start)
        return 0.0 if self.cost_model is None else float(self.cost_model.start)

    def discount(self, time: Any) -> Any:
        """
        Gets the factor of the present value of an amount at a time.

        Args:
            time (float | numpy.ndarray): The time (years from the start of
                development).

        Returns:
            float | numpy.ndarray: the factor
        """
        return (1 + self.rate) ** -(self.years + np.asarray(time, dtype=float))

    def scenario_count(self, deployment: Deployment | None = None) -> int:
        """
        Gets the number of scenarios of the uncertain processes of the
        events of the income (see `Threshold`) and of the rules of the
        stages of a deployment, 1 without them (rates may read others, whose
        scenarios `scenarios` is given).

        Args:
            deployment (Deployment | None): The deployment, if any.

        Returns:
            int: the number of scenarios

        Raises:
            ValueError: if they read paths of different numbers of scenarios.
        """
        counts = set()
        for item in self.income:
            events = (
                (item.after, item.until) if isinstance(item, Revenue) else (item.at,)
            )
            counts.update(e.paths.count for e in events if isinstance(e, Threshold))
            if isinstance(item, Revenue) and isinstance(item.step, Paths):
                counts.add(item.step.count)
        if deployment is not None:
            counts.add(deployment.scenario_count())
        counts.discard(1)
        if len(counts) > 1:
            raise ValueError(f"the processes have {sorted(counts)} scenarios")
        return counts.pop() if counts else 1

    def estimate(
        self,
        deployment: Deployment | MissionHistory,
        growth: Growth = 1.0,
        *,
        scenario: int | None = None,
    ) -> CashFlows:
        """
        Estimates the cash flows of a mission: of a deployment's history
        without failures (see `Deployment.planned`, or in a scenario, see
        `Deployment.simulate`) or a simulated mission, in a scenario of the
        uncertain processes that its income reads (or the only one).

        Args:
            deployment (Deployment | MissionHistory): The deployment, or a
                simulated mission.
            growth (float | Mapping): The growth of the costs (see
                `CostModel.estimate`).
            scenario (int | None): The scenario, or `None` for the only one.

        Returns:
            CashFlows: the cash flows
        """
        if isinstance(deployment, Deployment):
            history = (
                deployment.planned()
                if scenario is None
                else deployment.simulate(scenario=scenario)
            )
        else:
            history = deployment
        scenarios = None if scenario is None else np.array([int(scenario)])
        cost, cost_present = self._costs(history, growth)
        flows: list[tuple[float, str, float]] = []
        present: dict[str, float] = {}
        for item in self.income:
            dated, value = self._income(item, history, scenarios)
            flows.extend((time, item.name, float(amount[0])) for time, amount in dated)
            present[item.name] = present.get(item.name, 0.0) + float(value[0])
        flows.sort(key=lambda flow: (flow[0], flow[1]))
        return CashFlows(cost, flows, present, cost_present)

    def scenarios(
        self,
        deployment: Deployment,
        growth: Growth = 1.0,
        *,
        scenarios: int | None = None,
    ) -> pd.DataFrame:
        """
        Estimates the cash flows of a deployment in every scenario of the
        uncertain processes that its stages and income read, at once: the
        history of each scenario (see `Deployment.planned_scenarios`, of
        which scenarios with the same decisions share one, whose costs are
        estimated once) and its income in the scenario.

        Args:
            deployment (Deployment): The deployment.
            growth (float | Mapping): The growth of the costs.
            scenarios (int | None): The number of scenarios, or `None` for
                those of the thresholds of the stages and income (see
                `scenario_count`; give it for rates that read other paths).

        Returns:
            pandas.DataFrame: a row per scenario, with the metrics of its
                cash flows (see `CashFlows.metrics`) and, of a staged
                deployment, the `stages deployed`
        """
        count = self.scenario_count(deployment) if scenarios is None else scenarios
        columns: dict[str, np.ndarray] = {}
        for history, group in _scenario_groups(deployment, count):
            cost, cost_present = self._costs(history, growth)
            row: dict[str, Any] = {"npv": 0.0, "income present": 0.0}
            read = None if count == 1 else group
            for item in self.income:
                _, value = self._income(item, history, read, with_dates=False)
                key = f"{item.name} present"
                row[key] = row.get(key, 0.0) + value
                row["income present"] = row["income present"] + value
            if cost is not None:
                row.update(cost.metrics())
            row["cost present"] = cost_present
            row["npv"] = row["income present"] - cost_present
            if deployment.stages:
                row["stages deployed"] = float(
                    sum(time is not None for time in history.decided)
                )
            for key, value in row.items():
                column = columns.setdefault(key, np.full(count, np.nan))
                column[group] = value
        return pd.DataFrame(columns, index=pd.RangeIndex(count, name="scenario"))

    def summary(
        self,
        deployment: Deployment,
        growth: Growth = 1.0,
        *,
        scenarios: int | None = None,
        statistics: Sequence[Statistic] = (),
    ) -> dict[str, float]:
        """
        Summarizes the cash flows of a deployment over every scenario (see
        `scenarios` and `summarize_scenarios`), as the metrics of an
        evaluation: the mean of each metric (such as the expected `npv`),
        its standard error, and `statistics` over the scenarios (such as the
        value at risk, `Quantile("npv", 0.05)`).

        Args:
            deployment (Deployment): The deployment.
            growth (float | Mapping): The growth of the costs.
            scenarios (int | None): The number of scenarios (see
                `scenarios`).
            statistics (Sequence[Statistic]): Statistics of the metrics over
                the scenarios.

        Returns:
            dict[str, float]: the summary
        """
        rows = self.scenarios(deployment, growth, scenarios=scenarios)
        return summarize_scenarios(rows, statistics=statistics)

    def _costs(
        self, history: MissionHistory, growth: Growth
    ) -> tuple[CostEstimate | None, float]:
        """The cost estimate of a mission and its present value."""
        if self.cost_model is None:
            return None, 0.0
        cost = self.cost_model.estimate(history, growth)
        if not cost.flows:
            return cost, 0.0
        times = np.array([time for time, _, _ in cost.flows])
        amounts = np.array([amount for _, _, amount in cost.flows])
        return cost, float(np.sum(amounts * self.discount(times)))

    def _factor(self, item: Income, time: Any) -> Any:
        """The factor of escalation and discount of an amount at a time."""
        escalated = (1 + item.escalation_rate) ** (
            self.years + np.asarray(time, dtype=float)
        )
        return escalated * self.discount(time)

    def _income(
        self,
        item: Income,
        history: MissionHistory,
        scenarios: np.ndarray | None,
        with_dates: bool = True,
    ) -> tuple[list[tuple[float, np.ndarray]], np.ndarray]:
        """
        The dated amounts of an item of income in a mission (each an array
        over the scenarios, if `with_dates`) and their present value in each
        scenario.
        """
        width = 1 if scenarios is None else len(scenarios)
        if isinstance(item, Payment):
            return self._payment(item, history, scenarios, width)
        begin, end = history.begin, history.end
        periods = _periods(history, _split_times(item, end - begin), scenarios)
        shape = (len(periods), width)
        rate = item.rate(periods) if callable(item.rate) else item.rate
        rate = _broadcast(rate, shape, item.name)
        since = periods.since_launch
        active = since >= _event_times(item.after, scenarios, -np.inf) - _TOLERANCE
        active = active & (
            since < _event_times(item.until, scenarios, np.inf) - _TOLERANCE
        )
        amounts = np.where(active, rate * periods.duration, 0.0)
        starts, ends = periods.start[:, 0], periods.end[:, 0]
        # each period in parts within the years, dated at their middles (as costs)
        factors = self._factor(item, (starts + ends) / 2)
        within = np.floor(starts + 1e-9) + 1 >= ends - 1e-12
        for j in np.flatnonzero(~within):
            factors[j] = sum(
                share * self._factor(item, time)
                for time, share in _spread(1.0, starts[j], ends[j])
            )
        value = (amounts * factors[:, None]).sum(axis=0)
        dated: list[tuple[float, np.ndarray]] = []
        if with_dates:
            for j in np.flatnonzero(np.any(amounts != 0, axis=1)):
                for time, share in _spread(1.0, starts[j], ends[j]):
                    escalation = (1 + item.escalation_rate) ** (self.years + time)
                    dated.append((time, amounts[j] * share * escalation))
        return dated, value

    def _payment(
        self,
        item: Payment,
        history: MissionHistory,
        scenarios: np.ndarray | None,
        width: int,
    ) -> tuple[list[tuple[float, np.ndarray]], np.ndarray]:
        """The dated amounts and present value of a payment."""
        amount = item.amount(history) if callable(item.amount) else item.amount
        times = history.begin + np.broadcast_to(
            np.asarray(_event_times(item.at, scenarios, 0.0), dtype=float), (width,)
        )
        paid = np.isfinite(times) & (times < history.end)
        amounts = np.where(paid, float(amount), 0.0)
        safe = np.where(paid, times, history.begin)
        escalated = amounts * (1 + item.escalation_rate) ** (self.years + safe)
        value = escalated * self.discount(safe)
        dated = []
        for time in np.unique(safe[paid]):
            dated.append((float(time), np.where(safe == time, escalated, 0.0)))
        return dated, value


def _scenario_groups(
    source: Deployment | MissionHistory, count: int
) -> list[tuple[MissionHistory, np.ndarray]]:
    """
    Gets the histories of a deployment (or a history) in a number of
    scenarios and the scenarios of each: the planned history in every
    scenario, if its stages read no processes, and otherwise those of
    `Deployment.planned_scenarios`.
    """
    if count < 1:
        raise ValueError("cash flows need at least one scenario")
    if isinstance(source, MissionHistory):
        return [(source, np.arange(count))]
    staged = source.scenario_count()
    if staged == 1 and all(
        stage.rule is None or isinstance(stage.rule, Threshold)
        for stage in source.stages
    ):
        return [(source.planned(), np.arange(count))]
    if staged not in (1, count):
        raise ValueError(
            f"the stages read {staged} scenarios, and the cash flows {count}"
        )
    histories = source.planned_scenarios(count)
    groups: dict[int, tuple[MissionHistory, list[int]]] = {}
    for k, history in enumerate(histories):
        groups.setdefault(id(history), (history, []))[1].append(k)
    return [(history, np.asarray(ks)) for history, ks in groups.values()]


def integrate(
    source: Deployment | MissionHistory,
    rates: Mapping[str, float | Callable[[Periods], Any]],
    *,
    step: float | Paths | None = None,
    scenarios: int = 1,
) -> pd.DataFrame:
    """
    Integrates rates over a mission (from its first launch to its end), in
    every scenario of the uncertain processes they read: as for income (see
    `Revenue`), each a value or a function of the periods of the mission
    (see `Periods`), such as the demand of a process and the demand that the
    capacity in orbit does not serve, whose ratio is the share of demand
    unserved::

        totals = integrate(
            deployment,
            {"demand": lambda p: p.value(demand),
             "unserved": lambda p: np.maximum(p.value(demand) - capacity(p), 0)},
            step=demand,
            scenarios=len(demand),
        )
        unserved = totals.unserved / totals.demand

    Args:
        source (Deployment | MissionHistory): The deployment (its histories
            in the scenarios, see `Deployment.planned_scenarios`), or a
            simulated mission.
        rates (Mapping[str, float | Callable]): The rates, by name.
        step (float | Paths | None): The step of the periods (years, or the
            times of the grid of paths), at which they are split.
        scenarios (int): The number of scenarios.

    Returns:
        pandas.DataFrame: a row per scenario and a column per rate (its
            integral over the mission, the rate times years)
    """
    columns = {name: np.full(scenarios, np.nan) for name in rates}
    for history, group in _scenario_groups(source, scenarios):
        periods = _periods(
            history,
            _grid(step, history.end - history.begin),
            None if scenarios == 1 else group,
        )
        for name, rate in rates.items():
            value = rate(periods) if callable(rate) else rate
            value = _broadcast(value, (len(periods), len(group)), name)
            columns[name][group] = (value * periods.duration).sum(axis=0)
    return pd.DataFrame(columns, index=pd.RangeIndex(scenarios, name="scenario"))
