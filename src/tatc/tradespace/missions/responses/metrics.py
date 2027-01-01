"""
Metrics of the responses of observations to events, for trade studies of
observations (see `ObservationStudy`): the statistics of the waits from an
event's onset to the next observation of its place, over the targets of a
replicate, optionally within a budget of captures.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
from collections.abc import Sequence
from datetime import datetime, timedelta
from typing import Literal

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point

from ....analysis.response import compute_response_statistics, select_captures

_STATISTICS = ("mean", "median", "max")

_NOWHERE = gpd.GeoSeries([Point(0, 0)], crs="EPSG:4326")
"""A target, for the statistics of one without observations."""


def _in_hours(statistics: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    """
    Gets columns of response statistics, with their waits in hours.
    """
    return pd.DataFrame(
        {
            column: (
                statistics[column].dt.total_seconds() / 3600
                if pd.api.types.is_timedelta64_dtype(statistics[column])
                else statistics[column].astype(float)
            )
            for column in columns
        }
    )


@dataclasses.dataclass(frozen=True, eq=False)
class ResponseMetrics:  # pylint: disable=too-many-instance-attributes
    """
    The metrics of the responses of observations to events, as a function of
    observations (the `metrics` of an `ObservationStudy`, or a part of
    them): the statistics of the waits from an event's onset to the next
    observation of its place (or the delivery of its data), whose onsets are
    equally likely at any time of a period or follow a density of onsets
    (see `tatc.analysis.compute_response_statistics` and
    `tatc.analysis.estimate_onset_density`), computed exactly for each
    target and summarized over the targets::

        metrics = ResponseMetrics(START, END, targets=100)
        study = ObservationStudy(space, build, observations, metrics)

    With a budget of `captures`, each target's observations are those that
    `tatc.analysis.select_captures` selects (such as the images a
    satellite's energy allows), to minimize the mean response to their
    observation (not to the delivery of their data, even if `delivered`),
    counting the onsets after the last capture as answered at the end of
    the period (`answer_at_end`, by default with captures); an observed
    target without captures in the period counts as one not observed.

    Observations may succeed only by chance (`probability_column`, such as
    that their places are clear of clouds, from
    `tatc.analysis.sample_climatology` in the study's analysis of
    observations), each independently of the others, so that the waits are
    for the first successful observation (see
    `tatc.analysis.compute_response_statistics`). Captures are selected
    without regard to the chances, as by a schedule without forecasts.

    The metrics are the share of onsets answered (`responded`, from 0 to 1,
    the mean of the targets'), the mean, quantiles, and longest waits
    (`response`, `response p50`, ..., and `max_response`, hours), each a
    statistic of the targets' (their mean, by default), and, with a
    deadline, the share of onsets answered within it (`within_deadline`,
    the mean of the targets'), with names after a `prefix`, if any. The
    waits of a target without answered onsets are not counted in the
    statistics of waits (with `answer_at_end`, every onset is answered).

    Args:
        start (datetime.datetime): The start of the period of onsets.
        end (datetime.datetime): The end of the period of onsets.
        targets (int | None): The number of targets of each replicate, of
            which those not observed answer no onsets (or, with
            `answer_at_end`, answer all at the end), or `None` (default) for
            those observed only, which favors designs that observe few
            targets.
        captures (int | None): The most observations of each target to
            capture (see `tatc.analysis.select_captures`), or `None`
            (default) for every observation.
        onset_density (pandas.Series | None): The relative rates of onsets,
            indexed by the times from which they hold (see
            `tatc.analysis.compute_response_statistics`), or `None`
            (default) for onsets equally likely at any time.
        quantiles (Sequence[float]): The quantiles of the waits (from 0 to
            1), each in a metric named by its percentage.
        deadline (datetime.timedelta | None): A deadline, for the share of
            onsets answered within it, or `None`.
        delivered (bool): `True` for the waits for the delivery of data (of
            observations with `downlinked` times, as those of an
            architecture with ground stations or relays).
        probability_column (str | None): The column of the chance (from 0 to
            1) that each observation succeeds, or `None` (default) for
            observations that all succeed.
        answer_at_end (bool | None): `True` to answer onsets after a
            target's last observation at the end of the period, as
            `select_captures` counts them, `False` to leave them unanswered,
            or `None` (default) for `True` with `captures` and `False`
            without.
        statistic (str): The statistic of the targets' waits: `"mean"`
            (default), `"median"`, or `"max"`.
        prefix (str): A prefix of the names of the metrics (such as `"fire "`
            for several metrics of responses in one study).

    Raises:
        ValueError: If the period is empty or its times are not
            timezone-aware, the targets or captures are not non-negative
            integers, the statistic is not one of those above, a quantile
            is not from 0 to 1 or is repeated, or the density of onsets is
            invalid.
    """

    start: datetime
    end: datetime
    targets: int | None = None
    captures: int | None = None
    onset_density: pd.Series | None = None
    quantiles: Sequence[float] = (0.5, 0.9)
    deadline: timedelta | None = None
    delivered: bool = False
    probability_column: str | None = None
    answer_at_end: bool | None = None
    statistic: Literal["mean", "median", "max"] = "mean"
    prefix: str = ""
    _unobserved_row: pd.DataFrame | None = dataclasses.field(
        default=None, init=False, repr=False, metadata={"fingerprint": False}
    )

    def __post_init__(self):
        for name in ("targets", "captures"):
            value = getattr(self, name)
            if value is not None and (
                isinstance(value, bool)
                or not isinstance(value, (int, np.integer))
                or value < 0
            ):
                raise ValueError(
                    f"the {name} must be a non-negative integer, not {value!r}"
                )
        if self.statistic not in _STATISTICS:
            raise ValueError(
                f"the statistic must be one of {list(_STATISTICS)}, not {self.statistic!r}"
            )
        object.__setattr__(self, "quantiles", tuple(float(q) for q in self.quantiles))
        if self.answer_at_end is None:
            object.__setattr__(self, "answer_at_end", self.captures is not None)
        # the statistics of a target not observed, which also checks the
        # period, quantiles, and density of onsets
        object.__setattr__(
            self,
            "_unobserved_row",
            self._statistics(self._unobserved(), targets=_NOWHERE),
        )

    def _quantile_names(self) -> list[str]:
        """The names of the columns of the quantiles of the waits."""
        return [f"response p{100 * q:g}" for q in self.quantiles]

    def _columns(self) -> list[str]:
        """The names of the columns of the metrics (without the prefix)."""
        columns = ["responded", "response", *self._quantile_names(), "max_response"]
        return columns + ([] if self.deadline is None else ["within_deadline"])

    def _unobserved(self) -> gpd.GeoDataFrame:
        """Observations of no targets."""
        columns = {
            "target_hash": pd.Series(dtype=str),
            "epoch": pd.Series(dtype="datetime64[ns, UTC]"),
        }
        if self.probability_column is not None:
            columns[self.probability_column] = pd.Series(dtype=float)
        return gpd.GeoDataFrame(columns, geometry=gpd.GeoSeries([], crs="EPSG:4326"))

    def _statistics(
        self, observations: pd.DataFrame, targets: gpd.GeoSeries | None = None
    ) -> pd.DataFrame:
        """The response statistics of the targets (waits in hours)."""
        statistics = compute_response_statistics(
            observations,
            pd.Timestamp(self.start),
            pd.Timestamp(self.end),
            quantiles=self.quantiles,
            deadline=self.deadline,
            delivered=self.delivered,
            onset_density=self.onset_density,
            answer_at_end=self.answer_at_end,
            probability_column=self.probability_column,
            targets=targets,
        )
        return _in_hours(statistics, self._columns())

    def _reduce(self, values: np.ndarray) -> float:
        """The statistic of the targets' waits (of those answered)."""
        values = values[np.isfinite(values)]
        if len(values) == 0:
            return float("nan")
        return float(getattr(np, self.statistic)(values))

    def __call__(self, observations: pd.DataFrame) -> dict[str, float]:
        """
        The metrics of the responses of the observations.

        Args:
            observations (pandas.DataFrame): The observations, with the
                `target_hash` and time of each (and their `downlinked`
                times, if `delivered`, and their chances of success, with a
                `probability_column`).

        Returns:
            dict[str, float]: the metrics

        Raises:
            ValueError: If more targets are observed than `targets`.
        """
        start, end = pd.Timestamp(self.start), pd.Timestamp(self.end)
        names = self._quantile_names()
        columns = self._columns()
        observed = int(observations["target_hash"].nunique())
        if self.captures is not None and len(observations) > 0:
            observations = select_captures(
                observations,
                start,
                end,
                self.captures,
                onset_density=self.onset_density,
            )
        frame = (
            self._statistics(observations)
            if len(observations) > 0
            else pd.DataFrame(columns=columns, dtype=float)
        )
        count = observed if self.targets is None else self.targets
        if count < observed:
            raise ValueError(
                f"{observed} targets are observed, more than the {count} targets"
            )
        if count > len(frame):
            # the targets not observed (or without captures in the period)
            row = self._unobserved_row
            unobserved = row.loc[row.index.repeat(count - len(frame))]
            frame = (
                unobserved
                if len(frame) == 0
                else pd.concat([frame, unobserved], ignore_index=True)
            )
        if count == 0:
            return {f"{self.prefix}{column}": float("nan") for column in columns}
        metrics = {
            "responded": float(frame["responded"].mean()),
            **{
                column: self._reduce(frame[column].to_numpy(dtype=float))
                for column in ["response", *names, "max_response"]
            },
        }
        if self.deadline is not None:
            metrics["within_deadline"] = float(frame["within_deadline"].mean())
        return {f"{self.prefix}{name}": value for name, value in metrics.items()}
