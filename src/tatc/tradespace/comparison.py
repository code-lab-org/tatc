"""
Comparisons of designs by the replicates of a metric: the probability that
the metric of one design exceeds that of another in the same replicate, for
every pair of designs (such as the probability that one design costs more
than another); the value of flexibility of designs against a baseline, from
the differences of paired records (`value_of_flexibility`); and the target
curves of designs, the distributions of a metric (`target_curves`).

With common random numbers (see `Design.realize`), designs share the draws
of their uncertain parameters in each replicate, so that their metrics are
correlated by what they share (such as the growth of the cost of a
component that both carry, see `CostModel.draw`): the order of two designs
may then be settled although the metric of each spreads over the replicates
by more than they differ, as the noise that they share cancels in their
difference. Comparisons of the spreads of designs (such as their quantiles)
cannot see this, and judge the order of such designs unsettled.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Sequence
from typing import Any

import numpy as np
import pandas as pd

from .space import Design, _keys_of
from .tables import attributed_records, feasible_records, groups, matrices, names


def _measured(
    results: pd.DataFrame, metric: str, columns: Sequence[str]
) -> pd.DataFrame:
    """
    Gets the feasible records of results that give a metric, checking that
    they have the metric and other columns.
    """
    missing = [c for c in ("design", metric, *columns) if c not in results.columns]
    if missing:
        raise ValueError(f"the records lack the columns {missing}")
    records = feasible_records(results)[0]
    return records[records[metric].notna()]


def _keys(records: pd.DataFrame, designs: Any) -> list[str]:
    """Gets the keys of designs, or (if `None`) of those of records."""
    if designs is None:
        return list(dict.fromkeys(records["design"]))
    return _keys_of(designs)


def exceedance(
    results: pd.DataFrame,
    metric: str,
    designs: Iterable[Design | str] | pd.DataFrame | None = None,
    *,
    by: Sequence[str] | str = (),
) -> pd.DataFrame:
    """
    Estimates the probability that a metric of each design exceeds that of
    each other design (and of itself) in the same replicate, from the
    replicates in which both are feasible: the share of these replicates in
    which it is greater, counting ties as half, so that the probabilities of
    a pair and of its reverse add to 1 (and that of a design with itself is
    0.5). A probability near 0 or 1 is an order of the pair that the
    replicates settle, and one near 0.5 an order that they do not::

        results = study.run(designs)
        compared = exceedance(results, "cost")
        plot_exceedance(compared)

    With common random numbers (see `Design.realize`), the replicates of
    designs share the draws of their uncertain parameters, and the
    probability is that of the order of the designs given what they share
    (such as the growth of the cost of a component that both carry, see
    `CostModel.draw`). Without them, the draws are independent, and the
    probability is that of the order of independent outcomes of the designs.

    Args:
        results (pandas.DataFrame): The results of a study (see
            `Study.run`), with a record per replicate of each design (and
            group of `by`). Infeasible results, and those whose metric is
            missing (`NaN`), are ignored.
        metric (str): The metric.
        designs (Iterable[Design | str] | pandas.DataFrame | None): The
            designs (or their keys, or a data frame of them, such as a
            summary), in order, or `None` for every design of the results
            (of each group), by the mean of the metric (least first, and
            those without a feasible result last).
        by (Sequence[str] | str): The columns of groups of the results (such
            as `scenario`) in which designs are compared separately.

    Returns:
        pandas.DataFrame: a row per ordered pair of designs (and group), in
            the order of the designs: the `design` and the `other`, the
            columns of the group, the mean difference of the metric (the
            design's less the other's, `<metric> difference`), the
            probability that the design's metric exceeds the other's
            (`exceedance`), and the number of replicates in which both are
            feasible (`shared_replicates`)

    Raises:
        ValueError: if the results lack the metric or a design, or have
            several records of a design in a replicate (of a group).
    """
    by = tuple(names(by))
    if metric not in results.columns:
        raise ValueError(f"no metric {metric!r} in the results")
    keys = None if designs is None else _keys_of(designs)
    if keys is not None:
        present = set(results["design"])
        missing = [key for key in keys if key not in present]
        if missing:
            raise ValueError(f"no results of designs {missing[:5]}")
    frames = []
    # the infeasible records without a group are of every group
    ungrouped = np.zeros(len(results), dtype=bool)
    if by and "feasible" in results.columns and set(by) <= set(results.columns):
        ungrouped = results[list(by)].isna().any(axis=1).to_numpy(copy=True)
        ungrouped &= ~results["feasible"].to_numpy(dtype=bool)
    grouped, others = results[~ungrouped], results[ungrouped]
    for group_key, positions in groups(grouped, by):
        group = grouped.iloc[positions]
        if len(others) > 0:
            group = pd.concat([group, attributed_records(others, by, group_key)])
        index = pd.Index(group["design"].unique() if keys is None else keys)
        if index.empty:
            continue
        group = feasible_records(group)[0]
        values = matrices(
            group, [metric], index, hint="give the columns that separate them as `by`"
        )[2][metric]
        valid = ~np.isnan(values)
        if keys is None:
            # by the mean of the metric, designs without feasible results last
            with np.errstate(invalid="ignore", divide="ignore"):
                means = np.where(valid, values, 0.0).sum(axis=1) / valid.sum(axis=1)
            order = np.argsort(means, kind="stable")
            index, values, valid = index[order], values[order], valid[order]
        parts: dict[str, list[np.ndarray]] = {
            "design": [],
            "other": [],
            "difference": [],
            "exceedance": [],
            "shared_replicates": [],
        }
        for i, design in enumerate(index):
            both = valid[i] & valid
            counts = both.sum(axis=1)
            greater = (both & (values[i] > values)).sum(axis=1)
            ties = (both & (values[i] == values)).sum(axis=1)
            with np.errstate(invalid="ignore", divide="ignore"):
                difference = np.where(both, values[i] - values, 0.0)
                parts["difference"].append(difference.sum(axis=1) / counts)
                parts["exceedance"].append((greater + 0.5 * ties) / counts)
            parts["design"].append(np.full(len(index), design, dtype=object))
            parts["other"].append(np.asarray(index, dtype=object))
            parts["shared_replicates"].append(counts)
        frame = pd.DataFrame(
            {
                "design": np.concatenate(parts["design"]),
                "other": np.concatenate(parts["other"]),
                **dict(zip(by, group_key)),
                f"{metric} difference": np.concatenate(parts["difference"]),
                "exceedance": np.concatenate(parts["exceedance"]),
                "shared_replicates": np.concatenate(parts["shared_replicates"]),
            }
        )
        frames.append(frame)
    if not frames:
        return pd.DataFrame(
            columns=[
                "design",
                "other",
                *by,
                f"{metric} difference",
                "exceedance",
                "shared_replicates",
            ]
        )
    return pd.concat(frames, ignore_index=True)


def value_of_flexibility(
    results: pd.DataFrame,
    metric: str,
    baseline: Design | str,
    designs: Iterable[Design | str] | pd.DataFrame | None = None,
    *,
    sense: str = "min",
    relative: bool = True,
    pair_on: Sequence[str] | str = "replicate",
    by: Sequence[str] | str = (),
) -> pd.DataFrame:
    """
    Estimates the value of flexibility of designs (such as staged
    deployments) against a baseline (such as a traditional deployment):
    the mean improvement of a metric over the baseline, from the records
    that pair them (the same replicate, or scenario, see `pair_on`), as a
    share of the baseline's mean (`relative`, such as the share of the
    expected life-cycle cost that a staged deployment saves) or in its
    units, with its standard error from the paired differences (by the
    delta method, of a share), much smaller than those of the two means
    where the pairs share their uncertainty (such as the same paths of
    demand, with common random numbers)::

        rows = pd.concat(
            economics.scenarios(d).assign(design=key) for key, d in deployments.items()
        )
        value_of_flexibility(rows.reset_index(), "cost present", "rigid", pair_on="scenario")

    Args:
        results (pandas.DataFrame): The records: a `design` (key) and the
            columns of `pair_on` and `by`. Infeasible records (whose
            `feasible` is false, if given), and those whose metric is
            missing, are left out.
        metric (str): The metric.
        baseline (Design | str): The baseline (or its key).
        designs (Iterable[Design | str] | pandas.DataFrame | None): The
            designs, or `None` for every design of the records.
        sense (str): `"min"` if less of the metric is better (such as a
            cost), `"max"` if more is (such as a net present value).
        relative (bool): Whether the value is a share of the baseline's
            mean (of its magnitude) or in the units of the metric.
        pair_on (Sequence[str] | str): The columns that pair records.
        by (Sequence[str] | str): The columns of groups of the records (such
            as `scenario` of a study) compared separately.

    Returns:
        pandas.DataFrame: a row per design (and group): its `design`, the
            mean of its metric and of the baseline's (`baseline`) over
            their pairs, the `value of flexibility` (`NaN` if relative to
            a mean of zero), its standard error (`value of flexibility se`),
            and the number of `pairs`

    Raises:
        ValueError: if the records lack the metric or a column, the sense is
            unknown, the baseline has no records, no column pairs the
            records, or a design has several records in a pair.
    """
    if sense not in ("min", "max"):
        raise ValueError('sense must be "min" or "max"')
    pair_on, by = tuple(names(pair_on)), tuple(names(by))
    columns = [*by, *pair_on]
    if not columns:
        raise ValueError("pair_on needs a column that pairs the records")
    records = _measured(results, metric, columns)
    base = _keys_of([baseline])[0]
    reference = records[records["design"] == base][[*columns, metric]]
    if reference.empty:
        raise ValueError(f"no records of the baseline {base!r}")
    if reference.duplicated(columns).any():
        raise ValueError(f"several records of the baseline in a pair of {columns}")
    reference = reference.rename(columns={metric: "baseline"})
    rows = []
    for key in _keys(records, designs):
        own = records[records["design"] == key][[*columns, metric]]
        if own.duplicated(columns).any():
            raise ValueError(
                f"several records of design {key!r} in a pair of {columns}"
            )
        paired = own.merge(reference, on=columns)
        for group_key, positions in groups(paired, by):
            group = paired.iloc[positions]
            values = group[metric].to_numpy(dtype=float)
            references = group["baseline"].to_numpy(dtype=float)
            value, error = _improvement(values, references, sense, relative)
            rows.append(
                {
                    "design": key,
                    **dict(zip(by, group_key)),
                    metric: values.mean() if len(values) else math.nan,
                    "baseline": references.mean() if len(values) else math.nan,
                    "value of flexibility": value,
                    "value of flexibility se": error,
                    "pairs": len(values),
                }
            )
    return pd.DataFrame(rows)


def _improvement(
    values: np.ndarray, references: np.ndarray, sense: str, relative: bool
) -> tuple[float, float]:
    """
    Computes the mean improvement of values over the references they are
    paired with, and its standard error (see `value_of_flexibility`).
    """
    count = len(values)
    if count == 0:
        return math.nan, math.nan
    gain = references - values if sense == "min" else values - references
    value = float(gain.mean())
    if relative:
        mean = float(references.mean())
        if mean == 0:
            return math.nan, math.nan
        # the share, linear in the means of the gain and of the references
        gain = (gain - value / mean * references) / abs(mean)
        value /= abs(mean)
    if count == 1:
        return value, math.nan
    return value, float(np.std(gain, ddof=1) / math.sqrt(count))


def target_curves(
    results: pd.DataFrame,
    metric: str,
    designs: Iterable[Design | str] | pd.DataFrame | None = None,
    *,
    by: Sequence[str] | str = (),
) -> pd.DataFrame:
    """
    Gets the target curves of designs (the cumulative distributions of a
    metric over their records, such as the net present value or life-cycle
    cost over the scenarios of demand), as in analyses of flexibility in
    engineering design: the probability that the metric is at most each of
    its values, from which follow its values at risk and at gain (its low
    and high quantiles) and the probability of meeting a target.

    Args:
        results (pandas.DataFrame): The records: a `design` (key), the metric,
            and the columns of `by`. Infeasible records and missing values
            are left out.
        metric (str): The metric.
        designs (Iterable[Design | str] | pandas.DataFrame | None): The
            designs, or `None` for every design of the records.
        by (Sequence[str] | str): The columns of groups of the records.

    Returns:
        pandas.DataFrame: a row per record of each design (and group), in
            increasing order of the metric: the `design`, the columns of the
            group, the metric, and the `probability` that it is at most its
            value

    Raises:
        ValueError: if the records lack the metric or a column.
    """
    by = tuple(names(by))
    records = _measured(results, metric, by)
    frames = []
    for key in _keys(records, designs):
        own = records[records["design"] == key]
        for group_key, positions in groups(own, by):
            values = np.sort(own[metric].to_numpy(dtype=float)[positions])
            frames.append(
                pd.DataFrame(
                    {
                        "design": key,
                        **dict(zip(by, group_key)),
                        metric: values,
                        "probability": np.arange(1, len(values) + 1) / len(values),
                    }
                )
            )
    if not frames:
        return pd.DataFrame(columns=["design", *by, metric, "probability"])
    return pd.concat(frames, ignore_index=True)
