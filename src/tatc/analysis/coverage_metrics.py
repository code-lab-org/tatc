"""
Methods to compute coverage metrics from observations of points and
regions: the aggregation, reduction, gridding, and summary of observations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import datetime, timedelta

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from ._frames import (
    aggregate_names,
    get_empty_observation_frame,
    get_platform_columns,
    get_platform_kinds,
)
from .._core.results import get_observation_times
from .._core.time import check_time_window, get_elapsed_time
from .._core.warnings import warn
from ._inputs import get_quantile_names
from ._platforms import PLATFORM_COLUMNS
from ._targets import (
    get_naive_utc,
    get_target_keys,
    get_targets,
    grid_means,
    group_overlapping,
    reduce_by_target,
)


def aggregate_observations(observations: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """
    Combines the observations of each target by every satellite (or other
    platform) into its periods of coverage, each with its access (duration)
    and revisit (the time since the previous period).
    Overlapping (including fully nested) observations of the same target
    (the same `target_hash`, see `get_target_keys`), possibly from different
    platforms/instruments, are merged into a single continuous coverage
    period; the platform columns (`satellite`, or, as for the observations
    of `tatc.analysis.footprints.collect_footprint_observations`, `aircraft`,
    `surface_platform`, or `radar_station`) and `instrument` record every
    contributor to that period, comma-separated (each platform column only
    those of its kind, missing if there are none), in order of their kind
    (in the order of the columns) and then of their start time, so that the
    instruments pair with the names of the platform columns in turn (radar
    stations, last, have none), and the geometry is the union of theirs (for a
    region, the part of it observed during the period). `epoch` is reassigned to
    the midpoint of the merged period's `start`/`end` (a representative
    instant), not the mean of the constituent observations' own epochs.
    Per-observation columns that lose their meaning once merged across
    satellites and over a potentially much longer period -- e.g.
    `platform_alt`, `platform_az`, `sat_sunlit`, `solar_alt`, `solar_az`, `solar_time`,
    `glint_angle` -- are
    intentionally dropped, even if present on `observations`.

    Args:
        observations (geopandas.GeoDataFrame): The collected observations.

    Returns:
        geopandas.GeoDataFrame: The data frame with aggregated observations:
            `target_hash`, `geometry`, the platform columns, `instrument`,
            `start`, `epoch`, `end`, `access`, and `revisit` (also when
            empty).

    Example:
        From the observations of `collect_observations`::

            from tatc.analysis import aggregate_observations

            periods = aggregate_observations(observations)
            print(periods[["start", "end", "access", "revisit"]])
    """
    platform_columns = get_platform_columns(observations)
    if observations.empty:
        empty = get_empty_observation_frame(platform_columns)
        empty["access"] = pd.Series([], dtype="timedelta64[ns]")
        empty["revisit"] = pd.Series([], dtype="timedelta64[ns]")
        return empty
    # targets (in sorted order of their keys), with each target's observations
    # sorted by start (stably), for all targets together, grouped by their
    # overlapping periods
    target, _ = pd.MultiIndex.from_arrays(get_target_keys(observations)).factorize(
        sort=True
    )
    order, group = group_overlapping(
        target,
        get_naive_utc(observations["start"]),
        get_naive_utc(observations["end"]),
    )
    gdf = observations.iloc[order].reset_index(drop=True)
    target = target[order]
    grouped = gdf.groupby(group, sort=False)
    # the geometry of each group: the union of its observations' (for a region,
    # the part of it observed during the period)
    geometry = grouped.geometry.first().to_numpy()
    counts = np.bincount(group)
    # (points of a target are the same)
    members = gdf.geometry.to_numpy()
    if not np.all(shapely.get_type_id(members) == shapely.GeometryType.POINT):
        bounds = np.concatenate([[0], np.cumsum(counts)])
        for g in np.flatnonzero(counts > 1):
            geometry[g] = shapely.union_all(members[bounds[g] : bounds[g + 1]])
    # the contributors of each group, in order of their kind and start
    named = grouped
    if len(platform_columns) > 1:
        rank = pd.Index(PLATFORM_COLUMNS).get_indexer(get_platform_kinds(gdf))
        by_kind = np.lexsort((rank, group))
        named = gdf.iloc[by_kind].groupby(group[by_kind], sort=False)
    aggregated = gpd.GeoDataFrame(
        {
            "target_hash": grouped["target_hash"].first(),
            **{
                column: aggregate_names(named, column).astype(gdf[column].dtype)
                for column in [*platform_columns, "instrument"]
            },
            "start": grouped["start"].min(),
            "end": grouped["end"].max(),
        },
        geometry=gpd.GeoSeries(
            geometry, index=grouped["start"].min().index, crs=observations.crs
        ),
    )
    # reassign epoch to the midpoint of the merged period, as a single
    # representative instant, rather than the mean of the constituent
    # observations' own (pre-merge) epochs
    aggregated["epoch"] = (
        aggregated["start"] + (aggregated["end"] - aggregated["start"]) / 2
    )
    # the columns of the observations (see `get_empty_observation_frame`)
    aggregated = aggregated[
        ["target_hash", "geometry", *platform_columns, "instrument"]
        + ["start", "epoch", "end"]
    ]
    # compute access and revisit metrics (the revisit of each target's first
    # period is undefined)
    aggregated["access"] = aggregated["end"] - aggregated["start"]
    group_target = target[np.concatenate([[True], group[1:] != group[:-1]])]
    revisit = aggregated["start"] - aggregated["end"].shift()
    revisit[np.concatenate([[True], group_target[1:] != group_target[:-1]])] = pd.NaT
    aggregated["revisit"] = revisit
    return aggregated.reset_index(drop=True)


def reduce_observations(
    aggregated_observations: gpd.GeoDataFrame,
    targets: gpd.GeoDataFrame | gpd.GeoSeries | None = None,
) -> gpd.GeoDataFrame:
    """
    Computes the mean access and revisit of each target, and its number of
    samples: for each unique target (the same
    `target_hash`, see `get_target_keys`) in `aggregated_observations`,
    computes the mean
    access period, the mean revisit period, and the total number of samples
    (aggregated periods) over the analysis period. For a region, the
    geometry is the union of the parts of it observed. The first sample's revisit is undefined (no
    prior observation to measure a gap from) and is excluded from the mean
    rather than counted as zero, which would otherwise bias the mean
    downward; a point with only one sample accordingly has an undefined
    (NaT) mean revisit. The revisit is the time from the end of one
    aggregated period to the start of the next; for the times between
    samples (such as their epochs), their quantiles, and the longest gap,
    see `tatc.analysis.sufficiency.compute_revisit_statistics`.

    With `targets` (such as the points given to `collect_observations`), the
    result has a row for every target, in their order: a target not observed
    has no samples (zero) and undefined (NaT) access and revisit, so that
    unobserved targets appear in maps and statistics rather than being
    omitted. Targets given as a data frame keep their other columns (such as
    a `point_id` or a weight, after the geometry), except those named as the
    statistics.

    Args:
        aggregated_observations (geopandas.GeoDataFrame): The aggregated observations.
        targets (geopandas.GeoDataFrame | geopandas.GeoSeries | None): The
            targets, including those not observed (identified by the hash of
            their geometry, as the observations' `target_hash`), with their
            other columns, or `None` for those observed.

    Returns:
        geopandas.GeoDataFrame: A row for each target, with columns:

        - `target_hash`: identifies the target, by the hash of its geometry
        - `geometry`: the target
        - `access`: the mean duration of its aggregated periods
        - `revisit`: the mean time between them
        - `samples`: their number

        With `targets`, their other columns come after the geometry.

    Example:
        From the observations of `collect_observations`, with every point,
        observed or not::

            import geopandas as gpd
            from tatc.analysis import aggregate_observations, reduce_observations

            targets = gpd.GeoSeries(points, crs="EPSG:4326")
            statistics = reduce_observations(
                aggregate_observations(observations), targets
            )
            print(statistics[["samples", "access", "revisit"]])
    """
    return reduce_by_target(aggregated_observations, targets, ["access", "revisit"])


def grid_observations(
    reduced_observations: gpd.GeoDataFrame, cells: gpd.GeoDataFrame
) -> gpd.GeoDataFrame:
    """
    Combines the access, revisit, and samples of the points in each cell of
    a grid: for every cell, sums the number of
    samples across every point it contains, and combines those points'
    access/revisit statistics into a single representative value per cell.
    Both access (a per-event duration) and revisit (a time-between-events
    duration, i.e. the reciprocal of a sampling rate) use a sample-weighted
    mean -- arithmetic for access, harmonic for revisit, since revisit
    needs to be averaged as a rate to stay a representative statistic. The
    revisit is averaged over the points with a revisit (at least two
    samples), and is undefined (NaT) for a cell with none. A point on the
    boundary of several cells (on an edge or a corner between them) is in
    one of them. Every cell is gridded: a cell that contains no observed
    point has no samples (zero) and undefined (NaT) access and revisit.

    Args:
        reduced_observations (geopandas.GeoDataFrame): The reduced observations.
        cells (geopandas.GeoDataFrame): The cell specification, with a
            `cell_id` column.

    Returns:
        geopandas.GeoDataFrame: The cells, with the `samples`, `access`, and
            `revisit` of each.

    Example:
        A map of the revisit of a satellite (see the example of
        `collect_observations` for the other inputs)::

            from tatc.analysis import (
                aggregate_observations,
                collect_observations,
                grid_observations,
                reduce_observations,
            )
            from tatc.generation import (
                generate_cells_uniform_spacing,
                generate_points_uniform_spacing,
            )

            points = generate_points_uniform_spacing(2000e3)  # meters
            cells = generate_cells_uniform_spacing(4000e3)
            observations = collect_observations(points, satellite, start, end)
            statistics = reduce_observations(aggregate_observations(observations))
            revisit = grid_observations(statistics, cells)
    """
    return grid_means(reduced_observations, cells, ["access"], ["revisit"])


def _get_periods(
    observations: pd.DataFrame, start: datetime, end: datetime
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the hash of the target, the start, and the end (seconds from the start
    of a period) of the part of each observation within the period, for those
    with one. Observations without a `start` and `end` last an instant.
    """
    times = [
        (
            pd.to_datetime(observations[column], utc=True)
            if column in observations.columns
            else pd.Series(pd.NaT, observations.index, "datetime64[ns, UTC]")
        ).dt.as_unit("ns")
        for column in ("start", "end")
    ]
    if any(time.isna().any() for time in times):
        instants = get_observation_times(observations).dt.as_unit("ns")
        known = times[0].notna() & times[1].notna()
        times = [time.where(known, instants) for time in times]
    first, last = (
        (time - pd.Timestamp(start)).dt.total_seconds().to_numpy() for time in times
    )
    length = get_elapsed_time(start, end).total_seconds()
    # an instant at the end is within the period, as is one at the start
    at_end = np.logical_and(*(time == pd.Timestamp(end) for time in times)).to_numpy()
    inside = ((first < length) & ((last > 0) | (first >= 0))) | at_end
    return (
        observations["target_hash"].to_numpy()[inside],
        np.clip(first[inside], 0, length),
        np.minimum(last[inside], length),
    )


def _get_coverage(
    code: np.ndarray, first: np.ndarray, last: np.ndarray, count: int, length: float
) -> dict[str, np.ndarray]:
    """
    Gets the coverage of each of a number of targets over a period from the
    target (its code), start, and end (seconds) of each observation: its number
    of `samples` (merged observations), and, in seconds, its mean `revisit`
    (infinite without one), the longest time that it is not observed
    (`max_gap`), and the time until it is (`coverage_time`, infinite if never).
    """
    samples = np.zeros(count, dtype=int)
    max_gap = np.full(count, length, dtype=float)
    revisit = np.full(count, np.inf)
    coverage_time = np.full(count, np.inf)
    if len(code) > 0:
        order, group = group_overlapping(code, first, last)
        begins = np.flatnonzero(np.concatenate([[True], group[1:] != group[:-1]]))
        code = code[order][begins]
        first = first[order][begins]
        last = np.maximum.reduceat(last[order], begins)
        samples = np.bincount(code, minlength=count)
        observed = samples > 0
        ends = np.cumsum(samples)
        coverage_time[observed] = first[(ends - samples)[observed]]
        max_gap[observed] = np.maximum(
            coverage_time[observed], length - last[ends[observed] - 1]
        )
        same = code[1:] == code[:-1]
        gaps, code = (first[1:] - last[:-1])[same], code[1:][same]
        np.maximum.at(max_gap, code, gaps)
        several = samples > 1
        total = np.bincount(code, weights=gaps, minlength=count)
        revisit[several] = total[several] / (samples[several] - 1)
        # a target observed throughout the period does not wait for a revisit
        revisit[max_gap <= 0] = 0
    return {
        "samples": samples,
        "revisit": revisit,
        "max_gap": max_gap,
        "coverage_time": coverage_time,
    }


def _get_weights(targets: gpd.GeoDataFrame, weight: str | None) -> np.ndarray:
    """Gets the weight of each target (1, or that of a column), checked."""
    if len(targets) == 0:
        raise ValueError("there are no targets to summarize")
    if weight is None:
        return np.ones(len(targets))
    if weight not in targets.columns:
        raise ValueError(f"the targets have no column {weight!r} of weights")
    weights = targets[weight].to_numpy(dtype=float)
    if not np.all(np.isfinite(weights) & (weights >= 0)) or weights.sum() == 0:
        raise ValueError(
            f"the weights ({weight!r}) must be numbers that are not negative, "
            + "nor all zero"
        )
    return weights


def summarize_coverage(
    observations: gpd.GeoDataFrame,
    start: datetime,
    end: datetime,
    targets: gpd.GeoDataFrame | gpd.GeoSeries,
    quantiles: Sequence[float] = (0.5, 0.9),
    weight: str | None = None,
) -> pd.Series:
    """
    Summarizes the coverage of all targets over a period, such as to compare
    designs: how many of them are observed, how often, and how long they wait.
    Every target counts, observed or not, so that a design does not look better
    for observing fewer of them: the mean of the revisits of
    `reduce_observations` leaves out the targets observed less than twice, and
    may be shortest for the design that observes the fewest.

    As for `aggregate_observations`, overlapping observations of a target are one
    sample, and its revisit is the time from the end of a sample to the start
    of the next. A target observed throughout the period has a revisit of
    zero, but one observed in a single sample for any less of it has no revisit,
    however long the sample: compare designs that observe targets for most of
    the period by their longest gaps. Observations outside the period, and of
    other targets, are left out. A region is observed if any part of it is.

    A statistic of a time that some targets do not have is given only if it does
    not depend on them, as their times are longer than the period shows. The
    median revisit is that of a target in the middle of all of them, in order of
    their mean revisits, and is missing (`NaT`) if fewer than half have one; the
    mean is missing if any does not. The longest gaps are always known, so they
    compare any designs.

    Args:
        observations (geopandas.GeoDataFrame): The observations (see
            `collect_observations`), with the `target_hash` and the `start`
            and `end` (or else the time) of each.
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        targets (geopandas.GeoDataFrame | geopandas.GeoSeries): All of the
            targets, including those not observed (such as the points given
            to `collect_observations`).
        quantiles (Sequence[float]): The quantiles over the targets of their
            times (distinct, from 0 to 1): each is the least time that at
            least that share of the targets do not exceed.
        weight (str | None): The column of the `targets` that weighs each in
            the fractions, means, and quantiles, such as its area or
            population (those of zero weight are left out), or `None` (default)
            to weigh them equally.

    Returns:
        pandas.Series: The summary (its times are durations):

        - `targets`: the number of targets
        - `observed_fraction`: the fraction of them observed
        - `revisited_fraction`: the fraction of them observed again
        - `samples`: the mean number of samples of a target
        - `revisit`: the mean of their mean revisits, and its quantiles (such
          as `revisit p50` and `revisit p90`)
        - `max_gap`: the longest time that any target is not observed,
          including the times before its first sample and after its last, and
          the quantiles of the longest of each target
        - `coverage_time`: the time from the start until every target has been
          observed, and until each quantile of them has

    Example:
        A row for each design, from its observations of the same points (see
        `collect_observations` for the other inputs)::

            import geopandas as gpd
            import pandas as pd
            from tatc.analysis import collect_observations, summarize_coverage

            targets = gpd.GeoSeries(points, crs="EPSG:4326")
            summaries = pd.DataFrame(
                {
                    design.name: summarize_coverage(
                        collect_observations(points, design, start, end),
                        start,
                        end,
                        targets,
                    )
                    for design in [satellite]
                }
            ).T
            print(summaries[["observed_fraction", "revisit p90", "max_gap"]])
    """
    check_time_window(start, end)
    length = get_elapsed_time(start, end).total_seconds()
    if length == 0:
        raise ValueError("the period to summarize must not be empty")
    if targets is None:
        raise ValueError("give all of the targets, including those not observed")
    names = ("revisit", "max_gap", "coverage_time")
    columns = {name: get_quantile_names(name, quantiles) for name in names}
    places = get_targets(observations, targets)
    weights = _get_weights(places, weight)
    counted = weights > 0
    weights = weights[counted]
    codes, keys = pd.factorize(places["target_hash"].to_numpy()[counted])
    if len(observations) == 0:
        # (which may have no columns)
        observations = pd.DataFrame({"target_hash": [], "start": [], "end": []})
    observed, first, last = _get_periods(observations, start, end)
    code = pd.Index(keys).get_indexer(observed)
    if len(code) > 0 and np.all(code < 0):
        warn(
            "none of the observations are of the targets: give the targets as "
            + "they were observed"
        )
    known = code >= 0
    coverage = {
        name: values[codes]
        for name, values in _get_coverage(
            code[known],
            first[known],
            last[known],
            len(keys),
            length,
        ).items()
    }

    def to_mean(values: np.ndarray) -> float:
        # divided once, so that the mean of ones is exactly one
        return float((weights * values).sum() / weights.sum())

    def to_duration(seconds: float) -> pd.Timedelta:
        if not np.isfinite(seconds):
            return pd.NaT
        return pd.Timedelta(seconds, unit="s").round("us")

    summary = {
        "targets": len(codes),
        "observed_fraction": to_mean(coverage["samples"] > 0),
        "revisited_fraction": to_mean(np.isfinite(coverage["revisit"])),
        "samples": to_mean(coverage["samples"]),
    }
    for name in names:
        values = coverage[name]
        order = np.argsort(values, kind="stable")
        # the weight of the targets of each time or less (within rounding)
        share = np.cumsum(weights[order])
        rounding = len(order) * np.finfo(float).eps
        index = np.searchsorted(share, (np.asarray(quantiles) - rounding) * share[-1])
        # all of the targets, however small the weight of the last
        index[np.asarray(quantiles) == 1] = len(order) - 1
        whole = to_mean(values) if name == "revisit" else values.max()
        summary[name] = to_duration(whole)
        for column, k in zip(columns[name], index):
            summary[column] = to_duration(values[order[k]])
    return pd.Series(summary, dtype=object)


def count_observations(
    observations: pd.DataFrame,
    start: datetime,
    end: datetime,
    step: timedelta,
    by: str | list[str] | None = None,
) -> pd.DataFrame:
    """
    Count the observations in progress over time: for each step of a period
    (from `start`, every `step`, to `end`), the number of observations whose
    period (from `start` to `end`, inclusive) overlaps it, as the number of
    satellites that observe at once, the points that a constellation
    observes in each minute, or the links available to a satellite (see
    `collect_space_observations`). A short step counts the observations in
    progress at each time. Observations of any kind with `start` and `end`
    columns may be counted.

    Args:
        observations (pandas.DataFrame): The observations, with their
                `start` and `end`.
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        step (datetime.timedelta): The duration of each step.
        by (str | list[str] | None): The column(s) whose values group the
                counts, or `None` for one count.

    Returns:
        pandas.DataFrame: The counts, indexed by the start of each step
            (`start`): one column (`observations`), or one for each group
            (named by its value, or its values for several columns).
    """
    check_time_window(start, end)
    if step <= timedelta(0):
        raise ValueError(f"step ({step}) must be positive")
    count = int(np.ceil(get_elapsed_time(start, end) / step))
    index = pd.DatetimeIndex(
        [pd.Timestamp(start) + k * pd.Timedelta(step) for k in range(count)],
        name="start",
    ).tz_convert("UTC")
    columns = [] if by is None else [by] if isinstance(by, str) else list(by)
    if len(observations) == 0 and "start" not in observations.columns:
        # (which may have no columns)
        observations = pd.DataFrame(columns=["start", "end", *columns])
    # the steps that each observation overlaps (from the step of its start to
    # that of its end), within the period
    origin = pd.Timestamp(start).tz_convert("UTC")
    starts = pd.to_datetime(observations["start"], utc=True)
    first = np.floor((starts - origin) / pd.Timedelta(step)).to_numpy()
    last = np.floor(
        (pd.to_datetime(observations["end"], utc=True) - origin) / pd.Timedelta(step)
    ).to_numpy()
    begun = (starts < pd.Timestamp(end)).to_numpy()
    inside = (last >= 0) & (first < count) & begun
    first = np.clip(first[inside], 0, count - 1).astype(int)
    last = np.clip(last[inside], 0, count - 1).astype(int)
    if columns:
        groups = pd.MultiIndex.from_frame(observations.loc[inside, columns])
        # (without rows, pandas 2 does not factorize the groups, of which there
        # are none)
        codes, labels = (
            groups.factorize(sort=True)
            if len(groups)
            else (np.zeros(0, dtype=int), groups)
        )
        labels = labels.get_level_values(0) if len(columns) == 1 else pd.Index(labels)
    else:
        codes = np.zeros(len(first), dtype=int)
        labels = pd.Index(["observations"])
    # count the starts and ends of the overlapped steps, and accumulate them
    changes = np.zeros((count + 1, len(labels)), dtype=np.int64)
    np.add.at(changes, (first, codes), 1)
    np.add.at(changes, (last + 1, codes), -1)
    counts = np.cumsum(changes[:-1], axis=0)
    return pd.DataFrame(counts, index=index, columns=labels)
