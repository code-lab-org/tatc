"""
Methods to compute coverage metrics from observations of points and
regions: the aggregation, reduction, and gridding of observations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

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
from .._core.time import check_time_window, get_elapsed_time
from ._platforms import PLATFORM_COLUMNS
from ._targets import (
    get_naive_utc,
    get_target_keys,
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
