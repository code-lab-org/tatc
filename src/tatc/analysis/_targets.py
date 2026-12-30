"""
The targets (points and regions) of observations: their keys, whether they
overlap, and the reduction of observations to targets and to the cells of
grids (see `coverage_metrics`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from .._core.geometry import hash_geometries
from .._core.results import get_span_seconds
from ._frames import DURATION, INTEGER, TARGET, build_empty_frame
from ._inputs import to_geographic
from ..utils._polygons import find_cells


def get_target_keys(gdf: gpd.GeoDataFrame) -> list[pd.Series]:
    """
    Gets the keys that identify the target (point or region) of each
    observation: its `target_hash`, the hash of the point or region (see
    `tatc.utils.geometry.hash_geometry`).

    Args:
        gdf (geopandas.GeoDataFrame): The observations.

    Returns:
        list[pandas.Series]: the keys
    """
    return [gdf["target_hash"]]


def group_overlapping(
    target: np.ndarray, start: np.ndarray, end: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Groups the overlapping (including touching or nested) observation periods
    of each target: sorts the observations by target and start (stably), and
    starts a group with each target and with each observation that starts
    after every earlier observation of the target has ended.

    Args:
        target (numpy.ndarray): The target code of each observation.
        start (numpy.ndarray): The start of each observation (comparable
            values, such as naive `numpy.datetime64`).
        end (numpy.ndarray): The end of each observation.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the order of the observations
            (by target and start), and the group (from 0, in that order) of
            each observation in that order
    """
    order = np.lexsort((start, target))
    target, start, end = target[order], start[order], end[order]
    first = np.concatenate([[True], target[1:] != target[:-1]])
    reach = pd.Series(end).groupby(target).cummax().to_numpy()
    group = np.cumsum(first | (start > np.concatenate([reach[:1], reach[:-1]]))) - 1
    return order, group


def count_before(
    keys: tuple[np.ndarray, np.ndarray],
    queries: tuple[np.ndarray, np.ndarray],
    side: str,
) -> np.ndarray:
    """
    Counts the keys (each a target code and a time, in order) before each
    query (likewise, in any order), as `numpy.searchsorted` does for a single
    array: those less than it (`side="left"`), or also those equal to it
    (`"right"`).
    """
    count, total = len(keys[0]), len(keys[0]) + len(queries[0])
    is_query = np.arange(total) >= count
    order = np.lexsort(
        (
            is_query if side == "right" else ~is_query,
            np.concatenate([keys[1], queries[1]]),
            np.concatenate([keys[0], queries[0]]),
        )
    )
    before = np.empty(total, dtype=np.int64)
    before[order] = np.cumsum(~is_query[order])
    return before[count:]


def get_naive_utc(times: pd.Series) -> np.ndarray:
    """
    Gets times (timezone-aware) as naive UTC `numpy.datetime64` values.

    Args:
        times (pandas.Series): The times.

    Returns:
        numpy.ndarray: the naive UTC times
    """
    return pd.to_datetime(times, utc=True).dt.tz_localize(None).to_numpy()


def get_targets(
    observations: pd.DataFrame, targets: gpd.GeoDataFrame | gpd.GeoSeries | None
) -> gpd.GeoDataFrame:
    """
    Gets the targets of a summary of observations: those given (identified
    by the hash of their geometry, see `tatc.utils.geometry.hash_geometry`,
    as observations identify them, with the other columns of a data frame of
    targets, such as a `point_id` or a weight), or those observed.

    Args:
        observations (pandas.DataFrame): The observations, with the
            `target_hash` and geometry of each.
        targets (geopandas.GeoDataFrame | geopandas.GeoSeries | None): The
            targets, including those not observed, or `None` for those
            observed.

    Returns:
        geopandas.GeoDataFrame: the `target_hash` and geometry of each target
    """
    if targets is None:
        first = ~observations["target_hash"].duplicated().to_numpy()
        result = observations.loc[first, ["target_hash", "geometry"]]
        result = gpd.GeoDataFrame(result.reset_index(drop=True), geometry="geometry")
        return result if result.crs is not None else result.set_crs("EPSG:4326")
    geometry = to_geographic(
        targets if isinstance(targets, gpd.GeoSeries) else targets.geometry
    )
    # (without a column named as the geometry of the result, if another
    # column is the targets' geometry)
    attributes = (
        {}
        if isinstance(targets, gpd.GeoSeries)
        else {
            column: targets[column].to_numpy()
            for column in targets.columns
            if column not in ("target_hash", "geometry", targets.geometry.name)
        }
    )
    result = gpd.GeoDataFrame(
        {"target_hash": hash_geometries(geometry)},
        geometry=geometry.to_numpy(),
        crs="EPSG:4326",
    )
    # the hash and geometry, then the attributes
    return result.assign(**attributes)


def _include_targets(
    reduced: gpd.GeoDataFrame,
    targets: gpd.GeoDataFrame | gpd.GeoSeries,
    counts: list[str],
) -> gpd.GeoDataFrame:
    """
    Gives the reduced observations of every target, in the order of the
    targets: those of an observed target (with its observed geometry), or,
    for a target not observed, its geometry, no samples (counts of zero), and
    missing statistics.

    Args:
        reduced (geopandas.GeoDataFrame): The reduced observations of the
            observed targets.
        targets (geopandas.GeoDataFrame | geopandas.GeoSeries): The targets.
        counts (list[str]): The columns of counts, zero for a target not
            observed.

    Returns:
        geopandas.GeoDataFrame: the reduced observations of every target
    """
    result = get_targets(reduced, targets)
    observed = reduced.drop_duplicates("target_hash").set_index("target_hash")
    index = observed.index.get_indexer(result["target_hash"])
    found = index >= 0
    geometry = result.geometry.to_numpy().copy()
    geometry[found] = observed.geometry.to_numpy()[index[found]]
    result = result.set_geometry(gpd.GeoSeries(geometry, crs=result.crs))
    for column in observed.columns:
        if column == observed.geometry.name:
            continue
        values = observed[column].reindex(result["target_hash"]).to_numpy()
        if column in counts:
            values = np.where(found, values, 0).astype(int)
        result[column] = values
    # the target's attributes after its hash and geometry, then the statistics
    first = [
        column
        for column in reduced.columns
        if column in ("target_hash", reduced.geometry.name)
    ]
    attributes = [column for column in result.columns if column not in reduced.columns]
    statistics = [column for column in reduced.columns if column not in first]
    return result[[*first, *attributes, *statistics]]


def _sum_by_cell(
    points: gpd.GeoDataFrame, cells: gpd.GeoDataFrame, columns: list[str]
) -> pd.DataFrame:
    """
    Sums columns of points over the cells that contain them, for every cell
    (zero for a cell that contains none). Each point is in one cell: a point
    on the boundary of several (on an edge or a corner between them) is in
    the first (see `tatc.utils._polygons.find_cells`), and a region is in
    the cell that contains a point on its surface.

    Args:
        points (geopandas.GeoDataFrame): The points.
        cells (geopandas.GeoDataFrame): The cells, identified by `cell_id`.
        columns (list[str]): The columns to sum.

    Returns:
        pandas.DataFrame: the sums of each cell, in the order of the cells
    """
    place = shapely.point_on_surface(points.geometry.to_numpy())
    index = find_cells(
        to_geographic(cells.geometry).to_numpy(),
        shapely.get_x(place),
        shapely.get_y(place),
    )
    inside = index >= 0
    return pd.DataFrame(
        {
            column: np.bincount(
                index[inside],
                weights=points[column].to_numpy(dtype=float)[inside],
                minlength=len(cells),
            )
            for column in columns
        },
        index=pd.Index(cells["cell_id"].to_numpy(), name="cell_id"),
    )


def _get_empty_reduce_frame(columns: list[str]) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame of reduced results (see `reduce_by_target`).

    Args:
        columns (list[str]): The columns of the mean durations.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {**TARGET, **dict.fromkeys(columns, DURATION), "samples": INTEGER}
    )


def reduce_by_target(
    frame: gpd.GeoDataFrame,
    targets: gpd.GeoDataFrame | gpd.GeoSeries | None,
    columns: list[str],
) -> gpd.GeoDataFrame:
    """
    Reduces results (such as aggregated observations or latencies) for each
    target (see `get_target_keys`): the mean of each duration column (of
    those defined, a `NaT` being excluded rather than counted as zero), and
    the number of rows (`samples`), with the union of their geometries. With
    `targets`, a row for every target, in their order (see
    `_include_targets`): a target without rows has no samples (zero) and
    undefined (NaT) means.

    Args:
        frame (geopandas.GeoDataFrame): The results.
        targets (geopandas.GeoDataFrame | geopandas.GeoSeries | None): The
            targets, or `None` for those of the results.
        columns (list[str]): The columns of durations to average.

    Returns:
        geopandas.GeoDataFrame: the reduced results
    """
    if targets is not None:
        return _include_targets(
            reduce_by_target(frame, None, columns), targets, ["samples"]
        )
    if frame.empty:
        return _get_empty_reduce_frame(columns)
    gdf = frame.copy()
    # durations as numeric values for the means, and one sample per row
    for column in columns:
        gdf[column] = get_span_seconds(gdf, column)
    gdf["samples"] = 1
    gdf = gdf.dissolve(
        get_target_keys(gdf),
        aggfunc={**{column: "mean" for column in columns}, "samples": "sum"},
    ).reset_index()
    for column in columns:
        gdf[column] = pd.to_timedelta(gdf[column], unit="s")
    return gdf


def grid_means(
    reduced: gpd.GeoDataFrame,
    cells: gpd.GeoDataFrame,
    arithmetic: list[str],
    harmonic: list[str] = (),  # type: ignore
) -> gpd.GeoDataFrame:
    """
    Grids reduced results (see `reduce_by_target`) to cells: for every cell,
    the sum of the samples of the points it contains and, of the durations,
    the sample-weighted arithmetic mean (for `arithmetic` columns) or
    harmonic mean (for `harmonic` columns) over the points with one (each
    in one cell, see `_sum_by_cell`). A cell that contains no point (or
    none with a duration) has no samples (zero) and an undefined (NaT)
    mean.

    Args:
        reduced (geopandas.GeoDataFrame): The reduced results.
        cells (geopandas.GeoDataFrame): The cells, with a `cell_id` column.
        arithmetic (list[str]): The columns of arithmetic means.
        harmonic (list[str]): The columns of harmonic means.

    Returns:
        geopandas.GeoDataFrame: The cells, with the `samples` and the means
            of each.
    """
    gdf = reduced.copy()
    samples = gdf["samples"]
    # pre-transform so that the means reduce to plain sums: the arithmetic
    # mean is sum(samples x value) / sum(samples), and the harmonic mean
    # sum(samples) / sum(samples / value), over the points with a value
    sums = ["samples"]
    for column in [*arithmetic, *harmonic]:
        value = get_span_seconds(gdf, column)
        gdf[f"{column}_weight"] = samples.where(value.notna(), 0)
        gdf[f"{column}_sum"] = (
            samples * value if column in arithmetic else samples / value
        ).fillna(0)
        sums += [f"{column}_weight", f"{column}_sum"]
    totals = _sum_by_cell(gdf, cells, sums)
    result = cells.copy()
    result["samples"] = totals["samples"].to_numpy().astype(int)
    for column in [*arithmetic, *harmonic]:
        weight = totals[f"{column}_weight"].to_numpy()
        total = totals[f"{column}_sum"].to_numpy()
        with np.errstate(divide="ignore", invalid="ignore"):
            mean = (
                np.where(weight > 0, total / weight, np.nan)
                if column in arithmetic
                else np.where(total > 0, weight / total, np.nan)
            )
        result[column] = pd.to_timedelta(mean, unit="s").as_unit("ns")
    return result
