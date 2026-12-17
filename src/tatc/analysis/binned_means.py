"""
Methods to estimate the means of a field over regions or the globe from
samples binned in cells, as of the Earth's radiation budget from the
measurements of wide-field radiometers (see `sample_field`,
`method="radiometer"`), and to compare them with the field's true means.

A study that averages measurements over the globe bins them in cells (such
as 5 degree cells of latitude and longitude) by where they are made (such
as at the sub-satellite point), averages each cell over a period (such as
a year), and weights the cells by their areas, so that a satellite's
uneven sampling of the globe (more samples near the turning latitudes of
its orbit) does not bias the mean. The error that remains is that of
sampling the field's daily and seasonal cycles at the times the satellites
pass (`compare_binned_means`, `summarize_binned_means`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from datetime import datetime
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from .. import constants
from .._core.results import get_observation_times
from ..utils._polygons import project_equal_area
from .field_sampling import _field_times, _get_dimension, _get_grid, _get_points


def _get_cell_areas(cells: gpd.GeoDataFrame) -> np.ndarray:
    """
    Gets the area (square meters) of each cell, with its edges straight in
    longitude and latitude (as cells of latitude and longitude): its area
    in a cylindrical equal-area projection (longitude and the sine of
    latitude), with its edges divided into short segments, on a sphere of
    the Earth's mean radius (as the cells of a field, see `sample_field`).
    """
    return (
        shapely.area(project_equal_area(cells.geometry.to_numpy()))
        * constants.EARTH_MEAN_RADIUS**2
    )


def _find_cells(
    cells: gpd.GeoDataFrame, longitude: np.ndarray, latitude: np.ndarray
) -> np.ndarray:
    """
    Finds the cell (by position) that contains each place (on its boundary,
    the first that does), or `-1` for none.
    """
    longitude = (np.asarray(longitude, dtype=float) + 180) % 360 - 180
    index = np.full(len(longitude), -1, dtype=np.intp)
    known = np.flatnonzero(np.isfinite(longitude) & np.isfinite(latitude))
    if len(known) == 0 or len(cells) == 0:
        return index
    tree = shapely.STRtree(cells.geometry.to_numpy())

    def assign(rows: np.ndarray, places_longitude: np.ndarray) -> None:
        places, found = tree.query(
            shapely.points(places_longitude, latitude[rows]), predicate="intersects"
        )
        # the first cell of each place
        order = np.lexsort((found, places))
        places, first = np.unique(places[order], return_index=True)
        index[rows[places]] = found[order][first]

    assign(known, longitude[known])
    # places on the antimeridian, of cells that end at 180 degrees
    west = known[index[known] < 0]
    west = west[longitude[west] == -180]
    if len(west):
        assign(west, np.full(len(west), 180.0))
    return index


def _get_true_means(
    field: Any,
    cells: gpd.GeoDataFrame,
    start: datetime,
    end: datetime,
    dimensions: Mapping[str, str],
) -> np.ndarray:
    """
    Gets the true mean of a field over each cell in a period (see
    `compare_binned_means`).
    """
    time_dim = _get_dimension(field, ["time"], dimensions.get("time"))
    grid = _get_grid(field, dimensions, time_dim)
    first, last = _field_times(field, time_dim, pd.Series([start, end]))
    times = field[time_dim].to_numpy()
    within = np.flatnonzero((times >= first) & (times < last))
    if len(within) == 0:
        raise ValueError(f"the field has no times from {start} to {end}")
    mean = field.isel({time_dim: within}).mean(dim=time_dim)
    values = np.ravel(mean.transpose(*grid.dims).to_numpy()).astype(float)
    areas = grid.cell_areas(field)
    cell_latitude, cell_longitude = grid.cells()
    index = _find_cells(cells, cell_longitude, cell_latitude)
    valid = (index >= 0) & np.isfinite(values) & np.isfinite(areas)
    total = np.bincount(
        index[valid], weights=values[valid] * areas[valid], minlength=len(cells)
    )
    area = np.bincount(index[valid], weights=areas[valid], minlength=len(cells))
    with np.errstate(invalid="ignore", divide="ignore"):
        true_mean = np.where(area > 0, total / area, np.nan)
    # cells without the center of any of the field's cells: the field's
    # nearest cell to their representative points
    empty = np.flatnonzero(
        ~np.bincount(index[index >= 0], minlength=len(cells)).astype(bool)
    )
    if len(empty):
        point = shapely.point_on_surface(cells.geometry.to_numpy()[empty])
        nearest, outside = grid.nearest(shapely.get_x(point), shapely.get_y(point))
        true_mean[empty] = np.where(outside, np.nan, values[nearest])
    return true_mean


def compare_binned_means(
    sampled: gpd.GeoDataFrame,
    field: Any,
    cells: gpd.GeoDataFrame,
    start: datetime,
    end: datetime,
    *,
    name: str | None = None,
    time_column: str | None = None,
    dimensions: Mapping[str, str] | None = None,
) -> gpd.GeoDataFrame:
    """
    Compares the means of samples of a field (see `sample_field`) binned in
    cells with the true means of the field over the cells in a period (from
    `start`, inclusive, to `end`, exclusive): the number of `samples` in each
    cell (of those with values, in the period, by the cell that contains the
    point of each, such as a satellite's sub-satellite point), their mean
    (`sampled_mean`), the mean of the field (`true_mean`: the mean of its
    times in the period, over its cells whose centers are in the cell,
    weighted by their areas, or else at its nearest cell to the cell's
    representative point), the `error` (sampled less true), and the cell's
    area (`cell_area`, square meters), by which the cells weigh in a mean over a region
    or the globe (see `summarize_binned_means`). The samples of several
    satellites (concatenated) are pooled. A field smoothed as a wide-field
    radiometer sees it (see `sample_field`, `method="radiometer"`) gives true
    means that differ from the samples' only by when they are taken. Cells
    without samples have no sampled mean (`NaN`). Requires xarray.

    Args:
        sampled (geopandas.GeoDataFrame): The observations with sampled
            values (and their times, `time_column`).
        field (xarray.DataArray): The field (see `sample_field`).
        cells (geopandas.GeoDataFrame): The cells (as of
            `tatc.generation.generate_cells_uniform_angular_spacing`), with
            their edges straight in longitude and latitude.
        start (datetime.datetime): The start of the period.
        end (datetime.datetime): The end of the period.
        name (str | None): The column of the sampled values, or `None` for the
            field's name (or `"value"`).
        time_column (str | None): The column of the times of the samples,
            or `None` (default) for the first of `epoch`, `time`, or
            `closest_time`, or else the midpoint of `start` and `end`.
        dimensions (Mapping[str, str] | None): The names of the field's
            time dimension and of its latitudes and longitudes (see
            `sample_field`), if not the defaults.

    Returns:
        geopandas.GeoDataFrame: the cells, with the `cell_area`, `samples`,
            `sampled_mean`, `true_mean`, and `error` of each
    """
    name = name or field.name or "value"
    if name not in sampled.columns:
        raise ValueError(f"the samples have no column {name!r} of values")
    first, last = pd.to_datetime(pd.Series([start, end]), utc=True)
    if last <= first:
        raise ValueError(f"the end {end} must be after the start {start}")
    result = cells.copy()
    result["cell_area"] = _get_cell_areas(cells)
    times = pd.to_datetime(get_observation_times(sampled, time_column), utc=True)
    values = sampled[name].to_numpy(dtype=float)
    keep = np.flatnonzero(
        ((times >= first) & (times < last)).to_numpy() & np.isfinite(values)
    )
    longitude, latitude = _get_points(sampled.geometry.iloc[keep])
    index = _find_cells(cells, longitude, latitude)
    inside = index >= 0
    counts = np.bincount(index[inside], minlength=len(cells))
    total = np.bincount(
        index[inside], weights=values[keep][inside], minlength=len(cells)
    )
    result["samples"] = counts
    with np.errstate(invalid="ignore", divide="ignore"):
        result["sampled_mean"] = np.where(counts > 0, total / counts, np.nan)
    result["true_mean"] = _get_true_means(
        field, cells, start, end, dict(dimensions or {})
    )
    result["error"] = result["sampled_mean"] - result["true_mean"]
    return result


def summarize_binned_means(
    binned: pd.DataFrame, columns: Sequence[str] | None = None
) -> pd.Series:
    """
    Summarizes binned means (see `compare_binned_means`) over the cells with
    samples (and values of every column): the number of `cells`, their share
    of the area of all the cells (`area_fraction`), and the means of the
    columns weighted by the cells' areas, as the global (or regional) mean
    of the samples, of the field over the cells sampled, and their error.
    Columns derived from the binned means (such as a corrected mean) may be
    summarized as well.

    Args:
        binned (pandas.DataFrame): The binned means, with the `cell_area`
            and `samples` of each cell.
        columns (Sequence[str] | None): The columns to average, or `None`
            for `sampled_mean`, `true_mean`, and `error`.

    Returns:
        pandas.Series: the summary
    """
    columns = list(columns or ("sampled_mean", "true_mean", "error"))
    missing = [
        column for column in ["cell_area", "samples", *columns] if column not in binned
    ]
    if missing:
        raise ValueError(f"the binned means have no columns {missing}")
    area = binned["cell_area"].to_numpy(dtype=float)
    covered = binned["samples"].to_numpy() > 0
    for column in columns:
        covered &= np.isfinite(binned[column].to_numpy(dtype=float))
    total_area = np.nansum(area)
    summary = {
        "cells": int(covered.sum()),
        "area_fraction": (
            float(area[covered].sum() / total_area) if total_area > 0 else np.nan
        ),
    }
    for column in columns:
        summary[column] = (
            float(
                np.average(
                    binned[column].to_numpy(dtype=float)[covered], weights=area[covered]
                )
            )
            if covered.any()
            else np.nan
        )
    return pd.Series(summary)
