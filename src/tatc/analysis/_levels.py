"""
The vertical levels of fields (see `tatc.analysis.field_sampling`): the
dimension that they are along, a level or a weighted total of them, and their
heights.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import numpy as np
import pandas as pd

from ..utils._grids import FieldGrid
from ._fields import sample_values

_METERS = {
    **dict.fromkeys(("m", "meter", "meters", "metre", "metres", "gpm"), 1.0),
    **dict.fromkeys(("geopotential meter", "geopotential metre"), 1.0),
    **dict.fromkeys(("geopotential meters", "geopotential metres"), 1.0),
    **dict.fromkeys(("km", "kilometer", "kilometers"), 1e3),
    **dict.fromkeys(("kilometre", "kilometres"), 1e3),
}
"""The units of heights, and their lengths (meters)."""


def get_vertical_dimension(
    field: Any, grid: FieldGrid, time_dim: str, dimensions: Mapping[str, str]
) -> str | None:
    """
    Gets the vertical dimension of a field: its dimension besides time and
    those of its grid (named `level` of the dimensions, if given), or `None`
    if it has none.
    """
    other = [dim for dim in field.dims if dim != time_dim and dim not in grid.dims]
    given = dimensions.get("level")
    if given is not None:
        if given not in other:
            raise ValueError(f"the field has no vertical dimension named {given!r}")
        other.remove(given)
    if other and (given is not None or len(other) > 1):
        raise ValueError(
            "the field must have no dimensions besides time, those of its grid "
            + f"{grid.dims}, and a vertical dimension, not {other}: select them first"
        )
    return given or (str(other[0]) if other else None)


def _select_level(field: Any, vertical: str, level: float) -> Any:
    """
    Selects a level of a field: the values at a value of its vertical
    coordinate, interpolated linearly between the levels around it (`NaN`
    beyond its levels), or at a position (from zero) among levels without a
    coordinate.
    """
    coordinate = field[vertical].to_numpy()
    if vertical not in field.coords:
        # (so that the levels selected keep their positions)
        field = field.assign_coords({vertical: coordinate})
    if np.any(coordinate == level):
        return field.sel({vertical: level})
    below, above = coordinate[coordinate < level], coordinate[coordinate > level]
    if len(below) and len(above):
        # (the others need not be read)
        field = field.sel({vertical: [below.max(), above.min()]})
    return field.interp({vertical: level})


def _get_weights(weights: Any, field: Any, vertical: str, count: int) -> np.ndarray:
    """
    Gets the weights of a field's levels: along its vertical dimension (by
    its coordinate, if the weights have one), for every observation or along
    a dimension `observation` (in the order of the observations), with shape
    (levels,) or (observations, levels).
    """
    other = set(weights.dims) - {vertical, "observation"}
    if vertical not in weights.dims or other:
        raise ValueError(
            f"weights must be over the field's vertical dimension {vertical!r} "
            + f"(and optionally 'observation'), not {tuple(weights.dims)}"
        )
    if vertical in weights.coords:
        weights = weights.sel({vertical: field[vertical].to_numpy()})
    elif weights.sizes[vertical] != field.sizes[vertical]:
        raise ValueError(
            f"weights must have the {field.sizes[vertical]} levels of the field"
        )
    if "observation" in weights.dims:
        if weights.sizes["observation"] != count:
            raise ValueError(
                f"weights must have the {count} observations along 'observation'"
            )
        return weights.transpose("observation", vertical).to_numpy().astype(float)
    return weights.to_numpy().astype(float)


def _weigh_field(field: Any, vertical: str, weights: np.ndarray, time_dim: str) -> Any:
    """
    Sums the levels of a field weighted by their weights (see
    `weigh_levels`), over the levels with values, as a field without its
    vertical dimension. Reads the levels of one time step at once.
    """
    # pylint: disable=import-outside-toplevel
    import xarray as xr

    weight = xr.DataArray(weights, dims=vertical)
    totals = []
    for step in range(field.sizes[time_dim]):
        levels = field.isel({time_dim: slice(step, step + 1)}).load()
        total = levels.fillna(0).dot(weight, dim=vertical)
        totals.append(total.where(levels.notnull().any(vertical)))
    result = xr.concat(totals, dim=time_dim, coords="minimal", compat="override")
    return result.assign_attrs(field.attrs).rename(field.name)


def reduce_levels(
    field: Any,
    vertical: str | None,
    level: float | None,
    weights: Any,
    count: int,
    time_dim: str,
) -> tuple[Any, np.ndarray | None]:
    """
    Reduces the levels of a field (see `tatc.analysis.sample_field`), if it has
    any, to the one selected, or by weights to their total.

    Args:
        field (xarray.DataArray): The field.
        vertical (str | None): Its vertical dimension, if any.
        level (float | None): The level to select, if any.
        weights (xarray.DataArray | None): The weights of the levels, if any.
        count (int): The number of observations.
        time_dim (str): The time dimension of the field.

    Returns:
        tuple[xarray.DataArray, numpy.ndarray | None]: the field without
            levels, and `None`; or with its levels, and the weights of each
            observation (with shape (observations, levels)) by which to sum
            their samples (see `weigh_levels`), of weights that vary by
            observation
    """
    if vertical is None:
        if level is not None or weights is not None:
            raise ValueError(
                "a level or weights need a field with a vertical dimension"
            )
        return field, None
    if level is not None:
        if weights is not None:
            raise ValueError("give a level or weights, not both")
        return _select_level(field, vertical, level), None
    if weights is None:
        raise ValueError(
            f"the field has a vertical dimension {vertical!r}: give a level or "
            + "weights to sample it (or see sample_profiles)"
        )
    level_weights = _get_weights(weights, field, vertical, count)
    if level_weights.ndim == 1:
        # weights of the levels alone: the weighted column, sampled by any method
        return _weigh_field(field, vertical, level_weights, time_dim), None
    return field, level_weights


def weigh_levels(values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """
    Sums the values of levels (with shape (observations, levels)) weighted by
    their weights, over the levels with values (as of pressure levels below
    the ground), or `NaN` if none has a value.
    """
    weights = np.broadcast_to(weights, values.shape)
    finite = np.isfinite(values)
    total = np.sum(np.where(finite, weights * values, 0), axis=1)
    return np.where(np.any(finite, axis=1), total, np.nan)


def get_meters(heights: Any) -> float | None:
    """
    Gets the length (meters) of the units of heights (of a field's levels),
    by their attribute `units` (meters without it), or `None` if they are not
    of length (or have the standard name of a pressure).
    """
    units = str(heights.attrs.get("units", "")).strip().lower()
    if "pressure" in str(heights.attrs.get("standard_name", "")):
        return None
    return _METERS.get(units) if units else 1.0


def describe_units(heights: Any) -> str:
    """
    Describes heights (of a field's levels) by their name and units.
    """
    units = str(heights.attrs.get("units", "")).strip()
    return f"{heights.name or 'heights'!r} (units {units!r})"


def sample_level_heights(
    heights: Any,
    field: Any,
    vertical: str,
    times: pd.Series,
    positions: np.ndarray,
    method: str,
    dimensions: Mapping[str, str],
) -> np.ndarray:
    """
    Gets the heights of a field's levels at times and positions (see
    `sample_profiles`): those of `heights`, over the vertical dimension alone
    or sampled as the field, or else the field's vertical coordinate. Raises
    a `ValueError` if their units are not of length.
    """
    count = len(positions)
    if heights is None:
        heights = field[vertical]
    meters = get_meters(heights)
    if meters is None:
        raise ValueError(
            f"{describe_units(heights)} does not give the heights of the "
            "field's levels in meters, at which to sample points with heights: "
            "give them as `heights` (such as the geopotential height), or "
            "at='levels' to sample every level"
        )
    if set(heights.dims) == {vertical}:
        values = heights.sel({vertical: field[vertical].to_numpy()}).to_numpy()
        values = values.astype(float) * meters
        return np.broadcast_to(values, (count, len(values))).copy()
    sampled = sample_values(
        heights, times, positions[:, 0], positions[:, 1], method, dimensions
    )
    return np.reshape(sampled, (count, -1)) * meters


def interpolate_heights(
    heights: np.ndarray, values: np.ndarray, target: np.ndarray
) -> np.ndarray:
    """
    Interpolates values linearly in height at target heights, for each row of
    heights and values (with shape (rows, levels), in any order of height,
    as of levels from the top down), with `NaN` beyond each row's heights.
    """
    heights = np.where(np.isfinite(values), heights, np.nan)
    order = np.argsort(np.where(np.isfinite(heights), heights, np.inf), axis=1)
    heights = np.take_along_axis(heights, order, axis=1)
    values = np.take_along_axis(values, order, axis=1)
    count = np.sum(np.isfinite(heights), axis=1)
    target = target[:, None]
    above = np.sum(heights < target, axis=1)
    # a target at the lowest height is between it and the next
    above = np.where((above == 0) & (heights[:, 0] == target[:, 0]), 1, above)
    valid = (above > 0) & (above < np.maximum(count, 1)) | (
        (count == 1) & (heights[:, 0] == target[:, 0])
    )
    upper = np.clip(above, 1, heights.shape[1] - 1) if heights.shape[1] > 1 else 0
    lower = np.maximum(upper - 1, 0) if heights.shape[1] > 1 else 0
    rows = np.arange(len(heights))
    h_low, h_high = heights[rows, lower], heights[rows, upper]
    v_low, v_high = values[rows, lower], values[rows, upper]
    with np.errstate(invalid="ignore", divide="ignore"):
        share = np.where(h_high > h_low, (target[:, 0] - h_low) / (h_high - h_low), 0)
    # (at the height of a level, whatever the next level's value, if any)
    result = np.where(share == 0, v_low, v_low + share * (v_high - v_low))
    return np.where(valid, result, np.nan)
