"""
Shared parts of the plots of TAT-C results: the optional imports of
matplotlib and cartopy, the colors of the plots, and the conversion of the
values and times of the columns of results.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from datetime import timedelta
from typing import Any

import numpy as np
import pandas as pd

COLORS = (
    "#2a78d6",
    "#eb6834",
    "#1baf7a",
    "#eda100",
    "#8f5bd6",
    "#d6457a",
    "#5aa8b0",
    "#8a6b4f",
)
"""The colors of groups (such as satellites), in order."""

INK = "#2b2b29"
"""The color of text, markers of stations, and tracks without groups."""

GRAY = "#8a8a86"
"""The color of coastlines and references (such as quantiles)."""

LAND = "#efeeea"
"""The color of land, when it is drawn."""

MISSING = "#c9c8c3"
"""The color of targets without a value (such as a revisit, if unobserved)."""

_INSTALL = "plots require matplotlib and cartopy (pip install tatc[visualization])"

_UNIT_NAMES = {
    timedelta(days=1): "day",
    timedelta(hours=1): "hr",
    timedelta(minutes=1): "min",
    timedelta(seconds=1): "s",
}
"""The names of common units of durations."""


def _pyplot() -> Any:
    """Imports matplotlib's pyplot, which plots need."""
    try:
        # pylint: disable-next=import-outside-toplevel
        import matplotlib.pyplot as plt
    except ImportError as error:
        raise ImportError(_INSTALL) from error
    return plt


def _crs() -> Any:
    """Imports cartopy's coordinate reference systems, which maps need."""
    try:
        # pylint: disable-next=import-outside-toplevel
        import cartopy.crs as ccrs
    except ImportError as error:
        raise ImportError(_INSTALL) from error
    return ccrs


def _unit_name(unit: timedelta) -> str:
    """Gets the name of a unit of durations (such as `hr`)."""
    if unit in _UNIT_NAMES:
        return _UNIT_NAMES[unit]
    return f"{unit.total_seconds():g} s"


def _is_duration(values: pd.Series) -> bool:
    return pd.api.types.is_timedelta64_dtype(values)


def _values(values: Any, unit: timedelta) -> np.ndarray:
    """
    Gets numbers of values: durations in a unit (missing as `NaN`), or other
    numbers as they are.
    """
    series = pd.Series(values) if not isinstance(values, pd.Series) else values
    if _is_duration(series):
        return (series / pd.Timedelta(unit)).to_numpy(dtype=float)
    if pd.api.types.is_datetime64_any_dtype(series):
        raise ValueError("times cannot be plotted as values (subtract a time first)")
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)


def _label(
    label: str | None, column: str | None, values: Any, unit: timedelta
) -> str | None:
    """
    Gets the label of a column's values: the given one or, by default, the
    column's name (as a phrase), with the unit of durations.
    """
    if label is not None:
        return label
    if column is None:
        return None
    text = column.replace("_", " ")
    text = text[:1].upper() + text[1:]
    if _is_duration(pd.Series(values) if not isinstance(values, pd.Series) else values):
        return f"{text} ({_unit_name(unit)})"
    return text


def _distinct(values: pd.Series) -> list:
    """Gets the distinct values of a column, sorted if they can be."""
    distinct = list(pd.unique(values.dropna()))
    try:
        return sorted(distinct)
    except TypeError:
        return distinct


def _group_colors(
    groups: Sequence, colors: Sequence[str] | Mapping[Any, str]
) -> dict[Any, str]:
    """Gets the color of each group: given by group, or in order."""
    if isinstance(colors, Mapping):
        missing = [group for group in groups if group not in colors]
        if missing:
            raise ValueError(f"colors has no color of the groups {missing}")
        return {group: colors[group] for group in groups}
    return {group: colors[k % len(colors)] for k, group in enumerate(groups)}


def _name(names: Mapping[Any, str] | Callable[[Any], str] | None, value: Any) -> str:
    """Gets the name of a group, as given, or its value."""
    if names is None:
        return str(value)
    if callable(names):
        return names(value)
    return names.get(value, str(value))


def _times(frame: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    """
    Gets the periods of the rows of results: from `start` to `end`, if
    given, or else at the instant of `time` (or `epoch`).
    """
    if "start" in frame.columns and "end" in frame.columns:
        return (
            pd.to_datetime(frame["start"], utc=True),
            pd.to_datetime(frame["end"], utc=True),
        )
    for column in ("time", "epoch"):
        if column in frame.columns:
            times = pd.to_datetime(frame[column], utc=True)
            return times, times
    raise ValueError("the results have no times (time, epoch, or start and end)")


def _positions(frame: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the longitudes and latitudes (degrees) of results: of their
    `position` (as of the soundings of limb sounders and occultations, whose
    geometry is a profile of points), if given, or else of their points, or
    the representative points of other geometries.
    """
    if "position" in frame.columns:
        points = frame["position"]
        return (
            np.array([np.nan if p is None else p.x for p in points], dtype=float),
            np.array([np.nan if p is None else p.y for p in points], dtype=float),
        )
    points = frame.geometry.representative_point()
    return points.x.to_numpy(dtype=float), points.y.to_numpy(dtype=float)
