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

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry.base import BaseGeometry

from .._core.results import TIME_COLUMNS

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
"""The colors of groups (such as satellites, or designs), in order."""

INK = "#2b2b29"
"""
The color of text, markers of stations, tracks without groups, and the rings
of efficient designs.
"""

GRAY = "#8a8a86"
"""
The color of coastlines and references (such as quantiles, and lines of equal
values).
"""

LAND = "#efeeea"
"""The color of land, when it is drawn."""

WATER = "#d3dfe8"
"""The color of rivers and lakes, when they are drawn."""

MISSING = "#c9c8c3"
"""The color of targets without a value (such as a revisit, if unobserved)."""

_INSTALL = 'plots require matplotlib and cartopy (pip install "tatc[visualization]")'

_UNIT_NAMES = {
    timedelta(days=1): "day",
    timedelta(hours=1): "hr",
    timedelta(minutes=1): "min",
    timedelta(seconds=1): "s",
}
"""The names of common units of durations."""


def import_pyplot() -> Any:
    """Imports matplotlib's pyplot, which plots need."""
    try:
        # pylint: disable-next=import-outside-toplevel
        import matplotlib.pyplot as plt
    except ImportError as error:
        raise ImportError(_INSTALL) from error
    return plt


def import_cartopy_crs() -> Any:
    """Imports cartopy's coordinate reference systems, which maps need."""
    try:
        # pylint: disable-next=import-outside-toplevel
        import cartopy.crs as ccrs
    except ImportError as error:
        raise ImportError(_INSTALL) from error
    return ccrs


def get_unit_name(unit: timedelta) -> str:
    """Gets the name of a unit of durations (such as `hr`)."""
    if unit in _UNIT_NAMES:
        return _UNIT_NAMES[unit]
    return f"{unit.total_seconds():g} s"


def _as_series(values: Any) -> pd.Series:
    """
    Gets values as a series, those held as objects (such as durations after a
    concatenation) in the type they are of.
    """
    series = values if isinstance(values, pd.Series) else pd.Series(values)
    return series.infer_objects() if series.dtype == object else series


def is_duration(values: Any) -> bool:
    """`True` if values are durations."""
    return pd.api.types.is_timedelta64_dtype(_as_series(values))


def get_numbers(values: Any, unit: timedelta) -> np.ndarray:
    """
    Gets numbers of values: durations in a unit (missing as `NaN`), or other
    numbers as they are.
    """
    series = _as_series(values)
    if is_duration(series):
        return (series / pd.Timedelta(unit)).to_numpy(dtype=float)
    if pd.api.types.is_datetime64_any_dtype(series):
        raise ValueError("times cannot be plotted as values (subtract a time first)")
    try:
        return pd.to_numeric(series, errors="raise").to_numpy(dtype=float)
    except (ValueError, TypeError) as error:
        name = f" of {series.name!r}" if series.name is not None else ""
        raise ValueError(
            f"the values{name} are not numbers or durations "
            "(to color results by group, see by)"
        ) from error


def get_value_label(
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
    text = str(column).replace("_", " ")
    text = text[:1].upper() + text[1:]
    if is_duration(values):
        return f"{text} ({get_unit_name(unit)})"
    return text


def distinct_values(values: pd.Series) -> list:
    """
    Gets the distinct values of a column, sorted if they can be (those of an
    ordered categorical column, in the order of its categories).
    """
    if isinstance(values.dtype, pd.CategoricalDtype) and values.dtype.ordered:
        present = set(values.dropna())
        return [value for value in values.dtype.categories if value in present]
    distinct = list(pd.unique(values.dropna()))
    try:
        return sorted(distinct)
    except TypeError:
        return distinct


_ALIASES = {
    "c": "color",
    "ec": "edgecolor",
    "edgecolors": "edgecolor",
    "fc": "facecolor",
    "facecolors": "facecolor",
    "lw": "linewidth",
    "linewidths": "linewidth",
    "ls": "linestyle",
    "linestyles": "linestyle",
    "ms": "markersize",
}
"""The full names of the short (and plural) names of matplotlib's styles."""


def get_full_styles(style: Mapping[str, Any]) -> dict[str, Any]:
    """
    Gets styles by their full names (such as `linewidth` for `lw`), so that
    defaults and checks of styles find them.
    """
    styles = {}
    for key, value in style.items():
        full = _ALIASES.get(key, key)
        if full in styles:
            raise ValueError(f"{key} and {full} name the same style; give one")
        styles[full] = value
    return styles


def get_first_color(colors: str | Sequence[str] | Mapping[Any, str]) -> str:
    """Gets the first of colors (one, in order, or by group)."""
    if isinstance(colors, str):
        return colors
    if len(colors) == 0:
        raise ValueError("colors needs at least one color")
    if isinstance(colors, Mapping):
        return next(iter(colors.values()))
    return colors[0]


def get_group_colors(
    groups: Sequence, colors: str | Sequence[str] | Mapping[Any, str]
) -> dict[Any, str]:
    """Gets the color of each group: given by group, in order, or one of all."""
    if isinstance(colors, str):
        colors = (colors,)
    if len(colors) == 0:
        raise ValueError("colors needs at least one color")
    if isinstance(colors, Mapping):
        missing = [group for group in groups if group not in colors]
        if missing:
            raise ValueError(f"colors has no color of the groups {missing}")
        return {group: colors[group] for group in groups}
    return {group: colors[k % len(colors)] for k, group in enumerate(groups)}


def add_legend(ax: Any, handles: Sequence[Any], loc: str) -> Any:
    """
    Adds entries to the legend of axes (a new one, or that of earlier
    layers, whose entries are kept), without repeating a label, on a light
    background.
    """
    entries = []
    legend = ax.get_legend()
    if legend is not None:
        old = getattr(legend, "legend_handles", None)
        if old is None:  # matplotlib before 3.7
            old = legend.legendHandles
        entries = list(zip(old, [text.get_text() for text in legend.get_texts()]))
    labels = {label for _, label in entries}
    for handle in handles:
        if handle.get_label() not in labels:
            entries.append((handle, handle.get_label()))
            labels.add(handle.get_label())
    if not entries:
        return None
    return ax.legend(
        handles=[handle for handle, _ in entries],
        labels=[label for _, label in entries],
        loc=loc,
        fontsize=8,
        # a light background, legible over dense layers
        frameon=True,
        facecolor="white",
        edgecolor="none",
        framealpha=0.8,
    )


def group_name(
    names: Mapping[Any, str] | Callable[[Any], str] | None, value: Any
) -> str:
    """Gets the name of a group, as given, or its value."""
    if names is None:
        return str(value)
    if callable(names):
        return names(value)
    return names.get(value, str(value))


_INSTANTS = TIME_COLUMNS
"""
The columns of the instants of results, in order of preference (as of the
times of observations, see `tatc._core.results.TIME_COLUMNS`).
"""


def get_periods(
    frame: pd.DataFrame, period: tuple[str, str] | None = None
) -> tuple[pd.Series, pd.Series]:
    """
    Gets the periods of the rows of results: from `start` to `end`, if
    given (as an animation shows each result over its period), or else at
    the instant of the first of `epoch`, `time`, or `closest_time` that
    gives one (so that results of different kinds, concatenated, each have
    their own); or, of a `period`, between its columns (such as the `onset`
    and `expires` time of events), without an end (missing) for ever.
    """
    if period is not None:
        first, last = period
        if first not in frame.columns:
            raise ValueError(f"the results have no column {first!r}")
        starts = pd.to_datetime(frame[first], utc=True)
        ends = (
            pd.to_datetime(frame[last], utc=True)
            if last in frame.columns
            else pd.Series(pd.NaT, index=frame.index, dtype="datetime64[ns, UTC]")
        )
        # in nanoseconds, the unit of the latest timestamp (for ever)
        return starts, ends.astype("datetime64[ns, UTC]").fillna(
            pd.Timestamp.max.tz_localize("UTC")
        )
    periods = "start" in frame.columns and "end" in frame.columns
    instants = [column for column in _INSTANTS if column in frame.columns]
    if not periods and not instants:
        raise ValueError(
            "the results have no times (time, epoch, closest_time, or start and end)"
        )
    missing = pd.Series(pd.NaT, index=frame.index, dtype="datetime64[ns, UTC]")
    starts = pd.to_datetime(frame["start"], utc=True) if periods else missing
    ends = pd.to_datetime(frame["end"], utc=True) if periods else missing
    for column in instants:
        times = pd.to_datetime(frame[column], utc=True)
        without = starts.isna() | ends.isna()
        starts = starts.where(~without, times)
        ends = ends.where(~without, times)
    return starts, ends


def to_geographic(frame: Any) -> Any:
    """
    Gets results (a data frame or series of geometries) in longitude and
    latitude: as given, or converted from a projected coordinate system.
    """
    if (
        isinstance(frame, (gpd.GeoDataFrame, gpd.GeoSeries))
        and frame.crs is not None
        and not frame.crs.is_geographic
    ):
        return frame.to_crs("EPSG:4326")
    return frame


def get_positions(frame: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the longitudes and latitudes (degrees) of results: of their
    `position` (as of the soundings of limb sounders and occultations, whose
    geometry is a profile of points), if given, or else of their points, or
    the representative points of other geometries (row by row, so that
    results of different kinds, concatenated, each have their own), in
    longitude and latitude (positions are given in them).
    """
    if "position" not in frame.columns and not isinstance(frame, gpd.GeoDataFrame):
        raise ValueError("the results have no positions (a GeoDataFrame, or position)")
    frame = to_geographic(frame)
    longitudes = np.full(len(frame), np.nan)
    latitudes = np.full(len(frame), np.nan)
    if "position" in frame.columns:
        positions = np.array(
            [p if isinstance(p, BaseGeometry) else None for p in frame["position"]],
            dtype=object,
        )
        given = ~shapely.is_missing(positions) & ~shapely.is_empty(positions)
        longitudes[given] = shapely.get_x(positions[given])
        latitudes[given] = shapely.get_y(positions[given])
    else:
        given = np.zeros(len(frame), dtype=bool)
    if (~given).any() and isinstance(frame, gpd.GeoDataFrame):
        geometries = frame.geometry.to_numpy()[~given]
        shown = ~shapely.is_missing(geometries) & ~shapely.is_empty(geometries)
        points = shapely.point_on_surface(geometries[shown])
        rows = np.nonzero(~given)[0][shown]
        longitudes[rows] = shapely.get_x(points)
        latitudes[rows] = shapely.get_y(points)
    return longitudes, latitudes
