"""
Plots of the distributions of TAT-C results (with matplotlib and cartopy,
optional dependencies imported when a plot is drawn): a map of a statistic of
targets (such as their revisits or latencies) above the shares of targets in
its bins, colored alike, with a summary of it; the cumulative distributions of
values (such as of several constellations, or of a nature run and its
observations); and the distribution of samples in local solar time of day.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from datetime import timedelta
from typing import Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd

from .._core.results import get_observation_times
from .._core.time import get_local_solar_hours
from ._common import (
    COLORS,
    GRAY,
    INK,
    get_first_color,
    get_group_colors,
    get_numbers,
    get_positions,
    get_unit_name,
    get_value_label,
    import_pyplot,
    is_duration,
)
from ._layers import ResultLayer
from .maps import _get_center, create_map, get_projection

Statistic = Literal["mean", "harmonic mean", "median"]
"""The statistics that summarize the values of targets."""

_STATISTICS = ("mean", "harmonic mean", "median")
"""The names of the statistics that summarize the values of targets."""

_END = 0.05
"""The length of each end of a colorbar for values beyond its bins, as a share
of that of the bins."""

_UNNAMED = object()
"""The name of one set of values (or observations), not given by name."""


def _summarize(values: np.ndarray, weights: np.ndarray, statistic: str) -> float:
    """
    Summarizes values (finite ones, with their weights): their mean, their
    harmonic mean (of the positive values, as of revisits averaged as
    rates), or their median.
    """
    if statistic not in _STATISTICS:
        raise ValueError(
            f"unknown statistic {statistic!r} (mean, harmonic mean, or median)"
        )
    # of values of weight and, of a harmonic mean, the positive ones (as rates)
    counted = weights > 0
    if statistic == "harmonic mean":
        counted &= values > 0
    weights, values = weights[counted], values[counted]
    if len(values) == 0:
        return float("nan")  # without values of weight
    if statistic == "mean":
        return float(np.sum(weights * values) / np.sum(weights))
    if statistic == "harmonic mean":
        return float(np.sum(weights) / np.sum(weights / values))
    order = np.argsort(values)
    values = values[order]
    cumulative = np.cumsum(weights[order]) / np.sum(weights)
    # (half of the weight, but for rounding)
    k = int(np.searchsorted(cumulative, 0.5 - 1e-9))
    if cumulative[k] <= 0.5 + 1e-9 and k + 1 < len(values):
        # between the halves of the weight, their midpoint
        return float((values[k] + values[k + 1]) / 2)
    return float(values[k])


def _bins(values: np.ndarray, bins: int | Sequence[float]) -> np.ndarray:
    """Gets the edges of bins: given, or a number of them of round values."""
    if isinstance(bins, (int, np.integer)):
        if bins < 1:
            raise ValueError(f"bins must be positive, not {bins}")
    else:
        edges = np.asarray(bins, dtype=float)
        if edges.ndim != 1 or len(edges) < 2 or not np.all(np.diff(edges) > 0):
            raise ValueError("bins needs at least 2 increasing edges")
        return edges
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.ticker import MaxNLocator

    low, high = (values.min(), values.max()) if len(values) else (0.0, 1.0)
    if high <= low:
        high = low + 1.0
    edges = MaxNLocator(nbins=int(bins), min_n_ticks=2).tick_values(low, high)
    first = max(int(np.searchsorted(edges, low, side="right")) - 1, 0)
    last = int(np.searchsorted(edges, high, side="left"))
    return edges[first : last + 1]


def _percent(share: float) -> str:
    """Gets a share as a percentage, of shares less than 1% but not 0 as <1%."""
    return "<1%" if 0 < share < 0.005 else f"{share:.0%}"


def _in_sentence(name: str) -> str:
    """Gets a name in lower case, but for acronyms (such as GDOP)."""
    return " ".join(
        word if word[1:] != word[1:].lower() else word.lower()
        for word in name.split(" ")
    )


def _extend(values: np.ndarray, edges: np.ndarray) -> str:
    """Gets the ends of a colorbar of bins beyond which values are."""
    below = bool(np.any(values < edges[0]))
    above = bool(np.any(values > edges[-1]))
    return {(False, False): "neither", (True, False): "min"}.get(
        (below, above), "max" if not below else "both"
    )


def plot_statistic_map(
    results: gpd.GeoDataFrame,
    column: str = "revisit",
    *,
    unit: timedelta = timedelta(hours=1),
    bins: int | Sequence[float] = 8,
    statistic: Statistic | None = "mean",
    weights: str | None = None,
    label: str | None = None,
    cmap: Any = "viridis",
    projection: str | Any = "robinson",
    center: tuple[float, float] | None = None,
    extent: Any = None,
    title: str | None = None,
    figsize: tuple[float, float] = (8, 6.5),
    **kwargs,
) -> Any:
    """
    Plots a statistic of targets (such as their revisits, from
    `reduce_observations`, or their latencies, from `reduce_latencies`): a map
    of the targets above the shares of targets in the bins of the statistic,
    each colored as its bin, and a colorbar of the bins. The title summarizes
    the statistic (such as the harmonic mean of revisits, which averages them
    as rates, or the median latency), with the share of targets without a
    value (such as those never observed, shown in a neutral color).

    Ground stations or other layers can be added to the map, the first axes
    of the figure (see `plot_stations`).

    Args:
        results (geopandas.GeoDataFrame): The statistics of the targets.
        column (str): The column of the statistic.
        unit (datetime.timedelta): The unit of durations.
        bins (int | Sequence[float]): The number of bins (with round edges
            spanning the values), or their edges (values beyond which are
            counted in, and colored as, the outer bins).
        statistic (str | None): The statistic that summarizes the targets
            (`"mean"`, `"harmonic mean"`, or `"median"`), or `None` for none.
        weights (str | None): The column of the weights of the targets (such
            as their areas; finite, not negative, and not all zero), or `None`
            for equal weights (as of points of equal spacing).
        label (str | None): The label of the statistic, or `None` for the
            name of the column (with the unit of durations).
        cmap (str | matplotlib.colors.Colormap): The colors of the bins.
        projection (str | cartopy.crs.Projection): The projection of the map
            (see `create_map`).
        center (tuple[float, float] | None): The longitude and latitude
            (degrees) of the center of the map, or `None` (see `create_map`).
        extent (tuple | shapely.Geometry | geopandas.GeoDataFrame | None):
            The extent of the map (see `create_map`), or `None` for the globe.
        title (str | None): The title of the figure, or `None` for the
            summary of the statistic.
        figsize (tuple[float, float]): The size (inches) of the figure.
        **kwargs: The styles of the targets on the map (such as
            `markersize` or `edgecolor`), as of
            `geopandas.GeoDataFrame.plot`.

    Returns:
        matplotlib.figure.Figure: the figure, with the axes of the map, of
            the shares of the bins, and of the colorbar
    """
    plt = import_pyplot()
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.colors import BoundaryNorm

    for required in (column, weights):
        if required is not None and required not in results.columns:
            raise ValueError(f"the results have no column {required!r}")
    if statistic is not None and statistic not in _STATISTICS:
        raise ValueError(
            f"unknown statistic {statistic!r} (mean, harmonic mean, or median)"
        )
    values = get_numbers(results[column], unit)
    weight = (
        np.ones(len(results))
        if weights is None
        else results[weights].to_numpy(dtype=float)
    )
    if weights is not None:
        if not np.isfinite(weight).all() or np.any(weight < 0):
            raise ValueError(f"the weights ({weights}) must be finite and not negative")
        if len(weight) and np.sum(weight) <= 0:
            raise ValueError(f"the weights ({weights}) must not all be zero")
    has_value = np.isfinite(values)
    edges = _bins(values[has_value], bins)
    colormap = plt.get_cmap(cmap)
    norm = BoundaryNorm(edges, colormap.N)
    label = get_value_label(label, column, results[column], unit)
    layer = ResultLayer(
        results, column, unit=unit, cmap=colormap, norm=norm, style=kwargs
    )

    figure = plt.figure(figsize=figsize, layout="constrained")
    grid = figure.add_gridspec(3, 1, height_ratios=[3, 0.9, 0.12])
    if isinstance(projection, str):
        projection = get_projection(projection, _get_center(extent, projection, center))
    map_ax = figure.add_subplot(grid[0], projection=projection)
    create_map(extent, ax=map_ax)
    layer.project(map_ax.projection)
    layer.draw(map_ax)
    layer.add_key(map_ax, colorbar=False)

    share_ax = figure.add_subplot(grid[1])
    total = np.sum(weight)
    sums, _ = np.histogram(
        np.clip(values[has_value], edges[0], edges[-1]),
        bins=edges,
        weights=weight[has_value],
    )
    shares = sums / total if total > 0 else np.zeros(len(sums))
    centers = (edges[:-1] + edges[1:]) / 2
    bars = share_ax.bar(
        centers,
        shares,
        width=np.diff(edges) * 0.92,
        color=colormap(norm(centers)),
    )
    share_ax.bar_label(bars, labels=[_percent(share) for share in shares], fontsize=8)
    # each bin above its colors, within the ends of the colorbar beyond the bins
    extend = _extend(values[has_value], edges)
    end = _END * (edges[-1] - edges[0])
    share_ax.set_xlim(
        edges[0] - (end if extend in ("min", "both") else 0.0),
        edges[-1] + (end if extend in ("max", "both") else 0.0),
    )
    share_ax.axis("off")

    colorbar_ax = figure.add_subplot(grid[2])
    colorbar = figure.colorbar(
        plt.cm.ScalarMappable(norm=norm, cmap=colormap),
        cax=colorbar_ax,
        orientation="horizontal",
        ticks=edges,
        spacing="proportional",
        extend=extend,
        extendfrac=_END,
    )
    colorbar.set_label(label)

    if title is None:
        parts = []
        summary = (
            _summarize(values[has_value], weight[has_value], statistic)
            if statistic is not None and has_value.any()
            else float("nan")
        )
        if np.isfinite(summary):
            name = (label or column).split(" (")[0]
            unit_text = (
                f" {get_unit_name(unit)}" if is_duration(results[column]) else ""
            )
            parts.append(
                f"{statistic.capitalize()} {_in_sentence(name)}: {summary:.3g}{unit_text}"
            )
        if not has_value.all() and total > 0:
            parts.append(
                f"{_percent(np.sum(weight[~has_value]) / total)} of targets "
                "without a value"
            )
        title = "; ".join(parts) if parts else None
    if title:
        figure.suptitle(title, fontsize=10)
    return figure


def _series(values: Any | Mapping[str, Any]) -> dict[Any, pd.Series]:
    """Gets series of values, by name: given by name, or one (unnamed)."""
    if isinstance(values, Mapping):
        return {key: pd.Series(value) for key, value in values.items()}
    return {_UNNAMED: pd.Series(values)}


def _colors_of_sets(
    names: list, colors: str | Sequence[str] | Mapping[Any, str]
) -> dict:
    """Gets the colors of sets, by name: the first color of one unnamed set."""
    if names == [_UNNAMED]:
        return {_UNNAMED: get_first_color(colors)}
    return get_group_colors(names, colors)


def _legend_label(name: Any) -> str | None:
    """Gets the label of a set of values in a legend, or none if unnamed."""
    return None if name is _UNNAMED else str(name)


def plot_cdf(
    values: Any | Mapping[str, Any],
    *,
    unit: timedelta = timedelta(hours=1),
    quantiles: Sequence[float] = (),
    label: str | None = None,
    colors: str | Sequence[str] | Mapping[str, str] = COLORS,
    legend: str | None = "lower right",
    ax: Any = None,
) -> Any:
    """
    Plots the cumulative distributions of values (such as the revisits of
    targets, or the latencies of observations): the share of values at most
    each value, without those missing, of one set of values or of several
    (such as of constellations, or of a nature run and its observations), with
    lines at quantiles.

    Args:
        values (Sequence | pandas.Series | Mapping): The values (numbers or
            durations), or those of each name.
        unit (datetime.timedelta): The unit of durations.
        quantiles (Sequence[float]): The quantiles (such as 0.9) marked on
            each distribution.
        label (str | None): The label of the values, or `None` for the name
            of a series (with the unit of durations).
        colors (str | Sequence[str] | Mapping): The colors of the distributions, in
            order (or by name).
        legend (str | None): The location of the legend of several
            distributions, or `None` for none.
        ax (matplotlib.axes.Axes | None): The axes, or `None` for those of a
            new figure.

    Returns:
        matplotlib.axes.Axes: the axes
    """
    series = _series(values)
    durations = {is_duration(value) for value in series.values() if len(value)}
    if len(durations) > 1:
        raise ValueError("the sets of values are durations and other numbers")
    group_colors = _colors_of_sets(list(series), colors)
    if ax is None:
        _, ax = import_pyplot().subplots(figsize=(7, 3.5), layout="constrained")
    for name, value in series.items():
        numbers = np.sort(get_numbers(value, unit))
        numbers = numbers[np.isfinite(numbers)]
        if len(numbers) == 0:
            continue
        shares = np.arange(1, len(numbers) + 1) / len(numbers)
        color = group_colors[name]
        ax.step(
            np.concatenate([[numbers[0]], numbers]),
            np.concatenate([[0.0], shares]),
            where="post",
            color=color,
            lw=1.6,
            label=_legend_label(name),
        )
        for quantile in quantiles:
            at = float(np.quantile(numbers, quantile))
            ax.plot([at, at], [0, quantile], color=color, lw=0.8, ls="--")
            ax.annotate(
                f"p{quantile * 100:g}: {at:.3g}",
                (at, quantile),
                xytext=(-4, 2),
                textcoords="offset points",
                ha="right",
                fontsize=7,
                color=INK,
            )
    first = next(iter(series.values()), pd.Series(dtype=float))
    name = first.name if isinstance(first.name, str) else None
    ax.set(ylim=(0, 1.02), ylabel="Share of values")
    ax.set_xlabel(get_value_label(label, name, first, unit) or "")
    ax.grid(True, axis="y", color="#e6e6e3", lw=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    if legend is not None and len(series) > 1:
        ax.legend(loc=legend, fontsize=8, frameon=False)
    return ax


def _local_hours(observations: pd.DataFrame, time_column: str | None) -> np.ndarray:
    """
    Gets the local (mean solar) times of day (hours) of observations: the
    universal time plus the longitude (15 degrees per hour).
    """
    times = get_observation_times(observations, time_column)
    longitudes, _ = get_positions(observations)
    return get_local_solar_hours(times, longitudes)


def plot_local_times(
    observations: gpd.GeoDataFrame | Mapping[str, gpd.GeoDataFrame],
    *,
    bins: int = 24,
    time_column: str | None = None,
    colors: str | Sequence[str] | Mapping[str, str] = COLORS,
    legend: str | None = "upper right",
    ax: Any = None,
) -> Any:
    """
    Plots the distribution of observations in local (mean solar) time of day
    on a clock: the share of observations in each of `bins` intervals of the
    day, with midnight at the top and noon at the bottom, of one set of
    observations or of several (such as of satellites in different orbits).
    A field with a daily cycle needs to be sampled across the day (see
    `compute_local_time_coverage`). The local time of an observation is the
    universal time plus its longitude (15 degrees per hour).

    Args:
        observations (geopandas.GeoDataFrame | Mapping): The observations,
            or those of each name.
        bins (int): The number of intervals of the day.
        time_column (str | None): The column of the times of the
            observations, or `None` for the first of `epoch`, `time`, or
            `closest_time`, or else the midpoint of `start` and `end`.
        colors (str | Sequence[str] | Mapping): The colors of the sets of
            observations, in order (or by name).
        legend (str | None): The location of the legend of several sets, or
            `None` for none.
        ax (matplotlib.projections.polar.PolarAxes | None): The polar axes,
            or `None` for those of a new figure.

    Returns:
        matplotlib.projections.polar.PolarAxes: the axes
    """
    if bins < 1:
        raise ValueError(f"bins must be positive, not {bins}")
    if ax is None:
        _, ax = import_pyplot().subplots(
            figsize=(4.5, 4.5), subplot_kw={"projection": "polar"}, layout="constrained"
        )
    if not isinstance(observations, Mapping):
        observations = {_UNNAMED: observations}
    group_colors = _colors_of_sets(list(observations), colors)
    edges = np.linspace(0, 24, bins + 1)
    angles = np.radians(edges / 24 * 360)
    for name, frame in observations.items():
        hours = _local_hours(frame, time_column)
        hours = hours[np.isfinite(hours)]
        if len(hours) == 0:
            continue
        shares, _ = np.histogram(hours, bins=edges)
        shares = shares / len(hours)
        color = group_colors[name]
        ax.bar(
            angles[:-1],
            shares,
            width=np.diff(angles),
            align="edge",
            color=color,
            alpha=0.35 if len(observations) > 1 else 0.8,
            edgecolor=color,
            linewidth=0.8,
            label=_legend_label(name),
        )
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ticks = np.arange(0, 24, 3)
    ax.set_xticks(np.radians(ticks / 24 * 360), [f"{hour:02d}:00" for hour in ticks])
    ax.tick_params(axis="x", labelsize=8)
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.ticker import MaxNLocator, PercentFormatter

    ax.yaxis.set_major_locator(MaxNLocator(nbins=3))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_rlabel_position(45)
    ax.tick_params(axis="y", labelsize=7, labelcolor=GRAY)
    ax.set_title("Local solar time", fontsize=10)
    if legend is not None and len(observations) > 1:
        ax.legend(loc=legend, fontsize=8, frameon=False, bbox_to_anchor=(1.15, 1.1))
    return ax
