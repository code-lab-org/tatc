"""
Animations of TAT-C results on maps (with matplotlib and cartopy, optional
dependencies imported when an animation is made): the frames of a sequence of
times, each drawing the layers of its time over a base map drawn once (with
the legend or colorbar of the whole sequence), such as the footprints of a
constellation's satellites, the positions of radio occultations, or a field of
a nature run beneath the observations of it.

An animation is shown in a notebook as HTML (`IPython.display.HTML(
animation.to_jshtml())`, which embeds up to `matplotlib.rcParams[
"animation.embed_limit"]` megabytes) or saved as a file (such as
`animation.save("tracks.gif", writer="pillow", fps=10)`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from datetime import datetime, timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from ._common import (
    COLORS,
    MISSING,
    _distinct,
    _group_colors,
    _label,
    _name,
    _pyplot,
    _times,
    _values,
)
from .maps import (
    _add_colorbar,
    _draw,
    _handle,
    _kind,
    _norm,
    _project_frame,
    create_map,
)


def _utc(time: datetime) -> pd.Timestamp:
    """Gets a time in UTC: converted, if aware, or as given, if naive."""
    time = pd.Timestamp(time)
    return time.tz_localize("UTC") if time.tz is None else time.tz_convert("UTC")


def _title(title: str | Callable[[datetime], str] | None, time: datetime) -> str:
    """
    Gets the title of a frame: a format of its time (in UTC), or a function
    of it (as given).
    """
    if title is None:
        return ""
    if callable(title):
        return title(time)
    return _utc(time).strftime(title)


def animate_map(
    draw: Callable[[Any, datetime], None],
    times: Sequence[datetime],
    *,
    title: str | Callable[[datetime], str] | None = "%Y-%m-%d %H:%M UTC",
    interval: float = 100,
    ax: Any = None,
    **kwargs,
) -> Any:
    """
    Animates a map: for each time, draws the layers of that time (with
    `draw`, such as with `plot_map` and `plot_field`) over the base map,
    which is drawn once, and removes them before the next. Legends and
    colorbars of the whole sequence are added to the map (or the figure)
    before the animation; those drawn by a frame (such as by `plot_map`)
    are removed with it, and colorbars should not be (`colorbar=False`).

    Args:
        draw (Callable): The function that draws the layers of a time on the
            map axes, given them and the time.
        times (Sequence[datetime.datetime]): The time of each frame.
        title (str | Callable | None): The title of each frame: a format of
            its time in UTC (see `datetime.datetime.strftime`), a function of
            it, or `None` for none.
        interval (float): The time (milliseconds) between frames.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            new ones (see `create_map`).
        **kwargs: The options of new map axes (see `create_map`).

    Returns:
        matplotlib.animation.FuncAnimation: the animation
    """
    plt = _pyplot()
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.animation import FuncAnimation

    times = list(times)
    if not times:
        raise ValueError("an animation needs at least one time")
    ax = create_map(**kwargs) if ax is None else ax
    base = set(ax.get_children())
    figure = ax.figure

    def update(frame: int) -> list:
        for artist in ax.get_children():
            if artist not in base:
                try:
                    artist.remove()
                except (NotImplementedError, ValueError):
                    artist.set_visible(False)
        draw(ax, times[frame])
        if title is not None:
            ax.set_title(_title(title, times[frame]), fontsize=10)
        return []

    animation = FuncAnimation(
        figure,
        update,
        frames=len(times),
        interval=interval,
        blit=False,
        repeat=True,
    )
    plt.close(figure)
    return animation


def _window(
    starts: pd.Series,
    ends: pd.Series,
    time: pd.Timestamp,
    window: pd.Timedelta,
    trail: pd.Timedelta,
) -> np.ndarray:
    """
    Gets the rows of results whose periods (from `start` to `end`, or an
    instant) overlap the window of a frame, from a trail before its time to
    (before) the end of its window, or to its time (for a window of an
    instant).
    """
    if window > pd.Timedelta(0):
        return ((ends >= time - trail) & (starts < time + window)).to_numpy()
    return ((ends >= time - trail) & (starts <= time)).to_numpy()


def animate_results(
    results: gpd.GeoDataFrame,
    times: Sequence[datetime],
    column: str | None = None,
    *,
    by: str | None = None,
    window: timedelta | None = None,
    trail: timedelta = timedelta(0),
    unit: timedelta = timedelta(hours=1),
    cmap: Any = "viridis",
    vmin: float | None = None,
    vmax: float | None = None,
    norm: Any = None,
    colors: Sequence[str] | Mapping[Any, str] = COLORS,
    names: Mapping[Any, str] | Callable[[Any], str] | None = None,
    label: str | None = None,
    legend: str | None = "lower left",
    colorbar: bool = True,
    draw: Callable[[Any, datetime], None] | None = None,
    title: str | Callable[[datetime], str] | None = "%Y-%m-%d %H:%M UTC",
    interval: float = 100,
    ax: Any = None,
    map_options: Mapping[str, Any] | None = None,
    **kwargs,
) -> Any:
    """
    Animates results on a map (such as the footprints of a constellation's
    satellites, from `collect_ground_track`, or observations): for each time,
    the results of its window (by their periods from `start` to `end` or,
    for rows without them, the instant of their `time`, `epoch`, or
    `closest_time`), and those of a trail before it, colored by the
    values of a column or by group as `plot_map` colors them, with the same
    colors (and a legend or colorbar) for the whole sequence. The results are
    projected onto the map once.

    Args:
        results (geopandas.GeoDataFrame): The results, with their times.
        times (Sequence[datetime.datetime]): The time of each frame: the
            start of its window (naive times are in UTC). Functions (`draw`
            and `title`) are given the times as they are given.
        column (str | None): The column of the values that color the
            results, or `None` to color them by group or in one color.
        by (str | None): The column whose values group the results (such as
            `"satellite"`), each in a color (and results of no group in a
            neutral color), or `None`.
        window (datetime.timedelta | None): The duration (not negative) of
            the window of each frame, or `None` for the time between the
            first frames (or an instant, for one frame).
        trail (datetime.timedelta): The duration before the window whose
            results are also drawn (such as an orbit of footprints).
        unit (datetime.timedelta): The unit of durations.
        cmap (str | matplotlib.colors.Colormap): The colors of values.
        vmin (float | None): The value of the first color, or `None` for the
            least value of all results.
        vmax (float | None): The value of the last color, or `None` for the
            greatest value of all results.
        norm (matplotlib.colors.Normalize | None): The normalization of
            values to colors, instead of `vmin` and `vmax`.
        colors (Sequence[str] | Mapping): The colors of groups, in order (or
            by group); the first is the color of results without groups.
        names (Mapping | Callable | None): The names of groups in the
            legend, or `None` for their values.
        label (str | None): The label of the colorbar, or `None` for the
            name of the column (with the unit of durations).
        legend (str | None): The location of the legend of groups, or `None`
            for none.
        colorbar (bool): `True` to add a colorbar of values.
        draw (Callable | None): A function that draws other layers of a time
            beneath the results (such as a field, see `plot_field`), given
            the map axes and the time, or `None`.
        title (str | Callable | None): The title of each frame: a format of
            its time in UTC, a function of it, or `None` for none.
        interval (float): The time (milliseconds) between frames.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            new ones.
        map_options (Mapping | None): The options of new map axes (see
            `create_map`), such as the `projection` or `extent`.
        **kwargs: The styles of the results (such as `markersize`, `alpha`,
            or `edgecolor`), as of `geopandas.GeoDataFrame.plot`.

    Returns:
        matplotlib.animation.FuncAnimation: the animation
    """
    if column is not None and by is not None:
        raise ValueError("results are colored by a column or by a group, not both")
    for name in (column, by):
        if name is not None and name not in results.columns:
            raise ValueError(f"the results have no column {name!r}")
    if trail < timedelta(0):
        raise ValueError(f"trail must not be negative, not {trail}")
    if "color" in kwargs and (column is not None or by is not None):
        raise ValueError(
            "color gives every result one color, so it cannot color them "
            "by a column or by group (see colors and cmap)"
        )
    times = list(times)
    if not times:
        raise ValueError("an animation needs at least one time")
    if window is None:
        window = _utc(times[1]) - _utc(times[0]) if len(times) > 1 else timedelta(0)
    window = pd.Timedelta(window)
    if window < pd.Timedelta(0):
        raise ValueError(
            f"window must not be negative, not {window} (give the window of "
            "times in decreasing order)"
        )
    starts, ends = _times(results)
    values = None if column is None else _values(results[column], unit)
    ax = create_map(**dict(map_options or {})) if ax is None else ax
    projected = _project_frame(results, ax.projection)
    kind = _kind(projected.geometry)
    groups = None if by is None else results[by]
    if column is not None:
        norm = _norm(values, vmin, vmax, norm)
        group_colors = {}
        if colorbar:
            _add_colorbar(ax, cmap, norm, _label(label, column, results[column], unit))
    elif by is not None:
        group_colors = _group_colors(_distinct(results[by]), colors)
        handles = [
            _handle(kind, color, _name(names, group), kwargs)
            for group, color in group_colors.items()
        ]
        if results[by].isna().any():
            handles.append(_handle(kind, MISSING, "No value", kwargs))
        if legend is not None and handles:
            ax.legend(
                handles=handles,
                loc=legend,
                fontsize=8,
                frameon=False,
            )
    else:
        group_colors = {
            None: (
                next(iter(colors.values()))
                if isinstance(colors, Mapping)
                else colors[0]
            )
        }

    def draw_frame(axes: Any, time: datetime) -> None:
        if draw is not None:
            draw(axes, time)
        rows = _window(starts, ends, _utc(time), window, pd.Timedelta(trail))
        if not rows.any():
            return
        _draw(
            projected[rows],
            axes,
            values=None if values is None else values[rows],
            groups=None if groups is None else groups[rows],
            colors=group_colors,
            cmap=cmap,
            norm=norm,
            missing=MISSING,
            style=kwargs,
        )

    return animate_map(draw_frame, times, title=title, interval=interval, ax=ax)
