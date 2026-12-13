"""
Animations of TAT-C results on maps (with matplotlib and cartopy, optional
dependencies imported when an animation is made): the frames of a sequence of
times, each drawing the layers of its time over a base map drawn once (with
the legend or colorbar of the whole sequence), such as the footprints of a
constellation's satellites, the positions of radio occultations, or a field of
a nature run beneath the observations of it.

An animation is shown in a notebook as a compact animated image
(`show_animation`), saved as one (`save_animation`, such as a GIF or WebP
file), or shown with matplotlib's own HTML (`IPython.display.HTML(
animation.to_jshtml())`, which embeds each frame as an image, up to
`matplotlib.rcParams["animation.embed_limit"]` megabytes).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import base64
import html
from collections.abc import Callable, Mapping, Sequence
from datetime import datetime, timedelta
from io import BytesIO
from pathlib import Path
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from ._common import (
    COLORS,
    MISSING,
    _add_legend,
    distinct_values,
    _first_color,
    _group_colors,
    _label,
    group_name,
    _pyplot,
    _style,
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
    before the animation; the layers, legend entries, and colorbars (or
    other axes) that a frame adds (such as by `plot_map` or `plot_field`)
    are removed with it, but colorbars of each frame change the layout of
    the figure (`colorbar=False` keeps it).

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
    base_axes = list(figure.axes)
    base_legend = ax.get_legend()
    base_position = ax.get_position(original=True)

    def update(frame: int) -> list:
        for other in list(figure.axes):
            if other not in base_axes:
                # such as the colorbars of a frame (removed before the layers
                # they show, to give back their space)
                colorbar = getattr(other, "_colorbar", None)
                if colorbar is not None:
                    colorbar.remove()
                else:
                    figure.delaxes(other)
        # the position of the map, which colorbars of frames shrink (the
        # figure, closed, has no layout engine)
        # pylint: disable-next=protected-access
        ax._set_position(base_position, which="both")
        for artist in ax.get_children():
            if artist not in base:
                try:
                    artist.remove()
                except (NotImplementedError, ValueError):
                    artist.set_visible(False)
        # the legend of the whole sequence, to which a frame's entries add
        ax.legend_ = base_legend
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
    period: tuple[str, str] | None = None,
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
        period (tuple[str, str] | None): The columns of the start and end of
            the period of each result, such as `("onset", "expires")` of
            events (see `tatc.analysis.compute_event_responses`), each drawn
            from its start until its end (if given, else to the last frame),
            or `None` for the periods (or instants) of observations.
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
    for required in (column, by):
        if required is not None and required not in results.columns:
            raise ValueError(f"the results have no column {required!r}")
    if trail < timedelta(0):
        raise ValueError(f"trail must not be negative, not {trail}")
    kwargs = _style(kwargs)
    fill = [key for key in ("color", "facecolor") if key in kwargs]
    if fill and (column is not None or by is not None):
        raise ValueError(
            f"{fill[0]} gives every result one color, so it cannot color them "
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
            f"window must not be negative, not {window} (the times decrease, "
            "so give a window)"
        )
    starts, ends = _times(results, period)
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
        group_colors = _group_colors(distinct_values(results[by]), colors)
        handles = [
            _handle(kind, color, group_name(names, group), kwargs)
            for group, color in group_colors.items()
        ]
        if results[by].isna().any():
            handles.append(_handle(kind, MISSING, "No value", kwargs))
        if legend is not None and handles:
            _add_legend(ax, handles, legend)
    else:
        group_colors = {None: kwargs.get("color", _first_color(colors))}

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


def _frames(animation: Any, dpi: float | None) -> list:
    """Renders the frames of an animation as images (of Pillow)."""
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.animation import AbstractMovieWriter

    # pylint: disable-next=import-outside-toplevel
    from PIL import Image

    class FrameWriter(AbstractMovieWriter):
        """A writer that keeps the frames of an animation as images."""

        frames: list = []

        def setup(self, fig, outfile, dpi=None):
            super().setup(fig, outfile, dpi=dpi)
            self.frames = []

        def grab_frame(self, **savefig_kwargs):
            buffer = BytesIO()
            self.fig.savefig(
                buffer, **{**savefig_kwargs, "format": "rgba", "dpi": self.dpi}
            )
            width, height = self.frame_size
            self.frames.append(
                Image.frombuffer(
                    "RGBA", (width, height), buffer.getbuffer(), "raw", "RGBA", 0, 1
                ).convert("RGB")
            )

        def finish(self):
            pass

    writer = FrameWriter()
    animation.save("frames", writer=writer, dpi=dpi)
    return writer.frames


def _encode(frames: list, image_format: str, fps: float, quality: int) -> bytes:
    """Encodes frames as an animated image (WebP, GIF, or PNG)."""
    buffer = BytesIO()
    options = {"duration": 1000 / fps, "loop": 0}
    if image_format == "WEBP":
        options.update(quality=quality, method=6)  # the smallest encoding
    elif image_format == "PNG":
        options.update(optimize=True)
    frames[0].save(
        buffer, format=image_format, save_all=True, append_images=frames[1:], **options
    )
    return buffer.getvalue()


_FORMATS = {".webp": "WEBP", ".gif": "GIF", ".png": "PNG", ".apng": "PNG"}
"""The formats of animated images, by the suffixes of their files."""


def save_animation(
    animation: Any,
    path: str | Path,
    *,
    fps: float = 5,
    dpi: float | None = None,
    quality: int = 75,
) -> Path:
    """
    Saves an animation as an animated image (a WebP, GIF, or PNG file, by
    the suffix of its path) that loops, or a video (such as MP4, with
    matplotlib's writers, which need ffmpeg).

    Args:
        animation (matplotlib.animation.Animation): The animation (such as
            of `animate_results`).
        path (str | pathlib.Path): The path of the file.
        fps (float): The frames per second.
        dpi (float | None): The resolution (dots per inch) of the frames, or
            `None` for that of the figure.
        quality (int): The quality (0 to 100) of WebP images.

    Returns:
        pathlib.Path: the path of the file
    """
    if fps <= 0:
        raise ValueError(f"fps must be positive, not {fps}")
    path = Path(path)
    image_format = _FORMATS.get(path.suffix.lower())
    if image_format is None:
        animation.save(path, fps=fps, dpi=dpi)
    else:
        path.write_bytes(_encode(_frames(animation, dpi), image_format, fps, quality))
    return path


def show_animation(
    animation: Any,
    *,
    fps: float = 5,
    dpi: float | None = None,
    quality: int = 75,
    alt: str = "Animation",
) -> None:
    """
    Shows an animation in a notebook as a compact animated image (WebP, as
    HTML), with its first frame as a still image (JPEG) for viewers without
    HTML, such as of notebooks on GitHub.

    Args:
        animation (matplotlib.animation.Animation): The animation (such as
            of `animate_results`).
        fps (float): The frames per second.
        dpi (float | None): The resolution (dots per inch) of the frames, or
            `None` for that of the figure.
        quality (int): The quality (0 to 100) of the images.
        alt (str): The text that describes the animation.

    Raises:
        ImportError: without IPython (as outside a notebook); save an
            animation to a file with `save_animation` instead.
    """
    if fps <= 0:
        raise ValueError(f"fps must be positive, not {fps}")
    try:
        # pylint: disable-next=import-outside-toplevel
        from IPython.display import display
    except ImportError as error:
        raise ImportError(
            "show_animation shows animations in Jupyter notebooks, which "
            + "require IPython; save an animation to a file with "
            + "save_animation instead"
        ) from error

    frames = _frames(animation, dpi)
    webp = base64.b64encode(_encode(frames, "WEBP", fps, quality)).decode()
    still = BytesIO()
    frames[0].save(still, format="JPEG", quality=quality, optimize=True)
    text = html.escape(alt, quote=True)
    display(
        {
            "text/html": f'<img src="data:image/webp;base64,{webp}" alt="{text}">',
            "image/jpeg": base64.b64encode(still.getvalue()).decode(),
        },
        raw=True,
    )
