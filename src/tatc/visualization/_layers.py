"""
Layers of results on maps, which the plots and animations of TAT-C results
share: the projection of geometries onto a map (cut where they cross its
edge), and the colors of results by the values of a column, by group, or of
one color, with the colorbar and the entries of the legend that explain them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from datetime import timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry.base import BaseGeometry

from ._common import (
    COLORS,
    MISSING,
    add_legend,
    distinct_values,
    get_first_color,
    get_full_styles,
    get_group_colors,
    get_numbers,
    get_value_label,
    group_name,
    import_cartopy_crs,
    import_pyplot,
    to_geographic,
)

_STEP = 1.0
"""The longest edges (degrees) of polygons projected by their vertices."""


def _wrap(geometry: BaseGeometry) -> BaseGeometry:
    """
    Gets a geometry drawn beyond 180 degrees of longitude (such as from 170
    to 190 degrees) in -180 to 180 degrees, split at the antimeridian.
    """
    if shapely.get_type_id(geometry) in (3, 6):
        geometry = shapely.make_valid(geometry)
    if shapely.get_type_id(geometry) == 7:
        return shapely.geometrycollections(
            [_wrap(part) for part in shapely.get_parts(geometry) if not part.is_empty]
        )
    west, south, east, north = shapely.bounds(geometry)
    parts = []
    for turn in range(
        int(np.floor((west + 180) / 360)), int(np.ceil((east - 180) / 360)) + 1
    ):
        band = shapely.box(360 * turn - 180, south - 1, 360 * turn + 180, north + 1)
        part = shapely.intersection(geometry, band)
        parts.append(
            shapely.transform(part, lambda xy, turn=turn: xy - [360 * turn, 0])
        )
    # without the parts that only touch the antimeridian
    dimensions = shapely.get_dimensions(parts)
    return shapely.union_all(
        [part for part, d in zip(parts, dimensions) if d == dimensions.max()]
    )


def _wrap_geometries(geometries: np.ndarray) -> np.ndarray:
    """
    Gets geometries (longitude and latitude, degrees) in -180 to 180 degrees
    of longitude: as given, or split if drawn beyond them.
    """
    west, _, east, _ = shapely.bounds(geometries).T
    beyond = (west < -180) | (east > 180)
    if not beyond.any():
        return geometries
    geometries = geometries.copy()
    points = beyond & (shapely.get_type_id(geometries) == 0)
    geometries[points] = shapely.points(
        (shapely.get_x(geometries[points]) + 180) % 360 - 180,
        shapely.get_y(geometries[points]),
    )
    for k in np.flatnonzero(beyond & ~points):
        geometries[k] = _wrap(geometries[k])
    return geometries


def _polygons(geometry: BaseGeometry) -> np.ndarray:
    """
    Gets the polygons of a geometry: of its parts, and of the parts of
    collections of parts (as a repaired invalid polygon may be), without
    other kinds of parts (such as lines).
    """
    parts = shapely.get_parts(geometry)
    while np.isin(shapely.get_type_id(parts), (4, 5, 6, 7)).any():
        parts = shapely.get_parts(parts)
    return parts[shapely.get_type_id(parts) == 3]


def _within_map(polygons: np.ndarray, projection: Any) -> np.ndarray:
    """
    Finds the polygons (longitude and latitude, degrees) that do not reach the
    edge of a map, of the projections with an edge of known longitude (or, of
    polar ones, latitude): those that their vertices project.
    """
    ccrs = import_cartopy_crs()
    west, south, east, north = shapely.bounds(polygons).T
    if isinstance(projection, ccrs.NorthPolarStereo):
        return south > -60
    if isinstance(projection, ccrs.SouthPolarStereo):
        return north < 60
    if isinstance(
        projection, (ccrs.PlateCarree, ccrs.Robinson, ccrs.EqualEarth, ccrs.Mollweide)
    ):
        # (a map of longitudes and latitudes is centered by its prime meridian)
        parameters = projection.proj4_params
        edge = parameters.get("lon_0", parameters.get("pm", 0.0)) - 180
        start = (west - edge) % 360
        return (start > 1e-6) & (start + east - west < 360 - 1e-6)
    # of an orthographic map, those with every vertex before the horizon
    return np.full(len(polygons), isinstance(projection, ccrs.Orthographic))


def _project_polygons(
    polygons: np.ndarray, projection: Any
) -> tuple[np.ndarray, np.ndarray]:
    """
    Projects the valid polygons that do not reach the edge of a map all at
    once, by their vertices and points between them (as edges are straight in
    longitude and latitude, but not on the map).

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: whether each polygon is
            projected, and those that are
    """
    done = shapely.is_valid(polygons) & (shapely.area(polygons) > 0)
    done[done] = _within_map(polygons[done], projection)
    dense = shapely.segmentize(polygons[done], _STEP)
    coordinates, index = shapely.get_coordinates(dense, return_index=True)
    xy = projection.transform_points(
        import_cartopy_crs().PlateCarree(), coordinates[:, 0], coordinates[:, 1]
    )[:, :2]
    shown = np.ones(len(dense), dtype=bool)
    shown[index[~np.isfinite(xy).all(axis=1)]] = False
    done[done] = shown
    return done, shapely.set_coordinates(dense[shown], xy[shown[index]])


def project_geometries(geometries: Sequence, projection: Any) -> np.ndarray:
    """
    Projects geometries (longitude and latitude, degrees) onto a map: points,
    and polygons that do not reach its edge, at once, and other geometries one
    at a time, cut where they cross the edge of the map (or the horizon of an
    orthographic one), without the parts of polygons of no area (whose rings
    cartopy cannot orient). The parts not on the map are empty.
    """
    source = import_cartopy_crs().PlateCarree()
    geometries = shapely.force_2d(np.asarray(geometries, dtype=object))
    if projection == source:
        return _wrap_geometries(geometries)
    projected = np.empty(len(geometries), dtype=object)
    missing = shapely.is_missing(geometries) | shapely.is_empty(geometries)
    projected[missing] = shapely.Point()
    kinds = shapely.get_type_id(geometries)
    is_point = ~missing & (kinds == 0)
    if is_point.any():
        xy = projection.transform_points(
            source,
            shapely.get_x(geometries[is_point]),
            shapely.get_y(geometries[is_point]),
        )
        points = shapely.points(xy[:, :2])
        points[~np.isfinite(xy[:, :2]).all(axis=1)] = shapely.Point()
        projected[is_point] = points
    others = ~missing & ~is_point
    is_polygon = others & np.isin(kinds, (3, 6))
    if is_polygon.any():
        rows = np.flatnonzero(is_polygon)
        done, polygons = _project_polygons(geometries[rows], projection)
        projected[rows[done]] = polygons
        others[rows[done]] = False
    for k in np.flatnonzero(others):
        geometry = geometries[k]
        if is_polygon[k]:
            # without the parts of no area, or that are invalid
            parts = _polygons(shapely.make_valid(geometry))
            parts = parts[shapely.area(parts) > 0]
            if len(parts) == 0:
                projected[k] = shapely.Point()
                continue
            # cartopy fills a hole wound as its exterior is (it is not given
            # more vertices, with some of which it fills the whole map)
            geometry = shapely.multipolygons(shapely.normalize(parts))
        try:
            projected[k] = projection.project_geometry(geometry, source)
        except (ValueError, shapely.errors.GEOSException):
            projected[k] = shapely.Point()
    return projected


def _kind(geometries: np.ndarray) -> str:
    """Gets the kind of geometries: `"point"`, `"line"`, or `"polygon"`."""
    types = shapely.get_type_id(geometries[~shapely.is_empty(geometries)])
    types = types[types >= 0]
    if len(types) and np.isin(types, (0, 4)).all():
        return "point"
    if len(types) and np.isin(types, (1, 2, 5)).all():
        return "line"
    return "polygon"


def get_legend_handle(
    kind: str, color: str, label: str, style: Mapping[str, Any]
) -> Any:
    """Gets a handle of a legend for a group of geometries of a kind."""
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.lines import Line2D

    # pylint: disable-next=import-outside-toplevel
    from matplotlib.patches import Patch

    # legible, even of faint geometries (such as overlapping footprints)
    alpha = style.get("alpha")
    alpha = None if alpha is None else max(alpha, 0.6)
    if kind == "point":
        return Line2D(
            [],
            [],
            marker=style.get("marker", "o"),
            linestyle="none",
            color=color,
            alpha=alpha,
            label=label,
        )
    if kind == "line":
        return Line2D(
            [],
            [],
            color=color,
            alpha=alpha,
            linestyle=style.get("linestyle", "-"),
            linewidth=style.get("linewidth"),
            label=label,
        )
    return Patch(
        facecolor=style.get("facecolor", color),
        edgecolor=style.get("edgecolor", "none"),
        alpha=alpha,
        linestyle=style.get("linestyle", "-"),
        linewidth=style.get("linewidth"),
        hatch=style.get("hatch"),
        label=label,
    )


def get_norm(
    values: np.ndarray, vmin: float | None, vmax: float | None, norm: Any
) -> Any:
    """
    Gets the normalization of values to colors: given (with the limits that it
    lacks set to those of the values, as matplotlib does), or of their range.
    """
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.colors import LogNorm, Normalize

    finite = values[np.isfinite(values)]
    if norm is not None:
        if isinstance(norm, LogNorm) and not norm.scaled() and not (finite > 0).any():
            # any limits, as of values it cannot show (not those of the given one)
            return LogNorm(vmin=1.0, vmax=10.0)
        norm.autoscale_None(finite)
        return norm
    low = vmin if vmin is not None else (finite.min() if len(finite) else 0.0)
    high = vmax if vmax is not None else (finite.max() if len(finite) else 1.0)
    return Normalize(vmin=low, vmax=high)


def add_colorbar(ax: Any, cmap: Any, norm: Any, label: str | None) -> Any:
    """Adds a horizontal colorbar of a scale of colors beneath map axes."""
    mappable = import_pyplot().cm.ScalarMappable(norm=norm, cmap=cmap)
    colorbar = ax.figure.colorbar(
        mappable, ax=ax, orientation="horizontal", shrink=0.6, pad=0.04, aspect=40
    )
    if label is not None:
        colorbar.set_label(label)
    return colorbar


@contextmanager
def _without_rendering(figure: Any) -> Iterator[None]:
    """
    Keeps geopandas from rendering a figure each time it plots on it (as it
    does without a window), but for one of a window, once.
    """
    canvas = figure.canvas
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.backend_bases import FigureCanvasBase

    canvas.draw_idle = lambda *args, **kwargs: None
    try:
        yield
    finally:
        del canvas.draw_idle
        if type(canvas).draw_idle is not FigureCanvasBase.draw_idle:
            canvas.draw_idle()


class ResultLayer:
    """
    Results drawn on a map: colored by the values of a column (with those
    missing in a neutral color), by group, or in one color. The arguments are
    checked, and the colors set, before the results are projected onto a map
    (`project`), so that invalid ones make no figure; the layer then draws all
    of them or some (`draw`, such as in each frame of an animation), and adds
    the colorbar and legend that explain them (`add_key`).
    """

    def __init__(
        self,
        results: gpd.GeoDataFrame | gpd.GeoSeries,
        column: str | None = None,
        by: str | None = None,
        *,
        unit: timedelta = timedelta(hours=1),
        cmap: Any = "viridis",
        vmin: float | None = None,
        vmax: float | None = None,
        norm: Any = None,
        colors: Sequence[str] | Mapping[Any, str] = COLORS,
        style: Mapping[str, Any] | None = None,
    ):
        if column is not None and by is not None:
            raise ValueError("results are colored by a column or by a group, not both")
        if isinstance(results, gpd.GeoSeries):
            results = gpd.GeoDataFrame(geometry=results)
        if not isinstance(results, gpd.GeoDataFrame):
            raise ValueError("results must be a geopandas GeoDataFrame or GeoSeries")
        for required in (column, by):
            if required is not None and required not in results.columns:
                raise ValueError(f"the results have no column {required!r}")
        self.style = get_full_styles(style or {})
        fill = [key for key in ("color", "facecolor") if key in self.style]
        if fill and (column is not None or by is not None):
            raise ValueError(
                f"{fill[0]} gives every result one color, so it cannot color them "
                "by a column or by group (see colors and cmap)"
            )
        self.values = self.groups = self.norm = self.label = None
        self.cmap = cmap
        self.colors: dict[Any, str] = {}
        if column is not None:
            self.cmap = import_pyplot().get_cmap(cmap)
            self.values = get_numbers(results[column], unit)
            self.label = get_value_label(None, column, results[column], unit)
            self.norm = get_norm(self.values, vmin, vmax, norm)
        elif by is not None:
            self.groups = results[by].reset_index(drop=True)
            self.colors = get_group_colors(distinct_values(self.groups), colors)
        else:
            self.colors = {None: self.style.get("color", get_first_color(colors))}
        self._geometries = to_geographic(results.geometry).to_numpy()
        # the other columns, which styles may name (such as a markersize)
        self._columns = pd.DataFrame(results).select_dtypes(exclude="geometry")
        self.projected: gpd.GeoDataFrame | None = None
        self.shown = np.zeros(len(results), dtype=bool)
        self.kind = "polygon"

    @property
    def without(self) -> np.ndarray:
        """
        Whether each result is without a value (or one that the normalization
        does not show, such as 0 of a logarithmic one), or without a group.
        """
        if self.values is not None:
            finite = np.isfinite(self.values)
            shown = np.zeros(len(finite), dtype=bool)
            shown[finite] = ~np.ma.getmaskarray(self.norm(self.values[finite]))
            return ~shown
        if self.groups is not None:
            return self.groups.isna().to_numpy()
        return np.zeros(len(self.shown), dtype=bool)

    def project(self, projection: Any) -> None:
        """Projects the results onto a map."""
        geometries = project_geometries(self._geometries, projection)
        self.shown = ~shapely.is_missing(geometries) & ~shapely.is_empty(geometries)
        self.kind = _kind(geometries)
        self.projected = gpd.GeoDataFrame(self._columns, geometry=geometries)

    def draw(self, ax: Any, rows: np.ndarray | None = None) -> None:
        """Draws the results, or some of them, on a map of their projection."""
        shown = self.shown if rows is None else self.shown & rows
        options = dict(self.style)
        if self.kind == "polygon":
            options.setdefault("edgecolor", "none")
        elif self.kind == "point":
            options.setdefault("markersize", 6)

        def plot(selected: np.ndarray, **colors) -> None:
            if selected.any():
                self.projected[selected].plot(ax=ax, **{**options, **colors})

        with _without_rendering(ax.figure):
            self._plot(shown, plot)

    def _plot(self, shown: np.ndarray, plot: Callable) -> None:
        """Plots the results shown by their colors."""
        without = self.without
        if self.values is not None:
            plot(shown & without, color=MISSING)
            selected = shown & ~without
            plot(selected, color=self.cmap(self.norm(self.values[selected])))
        elif self.groups is not None:
            for group, color in self.colors.items():
                plot(shown & (self.groups == group).to_numpy(), color=color)
            plot(shown & without, color=MISSING)
        elif "facecolor" in self.style:
            plot(shown)
        else:
            plot(shown, color=self.colors[None])

    def add_key(
        self,
        ax: Any,
        *,
        label: str | None = None,
        colorbar: bool = True,
        names: Mapping[Any, str] | Callable[[Any], str] | None = None,
        missing: str | None = "No value",
        name: str | None = None,
        legend: str | None = "lower left",
    ) -> None:
        """
        Adds the colorbar of values (with a label, by default the name of
        their column), or the entries of the legend of groups, of results
        without a value (or group), or of named results of one color.
        """
        if self.values is not None and colorbar:
            label = self.label if label is None else label
            add_colorbar(ax, self.cmap, self.norm, label)
        if legend is None:
            return
        entries = []
        if self.groups is not None:
            entries = [
                (color, group_name(names, group))
                for group, color in self.colors.items()
            ]
        elif self.values is None and name is not None:
            entries = [(self.colors[None], name)]
        if missing is not None and (self.shown & self.without).any():
            entries.append((MISSING, missing))
        if entries:
            handles = [
                get_legend_handle(self.kind, *entry, self.style) for entry in entries
            ]
            add_legend(ax, handles, legend)
