"""
Maps of TAT-C results (with matplotlib and cartopy, optional dependencies
imported when a map is drawn): map axes in a projection with a base map, and
the layers of results drawn on them, from longitudes and latitudes projected
onto the map (with geometries cut where they cross its edge): targets,
footprints, and observations (colored by a value or by group), the tracks of
platforms, ground stations, and the azimuths of soundings (see
`tatc.visualization.fields` for gridded layers). Each layer draws on given
map axes (or new ones, see `create_map`) and returns them, for further
layers.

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

from .._core.warnings import warn
from ._common import (
    COLORS,
    GRAY,
    INK,
    LAND,
    MISSING,
    _crs,
    _add_legend,
    distinct_values,
    _first_color,
    _geographic,
    _group_colors,
    _label,
    group_name,
    _positions,
    _pyplot,
    _style,
    _values,
)

_PROJECTIONS = (
    "plate_carree",
    "robinson",
    "equal_earth",
    "mollweide",
    "orthographic",
    "north_polar",
    "south_polar",
)
"""The names of the projections of `create_map`."""


_NO_GROUP = object()
"""The group of the points of tracks without a value of the column that
groups them."""


def get_projection(
    projection: str = "plate_carree", center: tuple[float, float] | None = None
) -> Any:
    """
    Gets a map projection by name, centered on a longitude (and, for an
    orthographic view of the globe, a latitude).

    Args:
        projection (str): The projection: `"plate_carree"` (equal
            longitudes and latitudes), `"robinson"`, `"equal_earth"` (of
            equal areas), `"mollweide"` (of equal areas), `"orthographic"`
            (the globe, seen from afar), `"north_polar"`, or `"south_polar"`
            (stereographic).
        center (tuple[float, float] | None): The longitude and latitude
            (degrees) of the center of the map, or `None` for the prime
            meridian (and the equator, or the pole). Only orthographic maps
            have a central latitude.

    Returns:
        cartopy.crs.Projection: the projection
    """
    ccrs = _crs()
    longitude, latitude = (0.0, 0.0) if center is None else center
    if projection == "plate_carree":
        return ccrs.PlateCarree(central_longitude=longitude)
    if projection == "robinson":
        return ccrs.Robinson(central_longitude=longitude)
    if projection == "equal_earth":
        return ccrs.EqualEarth(central_longitude=longitude)
    if projection == "mollweide":
        return ccrs.Mollweide(central_longitude=longitude)
    if projection == "orthographic":
        return ccrs.Orthographic(central_longitude=longitude, central_latitude=latitude)
    if projection == "north_polar":
        return ccrs.NorthPolarStereo(central_longitude=longitude)
    if projection == "south_polar":
        return ccrs.SouthPolarStereo(central_longitude=longitude)
    raise ValueError(
        f"unknown projection {projection!r} (one of {', '.join(_PROJECTIONS)})"
    )


def _part_intervals(
    longitudes: np.ndarray, index: np.ndarray
) -> tuple[np.ndarray, np.ndarray] | None:
    """
    Gets the interval of longitudes (degrees) of each part of geometries,
    from the longitudes of their coordinates and the (sorted) index of the
    part of each: its west in -180 to 180 degrees and its width, the range
    of its longitudes in -180 to 180 degrees or, if less than half as wide,
    in 0 to 360 degrees (as of a part drawn across the antimeridian). Gets
    None if a part spans all longitudes.
    """
    starts = np.flatnonzero(np.r_[True, np.diff(index) > 0])
    if np.any(
        np.maximum.reduceat(longitudes, starts)
        - np.minimum.reduceat(longitudes, starts)
        >= 360
    ):
        return None
    # in -180 to 180 degrees (keeping 180 degrees, the edge of a split region)
    wrapped = (longitudes + 180) % 360 - 180
    wrapped[(wrapped == -180) & (longitudes > 0)] = 180.0
    shifted = wrapped % 360
    wrapped_west = np.minimum.reduceat(wrapped, starts)
    wrapped_width = np.maximum.reduceat(wrapped, starts) - wrapped_west
    shifted_west = np.minimum.reduceat(shifted, starts)
    shifted_width = np.maximum.reduceat(shifted, starts) - shifted_west
    across = shifted_width < wrapped_width / 2
    west = np.where(across, (shifted_west + 180) % 360 - 180, wrapped_west)
    return west, np.where(across, shifted_width, wrapped_width)


def _longitude_bounds(longitudes: np.ndarray, index: np.ndarray) -> tuple[float, float]:
    """
    Gets the bounds (west and east, degrees) of the longitudes of the
    coordinates of the parts of geometries (the sorted index of the part of
    each): the west in -180 to 180 degrees, and the east beyond it. They are
    the range of the parts in -180 to 180 degrees, or the smallest range
    that crosses the antimeridian (as of parts split at it) if less than
    half as wide, or all longitudes (-180 to 180 degrees) if a part spans
    them.
    """
    intervals = _part_intervals(longitudes, index)
    if intervals is None:
        return -180.0, 180.0
    west, width = intervals
    east = west + width
    # the smallest range: the complement of the largest gap between parts
    order = np.argsort(west)
    west, reach = west[order], np.maximum.accumulate(east[order])
    gaps = np.r_[west[1:] - reach[:-1], west[0] + 360 - reach[-1]]
    largest = int(np.argmax(gaps))
    if gaps[largest] <= 0:
        return -180.0, 180.0
    if largest == len(west) - 1:
        smallest = (float(west[0]), float(reach[-1]))
    else:
        smallest = (float(west[largest + 1]), float(reach[largest]) + 360)
    # the range within -180 to 180 degrees (all longitudes if a part crosses)
    within = (
        (float(west.min()), float(east.max())) if east.max() <= 180 else (-180.0, 180.0)
    )
    if smallest[1] - smallest[0] < (within[1] - within[0]) / 2:
        return smallest
    return within


def _bounds(extent: Any, pad: float) -> tuple[float, float, float, float]:
    """
    Gets the bounds (west, south, east, north; degrees) of an extent: given,
    or of a geometry or the geometries of results, padded. The west is in
    -180 to 180 degrees, and the east beyond it (beyond 180 degrees if the
    extent crosses the antimeridian), by at most 360 degrees (all
    longitudes, from -180 to 180 degrees).
    """
    if isinstance(extent, (gpd.GeoDataFrame, gpd.GeoSeries)):
        extent = _geographic(extent)
        geometries = extent.geometry if isinstance(extent, gpd.GeoDataFrame) else extent
        parts = shapely.get_parts(geometries.to_numpy())
    elif isinstance(extent, BaseGeometry):
        parts = shapely.get_parts(extent)
    else:
        parts = None
        bounds = tuple(extent)
        if len(bounds) != 4:
            raise ValueError(
                f"extent needs 4 bounds (west, south, east, north), not {extent}"
            )
    if parts is not None:
        coordinates, index = shapely.get_coordinates(parts, return_index=True)
        finite = np.isfinite(coordinates).all(axis=1)
        coordinates, index = coordinates[finite], index[finite]
        if not len(coordinates):
            raise ValueError("the extent has no geometries")
        west, east = _longitude_bounds(coordinates[:, 0], index)
        bounds = (west, coordinates[:, 1].min(), east, coordinates[:, 1].max())
    west, south, east, north = (float(value) for value in bounds)
    # a west beyond the east crosses the antimeridian
    span = east - west if east >= west else (east - west) % 360
    span += 2 * pad
    if span >= 360:
        west, east = -180.0, 180.0
    else:
        west = (west - pad + 180) % 360 - 180
        east = west + span
    return west, max(south - pad, -90.0), east, min(north + pad, 90.0)


def _get_center(
    extent: Any, projection: str, center: tuple[float, float] | None
) -> tuple[float, float] | None:
    """
    Gets the center of a map in a projection given by name: the given
    center, or, if None, the middle of an extent across the antimeridian
    (but for polar maps), or else None (the prime meridian).
    """
    if center is not None or extent is None:
        return center
    if projection in ("north_polar", "south_polar"):
        return None
    west, _, east, _ = _bounds(extent, 0.0)
    if east > 180 and east - west < 360:
        middle = (west + east) / 2
        return ((middle + 180) % 360 - 180, 0.0)
    return None


def _central_longitude(projection: Any) -> float:
    """Gets the longitude (degrees) of the center of a map projection."""
    longitude, _ = (
        _crs()
        .PlateCarree()
        .transform_point(
            np.mean(projection.x_limits), np.mean(projection.y_limits), projection
        )
    )
    return float(longitude) if np.isfinite(longitude) else 0.0


def _limit_latitudes(ax: Any, south: float, north: float) -> None:
    """Limits map axes of all longitudes to latitudes (degrees), if bounded."""
    if south <= -90 and north >= 90:
        return
    longitude = _central_longitude(ax.projection)
    xy = ax.projection.transform_points(
        _crs().PlateCarree(),
        np.array([longitude, longitude]),
        np.array([south, north]),
    )
    low, high = ax.get_ylim()
    if np.isfinite(xy[:, 1]).all() and xy[0, 1] < xy[1, 1]:
        ax.set_ylim(max(low, xy[0, 1]), min(high, xy[1, 1]))


def _set_polar_extent(ax: Any, south: float, north: float) -> None:
    """
    Sets the extent of polar map axes to all longitudes between latitudes
    (degrees): around the pole, to the latitude farthest from it.
    """
    ccrs = _crs()
    latitude = south if isinstance(ax.projection, ccrs.NorthPolarStereo) else north
    longitudes = np.linspace(-180.0, 180.0, 361)
    xy = ax.projection.transform_points(
        ccrs.PlateCarree(), longitudes, np.full(len(longitudes), latitude)
    )
    xy = xy[np.isfinite(xy[:, :2]).all(axis=1)]
    if len(xy) == 0 or np.ptp(xy[:, 0]) <= 0 or np.ptp(xy[:, 1]) <= 0:
        ax.set_global()
        return
    ax.set_xlim(xy[:, 0].min(), xy[:, 0].max())
    ax.set_ylim(xy[:, 1].min(), xy[:, 1].max())


def _set_extent(
    ax: Any, bounds: tuple[float, float, float, float], pad: float = 0.0
) -> None:
    """
    Sets the extent of map axes to bounds (west, south, east, north;
    degrees, as of `_bounds`, padded by a margin): all longitudes (relative
    to the center of the map) between latitudes, or a region, in longitudes
    relative to its middle if it crosses the antimeridian. A region across
    the edge of a map (other than a polar one) is shown with all longitudes,
    with a warning, and the margin of a region within it is cut at its edge.
    """
    ccrs = _crs()
    west, south, east, north = bounds
    polar = _is_polar(ax.projection)
    if east - west < 360 and not polar:
        # the region (without its margin) in longitudes relative to the center
        center = _central_longitude(ax.projection)
        start = (west + pad - center + 180) % 360 - 180
        end = start + east - west - 2 * pad
        if end > 180 + 1e-6:
            warn(
                f"the extent ({west + pad:g} to {east - pad:g} degrees east) "
                f"crosses the edge of the map (centered at {center:g} degrees "
                "east), so the map spans all longitudes (see center)",
            )
            west, east = -180.0, 180.0
        else:
            start, end = max(start - pad, -180.0), min(end + pad, 180.0)
            west = (center + start + 180) % 360 - 180
            east = west + end - start
    if east - west >= 360:
        if polar:
            _set_polar_extent(ax, south, north)
        else:
            ax.set_global()
            _limit_latitudes(ax, south, north)
    elif east > 180:
        middle = (west + east) / 2
        ax.set_extent(
            (west - middle, east - middle, south, north),
            crs=ccrs.PlateCarree(central_longitude=middle),
        )
    else:
        ax.set_extent((west, east, south, north), crs=ccrs.PlateCarree())


def create_map(
    extent: (
        tuple[float, float, float, float]
        | BaseGeometry
        | gpd.GeoDataFrame
        | gpd.GeoSeries
        | None
    ) = None,
    *,
    projection: str | Any = "plate_carree",
    center: tuple[float, float] | None = None,
    pad: float = 0.0,
    coastlines: bool = True,
    land: bool = False,
    borders: bool = False,
    states: bool = False,
    gridlines: bool = False,
    title: str | None = None,
    figsize: tuple[float, float] = (8, 4.5),
    ax: Any = None,
) -> Any:
    """
    Creates map axes: of a new figure (with a constrained layout) in a
    projection, or given ones, with a base map (coastlines, and optionally
    land, the borders of countries and states, and labeled gridlines) and an
    extent. The layers of results (see `plot_map`) are drawn in longitude and
    latitude, which they project onto the map.

    Args:
        extent (tuple | shapely.Geometry | geopandas.GeoDataFrame | None):
            The extent of the map: its bounds (west, south, east, north;
            degrees, as of `total_bounds`), those of a geometry or of the
            geometries of results (such as a region or targets, in longitude
            and latitude or in a projected coordinate system), or `None`
            for the globe (or the hemisphere of a polar map). Bounds across
            the antimeridian have an east beyond 180 degrees (such as 170 to
            190) or a west beyond the east (such as 170 to -170); bounds
            spanning 360 degrees (such as -180 to 180, or 0 to 360) are all
            longitudes, around the center of the map, between the south and
            north. Geometries split at the antimeridian are framed across it
            (in 0 to 360 degrees, if less than half as wide as in -180 to
            180 degrees). An extent across the edge of the map (such as across
            the antimeridian, of a map centered on the prime meridian) spans
            all longitudes, with a warning; the margin of one within it is
            cut at its edge.
        projection (str | cartopy.crs.Projection): The projection, by name
            (see `get_projection`) or as given.
        center (tuple[float, float] | None): The longitude and latitude
            (degrees) of the center of a projection given by name, or `None`
            for the prime meridian (or, but for polar maps, the middle of an
            extent across the antimeridian).
        pad (float): The margin (degrees) around the bounds of the extent.
        coastlines (bool): `True` to draw the coastlines.
        land (bool): `True` to fill the land with a light color.
        borders (bool): `True` to draw the borders of countries.
        states (bool): `True` to draw the borders of states and provinces.
        gridlines (bool): `True` to draw gridlines, labeled at the bottom and
            left.
        title (str | None): The title of the map.
        figsize (tuple[float, float]): The size (inches) of a new figure.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes to draw the
            base map on, or `None` for those of a new figure.

    Returns:
        cartopy.mpl.geoaxes.GeoAxes: the map axes
    """
    ccrs = _crs()
    bounds = None if extent is None else _bounds(extent, pad)
    if ax is None:
        if isinstance(projection, str):
            projection = get_projection(
                projection, _get_center(extent, projection, center)
            )
        plt = _pyplot()
        _, ax = plt.subplots(
            figsize=figsize,
            subplot_kw={"projection": projection},
            layout="constrained",
        )
    elif not hasattr(ax, "projection"):
        raise ValueError("ax must be map axes (with a cartopy projection)")
    if extent is None and _is_polar(ax.projection):
        # the hemisphere of a polar map
        north = isinstance(ax.projection, ccrs.NorthPolarStereo)
        _set_polar_extent(ax, *((0.0, 90.0) if north else (-90.0, 0.0)))
    elif extent is None:
        ax.set_global()
    else:
        _set_extent(ax, bounds, pad)
    if land or borders or states:
        # pylint: disable-next=import-outside-toplevel
        import cartopy.feature as cfeature

        if land:
            ax.add_feature(cfeature.LAND, facecolor=LAND, edgecolor="none", zorder=0)
        if borders:
            ax.add_feature(cfeature.BORDERS, edgecolor=GRAY, linewidth=0.3)
        if states:
            ax.add_feature(cfeature.STATES, edgecolor=GRAY, linewidth=0.3)
    if coastlines:
        ax.coastlines(color=GRAY, linewidth=0.5)
    if gridlines:
        ax.gridlines(
            crs=ccrs.PlateCarree(),
            draw_labels=["bottom", "left"],
            color=GRAY,
            linewidth=0.3,
            alpha=0.6,
        )
    if title is not None:
        ax.set_title(title, fontsize=10)
    return ax


def _is_polar(projection: Any) -> bool:
    """`True` if a projection is a polar stereographic one."""
    ccrs = _crs()
    return isinstance(projection, (ccrs.NorthPolarStereo, ccrs.SouthPolarStereo))


def _is_source(projection: Any) -> bool:
    """`True` if a projection is that of longitudes and latitudes."""
    return projection == _crs().PlateCarree()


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


def _project_geometries(geometries: Sequence, projection: Any) -> np.ndarray:
    """
    Projects geometries (longitude and latitude, degrees) onto a map: points
    at once, and other geometries one at a time, cut where they cross the
    edge of the map (or the horizon of an orthographic one), without the
    parts of polygons of no area (whose rings cartopy cannot orient). The
    parts not on the map are empty.
    """
    source = _crs().PlateCarree()
    geometries = shapely.force_2d(np.asarray(geometries, dtype=object))
    if _is_source(projection):
        return geometries
    projected = np.empty(len(geometries), dtype=object)
    missing = shapely.is_missing(geometries) | shapely.is_empty(geometries)
    projected[missing] = shapely.Point()
    is_point = ~missing & (shapely.get_type_id(geometries) == 0)
    if is_point.any():
        xy = projection.transform_points(
            source,
            shapely.get_x(geometries[is_point]),
            shapely.get_y(geometries[is_point]),
        )
        points = shapely.points(xy[:, :2])
        points[~np.isfinite(xy[:, :2]).all(axis=1)] = shapely.Point()
        projected[is_point] = points
    for k in np.nonzero(~missing & ~is_point)[0]:
        geometry = geometries[k]
        if shapely.get_type_id(geometry) in (3, 6):
            # the parts of polygons of no area, or invalid ones
            parts = _polygons(shapely.make_valid(geometry))
            parts = parts[shapely.area(parts) > 0]
            geometry = shapely.multipolygons(parts) if len(parts) else shapely.Point()
            if geometry.is_empty:
                projected[k] = geometry
                continue
        try:
            projected[k] = projection.project_geometry(geometry, source)
        except (ValueError, shapely.errors.GEOSException):
            projected[k] = shapely.Point()
    return projected


def _project_frame(frame: gpd.GeoDataFrame | gpd.GeoSeries, projection: Any):
    """Gets results with their geometries projected onto a map."""
    if isinstance(frame, gpd.GeoSeries):
        frame = gpd.GeoDataFrame(geometry=frame)
    if not isinstance(frame, gpd.GeoDataFrame):
        raise ValueError("results must be a geopandas GeoDataFrame or GeoSeries")
    frame = _geographic(frame)
    geometries = _project_geometries(frame.geometry.to_numpy(), projection)
    # without other columns of geometries (such as of profiles, after
    # set_geometry("position")), whose coordinate system would be the map's
    others = [
        column
        for column in frame.columns
        if isinstance(frame[column].dtype, gpd.array.GeometryDtype)
    ]
    projected = pd.DataFrame(frame.drop(columns=others))
    return gpd.GeoDataFrame(
        projected, geometry=gpd.GeoSeries(geometries, index=frame.index)
    )


def _kind(geometries: gpd.GeoSeries) -> str:
    """Gets the kind of geometries: `"point"`, `"line"`, or `"polygon"`."""
    geometries = geometries.to_numpy()
    types = shapely.get_type_id(geometries[~shapely.is_empty(geometries)])
    types = types[types >= 0]
    if len(types) and np.isin(types, (0, 4)).all():
        return "point"
    if len(types) and np.isin(types, (1, 2, 5)).all():
        return "line"
    return "polygon"


def _handle(kind: str, color: str, label: str, style: Mapping[str, Any]) -> Any:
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


def _norm(values: np.ndarray, vmin: float | None, vmax: float | None, norm: Any) -> Any:
    """Gets the normalization of values to colors: given, or of their range."""
    if norm is not None:
        return norm
    # pylint: disable-next=import-outside-toplevel
    from matplotlib.colors import Normalize

    finite = values[np.isfinite(values)]
    low = vmin if vmin is not None else (finite.min() if len(finite) else 0.0)
    high = vmax if vmax is not None else (finite.max() if len(finite) else 1.0)
    return Normalize(vmin=low, vmax=high)


def _add_colorbar(ax: Any, cmap: Any, norm: Any, label: str | None, **kwargs) -> Any:
    """Adds a horizontal colorbar of a scale of colors beneath map axes."""
    plt = _pyplot()
    mappable = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    options = {"orientation": "horizontal", "shrink": 0.6, "pad": 0.04, "aspect": 40}
    options.update(kwargs)
    colorbar = ax.figure.colorbar(mappable, ax=ax, **options)
    if label is not None:
        colorbar.set_label(label)
    return colorbar


def _draw(
    projected: gpd.GeoDataFrame,
    ax: Any,
    *,
    values: np.ndarray | None,
    groups: pd.Series | None,
    colors: Mapping[Any, str],
    cmap: Any,
    norm: Any,
    missing: str,
    style: Mapping[str, Any],
) -> None:
    """
    Draws results projected onto a map: colored by values (with those
    missing in a neutral color), by group, or in one color.
    """
    plt = _pyplot()
    fill = [key for key in ("color", "facecolor") if key in style]
    if fill and (values is not None or groups is not None):
        raise ValueError(
            f"{fill[0]} gives every result one color, so it cannot color them "
            "by a column or by group (see colors and cmap)"
        )
    kind = _kind(projected.geometry)
    options = dict(style)
    if kind == "polygon":
        options.setdefault("edgecolor", "none")
    if kind == "point":
        options.setdefault("markersize", 6)
    geometries = projected.geometry.to_numpy()
    shown = pd.Series(
        ~shapely.is_missing(geometries) & ~shapely.is_empty(geometries),
        index=projected.index,
    )
    if values is not None:
        has_value = shown & np.isfinite(values)
        if (shown & ~has_value).any():
            projected[shown & ~has_value].plot(ax=ax, color=missing, **options)
        if has_value.any():
            colormap = plt.get_cmap(cmap)
            projected[has_value].plot(
                ax=ax, color=colormap(norm(values[has_value.to_numpy()])), **options
            )
    elif groups is not None:
        for group, color in colors.items():
            rows = shown & (groups == group)
            if rows.any():
                projected[rows].plot(ax=ax, color=color, **options)
        rows = shown & groups.isna()
        if rows.any():
            projected[rows].plot(ax=ax, color=missing, **options)
    elif shown.any():
        if "facecolor" not in options:
            options.setdefault("color", colors.get(None, COLORS[0]))
        projected[shown].plot(ax=ax, **options)


def plot_map(
    results: gpd.GeoDataFrame | gpd.GeoSeries,
    column: str | None = None,
    *,
    by: str | None = None,
    unit: timedelta = timedelta(hours=1),
    cmap: Any = "viridis",
    vmin: float | None = None,
    vmax: float | None = None,
    norm: Any = None,
    colors: Sequence[str] | Mapping[Any, str] = COLORS,
    names: Mapping[Any, str] | Callable[[Any], str] | None = None,
    label: str | None = None,
    missing: str | None = "No value",
    name: str | None = None,
    legend: str | None = "lower left",
    colorbar: bool = True,
    ax: Any = None,
    **kwargs,
) -> Any:
    """
    Plots results on a map: their geometries (such as targets, cells,
    footprints, swaths, or the positions of platforms), projected onto it,
    colored by the values of a column (with a colorbar), by group (with a
    legend), or in one color. Durations (such as revisits or latencies) are
    shown in a unit. Rows without a value (such as the revisit of a target
    never observed) are shown in a neutral color.

    Args:
        results (geopandas.GeoDataFrame | geopandas.GeoSeries): The results,
            with geometries in longitude and latitude.
        column (str | None): The column of the values that color the
            results, or `None` to color them by group or in one color.
        by (str | None): The column whose values group the results (such as
            `"satellite"`), each in a color, or `None`.
        unit (datetime.timedelta): The unit of durations.
        cmap (str | matplotlib.colors.Colormap): The colors of values.
        vmin (float | None): The value of the first color, or `None` for the
            least value.
        vmax (float | None): The value of the last color, or `None` for the
            greatest value.
        norm (matplotlib.colors.Normalize | None): The normalization of
            values to colors (such as logarithmic), instead of `vmin` and
            `vmax`.
        colors (Sequence[str] | Mapping): The colors of groups, in order (or
            by group); the first is the color of results without groups.
        names (Mapping | Callable | None): The names of groups in the
            legend, by value (or a function of it), or `None` for their
            values.
        label (str | None): The label of the colorbar, or `None` for the
            name of the column (with the unit of durations).
        missing (str | None): The label in the legend of results without a
            value (or group, shown in a neutral color), or `None` for none.
        name (str | None): The label in the legend of results of one color
            (neither by a column nor by group), or `None` for none.
        legend (str | None): The location of the legend of groups (or of
            results without values, or named), or `None` for none. Entries
            are added to the legend of earlier layers.
        colorbar (bool): `True` to add a colorbar of values.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            a new map of the globe (see `create_map`).
        **kwargs: The styles of the geometries (such as `markersize`,
            `alpha`, `edgecolor`, or `linewidth`, or a `color` or
            `facecolor`, such as `"none"` for outlines, of results colored
            neither by a column nor by group), as of
            `geopandas.GeoDataFrame.plot`.

    Returns:
        cartopy.mpl.geoaxes.GeoAxes: the map axes
    """
    if column is not None and by is not None:
        raise ValueError("results are colored by a column or by a group, not both")
    kwargs = _style(kwargs)
    if ax is not None and not hasattr(ax, "projection"):
        raise ValueError("ax must be map axes (with a cartopy projection)")
    if isinstance(results, gpd.GeoSeries):
        results = gpd.GeoDataFrame(geometry=results)
    if not isinstance(results, gpd.GeoDataFrame):
        raise ValueError("results must be a geopandas GeoDataFrame or GeoSeries")
    for required in (column, by):
        if required is not None and required not in results.columns:
            raise ValueError(f"the results have no column {required!r}")
    values = None if column is None else _values(results[column], unit)
    ax = create_map() if ax is None else ax
    projected = _project_frame(results, ax.projection)
    kind = _kind(projected.geometry)
    geometries = projected.geometry.to_numpy()
    shown = ~shapely.is_missing(geometries) & ~shapely.is_empty(geometries)
    handles = []
    if column is not None:
        norm = _norm(values, vmin, vmax, norm)
        _draw(
            projected,
            ax,
            values=values,
            groups=None,
            colors={},
            cmap=cmap,
            norm=norm,
            missing=MISSING,
            style=kwargs,
        )
        if colorbar:
            _add_colorbar(ax, cmap, norm, _label(label, column, results[column], unit))
        if missing is not None and (shown & ~np.isfinite(values)).any():
            handles.append(_handle(kind, MISSING, missing, kwargs))
    elif by is not None:
        group_colors = _group_colors(distinct_values(results[by]), colors)
        _draw(
            projected,
            ax,
            values=None,
            groups=results[by],
            colors=group_colors,
            cmap=None,
            norm=None,
            missing=MISSING,
            style=kwargs,
        )
        handles.extend(
            _handle(kind, color, group_name(names, group), kwargs)
            for group, color in group_colors.items()
        )
        if missing is not None and (shown & results[by].isna().to_numpy()).any():
            handles.append(_handle(kind, MISSING, missing, kwargs))
    else:
        first = kwargs.get("color", _first_color(colors))
        if name is not None:
            handles.append(_handle(kind, first, name, kwargs))
        _draw(
            projected,
            ax,
            values=None,
            groups=None,
            colors={None: first},
            cmap=None,
            norm=None,
            missing=MISSING,
            style=kwargs,
        )
    if legend is not None and handles:
        _add_legend(ax, handles, legend)
    return ax


def _split_track(
    longitudes: np.ndarray, latitudes: np.ndarray, breaks: np.ndarray
) -> list[np.ndarray]:
    """
    Splits a track (longitudes and latitudes, degrees) into lines: at breaks
    (such as gaps in time) and where it crosses the antimeridian, at the
    latitude interpolated there.
    """
    lines = []
    current = [(longitudes[0], latitudes[0])] if len(longitudes) else []
    for k in range(1, len(longitudes)):
        lon_0, lat_0 = longitudes[k - 1], latitudes[k - 1]
        lon_1, lat_1 = longitudes[k], latitudes[k]
        if breaks[k]:
            lines.append(np.array(current))
            current = [(lon_1, lat_1)]
            continue
        if abs(lon_1 - lon_0) > 180:
            edge = 180.0 if lon_0 > 0 else -180.0
            unwrapped = lon_1 + 2 * edge
            fraction = (edge - lon_0) / (unwrapped - lon_0)
            latitude = lat_0 + fraction * (lat_1 - lat_0)
            current.append((edge, latitude))
            lines.append(np.array(current))
            current = [(-edge, latitude)]
        current.append((lon_1, lat_1))
    if current:
        lines.append(np.array(current))
    return [line for line in lines if len(line) > 1]


def plot_track(
    track: gpd.GeoDataFrame,
    *,
    by: str | None = "satellite",
    max_gap: timedelta | None = None,
    colors: Sequence[str] | Mapping[Any, str] = COLORS,
    names: Mapping[Any, str] | Callable[[Any], str] | None = None,
    name: str | None = None,
    legend: str | None = "lower left",
    ax: Any = None,
    **kwargs,
) -> Any:
    """
    Plots tracks on a map: lines through the points of each platform (such
    as the subsatellite points of `collect_orbit_track`, or the positions of
    aircraft) in the order of their times, broken at gaps in time and where
    they cross the edge of the map.

    Args:
        track (geopandas.GeoDataFrame): The points of the tracks, with the
            `time` of each.
        by (str | None): The column of the platform of each point (such as
            `"satellite"`), each in a color (and points of no platform in a
            neutral color), or `None` for one track.
        max_gap (datetime.timedelta | None): The longest time between
            consecutive points of a line, or `None` for twice the most common
            time between them (of points at distinct times).
        colors (Sequence[str] | Mapping): The colors of the platforms, in
            order (or by platform).
        names (Mapping | Callable | None): The names of the platforms in the
            legend, or `None` for their values.
        name (str | None): The label in the legend of the tracks, if of one
            color (one track, or a `color` of every track), or `None` for
            none.
        legend (str | None): The location of the legend of platforms (if
            more than one, each in a color) or of the tracks (if named), or
            `None` for none.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            a new map of the globe (see `create_map`).
        **kwargs: The styles of the lines (such as `linewidth`, `linestyle`,
            or `alpha`, or a `color` of every track), as of
            `matplotlib.axes.Axes.plot`.

    Returns:
        cartopy.mpl.geoaxes.GeoAxes: the map axes
    """
    if "time" not in track.columns:
        raise ValueError("the track has no time column")
    if by is not None and by not in track.columns:
        raise ValueError(f"the track has no column {by!r}")
    track = _geographic(track)
    ax = create_map() if ax is None else ax
    options = {"linewidth": 1.0, **_style(kwargs)}
    color = options.pop("color", None)
    fixed = color is not None
    groups = [None] if by is None else distinct_values(track[by])
    group_colors = (
        {group: color or INK for group in groups}
        if by is None or color is not None
        else _group_colors(groups, colors)
    )
    if by is not None and track[by].isna().any():
        # the points of no platform, as one track in a neutral color
        groups.append(_NO_GROUP)
        group_colors[_NO_GROUP] = color or MISSING
    handles = []
    geometries = track.geometry.to_numpy()
    track = track[~shapely.is_missing(geometries) & ~shapely.is_empty(geometries)]
    for group in groups:
        if group is None:
            rows = track
        elif group is _NO_GROUP:
            rows = track[track[by].isna()]
        else:
            rows = track[track[by] == group]
        rows = rows.sort_values("time")
        if rows.empty:
            continue
        times = pd.to_datetime(rows["time"], utc=True)
        steps = times.diff()
        gap = max_gap
        if gap is None:
            # twice the most common time between distinct times, or none
            mode = steps[steps > pd.Timedelta(0)].mode()
            gap = 2 * mode.iloc[0] if len(mode) else pd.Timedelta.max
        breaks = (steps > pd.Timedelta(gap)).to_numpy()
        lines = _split_track(
            (rows.geometry.x.to_numpy() + 180) % 360 - 180,
            rows.geometry.y.to_numpy(),
            breaks,
        )
        geometries = _project_geometries(
            [shapely.LineString(line) for line in lines], ax.projection
        )
        color = group_colors[group]
        for geometry in geometries:
            for part in shapely.get_parts(geometry):
                if part.is_empty or shapely.get_type_id(part) != 1:
                    continue
                xy = shapely.get_coordinates(part)
                ax.plot(xy[:, 0], xy[:, 1], color=color, **options)
        if group is _NO_GROUP:
            handles.append(_handle("line", color, "No value", options))
        elif group is not None:
            handles.append(_handle("line", color, group_name(names, group), options))
    one_color = by is None or fixed
    if one_color:
        handles = (
            []
            if name is None
            else [_handle("line", next(iter(group_colors.values())), name, options)]
        )
    if legend is not None and handles and (one_color or len(handles) > 1):
        _add_legend(ax, handles, legend)
    return ax


def plot_stations(
    stations: Sequence[Any] | gpd.GeoDataFrame,
    *,
    labels: bool = True,
    color: str = INK,
    marker: str = "*",
    markersize: float = 9,
    name: str | None = None,
    legend: str | None = "lower left",
    ax: Any = None,
) -> Any:
    """
    Plots stations on a map (such as the ground stations of downlinks, or
    radars): a marker at each, labeled with its name.

    Args:
        stations (Sequence | geopandas.GeoDataFrame): The stations: with a
            `latitude`, `longitude`, and `name` each (such as
            `tatc.schemas.GroundStation`), or points with a `name` column.
        labels (bool): `True` to label the stations with their names.
        color (str): The color of the markers and labels.
        marker (str): The marker of the stations.
        markersize (float): The size of the markers (points).
        name (str | None): The label of the stations in the legend, or
            `None` for none.
        legend (str | None): The location of the legend (if named), or
            `None` for none.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            a new map of the globe (see `create_map`).

    Returns:
        cartopy.mpl.geoaxes.GeoAxes: the map axes
    """
    if isinstance(stations, gpd.GeoDataFrame):
        longitudes, latitudes = _positions(stations)
        names = (
            stations["name"].fillna("").astype(str).tolist()
            if "name" in stations.columns
            else [""] * len(stations)
        )
    else:
        longitudes = np.array([station.longitude for station in stations], dtype=float)
        latitudes = np.array([station.latitude for station in stations], dtype=float)
        names = [str(getattr(station, "name", None) or "") for station in stations]
    ax = create_map() if ax is None else ax
    if name is not None and legend is not None:
        _add_legend(ax, [_handle("point", color, name, {"marker": marker})], legend)
    if len(longitudes) == 0:
        return ax
    xy = ax.projection.transform_points(_crs().PlateCarree(), longitudes, latitudes)
    shown = np.isfinite(xy[:, :2]).all(axis=1)
    ax.plot(
        xy[shown, 0],
        xy[shown, 1],
        linestyle="none",
        marker=marker,
        markersize=markersize,
        color=color,
        zorder=5,
    )
    if labels:
        for (x, y), name in zip(xy[shown, :2], np.asarray(names, dtype=object)[shown]):
            ax.annotate(
                name,
                (x, y),
                xytext=(0, 5),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=7,
                color=color,
                zorder=5,
            )
    return ax


def _rising_name(value: Any) -> str:
    """Gets the name of an occultation that rises (or sets)."""
    return "Rising" if bool(value) else "Setting"


def plot_azimuths(
    observations: gpd.GeoDataFrame,
    column: str = "tp_tx_azimuth",
    *,
    by: str | None = "is_rising",
    colors: Sequence[str] | Mapping[Any, str] = COLORS,
    names: Mapping[Any, str] | Callable[[Any], str] | None = None,
    name: str | None = None,
    legend: str | None = "lower left",
    ax: Any = None,
    **kwargs,
) -> Any:
    """
    Plots the azimuths of observations on a map: an arrow at the `position`
    of each (or else its point), toward its azimuth (degrees clockwise from
    north), such as the azimuth of the transmitter from the tangent point of
    a radio occultation, colored by group (by default, rising and setting).
    Each arrow points toward its azimuth on the ground, as the map shows the
    ground around it.

    Args:
        observations (geopandas.GeoDataFrame): The observations.
        column (str): The column of the azimuths (degrees).
        by (str | None): The column whose values group the observations
            (those of no group in a neutral color), or `None` for one group.
        colors (Sequence[str] | Mapping): The colors of the groups, in order
            (or by group).
        names (Mapping | Callable | None): The names of the groups in the
            legend, or `None` for their values (rising and setting, by
            `is_rising`).
        name (str | None): The label in the legend of observations without
            groups (`by=None`), or `None` for none.
        legend (str | None): The location of the legend of groups, or `None`
            for none.
        ax (cartopy.mpl.geoaxes.GeoAxes | None): The map axes, or `None` for
            a new map of the globe (see `create_map`).
        **kwargs: The styles of the arrows (such as `scale` or `width`, or a
            `color` of observations without groups), as of
            `matplotlib.axes.Axes.quiver`.

    Returns:
        cartopy.mpl.geoaxes.GeoAxes: the map axes
    """
    for required in (column, by):
        if required is not None and required not in observations.columns:
            raise ValueError(f"the observations have no column {required!r}")
    ax = create_map() if ax is None else ax
    longitudes, latitudes = _positions(observations)
    azimuths = np.radians(observations[column].to_numpy(dtype=float))
    # the components of a unit vector toward each azimuth on the ground, in
    # degrees of longitude and latitude (a degree of longitude spans less
    # ground away from the equator), which cartopy projects onto the map
    with np.errstate(divide="ignore", invalid="ignore"):
        east = np.sin(azimuths) / np.maximum(np.cos(np.radians(latitudes)), 1e-6)
        north = np.cos(azimuths)
        length = np.hypot(east, north)
        east, north = east / length, north / length
    if by == "is_rising" and names is None:
        names = _rising_name
    options = {"scale": 40, "scale_units": "width", "width": 0.0025, **_style(kwargs)}
    if "transform" in options:
        raise ValueError("the arrows are drawn at the longitudes and latitudes")
    color = options.pop("color", None)
    if color is not None and by is not None:
        raise ValueError(
            "color gives every observation one color, so it cannot color them "
            "by group (see colors)"
        )
    groups = [None] if by is None else distinct_values(observations[by])
    group_colors = (
        {None: color or _first_color(colors)}
        if by is None
        else _group_colors(groups, colors)
    )
    if by is not None and observations[by].isna().any():
        # the observations of no group, in a neutral color
        groups.append(_NO_GROUP)
        group_colors[_NO_GROUP] = MISSING
    handles = []
    for group in groups:
        rows = np.ones(len(observations), dtype=bool)
        if group is _NO_GROUP:
            rows = observations[by].isna().to_numpy()
        elif group is not None:
            rows = (observations[by] == group).to_numpy()
        rows = rows & np.isfinite(longitudes) & np.isfinite(east)
        if not rows.any():
            continue
        color = group_colors[group]
        ax.quiver(
            longitudes[rows],
            latitudes[rows],
            east[rows],
            north[rows],
            color=color,
            transform=_crs().PlateCarree(),
            **options,
        )
        if group is _NO_GROUP:
            handles.append(_handle("line", color, "No value", {}))
        elif group is not None:
            handles.append(_handle("line", color, group_name(names, group), {}))
        elif name is not None:
            handles.append(_handle("line", color, name, {}))
    if legend is not None and handles:
        _add_legend(ax, handles, legend)
    return ax
