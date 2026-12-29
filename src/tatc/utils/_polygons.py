"""
Internal helpers of polygons on the sphere: splitting them at the antimeridian
and over the poles, and the great circle arcs of their boundaries.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import shapely
from shapely import make_valid
from shapely.geometry import (
    GeometryCollection,
    LineString,
    MultiPolygon,
    Polygon,
)
from shapely.ops import split

from .._core.ellipsoid import get_surface_directions, get_surface_normal
from .._core.warnings import warn


def project_equal_area(geometry: Any, segment: float = 0.5) -> Any:
    """
    Projects geometries with edges straight in longitude and latitude (as
    clipped, or as cells of latitude and longitude) to a cylindrical
    equal-area projection (longitude and the sine of latitude, in radians),
    with their edges divided into segments of at most `segment` degrees, so
    that their areas there are their areas on the unit sphere.

    Args:
        geometry (Any): The geometry, or an array of geometries.
        segment (float): The longest segment (degrees).

    Returns:
        Any: the projected geometry (or array)
    """
    return shapely.transform(
        shapely.segmentize(geometry, segment),
        lambda xy: np.column_stack(
            [np.radians(xy[:, 0]), np.sin(np.radians(xy[:, 1]))]
        ),
    )


def find_cells(
    cells: npt.ArrayLike, longitude: npt.ArrayLike, latitude: npt.ArrayLike
) -> npt.NDArray[np.intp]:
    """
    Finds the cell (by position) that contains each place: the first that
    does, so that a place on the boundary of several (on an edge or a corner
    between them) is in one of them. Longitudes are taken modulo 360
    degrees, and a place on the antimeridian is also found in cells that end
    at 180 degrees.

    Args:
        cells (numpy.typing.ArrayLike): The cells (polygons in longitude and
            latitude, degrees, within -180 to 180 degrees of longitude).
        longitude (numpy.typing.ArrayLike): The longitudes (degrees).
        latitude (numpy.typing.ArrayLike): The latitudes (degrees).

    Returns:
        numpy.typing.NDArray: the index of each place's cell, or `-1` for
            none (or an unknown place)
    """
    cells = np.asarray(cells)
    longitude = (np.asarray(longitude, dtype=float) + 180) % 360 - 180
    latitude = np.asarray(latitude, dtype=float)
    index = np.full(len(longitude), -1, dtype=np.intp)
    known = np.flatnonzero(np.isfinite(longitude) & np.isfinite(latitude))
    if len(known) == 0 or len(cells) == 0:
        return index
    tree = shapely.STRtree(cells)

    def assign(rows: npt.NDArray[np.intp], places_longitude: npt.NDArray) -> None:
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


def flatten_polygons(pgons: list[Polygon | MultiPolygon]) -> list[Polygon]:
    """
    Flattens a list of Polygon/MultiPolygon geometries into a flat list of
    Polygon, unpacking any MultiPolygon into its constituent polygons.

    Args:
       pgons (list[shapely.geometry.Polygon | shapely.geometry.MultiPolygon]):
           The geometries to flatten.

    Returns:
       list[shapely.geometry.Polygon]: The flattened list of polygons.
    """
    return [g for p in pgons for g in (p.geoms if isinstance(p, MultiPolygon) else [p])]


def wrap_polygon_over_pole(
    polygon: Polygon | MultiPolygon, pole: int
) -> Polygon | MultiPolygon:
    """
    Wraps polygon coordinates over a pole (`pole` = 1 for the North pole,
    -1 for the South pole). Due to buffering and projection, sometimes
    latitudes exceed the pole (i.e. exceed 90 * pole degrees). This method
    wraps them to the correct latitude between -90 and 90 degrees and
    adjusts the longitude by 180 degrees. Only coordinates exceeding the
    pole are shifted; other coordinates are left unchanged.

    This method requires a polygon exceeding the pole to be confined to one
    side of the prime meridian: this is guaranteed by `split_polygon_over_pole`,
    which is the only caller, since it splits off any piece straddling the
    prime meridian before wrapping. A polygon violating this precondition
    would produce a self-intersecting (invalid) ring.

    Note: this method only changes coordinates: it does not create a MultiPolygon.

    Args:
       polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon to wrap.
       pole (int): 1 for the North pole, -1 for the South pole.

    Returns:
       shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The wrapped polygon.
    """
    if isinstance(polygon, Polygon):
        exterior = shapely.get_coordinates(polygon.exterior)
        if np.all(exterior[:, 1] * pole <= 90):
            # no wrapping necessary
            return polygon
        # map latitudes beyond the pole back between -90 and 90, adjusting longitude by 180 degrees
        lat_shift = 180 if np.all(exterior[:, 0] <= 0) else -180

        def wrap(coords: npt.NDArray) -> npt.NDArray:
            beyond = coords[:, 1] * pole >= 90
            return np.column_stack(
                [
                    np.where(beyond, coords[:, 0] + lat_shift, coords[:, 0]),
                    np.where(beyond, pole * 180 - coords[:, 1], coords[:, 1]),
                ]
            )

        return shapely.transform(polygon, wrap)
    # recursive call for each polygon
    return MultiPolygon(
        flatten_polygons([wrap_polygon_over_pole(p, pole) for p in polygon.geoms])
    )


def get_centers(geometry: npt.NDArray) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Gets the longitudes and latitudes (degrees) of the centers of geometries:
    their centroids, or, of those of several parts spanning more than 180
    degrees of longitude (as regions split at the antimeridian, see
    `tatc.utils.geometry.split_polygon`), the mean of the Earth-centered unit
    vectors of the centroids of their parts, weighted by their areas.
    """
    centroid = shapely.centroid(geometry)
    longitude = shapely.get_x(centroid).astype(float)
    latitude = shapely.get_y(centroid).astype(float)
    bounds = shapely.bounds(geometry)
    split = np.flatnonzero(
        (shapely.get_num_geometries(geometry) > 1) & (bounds[:, 2] - bounds[:, 0] > 180)
    )
    if len(split):
        parts, owner = shapely.get_parts(geometry[split], return_index=True)
        weight = shapely.area(parts)
        total = np.bincount(owner, weights=weight, minlength=len(split))
        # parts without area (of geometries without area) weigh equally
        weight = np.where(total[owner] > 0, weight, 1.0)
        part_centroid = shapely.centroid(parts)
        vectors = get_surface_normal(
            shapely.get_x(part_centroid), shapely.get_y(part_centroid)
        ).T
        summed = np.zeros((len(split), 3))
        np.add.at(summed, owner, vectors * weight[:, None])
        longitude[split] = np.degrees(np.arctan2(summed[:, 1], summed[:, 0]))
        latitude[split] = np.degrees(
            np.arctan2(summed[:, 2], np.hypot(summed[:, 0], summed[:, 1]))
        )
    return longitude, latitude


def split_polygon_over_pole(
    polygon: Polygon | MultiPolygon, pole: int
) -> Polygon | MultiPolygon:
    """
    Splits a polygon that encompasses a pole (`pole` = 1 for the North
    pole, -1 for the South pole; i.e. exceeds 90 * pole degrees latitude)
    into a valid MultiPolygon on the standard (-180, -90, 180, 90) plane.
    The polygon is first split along the pole latitude; any resulting
    piece that also straddles the prime meridian (0 degrees longitude)
    while beyond the pole is split again there, since such a piece cannot
    be wrapped to one side in a single step. Each piece exceeding the pole
    latitude is then wrapped to its correct latitude/longitude. A polygon
    that does not exceed the pole latitude is returned unchanged.

    Args:
       polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon to split.
       pole (int): 1 for the North pole, -1 for the South pole.

    Returns:
       shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The split polygon.
    """
    if isinstance(polygon, Polygon):
        if np.all(shapely.get_coordinates(polygon.exterior)[:, 1] * pole <= 90):
            # no splitting necessary
            return polygon
        # split polygon along the pole
        pole_line = LineString([(-360, 90 * pole), (360, 90 * pole)])
        parts = split(polygon, pole_line)
        # check and split part over prime meridian if necessary
        meridian_line = LineString([(0, 90 * pole), (0, 180 * pole)])
        for part in parts.geoms:
            if part.crosses(meridian_line):
                parts = GeometryCollection(
                    [g for g in parts.geoms if g != part]
                    + list(split(part, meridian_line).geoms)
                )
        # convert to a multi polygon
        if isinstance(parts, GeometryCollection):
            parts = convert_collection_to_polygon(parts)
        # return polygon with components wrapped over the pole
        return wrap_polygon_over_pole(parts, pole)
    # recursive call for each polygon
    return MultiPolygon(
        flatten_polygons([split_polygon_over_pole(p, pole) for p in polygon.geoms])
    )


def wrap_polygon_over_antimeridian(
    polygon: Polygon | MultiPolygon,
) -> Polygon | MultiPolygon:
    """
    Wraps polygon coordinates over the antimeridian. Due to buffering and projection,
    sometimes longitudes exceed 180 degrees. This method wraps them to
    the correct longitude between -180 and 180 degrees by adding or
    subtracting 360 degrees to every coordinate.

    This method requires all coordinates to be at or beyond the same side
    of the antimeridian (all at or below -180 degrees, or all at or above
    180 degrees): this is guaranteed by `split_polygon_antimeridian`, which
    is the only caller, since it splits along a single meridian line before
    wrapping, confining each resulting piece to one side.

    Note: this method only changes coordinates: it does not create a MultiPolygon.

    Args:
       polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon to wrap.

    Returns:
       shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The wrapped polygon.
    """
    if isinstance(polygon, Polygon):
        longitude = shapely.get_coordinates(polygon.exterior)[:, 0]
        if np.all((longitude >= -180) & (longitude <= 180)):
            # no wrapping necessary
            return polygon
        # map longitudes from (-540, -180] to (-180, 180], or from [180, 540)
        # to [-180, 180)
        offset = 360 if np.all(longitude <= -180) else -360
        return shapely.transform(polygon, lambda coords: coords + [offset, 0])
    # recursive call for each polygon
    return MultiPolygon(
        flatten_polygons([wrap_polygon_over_antimeridian(p) for p in polygon.geoms])
    )


def convert_collection_to_polygon(
    collection: GeometryCollection,
) -> Polygon | MultiPolygon:
    """
    Converts a GeometryCollection to a Polygon or MultiPolygon. Quick clipping
    can create dirty results with points or lines on boundaries. This method
    drops any points or lines from a GeometryCollection, flattens any
    MultiPolygon members into their constituent polygons, and returns a
    single Polygon if only one remains, or a MultiPolygon otherwise
    (empty if no polygons remain). Any other geometry is taken as a collection
    of its parts.

    Args:
       collection (shapely.geometry.GeometryCollection): The geometry collection to convert.

    Returns:
       shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The converted polygon.
    """
    parts = shapely.get_parts(shapely.get_parts(collection))
    pgons = [part for part in parts if isinstance(part, Polygon)]
    return pgons[0] if len(pgons) == 1 else MultiPolygon(pgons)


def repair_polygon(polygon: Polygon | MultiPolygon) -> Polygon | MultiPolygon:
    """
    Repairs a polygon if it is invalid (such as one whose boundary crosses
    itself), keeping only the polygons of its repair, if any (a polygon without
    area, such as the footprint of a line, becomes a line).

    Args:
       polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon.

    Returns:
       shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The valid polygon.
    """
    if polygon.is_valid:
        return polygon
    repaired = make_valid(polygon)
    if isinstance(repaired, GeometryCollection):
        return convert_collection_to_polygon(repaired)
    return repaired


def split_polygon_antimeridian(
    polygon: Polygon | MultiPolygon,
) -> Polygon | MultiPolygon:
    """
    Splits a polygon that crosses the antimeridian (180 degrees longitude)
    into a valid MultiPolygon on the standard (-180, 180) longitude range.
    A crossing is either a jump, where adjacent exterior vertices differ by
    more than 180 degrees of longitude (the shorter way around the globe
    crosses the antimeridian), or a coordinate beyond +/-180 degrees (the
    exterior continues past the antimeridian). A seam edge between vertices
    both on the antimeridian (e.g. from -180 to 180 degrees along the edge of
    a polygon spanning all longitudes) is not a jump, unless the exterior
    encircles a pole.

    Two cases are handled differently:

    - If the exterior encircles a pole (its longitude winds a full 360
      degrees around the globe, e.g. a polar cap that does not itself
      exceed +/-90 degrees latitude, or a polygon such as Antarctica that
      already includes edges along the pole and the anti-meridian), it is
      reconstructed in its vertex order (which need not be monotonic in
      longitude, as a coastline is not), unrolled across the anti-meridian,
      closed with a flattened edge along the pole, and split along the
      anti-meridian into the standard longitude range.
    - Otherwise, coordinates are "unrolled" past +/-180 degrees according to
      the cumulative jump direction, split along the antimeridian that the
      unrolled coordinates cross, and wrapped back with
      `wrap_polygon_over_antimeridian`.

    A polygon with no crossing is returned unchanged. Note: this function
    only supports polygons that span LESS than 360 degrees longitude, other
    than polar caps and polygons spanning exactly -180 to 180 degrees. Holes
    are not split (nor kept): `split_polygon` splits each as a polygon.

    Args:
       polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon to split.

    Returns:
       shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The split polygon.
    """
    if isinstance(polygon, Polygon):
        exterior = shapely.get_coordinates(polygon.exterior)
        lon = exterior[:, 0]
        diff = np.diff(lon)
        # jumps: adjacent coordinate longitudes differ by more than 180 degrees,
        # distinguishing seam edges between vertices both on the anti-meridian
        jump = np.abs(diff) > 180
        seam = (np.abs(lon[:-1]) == 180) & (np.abs(lon[1:]) == 180)
        # net longitude winding of the exterior (+/-360 degrees around a pole),
        # taking each jump (including seam edges) the shorter way around
        winding = np.sum(diff - 360 * np.where(jump, np.round(diff / 360), 0))
        # check if this polygon contains a pole
        if np.abs(winding) > 180:
            # (lon, lat) only, discarding any z-dimension, without the closing vertex
            ring = exterior[:-1, :2]
            # determine if contains north or south pole based on sign of mean latitude
            n_s = 1 if ring[:, 1].mean() > 0 else -1
            # start the ring after a crossing of the anti-meridian and unroll
            # its longitudes across any others, keeping the vertex order (the
            # ring need not be monotonic in longitude, as a coastline is not)
            step = np.diff(np.append(ring[:, 0], ring[0, 0]))
            crossings = np.flatnonzero(np.abs(step) > 180)
            if len(crossings) > 0:
                ring = np.roll(ring, -(crossings[0] + 1), axis=0)
            # unroll around the whole ring, back to its first vertex (shifted
            # by the full winding of 360 degrees)
            ring = np.concatenate([ring, ring[:1]])
            step = np.diff(ring[:, 0])
            step -= 360 * np.where(np.abs(step) > 180, np.round(step / 360), 0)
            lon = ring[0, 0] + np.concatenate([[0], np.cumsum(step)])
            # close the unrolled ring along the pole, and split it along the
            # anti-meridian into the standard (-180, 180) longitude range
            cap = make_valid(
                Polygon(
                    np.concatenate(
                        [
                            np.column_stack([lon, ring[:, 1]]),
                            [[lon[-1], 90 * n_s], [lon[0], 90 * n_s]],
                        ]
                    )
                )
            )
            pieces = [
                shapely.transform(
                    shapely.intersection(cap, shapely.box(west, -90, west + 360, 90)),
                    lambda coords, offset=west: coords - [offset + 180, 0],
                )
                for west in (-540, -180, 180)
            ]
            parts = shapely.union_all(pieces)
            if isinstance(parts, GeometryCollection):
                parts = convert_collection_to_polygon(parts)
            return parts
        # find anti-meridian crossings and calculate shift direction
        # coords from W -> E (shift < 0) will add 360 degrees to E component
        # coords from E -> W (shift > 0) will subtract 360 degrees from W component
        # (seam edges are not crossings outside of a polar cap)
        jump &= ~seam
        shift = np.insert(np.cumsum(np.where(jump, np.round(diff / 360), 0)), 0, 0)
        unrolled = lon - 360 * shift
        if np.all(np.abs(unrolled) <= 180):
            # no jumps and no coordinates beyond the anti-meridian
            return polygon
        pgon = Polygon(np.column_stack([unrolled, exterior[:, 1]]))
        # split along the anti-meridian that the unrolled coordinates cross
        shift_dir = -180 if unrolled.min() < -180 else 180
        parts = split(pgon, LineString([(shift_dir, -180), (shift_dir, 180)]))
        # convert to multi polygon
        if isinstance(parts, GeometryCollection):
            parts = convert_collection_to_polygon(parts)
        # return polygon with components wrapped over anti-meridian
        return wrap_polygon_over_antimeridian(parts)
    if isinstance(polygon, MultiPolygon):
        # recursive call for each polygon
        return MultiPolygon(
            flatten_polygons([split_polygon_antimeridian(p) for p in polygon.geoms])
        )
    raise ValueError("Unknown geometry: " + str(type(polygon)))


def is_within_planar_domain(polygon: Polygon | MultiPolygon) -> bool:
    """
    Checks, vectorized across coordinates, whether a polygon lies within the
    standard (-180, -90, 180, 90) longitude and latitude domain without
    crossing the anti-meridian (no adjacent coordinates, even across rings,
    differ by more than 180 degrees of longitude), in which case it needs no
    splitting (see `split_polygon`).

    Args:
        polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon.

    Returns:
        bool: True, if the polygon needs no splitting
    """
    if not isinstance(polygon, (Polygon, MultiPolygon)):
        return False
    coordinates = shapely.get_coordinates(polygon)
    return bool(
        np.all(np.abs(coordinates[:, 0]) <= 180)
        and np.all(np.abs(coordinates[:, 1]) <= 90)
        and np.all(np.abs(np.diff(coordinates[:, 0])) <= 180)
    )


def split_polygon(
    polygon: Polygon | MultiPolygon,
) -> Polygon | MultiPolygon:
    """
    Splits a Polygon into a MultiPolygon if it crosses the anti-meridian
    (180 degrees longitude), exceeds the north pole (90 degrees latitude), or
    exceeds the south pole (-90 degrees latitude). The anti-meridian may be
    crossed either by a jump between adjacent vertices (e.g. from 170 to
    -170 degrees) or by coordinates beyond +/-180 degrees (e.g. from 170 to
    190 degrees). Note: this function only supports polygons that span LESS
    than 360 degrees longitude, other than polar caps (encircling a pole)
    and polygons spanning exactly -180 to 180 degrees. Operates on
    (longitude, latitude) only: any z-dimension of a polygon that is split is
    discarded. Use `project_polygon_to_elevation` to add elevation back after
    splitting.

    Args:
        polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The polygon to split.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The split polygon.
    """
    if not is_within_planar_domain(polygon):
        if isinstance(polygon, MultiPolygon) and any(
            len(part.interiors) > 0 for part in polygon.geoms
        ):
            # split each part (with its holes) separately
            polygon = MultiPolygon(
                flatten_polygons([split_polygon(part) for part in polygon.geoms])
            )
        elif isinstance(polygon, Polygon) and len(polygon.interiors) > 0:
            # split the exterior and each hole as polygons of their own (so
            # that holes across the anti-meridian or around a pole are split
            # like exteriors) and subtract the holes from the exterior
            polygon = split_polygon(Polygon(polygon.exterior)).difference(
                shapely.union_all(
                    [split_polygon(Polygon(ring)) for ring in polygon.interiors]
                )
            )
            if isinstance(polygon, GeometryCollection):
                polygon = convert_collection_to_polygon(polygon)
        else:
            polygon = split_polygon_over_pole(
                split_polygon_over_pole(split_polygon_antimeridian(polygon), pole=-1),
                pole=1,
            )
    # invalid polygons can arise from narrow sensor geometries in polar regions
    if not polygon.is_valid:
        # try to fix geometry
        polygon = repair_polygon(polygon)
        if isinstance(polygon, MultiPolygon):
            # drop degenerate (zero-area) parts left by the repair
            parts = [p for p in polygon.geoms if p.area > 1e-20]
            polygon = parts[0] if len(parts) == 1 else MultiPolygon(parts)
    return polygon


def unproject_polygons(geometry: gpd.GeoSeries) -> npt.NDArray[np.object_]:
    """
    Converts polygons to WGS84 (EPSG:4326) coordinates (taken to be in them
    if they have no coordinate reference system). Those of a projection
    are straight in it, so their edges are divided into short segments, and
    are split where they cross the antimeridian or encircle a pole.
    """
    if geometry.crs is None:
        return geometry.to_numpy()
    if geometry.crs.is_geographic:
        return geometry.to_crs("EPSG:4326").to_numpy()
    bounds = geometry.bounds
    extent = np.maximum(bounds.maxx - bounds.minx, bounds.maxy - bounds.miny)
    # (empty polygons have no extent)
    segments = np.where(extent > 0, extent / 64, 1.0)
    geometry = gpd.GeoSeries(
        shapely.segmentize(shapely.force_2d(geometry.to_numpy()), segments),
        crs=geometry.crs,
    ).to_crs("EPSG:4326")
    return np.array([split_polygon(polygon) for polygon in geometry], dtype=object)


def build_split_polygons(longitude: npt.NDArray, latitude: npt.NDArray) -> npt.NDArray:
    """
    Builds polygons from rings of vertices (one ring per row, without its
    closing vertex), split along the anti-meridian and poles and repaired if
    invalid as by `split_polygon`, vectorized across polygons. A polygon
    whose vertices lie within the standard (-180, -90, 180, 90) domain but
    whose edges jump across the anti-meridian (without encircling a pole)
    is split by clipping its unrolled coordinates to each side of the
    anti-meridian, all such polygons at once; any other polygon that needs
    splitting or repair is passed to `split_polygon`. The parts of a split
    polygon may be ordered differently than by `split_polygon`.

    Args:
        longitude (numpy.typing.NDArray): The vertex longitudes (degrees,
            shape (M, K)).
        latitude (numpy.typing.NDArray): The vertex latitudes (degrees,
            shape (M, K)).

    Returns:
        numpy.typing.NDArray: the polygons (shape (M,)).
    """
    polygons = shapely.polygons(np.stack([longitude, latitude], axis=-1))
    diff = np.diff(np.concatenate([longitude, longitude[:, :1]], axis=1), axis=1)
    jump = np.abs(diff) > 180
    within = np.all(np.abs(longitude) <= 180, axis=1) & np.all(
        np.abs(latitude) <= 90, axis=1
    )
    needs_split = ~(within & ~np.any(jump, axis=1) & shapely.is_valid(polygons))
    # polygons that only jump across the anti-meridian: within the domain,
    # with no vertex on the anti-meridian, and not encircling a pole (whose
    # longitudes, taking each jump the shorter way around, wind 360 degrees)
    shift = np.where(jump, np.round(diff / 360), 0)
    candidate = (
        needs_split
        & within
        & np.any(jump, axis=1)
        & np.all(np.abs(longitude) < 180, axis=1)
        & (np.abs(np.sum(diff - 360 * shift, axis=1)) <= 180)
    )
    index = np.flatnonzero(candidate)
    if len(index) > 0:
        # unroll the longitudes past the anti-meridian across each jump
        unrolled = longitude[index] - 360 * np.concatenate(
            [np.zeros((len(index), 1)), np.cumsum(shift[index], axis=1)[:, :-1]],
            axis=1,
        )
        west = unrolled.min(axis=1) < -180
        east = unrolled.max(axis=1) > 180
        unrolled_polygons = shapely.polygons(
            np.stack([unrolled, latitude[index]], axis=-1)
        )
        # clip to the standard domain and to the other side of the
        # anti-meridian (on only one side), shifted back by 360 degrees
        keep = (west != east) & shapely.is_valid(unrolled_polygons)
        index, west = index[keep], west[keep]
        unrolled_polygons = unrolled_polygons[keep]
        inner = shapely.intersection(unrolled_polygons, shapely.box(-180, -90, 180, 90))
        outer = shapely.intersection(
            unrolled_polygons,
            shapely.box(np.where(west, -540, 180), -90, np.where(west, -180, 540), 90),
        )
        outer[west] = shapely.transform(outer[west], lambda c: c + [360, 0])
        outer[~west] = shapely.transform(outer[~west], lambda c: c - [360, 0])
        # the polygonal parts of each polygon
        parts, part_index = shapely.get_parts(
            np.concatenate([inner, outer]), return_index=True
        )
        part_index = part_index % len(index)
        polygonal = (shapely.get_type_id(parts) == 3) & (shapely.area(parts) > 0)
        grouped = [[] for _ in index]
        for part, i in zip(parts[polygonal], part_index[polygonal]):
            grouped[i].append(part)
        for i, group in zip(index, grouped):
            split_polygons = group[0] if len(group) == 1 else MultiPolygon(group)
            if len(group) > 0 and split_polygons.is_valid:
                polygons[i] = split_polygons
                needs_split[i] = False
    # split or repair any others
    for i in np.flatnonzero(needs_split):
        polygons[i] = split_polygon(polygons[i])
    return polygons


def get_boundary_arcs(
    geometry: Polygon | MultiPolygon, elevation: float = 0, max_segment: float = 1
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Gets the boundary of a (split, see `split_polygon`) geometry as great
    circle arcs between geocentric unit vectors (see
    `tatc._core.ellipsoid.get_surface_directions`). Edges, straight in longitude and latitude,
    are first divided into segments of at most `max_segment` degrees, over
    which a great circle arc departs from them by about a thousandth of a
    degree at most. Degenerate edges (for example, along a pole) and seams
    along the anti-meridian between parts of a split geometry, which are
    not boundaries, are omitted.

    Args:
        geometry (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The geometry.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.
        max_segment (float): The maximum length (degrees) of a segment.

    Returns:
        tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.float64]]:
            the unit vectors (shape (3, E)) at the start and end of each arc
    """
    rings = shapely.get_rings(
        shapely.get_parts(shapely.segmentize(geometry, max_segment))
    )
    coordinates, ring = shapely.get_coordinates(rings, return_index=True)
    if len(coordinates) == 0:
        return np.empty((3, 0)), np.empty((3, 0))
    # the edges between consecutive vertices of the same ring
    edge = ring[1:] == ring[:-1]
    start, end = coordinates[:-1][edge], coordinates[1:][edge]
    # seams: edges along the anti-meridian where the geometry continues
    # across it (on the opposite side of the anti-meridian)
    on_meridian = (np.abs(start[:, 0]) == 180) & (end[:, 0] == start[:, 0])
    seam = np.zeros(len(start), dtype=bool)
    seam[on_meridian] = shapely.intersects_xy(
        geometry,
        -start[on_meridian, 0],
        (start[on_meridian, 1] + end[on_meridian, 1]) / 2,
    )
    start_u = get_surface_directions(start[:, 0], start[:, 1], elevation)
    end_u = get_surface_directions(end[:, 0], end[:, 1], elevation)
    degenerate = np.linalg.norm(np.cross(start_u.T, end_u.T), axis=1) < 1e-12
    keep = ~seam & ~degenerate
    return start_u[:, keep], end_u[:, keep]


def get_nearest_arc_points(
    directions: npt.NDArray[np.float64],
    arcs: tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]],
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Computes the minimum angular distance from each of a set of directions
    to a set of great circle arcs (see `get_boundary_arcs`), each shorter
    than a half circle, and the nearest point on the arcs.

    Args:
        directions (numpy.typing.NDArray[numpy.float64]): The unit vectors (shape (3, N)).
        arcs (tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.float64]]):
            The unit vectors (shape (3, E)) at the start and end of each arc.

    Returns:
        tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.float64]]:
            the angular distances (radians, shape (N,)) and the unit vectors
            toward the nearest points (shape (3, N); the directions
            themselves if there are no arcs)
    """
    start, end = arcs
    directions = np.array(directions, dtype=float, copy=True, order="C")
    if start.shape[1] == 0:
        return np.full(directions.shape[1], np.pi), directions
    # unit normal to each arc's great circle and, within its plane, the
    # normals to the arc's ends (pointing into the arc)
    normal = np.cross(start.T, end.T).T
    normal /= np.linalg.norm(normal, axis=0)
    after_start = np.cross(normal.T, start.T).T
    before_end = np.cross(end.T, normal.T).T
    # imported here so that importing tatc does not import numba
    # pylint: disable-next=import-outside-toplevel
    from ._arcs import _find_nearest_arc_points

    return _find_nearest_arc_points(
        directions,
        *(
            np.ascontiguousarray(x, dtype=float)
            for x in (start, end, normal, after_start, before_end)
        ),
    )


def get_angular_distance_to_arcs(
    directions: npt.NDArray[np.float64],
    arcs: tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]],
) -> npt.NDArray[np.float64]:
    """
    Computes the minimum angular distance from each of a set of directions
    to a set of great circle arcs (see `get_nearest_arc_points`).

    Args:
        directions (numpy.typing.NDArray[numpy.float64]): The unit vectors (shape (3, N)).
        arcs (tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.float64]]):
            The unit vectors (shape (3, E)) at the start and end of each arc.

    Returns:
        numpy.typing.NDArray[numpy.float64]: the angular distances (radians, shape (N,))
    """
    return get_nearest_arc_points(directions, arcs)[0]


def check_drawn_latitudes(polygon: Polygon | MultiPolygon) -> None:
    """
    Checks that no part of a polygon given by a user lies wholly beyond a
    pole, as those drawn with their latitudes and longitudes swapped may. (A
    polygon that extends beyond a pole continues on its other side.)

    Args:
        polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The
            polygon, in longitude and latitude (degrees).

    Raises:
        ValueError: if a part has no latitudes from -90 to 90 degrees.
    """
    bounds = shapely.bounds(shapely.get_parts(polygon))
    beyond = np.flatnonzero((bounds[:, 1] > 90) | (bounds[:, 3] < -90))
    if len(beyond):
        _, south, _, north = bounds[beyond[0]]
        raise ValueError(
            f"a polygon has latitudes from {south:g} to {north:g} degrees, wholly "
            "beyond a pole: give its coordinates as (longitude, latitude)"
        )


def split_drawn_polygon(polygon: Polygon | MultiPolygon) -> Polygon | MultiPolygon:
    """
    Splits a polygon given by a user (such as a mask, a region, or a feature)
    at the anti-meridian and poles, with its edges as drawn: straight in
    longitude and latitude, whatever their length, and across the
    anti-meridian only where its longitudes are beyond 180 degrees. This
    differs from `split_polygon`, which takes an edge of more than 180 degrees
    of longitude to cross the anti-meridian, as in computed footprints. An
    edge of more than 180 (but less than 360) degrees may be meant so, and
    issues a warning.

    Args:
        polygon (shapely.geometry.Polygon | shapely.geometry.MultiPolygon): The
            polygon, in longitude and latitude (degrees).

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The split
            polygon (without elevations, if it is divided or split).

    Raises:
        ValueError: if a part of the polygon lies wholly beyond a pole (see
            `check_drawn_latitudes`).
    """
    if polygon.is_empty:
        return Polygon()
    check_drawn_latitudes(polygon)
    longitude, ring = shapely.get_coordinates(
        shapely.get_rings(shapely.get_parts(polygon)), return_index=True
    )
    longitude = longitude[:, 0]
    width = np.where(ring[1:] == ring[:-1], np.abs(np.diff(longitude)), 0)
    # (an edge from -180 to 180 degrees is around the Earth either way)
    long = (width > 180) & ~(
        (np.abs(longitude[1:]) == 180) & (np.abs(longitude[:-1]) == 180)
    )
    if not np.any(long):
        return split_polygon(polygon)
    unclear = np.flatnonzero(long & (width < 360))
    if len(unclear):
        first, last = longitude[unclear[0]], longitude[unclear[0] + 1]
        warn(
            f"a polygon has an edge from {first:g} to {last:g} degrees of longitude, "
            f"which is taken as drawn, spanning {width[unclear[0]]:g} degrees: for a "
            "polygon across the antimeridian, use longitudes beyond 180 degrees "
            "(such as from 170 to 190) or tatc.utils.split_polygon, or, to confirm "
            "the edge, divide it (see shapely.segmentize)"
        )
    return split_polygon(shapely.segmentize(shapely.force_2d(polygon), 90))
