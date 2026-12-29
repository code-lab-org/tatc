"""
Private helpers for the horizontal grids of fields (such as the variables of
a nature run): regular grids of latitude and longitude dimensions,
curvilinear grids of two-dimensional latitude and longitude coordinates (as
of a regional model on a projected grid), and unstructured grids of cells
with latitude and longitude coordinates (as of a model on a mesh).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from functools import cached_property
from typing import Any, Literal

import numpy as np
import numpy.typing as npt

from .. import constants
from .._core.ellipsoid import get_surface_normal

LATITUDE_NAMES = ("lat", "latitude", "XLAT", "latCell", "nav_lat")
"""The usual names of the latitudes of a field's grid."""

LONGITUDE_NAMES = ("lon", "longitude", "XLONG", "lonCell", "nav_lon")
"""The usual names of the longitudes of a field's grid."""


_AREA_NAMES = ("cell_area", "area", "areaCell")
"""The names of coordinates of the areas of a field's cells."""

_REACH_TOLERANCE = 1.1
"""The factor of the reach of a cell (about half its diagonal) beyond which a
place is outside a grid that is not regular, as cells vary in size (as the
widths in longitude of a grid's rows narrow toward the poles)."""


def unit_vectors(
    longitude: npt.ArrayLike, latitude: npt.ArrayLike
) -> npt.NDArray[np.float64]:
    """
    Gets the Earth-centered unit vectors of places on a sphere.

    Args:
        longitude (numpy.typing.ArrayLike): The longitudes (degrees).
        latitude (numpy.typing.ArrayLike): The latitudes (degrees).

    Returns:
        numpy.typing.NDArray: the unit vectors, of shape (n, 3)
    """
    return np.ascontiguousarray(
        get_surface_normal(np.ravel(longitude), np.ravel(latitude)).T
    )


def great_circle_distances(
    longitude0: npt.ArrayLike,
    latitude0: npt.ArrayLike,
    longitude1: npt.ArrayLike,
    latitude1: npt.ArrayLike,
) -> npt.NDArray[np.float64]:
    """
    Gets the great-circle distances (meters, on a sphere of the Earth's mean
    radius, by the haversine formula) between places, broadcast together
    (not a number where a place is not).

    Args:
        longitude0 (numpy.typing.ArrayLike): The longitudes of the first
            places (degrees).
        latitude0 (numpy.typing.ArrayLike): The latitudes of the first places
            (degrees).
        longitude1 (numpy.typing.ArrayLike): The longitudes of the second
            places (degrees).
        latitude1 (numpy.typing.ArrayLike): The latitudes of the second
            places (degrees).

    Returns:
        numpy.typing.NDArray: the distances
    """
    lon0, lat0, lon1, lat1 = (
        np.radians(np.asarray(value, dtype=float))
        for value in (longitude0, latitude0, longitude1, latitude1)
    )
    haversine = (
        np.sin((lat1 - lat0) / 2) ** 2
        + np.cos(lat0) * np.cos(lat1) * np.sin((lon1 - lon0) / 2) ** 2
    )
    return (
        2 * constants.EARTH_MEAN_RADIUS * np.arcsin(np.sqrt(np.clip(haversine, 0, 1)))
    )


def continuous_longitudes(coordinate: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """
    Shifts the longitudes of a regular grid by whole turns so that they span
    one arc without a jump: of a regional grid across the ends of its
    convention (as 170 to 180 degrees, then -179 to -170 degrees), those
    after the jump (to 181 to 190 degrees; a meridian at both ends, as -180
    and 180 degrees, is then repeated). Longitudes that go around the
    globe (as many as fit in 360 degrees at their median spacing) or that
    already span one arc are unchanged.

    Args:
        coordinate (numpy.typing.ArrayLike): The longitudes (degrees) of the
            grid, along its longitude dimension.

    Returns:
        numpy.typing.NDArray: the longitudes (degrees)
    """
    values = np.asarray(coordinate, dtype=float)
    ordered = np.unique(values[np.isfinite(values)])
    if values.ndim != 1 or len(ordered) < 2:
        return values
    gaps = np.diff(ordered)
    widest = int(np.argmax(gaps))
    # the gap across the ends of the longitudes, around the globe
    end_gap = 360 - (ordered[-1] - ordered[0])
    if longitudes_go_around(ordered) or gaps[widest] <= end_gap + 1e-6:
        return values
    return np.where(values <= ordered[widest], values + 360, values)


def wrap_longitudes(
    longitude: npt.ArrayLike, coordinate: npt.ArrayLike
) -> npt.NDArray[np.float64]:
    """
    Shifts longitudes by whole turns to those of a grid: to within half a turn
    of the middle of its longitudes (of the arc they span, see
    `continuous_longitudes`), whatever their convention (within -180 to 180
    degrees, 0 to 360 degrees, or across either's ends).

    Args:
        longitude (numpy.typing.ArrayLike): The longitudes (degrees).
        coordinate (numpy.typing.ArrayLike): The longitudes (degrees) of the
            grid.

    Returns:
        numpy.typing.NDArray: the longitudes (degrees)
    """
    longitude = np.asarray(longitude, dtype=float)
    coordinate = continuous_longitudes(coordinate)
    west = (np.nanmin(coordinate) + np.nanmax(coordinate)) / 2 - 180
    return longitude - 360 * np.floor((longitude - west) / 360)


def _find_name(
    names: Sequence[str], candidates: Sequence[str], given: str | None
) -> str | None:
    """Gets the given name, or the first candidate among names."""
    if given is not None:
        return given if given in names else None
    return next((name for name in candidates if name in names), None)


def _in_degrees(coordinate: Any) -> npt.NDArray[np.float64]:
    """Gets the values of a coordinate in degrees (from radians, if its units
    say so, as of the cells of an MPAS mesh)."""
    values = np.asarray(coordinate.to_numpy(), dtype=float)
    if "radian" in str(coordinate.attrs.get("units", "")).lower():
        return np.degrees(values)
    return values


_KM2_UNITS = ("km2", "squarekilometers", "squarekilometres", "sqkm")
"""The units (in lower case, without spaces, `^`, or `**`) of areas in square
kilometers."""


def _area_scale(coordinate: Any, field: Any) -> float:
    """
    Gets the factor that converts the areas of a coordinate to square meters
    on the Earth: of areas on a sphere of a radius (`sphere_radius`, an
    attribute of the coordinate or else of the field, as the global attribute
    of an MPAS mesh, whose areas are on the unit sphere if it is 1), the
    square of the ratio of the Earth's mean radius to it; else, of areas in
    square kilometers (by their `units`), a million; or else 1 (square meters).
    """
    radius = coordinate.attrs.get("sphere_radius", field.attrs.get("sphere_radius"))
    if radius is not None:
        radius = float(np.ravel(radius)[0])
        if not np.isfinite(radius) or radius <= 0:
            raise ValueError(f"sphere_radius must be positive, not {radius}")
        return (constants.EARTH_MEAN_RADIUS / radius) ** 2
    units = str(coordinate.attrs.get("units", "")).lower()
    for text in (" ", "**", "^"):
        units = units.replace(text, "")
    return 1e6 if units in _KM2_UNITS else 1.0


class FieldGrid:
    """
    The horizontal grid of a field: `regular` (latitude and longitude
    dimensions), `curvilinear` (two-dimensional latitude and longitude
    coordinates over two dimensions), or `unstructured` (latitude and
    longitude coordinates over one dimension of cells).

    Args:
        kind (str): The kind of grid.
        dims (tuple[str, ...]): The horizontal dimensions: latitude and
            longitude (regular), the two dimensions of the coordinates
            (curvilinear), or that of the cells (unstructured).
        latitude (numpy.typing.NDArray): The latitudes (degrees) of the
            cells: of the latitude dimension (regular), or of each cell
            (others).
        longitude (numpy.typing.NDArray): The longitudes (degrees) of the
            cells, as the latitudes; of a regular grid, those of one arc (see
            `continuous_longitudes`).
    """

    def __init__(
        self,
        kind: Literal["regular", "curvilinear", "unstructured"],
        dims: tuple[str, ...],
        latitude: npt.NDArray[np.float64],
        longitude: npt.NDArray[np.float64],
    ):
        self.kind = kind
        self.dims = dims
        self.latitude = latitude
        self.longitude = (
            continuous_longitudes(longitude) if kind == "regular" else longitude
        )

    @classmethod
    def from_field(
        cls,
        field: Any,
        lat: str | None = None,
        lon: str | None = None,
        time: str | None = None,
    ) -> FieldGrid:
        """
        Gets the horizontal grid of a field: regular, if it has latitude and
        longitude dimensions, or else curvilinear or unstructured, by the
        dimensions of its latitude and longitude coordinates (of the first
        time, if they vary in time, as those of a WRF run).

        Args:
            field (xarray.DataArray): The field.
            lat (str | None): The name of the latitude dimension or
                coordinate, or `None` for the first of the usual names (see
                `LATITUDE_NAMES`).
            lon (str | None): The name of the longitude dimension or
                coordinate, or `None` for the first of the usual names (see
                `LONGITUDE_NAMES`).
            time (str | None): The name of the time dimension, if any.

        Returns:
            FieldGrid: the grid
        """
        dims = list(field.dims)
        lat_dim = _find_name(dims, LATITUDE_NAMES, lat)
        lon_dim = _find_name(dims, LONGITUDE_NAMES, lon)
        if lat_dim is not None and lon_dim is not None:
            return cls(
                "regular",
                (lat_dim, lon_dim),
                _in_degrees(field[lat_dim]),
                _in_degrees(field[lon_dim]),
            )
        coords = list(field.coords)
        lat_name = _find_name(coords, LATITUDE_NAMES, lat)
        lon_name = _find_name(coords, LONGITUDE_NAMES, lon)
        if lat_name is None or lon_name is None:
            raise ValueError(
                "the field has no latitude and longitude dimensions or "
                + f"coordinates (named any of {list(LATITUDE_NAMES)} and "
                + f"{list(LONGITUDE_NAMES)}, or as given)"
            )
        latitude, longitude = field.coords[lat_name], field.coords[lon_name]
        if time is not None and time in latitude.dims:
            latitude = latitude.isel({time: 0})
        if time is not None and time in longitude.dims:
            longitude = longitude.isel({time: 0})
        if latitude.dims != longitude.dims:
            raise ValueError(
                f"the field's latitudes {latitude.dims} and longitudes "
                + f"{longitude.dims} must have the same dimensions"
            )
        if latitude.ndim not in (1, 2):
            raise ValueError(
                "the field's latitude and longitude coordinates must have one "
                + f"(unstructured) or two (curvilinear) dimensions, not {latitude.dims}"
            )
        return cls(
            "curvilinear" if latitude.ndim == 2 else "unstructured",
            tuple(str(dim) for dim in latitude.dims),
            _in_degrees(latitude),
            _in_degrees(longitude),
        )

    @property
    def shape(self) -> tuple[int, ...]:
        """tuple[int, ...]: The shape of the horizontal dimensions."""
        if self.kind == "regular":
            return (len(self.latitude), len(self.longitude))
        return self.latitude.shape

    @property
    def goes_around(self) -> bool:
        """bool: Whether a regular grid goes around the globe in longitude:
        its longitudes, as many as there are, at their median spacing, span
        360 degrees (a single longitude does not)."""
        return self.kind == "regular" and longitudes_go_around(self.longitude)

    def cells(self) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """Gets the latitudes and longitudes of every cell, flattened in the
        order of the horizontal dimensions."""
        if self.kind == "regular":
            lon, lat = np.meshgrid(self.longitude, self.latitude)
            return lat.ravel(), lon.ravel()
        return self.latitude.ravel(), self.longitude.ravel()

    def _diagonal_reach(self) -> npt.NDArray[np.float64]:
        """
        Gets the reach of each cell of a curvilinear grid: half the distance
        to the farthest of its diagonal neighbors (of rows and columns of
        the grid), however elongated its cells, or NaN without any.
        """
        vectors = unit_vectors(self.longitude, self.latitude).reshape(self.shape + (3,))
        rows, columns = self.shape
        padded = np.full((rows + 2, columns + 2, 3), np.nan)
        padded[1:-1, 1:-1] = vectors
        diagonal = np.full(self.shape, np.nan)
        with np.errstate(invalid="ignore"):
            for row, column in ((0, 0), (0, 2), (2, 0), (2, 2)):
                neighbor = padded[row : row + rows, column : column + columns]
                distance = np.linalg.norm(neighbor - vectors, axis=-1)
                diagonal = np.fmax(diagonal, distance)
        return diagonal.ravel() / 2

    @cached_property
    def _index(
        self,
    ) -> tuple[Any, npt.NDArray[np.float64], npt.NDArray[np.intp]]:
        """
        The tree of the cells with finite coordinates, the reach of each, and
        their flat indices, built when first used. The reach of a cell is
        about half its diagonal. Of a curvilinear grid, it is half the distance
        to its farthest diagonal neighbor (see `_diagonal_reach`); of other
        cells (as of a mesh), it is half the hypotenuse of the distances to its
        nearest distinct neighbor and to its third.
        """
        from scipy.spatial import cKDTree  # pylint: disable=import-outside-toplevel

        latitude, longitude = self.cells()
        valid = np.flatnonzero(np.isfinite(latitude) & np.isfinite(longitude))
        if len(valid) == 0:
            raise ValueError("the field's grid has no cells with coordinates")
        vectors = unit_vectors(longitude[valid], latitude[valid])
        tree = cKDTree(vectors)
        reach = np.full(len(valid), np.inf)
        if len(valid) > 1:
            # distinct neighbors (cells may repeat, as at a pole)
            distance, _ = tree.query(vectors, k=min(len(valid), 7))
            distance = np.sort(np.where(distance > 0, distance, np.inf), axis=1)
            first = distance[:, 0]
            third = distance[:, min(2, distance.shape[1] - 1)]
            third = np.where(np.isfinite(third), third, first)
            reach = np.hypot(first, third) / 2
        if self.kind == "curvilinear":
            diagonal = self._diagonal_reach()[valid]
            reach = np.where(np.isfinite(diagonal) & (diagonal > 0), diagonal, reach)
        return tree, reach, valid

    @property
    def tree(self) -> Any:
        """scipy.spatial.cKDTree: The tree of the unit vectors of the cells
        with coordinates (see `valid`)."""
        return self._index[0]

    @property
    def reach(self) -> npt.NDArray[np.float64]:
        """numpy.typing.NDArray: The chord distance (on the unit sphere) from
        each cell with coordinates to its corners, about half its diagonal
        (see `_index`)."""
        return self._index[1]

    @property
    def valid(self) -> npt.NDArray[np.intp]:
        """numpy.typing.NDArray: The flat indices of the cells with
        coordinates, in the order of the tree."""
        return self._index[2]

    def nearest(
        self, longitude: npt.ArrayLike, latitude: npt.ArrayLike
    ) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.bool_]]:
        """
        Finds the nearest cell to each place, and whether the place is
        outside the grid. Of a regular grid, the nearest cell is that of the
        nearest latitude and longitude, and a place is outside by more than
        half a spacing beyond its outer latitudes or (unless they go around
        the globe) longitudes. Of other grids, the nearest cell is found on the
        sphere, and a place is outside if farther from it than about half the
        diagonal of the cell (its `reach`, with a tolerance for cells that
        vary in size, `_REACH_TOLERANCE`), as beyond the edge of a regional
        grid by more than about half a cell. An unknown place (`NaN`) is
        outside.

        Args:
            longitude (numpy.typing.ArrayLike): The longitudes (degrees).
            latitude (numpy.typing.ArrayLike): The latitudes (degrees).

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the flat
                indices of the nearest cells (in the order of the horizontal
                dimensions), and whether each place is outside
        """
        longitude = np.ravel(np.asarray(longitude, dtype=float))
        latitude = np.ravel(np.asarray(latitude, dtype=float))
        if len(longitude) == 0:
            return np.zeros(0, dtype=np.intp), np.zeros(0, dtype=bool)
        if self.kind == "regular":
            rows, row_outside = _nearest_coordinate(self.latitude, latitude, False)
            columns, column_outside = _nearest_coordinate(
                self.longitude, self.to_field_longitudes(longitude), True
            )
            return rows * len(self.longitude) + columns, row_outside | column_outside
        known = np.isfinite(longitude) & np.isfinite(latitude)
        # (an unknown place takes any cell, and is outside)
        nearest = np.full(len(longitude), self.valid[0])
        outside = ~known
        distance, index = self.tree.query(
            unit_vectors(longitude[known], latitude[known])
        )
        nearest[known] = self.valid[index]
        outside[known] = distance > _REACH_TOLERANCE * self.reach[index]
        return nearest, outside

    def to_field_longitudes(self, longitude: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """
        Converts longitudes to the convention of the grid (see
        `wrap_longitudes`).

        Args:
            longitude (numpy.typing.ArrayLike): The longitudes (degrees).

        Returns:
            numpy.typing.NDArray: the longitudes (degrees)
        """
        return wrap_longitudes(longitude, self.longitude)

    def unravel(self, index: npt.ArrayLike) -> tuple[npt.NDArray[np.intp], ...]:
        """
        Gets the indices along each horizontal dimension of flat indices.

        Args:
            index (numpy.typing.ArrayLike): The flat indices.

        Returns:
            tuple[numpy.typing.NDArray, ...]: the index along each dimension
        """
        return tuple(np.unravel_index(np.asarray(index, dtype=np.intp), self.shape))

    def positions(
        self, index: npt.ArrayLike
    ) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """
        Gets the longitudes and latitudes (degrees) of cells by their flat
        indices (`NaN` for negative indices, of no cell).

        Args:
            index (numpy.typing.ArrayLike): The flat indices.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the longitudes
                and latitudes
        """
        index = np.asarray(index, dtype=np.intp)
        missing = index < 0
        index = np.where(missing, 0, index)
        if self.kind == "regular":
            rows, columns = np.divmod(index, len(self.longitude))
            longitude, latitude = self.longitude[columns], self.latitude[rows]
        else:
            longitude = self.longitude.ravel()[index]
            latitude = self.latitude.ravel()[index]
        return (
            np.where(missing, np.nan, longitude),
            np.where(missing, np.nan, latitude),
        )

    def cell_areas(self, field: Any = None) -> npt.NDArray[np.float64]:
        """
        Gets the area (square meters) of each cell, flattened in the order of
        the horizontal dimensions: that of a coordinate of the field over the
        grid's dimensions named `cell_area`, `area`, or `areaCell` (as of an
        MPAS mesh), if given (see `_area_scale` for its units); or else, of a
        regular grid, the area between the midpoints of neighboring latitudes
        (to the poles at most) and longitudes (around the globe at most); of a
        curvilinear grid, the area spanned by the steps to neighboring cells
        along each dimension; and of an unstructured grid, a square of the
        cell's diagonal (twice its reach squared).

        Args:
            field (xarray.DataArray | None): The field, with any coordinate of
                the cells' areas.

        Returns:
            numpy.typing.NDArray: the areas (square meters)
        """
        if field is not None:
            for name in _AREA_NAMES:
                if name in field.coords and set(field.coords[name].dims) == set(
                    self.dims
                ):
                    coordinate = field.coords[name]
                    return _area_scale(coordinate, field) * np.ravel(
                        coordinate.transpose(*self.dims).to_numpy()
                    ).astype(float)
        radius = constants.EARTH_MEAN_RADIUS
        if self.kind == "regular":
            south, north = _coordinate_bounds(self.latitude)
            south, north = np.clip([south, north], -90, 90)
            west, east = _coordinate_bounds(self.longitude)
            if np.ptp(self.longitude) >= 360 - 1e-6:
                # the first and last longitudes are the same meridian, whose
                # cell they halve
                west = np.maximum(west, self.longitude.min())
                east = np.minimum(east, self.longitude.max())
            height = np.sin(np.radians(north)) - np.sin(np.radians(south))
            return radius**2 * np.outer(height, np.radians(east - west)).ravel()
        areas = np.full(int(np.prod(self.shape)), np.nan)
        if self.kind == "curvilinear":
            vectors = unit_vectors(self.longitude, self.latitude).reshape(
                self.shape + (3,)
            )
            steps = [
                np.gradient(vectors, axis=axis) if self.shape[axis] > 1 else None
                for axis in (0, 1)
            ]
            if steps[0] is not None and steps[1] is not None:
                areas = (
                    radius**2 * np.linalg.norm(np.cross(steps[0], steps[1]), axis=-1)
                ).ravel()
                # (unknown beside cells without coordinates)
                if not np.isnan(areas[self.valid]).any():
                    return areas
        rest = np.isnan(areas[self.valid])
        areas[self.valid[rest]] = 2 * (self.reach[rest] * radius) ** 2
        return areas

    def cells_within(
        self, longitude: npt.ArrayLike, latitude: npt.ArrayLike, reach: npt.ArrayLike
    ) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        """
        Finds the cells within a distance (`reach`, meters) of each place, on a
        sphere (and possibly others about as far).

        Args:
            longitude (numpy.typing.ArrayLike): The longitudes (degrees).
            latitude (numpy.typing.ArrayLike): The latitudes (degrees).
            reach (numpy.typing.ArrayLike): The distance (meters) from each
                place.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the place (by
                position, in order) of each cell found, and its flat index
        """
        longitude = np.ravel(np.asarray(longitude, dtype=float))
        latitude = np.ravel(np.asarray(latitude, dtype=float))
        reach = np.broadcast_to(np.asarray(reach, dtype=float), longitude.shape)
        if len(longitude) == 0:
            return np.zeros(0, dtype=np.intp), np.zeros(0, dtype=np.intp)
        if self.kind == "regular":
            return self._window_cells(longitude, latitude, reach)
        # places with about as many cells at once, as each has as many candidates
        owners, cells = [], []
        counts = self.estimate_cells(longitude, latitude, reach)
        order = np.ceil(np.log2(np.maximum(counts, 1)))
        for value in np.unique(order):
            rows = np.flatnonzero(order == value)
            index = self._tree_candidates(
                longitude[rows], latitude[rows], reach[rows], int(counts[rows].max())
            )
            owner, column = np.nonzero(index >= 0)
            owners.append(rows[owner])
            cells.append(index[owner, column])
        owner, index = np.concatenate(owners), np.concatenate(cells)
        order = np.argsort(owner, kind="stable")
        return owner[order], index[order]

    def estimate_cells(
        self,
        longitude: npt.NDArray[np.float64],
        latitude: npt.NDArray[np.float64],
        reach: npt.NDArray[np.float64],
    ) -> npt.NDArray[np.intp]:
        """
        Counts the cells within a distance of each place (see `cells_within`),
        or, of a regular grid, those of the rows and columns that it reaches
        (somewhat more), without listing them, whatever the sizes of the
        cells near it.

        Args:
            longitude (numpy.typing.NDArray): The longitudes (degrees).
            latitude (numpy.typing.NDArray): The latitudes (degrees).
            reach (numpy.typing.NDArray): The distance (meters) from each
                place.

        Returns:
            numpy.typing.NDArray: the numbers of cells
        """
        if self.kind != "regular":
            return self.tree.query_ball_point(
                unit_vectors(longitude, latitude), _chords(reach), return_length=True
            )
        angle = np.degrees(_angles_within(reach))
        ordered = np.sort(self.latitude)
        rows = np.searchsorted(ordered, latitude + angle, side="right")
        rows -= np.searchsorted(ordered, latitude - angle, side="left")
        # (as wide as at the farthest latitude reached)
        farthest = np.minimum(np.abs(latitude) + angle, 89.99)
        width = np.minimum(angle / np.cos(np.radians(farthest)), 180)
        turns = _repeat_turns(np.sort(self.longitude))
        center = self.to_field_longitudes(longitude)
        columns = np.searchsorted(turns, center + width, side="right")
        columns -= np.searchsorted(turns, center - width, side="left")
        return rows * np.minimum(columns, len(self.longitude))

    def _window_cells(
        self,
        longitude: npt.NDArray[np.float64],
        latitude: npt.NDArray[np.float64],
        reach: npt.NDArray[np.float64],
    ) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]:
        """
        Finds the cells of a regular grid within a distance of each place (see
        `cells_within`): in each row of latitude that it reaches, the columns
        within the difference of longitude at which a circle of that distance
        about the place crosses the row.
        """
        angle = _angles_within(reach)
        row_order = np.argsort(self.latitude, kind="stable")
        rows = self.latitude[row_order]
        low = np.searchsorted(rows, latitude - np.degrees(angle), side="left")
        high = np.searchsorted(rows, latitude + np.degrees(angle), side="right")
        owner, row = _expand(low, high)
        # the cosine of the difference of longitude at the edge of the circle
        lat, row_lat = np.radians(latitude[owner]), np.radians(rows[row])
        with np.errstate(divide="ignore", invalid="ignore"):
            cosine = (np.cos(angle[owner]) - np.sin(lat) * np.sin(row_lat)) / (
                np.cos(lat) * np.cos(row_lat)
            )
        # (every column of a row at a pole, or within the circle)
        whole = ~(cosine > -1) | (np.cos(row_lat) < 1e-9) | (np.cos(lat) < 1e-9)
        width = np.degrees(np.arccos(np.clip(cosine, -1, 1))) * (1 + 1e-6) + 1e-7
        whole |= width >= 180
        count = len(self.longitude)
        column_order = np.argsort(self.longitude, kind="stable")
        ordered = self.longitude[column_order]
        turns = _repeat_turns(ordered)
        center = self.to_field_longitudes(longitude)[owner]
        first = np.searchsorted(turns, center - width, side="left")
        last = np.searchsorted(turns, center + width, side="right")
        first, last = np.where(whole, 0, first), np.where(whole, count, last)
        cell, column = _expand(first, last)
        index = row_order[row[cell]] * count + column_order[column % count]
        return owner[cell], index

    def _tree_candidates(
        self,
        longitude: npt.NDArray[np.float64],
        latitude: npt.NDArray[np.float64],
        reach: npt.NDArray[np.float64],
        count: int,
    ) -> npt.NDArray[np.intp]:
        """
        Finds the cells of a grid that is not regular within a distance of
        each place (see `cells_within`), of at most a number of cells each (see
        `estimate_cells`), as the nearest cells, with `-1` for none.
        """
        vectors, chord = unit_vectors(longitude, latitude), _chords(reach)
        # (cells at the upper bound itself are left out)
        distance, index = self.tree.query(
            vectors,
            k=max(count, 1),
            distance_upper_bound=float(np.max(chord)) * (1 + 1e-9),
        )
        distance = np.reshape(distance, (len(vectors), -1))
        index = np.reshape(index, (len(vectors), -1))
        found = np.isfinite(distance) & (distance <= chord[:, None])
        return np.where(found, self.valid[np.minimum(index, len(self.valid) - 1)], -1)


def _angles_within(reach: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Gets the central angles (radians) within distances (meters), a little
    farther, for rounding and distances in a tangent plane."""
    sine = np.minimum(reach / constants.EARTH_MEAN_RADIUS, np.pi)
    angle = np.where(sine < 1, np.arcsin(np.minimum(sine, 1)), sine)
    return np.minimum(angle * (1 + 1e-6) + 1e-9, np.pi)


def _chords(reach: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Gets the chords on the unit sphere of distances (meters) on the Earth."""
    return 2 * np.sin(np.minimum(reach / constants.EARTH_MEAN_RADIUS, np.pi) / 2)


def _repeat_turns(longitude: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Gets sorted longitudes (degrees) with those a turn to either side."""
    return np.concatenate([longitude - 360, longitude, longitude + 360])


def _expand(
    low: npt.NDArray[np.intp], high: npt.NDArray[np.intp]
) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.intp]]:
    """Lists the integers from each low value to before each high value: the
    position of the range of each, and the integer."""
    counts = np.maximum(high - low, 0)
    owner = np.repeat(np.arange(len(counts)), counts)
    before = np.cumsum(counts) - counts
    return owner, np.arange(len(owner)) - before[owner] + low[owner]


def _coordinate_bounds(
    values: npt.NDArray[np.float64],
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Gets the lower and upper bounds of the cells of a coordinate: the
    midpoints between its (sorted) values, and as far beyond its outer values
    (or half a degree about a single value)."""
    order = np.argsort(values, kind="stable")
    ordered = values[order]
    half = np.diff(ordered) / 2 if len(values) > 1 else np.array([0.5])
    lower, upper = np.empty(len(values)), np.empty(len(values))
    lower[order] = ordered - np.append(half[:1], half)[: len(values)]
    upper[order] = ordered + np.append(half, half[-1:])[: len(values)]
    return lower, upper


def median_step(values: npt.NDArray[np.float64]) -> float:
    """Gets the median spacing of sorted coordinate values."""
    if len(values) < 2:
        return np.inf
    return float(np.median(np.diff(values)))


def longitudes_go_around(longitude: npt.ArrayLike) -> bool:
    """Gets whether longitudes (of a regular grid, in any order) go around the
    globe: as many as there are, at their median spacing, span 360 degrees
    (a single longitude does not)."""
    values = np.sort(np.asarray(longitude, dtype=float).ravel())
    return len(values) > 1 and len(values) * median_step(values) >= 360 - 1e-6


def _nearer(
    ordered: npt.NDArray[np.float64],
    values: npt.NDArray[np.float64],
    after: npt.NDArray[np.intp],
    around: bool = False,
) -> npt.NDArray[np.intp]:
    """
    Gets the index of the nearest of sorted coordinate values to each value,
    from the index after it (see `numpy.searchsorted`), around the globe in
    longitude, if the values go around it.
    """
    count = len(ordered)
    if count == 1:
        return np.zeros(len(values), dtype=np.intp)
    if around:
        below = np.mod(after - 1, count)
        above = np.mod(after, count)
        gap_below = np.mod(values - ordered[below], 360)
        gap_above = np.mod(ordered[above] - values, 360)
        return np.where(gap_below < gap_above, below, above)
    below = np.clip(after - 1, 0, count - 1)
    above = np.clip(after, 0, count - 1)
    return np.where(
        np.abs(values - ordered[below]) <= np.abs(ordered[above] - values),
        below,
        above,
    )


def _nearest_coordinate(
    coordinate: npt.NDArray[np.float64],
    values: npt.NDArray[np.float64],
    longitude: bool,
) -> tuple[npt.NDArray[np.intp], npt.NDArray[np.bool_]]:
    """
    Gets the index of the nearest value of a coordinate of a regular grid to
    each value, and whether each is outside the coordinate's extent: half a
    spacing beyond its outer values (unless, of longitudes, they go around
    the globe). An unknown value (`NaN`) is outside.
    """
    order = np.argsort(coordinate, kind="stable")
    ordered = coordinate[order]
    around = longitude and longitudes_go_around(ordered)
    nearest = _nearer(ordered, values, np.searchsorted(ordered, values), around)
    if around or len(ordered) < 2:
        return order[nearest], np.isnan(values)
    low = ordered[0] - (ordered[1] - ordered[0]) / 2
    high = ordered[-1] + (ordered[-1] - ordered[-2]) / 2
    return order[nearest], ~((values >= low) & (values <= high))
