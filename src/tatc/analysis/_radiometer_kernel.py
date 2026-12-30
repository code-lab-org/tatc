"""
Compiled kernels weighting the cells of a field as a wide-field radiometer
measures them (see `tatc.analysis._radiometer`), in their own module so that
numba is imported only when it is first needed.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import numpy as np
import numpy.typing as npt
from numba import njit, prange


@njit(cache=True, inline="always")
def _weigh_cell(  # pylint: disable=too-many-positional-arguments,too-many-arguments
    k: int,
    i: int,
    satellite: npt.NDArray[np.float64],
    up: npt.NDArray[np.float64],
    cells: npt.NDArray[np.float64],
    normals: npt.NDArray[np.float64],
    areas: npt.NDArray[np.float64],
    values: npt.NDArray[np.float64],
    shares: npt.NDArray[np.float64],
    cos_limit: float,
) -> tuple[float, float, bool]:
    """
    Weighs a cell (`k`) as a satellite (`i`) sees it (see
    `compute_radiometer_band_sums`): its weight (zero if not seen), its value at
    the sample's time (the time steps weighted by their shares), and whether
    it has a value at every time step with a share.
    """
    dx = satellite[i, 0] - cells[k, 0]
    dy = satellite[i, 1] - cells[k, 1]
    dz = satellite[i, 2] - cells[k, 2]
    # the distance times the cosine of the emission angle
    facing = normals[k, 0] * dx + normals[k, 1] * dy + normals[k, 2] * dz
    if facing <= 0:
        return 0.0, 0.0, False
    # the distance times the cosine of the viewing angle
    below = up[i, 0] * dx + up[i, 1] * dy + up[i, 2] * dz
    squared = dx * dx + dy * dy + dz * dz
    if below <= 0 or (cos_limit > 0 and below * below <= cos_limit**2 * squared):
        return 0.0, 0.0, False
    value, known = 0.0, True
    for step in range(values.shape[0]):
        if shares[i, step] > 0:
            cell = values[step, k]
            if np.isnan(cell):
                known = False
            else:
                value += shares[i, step] * cell
    return facing * below / (squared * squared) * areas[k], value, known


@njit(cache=True, parallel=True)
def compute_radiometer_band_sums(  # pylint: disable=too-many-positional-arguments,too-many-arguments
    satellite: npt.NDArray[np.float64],
    up: npt.NDArray[np.float64],
    first: npt.NDArray[np.int64],
    last: npt.NDArray[np.int64],
    cells: npt.NDArray[np.float64],
    normals: npt.NDArray[np.float64],
    areas: npt.NDArray[np.float64],
    values: npt.NDArray[np.float64],
    shares: npt.NDArray[np.float64],
    cos_limit: float,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Sums the cells of a field seen by radiometers, each weighted by the
    cosine of its emission angle (between its normal and the line to the
    satellite) and of the satellite's viewing angle (between nadir and the
    line to the cell), over the square of their distance, and by its area:
    of the cells (in their order, from `first` to `last` for each satellite)
    above the horizon of the satellite (the satellite above the cell's
    horizontal plane, which on a convex surface is unobstructed) and within
    the cosine of half its field of view (`cos_limit`) of its nadir.

    Args:
        satellite (numpy.typing.NDArray): The positions (meters, shape (N, 3)).
        up (numpy.typing.NDArray): The upward (geodetic) unit normals of the
            satellites (shape (N, 3)).
        first (numpy.typing.NDArray): The first cell of each satellite.
        last (numpy.typing.NDArray): The cell after the last of each.
        cells (numpy.typing.NDArray): The positions of the cells (meters,
            shape (M, 3)).
        normals (numpy.typing.NDArray): The upward unit normals of the cells
            (shape (M, 3)).
        areas (numpy.typing.NDArray): The areas of the cells (square meters).
        values (numpy.typing.NDArray): The values of the cells at each time
            step (shape (S, M), `NaN` without a value).
        shares (numpy.typing.NDArray): The share of each time step in each
            satellite's sample (shape (N, S)).
        cos_limit (float): The cosine of half the field of view.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
            the weighted sums of the values of the cells with values, the
            sums of their weights, and the sums of the weights of all the
            cells seen (with values or not)
    """
    count = satellite.shape[0]
    sums = np.zeros((3, count))
    # in parallel over the satellites, each of which writes only its own sums
    for i in prange(count):  # pylint: disable=not-an-iterable
        # (summed locally, as threads writing to neighboring sums slow each other)
        total, weighed, seen = 0.0, 0.0, 0.0
        for k in range(first[i], last[i]):
            weight, value, known = _weigh_cell(
                k,
                i,
                satellite,
                up,
                cells,
                normals,
                areas,
                values,
                shares,
                cos_limit,
            )
            if weight > 0:
                seen += weight
                if known:
                    total += weight * value
                    weighed += weight
        sums[0, i], sums[1, i], sums[2, i] = total, weighed, seen
    return sums[0], sums[1], sums[2]


@njit(cache=True, parallel=True)
def compute_radiometer_row_sums(  # pylint: disable=too-many-positional-arguments,too-many-arguments,too-many-locals,too-many-nested-blocks
    satellite: npt.NDArray[np.float64],
    up: npt.NDArray[np.float64],
    position: npt.NDArray[np.float64],
    reach: npt.NDArray[np.float64],
    rows: npt.NDArray[np.int64],
    row_latitude: npt.NDArray[np.float64],
    row_start: npt.NDArray[np.int64],
    cell_longitude: npt.NDArray[np.float64],
    cells: npt.NDArray[np.float64],
    normals: npt.NDArray[np.float64],
    areas: npt.NDArray[np.float64],
    values: npt.NDArray[np.float64],
    shares: npt.NDArray[np.float64],
    cos_limit: float,
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Sums the cells of a regular grid seen by radiometers, as
    `compute_radiometer_band_sums`, over the cells of each row of latitude (from
    `rows[0, i]` to `rows[1, i]` for each satellite) within the longitudes of
    the cap of its reach (a central angle, degrees) about its position
    (longitude and latitude, degrees, shape (N, 2)). The cells are in order
    of latitude and then longitude (from `row_start[r]` to `row_start[r + 1]`
    in row `r`, at `row_latitude[r]`, with longitudes `cell_longitude` in the
    convention of the grid).
    """
    count = satellite.shape[0]
    sums = np.zeros((3, count))
    # in parallel over the satellites, each of which writes only its own sums
    for i in prange(count):  # pylint: disable=not-an-iterable
        # (summed locally, as threads writing to neighboring sums slow each other)
        total, weighed, seen = 0.0, 0.0, 0.0
        longitude, latitude = position[i, 0], position[i, 1]
        cos_reach = np.cos(np.radians(reach[i]))
        sin_lat, cos_lat = np.sin(np.radians(latitude)), np.cos(np.radians(latitude))
        for row in range(rows[0, i], rows[1, i]):
            start, end = row_start[row], row_start[row + 1]
            sin_row = np.sin(np.radians(row_latitude[row]))
            cos_row = np.cos(np.radians(row_latitude[row]))
            # the half width (degrees of longitude) of the cap at the row
            width = 180.0
            if cos_row * cos_lat > 1e-12:
                bound = (cos_reach - sin_row * sin_lat) / (cos_row * cos_lat)
                if bound > 1:
                    continue
                if bound > -1:
                    width = np.degrees(np.arccos(bound))
            for shift in (-360.0, 0.0, 360.0):
                if width >= 180.0 and shift != 0.0:
                    continue
                low, high = start, end
                if width < 180.0:
                    row_cells = cell_longitude[start:end]
                    low = start + np.searchsorted(
                        row_cells, longitude - width + shift, side="left"
                    )
                    high = start + np.searchsorted(
                        row_cells, longitude + width + shift, side="right"
                    )
                for k in range(low, high):
                    weight, value, known = _weigh_cell(
                        k,
                        i,
                        satellite,
                        up,
                        cells,
                        normals,
                        areas,
                        values,
                        shares,
                        cos_limit,
                    )
                    if weight > 0:
                        seen += weight
                        if known:
                            total += weight * value
                            weighed += weight
        sums[0, i], sums[1, i], sums[2, i] = total, weighed, seen
    return sums[0], sums[1], sums[2]
