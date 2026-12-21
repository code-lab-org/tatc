"""
Earth orientation utilities: the IAU 2000A nutation angles, apparent
sidereal time, and precession-nutation matrix of Skyfield times,
interpolated from a cached table (see the `nutation_interpolation_minutes`
runtime configuration), and the sidereal time and precession-nutation
matrix of several Skyfield times computed together. This is the only
module that sets Skyfield's private `Time._nutation_angles_radians`
attribute.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs
from skyfield.nutationlib import iau2000a_radians
from skyfield.timelib import Time

from .. import config, constants
from .warnings import warn

_EARTH_ORIENTATION_TABLES: dict[tuple[int, float], npt.NDArray] = {}
"""
The Earth orientation quantities at each step (node) of a TT day (with both
ends): the IAU 2000A nutation angles (radians), the equation of the equinoxes
(hours), and the nine elements of the precession-nutation matrix (shape
(12, steps + 1)), by the number of steps per day and the day (a whole TT
Julian date).
"""

_EARTH_ORIENTATION_NODES: dict[int, tuple[npt.NDArray, npt.NDArray]] = {}
"""
The Earth orientation quantities (see `_EARTH_ORIENTATION_TABLES`) of the
nodes used by times sparse over many days, whose tables are not computed, by
the number of steps per day: the numbers of the nodes (sorted; node `n` is at
TT Julian date `n / steps`) and their quantities (shape (12, number of nodes)).
"""

_MAX_SPARSE_DAYS = 8
"""The most days whose tables are always computed whole, for later times."""

_MAX_NODES_PER_TIME = 5
"""
The most nodes to compute for each time that uses a node not yet computed, for
the tables of more than `_MAX_SPARSE_DAYS` days to be computed: for sparser
times (fewer than about 20 a day, for steps of 15 minutes), only the nodes they
use are computed (see `_EARTH_ORIENTATION_NODES`).
"""

_NODES_PER_CHUNK = 1024
"""
The number of nodes computed together, which bounds the memory that Skyfield
uses (about 20 kB for each).
"""


_EARTH_ORIENTATION_INTERPOLATION_VERIFIED: bool | None = None
"""
Whether interpolated Earth orientation is verified to reproduce Skyfield's
(see `_verify_earth_orientation_interpolation`), once checked.
"""


def interpolate_earth_orientation(t: Time) -> None:
    """
    Sets the nutation angles, apparent sidereal time, and precession-nutation
    matrix of a Skyfield time, if not yet computed, by linear interpolation
    from a cached table at steps of the `nutation_interpolation_minutes`
    runtime configuration (unless it is None). Skyfield computes the full
    IAU 2000A nutation series, the complementary terms of the equation of
    the equinoxes, and the precession matrix for every time, at a cost of
    about 20 microseconds per time, which dominates the propagation of
    orbits at many times; these change slowly (the shortest significant
    periods of nutation are days), so interpolating them at 15 minute steps
    changes them by about a microarcsecond, at a small fraction of the cost.
    Only the mean sidereal time (Earth's rotation) is computed for every
    time, to which the interpolated equation of the equinoxes is added.

    This sets Skyfield's private `Time._nutation_angles_radians` attribute
    (as Skyfield's own `almanac` module does to use the IAU 2000B model) and
    its cached `gast` and `M` attributes, so it is verified once (see
    `_verify_earth_orientation_interpolation`): if the interpolated values
    no longer reproduce Skyfield's, they are computed by Skyfield as usual,
    with a warning. To compute them for every time, set the runtime
    configuration to None.

    Args:
        t (skyfield.timelib.Time): The time(s).
    """
    minutes = config.get_rc().nutation_interpolation_minutes
    if (
        minutes is None
        or ("gast" in vars(t) and "M" in vars(t))
        or np.size(t.tt) == 0
        or not _check_earth_orientation_interpolation()
    ):
        return
    _set_interpolated_earth_orientation(t, max(1, int(round(1440 / minutes))))


def _set_interpolated_earth_orientation(t: Time, steps: int) -> None:
    """
    Sets the nutation angles, apparent sidereal time, and precession-nutation
    matrix of a Skyfield time by linear interpolation from a cached table at
    a number of steps per day (see `interpolate_earth_orientation`). The
    table's equation of the equinoxes is the difference of Skyfield's
    apparent and mean sidereal times.

    Args:
        t (skyfield.timelib.Time): The time(s).
        steps (int): The number of steps per day.
    """
    whole = np.reshape(np.asarray(t.whole, dtype=float), -1)
    fraction = np.reshape(np.asarray(t.tt_fraction, dtype=float), -1)
    whole, fraction = np.broadcast_arrays(whole, fraction)
    day = np.floor(whole + fraction)
    # position within the day, in steps
    position = ((whole - day) + fraction) * steps
    values = _interpolate_nodes(day, position, steps)
    shape = np.shape(t.tt)
    t._nutation_angles_radians = tuple(  # pylint: disable=protected-access
        np.reshape(angle, shape)[()] for angle in values[:2]
    )
    t.gast = (t.gmst + np.reshape(values[2], shape)[()]) % 24.0
    t.M = np.reshape(values[3:], (3, 3) + shape)


def _interpolate_nodes(
    day: npt.NDArray, position: npt.NDArray, steps: int
) -> npt.NDArray:
    """
    Interpolates the Earth orientation quantities (see
    `_EARTH_ORIENTATION_TABLES`) of times between the nodes of their days.

    Args:
        day (numpy.typing.NDArray): The day of each time (a whole TT Julian
            date).
        position (numpy.typing.NDArray): The position of each time within its
            day, in steps.
        steps (int): The number of steps per day.

    Returns:
        numpy.typing.NDArray: the quantities of each time (shape (12, N))
    """
    index = np.clip(np.floor(position).astype(int), 0, steps - 1)
    weight = position - index
    days, row = np.unique(day, return_inverse=True)
    tables, (keys, values) = _get_nodes(days, row, index, steps)
    size = steps + 1
    is_tabled = np.array([table is not None for table in tables])
    if np.all(is_tabled):
        table = np.concatenate(tables, axis=1)
        before = row * size + index
        return table[:, before] * (1 - weight) + table[:, before + 1] * weight
    lower = np.empty((12, len(day)))
    upper = np.empty((12, len(day)))
    on_table = is_tabled[row]
    if np.any(on_table):
        table = np.concatenate([tables[k] for k in np.flatnonzero(is_tabled)], axis=1)
        # (the position of each day among those with tables)
        before = (np.cumsum(is_tabled) - 1)[row[on_table]] * size + index[on_table]
        lower[:, on_table] = table[:, before]
        upper[:, on_table] = table[:, before + 1]
    off_table = ~on_table
    before = _number_nodes(days[row[off_table]], index[off_table], steps)
    lower[:, off_table] = values[:, np.searchsorted(keys, before)]
    upper[:, off_table] = values[:, np.searchsorted(keys, before + 1)]
    return lower * (1 - weight) + upper * weight


def _get_nodes(
    days: npt.NDArray, row: npt.NDArray, index: npt.NDArray, steps: int
) -> tuple[list[npt.NDArray | None], tuple[npt.NDArray, npt.NDArray]]:
    """
    Gets the tables of days and the nodes used by times on days without them
    from the caches, computing (and caching) those missing: the whole tables of
    their days or, for times sparse over many days, whose tables would cost far
    more than the nodes used, only those nodes.

    Args:
        days (numpy.typing.NDArray): The days (whole TT Julian dates).
        row (numpy.typing.NDArray): The day of each time, of the days.
        index (numpy.typing.NDArray): The node before each time, of the nodes
            of its day.
        steps (int): The number of steps per day.

    Returns:
        tuple[list[numpy.typing.NDArray | None], tuple[numpy.typing.NDArray,
            numpy.typing.NDArray]]: the table of each day (None if not
            computed), and the numbers and quantities of nodes (see
            `_EARTH_ORIENTATION_NODES`), with those used by the times on days
            without tables
    """
    tables = [_EARTH_ORIENTATION_TABLES.get((steps, d)) for d in days]
    keys, values = _EARTH_ORIENTATION_NODES.get(
        steps, (np.empty(0, dtype=np.int64), np.empty((12, 0)))
    )
    untabled = np.flatnonzero([table is None for table in tables])
    if len(untabled) == 0:
        return tables, (keys, values)
    if len(keys) > 0 or len(untabled) > _MAX_SPARSE_DAYS:
        on_untabled = np.isin(row, untabled)
        before = _number_nodes(days[row[on_untabled]], index[on_untabled], steps)
        is_missing = ~(_contains(keys, before) & _contains(keys, before + 1))
        times = np.count_nonzero(is_missing)
        if times == 0:
            return tables, (keys, values)
        # the nodes of the tables to compute, less those computed
        stored = np.count_nonzero(np.isin(keys // steps, days[untabled]))
        if len(untabled) > _MAX_SPARSE_DAYS and (
            len(untabled) * (steps + 1) - stored > _MAX_NODES_PER_TIME * times
        ):
            used = np.union1d(before[is_missing], before[is_missing] + 1)
            new = used[~_contains(keys, used)]
            keys, values = _merge_nodes(keys, values, new, _compute_nodes(new, steps))
            _EARTH_ORIENTATION_NODES[steps] = (keys, values)
            return tables, (keys, values)
    nodes = _number_nodes(days[untabled], 0, steps)[:, np.newaxis] + np.arange(
        steps + 1
    )
    new = np.unique(nodes[~_contains(keys, nodes)])
    merged_keys, merged_values = _merge_nodes(
        keys, values, new, _compute_nodes(new, steps)
    )
    for k, position in zip(untabled, np.searchsorted(merged_keys, nodes)):
        tables[k] = _EARTH_ORIENTATION_TABLES[(steps, days[k])] = merged_values[
            :, position
        ]
    # the nodes within the days, now in their tables, are no longer needed
    is_within = np.isin(keys // steps, days[untabled]) & (keys % steps != 0)
    if np.any(is_within):
        keys, values = keys[~is_within], values[:, ~is_within]
        _EARTH_ORIENTATION_NODES[steps] = (keys, values)
    return tables, (keys, values)


def _number_nodes(
    day: npt.NDArray, index: npt.NDArray | int, steps: int
) -> npt.NDArray:
    """
    Numbers nodes of days (see `_EARTH_ORIENTATION_NODES`).

    Args:
        day (numpy.typing.NDArray): The day of each node (a whole TT Julian
            date).
        index (numpy.typing.NDArray | int): The node of each day.
        steps (int): The number of steps per day.

    Returns:
        numpy.typing.NDArray: the number of each node
    """
    return day.astype(np.int64) * steps + index


def _contains(keys: npt.NDArray, nodes: npt.NDArray) -> npt.NDArray:
    """
    Checks whether sorted node numbers contain nodes.

    Args:
        keys (numpy.typing.NDArray): The sorted node numbers.
        nodes (numpy.typing.NDArray): The node numbers to find.

    Returns:
        numpy.typing.NDArray: whether each node is contained
    """
    if len(keys) == 0:
        return np.zeros(np.shape(nodes), dtype=bool)
    position = np.minimum(np.searchsorted(keys, nodes), len(keys) - 1)
    return keys[position] == nodes


def _merge_nodes(
    keys: npt.NDArray,
    values: npt.NDArray,
    new_keys: npt.NDArray,
    new_values: npt.NDArray,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Merges new nodes into sorted nodes.

    Args:
        keys (numpy.typing.NDArray): The sorted node numbers.
        values (numpy.typing.NDArray): Their quantities (shape (12, N)).
        new_keys (numpy.typing.NDArray): The numbers of the new nodes, not in
            `keys`.
        new_values (numpy.typing.NDArray): Their quantities.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the sorted node
            numbers and their quantities
    """
    merged = np.concatenate([keys, new_keys])
    order = np.argsort(merged, kind="stable")
    return merged[order], np.concatenate([values, new_values], axis=1)[:, order]


def _compute_nodes(nodes: npt.NDArray, steps: int) -> npt.NDArray:
    """
    Computes the Earth orientation quantities (see `_EARTH_ORIENTATION_TABLES`)
    of nodes by Skyfield, in chunks that bound its memory.

    Args:
        nodes (numpy.typing.NDArray): The node numbers (see
            `_EARTH_ORIENTATION_NODES`).
        steps (int): The number of steps per day.

    Returns:
        numpy.typing.NDArray: the quantities of each node (shape (12, N))
    """
    chunks = [np.empty((12, 0))]
    for start in range(0, len(nodes), _NODES_PER_CHUNK):
        chunk = nodes[start : start + _NODES_PER_CHUNK]
        t = constants.timescale.tt_jd(
            (chunk // steps).astype(float), (chunk % steps) / steps
        )
        d_psi, d_eps = iau2000a_radians(t)
        t._nutation_angles_radians = (  # pylint: disable=protected-access
            d_psi,
            d_eps,
        )
        # the equation of the equinoxes (hours), within half a day
        equinoxes = (t.gast - t.gmst + 12) % 24 - 12
        chunks.append(
            np.concatenate(
                [np.stack([d_psi, d_eps, equinoxes]), np.reshape(t.M, (9, -1))]
            )
        )
    return np.concatenate(chunks, axis=1)


def _check_earth_orientation_interpolation() -> bool:
    """
    Checks, once, whether interpolated Earth orientation reproduces
    Skyfield's (see `_verify_earth_orientation_interpolation`), warning if
    not.

    Returns:
        bool: True, if it does
    """
    global _EARTH_ORIENTATION_INTERPOLATION_VERIFIED  # pylint: disable=global-statement
    if _EARTH_ORIENTATION_INTERPOLATION_VERIFIED is None:
        _EARTH_ORIENTATION_INTERPOLATION_VERIFIED = (
            _verify_earth_orientation_interpolation()
        )
        if not _EARTH_ORIENTATION_INTERPOLATION_VERIFIED:
            warn(
                "Interpolated nutation angles, sidereal times, and "
                "precession-nutation matrices no longer reproduce Skyfield's, "
                "so they are computed for every time rather than interpolated "
                "(see the `nutation_interpolation_minutes` runtime "
                "configuration).",
            )
    return _EARTH_ORIENTATION_INTERPOLATION_VERIFIED


def _verify_earth_orientation_interpolation() -> bool:
    """
    Verifies that interpolated Earth orientation (see
    `_set_interpolated_earth_orientation`) reproduces the nutation angles,
    apparent sidereal time, precession-nutation matrix, and rotation to the
    Earth-fixed frame that Skyfield computes for every time, to well within
    a milliarcsecond (1e-9 radians, hours of sidereal time, and in the
    matrices): that Skyfield's apparent sidereal time is still its mean
    sidereal time plus a slowly varying equation of the equinoxes, and that
    it uses the values set on a time.

    Returns:
        bool: True, if verified
    """
    try:
        jd = 2461041.5 + np.array([0.0, 0.2913, 0.5, 0.75, 0.9999])
        exact = constants.timescale.tt_jd(jd)
        interpolated = constants.timescale.tt_jd(jd)
        _set_interpolated_earth_orientation(interpolated, 96)
        differences = [
            np.subtract(
                interpolated._nutation_angles_radians,  # pylint: disable=protected-access
                iau2000a_radians(exact),
            ),
            interpolated.gast - exact.gast,
            interpolated.M - exact.M,
            itrs.rotation_at(interpolated) - itrs.rotation_at(exact),
        ]
        return bool(
            all(np.max(np.abs(difference)) < 1e-9 for difference in differences)
        )
    except Exception:  # pylint: disable=broad-exception-caught
        return False


def share_earth_orientation(times: list[Time]) -> None:
    """
    Computes the sidereal time and precession-nutation matrix of several
    Skyfield times together and caches them on each (see `index_time`):
    Skyfield caches these costly per-instant quantities on each `Time`, but
    computes them separately for every `Time`, at a cost dominated by a large
    fixed overhead for each. Times that already have them are skipped.

    Args:
        times (list[skyfield.timelib.Time]): The times.
    """
    unique = {id(t): t for t in times if "gast" not in vars(t) or "M" not in vars(t)}
    times = [t for t in unique.values() if np.size(t.tt) > 0]
    if len(times) < 2:
        # computed as needed
        return
    combined = constants.timescale.tt_jd(
        np.concatenate([np.reshape(t.whole, -1) for t in times]),
        np.concatenate([np.reshape(t.tt_fraction, -1) for t in times]),
    )
    interpolate_earth_orientation(combined)
    gast, precession_nutation = combined.gast, combined.M
    offset = 0
    for t in times:
        size = np.size(t.tt)
        t.gast = np.reshape(gast[offset : offset + size], np.shape(t.tt))
        t.M = np.reshape(
            precession_nutation[:, :, offset : offset + size], (3, 3) + np.shape(t.tt)
        )
        offset += size
