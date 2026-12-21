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
(12, steps + 1), `NaN` for nodes not yet computed), by the number of steps per
day and the day (a whole TT Julian date).
"""

_MAX_SPARSE_DAYS = 8
"""The most days whose tables are always computed whole, for later times."""

_MAX_NODES_PER_TIME = 5
"""
The most nodes to compute for each time that uses a missing node, for the tables
of more than `_MAX_SPARSE_DAYS` days to be completed: for sparser times (fewer
than about 20 a day, for steps of 15 minutes), only the nodes they use are
computed. Times whose nodes are all computed are not counted.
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
    index = np.clip(np.floor(position).astype(int), 0, steps - 1)
    weight = position - index
    days, row = np.unique(day, return_inverse=True)
    # the nodes before and after each time, of the nodes of the days
    before = row * (steps + 1) + index
    after = before + 1
    table = _get_nodes(days, steps, before, after)
    values = table[:, before] * (1 - weight) + table[:, after] * weight
    shape = np.shape(t.tt)
    t._nutation_angles_radians = tuple(  # pylint: disable=protected-access
        np.reshape(angle, shape)[()] for angle in values[:2]
    )
    t.gast = (t.gmst + np.reshape(values[2], shape)[()]) % 24.0
    t.M = np.reshape(values[3:], (3, 3) + shape)


def _get_nodes(
    days: npt.NDArray,
    steps: int,
    before: npt.NDArray,
    after: npt.NDArray,
) -> npt.NDArray:
    """
    Gets the Earth orientation quantities of the nodes of days from the cached
    tables, computing (and caching) those of the times that are missing: the
    whole tables of their days or, for times sparse over many days, whose
    tables would cost far more than the nodes used, only those nodes.

    Args:
        days (numpy.typing.NDArray): The days (whole TT Julian dates).
        steps (int): The number of steps per day.
        before (numpy.typing.NDArray): The node before each time, of the nodes
            of the days (`steps + 1` for each).
        after (numpy.typing.NDArray): The node after each time.

    Returns:
        numpy.typing.NDArray: the quantities of each node of the days (shape
            (12, len(days) * (steps + 1)), `NaN` for nodes neither used nor
            computed)
    """
    size = steps + 1
    empty = np.full((12, size), np.nan)
    table = np.concatenate(
        [_EARTH_ORIENTATION_TABLES.get((steps, d), empty) for d in days], axis=1
    )
    is_missing = np.isnan(table[0])
    if not np.any(is_missing):
        return table
    used = np.zeros(table.shape[1], dtype=bool)
    used[before] = used[after] = True
    nodes = np.flatnonzero(used & is_missing)
    if len(nodes) == 0:
        return table
    rows = np.unique(nodes // size)
    # the missing nodes of the days of the missing nodes used, and the times
    # that use missing nodes (not those whose nodes are all computed)
    is_incomplete = np.zeros(len(days), dtype=bool)
    is_incomplete[rows] = True
    completing = np.flatnonzero(np.repeat(is_incomplete, size) & is_missing)
    times = np.count_nonzero(is_missing[before] | is_missing[after])
    if len(rows) <= _MAX_SPARSE_DAYS or len(completing) <= _MAX_NODES_PER_TIME * times:
        nodes = completing
    table[:, nodes] = _compute_nodes(days[nodes // size], (nodes % size) / steps)
    for k in rows:
        # (a copy, which does not keep the nodes of the other days in memory)
        _EARTH_ORIENTATION_TABLES[(steps, days[k])] = table[
            :, k * size : (k + 1) * size
        ].copy()
    return table


def _compute_nodes(day: npt.NDArray, fraction: npt.NDArray) -> npt.NDArray:
    """
    Computes the Earth orientation quantities (see `_EARTH_ORIENTATION_TABLES`)
    of the nodes of tables by Skyfield, in chunks that bound its memory.

    Args:
        day (numpy.typing.NDArray): The day of each node (a whole TT Julian date).
        fraction (numpy.typing.NDArray): The fraction of the day of each node.

    Returns:
        numpy.typing.NDArray: the quantities of each node (shape (12, N))
    """
    chunks = []
    for start in range(0, len(day), _NODES_PER_CHUNK):
        chunk = slice(start, start + _NODES_PER_CHUNK)
        nodes = constants.timescale.tt_jd(day[chunk], fraction[chunk])
        d_psi, d_eps = iau2000a_radians(nodes)
        nodes._nutation_angles_radians = (  # pylint: disable=protected-access
            d_psi,
            d_eps,
        )
        # the equation of the equinoxes (hours), within half a day
        equinoxes = (nodes.gast - nodes.gmst + 12) % 24 - 12
        chunks.append(
            np.concatenate(
                [np.stack([d_psi, d_eps, equinoxes]), np.reshape(nodes.M, (9, -1))]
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
