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
from .._warnings import warn

_EARTH_ORIENTATION_TABLES: dict[tuple[int, float], npt.NDArray] = {}
"""
The Earth orientation quantities at each step of a TT day (with both ends):
the IAU 2000A nutation angles (radians), the equation of the equinoxes
(hours), and the nine elements of the precession-nutation matrix (shape
(12, steps + 1)), by the number of steps per day and the day (a whole TT
Julian date).
"""


_EARTH_ORIENTATION_INTERPOLATION_VERIFIED: bool | None = None
"""
Whether interpolated Earth orientation is verified to reproduce Skyfield's
(see `_verify_earth_orientation_interpolation`), once checked.
"""


def _interpolate_earth_orientation(t: Time) -> None:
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
    a number of steps per day (see `_interpolate_earth_orientation`). The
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
    missing = [d for d in days if (steps, d) not in _EARTH_ORIENTATION_TABLES]
    if len(missing) > 0:
        nodes = constants.timescale.tt_jd(
            np.repeat(missing, steps + 1),
            np.tile(np.arange(steps + 1) / steps, len(missing)),
        )
        d_psi, d_eps = iau2000a_radians(nodes)
        nodes._nutation_angles_radians = (  # pylint: disable=protected-access
            d_psi,
            d_eps,
        )
        # the equation of the equinoxes (hours), within half a day
        equinoxes = (nodes.gast - nodes.gmst + 12) % 24 - 12
        values = np.concatenate(
            [np.stack([d_psi, d_eps, equinoxes]), np.reshape(nodes.M, (9, -1))]
        )
        for k, d in enumerate(missing):
            _EARTH_ORIENTATION_TABLES[(steps, d)] = values[
                :, k * (steps + 1) : (k + 1) * (steps + 1)
            ]
    table = np.concatenate(
        [_EARTH_ORIENTATION_TABLES[(steps, d)] for d in days], axis=1
    )
    node = row * (steps + 1) + index
    values = table[:, node] * (1 - weight) + table[:, node + 1] * weight
    shape = np.shape(t.tt)
    t._nutation_angles_radians = tuple(  # pylint: disable=protected-access
        np.reshape(angle, shape)[()] for angle in values[:2]
    )
    t.gast = (t.gmst + np.reshape(values[2], shape)[()]) % 24.0
    t.M = np.reshape(values[3:], (3, 3) + shape)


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


def _share_earth_orientation(times: list[Time]) -> None:
    """
    Computes the sidereal time and precession-nutation matrix of several
    Skyfield times together and caches them on each (see `_index_time`):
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
    _interpolate_earth_orientation(combined)
    gast, precession_nutation = combined.gast, combined.M
    offset = 0
    for t in times:
        size = np.size(t.tt)
        t.gast = np.reshape(gast[offset : offset + size], np.shape(t.tt))
        t.M = np.reshape(
            precession_nutation[:, :, offset : offset + size], (3, 3) + np.shape(t.tt)
        )
        offset += size
