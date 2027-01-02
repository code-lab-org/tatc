"""
Methods to perform coverage analysis of points (see `coverage_metrics` for the
aggregation, reduction, and gridding of observations).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from datetime import datetime, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely import geometry as geo
from skyfield.api import wgs84
from skyfield.framelib import itrs

from .._core.arrays import expand_counts
from .._core.deprecation import deprecate
from ..constants import EARTH_MU, EARTH_POLAR_RADIUS
from ..schemas import (
    ConicalInstrument,
    GeneralPerturbationsOrbit,
    Instrument,
    Point,
    PointedInstrument,
    Satellite,
)
from .._core.geometry import get_point_coordinates, hash_geometries
from ..utils.observation import compute_min_elevation_angle
from ..utils.orbital import compute_apoapsis_radius
from ..utils.projection import ViewGeometry
from .._core.ellipsoid import get_surface_normal
from .._core.frames import compute_line_of_sight, compute_nadir_axes
from .._core.computation import TimeRequest, run
from .._core.time import (
    check_time_window,
    get_elapsed_time,
    index_orbit_track,
    to_time,
    to_time_from_offsets,
    to_utc,
)
from ._frames import combine_results
from ._inputs import (
    check_satellite,
    check_satellites,
    get_instrument_indices,
    is_single,
    list_targets,
    warn_low_perigees,
)
from ._access import build_observation_frame, find_crossings
from ._frames import get_empty_coverage_frame


def compute_access_periods(
    point: Point | geo.Point,
    satellite: Satellite,
    start: datetime,
    end: datetime,
    min_elevation_angle: float = 0,
) -> pd.Series:
    """
    Compute the periods when a satellite is in view of a point: when its
    elevation angle, seen from the point, is at least a minimum. The rise
    and set times are refined to a millisecond, and periods in progress at
    the start or end of the analysis period are truncated to it.
    For the periods when an instrument observes the point, see
    `collect_observations`.

    Args:
        point (Point | shapely.geometry.Point): The point: a TAT-C point or a
                shapely point (longitude, latitude, and optional elevation in
                meters).
        satellite (Satellite): The satellite.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        min_elevation_angle (float): The minimum elevation angle (degrees).

    Returns:
        pandas.Series: the access periods (`pandas.Interval` of UTC
            timestamps), in time order.
    """
    warn_low_perigees([check_satellite(satellite)])
    check_time_window(start, end)
    _, lower, upper = run(
        _compute_access_periods([point], satellite, start, end, [min_elevation_angle])
    )
    return pd.Series(
        [pd.Interval(left, right) for left, right in zip(lower, upper)],
        dtype="interval",
    )


_SCREEN_STEP = 60.0
"""
The maximum time step (seconds) of the coarse orbit track from which the
passes of many points are screened together (see `_collect_batch_observations`).
"""
_SCREEN_MARGIN = 1.0
"""
The angle (degrees) added to the radius about the sub-satellite point within
which points are screened, for the curvature of the sub-satellite path between
samples and the difference between the geodetic and geocentric verticals.
"""
_PART_DURATION = 600.0
"""
The maximum duration (seconds) of the parts into which a screened window is
divided, so that the residual has few extrema within each part.
"""
_PART_SAMPLES = 11
"""The number of samples of the residual in each part of a screened window."""
_LOW_ORBIT_PERIOD = 5400.0
"""
The orbital period (seconds) of a low orbit, for which `_SCREEN_STEP` and
`_PART_DURATION` are set.
"""
_SCREEN_BLOCK = 64
"""The number of time steps screened against all points at once."""
_BLOCK_POINT_DAYS = 10000
"""
The number of point-days (points times days of the analysis period) whose
observations are refined together, which bounds the memory of the vectorized
stages.
"""


def _get_screening_angle(
    max_radius: float, min_radius: float, half_angle: float
) -> float:
    """
    Get the Earth central angle (degrees) from the sub-satellite point within
    which a point can lie within a field of regard: on a sphere of the
    minimum radius (the smallest distance of a point from the Earth's
    center), seen from the maximum radius (of the satellite), at a nadir
    angle of at most the half angle, and above the horizon. The angle grows
    with the satellite's radius and decreases with the point's, so it bounds
    the angle of every point and satellite position.

    Args:
        max_radius (float): The maximum radius (meters) of the satellite.
        min_radius (float): The minimum radius (meters) of the points.
        half_angle (float): The half angle (degrees) of the field of regard.

    Returns:
        float: the Earth central angle (degrees).
    """
    horizon = np.arccos(min_radius / max_radius)
    if half_angle >= 90:
        return float(np.degrees(horizon))
    ratio = max_radius / min_radius * np.sin(np.radians(half_angle))
    if ratio >= 1:
        return float(np.degrees(horizon))
    return float(np.degrees(min(np.arcsin(ratio) - np.radians(half_angle), horizon)))


def _screen_windows(
    directions: np.ndarray, units: np.ndarray, radius: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Screen the windows in which points may be observed: the runs of
    consecutive time steps in which a point lies within an Earth central
    angle of the sub-satellite path. The path between two samples is bounded
    by the circle about their mean direction whose radius is half of the
    angle between them, so a point is screened in a step if its angle from
    the mean direction is at most the radius plus that half angle.

    Args:
        directions (numpy.ndarray): The unit directions of the satellite from
            the Earth's center at each sample, shape (3, M).
        units (numpy.ndarray): The unit directions of the points from the
            Earth's center, shape (3, N).
        radius (numpy.ndarray): The Earth central angle (radians) of each
            point, shape (N,).

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: the point, first
            step, and last step of each window (step `i` spans samples `i`
            and `i + 1`), sorted by point and first step.
    """
    middle = directions[:, :-1] + directions[:, 1:]
    middle = middle / np.linalg.norm(middle, axis=0)
    half_step = (
        np.arccos(
            np.clip(np.sum(directions[:, :-1] * directions[:, 1:], axis=0), -1, 1)
        )
        / 2
    )
    points, steps = [], []
    rows = np.ascontiguousarray(units.T)
    for block in range(0, middle.shape[1], _SCREEN_BLOCK):
        m = middle[:, block : block + _SCREEN_BLOCK]
        h = half_step[block : block + _SCREEN_BLOCK]
        # candidates by a matrix product against the block's largest half
        # angle, with a margin far larger than its rounding: the few that may
        # be screened (as every screened point-step is a candidate)
        bound = np.cos(np.minimum(np.pi, radius + np.max(h))) - 1e-9
        point, step = np.nonzero(rows @ m >= bound[:, None])
        # screened element-wise, so that each point's result does not depend
        # on the others
        cosine = (
            units[0][point] * m[0][step]
            + units[1][point] * m[1][step]
            + units[2][point] * m[2][step]
        )
        hit = cosine >= np.cos(np.minimum(np.pi, radius[point] + h[step]))
        points.append(point[hit])
        steps.append(step[hit] + block)
    point, step = np.concatenate(points), np.concatenate(steps)
    order = np.lexsort((step, point))
    point, step = point[order], step[order]
    if len(point) == 0:
        return point, step, step
    first = np.ones(len(point), dtype=bool)
    first[1:] = (point[1:] != point[:-1]) | (step[1:] != step[:-1] + 1)
    last = np.ones(len(point), dtype=bool)
    last[:-1] = first[1:]
    return point[first], step[first], step[last]


def _find_hidden_minima(
    evaluate: Callable[[np.ndarray, np.ndarray], TimeRequest],
    samples: np.ndarray,
    values: np.ndarray,
    index: np.ndarray,
) -> TimeRequest:
    """
    Find the minima of a residual between its samples that may be negative
    although every sample near them is positive (as when a point grazes a
    narrow field of regard between samples), as a computation (see
    `tatc._core.computation.TimeRequest`). Each local minimum of the samples
    of a part that is positive but no greater than the larger change of the
    residual to its neighboring samples (which bounds how far the residual
    can dip between them) is refined by golden-section search between its
    neighbors, stopping when a negative residual is found, or when the residual
    cannot be negative by the same bound of its change, in the narrower bracket.

    Args:
        evaluate (Callable[[numpy.ndarray, numpy.ndarray], TimeRequest]): The
            computation of the residual at times (seconds) for the indices.
        samples (numpy.ndarray): The sample times (seconds) of each part,
            shape (P, K).
        values (numpy.ndarray): The residual at the samples, shape (P, K).
        index (numpy.ndarray): The index of the point of each part, shape (P,).

    Returns:
        TimeRequest: the computation of the part, time (seconds), and
            residual of each negative minimum found (tuple[numpy.ndarray,
            numpy.ndarray, numpy.ndarray]).
    """
    padded = np.pad(values, ((0, 0), (1, 1)), constant_values=np.inf)
    left, right = padded[:, :-2], padded[:, 2:]
    # (beyond the first and last samples, no change)
    left_value = np.where(np.isfinite(left), left, values)
    right_value = np.where(np.isfinite(right), right, values)
    change = np.maximum(left_value, right_value) - values
    part, k = np.nonzero(
        (values > 0) & (values <= left) & (values <= right) & (values <= change)
    )
    if len(part) == 0:
        empty = np.array([], dtype=float)
        return np.array([], dtype=int), empty, empty
    count = samples.shape[1]
    lower = samples[part, np.maximum(k - 1, 0)]
    upper = samples[part, np.minimum(k + 1, count - 1)]
    f_lower, f_upper = left_value[part, k], right_value[part, k]
    point = index[part]
    ratio = (np.sqrt(5) - 1) / 2
    c, d = upper - ratio * (upper - lower), lower + ratio * (upper - lower)
    f_c = yield from evaluate(c, point)
    f_d = yield from evaluate(d, point)
    found_time = np.where(f_c <= f_d, c, d)
    found_value = np.minimum(f_c, f_d)
    for _ in range(40):
        least = np.minimum(f_c, f_d)
        # (the lesser interior point is `ratio` of the bracket from one of its ends)
        change = (np.maximum(f_lower, f_upper) - least) / ratio
        active = (found_value > 0) & (upper - lower > 1e-3) & (least <= change)
        if not np.any(active):
            break
        keep_left = f_c <= f_d
        # shrink each bracket toward its smaller interior value
        upper = np.where(active & keep_left, d, upper)
        f_upper = np.where(active & keep_left, f_d, f_upper)
        lower = np.where(active & ~keep_left, c, lower)
        f_lower = np.where(active & ~keep_left, f_c, f_lower)
        x = np.where(
            keep_left, upper - ratio * (upper - lower), lower + ratio * (upper - lower)
        )
        f_x = np.full(len(x), np.inf)
        f_x[active] = yield from evaluate(x[active], point[active])
        c, f_c, d, f_d = (
            np.where(active & keep_left, x, np.where(active, d, c)),
            np.where(active & keep_left, f_x, np.where(active, f_d, f_c)),
            np.where(active & keep_left, c, np.where(active, x, d)),
            np.where(active & keep_left, f_c, np.where(active, f_x, f_d)),
        )
        better = f_x < found_value
        found_time = np.where(better, x, found_time)
        found_value = np.where(better, f_x, found_value)
    negative = found_value <= 0
    return part[negative], found_time[negative], found_value[negative]


def _refine_window_periods(
    residual: Callable[[np.ndarray, np.ndarray], TimeRequest],
    window_point: np.ndarray,
    window_lower: np.ndarray,
    window_upper: np.ndarray,
    part_duration: float = _PART_DURATION,
) -> TimeRequest:
    """
    Refine the periods in which a residual (of a time and a point) is not
    positive within screened windows, as a computation (see
    `tatc._core.computation.TimeRequest`). Each window is divided into parts
    of at most `part_duration`, each part is sampled at `_PART_SAMPLES`
    times, minima of the residual between samples are found (see
    `_find_hidden_minima`), each change of sign is refined to a millisecond
    (see `tatc.analysis._access.find_crossings`), and the periods of
    consecutive parts that meet are merged.

    Args:
        residual (Callable[[numpy.ndarray, numpy.ndarray], TimeRequest]): The
            computation of the residual at times (seconds) for the points.
        window_point (numpy.ndarray): The point of each window.
        window_lower (numpy.ndarray): The start of each window (seconds).
        window_upper (numpy.ndarray): The end of each window (seconds).
        part_duration (float): The maximum duration of a part (seconds).

    Returns:
        TimeRequest: the computation of the point, start, and end (seconds)
            of each period (tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]).
    """
    counts = np.maximum(
        1, np.ceil((window_upper - window_lower) / part_duration).astype(int)
    )
    window, offset = expand_counts(counts)
    width = (window_upper - window_lower)[window] / counts[window]
    # each part ends exactly where the next begins, so that their periods merge
    part_lower = window_lower[window] + offset * width
    part_upper = np.where(
        offset == counts[window] - 1,
        window_upper[window],
        window_lower[window] + (offset + 1) * width,
    )
    part_point = window_point[window]
    samples = part_lower[:, None] + (part_upper - part_lower)[:, None] * np.linspace(
        0, 1, _PART_SAMPLES
    )
    samples[:, -1] = part_upper
    values = np.reshape(
        (yield from residual(samples.ravel(), np.repeat(part_point, _PART_SAMPLES))),
        samples.shape,
    )
    part, dip_time, dip_value = yield from _find_hidden_minima(
        residual, samples, values, part_point
    )
    # every sample and minimum of the parts, in order of part and time (with
    # a part's minima after its samples at the same time)
    sample_part = np.concatenate(
        [np.repeat(np.arange(len(samples)), samples.shape[1]), part]
    )
    times = np.concatenate([samples.ravel(), dip_time])
    residuals = np.concatenate([values.ravel(), dip_value])
    order = np.lexsort((np.arange(len(times)), times, sample_part))
    sample_part, times, residuals = sample_part[order], times[order], residuals[order]
    inside = residuals <= 0
    same = sample_part[1:] == sample_part[:-1]
    # each change of sign between consecutive samples of a part, refined
    bracket = np.flatnonzero(same & (inside[1:] != inside[:-1]))
    crossing = np.array([], dtype=float)
    if len(bracket) > 0:
        bracket_point = part_point[sample_part[bracket]]
        crossing, _ = yield from find_crossings(
            lambda seconds, index: residual(seconds, bracket_point[index]),
            times[bracket],
            times[bracket + 1],
        )
    # the periods of each part start at its first sample (if inside) or a
    # crossing inward, and end at a crossing outward or its last sample (if
    # inside), alternately: sorted by position (twice the index of a sample,
    # or one more for a crossing after it), the starts and ends pair up
    first = np.ones(len(times), dtype=bool)
    first[1:] = ~same
    last = np.ones(len(times), dtype=bool)
    last[:-1] = ~same
    inward = inside[bracket + 1]
    start_key = np.concatenate(
        [2 * np.flatnonzero(first & inside), 2 * bracket[inward] + 1]
    )
    start_time = np.concatenate([times[first & inside], crossing[inward]])
    end_key = np.concatenate(
        [2 * bracket[~inward] + 1, 2 * np.flatnonzero(last & inside)]
    )
    end_time = np.concatenate([crossing[~inward], times[last & inside]])
    start_order = np.argsort(start_key, kind="stable")
    lower = start_time[start_order]
    upper = end_time[np.argsort(end_key, kind="stable")]
    period_window = window[sample_part[start_key[start_order] // 2]]
    # merge the periods of consecutive parts of a window that meet at a
    # boundary between them
    join = np.zeros(len(lower), dtype=bool)
    join[1:] = (period_window[1:] == period_window[:-1]) & (upper[:-1] == lower[1:])
    group_end = np.ones(len(lower), dtype=bool)
    group_end[:-1] = ~join[1:]
    return (
        window_point[period_window[~join]],
        lower[~join],
        upper[group_end],
    )


def _get_batch_epochs(
    orbit: GeneralPerturbationsOrbit,
    instrument: Instrument,
    xyz: np.ndarray,
    period_point: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    reference: pd.Timestamp,
) -> TimeRequest:
    """
    Get the observation epochs of periods, as a computation (see
    `tatc._core.computation.TimeRequest`): the time a pointed instrument's
    view sweeps over the point (see `_get_batch_view_crossing_times`), the
    times the point crosses a conical instrument's cone (see
    `_get_batch_cone_crossing_times`), or otherwise the period's midpoint.

    Args:
        orbit (GeneralPerturbationsOrbit): The orbit.
        instrument (Instrument): The observing instrument.
        xyz (numpy.ndarray): The Earth-fixed coordinates (meters) of the
            points, shape (3, N).
        period_point (numpy.ndarray): The point of each period.
        lower (numpy.ndarray): The start of each period (seconds).
        upper (numpy.ndarray): The end of each period (seconds).
        reference (pandas.Timestamp): The reference time of the seconds.

    Returns:
        TimeRequest: the computation of the point, period, and time
            (seconds) of each epoch (tuple[numpy.ndarray, numpy.ndarray,
            numpy.ndarray]).
    """
    if isinstance(instrument, PointedInstrument):
        epochs = yield from _get_batch_view_crossing_times(
            orbit, instrument, xyz, period_point, lower, upper, reference
        )
        return period_point, np.arange(len(lower)), epochs
    if isinstance(instrument, ConicalInstrument):
        epoch_period, epochs = yield from _get_batch_cone_crossing_times(
            orbit, instrument, xyz, period_point, lower, upper, reference
        )
        return period_point[epoch_period], epoch_period, epochs
    return period_point, np.arange(len(lower)), (lower + upper) / 2


def _get_surface_points(
    points: list[Point | geo.Point],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the geodetic coordinates (longitude, latitude, and elevation) of
    points, their Earth-fixed positions (meters), and their upward unit
    vectors (normal to the WGS 84 ellipsoid), each of shape (3, N).
    """
    coordinates = np.array(
        [get_point_coordinates(point) for point in points], dtype=float
    ).reshape(-1, 3)
    longitude, latitude, elevation = coordinates.T
    return (
        coordinates.T,
        np.array(wgs84.latlon(latitude, longitude, elevation).itrs_xyz.m),
        get_surface_normal(longitude, latitude),
    )


def _get_elevation_angles(
    line_of_sight: np.ndarray, distance: np.ndarray, up: np.ndarray
) -> np.ndarray:
    """
    Gets the elevation angles (degrees) of a satellite seen from points: from
    its lines of sight to them, their lengths, and the points' upward unit
    vectors.
    """
    return np.degrees(
        np.arcsin(np.clip(-np.sum(line_of_sight * up, axis=0) / distance, -1, 1))
    )


def _get_max_radius(orbit: GeneralPerturbationsOrbit) -> float:
    """
    Gets the largest radius (meters) of an orbit: that of the highest apogee of
    its elements, which differ if the satellite maneuvers (as in a transfer).
    """
    return max(
        float(
            compute_apoapsis_radius(element.get_semimajor_axis(), element.eccentricity)
        )
        for element in orbit.elements
    )


def _sample_directions(
    orbit: GeneralPerturbationsOrbit,
    reference: pd.Timestamp,
    duration: float,
    step: float,
) -> TimeRequest:
    """
    Samples a satellite's unit directions from the Earth's center (Earth-fixed)
    over a period at steps of at most `step` seconds, from which the windows of
    points are screened (see `_screen_windows`), as a computation (see
    `tatc._core.computation.TimeRequest`).

    Returns:
        TimeRequest: the computation of the times (seconds from the reference)
            and directions (shape (3, M)) of the samples
    """
    times = np.linspace(0, duration, max(1, int(np.ceil(duration / step))) + 1)
    t = to_time_from_offsets(reference, times)
    yield t
    position = np.array(orbit.get_orbit_track_at_time(t).frame_xyz(itrs).m)
    return times, position / np.linalg.norm(position, axis=0)


def _compute_access_periods(
    points: list[Point | geo.Point],
    satellite: Satellite,
    start: datetime,
    end: datetime,
    min_elevation_angles: Sequence[float],
) -> TimeRequest:
    """
    Computes the periods when a satellite is in view of each of many points
    together, at or above each one's minimum elevation angle (degrees), as a
    computation (see `compute_access_periods` and
    `tatc._core.computation.TimeRequest`): screened and refined as the
    periods of observations are (see `_collect_batch_observations`), with
    steps as much longer as the satellite moves slower at its perigee than
    one in a low orbit.

    Returns:
        TimeRequest: the computation of the point (index), start, and end
            (UTC) of each period (tuple[numpy.ndarray, pandas.DatetimeIndex,
            pandas.DatetimeIndex]), in order of point and time.
    """
    orbit = satellite.orbit.to_gp_orbit()
    reference = pd.Timestamp(start.astimezone(tz=timezone.utc))
    duration = get_elapsed_time(start, end).total_seconds()
    _warn_if_propagating_with_drag(orbit, start, end)
    (_, _, elevation), xyz, up = _get_surface_points(points)
    minimum = np.asarray(min_elevation_angles, dtype=float)

    def residual(seconds: np.ndarray, index: np.ndarray) -> TimeRequest:
        # positive below the minimum elevation angle
        t = to_time_from_offsets(reference, seconds)
        yield t
        los = compute_line_of_sight(
            xyz[:, index], orbit.get_orbit_track_at_time(t).frame_xyz(itrs).m
        )
        distance = np.linalg.norm(los, axis=0)
        return minimum[index] - _get_elevation_angles(los, distance, up[:, index])

    # the time to orbit at the (fastest) rate at perigee of the orbit's
    # elements, relative to a low orbit's
    rate = max(
        np.sqrt(
            EARTH_MU
            * (1 + element.eccentricity)
            / (element.get_semimajor_axis() * (1 - element.eccentricity)) ** 3
        )
        for element in orbit.elements
    )
    scale = max(1.0, 2 * np.pi / rate / _LOW_ORBIT_PERIOD)
    times, directions = yield from _sample_directions(
        orbit, reference, duration, scale * _SCREEN_STEP
    )
    # the Earth central angle at which a satellite of the largest radius is
    # seen at the minimum elevation angle from the smallest radius of a point
    ratio = (EARTH_POLAR_RADIUS + np.minimum(elevation, 0)) / _get_max_radius(orbit)
    radius = np.arccos(
        np.clip(ratio * np.cos(np.radians(minimum)), -1, 1)
    ) - np.radians(minimum - _SCREEN_MARGIN)
    size = max(1, int(scale * _BLOCK_POINT_DAYS * 86400 / max(duration, 1.0)))
    parts = [(np.array([], dtype=int), np.array([]), np.array([]))]
    for first in range(0, len(points), size):
        block = np.arange(first, min(len(points), first + size))
        window, first_step, last_step = _screen_windows(
            directions,
            xyz[:, block] / np.linalg.norm(xyz[:, block], axis=0),
            radius[block],
        )
        if len(window) > 0:
            parts.append(
                (
                    yield from _refine_window_periods(
                        residual,
                        block[window],
                        times[first_step],
                        times[last_step + 1],
                        scale * _PART_DURATION,
                    )
                )
            )
    index, lower, upper = (np.concatenate(values) for values in zip(*parts))
    # (none of a single time, as at an end of the analysis period)
    kept = upper > lower
    return (
        index[kept],
        _to_timestamps(reference, lower[kept]),
        _to_timestamps(reference, upper[kept]),
    )


def _collect_batch_observations(
    points: list[Point | geo.Point],
    satellite: Satellite,
    start: datetime,
    end: datetime,
    instrument_index: int = 0,
    omit_solar: bool = True,
    least_elevation: float = 0.0,
) -> TimeRequest:
    """
    Collect single satellite observations of many points together, as a
    computation (see `collect_observations` and
    `tatc._core.computation.TimeRequest`). Each point's observations do not
    depend on the other points (to within a microsecond), but each stage is
    vectorized across the points:

    1. the satellite's orbit is propagated once, at steps of at most
       `_SCREEN_STEP`, and the windows in which each point may lie within the
       field of regard are screened from the angle between the point and
       the sub-satellite path (see `_screen_windows`);
    2. each window is divided into parts, each part is sampled, and the
       periods in which the point lies within the field of regard (and the
       satellite is above the minimum elevation angle, that at the edge of the
       field of regard or the `least_elevation` given) are refined from the
       changes of sign between samples and from minima between them (see
       `_find_hidden_minima`); and
    3. the epochs (view or cone crossings) and validity of the observations
       are computed with one target for each time.
    """
    instrument = satellite.get_instrument(instrument_index)
    orbit = satellite.orbit.to_gp_orbit()
    coordinates, xyz, up = _get_surface_points(points)
    longitude, latitude, elevation = coordinates
    geometries = [geo.Point(x, y, z) for x, y, z in coordinates.T]
    # use the apogee radius and the polar radius (below a point below the
    # ellipsoid) as conservative bounds of the satellite's and points' radii
    max_radius = _get_max_radius(orbit)
    # each point's own bounds, so that its result does not depend on the others
    min_radius = EARTH_POLAR_RADIUS + np.minimum(elevation, 0)
    min_elevation_angle = np.maximum(
        least_elevation,
        np.atleast_1d(
            compute_min_elevation_angle(
                max_radius - min_radius, instrument.field_of_regard
            )
        )
        - 1.0,
    )
    half_angle = instrument.field_of_regard / 2
    reference = pd.Timestamp(start.astimezone(tz=timezone.utc))
    duration = get_elapsed_time(start, end).total_seconds()
    _warn_if_propagating_with_drag(orbit, start, end)

    def residual(seconds: np.ndarray, index: np.ndarray) -> TimeRequest:
        # positive outside the field of regard or below the minimum elevation angle
        t = to_time_from_offsets(reference, seconds)
        yield t
        p_m, nadir, _, _ = compute_nadir_axes(
            orbit.get_orbit_track_at_time(t),
            nadir_reference=instrument.nadir_reference,
        )
        los = compute_line_of_sight(xyz[:, index], p_m)
        distance = np.linalg.norm(los, axis=0)
        excess = min_elevation_angle[index] - _get_elevation_angles(
            los, distance, up[:, index]
        )
        if half_angle >= 90:
            return excess
        cone = np.degrees(
            np.arccos(np.clip(np.sum(los * nadir, axis=0) / distance, -1, 1))
        )
        return np.maximum(cone - half_angle, excess)

    # 1. the coarse orbit track, from which the windows of each point are screened
    screen_times, directions = yield from _sample_directions(
        orbit, reference, duration, _SCREEN_STEP
    )
    units = xyz / np.linalg.norm(xyz, axis=0)
    screening_radius = np.radians(
        np.array(
            [
                _get_screening_angle(max_radius, radius, half_angle)
                for radius in min_radius
            ]
        )
        + _SCREEN_MARGIN
    )

    def collect_block(block: np.ndarray) -> TimeRequest:
        """Collect the observations of a block of points (global indices)."""
        local_point, first_step, last_step = _screen_windows(
            directions, units[:, block], screening_radius[block]
        )
        if len(local_point) == 0:
            return get_empty_coverage_frame(omit_solar)
        window_point = block[local_point]
        window_lower = screen_times[first_step]
        window_upper = screen_times[last_step + 1]

        # 2. refine the periods in the parts of each window
        period_point, lower, upper = yield from _refine_window_periods(
            residual, window_point, window_lower, window_upper
        )
        # 3. the epochs and validity of the observations
        epoch_point, epoch_period, epochs = yield from _get_batch_epochs(
            orbit, instrument, xyz, period_point, lower, upper, reference
        )
        keep = (
            upper[epoch_period] - lower[epoch_period]
            >= instrument.min_access_time.total_seconds()
        )
        epoch_point, epoch_period, epochs = (
            epoch_point[keep],
            epoch_period[keep],
            epochs[keep],
        )
        valid_index, orbit_track = np.array([], dtype=int), None
        if len(epochs) > 0:
            t = to_time_from_offsets(reference, epochs)
            yield t
            orbit_track = orbit.get_orbit_track_at_time(t)
            target = wgs84.latlon(
                latitude[epoch_point], longitude[epoch_point], elevation[epoch_point]
            )
            valid = np.atleast_1d(instrument.is_valid_observation(orbit_track, target))
            if isinstance(instrument, (PointedInstrument, ConicalInstrument)):
                valid = valid & np.atleast_1d(
                    instrument.is_in_field_of_view(orbit_track, target)
                )
            valid_index = np.flatnonzero(valid)
            if len(valid_index) < len(epochs):
                orbit_track = index_orbit_track(orbit_track, valid_index)
        valid_point = epoch_point[valid_index]
        valid_period = epoch_period[valid_index]
        observed = np.unique(valid_point)
        hashes = dict(zip(observed, hash_geometries([geometries[p] for p in observed])))
        return build_observation_frame(
            _to_timestamps(reference, lower[valid_period]),
            _to_timestamps(reference, upper[valid_period]),
            _to_timestamps(reference, epochs[valid_index]),
            coordinates[:, valid_point].T,
            [hashes[p] for p in valid_point],
            [geometries[p] for p in valid_point],
            satellite,
            instrument,
            omit_solar,
            orbit_track,
        )

    # points in blocks of at most _BLOCK_POINT_DAYS point-days, which bound the
    # size of the vectorized stages
    size = max(1, int(_BLOCK_POINT_DAYS * 86400 / max(duration, 1.0)))
    frames = []
    for first in range(0, len(points), size):
        frame = yield from collect_block(
            np.arange(first, min(len(points), first + size))
        )
        if len(frame) > 0:
            frames.append(frame)
    if len(frames) == 0:
        return get_empty_coverage_frame(omit_solar)
    return frames[0] if len(frames) == 1 else pd.concat(frames, ignore_index=True)


def _to_timestamps(reference: pd.Timestamp, seconds: np.ndarray) -> pd.DatetimeIndex:
    """
    Converts offsets (seconds) from a reference time to times, truncated to
    a nanosecond (as `pandas.Timedelta(seconds=...)`).

    Args:
        reference (pandas.Timestamp): The reference time.
        seconds (numpy.ndarray): The offsets (seconds).

    Returns:
        pandas.DatetimeIndex: the times (in nanoseconds)
    """
    return reference.as_unit("ns") + pd.to_timedelta(
        (np.asarray(seconds, dtype=float) * 1e9).astype(np.int64), unit="ns"
    )


def _warn_if_propagating_with_drag(
    orbit: GeneralPerturbationsOrbit, start: datetime, end: datetime
) -> None:
    """
    Warn if an orbit is propagated with drag between its repeat tracks (as in
    `GeneralPerturbationsOrbit.get_observation_events`).

    Args:
        orbit (GeneralPerturbationsOrbit): The orbit.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
    """
    first, last = orbit._get_repeat_tracks()  # pylint: disable=protected-access
    start, end = to_utc(start), to_utc(end)
    direct_start = start if first is None else max(start, first.epoch)
    direct_end = end if last is None else min(end, last.epoch)
    if direct_start < direct_end:
        orbit._warn_if_propagating_with_drag(  # pylint: disable=protected-access
            to_time([direct_start, direct_end]),
            np.array(orbit.get_element_index([direct_start, direct_end])),
        )


def _get_batch_view_crossing_times(
    orbit: GeneralPerturbationsOrbit,
    instrument: PointedInstrument,
    xyz: np.ndarray,
    point: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    reference: pd.Timestamp,
) -> TimeRequest:
    """
    Get the time in each period when a pointed instrument's view sweeps over
    its point: when the point crosses the plane of the view's boresight and
    cross-track axis (where its along-track view angle is zero), or, for a
    `ViewGeometry.SCAN` view, the scan plane. The along-track component of
    the unit line of sight, which is defined even when the point is behind
    the view, decreases through zero as the satellite passes the point. If a
    period does not contain a crossing (for example, a period truncated by
    the analysis window), uses the period's end closest to the crossing.

    Args:
        orbit (GeneralPerturbationsOrbit): The orbit.
        instrument (PointedInstrument): The observing instrument.
        xyz (numpy.ndarray): The Earth-fixed coordinates (meters) of the
            points, shape (3, N).
        point (numpy.ndarray): The point of each period.
        lower (numpy.ndarray): The start of each period (seconds).
        upper (numpy.ndarray): The end of each period (seconds).
        reference (pandas.Timestamp): The reference time of the seconds.

    Returns:
        TimeRequest: the computation of the crossing time (seconds) in each
            period (numpy.ndarray).
    """
    if len(lower) == 0:
        return np.array([], dtype=float)

    def residual(seconds: np.ndarray, index: np.ndarray) -> TimeRequest:
        # along-track component of the unit line of sight in the view frame
        t = to_time_from_offsets(reference, seconds)
        yield t
        orbit_track = orbit.get_orbit_track_at_time(t)
        if ViewGeometry(instrument.view_geometry).is_scan:
            # the target crosses the scan plane (tilted by the pitch angle)
            position, _, along, _ = instrument.view_frame.compute_axes(
                orbit_track, tilt_angle=instrument.get_pitch_angle(orbit_track)
            )
        else:
            position, _, along, _ = instrument.view_frame.compute_axes(
                orbit_track,
                instrument.get_roll_angle(orbit_track),
                instrument.get_pitch_angle(orbit_track),
            )
        los = compute_line_of_sight(xyz[:, point[index]], position)
        return np.sum(los * along, axis=0) / np.linalg.norm(los, axis=0)

    crossing, _ = yield from find_crossings(residual, lower, upper)
    return crossing


def _get_batch_cone_crossing_times(
    orbit: GeneralPerturbationsOrbit,
    instrument: ConicalInstrument,
    xyz: np.ndarray,
    point: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    reference: pd.Timestamp,
) -> TimeRequest:
    """
    Get the times in each period when its point crosses a conical
    instrument's cone: when its angle from nadir equals the cone angle.
    During a pass, this angle decreases to a minimum near the closest
    approach and then increases, so there are up to two crossings, entering
    the cone (ahead of the satellite) and leaving it (behind).

    Args:
        orbit (GeneralPerturbationsOrbit): The orbit.
        instrument (ConicalInstrument): The observing instrument.
        xyz (numpy.ndarray): The Earth-fixed coordinates (meters) of the
            points, shape (3, N).
        point (numpy.ndarray): The point of each period.
        lower (numpy.ndarray): The start of each period (seconds).
        upper (numpy.ndarray): The end of each period (seconds).
        reference (pandas.Timestamp): The reference time of the seconds.

    Returns:
        TimeRequest: the computation of the period and time (seconds) of
            each crossing, in order of period (tuple[numpy.ndarray,
            numpy.ndarray]).
    """
    n = len(lower)
    if n == 0:
        return np.array([], dtype=int), np.array([], dtype=float)

    def cone_angle(seconds: np.ndarray, index: np.ndarray) -> TimeRequest:
        t = to_time_from_offsets(reference, seconds)
        yield t
        p_m, nadir, _, _ = compute_nadir_axes(
            orbit.get_orbit_track_at_time(t),
            instrument.velocity_frame,
            instrument.nadir_reference,
            instrument.platform_attitude,
        )
        los = compute_line_of_sight(xyz[:, point[index % n]], p_m)
        return np.degrees(
            np.arccos(
                np.clip(
                    np.sum(los * nadir, axis=0) / np.linalg.norm(los, axis=0), -1, 1
                )
            )
        )

    def residual(seconds: np.ndarray, index: np.ndarray) -> TimeRequest:
        return (yield from cone_angle(seconds, index)) - instrument.cone_angle

    # time of the minimum angle from nadir in each period, from sampled times
    samples = lower[:, None] + (upper - lower)[:, None] * np.linspace(0, 1, 21)
    closest = samples[
        np.arange(n),
        np.argmin(
            (
                yield from cone_angle(samples.ravel(), np.repeat(np.arange(n), 21))
            ).reshape(samples.shape),
            axis=1,
        ),
    ]
    crossing, bracketed = yield from find_crossings(
        residual, np.concatenate([lower, closest]), np.concatenate([closest, upper])
    )
    # the crossings of each period, entering (k = 0) and leaving (k = 1) the cone
    period = np.concatenate([np.arange(n), np.arange(n)])
    order = np.lexsort((np.repeat([0, 1], n), period))
    keep = order[bracketed[order]]
    return period[keep], crossing[keep]


def collect_observations(
    points: (
        Point | geo.Point | list[Point | geo.Point] | gpd.GeoDataFrame | gpd.GeoSeries
    ),
    satellites: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    instrument_index: int | None = 0,
    omit_solar: bool = True,
    min_elevation_angle: float = 0.0,
) -> gpd.GeoDataFrame:
    """
    Collect observations of one or more geodetic points of interest by one
    or more satellites. Each point is a TAT-C `Point` or a shapely `Point`
    (whose x, y, and optional z coordinates are its longitude, latitude, and
    elevation in meters); TAT-C points are expected to be replaced by
    shapely points in the future. A GeoDataFrame (for example, from
    `tatc.generation.generate_points_uniform_spacing`) or GeoSeries of
    shapely points may also be given, whose geometries are the points.
    Observations record the point (with its
    elevation as its z coordinate) as their geometry, identified by its
    hash, `target_hash` (see `tatc.utils.geometry.hash_geometry`); a TAT-C
    point's `id` is not recorded. For a region, see
    `tatc.analysis.region_sampling.collect_region_observations`. For
    aircraft, fixed surface platforms, and radar stations (or satellites
    together with them), see
    `tatc.analysis.footprints.collect_footprint_observations`, which samples
    the observations of points and regions from the footprints of any
    platforms at times, with the columns of these observations.

    Each observation spans a period when the point lies within the
    instrument's field of regard (when its angle from nadir is at most half
    the field of regard) and sees the satellite at or above the
    `min_elevation_angle`. Its epoch is the period's midpoint or, for
    a `PointedInstrument`, the time when the instrument's view sweeps over
    the point (when the point's along-track view angle relative to the view
    center is zero), or, for a `ConicalInstrument`, a time when the point
    crosses the scanned cone (up to two per period, entering and leaving the
    cone); at that time, the point must lie within the field of view.

    If the orbit is propagated with a repeat cycle (see
    `GeneralPerturbationsOrbit.repeat_cycle`), it is modeled as maintained on
    its repeat ground track before its first and after its last element's
    epoch (see `GeneralPerturbationsOrbit.get_orbit_track_at_time`).

    The observations of all points by each satellite and instrument are
    computed together, with each stage vectorized across the points: the
    orbit is propagated once to screen the windows in which each point may
    be observed, and the periods, epochs, and validity of the observations
    are then refined to a millisecond in all windows at once. The
    observations of a point do not depend on the other points (to within a
    microsecond), so many points are much faster to collect together than
    separately.

    Args:
        points (Point | shapely.geometry.Point | list[Point | shapely.geometry.Point] | geopandas.GeoDataFrame | geopandas.GeoSeries):
                The ground point(s) of interest.
        satellites (Satellite | list[Satellite]): The observing satellite(s).
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        instrument_index (int | None): The index of the observing instrument
                in each satellite, or `None` for every instrument of each
                satellite.
        omit_solar (bool): `True`, to omit solar angles to improve performance.
        min_elevation_angle (float): The least elevation angle (degrees, from 0 to
                90) of the satellite seen from a point at which it is observed, such
                as to leave out views too oblique to use, whatever the altitude.

    Returns:
        geopandas.GeoDataFrame: A row for each observation, with columns:

        - `target_hash`: identifies the target, by the hash of its geometry
          (the point), by which to group or join
        - `geometry`: the point, with its elevation as its z coordinate
        - `satellite` and `instrument`: their names
        - `start` and `end`: when the observation starts and ends (UTC)
        - `epoch`: the time that represents it (see above)
        - `platform_alt` and `platform_az`: the elevation angle and azimuth
          (degrees) of the satellite seen from the point at the epoch
        - `sat_sunlit`, `solar_alt`, `solar_az`, `solar_time`, and
          `glint_angle` (with `omit_solar=False`): whether the satellite is
          sunlit, the elevation angle and azimuth (degrees) of the Sun, the
          local solar time (hours), and the glint angle (degrees), at the
          epoch

        In time order for a single point, satellite, and instrument (an
        integer `instrument_index`); otherwise, those of every point,
        satellite, and instrument together, sorted by start time.

    Example:
        The observations of two cities by a satellite over a week::

            from datetime import datetime, time, timedelta, timezone

            from shapely.geometry import Point
            from tatc.analysis import collect_observations
            from tatc.schemas import Instrument, Satellite, SunSynchronousOrbit

            start = datetime(2026, 7, 1, tzinfo=timezone.utc)
            end = start + timedelta(days=7)
            satellite = Satellite(
                name="Imager",
                orbit=SunSynchronousOrbit(
                    mean_altitude=705e3,
                    equator_crossing_time=time(10, 30),
                    epoch=start,
                ),
                instruments=[Instrument(name="Camera", field_of_regard=60)],
            )
            points = [Point(-112.07, 33.45), Point(-71.06, 42.36)]
            observations = collect_observations(points, satellite, start, end)
    """
    points = list_targets(points)
    single = is_single(points, satellites, instrument_index=instrument_index)
    satellites = check_satellites(satellites)
    check_time_window(start, end)
    if not 0 <= min_elevation_angle <= 90:
        raise ValueError("min_elevation_angle must be from 0 to 90 degrees")
    points = list(points) if isinstance(points, (list, tuple)) else [points]
    for point in points:
        if not isinstance(point, (Point, geo.Point)):
            raise TypeError(
                "point must be a Point or shapely Point, not a "
                f"{type(point).__name__} (see collect_region_observations for a region)"
            )
    # each computation is vectorized across the points, so they are run in
    # turn (running them together would only enlarge each step)
    gdfs = (
        []
        if len(points) == 0
        else [
            run(
                _collect_batch_observations(
                    points,
                    satellite,
                    start,
                    end,
                    index,
                    omit_solar,
                    min_elevation_angle,
                )
            )
            for satellite in satellites
            for index in get_instrument_indices(satellite, instrument_index)
        ]
    )
    return combine_results(
        gdfs,
        single,
        "start",
        lambda: get_empty_coverage_frame(omit_solar),
        stable=False,
    )


def collect_multi_observations(
    point: Point | geo.Point,
    satellites: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    omit_solar: bool = True,
) -> gpd.GeoDataFrame:
    """
    Collect multiple satellite observations of a geodetic point of interest
    by every instrument on every satellite in `satellites`: equivalent to
    `collect_observations` with `instrument_index=None`. Deprecated: use
    `collect_observations` with `instrument_index=None`.

    Args:
        point (Point | shapely.geometry.Point): The ground point of interest
                (see `collect_observations`).
        satellites (Satellite | list[Satellite]): The observing satellite(s),
                each contributing an observation per instrument it carries.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        omit_solar (bool): `True`, to omit solar angles to improve performance.

    Returns:
        geopandas.GeoDataFrame: The data frame with all recorded observations.
    """
    deprecate(
        "collect_multi_observations",
        "use collect_observations with instrument_index=None",
    )
    return collect_observations(point, satellites, start, end, None, omit_solar)
