"""
Methods to perform space-based (satellite-to-satellite) coverage analysis:
the periods when one satellite can observe another, as by a sensor or a
radio frequency (RF) link, subject to constraints on their line of sight.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from skyfield.timelib import Time

from ..constants import EARTH_EQUATORIAL_RADIUS, EARTH_POLAR_RADIUS
from ..schemas import Satellite
from .._core.computation import TimeRequest, run
from .._core.earth_orientation import interpolate_earth_orientation
from .._core.ellipsoid import (
    find_tangent_distance,
    itrs_rotation,
    rectangular_to_geodetic,
)
from .._core.geometry import hash_geometries
from .._core.time import (
    check_time_window,
    get_elapsed_time,
    index_time,
    to_time_from_offsets,
    to_utc,
)
from ._inputs import check_satellites
from ._access import assemble_periods, find_crossings
from ._frames import (
    FLOAT,
    STRING,
    TARGET,
    TIME,
    build_empty_frame,
)


def _compute_min_altitude(from_p: np.ndarray, to_p: np.ndarray) -> np.ndarray:
    """
    Computes the minimum WGS 84 geodetic altitude of each line-of-sight
    segment between two positions: the altitude of its tangent point (see
    `tatc._core.ellipsoid.compute_tangent_point`) if it lies between them,
    or else of the nearer position.

    Args:
        from_p (numpy.ndarray): The positions at one end (meters, Earth-fixed,
            shape (3, N)).
        to_p (numpy.ndarray): The positions at the other end (meters,
            Earth-fixed, shape (3, N)).

    Returns:
        numpy.ndarray: the minimum altitudes (meters)
    """
    d = to_p - from_p
    s = np.clip(find_tangent_distance(from_p, d), 0, 1)
    return rectangular_to_geodetic(from_p + s * d)[2]


def _get_space_residual(
    from_p: np.ndarray,
    to_p: np.ndarray,
    min_range: float | None = None,
    max_range: float | None = None,
    min_grazing_altitude: float | None = 0,
) -> np.ndarray:
    """
    Computes a residual function of the line of sight from one satellite to
    another that is not positive when the second is observable from the
    first: the largest violation (meters) of each constraint, which are
    - a slant range of at least `min_range` and at most `max_range`, and
    - a minimum WGS 84 geodetic altitude of the line-of-sight segment (see
      `_compute_min_altitude`) of at least `min_grazing_altitude`, so that
      it is not occluded by the Earth (or by its atmosphere below that
      altitude).

    The minimum altitude is bounded by the closest approach of the segment
    to the Earth's center, less the equatorial or polar radius: it is
    computed only where these bounds do not decide the constraint, and the
    bound that decides it is used otherwise (with the correct sign, but
    within about 21 km of the minimum altitude).

    Args:
        from_p (numpy.ndarray): The observing satellite positions (meters,
            Earth-fixed, shape (3, N)).
        to_p (numpy.ndarray): The observed satellite positions (meters,
            Earth-fixed, shape (3, N)).
        min_range (float | None): The minimum slant range (meters), if any.
        max_range (float | None): The maximum slant range (meters), if any.
        min_grazing_altitude (float | None): The minimum altitude (meters)
            of the line of sight above the WGS 84 ellipsoid, or None to
            ignore Earth occlusion.

    Returns:
        numpy.ndarray: the residuals (meters, or -1 without constraints)
    """
    terms = []
    d = to_p - from_p
    if min_range is not None or max_range is not None:
        slant_range = np.linalg.norm(d, axis=0)
        if min_range is not None:
            terms.append(min_range - slant_range)
        if max_range is not None:
            terms.append(slant_range - max_range)
    if min_grazing_altitude is not None:
        # closest approach of the segment to the Earth's center
        s = np.clip(
            -np.einsum("ij,ij->j", from_p, d) / np.einsum("ij,ij->j", d, d), 0, 1
        )
        distance = np.linalg.norm(from_p + s * d, axis=0)
        # bounds of the minimum altitude, which decide the constraint unless
        # the lower bound is below it and the upper bound above it
        lower = distance - EARTH_EQUATORIAL_RADIUS
        upper = distance - EARTH_POLAR_RADIUS
        altitude = np.where(lower > min_grazing_altitude, lower, upper)
        undecided = (lower <= min_grazing_altitude) & (upper >= min_grazing_altitude)
        if np.any(undecided):
            altitude[undecided] = _compute_min_altitude(
                from_p[:, undecided], to_p[:, undecided]
            )
        terms.append(min_grazing_altitude - altitude)
    if len(terms) == 0:
        return np.full(from_p.shape[1], -1.0)
    return np.max(terms, axis=0)


def _get_positions(satellite: Satellite, t: Time, rotation: np.ndarray) -> np.ndarray:
    """
    Gets the Earth-fixed positions (meters, shape (3, N)) of a satellite at
    Skyfield times `t`, given their GCRS -> ITRS rotation matrices (see
    `tatc._core.ellipsoid.itrs_rotation`).
    """
    track = satellite.get_track(t)
    return np.einsum("ij...,j...->i...", rotation, track.position.m)


def _get_pair_positions(
    satellites: list[Satellite],
    from_index: np.ndarray,
    to_index: np.ndarray,
    t: Time,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the Earth-fixed positions (meters, shape (3, N)) of the observing
    and observed satellites (indices `from_index` and `to_index` of
    `satellites`) at each of Skyfield times `t`, propagating each satellite
    once for all of its times; they share the Earth orientation quantities
    cached on `t` (see `tatc._core.time.index_time`).
    """
    size = len(t.tt)
    # interpolate the costly Earth orientation (see interpolate_earth_orientation)
    interpolate_earth_orientation(t)
    rotation = itrs_rotation(t)
    from_p = np.empty((3, size))
    to_p = np.empty((3, size))
    for u in np.unique(np.concatenate((from_index, to_index))):
        index = np.flatnonzero((from_index == u) | (to_index == u))
        position = _get_positions(
            satellites[u],
            t if len(index) == size else index_time(t, index),
            rotation[:, :, index],
        )
        is_from = from_index[index] == u
        is_to = to_index[index] == u
        from_p[:, index[is_from]] = position[:, is_from]
        to_p[:, index[is_to]] = position[:, is_to]
    return from_p, to_p


def _find_closest_approaches(
    satellites: list[Satellite],
    from_index: np.ndarray,
    to_index: np.ndarray,
    left: np.ndarray,
    right: np.ndarray,
    samples: np.ndarray,
    positions: list[np.ndarray],
    start: datetime,
    tolerance: float = 1e-4,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Finds the closest approach of the observing and observed satellites
    (indices `from_index` and `to_index` of `satellites`) during each of a
    set of periods (from `left` to `right`, seconds from `start`): the sample
    (seconds `samples`, at which the satellites' Earth-fixed positions are
    `positions`) of least range within the period, refined by a
    golden-section search between its neighboring samples (within the
    period) to `tolerance` (seconds), for all periods together.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the time (seconds from `start`)
            and range (meters) of each closest approach
    """
    first = np.searchsorted(samples, left, side="left")
    last = np.searchsorted(samples, right, side="right")
    lower, upper = left.copy(), right.copy()
    for k in np.flatnonzero(last > first):
        # bracket the sample of least range within the period by its neighbors
        span = slice(first[k], last[k])
        j = first[k] + np.argmin(
            np.linalg.norm(
                positions[to_index[k]][:, span] - positions[from_index[k]][:, span],
                axis=0,
            )
        )
        lower[k] = max(left[k], samples[j - 1]) if j > 0 else left[k]
        upper[k] = min(right[k], samples[j + 1]) if j + 1 < len(samples) else right[k]

    def slant_range(seconds: np.ndarray, index: np.ndarray) -> np.ndarray:
        from_p, to_p = _get_pair_positions(
            satellites,
            from_index[index],
            to_index[index],
            to_time_from_offsets(start, seconds),
        )
        return np.linalg.norm(to_p - from_p, axis=0)

    # golden-section search for the minimum range within each bracket
    ratio = (np.sqrt(5) - 1) / 2
    index = np.arange(len(left))
    c = upper - ratio * (upper - lower)
    d = lower + ratio * (upper - lower)
    f_c, f_d = slant_range(c, index), slant_range(d, index)
    while np.any(upper - lower > tolerance):
        # keep the part of each bracket that contains the smaller value
        smaller = f_c < f_d
        upper = np.where(smaller, d, upper)
        lower = np.where(smaller, lower, c)
        c, d = np.where(smaller, upper - ratio * (upper - lower), d), np.where(
            smaller, c, lower + ratio * (upper - lower)
        )
        f_c, f_d = np.where(smaller, 0.0, f_d), np.where(smaller, f_c, 0.0)
        new = np.where(smaller, c, d)
        f_new = slant_range(new, index)
        f_c = np.where(smaller, f_new, f_c)
        f_d = np.where(smaller, f_d, f_new)
    seconds = (lower + upper) / 2
    return seconds, slant_range(seconds, index)


_CLOSEST = ["closest_time", "closest_range"]
"""The columns of the closest approach of satellites."""


def _get_empty_space_frame() -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for space-based coverage analysis results.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            **TARGET,
            "from_satellite": STRING,
            "to_satellite": STRING,
            "start": TIME,
            "end": TIME,
            "closest_time": TIME,
            "closest_range": FLOAT,
        }
    )


def collect_space_observations(
    from_satellites: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    to_satellites: Satellite | list[Satellite] | None = None,
    min_range: float | None = None,
    max_range: float | None = None,
    min_grazing_altitude: float | None = 0,
    min_duration: timedelta = timedelta(seconds=60),
    directed: bool = True,
) -> gpd.GeoDataFrame:
    """
    Collects the periods when satellites can observe other satellites, as by
    a sensor or a radio frequency (RF) link, subject to constraints on the
    line of sight between them: its slant range and its occlusion by the
    Earth (the minimum WGS 84 geodetic altitude of the line-of-sight
    segment). Satellite instruments are not used.

    Each ordered pair of an observing ("from") and an observed ("to")
    satellite is analyzed, except a satellite with itself, so that by
    default (with the same satellites observing and observed) each period
    is reported for both directions, with the same `start` and `end` but
    lines of sight in opposite directions (and so a different
    `target_hash`). The constraints are symmetric, so with `directed` set to
    `False`, each pair of satellites is analyzed and reported once (as for
    the crosslinks of a constellation), observed from the satellite given
    first (in `from_satellites`, then `to_satellites`), with half the
    computation.

    Each observation records as its geometry the lines of sight from the
    observing to the observed satellite at the start and end of the period
    (a `MultiLineString` of the satellites' longitude, latitude, and
    altitude), identified by the hash of the geometry (`target_hash`, see
    `tatc.utils.hash_geometry`). The lines join only the satellite positions,
    so they do not follow the line of sight across the Earth's surface and
    are not divided at the antimeridian.

    Each observation also records the closest approach of the satellites
    during the period: its time (`closest_time`) and slant range
    (`closest_range`, meters), the least range among the samples of the
    search within the period (see `min_duration`) and its start and end,
    refined to 0.1 milliseconds between the neighboring samples. A period
    whose range has several minima closer together than the samples may
    report one that is not the least.

    Args:
        from_satellites (Satellite | list[Satellite]): The observing satellite(s).
        start (datetime.datetime): The start of the analysis period.
        end (datetime.datetime): The end of the analysis period.
        to_satellites (Satellite | list[Satellite] | None): The observed
            satellite(s), or None for the observing satellites.
        min_range (float | None): The minimum slant range (meters), if any.
        max_range (float | None): The maximum slant range (meters), if any.
        min_grazing_altitude (float | None): The minimum altitude (meters)
            of the line of sight above the WGS 84 ellipsoid (for example, to
            avoid the atmosphere), or None to ignore Earth occlusion.
        min_duration (datetime.timedelta): The shortest observation period
            guaranteed to be detected (sets the resolution of the search for
            observation periods): a smaller value costs more computation but
            guards against skipping brief periods (or gaps between periods).
        directed (bool): `True` to analyze each ordered pair of satellites
            (each direction), `False` to analyze each pair once.

    Returns:
        geopandas.GeoDataFrame: A row for each period, sorted by start time,
        with columns:

        - `target_hash`: identifies the period, by the hash of its geometry
        - `geometry`: the lines of sight at its start and end
        - `from_satellite` and `to_satellite`: the names of the observing and
          the observed satellites
        - `start` and `end`: when it starts and ends (UTC)
        - `closest_time` and `closest_range`: the time (UTC) and slant range
          (meters) of the closest approach

    Example:
        The periods when a geostationary satellite has a satellite in low
        Earth orbit in view (see the example of `collect_observations` for the
        other inputs)::

            from tatc.analysis import collect_space_observations
            from tatc.schemas import GeosynchronousOrbit

            relay = Satellite(
                name="Relay", orbit=GeosynchronousOrbit(longitude=-100, epoch=start)
            )
            periods = collect_space_observations(relay, start, end, satellite)
    """
    from_satellites = check_satellites(from_satellites, "from_satellites")
    to_satellites = (
        from_satellites
        if to_satellites is None
        else check_satellites(to_satellites, "to_satellites")
    )
    check_time_window(start, end)
    # each satellite is propagated once, whether observing, observed, or both
    satellites: list[Satellite] = []
    unique: dict[int, int] = {}
    for satellite in from_satellites + to_satellites:
        if id(satellite) not in unique:
            unique[id(satellite)] = len(satellites)
            satellites.append(satellite)
    pairs = [
        (unique[id(from_satellite)], unique[id(to_satellite)])
        for from_satellite in from_satellites
        for to_satellite in to_satellites
        if from_satellite != to_satellite
    ]
    if not directed:
        # each pair once, from the satellite given first
        pairs = list(dict.fromkeys(tuple(sorted(pair)) for pair in pairs))
    return _collect_pair_observations(
        satellites,
        pairs,
        start,
        end,
        min_range=min_range,
        max_range=max_range,
        min_grazing_altitude=min_grazing_altitude,
        min_duration=min_duration,
    )


def _collect_pair_observations(
    satellites: list[Satellite],
    pairs: list[tuple[int, int]],
    start: datetime,
    end: datetime,
    *,
    min_range: float | None,
    max_range: float | None,
    min_grazing_altitude: float | None,
    min_duration: timedelta,
    closest: bool = True,
) -> gpd.GeoDataFrame:
    """
    Collects the periods when each pair of satellites (indices of the
    observing and observed satellites) can observe each other (see
    `collect_space_observations`), with their closest approaches, or
    without them (and without their columns) if not `closest`.
    """
    if min_range is not None and max_range is not None and min_range > max_range:
        raise ValueError(
            f"min_range ({min_range}) is greater than max_range ({max_range})"
        )
    if min_duration <= timedelta(0):
        raise ValueError(f"min_duration ({min_duration}) must be positive")
    start, end = to_utc(start), to_utc(end)
    if len(pairs) == 0 or end == start:
        frame = _get_empty_space_frame()
        return frame if closest else frame.drop(columns=_CLOSEST)
    pair_from = np.array([u for u, _ in pairs])
    pair_to = np.array([v for _, v in pairs])

    def residual(from_p: np.ndarray, to_p: np.ndarray) -> np.ndarray:
        return _get_space_residual(
            from_p, to_p, min_range, max_range, min_grazing_altitude
        )

    # residual of each pair at samples (with at least the end points) shared
    # by all pairs, at which each satellite is propagated once
    duration = get_elapsed_time(start, end).total_seconds()
    samples = np.linspace(
        0, duration, int(duration / (min_duration / 2).total_seconds()) + 2
    )
    t = to_time_from_offsets(start, samples)
    interpolate_earth_orientation(t)
    rotation = itrs_rotation(t)
    positions = [_get_positions(satellite, t, rotation) for satellite in satellites]
    values = []
    for u in np.unique(pair_from):
        # the pairs observed from each satellite together
        observed = pair_to[pair_from == u]
        to_p = np.stack([positions[v] for v in observed], axis=1)
        from_p = np.broadcast_to(positions[u][:, np.newaxis, :], to_p.shape)
        values.extend(
            np.reshape(
                residual(from_p.reshape(3, -1), to_p.reshape(3, -1)),
                (len(observed), len(samples)),
            )
        )
    # brackets of each change of sign between samples, refined together
    brackets = [
        (p, j)
        for p, value in enumerate(values)
        for j in np.flatnonzero((value[:-1] <= 0) != (value[1:] <= 0))
    ]
    crossings = {}
    if len(brackets) > 0:
        bracket_pair = np.array([p for p, _ in brackets])

        def evaluate(seconds: np.ndarray, index: np.ndarray) -> TimeRequest:
            t = to_time_from_offsets(start, seconds)
            yield t
            return residual(
                *_get_pair_positions(
                    satellites,
                    pair_from[bracket_pair[index]],
                    pair_to[bracket_pair[index]],
                    t,
                )
            )

        crossing, _ = run(
            find_crossings(
                evaluate,
                np.array([samples[j] for _, j in brackets]),
                np.array([samples[j + 1] for _, j in brackets]),
            )
        )
        crossings = dict(zip(brackets, crossing))
    periods = [
        (p, left, right)
        for p, parts in enumerate(
            assemble_periods([samples] * len(pairs), values, crossings)
        )
        for left, right in parts
        if right > left
    ]
    if len(periods) == 0:
        frame = _get_empty_space_frame()
        return frame if closest else frame.drop(columns=_CLOSEST)
    # positions of each pair at the start and end of each period, computed together
    period_pair = np.array([p for p, _, _ in periods])
    seconds = np.array([[left, right] for _, left, right in periods]).flatten()
    from_p, to_p = _get_pair_positions(
        satellites,
        np.repeat(pair_from[period_pair], 2),
        np.repeat(pair_to[period_pair], 2),
        to_time_from_offsets(start, seconds),
    )
    from_geo = np.array(rectangular_to_geodetic(from_p)).T
    to_geo = np.array(rectangular_to_geodetic(to_p)).T
    left, right = seconds[0::2], seconds[1::2]
    reference = pd.Timestamp(start).tz_convert("UTC")
    columns = {}
    if closest:
        # closest approach within each period: between its samples, or at its
        # start or end if closer
        times, ranges = _find_closest_approaches(
            satellites,
            pair_from[period_pair],
            pair_to[period_pair],
            left,
            right,
            samples,
            positions,
            start,
        )
        end_range = np.linalg.norm(to_p - from_p, axis=0).reshape(-1, 2)
        nearer = np.argmin(np.column_stack([ranges, end_range]), axis=1)
        columns = {
            "closest_time": reference
            + pd.to_timedelta(np.choose(nearer, [times, left, right]), unit="s"),
            "closest_range": np.choose(
                nearer, [ranges, end_range[:, 0], end_range[:, 1]]
            ),
        }
    # lines of sight at the start and end of each period
    geometry = shapely.multilinestrings(
        shapely.linestrings(np.stack((from_geo, to_geo), axis=1)),
        indices=np.repeat(np.arange(len(periods)), 2),
    )
    return (
        gpd.GeoDataFrame(
            {
                "target_hash": hash_geometries(geometry),
                "geometry": geometry,
                "from_satellite": [satellites[pair_from[p]].name for p in period_pair],
                "to_satellite": [satellites[pair_to[p]].name for p in period_pair],
                "start": reference + pd.to_timedelta(seconds[0::2], unit="s"),
                "end": reference + pd.to_timedelta(seconds[1::2], unit="s"),
                **columns,
            },
            crs="EPSG:4326",
        )
        .sort_values("start", kind="stable")
        .reset_index(drop=True)
    )
