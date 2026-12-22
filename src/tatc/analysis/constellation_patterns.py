"""
Methods to design the pattern of a constellation on a common repeat ground
track for regional coverage, after Lee et al. (2020), "Satellite
Constellation Pattern Optimization for Complex Regional Coverage," Journal
of Spacecraft and Rockets 57(6).

On a repeat ground track sampled at equal time steps over its repeat cycle,
every satellite of a common ground track constellation (see
`tatc.schemas.CommonGroundTrackConstellation`) sees each point as the seed
orbit does, delayed by a whole number of steps. The number of satellites in
view of a point at each step (its coverage timeline) is then the circular
convolution of the seed orbit's access profile (whether it sees the point at
each step) with the constellation's pattern (the steps by which its members
trail the seed orbit), which is linear in the pattern. A pattern of the
fewest satellites that meets a coverage requirement (the number of
satellites in view of each point at each step, which may vary with time and
point) is then a binary integer linear program, which may combine
sub-constellations on different repeat ground tracks of the same repeat
cycle.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime
import time
from typing import Any, Literal

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs

from ..schemas.orbit import AllOrbits
from .._core.ellipsoid import geodetic_to_rectangular, get_surface_normal
from .._core.geometry import get_point_coordinates
from .._core.time import check_aware, to_time_from_offsets

_POINTS_PER_CHUNK = 256
"""Points whose elevation angles are computed together (to bound memory)."""

_ROWS = 2000
"""Requirements (rows) of the first program of constraint generation, and
the most added to each next program."""


@dataclass(frozen=True)
class ConstellationPattern:
    """
    A constellation pattern: for each sub-constellation, the time steps (of
    the repeat cycle) by which its members trail its seed orbit (see
    `tatc.schemas.CommonGroundTrackConstellation.from_pattern`).
    """

    patterns: tuple[tuple[int, ...], ...]
    """The time steps of the members of each sub-constellation."""
    optimal: bool
    """Whether the pattern is proven to have the fewest satellites of any
    pattern that meets the requirement (only for `method="minimum"`, solved
    to optimality)."""
    lower_bound: int | None
    """The fewest satellites that any pattern needs, as proven by then (for
    `method="minimum"`: at least the largest requirement, and the number of
    satellites if optimal), or None."""

    @property
    def number_satellites(self) -> int:
        """The number of satellites of every sub-constellation."""
        return sum(len(pattern) for pattern in self.patterns)


def compute_access_profiles(
    orbit: AllOrbits,
    points: Sequence[Any],
    steps: int,
    min_elevation_angle: npt.ArrayLike = 0.0,
    start: datetime | None = None,
) -> npt.NDArray[np.bool_]:
    """
    Computes the access profiles of an orbit maintained on a repeat ground
    track: whether it is in view of each point (at or above a minimum
    elevation angle, from the WGS 84 ellipsoid) at each of `steps` equal
    time steps of its repeat cycle, from `start`. A member of a common
    ground track constellation trailing the orbit by whole steps sees the
    points at those steps shifted, which approximates its own access for
    orbits whose periods are 225 minutes or more (see
    `tatc.schemas.CommonGroundTrackConstellation`).

    Args:
        orbit (AllOrbits): The orbit, with a repeat cycle (such as a
            `RepeatGroundTrackOrbit`).
        points (Sequence[Any]): The points: TAT-C `Point`s or shapely points
            (longitude, latitude, and optional elevation in meters).
        steps (int): The number of time steps in the repeat cycle.
        min_elevation_angle (numpy.typing.ArrayLike): The minimum elevation
            angle (degrees), of every point or of each.
        start (datetime | None): The time of the first step, or None (the
            default) for the orbit's epoch.

    Returns:
        numpy.typing.NDArray: whether the orbit is in view of each point
            (rows) at each step (columns)
    """
    if steps < 1:
        raise ValueError("steps must be positive")
    if start is not None:
        check_aware("start", start)
    gp_orbit = orbit.to_gp_orbit()
    cycle = gp_orbit.get_repeat_cycle()
    if cycle is None:
        raise ValueError("the orbit has no repeat cycle")
    start = orbit.get_epoch() if start is None else start
    times = to_time_from_offsets(
        start, cycle.total_seconds() * np.arange(steps) / steps
    )
    positions = np.asarray(gp_orbit.get_orbit_track_at_time(times).frame_xyz(itrs).m)
    coordinates = np.array(
        [get_point_coordinates(point) for point in points], dtype=float
    ).reshape(-1, 3)
    minimum = np.broadcast_to(
        np.asarray(min_elevation_angle, dtype=float), (len(coordinates),)
    )
    profiles = np.zeros((len(coordinates), steps), dtype=bool)
    for first in range(0, len(coordinates), _POINTS_PER_CHUNK):
        longitude, latitude, elevation = coordinates[
            first : first + _POINTS_PER_CHUNK
        ].T
        sites = geodetic_to_rectangular(longitude, latitude, elevation).T
        up = get_surface_normal(longitude, latitude).T
        offsets = positions.T[None, :, :] - sites[:, None, :]
        sine = np.einsum("psk,pk->ps", offsets, up) / np.linalg.norm(offsets, axis=-1)
        bound = np.sin(np.radians(minimum[first : first + _POINTS_PER_CHUNK]))
        profiles[first : first + _POINTS_PER_CHUNK] = sine >= bound[:, None]
    return profiles


def _as_profiles(profiles: Any) -> list[npt.NDArray[np.bool_]]:
    """Gets the access profiles of each sub-constellation, as boolean
    arrays of points by steps of the same shape."""
    # sub-constellations: a 3-D array, or a sequence of arrays of points by
    # steps (anything else, such as nested lists, is one sub-constellation's)
    if isinstance(profiles, np.ndarray):
        arrays = list(profiles) if profiles.ndim == 3 else [profiles]
    elif (
        isinstance(profiles, Sequence)
        and len(profiles) > 0
        and all(np.ndim(item) == 2 for item in profiles)
    ):
        arrays = list(profiles)
    else:
        arrays = [profiles]
    arrays = [np.atleast_2d(np.asarray(array, dtype=bool)) for array in arrays]
    if len(arrays) == 0:
        raise ValueError("there are no access profiles")
    if any(array.ndim != 2 or array.shape != arrays[0].shape for array in arrays):
        raise ValueError(
            "the access profiles of every sub-constellation must have the same "
            "points and steps"
        )
    return arrays


def _as_patterns(patterns: Any, count: int) -> list[npt.NDArray[np.int64]]:
    """Gets the pattern of each of `count` sub-constellations."""
    if isinstance(patterns, ConstellationPattern):
        patterns = patterns.patterns
    if all(np.ndim(step) == 0 for step in patterns):
        patterns = [patterns]
    arrays = [np.asarray(pattern, dtype=np.int64).reshape(-1) for pattern in patterns]
    if len(arrays) != count:
        raise ValueError(
            f"{len(arrays)} patterns were given for {count} sub-constellations"
        )
    return arrays


def compute_coverage_timeline(profiles: Any, patterns: Any) -> npt.NDArray[np.int64]:
    """
    Computes the coverage timeline of a constellation pattern: the number of
    satellites in view of each point at each step, the circular convolution
    of each sub-constellation's access profiles with its pattern, summed.

    Args:
        profiles (Any): The access profiles (see `compute_access_profiles`)
            of one sub-constellation (an array of points by steps, or of
            steps for one point), or a list (or 3-D array) of the arrays of
            points by steps of each sub-constellation.
        patterns (Any): The pattern (the time steps by which its members
            trail its seed orbit) of each sub-constellation, a sequence of
            steps for one sub-constellation, or a `ConstellationPattern`.

    Returns:
        numpy.typing.NDArray: the number of satellites in view of each point
            (rows) at each step (columns)
    """
    arrays = _as_profiles(profiles)
    steps = arrays[0].shape[1]
    timeline = np.zeros(arrays[0].shape, dtype=np.int64)
    for array, pattern in zip(arrays, _as_patterns(patterns, len(arrays))):
        for step in pattern:
            timeline += np.roll(array, int(step) % steps, axis=1)
    return timeline


def _get_requirement(requirement: npt.ArrayLike, shape: tuple[int, int]) -> np.ndarray:
    """Gets the requirement at each point and step, as integers."""
    try:
        values = np.broadcast_to(np.asarray(requirement), shape)
    except ValueError as error:
        raise ValueError(
            f"the requirement does not broadcast to {shape[0]} points by "
            f"{shape[1]} steps"
        ) from error
    if np.any(values < 0) or np.any(values != np.round(values)):
        raise ValueError("the requirement must be non-negative integers")
    return values.astype(np.int64)


def _design_symmetric(
    profile: np.ndarray, rows: np.ndarray, columns: np.ndarray, values: np.ndarray
) -> ConstellationPattern:
    """Designs the quasi-symmetric pattern of the fewest satellites (Lee et
    al., 2020, Algorithm 1)."""
    steps = profile.shape[1]
    # at least the largest requirement (a satellite counts once at each point
    # and step), and the total requirement of each point over the steps at
    # which a satellite sees it
    total = np.bincount(rows, weights=values, minlength=len(profile))
    seen = profile.sum(axis=1)
    needed = total[seen > 0] / seen[seen > 0]
    fewest = max(int(values.max()), int(np.ceil(needed.max() - 1e-9)))
    for count in range(fewest, steps + 1):
        spacing = steps / count
        # nearest integers (rounding halves up, as nint)
        base = np.floor(spacing * np.arange(count) + 0.5).astype(np.int64) % steps
        for first in range(int(np.floor(spacing + 0.5))):
            pattern = (base + first) % steps
            in_view = profile[
                rows[:, None], (columns[:, None] - pattern[None, :]) % steps
            ].sum(axis=1)
            if np.all(in_view >= values):
                return ConstellationPattern(
                    (tuple(int(step) for step in np.sort(pattern)),), False, None
                )
    raise ValueError("no symmetric pattern meets the requirement")


def _get_matrix(arrays: list[np.ndarray], rows: np.ndarray, columns: np.ndarray) -> Any:
    """Gets the matrix of the requirements (a point and step, in rows) met by
    the satellites of each step of each sub-constellation (in columns): those
    trailing the seed orbit by the step less a step at which it sees the
    point."""
    from scipy.sparse import coo_array  # pylint: disable=import-outside-toplevel

    steps = arrays[0].shape[1]
    matrix_rows, matrix_columns = [], []
    for index, array in enumerate(arrays):
        for point in np.unique(rows):
            selected = np.flatnonzero(rows == point)
            access = np.flatnonzero(array[point])
            matrix_rows.append(np.repeat(selected, len(access)))
            matrix_columns.append(
                (
                    (columns[selected][:, None] - access[None, :]) % steps
                    + index * steps
                ).reshape(-1)
            )
    return coo_array(
        (
            np.ones(sum(len(r) for r in matrix_rows)),
            (np.concatenate(matrix_rows), np.concatenate(matrix_columns)),
        ),
        shape=(len(rows), len(arrays) * steps),
    ).tocsr()


def _repair(
    arrays: list[np.ndarray],
    requirement: np.ndarray,
    chosen: np.ndarray,
) -> np.ndarray:
    """Adds satellites (columns of each sub-constellation's steps) to a
    pattern until it meets the requirement, each where it meets the most
    unmet requirements (of points and steps); the counts of each step are by
    circular cross-correlation."""
    steps = arrays[0].shape[1]
    chosen = [int(column) for column in chosen]
    spectra = [np.fft.rfft(array.astype(float), axis=1) for array in arrays]
    timeline = np.zeros(requirement.shape, dtype=np.int64)
    for column in chosen:
        timeline += np.roll(arrays[column // steps], column % steps, axis=1)
    while True:
        unmet = (timeline < requirement).astype(float)
        if not unmet.any():
            return np.array(sorted(chosen), dtype=np.int64)
        unmet_spectrum = np.fft.rfft(unmet, axis=1)
        # the unmet requirements a satellite trailing by each step meets:
        # sum over points and steps n of unmet[n] access[n - step]
        gains = np.concatenate(
            [
                np.fft.irfft((unmet_spectrum * np.conj(spectrum)).sum(axis=0), n=steps)
                for spectrum in spectra
            ]
        )
        # a step holds one satellite (an unmet requirement has steps left)
        gains[chosen] = -np.inf
        column = int(np.argmax(gains))
        chosen.append(column)
        timeline += np.roll(arrays[column // steps], column % steps, axis=1)


def _design_minimum(
    arrays: list[np.ndarray],
    requirement: np.ndarray,
    time_limit: float | None,
) -> ConstellationPattern:
    """Designs the pattern of the fewest satellites (Lee et al., 2020, Eq.
    36), with HiGHS through `scipy.optimize.milp`, by constraint generation:
    the program of a subset of the requirements (rows) is solved, and the
    requirements its pattern does not meet are added, until it meets all of
    them. The program of each subset relaxes that of every requirement, so
    its bound holds for every requirement. If the time limit stops the
    solver first, the last pattern is repaired (see `_repair`)."""
    # pylint: disable-next=import-outside-toplevel
    from scipy.optimize import Bounds, LinearConstraint, milp

    steps = arrays[0].shape[1]
    rows, columns = np.nonzero(requirement)
    values = requirement[rows, columns]
    active = np.zeros(len(rows), dtype=bool)
    active[np.linspace(0, len(rows) - 1, min(_ROWS, len(rows))).astype(int)] = True
    deadline = None if time_limit is None else time.monotonic() + time_limit
    chosen = np.zeros(0, dtype=np.int64)
    # each satellite counts once at a point and step
    lower_bound = int(values.max())
    optimal = False
    while True:
        remaining = None if deadline is None else deadline - time.monotonic()
        if remaining is not None and remaining <= 0:
            break
        result = milp(
            np.ones(len(arrays) * steps),
            constraints=LinearConstraint(
                _get_matrix(arrays, rows[active], columns[active]),
                values[active],
                np.inf,
            ),
            integrality=np.ones(len(arrays) * steps),
            bounds=Bounds(0, 1),
            options={} if remaining is None else {"time_limit": remaining},
        )
        if result.status == 2:
            raise ValueError("no pattern meets the requirement")
        bound = getattr(result, "mip_dual_bound", None)
        if result.status == 0:
            lower_bound = max(lower_bound, int(round(result.fun)))
        elif bound is not None and np.isfinite(bound):
            lower_bound = max(lower_bound, int(np.ceil(bound - 1e-6)))
        if result.x is None:
            break
        chosen = np.flatnonzero(result.x > 0.5)
        patterns = [
            chosen[chosen // steps == index] % steps for index in range(len(arrays))
        ]
        timeline = compute_coverage_timeline(arrays, patterns)
        unmet = np.flatnonzero((timeline[rows, columns] < values) & ~active)
        if len(unmet) == 0:
            optimal = result.status == 0
            break
        if result.status != 0:
            break
        active[
            unmet[np.linspace(0, len(unmet) - 1, min(_ROWS, len(unmet))).astype(int)]
        ] = True
    if not optimal:
        chosen = _repair(arrays, requirement, chosen)
    patterns = tuple(
        tuple(int(step) for step in chosen[chosen // steps == index] % steps)
        for index in range(len(arrays))
    )
    return ConstellationPattern(
        patterns, optimal, len(chosen) if optimal else lower_bound
    )


def design_constellation_pattern(
    profiles: Any,
    requirement: npt.ArrayLike = 1,
    method: Literal["minimum", "symmetric"] = "minimum",
    time_limit: float | None = None,
) -> ConstellationPattern:
    """
    Designs a constellation pattern on a common repeat ground track whose
    coverage timeline (see `compute_coverage_timeline`) meets a coverage
    requirement: at least a number of satellites in view of each point at
    each step (Lee et al., 2020).

    With `method="minimum"`, the pattern has the fewest satellites of any
    (a binary integer linear program, solved with HiGHS through
    `scipy.optimize.milp`), and may combine sub-constellations. The program
    is solved by constraint generation: first with a subset of the
    requirements (of points and steps; all of them, for a small problem),
    then adding those its pattern does not meet, until it meets all of
    them, when it is optimal. If a `time_limit` stops the solver first, its
    last pattern is completed greedily (adding the satellite that meets the
    most unmet requirements, until none are), and the pattern is not proven
    optimal, but the bound proven by then is kept (`lower_bound`). With
    `method="symmetric"`,
    the pattern has the fewest satellites of any quasi-symmetric pattern
    (evenly spaced, to the nearest step) of one sub-constellation, found by
    adding satellites until one of its offsets meets the requirement.

    Args:
        profiles (Any): The access profiles (see `compute_access_profiles`)
            of the seed orbit of one sub-constellation (an array of points by
            steps, or of steps for one point), or a list (or 3-D array) of
            the arrays of points by steps of each sub-constellation (whose
            repeat cycles must be the same).
        requirement (numpy.typing.ArrayLike): The number of satellites in
            view required at each point and step, broadcast to points by
            steps: a number for every point and step, an array of steps for
            every point, or an array of points by steps.
        method (Literal["minimum", "symmetric"]): The fewest satellites of
            any pattern (the default) or of any quasi-symmetric pattern.
        time_limit (float | None): The time (seconds) after which to stop the
            solver (only with `method="minimum"`), or None (the default) for
            no limit.

    Returns:
        ConstellationPattern: the pattern
    """
    if method not in ("minimum", "symmetric"):
        raise ValueError(f"unknown method {method!r}")
    if method == "symmetric" and time_limit is not None:
        raise ValueError('a time limit is only for method="minimum"')
    arrays = _as_profiles(profiles)
    if method == "symmetric" and len(arrays) != 1:
        raise ValueError("a symmetric pattern has one sub-constellation")
    required = _get_requirement(requirement, arrays[0].shape)
    rows, columns = np.nonzero(required)
    values = required[rows, columns]
    available = sum(array.sum(axis=1) for array in arrays)[rows]
    if np.any(available < values):
        index = int(np.argmax(available < values))
        raise ValueError(
            f"no pattern meets the requirement of {values[index]} satellites "
            f"in view of point {rows[index]} at step {columns[index]}"
        )
    if len(rows) == 0:
        return ConstellationPattern(tuple(() for _ in arrays), True, 0)
    if method == "symmetric":
        return _design_symmetric(arrays[0], rows, columns, values)
    return _design_minimum(arrays, required, time_limit)
