"""
Refraction of the signals of radio occultations by an atmosphere whose
refractivity varies with height only, near each: the bending angles of rays
(by the Abel integral), and the ray between two satellites.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt

_LEVELS = np.concatenate(
    [
        np.arange(0, 20e3, 200),
        np.arange(20e3, 40e3, 250),
        np.arange(40e3, 60e3, 500),
        np.arange(60e3, 121e3, 2000),
    ]
)
"""numpy.ndarray: The heights (meters) of the levels of an atmosphere above its
lowest (beside the edges of its ducts)."""

_DUCT_LEVELS = np.arange(0, 20e3, 20)
"""numpy.ndarray: The heights (meters) above the lowest level at which to look
for ducts, beside those given."""

_DUCT_GAP = 50.0
"""The least distance (meters) between ducts: those closer are taken as one."""

_TOP_SCALE_HEIGHT = 7e3
"""The scale height (meters) of the refractivity above the highest level given."""

_BLOCK = 12_000_000
"""The number of pairs of levels (of all atmospheres) integrated at once."""

_RAY_BLOCK = 20000
"""The number of rays found at once."""


@dataclass(frozen=True)
class Atmospheres:
    """
    The refraction by the atmosphere of each occultation (a row each), by
    level from the lowest.

    Attributes:
        heights (numpy.typing.NDArray): The height (meters) of each level.
        impact_heights (numpy.typing.NDArray): The impact parameter (meters)
            of the ray whose tangent point is at each level, less the radius
            of curvature. Levels at which no ray has its tangent point (within
            or just below a duct, which traps signals) have that of the lowest
            above them.
        bending_angles (numpy.typing.NDArray): The bending angle (radians) of
            that ray.
    """

    heights: npt.NDArray
    impact_heights: npt.NDArray
    bending_angles: npt.NDArray


def _find_ducts(levels: npt.NDArray, impact: npt.NDArray) -> npt.NDArray:
    """
    Finds the layers in which no ray from above has its tangent point (a duct,
    and just below it), whose impact parameters (`impact`, at increasing
    `levels`) are more than that of a level above: the heights of the bottom
    and top of each (shape (ducts, 2)).
    """
    least = np.minimum.accumulate(impact[::-1])[::-1]
    edges = np.flatnonzero(np.diff(np.r_[False, impact > least, False]))
    # (the highest level is never within a duct)
    first, top = edges[::2], edges[1::2]
    if len(top) == 0:
        return np.empty((0, 2))
    below = np.maximum(first - 1, 0)
    rise = np.where(first > 0, impact[first] - impact[below], 1)
    share = np.where(first > 0, (least[first] - impact[below]) / rise, 0)
    bottoms = levels[below] + share * (levels[first] - levels[below])
    tops = levels[top]
    apart = bottoms[1:] - tops[:-1] > _DUCT_GAP
    return np.column_stack([bottoms[np.r_[True, apart]], tops[np.r_[apart, True]]])


def _interpolate_refractivity(
    heights: npt.NDArray, refractivity: npt.NDArray, radius: float
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Interpolates a profile of refractivity to the levels of an atmosphere, as
    exponential in height between those given, and above them. The levels
    include the edges of its ducts, however thin. Gives the levels, the
    refractivity at each, and whether it is within a duct (below its top).
    """
    known = np.isfinite(heights) & np.isfinite(refractivity) & (refractivity > 0)
    if not known.any():
        unknown = np.full(len(_LEVELS), np.nan)
        return unknown, unknown, np.zeros(len(_LEVELS), dtype=bool)
    order = np.argsort(heights[known], kind="stable")
    given, logs = heights[known][order], np.log(refractivity[known][order])

    def interpolate(levels: npt.NDArray) -> npt.NDArray:
        above = np.maximum(levels - given[-1], 0)
        return np.exp(np.interp(levels, given, logs) - above / _TOP_SCALE_HEIGHT)

    levels = given[0] + _LEVELS
    fine = np.unique(np.concatenate([given, levels, given[0] + _DUCT_LEVELS]))
    ducts = _find_ducts(fine, (radius + fine) * (1 + 1e-6 * interpolate(fine)))
    levels = np.unique(np.concatenate([levels, ducts.ravel()]))
    trapped = np.zeros(len(levels), dtype=bool)
    if len(ducts):
        duct = np.searchsorted(ducts[:, 0], levels, side="right") - 1
        trapped = (duct >= 0) & (levels < ducts[duct, 1])
    return levels, interpolate(levels), trapped


def _integrate_bending_angles(impact: npt.NDArray, logs: npt.NDArray) -> npt.NDArray:
    """
    Integrates the bending angle (radians) of the ray whose impact parameter is
    that of each level (`impact`, shape (atmospheres, levels), which does not
    decrease), by the logarithm of the refractive index at each (`logs`), whose
    gradient by the impact parameter is constant between levels.
    """
    ratios = np.maximum(impact[:, None, :] / impact[:, :, None], 1)
    angles = np.arccosh(ratios)
    steps, changes = np.diff(impact, axis=1), np.diff(logs, axis=1)
    # between levels of the same impact parameter (of a duct), the ray crosses
    # all of the change at one angle
    level = steps < 1e-3
    with np.errstate(divide="ignore", invalid="ignore"):
        gradients = np.where(level, 0, changes / steps)
        at_once = np.where(
            level[:, None, :] & (ratios[:, :, :-1] > 1),
            changes[:, None, :]
            / (impact[:, :, None] * np.sqrt(ratios[:, :, :-1] ** 2 - 1)),
            0,
        )
    # (only the levels above that of the ray contribute, as the angles are zero
    # below it)
    total = np.einsum("aij,aj->ai", np.diff(angles, axis=2), gradients)
    return -2 * impact * (total + at_once.sum(axis=2))


def get_atmospheres(
    heights: npt.NDArray, refractivity: npt.NDArray, radii: npt.NDArray
) -> Atmospheres:
    """
    Gets the refraction by profiles of refractivity.

    Args:
        heights (numpy.typing.NDArray): The heights (meters) of the levels of
            each profile (shape (profiles, levels), in any order).
        refractivity (numpy.typing.NDArray): The refractivity (N-units) at
            each. Those that are not known (`NaN`, as below the ground) or
            not positive are left out.
        radii (numpy.typing.NDArray): The radius of curvature (meters) of the
            Earth for each.

    Returns:
        Atmospheres: The refraction (`NaN` for a profile without levels).
    """
    profiles = [
        _interpolate_refractivity(*profile)
        for profile in zip(heights, refractivity, radii)
    ]
    # (the highest level repeats, to as many as of the atmosphere with the most)
    count = max(len(profile[0]) for profile in profiles)
    levels, values, trapped = (
        np.stack([np.pad(row, (0, count - len(row)), mode="edge") for row in rows])
        for rows in zip(*profiles)
    )
    logs = np.log1p(1e-6 * values)
    impact = (radii[:, None] + levels) * (1 + 1e-6 * values)
    # a signal from above cannot reach a level whose impact parameter is more
    # than that of one above it
    impact = np.where(trapped, np.inf, impact)
    impact = np.minimum.accumulate(impact[:, ::-1], axis=1)[:, ::-1]
    block = max(_BLOCK // count**2, 1)
    bending = np.concatenate(
        [
            _integrate_bending_angles(impact[i : i + block], logs[i : i + block])
            for i in range(0, len(impact), block)
        ]
    )
    return Atmospheres(levels, impact - radii[:, None], bending)


@dataclass(frozen=True)
class Rays:
    """
    The rays between pairs of satellites, relative to the center of curvature
    of the Earth at each. Those that the Earth blocks are `NaN`.

    Attributes:
        impact_parameters (numpy.typing.NDArray): The impact parameters (meters).
        bending_angles (numpy.typing.NDArray): The bending angles (radians).
        heights (numpy.typing.NDArray): The heights (meters) of the tangent
            points.
        angles (numpy.typing.NDArray): The angles (radians) from the direction
            of the receiver to the tangent points, toward the transmitters.
    """

    impact_parameters: npt.NDArray
    bending_angles: npt.NDArray
    heights: npt.NDArray
    angles: npt.NDArray


def find_rays(
    atmospheres: Atmospheres,
    owners: npt.NDArray,
    radii: npt.NDArray,
    receivers: npt.NDArray,
    transmitters: npt.NDArray,
    angles: npt.NDArray,
) -> Rays:
    """
    Finds the ray between each pair of satellites: that whose bending angle
    makes up for the angle between them beyond that of the straight lines of
    its impact parameter. Of several (as below a sharp change of refractivity),
    it is the highest.

    Args:
        atmospheres (Atmospheres): The atmospheres.
        owners (numpy.typing.NDArray): The atmosphere (its row) of each pair.
        radii (numpy.typing.NDArray): The radius of curvature (meters) of the
            Earth at each pair.
        receivers (numpy.typing.NDArray): The distance (meters) of the receiver
            of each from the center of curvature.
        transmitters (numpy.typing.NDArray): That of the transmitter.
        angles (numpy.typing.NDArray): The angle (radians) between them, from
            the center.

    Returns:
        Rays: The rays.
    """
    found = np.full((4, len(owners)), np.nan)
    for start in range(0, len(owners), _RAY_BLOCK):
        rows = slice(start, start + _RAY_BLOCK)
        found[:, rows] = _find_rays(
            atmospheres,
            owners[rows],
            radii[rows],
            np.stack([receivers[rows], transmitters[rows]]),
            angles[rows],
        )
    return Rays(*found)


def _get_line_angles(impact: npt.NDArray, distances: npt.NDArray) -> npt.NDArray:
    """
    Gets the angle (radians) from the closest point of a line, with an impact
    parameter, to a point on it at a distance (from the center).
    """
    return np.arccos(np.minimum(impact / distances, 1))


def _find_rays(
    atmospheres: Atmospheres,
    owners: npt.NDArray,
    radii: npt.NDArray,
    distances: npt.NDArray,
    angles: npt.NDArray,
) -> npt.NDArray:
    """
    Finds rays (see `find_rays`): the impact parameter, bending angle, height,
    and angle from the receiver of each.
    """
    impact = radii[:, None] + atmospheres.impact_heights[owners]
    bending = atmospheres.bending_angles[owners]
    # the angle by which the satellites are beyond the ends of the ray at each
    # level, which is positive if the ray between them is lower
    beyond = angles[:, None] - bending
    for distance in distances:
        beyond -= _get_line_angles(impact, distance[:, None])
    # the highest level that is not above the ray
    reached = beyond <= 0
    lower = reached.shape[1] - 1 - np.argmax(reached[:, ::-1], axis=1)
    rows = np.arange(len(owners))
    upper = np.minimum(lower + 1, reached.shape[1] - 1)
    low, high = beyond[rows, lower], beyond[rows, upper]
    share = np.where(high > low, -low / np.where(high > low, high - low, 1), 0)

    def between(values: npt.NDArray) -> npt.NDArray:
        return values[rows, lower] + share * (values[rows, upper] - values[rows, lower])

    impact_parameter, angle = between(impact), between(bending)
    height = between(atmospheres.heights[owners])
    # above every level (where nothing bends it), the ray is the straight line
    straight = reached[:, -1]
    line = (
        distances[0]
        * distances[1]
        * np.sin(angles)
        / np.sqrt(
            distances[0] ** 2
            + distances[1] ** 2
            - 2 * distances[0] * distances[1] * np.cos(angles)
        )
    )
    impact_parameter = np.where(straight, line, impact_parameter)
    height = np.where(straight, line - radii, height)
    result = np.stack(
        [
            impact_parameter,
            angle,
            height,
            _get_line_angles(impact_parameter, distances[0]) + angle / 2,
        ]
    )
    result[:, ~reached.any(axis=1)] = np.nan
    return result
