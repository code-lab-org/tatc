"""
Ground-based radar utility functions.

Heights in this module may use any vertical reference (e.g. mean sea
level or the WGS 84 ellipsoid), as long as station, target, and terrain
heights all use the same one: the geometry depends only on height
differences. Elsewhere, TAT-C's heights are above the WGS 84 ellipsoid (see
`tatc.schemas.RadarStation.get_altitude`, and
`tatc.utils.compute_geoid_height` to convert heights above mean sea
level).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np
import numpy.typing as npt
from shapely import make_valid
from shapely.geometry import MultiPolygon, Polygon

from .. import constants
from ._arrays import broadcast_floats
from .._core.geometry import WGS84_GEOD
from ._polygons import convert_collection_to_polygon, split_polygon
from .geometry import project_polygon_to_elevation

_EFFECTIVE_RADIUS = (
    constants.EFFECTIVE_EARTH_RADIUS_FACTOR * constants.EARTH_MEAN_RADIUS
)
"""The effective radius (meters) of the Earth of the refraction approximation."""

_CIRCLE_POINTS = 64
"""The number of points around a circle of ground range."""


@broadcast_floats
def compute_radar_beam_height(
    slant_range: float | np.ndarray,
    elevation_angle: float | np.ndarray,
    station_height: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of the radar beam height at a
    specified slant range along a beam at a specified elevation angle,
    using the standard-atmosphere "4/3 Earth radius" refraction
    approximation (a spherical Earth with an effective radius scaled by
    `constants.EFFECTIVE_EARTH_RADIUS_FACTOR`).

    Args:
        slant_range (float | numpy.ndarray): Slant range (meters) along the radar beam.
        elevation_angle (float | numpy.ndarray): Radar beam elevation angle (degrees)
            above local horizontal.
        station_height (float | numpy.ndarray): Radar antenna height (meters).

    Returns:
        float | numpy.ndarray: The beam height (meters), in the same vertical reference
            as `station_height`.
    """
    theta = np.radians(elevation_angle)
    return (
        np.sqrt(
            slant_range**2
            + _EFFECTIVE_RADIUS**2
            + 2 * slant_range * _EFFECTIVE_RADIUS * np.sin(theta)
        )
        - _EFFECTIVE_RADIUS
        + station_height
    )


@broadcast_floats
def compute_radar_ground_range(
    slant_range: float | np.ndarray,
    elevation_angle: float | np.ndarray,
    station_height: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of the ground (surface) range to the point reached by
    a specified slant range along a radar beam at a specified elevation
    angle, using the standard-atmosphere "4/3 Earth radius" refraction
    approximation.

    Args:
        slant_range (float | numpy.ndarray): Slant range (meters) along the radar beam.
        elevation_angle (float | numpy.ndarray): Radar beam elevation angle (degrees)
            above local horizontal.
        station_height (float | numpy.ndarray): Radar antenna height (meters).

    Returns:
        float | numpy.ndarray: The ground range (meters), measured along the Earth's
            surface from the station, to the point reached by `slant_range`.
    """
    theta = np.radians(elevation_angle)
    height = compute_radar_beam_height(slant_range, elevation_angle, station_height)
    sin_arg = (
        slant_range * np.cos(theta) / (_EFFECTIVE_RADIUS + height - station_height)
    )
    # guard against floating-point overshoot past 1 (mathematically sin_arg <= 1)
    sin_arg = np.minimum(sin_arg, 1.0)
    return _EFFECTIVE_RADIUS * np.arcsin(sin_arg)


@broadcast_floats
def compute_radar_slant_range(
    elevation_angle: float | np.ndarray,
    target_height: float | np.ndarray,
    station_height: float | np.ndarray = 0,
) -> float | np.ndarray:
    """
    Fast computation of the slant range at which a radar beam at a
    specified elevation angle reaches a specified target height, using the
    standard-atmosphere "4/3 Earth radius" refraction approximation. This
    is the inverse of `compute_radar_beam_height`.

    Args:
        elevation_angle (float | numpy.ndarray): Radar beam elevation angle (degrees)
            above local horizontal.
        target_height (float | numpy.ndarray): Target height (meters), in the same
            vertical reference as `station_height`.
        station_height (float | numpy.ndarray): Radar antenna height (meters).

    Returns:
        float | numpy.ndarray: The slant range (meters) at which the beam reaches
            `target_height`, or `numpy.nan` if there is no real, non-negative solution.
            A beam departing at or above local horizontal (`elevation_angle >= 0`) only
            climbs with increasing range under this model, so `target_height <
            station_height` always yields `numpy.nan`; `target_height == station_height`
            yields `0`. A beam departing below local horizontal (`elevation_angle < 0`)
            first descends and then climbs, so it can cross a height twice; this returns
            the farther (climbing) crossing.
    """
    theta = np.radians(elevation_angle)
    height = target_height - station_height
    # (R + h)^2 - (R cos(theta))^2, expanded so as not to cancel: a target at
    # the station's height has a slant range of exactly 0 or -2 R sin(theta)
    discriminant = (
        height * (height + 2 * _EFFECTIVE_RADIUS)
        + (_EFFECTIVE_RADIUS * np.sin(theta)) ** 2
    )
    slant_range = -_EFFECTIVE_RADIUS * np.sin(theta) + np.sqrt(
        np.maximum(discriminant, 0.0)
    )
    # no solution for a negative discriminant, nor for a mathematically real
    # but non-physical (negative range) root, which can arise for
    # target_height < station_height; otherwise, clamp away floating-point
    # noise (e.g. near elevation_angle = 90) that can otherwise leave an
    # exact-zero solution slightly negative
    return np.where(
        (discriminant < 0) | (slant_range < -1e-6),
        np.nan,
        np.maximum(slant_range, 0.0),
    )


def compute_radar_ground_range_bounds(
    min_elevation_angle: float,
    max_elevation_angle: float,
    max_range: float,
    target_elevation: float,
    station_elevation: float = 0,
) -> tuple[float, float] | None:
    """
    Computes the ground-range annulus (meters) within which a ground-based
    radar can detect a target at a specified elevation, using the
    standard-atmosphere "4/3 Earth radius" refraction approximation.

    The inner bound is the ground range at which the highest scanned
    elevation angle first reaches `target_elevation` (closer in, no
    scanned angle has climbed that high -- an overhead "cone of
    silence"). The outer bound is the ground range at which the lowest
    scanned elevation angle reaches `target_elevation`, capped by
    `max_range`: if the lowest tilt reaches `target_elevation` within
    `max_range`, the beam has overshot the target height before running
    out of range.

    A target at or below `station_elevation` is observable only if the
    lowest elevation angle is below local horizontal: such a beam first
    descends and then climbs, so it passes below the target between its
    descending and climbing crossings of `target_elevation`, which become
    the inner and outer bounds (higher beams, assumed at or above local
    horizontal, always pass above the target). Otherwise, every beam
    stays above the antenna and the target is not observable.

    Args:
        min_elevation_angle (float): Lowest scanned elevation angle (degrees).
        max_elevation_angle (float): Highest scanned elevation angle (degrees).
        max_range (float): Maximum unambiguous slant range (meters).
        target_elevation (float): Target height (meters), in the same
            vertical reference as `station_elevation`.
        station_elevation (float): Radar antenna height (meters).

    Returns:
        tuple[float, float] | None: The `(inner_ground_range,
        outer_ground_range)` bounds (meters), or `None` if there is no
        ground range at which the target is observable (including the
        degenerate case `min_elevation_angle == max_elevation_angle`).
    """
    if target_elevation <= station_elevation:
        if min_elevation_angle >= 0:
            return None
        outer_slant_range = compute_radar_slant_range(
            min_elevation_angle, target_elevation, station_elevation
        )
        if np.isnan(outer_slant_range):
            # the lowest beam never descends as low as the target
            return None
        # the descending and climbing crossings are symmetric about the
        # beam's lowest point, at a slant range of -R sin(theta)
        inner_slant_range = max(
            -2 * _EFFECTIVE_RADIUS * np.sin(np.radians(min_elevation_angle))
            - outer_slant_range,
            0.0,
        )
        if inner_slant_range >= max_range:
            return None
        inner_ground_range = compute_radar_ground_range(
            inner_slant_range, min_elevation_angle, station_elevation
        )
        outer_ground_range = compute_radar_ground_range(
            min(outer_slant_range, max_range), min_elevation_angle, station_elevation
        )
        if inner_ground_range >= outer_ground_range:
            return None
        return (inner_ground_range, outer_ground_range)
    inner_slant_range = compute_radar_slant_range(
        max_elevation_angle, target_elevation, station_elevation
    )
    if np.isnan(inner_slant_range):
        # not expected for target_elevation > station_elevation; defensive fallback
        inner_ground_range = 0.0
    else:
        inner_ground_range = compute_radar_ground_range(
            inner_slant_range, max_elevation_angle, station_elevation
        )
    outer_slant_range = compute_radar_slant_range(
        min_elevation_angle, target_elevation, station_elevation
    )
    if np.isnan(outer_slant_range):
        # not expected for target_elevation > station_elevation; defensive fallback
        return None
    outer_slant_range = min(outer_slant_range, max_range)
    outer_ground_range = compute_radar_ground_range(
        outer_slant_range, min_elevation_angle, station_elevation
    )
    if inner_ground_range >= outer_ground_range:
        return None
    return (inner_ground_range, outer_ground_range)


@broadcast_floats
def compute_terrain_elevation_angle(
    ground_distance: float | np.ndarray,
    terrain_elevation: float | np.ndarray,
    station_elevation: float | np.ndarray = 0,
    effective_earth_radius_factor: (
        float | np.ndarray
    ) = constants.EFFECTIVE_EARTH_RADIUS_FACTOR,
) -> float | np.ndarray:
    """
    Fast computation of the curvature-corrected elevation angle, as seen
    from a ground-based station, to a terrain point at a specified ground
    distance and elevation. Uses the standard-atmosphere "4/3 Earth
    radius" refraction approximation (the same effective-Earth-radius
    model used elsewhere in this module) to account for both the Earth's
    curvature and atmospheric refraction bending the line of sight: this
    is the small-angle "curvature drop" correction standard to radio/radar
    line-of-sight terrain analysis, distinct from (and simpler than) the
    exact beam-height geometry used by `compute_radar_beam_height`, since
    here the target (a terrain point) is given directly by its ground
    distance and elevation, not by a slant range and elevation angle.

    Args:
        ground_distance (float | numpy.ndarray): Ground (surface) distance (meters) to
            the terrain point.
        terrain_elevation (float | numpy.ndarray): Elevation (meters) of the terrain
            point, in the same vertical reference as `station_elevation`.
        station_elevation (float | numpy.ndarray): Elevation (meters) of the station
            (antenna).
        effective_earth_radius_factor (float | numpy.ndarray): The ratio of the
            effective Earth radius to the mean Earth radius, accounting for refraction:
            4/3 for radio waves in a standard atmosphere (the default), or 1 for
            straight lines of sight (without refraction).

    Returns:
        float | numpy.ndarray: The elevation angle (degrees) to the terrain point, as
            seen from the station; positive above local horizontal, negative below.
    """
    effective_radius = effective_earth_radius_factor * constants.EARTH_MEAN_RADIUS
    curvature_drop = ground_distance**2 / (2 * effective_radius)
    return np.degrees(
        np.arctan2(
            (terrain_elevation - station_elevation) - curvature_drop, ground_distance
        )
    )


def compute_radar_footprint(
    longitude: float,
    latitude: float,
    inner_ground_range: float,
    outer_ground_range: float,
    elevation: float = 0,
) -> Polygon | MultiPolygon:
    """
    Builds a ground-based radar coverage footprint (a disk, or an annulus
    if `inner_ground_range` is positive) centered on the specified
    longitude/latitude, bounded by the points at the ground ranges from it
    (geodesics on the WGS 84 ellipsoid) at evenly spaced azimuths.

    Args:
        longitude (float): Longitude (degrees) of the radar station.
        latitude (float): Latitude (degrees) of the radar station.
        inner_ground_range (float): The inner ground range (meters) of the
            footprint annulus; `0` for a full disk.
        outer_ground_range (float): The outer ground range (meters) of the
            footprint.
        elevation (float): The elevation (meters) at which to project the footprint.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The radar footprint.
    """
    azimuths = _get_circle_azimuths()
    return compute_radar_footprint_profile(
        longitude,
        latitude,
        azimuths,
        np.full(len(azimuths), outer_ground_range),
        inner_ground_range,
        elevation,
    )


def _get_circle_azimuths() -> npt.NDArray:
    """
    Gets the azimuths (degrees) of the points around a circle.
    """
    return np.linspace(0, 360, _CIRCLE_POINTS, endpoint=False)


def _profile_polygon(
    longitude: float,
    latitude: float,
    azimuths: npt.ArrayLike,
    ground_ranges: npt.ArrayLike,
) -> Polygon | MultiPolygon:
    """
    Builds a polygon through the points at sampled ground ranges (or a uniform
    one) along sampled azimuths from a center point, split along the
    anti-meridian and poles (see `split_polygon`), and without the
    self-intersections that can arise from zero-width (e.g. fully blocked)
    azimuth samples.
    """
    azimuths, ground_ranges = np.broadcast_arrays(
        np.asarray(azimuths, dtype=float), np.asarray(ground_ranges, dtype=float)
    )
    longitudes, latitudes, _ = WGS84_GEOD.fwd(
        np.full(azimuths.shape, longitude),
        np.full(azimuths.shape, latitude),
        azimuths,
        ground_ranges,
    )
    # the longitudes within half a turn of the center's, so that the ring is
    # continuous across the anti-meridian
    unwrapped = longitudes + 360 * np.round((longitude - longitudes) / 360)
    steps = np.diff(np.append(unwrapped, unwrapped[0]))
    if np.abs(np.sum((steps + 180) % 360 - 180)) > 180:
        # unless it encircles a pole, a full turn that split_polygon closes
        # over the pole (before which it is not a valid polygon)
        return split_polygon(Polygon(np.column_stack([longitudes, latitudes])))
    polygon = Polygon(np.column_stack([unwrapped, latitudes]))
    if not polygon.is_valid:
        polygon = convert_collection_to_polygon(make_valid(polygon))
    return split_polygon(polygon)


def compute_radar_footprint_profile(
    longitude: float,
    latitude: float,
    azimuths: Iterable[float],
    outer_ground_ranges: Iterable[float],
    inner_ground_range: float | Iterable[float],
    elevation: float = 0,
) -> Polygon | MultiPolygon:
    """
    Builds an azimuthally irregular ground-based radar coverage footprint
    from a sampled outer-boundary profile (e.g. reflecting per-azimuth
    terrain blockage), optionally subtracting an inner hole: either a
    uniform circle (e.g. the overhead "cone of silence" for a target above
    the antenna, governed by the antenna's maximum scan elevation angle
    rather than terrain) or a sampled inner-boundary profile (e.g. for a
    target below the antenna, where the inner bound depends on the lowest
    usable elevation angle and therefore on terrain). The footprint is split
    along the anti-meridian and poles (see `split_polygon`).

    Args:
        longitude (float): Longitude (degrees) of the radar station.
        latitude (float): Latitude (degrees) of the radar station.
        azimuths (Iterable[float]): Azimuth samples (degrees, clockwise
            from north), in increasing order, spanning one full revolution.
        outer_ground_ranges (Iterable[float]): The outer ground range
            (meters) of the footprint at each corresponding azimuth.
        inner_ground_range (float | Iterable[float]): The inner ground
            range (meters) of the footprint annulus, either uniform (`0`
            for no hole) or at each corresponding azimuth.
        elevation (float): The elevation (meters) at which to project the footprint.

    Returns:
        shapely.geometry.Polygon | shapely.geometry.MultiPolygon: The radar footprint.
    """
    azimuths = np.array(list(azimuths), dtype=float)
    footprint = _profile_polygon(
        longitude, latitude, azimuths, list(outer_ground_ranges)
    )
    if isinstance(inner_ground_range, Iterable) and not isinstance(
        inner_ground_range, np.ndarray
    ):
        # (materializes an iterator, whose own dimensions are none)
        inner_ground_range = list(inner_ground_range)
    if np.ndim(inner_ground_range) == 0:
        inner_ground_range = float(inner_ground_range)
        if inner_ground_range > 0:
            inner = _profile_polygon(
                longitude, latitude, _get_circle_azimuths(), inner_ground_range
            )
            footprint = footprint.difference(inner)
    else:
        inner = _profile_polygon(
            longitude, latitude, azimuths, list(inner_ground_range)
        )
        footprint = footprint.difference(inner)
    return project_polygon_to_elevation(split_polygon(footprint), elevation)
