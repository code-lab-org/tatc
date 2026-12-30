"""
Methods to trace the refracted signals of radio occultations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from datetime import timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import pandas as pd
import shapely
from skyfield.timelib import Time

from .._core.ellipsoid import (
    compute_tangent_point,
    geodetic_to_rectangular,
    itrs_rotation,
    rectangular_to_geodetic,
)
from .._core.time import index_time, to_time_from_offsets
from .._core.warnings import warn
from ..schemas import Satellite
from ..schemas.air._paths import get_radius_of_curvature
from ..utils.refraction import (
    REFERENCE_REFRACTIVITY,
    REFERENCE_REFRACTIVITY_SCALE_HEIGHT,
)
from ._fields import get_dimension, get_grid
from ._frames import BOOL, FLOAT, OBJECT, STRING, TIME, build_empty_frame
from ._inputs import check_satellites
from ._refraction import Atmospheres, Rays, find_rays, get_atmospheres
from .field_sampling import _describe_units, _get_meters, sample_profiles

_PROFILE_HEIGHT = 5e3
"""The height (meters) of the ray (through the reference atmosphere) at which the
profile of each occultation is sampled from a field: where most of the bending by
water vapor is."""

_PROFILE_STEP = timedelta(seconds=1)
"""The time between the rays of which that is the nearest: not that between the
rays given, so that they do not change the profile."""

_MAX_MISMATCH = 1e3
"""The greatest difference (meters) between the straight lines of occultations and
of the satellites given for them."""


class _Lines:
    """
    The straight lines between the satellites of occultations at times, and
    the center of curvature of the Earth below each: of the ellipsoid at its
    tangent point, in its azimuth.

    Args:
        receivers (numpy.typing.NDArray): The positions of the receivers
            (meters, Earth-fixed, shape (3, lines)).
        transmitters (numpy.typing.NDArray): Those of the transmitters.
    """

    def __init__(self, receivers: npt.NDArray, transmitters: npt.NDArray):
        longitude, latitude, self.heights = rectangular_to_geodetic(
            compute_tangent_point(receivers, transmitters - receivers)
        )
        self.places = longitude, latitude
        up = self._get_axes(longitude, latitude)[2]
        self.radii = get_radius_of_curvature(
            latitude, self._get_azimuths(longitude, latitude, transmitters - receivers)
        )
        ground = np.array(
            geodetic_to_rectangular(longitude, latitude, np.zeros(len(latitude)))
        )
        self.centers = ground - self.radii * up
        first, last = receivers - self.centers, transmitters - self.centers
        self.distances = np.linalg.norm([first, last], axis=1)
        first, last = first / self.distances[0], last / self.distances[1]
        self.angles = np.arctan2(
            np.linalg.norm(np.cross(first, last, axis=0), axis=0),
            np.sum(first * last, axis=0),
        )
        self.toward_receiver = first
        across = last - np.sum(first * last, axis=0) * first
        self.across = across / np.linalg.norm(across, axis=0)

    @staticmethod
    def _get_axes(longitude: npt.NDArray, latitude: npt.NDArray) -> npt.NDArray:
        """Gets the directions east, north, and up at points (shape (3, 3, points))."""
        lon, lat = np.radians(longitude), np.radians(latitude)
        return np.array(
            [
                [-np.sin(lon), np.cos(lon), np.zeros(len(lon))],
                [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)],
                [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)],
            ]
        )

    @classmethod
    def _get_azimuths(
        cls, longitude: npt.NDArray, latitude: npt.NDArray, direction: npt.NDArray
    ) -> npt.NDArray:
        """Gets the azimuths (degrees) of directions at points."""
        east, north, _ = cls._get_axes(longitude, latitude)
        return np.mod(
            np.degrees(
                np.arctan2(
                    np.sum(direction * east, axis=0), np.sum(direction * north, axis=0)
                )
            ),
            360,
        )

    def find_rays(self, atmospheres: Atmospheres, owners: npt.NDArray) -> Rays:
        """Finds the ray of each line through its atmosphere (see `find_rays`)."""
        return find_rays(
            atmospheres,
            owners,
            self.radii,
            self.distances[0],
            self.distances[1],
            self.angles,
        )

    def locate(self, rays: Rays) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
        """
        Locates the tangent points of rays: their longitudes, latitudes, and
        the azimuths of the rays there, toward the transmitters (degrees).
        """
        points = self.centers + (self.radii + rays.heights) * (
            np.cos(rays.angles) * self.toward_receiver
            + np.sin(rays.angles) * self.across
        )
        longitude, latitude, _ = rectangular_to_geodetic(points)
        return (
            longitude,
            latitude,
            self._get_azimuths(longitude, latitude, self.across),
        )


def _get_positions(
    names: npt.NDArray, satellites: dict[str, Satellite], t: Time
) -> npt.NDArray:
    """
    Gets the positions (meters, Earth-fixed, shape (3, times)) at times of the
    satellites named for each.
    """
    positions = np.empty((3, len(names)))
    for name in dict.fromkeys(names):
        rows = np.flatnonzero(names == name)
        positions[:, rows] = satellites[name].get_track(index_time(t, rows)).position.m
    return np.einsum("ij...,j...->i...", itrs_rotation(t), positions)


def _get_named(
    satellites: Satellite | list[Satellite], names: pd.Series, role: str
) -> dict[str, Satellite]:
    """Gets the satellites, by name, of the names in a column of occultations."""
    found = {s.name: s for s in check_satellites(satellites, role)}
    missing = sorted(set(names) - set(found))
    if missing:
        raise ValueError(f"the {role} do not include {missing[:5]} of the occultations")
    return found


def _sample_times(
    occultations: gpd.GeoDataFrame, time_step: timedelta
) -> tuple[npt.NDArray, pd.Series]:
    """
    Samples occultations at most a time step apart, from start to end: the row
    of the occultation of each sample, and its time.
    """
    starts, ends = (
        pd.to_datetime(occultations[column], utc=True) for column in ("start", "end")
    )
    durations = (ends - starts).dt.total_seconds().to_numpy()
    counts = np.ceil(durations / time_step.total_seconds() - 1e-9).astype(int) + 1
    counts = np.maximum(counts, 1)
    owners = np.repeat(np.arange(len(counts)), counts)
    steps = np.arange(len(owners)) - np.repeat(np.cumsum(counts) - counts, counts)
    seconds = steps * (durations / np.maximum(counts - 1, 1))[owners]
    return owners, starts.iloc[owners].reset_index(drop=True) + pd.to_timedelta(
        np.round(seconds * 1e6), unit="us"
    )


def _get_lines(
    occultations: gpd.GeoDataFrame,
    receivers: dict[str, Satellite],
    transmitters: dict[str, Satellite],
    time_step: timedelta,
) -> tuple[npt.NDArray, pd.Series, _Lines]:
    """
    Gets the straight lines of occultations at most a time step apart: the row
    of the occultation of each, its time, and the lines.
    """
    owners, times = _sample_times(occultations, time_step)
    reference = times.min()
    t = to_time_from_offsets(
        reference.to_pydatetime(), (times - reference).dt.total_seconds().to_numpy()
    )
    lines = _Lines(
        *(
            _get_positions(occultations[role].to_numpy()[owners], satellites, t)
            for role, satellites in (
                ("receiver", receivers),
                ("transmitter", transmitters),
            )
        )
    )
    return owners, times, lines


def _check_lines(
    occultations: gpd.GeoDataFrame, owners: npt.NDArray, lines: _Lines
) -> None:
    """
    Checks that the straight lines between satellites are those of the
    occultations, as each starts.
    """
    geometry = occultations.geometry.to_numpy()
    first = np.searchsorted(owners, np.arange(len(occultations)))
    given = shapely.get_z(shapely.get_geometry(geometry, 0))
    wrong = np.abs(lines.heights[first] - given) > _MAX_MISMATCH
    if wrong.any():
        row = occultations.iloc[int(np.argmax(wrong))]
        raise ValueError(
            f"the orbits of {row['receiver']!r} and {row['transmitter']!r} do not "
            "give the occultations: give the satellites with which they were "
            "collected"
        )


def _get_heights(field: Any, dimensions: Mapping[str, str]) -> Any:
    """
    Gets the vertical coordinate of a field, as the heights of its levels.
    Raises a `ValueError` if it has none, and warns if it has no units.
    """
    time_dim = get_dimension(field, ["time"], dimensions.get("time"))
    grid = get_grid(field, dimensions, time_dim)
    vertical = [dim for dim in field.dims if dim != time_dim and dim not in grid.dims]
    if len(vertical) != 1:
        raise ValueError("the refractivity needs a vertical dimension")
    if vertical[0] not in field.coords:
        raise ValueError(
            f"the vertical dimension {vertical[0]!r} of the refractivity has no "
            "coordinate: give the heights of its levels (meters) as `heights`, such "
            "as the geopotential height"
        )
    levels = field[vertical[0]]
    if not levels.attrs.get("units") and _get_meters(levels) is not None:
        warn(
            f"the vertical coordinate {vertical[0]!r} of the refractivity has no "
            "units, and is taken as heights in meters: give its attribute `units`, "
            "or the heights of its levels as `heights`"
        )
    return levels


def _sample_refractivity(
    refractivity: Any,
    heights: Any,
    points: gpd.GeoDataFrame,
    method: str,
    dimensions: Mapping[str, str],
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Samples the profile of refractivity at each point and time: the heights
    and refractivity (shape (points, levels)) of its levels.
    """
    if heights is None:
        heights = _get_heights(refractivity, dimensions)
    if _get_meters(heights) is None:
        raise ValueError(
            f"{_describe_units(heights)} does not give the heights of the levels of "
            "the refractivity: give them (meters) as `heights`, such as the "
            "geopotential height"
        )
    samples = sample_profiles(
        points,
        refractivity,
        name="refractivity",
        heights=heights,
        method=method,
        dimensions=dimensions,
        at="levels",
    )
    shape = (len(points), -1)
    return tuple(
        samples[name].to_numpy(dtype=float).reshape(shape)
        for name in ("height", "refractivity")
    )


def _get_places(
    owners: npt.NDArray, times: pd.Series, lines: _Lines, rays: Rays
) -> gpd.GeoDataFrame:
    """
    Gets the time and place at which to sample the profile of each occultation:
    those of its ray nearest a height, or, without a ray, of its highest line.
    """
    passed = np.isfinite(rays.heights)
    distance = np.abs(rays.heights - _PROFILE_HEIGHT)
    order = np.lexsort((np.where(passed, distance, 1e9 - lines.heights), owners))
    first = order[np.searchsorted(owners, np.arange(owners[-1] + 1))]
    longitude, latitude = (
        np.where(passed, of_ray, of_line)[first]
        for of_ray, of_line in zip(lines.locate(rays), lines.places)
    )
    return gpd.GeoDataFrame(
        {"time": times.iloc[first].reset_index(drop=True)},
        geometry=shapely.points(longitude, latitude),
        crs="EPSG:4326",
    )


_RAY_COLUMNS = (
    "height",
    "straight_height",
    "impact_parameter",
    "radius_of_curvature",
    "bending_angle",
    "tp_tx_azimuth",
)
"""The columns of numbers of rays (see `refract_occultations`)."""


def refract_occultations(
    occultations: gpd.GeoDataFrame,
    receivers: Satellite | list[Satellite],
    transmitters: Satellite | list[Satellite],
    refractivity: Any = None,
    heights: Any = None,
    time_step: timedelta = timedelta(seconds=1),
    method: str = "nearest",
    dimensions: Mapping[str, str] | None = None,
) -> gpd.GeoDataFrame:
    """
    Traces the refracted signals of radio occultations (of
    `collect_occultations` or `collect_ro_observations`, whose tangent points
    are of the straight lines between satellites): the rays that reach the
    receiver at each time step, with the height and place at which each is
    closest to the Earth, its impact parameter, and its bending angle.

    The atmosphere bends signals around the Earth. A ray whose tangent point is
    at 5 km is received when the straight line passes about 20 km below the
    surface, and its tangent point is tens of kilometers from that of the line.
    The heights and places of rays are those at which to sample a nature run
    (such as by `sample_profiles`, which takes each row at its height).

    The refractivity is that of a reference atmosphere, exponential in height
    (Recommendation ITU-R P.453, 315 N-units at sea level with a scale height
    of 7.35 km), of a profile, or of a field, whose profile is sampled at the
    time and place at which the ray of each occultation through the reference
    atmosphere is nearest 5 km (to a second, whatever the `time_step`). In each
    occultation it varies with height only, above the ellipsoid as the curve of
    the Earth in the azimuth of the ray: rays bend in a plane, by the Abel
    integral. The delay and bending by the ionosphere are not modeled. Between
    levels, refractivity is exponential in height, as it is above the highest.

    The Earth blocks rays below the lowest level of the refractivity (0 for the
    reference atmosphere): rays that would pass below it are left out, as is an
    occultation without others. Where several rays reach the receiver at once
    (as below a sharp top of a moist layer), only the highest is given, and
    none has its tangent point within a layer that traps signals (a duct),
    however thin. Other layers are resolved to 200 m in the lowest 20 km, and
    more coarsely above.

    Args:
        occultations (geopandas.GeoDataFrame): The occultations.
        receivers (Satellite | list[Satellite]): The satellites with receivers
            with which the occultations were collected (or more).
        transmitters (Satellite | list[Satellite]): The satellites whose
            signals are received.
        refractivity (Any): The refractivity (N-units, see
            `tatc.utils.compute_refractivity`): a field (`xarray.DataArray`)
            with dimensions of time, its grid, and its levels (see
            `sample_profiles`); one profile for all occultations
            (`pandas.Series`, by height in meters above the ellipsoid); or
            `None` (default) for the reference atmosphere.
        heights (Any): The heights (meters) of the levels of a field, as of
            `sample_profiles` (such as the geopotential height), or `None` for
            its vertical coordinate (in meters unless its `units` say
            kilometers, with a warning if it has none).
        time_step (datetime.timedelta): The longest time between rays. The
            tangent points of rays descend or rise about 2 km in a second high
            in the atmosphere, and more slowly low in it.
        method (str): `"nearest"` or `"linear"` (of a regular grid), to sample a
            field in time and space.
        dimensions (Mapping[str, str] | None): The names of the dimensions of a
            field, if not the defaults (see `sample_profiles`).

    Returns:
        geopandas.GeoDataFrame: A row for each ray, by occultation and in order
        of time, with columns:

        - `occultation`: the index of the occultation
        - `receiver`, `instrument` (if of the occultations), `transmitter`, and
          `is_rising`: those of the occultation
        - `time`: the time (UTC)
        - `geometry`: the tangent point (a point of longitude, latitude, and
          height in meters)
        - `height`: the height (meters) of the tangent point, above the ellipsoid
        - `straight_height`: that of the tangent point of the straight line
        - `impact_parameter`: the impact parameter (meters), from the center of
          curvature of the Earth
        - `radius_of_curvature`: the radius of curvature of the Earth (meters),
          less which the impact parameter is an impact height
        - `bending_angle`: the angle (degrees) by which the ray bends
        - `tp_tx_azimuth`: the azimuth (degrees) of the ray at its tangent
          point, toward the transmitter

    Raises:
        ValueError: If a satellite of the occultations is missing or has another
            orbit, or the refractivity has no vertical dimension, or no
            heights of its levels (as of a dimension without a coordinate, or
            levels of pressure).

    Example:
        The rays of an occultation through the reference atmosphere::

            from datetime import datetime, timedelta, timezone

            from tatc.analysis import collect_occultations, refract_occultations
            from tatc.schemas import CircularOrbit, OccultationReceiver, Satellite

            start = datetime(2026, 7, 1, tzinfo=timezone.utc)
            receiver = Satellite(
                name="Receiver",
                orbit=CircularOrbit(mean_altitude=550e3, inclination=24, epoch=start),
                instruments=[OccultationReceiver(name="RO")],
            )
            transmitter = Satellite(
                name="Transmitter",
                orbit=CircularOrbit(
                    mean_altitude=20180e3, inclination=55, epoch=start
                ),
            )
            occultations = collect_occultations(
                receiver, transmitter, start, start + timedelta(hours=6)
            )
            rays = refract_occultations(occultations, receiver, transmitter)
    """
    if time_step <= timedelta(0):
        raise ValueError(f"time_step must be positive, not {time_step}")
    receiver_of = _get_named(receivers, occultations["receiver"], "receivers")
    transmitter_of = _get_named(
        transmitters, occultations["transmitter"], "transmitters"
    )
    names = [
        name
        for name in ("receiver", "instrument", "transmitter", "is_rising")
        if name in occultations.columns
    ]
    if occultations.empty:
        return build_empty_frame(
            {
                "occultation": occultations.index.dtype.name,
                **{name: BOOL if name == "is_rising" else STRING for name in names},
                "time": TIME,
                "geometry": OBJECT,
                **dict.fromkeys(_RAY_COLUMNS, FLOAT),
            }
        )
    owners, times, lines = _get_lines(
        occultations, receiver_of, transmitter_of, time_step
    )
    _check_lines(occultations, owners, lines)
    radii = lines.radii[np.searchsorted(owners, np.arange(len(occultations)))]
    levels = np.array([[0.0, 100e3]])
    values = REFERENCE_REFRACTIVITY * np.exp(
        -levels / REFERENCE_REFRACTIVITY_SCALE_HEIGHT
    )
    if isinstance(refractivity, pd.Series):
        levels = refractivity.index.to_numpy(dtype=float)[None]
        values = refractivity.to_numpy(dtype=float)[None]
    shape = (len(occultations), levels.shape[1])
    atmospheres = get_atmospheres(
        np.broadcast_to(levels, shape), np.broadcast_to(values, shape), radii
    )
    if refractivity is not None and not isinstance(refractivity, pd.Series):
        samples = owners, times, lines
        if time_step != _PROFILE_STEP:
            samples = _get_lines(
                occultations, receiver_of, transmitter_of, _PROFILE_STEP
            )
        places = _get_places(*samples, samples[2].find_rays(atmospheres, samples[0]))
        atmospheres = get_atmospheres(
            *_sample_refractivity(
                refractivity, heights, places, method, dict(dimensions or {})
            ),
            radii,
        )
    rays = lines.find_rays(atmospheres, owners)
    longitude, latitude, azimuth = lines.locate(rays)
    result = (
        occultations[names]
        .iloc[owners]
        .rename_axis(index=None)
        .reset_index(names="occultation")
    )
    result["time"] = times
    result["geometry"] = shapely.points(longitude, latitude, rays.heights)
    result["height"] = rays.heights
    result["straight_height"] = lines.heights
    result["impact_parameter"] = rays.impact_parameters
    result["radius_of_curvature"] = lines.radii
    result["bending_angle"] = np.degrees(rays.bending_angles)
    result["tp_tx_azimuth"] = azimuth
    passed = np.isfinite(rays.heights)
    lost = len(occultations) - len(np.unique(owners[passed]))
    if lost and refractivity is not None:
        warn(
            f"{lost} of {len(occultations)} occultations have no ray, as all pass "
            "below the lowest level of the refractivity, or it is not known there"
        )
    return gpd.GeoDataFrame(
        result[passed].reset_index(drop=True), geometry="geometry", crs="EPSG:4326"
    )
