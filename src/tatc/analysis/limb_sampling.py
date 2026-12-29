"""
Methods to perform limb sounding coverage analysis.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import Point
from skyfield.api import Distance, wgs84
from skyfield.positionlib import Geocentric

from ..constants import EARTH_MEAN_RADIUS
from ..schemas import LimbSounder, Satellite
from ..schemas.instrument.sounder import ScanDirection, _default_scan_direction
from .._core.ellipsoid import (
    ellipsoidal_tangent_distance,
    itrs_rotation,
    rectangular_to_geodetic,
)
from ..utils.orbital import compute_vnb_frame
from .._core.time import (
    check_time_window,
    check_times,
    to_time_from_offsets,
    to_utc,
)
from ._inputs import check_satellites, get_sounder_indices
from ._access import interpolate_profile_point
from ._frames import (
    OBJECT,
    STRING,
    TIME,
    build_empty_frame,
)


def _limb_tangent_point(
    sat_pv: Geocentric,
    scan_azimuth: float,
    scan_elevations: list[float],
    tolerance: float = 1e-3,
    max_iterations: int = 10,
    scans: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Computes the limb sounder's tangent point position and per-sample
    viewing-domain validity, given the satellite's position/velocity at
    each sample (one `scan_elevations` entry per sample/column of `sat_pv`).

    The tangent point is defined with respect to the WGS 84 reference
    ellipsoid -- the point along the look direction `d` with minimum
    geodetic altitude (see `ellipsoidal_tangent_distance`) -- and the
    viewing (depression) angle is solved iteratively so that this point's
    geodetic altitude matches the requested elevation (to within
    `tolerance` meters). The samples of each scan (given by `scans`, the
    integer index of each sample's scan; by default, all samples are one
    scan) are refined until all of them converge, independently of other
    scans.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: tangent point positions (m,
            shape (3, N), GCRS) and a boolean mask (shape (N,)) that is
            `False` wherever the requested elevation is above the
            satellite's own altitude at that sample (no valid viewing
            angle exists).
    """
    v_u, n_u, b_u = compute_vnb_frame(sat_pv)

    # satellite position and geocentric radius at each sample
    sat_p = np.array(sat_pv.position.m)
    r_sat = np.linalg.norm(sat_p, axis=0)
    target_elevations = np.asarray(scan_elevations, dtype=float)

    # GCRS -> ITRS rotation at each sample, to express rays relative to the
    # Earth-fixed WGS 84 ellipsoid (a single matrix for a scalar time)
    rotation = itrs_rotation(sat_pv.t)
    sat_p_itrs = np.einsum("ij...,j...->i...", rotation, sat_p)

    # a valid viewing angle exists only for elevations up to the
    # satellite's own geodetic altitude
    in_domain = target_elevations <= rectangular_to_geodetic(sat_p_itrs)[2] + tolerance

    # look direction: rotate from the velocity direction toward the
    # orbit-normal by scan_azimuth (staying in the local horizontal
    # plane), then tilt down toward the quasi-nadir direction by el
    az = np.radians(scan_azimuth)
    horizontal = np.cos(az) * v_u + np.sin(az) * n_u

    # solve for the viewing angle el: a spherical-Earth relationship
    # cos(el) = (R + h) / r_sat, with an effective reference radius R per
    # sample, iteratively corrected by the achieved geodetic altitude error
    # (starting from the mean Earth radius; converges in a few iterations)
    reference_radius = np.full(target_elevations.shape, EARTH_MEAN_RADIUS)
    scans = np.zeros(target_elevations.shape, dtype=int) if scans is None else scans
    for _ in range(max_iterations):
        cos_el = (reference_radius + target_elevations) / r_sat
        el = np.arccos(np.clip(cos_el, -1, 1))
        d = np.cos(el) * horizontal - np.sin(el) * b_u
        d_itrs = np.einsum("ij...,j...->i...", rotation, d)
        s = ellipsoidal_tangent_distance(sat_p_itrs, d_itrs, target_elevations)
        error = rectangular_to_geodetic(sat_p_itrs + s * d_itrs)[2] - target_elevations
        # scans with a sample (in the viewing domain) not yet converged
        unconverged = np.zeros(np.max(scans, initial=-1) + 1, dtype=bool)
        np.logical_or.at(
            unconverged, scans[in_domain], np.abs(error[in_domain]) > tolerance
        )
        if not np.any(unconverged):
            break
        # refine only those scans (the others are unchanged, so their next
        # look directions and tangent points are the same)
        reference_radius = np.where(
            unconverged[scans], reference_radius - error, reference_radius
        )

    # tangent point: the same distance s along the (inertial) ray
    tp_p = sat_p + s * d
    return tp_p, in_domain


def _constant_rate_scan_fractions(values: np.ndarray) -> np.ndarray:
    """
    Computes the elapsed-time fraction (0 to 1) at which each value in a
    sequence is reached by a process that moves through the sequence at a
    constant rate -- i.e. time proportional to cumulative absolute change
    between consecutive values. Used to time a vertical scan's samples as
    a constant-angular-rate scan mirror (the simplest and most common real
    scan mechanization) would reach them.
    """
    if len(values) <= 1:
        return np.zeros(len(values))
    cumulative = np.concatenate(([0.0], np.cumsum(np.abs(np.diff(values)))))
    total = cumulative[-1]
    if total == 0:
        # degenerate case (e.g. every requested value is identical):
        # no meaningful rate to infer, fall back to even time spacing
        return np.linspace(0, 1, len(values))
    return cumulative / total


def _sample_limb_scan(
    satellite: Satellite,
    start: datetime,
    scan_azimuth: float,
    scan_elevations: list[float],
    scan_duration: timedelta,
) -> list[dict]:
    """
    Samples tangent points across a single vertical scan: one sample per
    requested elevation, timed across `scan_duration` as a constant
    angular-rate scan mirror would reach them (see
    `_constant_rate_scan_fractions`), and computed using that sample's own
    satellite position (so a long scan, with significant along-track
    motion, stays accurate throughout). See `_sample_limb_scans`.
    """
    return _sample_limb_scans(
        satellite, [start], scan_azimuth, scan_elevations, scan_duration
    )[0]


def _sample_limb_scans(
    satellite: Satellite,
    starts: list[datetime],
    scan_azimuth: float,
    scan_elevations: list[float],
    scan_duration: timedelta,
) -> list[list[dict]]:
    """
    Samples tangent points across vertical scans starting at each of
    `starts` (see `_sample_limb_scan`), computing the samples of all scans
    together.
    """
    if len(starts) == 0:
        return []
    starts = [to_utc(start) for start in starts]
    orbit = satellite.orbit.to_gp_orbit()
    # reference satellite radius at each scan's start, used only to convert
    # target elevations to reference viewing angles for timing purposes
    # (altitude changes negligibly over one scan's duration; the tangent
    # points actually reported are still computed exactly, per sample,
    # below)
    r_sat0 = [
        np.linalg.norm(position)
        for position in np.reshape(
            orbit.get_orbit_track(list(starts)).position.m, (3, -1)
        ).T
    ]
    target_elevations = np.asarray(scan_elevations, dtype=float)
    num_samples = len(scan_elevations)
    # sample times (`start + fraction * scan_duration`, rounded to a
    # microsecond as with `datetime` arithmetic), computed in integer
    # microseconds from the first start, for all scans at once
    reference = starts[0]
    microsecond = timedelta(microseconds=1)
    duration = scan_duration // microsecond
    offsets = []
    for start, radius in zip(starts, r_sat0):
        angle0 = np.arccos(
            np.clip((EARTH_MEAN_RADIUS + target_elevations) / radius, -1, 1)
        )
        fractions = _constant_rate_scan_fractions(angle0)
        offsets.append(
            (start - reference) // microsecond
            + np.rint(fractions * duration).astype(np.int64)
        )
    microseconds = np.concatenate(offsets)
    sample_times = [
        reference + timedelta(microseconds=offset) for offset in microseconds.tolist()
    ]

    sat_pv = orbit.get_orbit_track_at_time(
        to_time_from_offsets(reference, microseconds / 1e6)
    )
    tp_p, in_domain = _limb_tangent_point(
        sat_pv,
        scan_azimuth,
        np.tile(target_elevations, len(starts)),
        scans=np.repeat(np.arange(len(starts)), num_samples),
    )

    tpp_geo = wgs84.geographic_position_of(
        Geocentric(Distance(m=tp_p).au, None, sat_pv.t)
    )
    longitude = np.array(tpp_geo.longitude.degrees)
    latitude = np.array(tpp_geo.latitude.degrees)
    elevation = np.array(tpp_geo.elevation.m)

    return [
        [
            {
                "time": sample_times[i],
                "longitude": longitude[i],
                "latitude": latitude[i],
                "elevation": elevation[i],
            }
            for i in range(k * num_samples, (k + 1) * num_samples)
            if in_domain[i]
        ]
        for k in range(len(starts))
    ]


def _interpolate_limb_point(points: list[dict], sample_elevation: float) -> dict:
    """
    Interpolates limb scan attributes at the specified tangent point elevation.

    Args:
        points (list[dict]): the limb scan points (ordered by time).
        sample_elevation (float): the tangent point elevation (m) at which to interpolate.

    Returns:
        dict: interpolated longitude (deg), latitude (deg), elevation (m), and time.
    """
    return interpolate_profile_point(points, sample_elevation)


def _get_empty_limb_frame(instrument: bool = False) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for limb sounding results.

    Args:
        instrument (bool): True, to include the `instrument` column.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            "satellite": STRING,
            **({"instrument": STRING} if instrument else {}),
            "geometry": OBJECT,
            "position": OBJECT,
            **dict.fromkeys(["start", "end", "time"], TIME),
        }
    )


def collect_limb_observations(
    satellites: Satellite | list[Satellite],
    times: list[datetime],
    scan_azimuth: float,
    scan_elevations: list[float],
    scan_duration: timedelta,
    scan_direction: ScanDirection | None = None,
    sample_elevation: float | None = None,
) -> gpd.GeoDataFrame:
    """
    Collects the vertical scans of the atmosphere at the Earth's limb by a
    limb sounder, from its viewing azimuth and scan elevations (see
    `collect_limb_soundings` for the sounders of satellites).

    The tangent point (the geometric basis for every reported position and
    elevation) is the point along the sensor's look direction with minimum
    WGS 84 geodetic altitude, and the viewing angle is solved so that this
    altitude matches each requested elevation. See `_limb_tangent_point`
    for details.

    Args:
        satellites (Satellite | list[Satellite]): the satellite(s) carrying the
            limb-sounding instrument, each scanning at every time (results
            are concatenated and sorted by time).
        times (list[datetime.datetime]): the start time of each vertical scan.
        scan_azimuth (float): the sensor's fixed viewing azimuth (deg),
            relative to the satellite's velocity direction, measured in
            the local horizontal plane (0 = forward along velocity,
            90 = cross-track).
        scan_elevations (list[float]): the target tangent point elevations
            (m) that make up the vertical scan. Order does not matter here
            -- `scan_direction` determines the sweep order -- so these can
            be listed in any order (e.g. a natural ascending pressure- or
            altitude-based grid). Samples are timed across `scan_duration`
            as a constant angular-rate scan mirror would reach them (time
            proportional to each elevation's change in viewing angle, not
            to its position in the list), so unevenly-spaced elevations
            are not visited at evenly-spaced times. Science applications
            that specify levels by atmospheric pressure rather than
            altitude can convert with `tatc.utils.pressure_to_altitude`.
        scan_duration (datetime.timedelta): the total time to sweep
            through `scan_elevations`, starting at each requested time.
        scan_direction (ScanDirection | None): whether the scan sweeps
            from the lowest to the highest requested elevation (`UPWARD`,
            e.g. MLS) or the reverse (`DOWNWARD`) -- the two broad classes
            of real limb sounder vertical scans. Instruments that alternate
            between them (e.g. SABER) can be modeled with one call per
            direction. Defaults to
            `UPWARD` for a forward-looking sensor (`scan_azimuth` closer
            to 0 deg than 180 deg) and `DOWNWARD` for a rearward-looking
            one, when `None` (see `_default_scan_direction`).
        sample_elevation (float | None): the tangent point elevation (m)
            at which to interpolate a single representative point/time for
            each scan. Defaults to the midpoint of `scan_elevations`
            (`(min + max) / 2`) when `None`.

    Returns:
        geopandas.GeoDataFrame: A row for each scan, sorted by time, with
        columns:

        - `satellite`: the name of the satellite
        - `geometry`: the tangent points of the scan (points of longitude,
          latitude, and elevation in meters)
        - `position`: the tangent point that represents it, at the sample
          elevation
        - `start` and `end`: when the scan starts and ends (UTC)
        - `time`: the time of `position` (UTC)
    """
    satellites = check_satellites(satellites)
    check_times(times)
    if scan_direction is None:
        scan_direction = _default_scan_direction(scan_azimuth)
    scan_elevations = sorted(
        scan_elevations, reverse=(scan_direction == ScanDirection.DOWNWARD)
    )
    if sample_elevation is None:
        sample_elevation = (min(scan_elevations) + max(scan_elevations)) / 2

    # sample all scans of each satellite together
    scans = [
        (satellite.name, points)
        for satellite in satellites
        for points in _sample_limb_scans(
            satellite, times, scan_azimuth, scan_elevations, scan_duration
        )
        if len(points) > 0
    ]
    if len(scans) == 0:
        return _get_empty_limb_frame()
    # the sampled points of each scan, built at once
    geometry = shapely.multipoints(
        [
            [point["longitude"], point["latitude"], point["elevation"]]
            for _, scan in scans
            for point in scan
        ],
        indices=np.repeat(np.arange(len(scans)), [len(scan) for _, scan in scans]),
    )
    # format results
    return gpd.GeoDataFrame(
        [
            {
                "satellite": name,
                "geometry": points,
                "position": Point(
                    sample["longitude"], sample["latitude"], sample["elevation"]
                ),
                "start": scan[0]["time"],
                "end": scan[-1]["time"],
                "time": sample["time"],
            }
            for (name, scan), points in zip(scans, geometry)
            for sample in [_interpolate_limb_point(scan, sample_elevation)]
        ],
        crs="EPSG:4326",
    ).sort_values("time", kind="stable", ignore_index=True)


def collect_limb_soundings(
    satellites: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    instrument_index: int | None = None,
) -> gpd.GeoDataFrame:
    """
    Collects the observations of the limb sounders that satellites carry (see
    `tatc.schemas.LimbSounder`): the vertical scans of each sounder's cycle of
    scans, which repeats from the start of the analysis until its end, each
    with the tangent points of its elevations and its representative point and
    time at the sounder's sample elevation (see `collect_limb_observations`).
    The phase of the cycle, which depends on an instrument's clock, is not
    modeled. Each sounder views at its azimuth from the inertial velocity,
    without the attitude of its satellite's body.

    Args:
        satellites (Satellite | list[Satellite]): The satellites that carry the
            limb sounders.
        start (datetime.datetime): The start of the analysis.
        end (datetime.datetime): The end of the analysis.
        instrument_index (int | None): The index of the limb sounder on each
            satellite, or `None` (by default) for every limb sounder it
            carries.

    Returns:
        geopandas.GeoDataFrame: A row for each scan, sorted by time, with
        columns:

        - `satellite` and `instrument`: the names of the satellite and of its
          sounder
        - `geometry`: the tangent points of the scan (points of longitude,
          latitude, and elevation in meters)
        - `position`: the tangent point that represents it, at the sample
          elevation
        - `start` and `end`: when the scan starts and ends (UTC)
        - `time`: the time of `position` (UTC)
    """
    satellites = check_satellites(satellites)
    check_time_window(start, end)
    frames = []
    for satellite in satellites:
        for index in get_sounder_indices(satellite, instrument_index, LimbSounder):
            sounder = satellite.instruments[index]
            for direction, times in sounder.get_scan_times(start, end).items():
                if not times:
                    continue
                frame = collect_limb_observations(
                    satellite,
                    times,
                    sounder.scan_azimuth,
                    sounder.scan_elevations,
                    sounder.scan_duration,
                    scan_direction=direction,
                    sample_elevation=sounder.get_sample_elevation(),
                )
                if not frame.empty:
                    frame.insert(1, "instrument", sounder.name)
                    frames.append(frame)
    if len(frames) == 0:
        return _get_empty_limb_frame(instrument=True)
    return gpd.GeoDataFrame(
        pd.concat(frames, ignore_index=True), crs="EPSG:4326"
    ).sort_values("time", kind="stable", ignore_index=True)
