"""
Methods to perform radio occultation (RO) coverage analysis.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import hashlib
from datetime import datetime, timedelta

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import Point
from skyfield.api import Distance, wgs84
from skyfield.positionlib import Geocentric
from skyfield.timelib import Time

from .._core.warnings import warn
from ..constants import timescale
from ..schemas import OccultationReceiver, Satellite
from .._core.ellipsoid import compute_inertial_tangent_point, itrs_rotation
from ..utils.orbital import compute_vnb_frame
from .._core.time import (
    check_time_window,
    index_orbit_track,
    index_time,
    to_time,
    to_time_from_offsets,
    to_utc,
)
from ._inputs import check_satellites, get_sounder_indices
from ._access import interpolate_profile_point
from ._frames import (
    BOOL,
    FLOAT,
    OBJECT,
    STRING,
    TIME,
    build_empty_frame,
)


def _tangent_point_geometry(
    tx_pv: Geocentric,
    rx_pv: Geocentric,
    rx_v_u: np.ndarray,
    rx_n_u: np.ndarray,
    rx_b_u: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Computes tangent point position and receiver-frame pitch/yaw angles of
    the transmitter, as seen from the receiver, at one or more times.

    The tangent point is the point on the receiver-transmitter line with
    minimum WGS 84 geodetic altitude (see
    `tatc.utils.compute_tangent_point`), the
    convention used to geolocate operationally processed RO profiles. It
    differs from the line's closest approach to the Earth's center by up to
    about 20 km horizontally at middle latitudes (the two coincide at the
    equator and poles), but by only meters in altitude.
    """
    # relative position of transmitter from receiver: x_(rx,tx) = x_tx - x_rx
    rx_tx_pv = tx_pv - rx_pv
    rx_tx_p_m = np.array(rx_tx_pv.position.m)
    rx_p_m = np.array(rx_pv.position.m)
    tx_p_m = np.array(tx_pv.position.m)
    # tangent point position (m)
    tp_p = compute_inertial_tangent_point(rx_p_m, rx_tx_p_m, rx_pv.t)
    # intersecting (-1) or parallel (+1) view of tangent point
    tp_sign = np.sign(np.einsum("ij,ij->j", tp_p - tx_p_m, tp_p - rx_p_m))
    # relative transmitter position from receiver in plane normal to receiver orbit
    rx_tx_p_rx_n_plane = rx_tx_pv.position.m - np.einsum(
        "ij,j->ij", rx_n_u, np.einsum("ij,ij->j", rx_n_u, rx_tx_p_m)
    )
    # relative transmitter position from receiver in plane binormal to receiver orbit
    rx_tx_p_rx_t_plane = rx_tx_pv.position.m - np.einsum(
        "ij,j->ij", rx_b_u, np.einsum("ij,ij->j", rx_b_u, rx_tx_p_m)
    )
    # transmitter pitch angle in receiver body-fixed frame
    rx_tx_pitch = np.degrees(
        np.arctan2(
            np.einsum("ij,ij->j", rx_tx_p_rx_n_plane, rx_b_u),
            np.einsum("ij,ij->j", rx_tx_p_rx_n_plane, rx_v_u),
        )
    )
    # transmitter yaw angle in receiver body-fixed frame
    rx_tx_yaw = np.degrees(
        np.arctan2(
            np.einsum("ij,ij->j", rx_tx_p_rx_t_plane, rx_n_u),
            np.einsum("ij,ij->j", rx_tx_p_rx_t_plane, rx_v_u),
        )
    )
    return tp_p, tp_sign, rx_tx_pitch, rx_tx_yaw


def _get_receiver_tracks(
    receivers: list[Satellite],
    pairs: list[tuple[int, int]],
    t: Time,
    parts: list[tuple[int, np.ndarray | None]],
) -> dict[int, tuple[Geocentric, np.ndarray]]:
    """
    Propagates each receiver once for all the times of its pairs' parts of
    Skyfield times `t` (see `_get_ro_validity`).

    Returns:
        dict[int, tuple[skyfield.positionlib.Geocentric, numpy.ndarray]]: the
            orbit track of each receiver (by index) and the position in it
            of each of the times in `t`.
    """
    size = len(t.tt)
    indices: dict[int, list[np.ndarray]] = {}
    for p, index in parts:
        indices.setdefault(pairs[p][0], []).append(
            np.arange(size) if index is None else index
        )
    tracks = {}
    for r, index_list in indices.items():
        union = np.unique(np.concatenate(index_list))
        orbit = receivers[r].orbit.to_gp_orbit()
        if len(union) == size:
            tracks[r] = (orbit.get_orbit_track_at_time(t), np.arange(size))
        else:
            position = np.zeros(size, dtype=int)
            position[union] = np.arange(len(union))
            tracks[r] = (orbit.get_orbit_track_at_time(index_time(t, union)), position)
    return tracks


def _get_ro_validity(
    receivers: list[Satellite],
    transmitters: list[Satellite],
    pairs: list[tuple[int, int]],
    t: Time,
    parts: list[tuple[int, np.ndarray | None]],
    max_yaw: float,
) -> list[np.ndarray]:
    """
    Evaluates whether the tangent points of several receiver-transmitter
    pairs (receiver and transmitter indices) intersect the Earth with the
    transmitter yaw within bounds (1 if so, 0 otherwise), each at its own
    part of Skyfield times `t`: (pair index, index of its times in `t`, or
    None for all of `t`). Each receiver is propagated once for all of its
    parts' times, and each transmitter once for its parts of all of `t`; the
    parts share the Earth orientation quantities cached on `t` (see
    `tatc._core.time.index_time`).
    """
    # receiver and transmitter positions are compared directly in the
    # inertial frame, in which repeat tracks are expressed at the true time
    rx_tracks = _get_receiver_tracks(receivers, pairs, t, parts)
    tx_tracks: dict[int, Geocentric] = {}
    values = []
    for p, index in parts:
        r, k = pairs[p]
        rx_track, position = rx_tracks[r]
        if index is None:
            rx_pv = rx_track
            if k not in tx_tracks:
                tx_tracks[k] = transmitters[k].get_track(t)
            tx_pv = tx_tracks[k]
        else:
            rx_pv = index_orbit_track(rx_track, position[index])
            tx_pv = transmitters[k].get_track(rx_pv.t)
        rx_v_u, rx_n_u, rx_b_u = compute_vnb_frame(rx_pv)
        _, tp_sign, _, rx_tx_yaw = _tangent_point_geometry(
            tx_pv, rx_pv, rx_v_u, rx_n_u, rx_b_u
        )
        # valid if tangent point intersects and yaw angle (from the velocity or
        # the anti-velocity) below maximum
        yaw = np.abs(rx_tx_yaw)
        valid = np.logical_and(tp_sign < 0, np.minimum(yaw, 180 - yaw) < max_yaw)
        values.append(valid.astype(int))
    return values


def _find_ro_arcs(
    receivers: list[Satellite],
    transmitters: list[Satellite],
    start: datetime,
    end: datetime,
    max_yaw: float,
    step_days: float,
    epsilon: float = 1e-3 / 86400,
    num: int = 12,
) -> list[tuple[int, int, datetime, datetime]]:
    """
    Finds the arcs (periods) when each receiver-transmitter pair's RO
    observation is valid (see `_get_ro_validity`) as by Skyfield's
    `find_discrete` for each pair (sampled at most `step_days` apart, and
    refined by dividing the brackets of each change of validity into `num`
    samples until they are at most `epsilon` days long), but for all pairs
    together: they share the initial samples (at which each receiver and
    transmitter is propagated once), and the refined samples of all pairs
    are evaluated together at each step.

    Returns:
        list[tuple[int, int, datetime, datetime]]: each arc's receiver and
            transmitter indices, start, and end, by receiver, transmitter,
            and in time order.
    """
    pairs = [(r, k) for r in range(len(receivers)) for k in range(len(transmitters))]
    start, end = to_utc(start), to_utc(end)
    if len(pairs) == 0 or end <= start:
        return []
    t_start, t_end = to_time(start), to_time(end)
    jd0, jd1 = t_start.tt, t_end.tt
    everything = [(p, None) for p in range(len(pairs))]
    # validity at the start of the first segment, from the start time itself
    initial = _get_ro_validity(
        receivers,
        transmitters,
        pairs,
        to_time([start]),
        everything,
        max_yaw,
    )
    # initial samples (with at least the end points), shared by all pairs
    jd = np.linspace(jd0, jd1, int((jd1 - jd0) / step_days) + 2)
    samples = dict.fromkeys(range(len(pairs)), jd)
    values = dict(
        zip(
            samples,
            _get_ro_validity(
                receivers, transmitters, pairs, timescale.tt_jd(jd), everything, max_yaw
            ),
        )
    )
    end_mask = np.linspace(0.0, 1.0, num)
    start_mask = end_mask[::-1]
    transitions = {}
    while len(samples) > 0:
        for p in list(samples):
            jd, y = samples[p], values[p]
            indices = np.flatnonzero(np.diff(y))
            if len(indices) == 0:
                # no change of validity
                transitions[p] = (jd[indices], y[indices])
                del samples[p]
                continue
            starts, ends = jd[indices], jd[indices + 1]
            # brackets narrow at the same rate (from equal initial intervals),
            # so only the first is tested
            if ends[0] - starts[0] <= epsilon:
                # keep only the last of changes less than epsilon apart
                mask = np.concatenate((np.diff(ends) > 3.0 * epsilon, [True]))
                transitions[p] = (ends[mask], y[indices + 1][mask])
                del samples[p]
                continue
            samples[p] = (
                np.multiply.outer(starts, start_mask).flatten()
                + np.multiply.outer(ends, end_mask).flatten()
            )
        if len(samples) > 0:
            # evaluate the refined samples of all pairs together
            bounds = np.cumsum([0] + [len(jd) for jd in samples.values()])
            values = dict(
                zip(
                    samples,
                    _get_ro_validity(
                        receivers,
                        transmitters,
                        pairs,
                        timescale.tt_jd(np.concatenate(list(samples.values()))),
                        [
                            (p, np.arange(bounds[i], bounds[i + 1]))
                            for i, p in enumerate(samples)
                        ],
                        max_yaw,
                    ),
                )
            )
    # times of all changes of validity, converted together
    order = sorted(transitions)
    counts = np.cumsum([0] + [len(transitions[p][0]) for p in order])
    utc = np.atleast_1d(
        timescale.tt_jd(
            np.concatenate([transitions[p][0] for p in order] + [np.array([])])
        ).utc_datetime()
    )
    arcs = []
    for i, p in enumerate(order):
        # boundary times delimiting N+1 alternating valid/invalid segments (N
        # = number of transitions); each segment's validity is the value that
        # becomes active at its start (the initial validity for the first
        # segment, else the corresponding transition value) -- the final
        # boundary time (`end`) is a pure endpoint with no segment-start
        # value of its own
        boundary_times = [start] + list(utc[counts[i] : counts[i + 1]]) + [end]
        boundary_values = [bool(initial[p][0])] + [
            bool(value) for value in transitions[p][1]
        ]
        # keep only the segments where validity holds
        arcs.extend(
            (*pairs[p], boundary_times[j], boundary_times[j + 1])
            for j in range(len(boundary_times) - 1)
            if boundary_values[j] and boundary_times[j + 1] > boundary_times[j]
        )
    return arcs


def _tangent_point_tx_azimuth(
    tp_p: np.ndarray,
    tx_p: np.ndarray,
    t: Time,
    latitude: np.ndarray,
    longitude: np.ndarray,
) -> np.ndarray:
    """
    Computes the transmitter azimuth (deg, clockwise from North) as viewed from
    each point of a tangent point track, in the local horizontal (east, north)
    frame of the geodetic tangent point (as Skyfield's
    `(satellite - geographic_position).at(t).altaz()` would).

    Works directly from the tangent point and transmitter positions (m, shape
    (3, N), GCRS) already computed for the track, rotated to the Earth-fixed
    frame, rather than re-propagating the transmitter: the rotation reuses the
    Earth orientation quantities cached on `t` by that propagation, which
    Skyfield would otherwise recompute for every new (sliced) time object.
    """
    tp_tx = np.einsum("ij...,j...->i...", itrs_rotation(t), tx_p - tp_p)
    lat, lon = np.radians(latitude), np.radians(longitude)
    east = -np.sin(lon) * tp_tx[0] + np.cos(lon) * tp_tx[1]
    north = (
        -np.sin(lat) * np.cos(lon) * tp_tx[0]
        - np.sin(lat) * np.sin(lon) * tp_tx[1]
        + np.cos(lat) * tp_tx[2]
    )
    return np.degrees(np.arctan2(east, north)) % 360


def _divide_and_round(numerator: np.ndarray, denominator: int) -> np.ndarray:
    """
    Divides non-negative integers by a positive integer, rounding to the
    nearest integer and half to even, as Python's `timedelta` division does.
    """
    quotient, remainder = np.divmod(numerator, denominator)
    twice = 2 * remainder
    return quotient + (
        (twice > denominator) | ((twice == denominator) & (quotient % 2 == 1))
    )


def _sample_ro_arcs(
    receivers: list[Satellite],
    transmitters: list[Satellite],
    arcs: list[tuple[int, int, datetime, datetime]],
    time_step: timedelta,
    range_elevation: tuple[float, float],
) -> list[dict]:
    """
    Samples tangent point observations across valid RO arcs (see
    `_find_ro_arcs`: each with its receiver and transmitter indices, start,
    and end),
    splitting each into one or more observations if the tangent point
    elevation leaves the specified range or turns (at a minimum or maximum
    elevation), so that each observation is setting (descending) or rising
    (ascending): a grazing occultation, whose tangent point descends and
    rises again, is split into a setting and a rising observation, which
    share the sample at which it turns. The samples of all arcs are computed
    together.
    """
    if len(arcs) == 0:
        return []
    # sample each arc at (at most) the specified time step, including both
    # endpoints: at `start + i * (end - start) / steps`, as with `datetime`
    # arithmetic (rounded half to even to a microsecond), but computed in
    # integer microseconds from the earliest start, for all arcs at once
    reference = min(arc_start for _, _, arc_start, _ in arcs)
    microsecond = timedelta(microseconds=1)
    offsets = []
    for _, _, arc_start, arc_end in arcs:
        steps = max(int(np.ceil((arc_end - arc_start) / time_step)), 1)
        offsets.append(
            (arc_start - reference) // microsecond
            + _divide_and_round(
                np.arange(steps + 1, dtype=np.int64)
                * ((arc_end - arc_start) // microsecond),
                steps,
            )
        )
    bounds = np.cumsum([0] + [len(offset) for offset in offsets])
    microseconds = np.concatenate(offsets)
    t = to_time_from_offsets(reference, microseconds / 1e6)
    sample_times = [
        reference + timedelta(microseconds=offset) for offset in microseconds.tolist()
    ]
    arc_times = [sample_times[bounds[i] : bounds[i + 1]] for i in range(len(arcs))]

    tp_p = np.empty((3, bounds[-1]))
    tx_p = np.empty((3, bounds[-1]))
    rx_tx_pitch = np.empty(bounds[-1])
    rx_tx_yaw = np.empty(bounds[-1])

    def samples(selected: set[tuple[int, int]]) -> np.ndarray:
        # the samples of the arcs of the selected pairs
        return np.concatenate(
            [
                np.arange(bounds[i], bounds[i + 1])
                for i, (r, k, _, _) in enumerate(arcs)
                if (r, k) in selected
            ]
        )

    pairs = sorted(set((r, k) for r, k, _, _ in arcs))
    rx_tracks = _get_receiver_tracks(
        receivers,
        pairs,
        t,
        [(i, samples({pair})) for i, pair in enumerate(pairs)],
    )
    for r, k in pairs:
        index = samples({(r, k)})
        rx_track, position = rx_tracks[r]
        rx_pv = index_orbit_track(rx_track, position[index])
        rx_v_u, rx_n_u, rx_b_u = compute_vnb_frame(rx_pv)
        tx_pv = transmitters[k].get_track(rx_pv.t)
        tp_p[:, index], _, rx_tx_pitch[index], rx_tx_yaw[index] = (
            _tangent_point_geometry(tx_pv, rx_pv, rx_v_u, rx_n_u, rx_b_u)
        )
        tx_p[:, index] = tx_pv.position.m

    # tangent point geodetic position, computed once for all arcs
    tpp_geo = wgs84.geographic_position_of(Geocentric(Distance(m=tp_p).au, None, t))
    longitude = np.array(tpp_geo.longitude.degrees)
    latitude = np.array(tpp_geo.latitude.degrees)
    elevation = np.array(tpp_geo.elevation.m)
    # azimuth of transmitter from geodetic tangent point (clockwise from North)
    tp_tx_azimuth = _tangent_point_tx_azimuth(tp_p, tx_p, t, latitude, longitude)
    # tangent point height within elevation range
    in_range = np.logical_and(
        elevation > range_elevation[0], elevation < range_elevation[1]
    )

    def point(j: int, time: datetime) -> dict:
        # the observation point of sample j
        return {
            "time": time,
            "longitude": longitude[j],
            "latitude": latitude[j],
            "elevation": elevation[j],
            "rx_tx_pitch": rx_tx_pitch[j],
            "rx_tx_yaw": rx_tx_yaw[j],
            "tp_tx_azimuth": tp_tx_azimuth[j],
        }

    # occultation observations
    occ_obs = []
    for (r, k, _, _), times, offset in zip(arcs, arc_times, bounds):
        # occultation arc, and the direction of its tangent point elevation
        # (1 ascending, -1 descending, 0 not yet known)
        occ_arc = None
        direction = 0
        for j, time in enumerate(times, start=offset):
            if in_range[j]:
                if occ_arc is None:
                    # start of new RO observation
                    occ_arc = {
                        "rx": receivers[r].name,
                        "tx": transmitters[k].name,
                        "points": [],
                    }
                    direction = 0
                elif elevation[j] != elevation[j - 1]:
                    direction = 1 if elevation[j] > elevation[j - 1] else -1
                occ_arc["points"].append(point(j, time))
                if j + 1 >= offset + len(times):
                    # end of RO observation due to arc boundary
                    occ_obs.append(occ_arc)
                    occ_arc = None
                elif in_range[j + 1] and direction != 0:
                    step = np.sign(elevation[j + 1] - elevation[j])
                    if step == -direction:
                        # end of RO observation where the tangent point turns,
                        # and start of the next from the same sample
                        occ_obs.append(occ_arc)
                        occ_arc = {
                            "rx": receivers[r].name,
                            "tx": transmitters[k].name,
                            "points": [point(j, time)],
                        }
                        direction = int(step)
            elif occ_arc is not None:
                # end of RO observation due to elevation constraints
                occ_obs.append(occ_arc)
                occ_arc = None
    return occ_obs


def _interpolate_ro_point(points: list[dict], sample_elevation: float) -> dict:
    """
    Interpolates RO observation attributes at the specified tangent point elevation.

    Args:
        points (list[dict]): the RO observation points (ordered by time).
        sample_elevation (float): the tangent point elevation (m) at which to interpolate.

    Returns:
        dict: interpolated longitude (deg), latitude (deg), elevation (m), rx_tx_pitch (deg),
            rx_tx_yaw (deg), tp_tx_azimuth (deg), and time.
    """
    return interpolate_profile_point(
        points,
        sample_elevation,
        {"rx_tx_pitch": -180.0, "rx_tx_yaw": -180.0, "tp_tx_azimuth": 0.0},
    )


def _is_rising(points: list[dict], sample_elevation: float) -> bool:
    """
    Determines whether an RO observation is rising (emersion), with its
    tangent point ascending, or setting (immersion), with it descending:
    between the points that bracket the first crossing of the specified
    elevation (at which `_interpolate_ro_point` interpolates), or, if it is
    not crossed, from the first to the last point.

    A single point (or a profile that ends at the elevation it starts) is
    rising if the transmitter is ahead of the receiver: if its pitch angle
    relative to the receiver is above -90 deg (which points at the
    geocenter). This approximation fails for transmitters nearly abeam of
    the receiver (yaw angles near 90 deg).

    Args:
        points (list[dict]): the RO observation points (ordered by time).
        sample_elevation (float): the tangent point elevation (m) at which
            the observation is interpolated.

    Returns:
        bool: True, if the observation is rising.
    """
    elevations = np.array([point["elevation"] for point in points])
    # bracketing indices where the tangent point elevation crosses the sample elevation
    crossings = np.nonzero(np.diff(np.sign(elevations - sample_elevation)))[0]
    if len(crossings) > 0:
        i = crossings[0]
        return bool(elevations[i + 1] > elevations[i])
    if elevations[-1] != elevations[0]:
        return bool(elevations[-1] > elevations[0])
    return bool(points[0]["rx_tx_pitch"] > -90)


def _get_empty_ro_frame(instrument: bool = False) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for ro results.

    Args:
        instrument (bool): True, to include the `instrument` column.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            "receiver": STRING,
            **({"instrument": STRING} if instrument else {}),
            "transmitter": STRING,
            "is_rising": BOOL,
            "geometry": OBJECT,
            "position": OBJECT,
            **dict.fromkeys(["rx_tx_pitch", "rx_tx_yaw", "tp_tx_azimuth"], FLOAT),
            **dict.fromkeys(["start", "end", "time"], TIME),
        }
    )


def collect_ro_observations(
    receivers: Satellite | list[Satellite],
    transmitters: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    time_step: timedelta = timedelta(seconds=10),
    sample_elevation: float = -80e3,
    max_yaw: float = 65,
    range_elevation: tuple[float, float] = (-200e3, 60e3),
    min_profile_duration: timedelta = timedelta(seconds=30),
) -> gpd.GeoDataFrame:
    """
    Collects the radio occultations (RO) of transmitting satellites by
    receiving satellites, from the receiver's yaw and elevation limits (see
    `collect_occultations` for the receivers of satellites).

    The tangent point (the geometric basis for every reported position and
    elevation) is the point on the straight receiver-transmitter line with
    minimum WGS 84 geodetic altitude, the convention used to geolocate
    operationally processed RO profiles. Atmospheric refraction is not
    modeled, so tangent point elevations are those of the straight line,
    well below those of the refracted signal in the lower atmosphere (hence
    the negative default `sample_elevation`). See `_tangent_point_geometry`
    for details.

    Each observation is setting (`is_rising` false), with its tangent point
    descending, or rising, with it ascending: a grazing occultation, whose
    tangent point descends and rises again within `range_elevation`, is
    reported as a setting and a rising observation, which share the sample
    at its lowest point. Each observation's `time` and `position` are
    interpolated where its tangent point crosses `sample_elevation`, or, for
    a profile that does not reach it (one cut off by the analysis period, or
    a grazing occultation that turns back above it), at the end of the
    profile nearest to it, such as its lowest point.

    Args:
        receivers (Satellite | list[Satellite]): the satellite(s) with a RO receiver.
        transmitters (Satellite | list[Satellite]]): the satellite(s) with a RO transmitter.
        start (datetime.datetime): the start of the analysis period.
        end (datetime.datetime): the end of the analysis period.
        time_step (datetime.timedelta): the time step used to sample tangent point
            tracks within each observation period, once its bounds are found.
        sample_elevation: (float): the elevation (m) at which to interpolate observation attributes.
        max_yaw (float): the maximum transmitter yaw angle (from receiver body-fixed frame)
            for a valid observation.
        range_elevation: (tuple[float, float]): the lower and upper bound on tangent
            point elevation (m) for a valid observation.
        min_profile_duration (datetime.timedelta): the shortest RO observation period
            guaranteed to be detected. Sets the coarse scan resolution used to search
            for observation periods (via `skyfield.searchlib.find_discrete`),
            independent of `time_step` and of the overall analysis duration. Set this
            no larger than the shortest profile you expect; a smaller value costs more
            computation but guards against silently skipping brief observation periods.

    Returns:
        geopandas.GeoDataFrame: A row for each occultation, sorted by time,
        with columns:

        - `receiver`: the name of the receiving satellite
        - `transmitter`: the name of the transmitting satellite
        - `is_rising`: whether it is rising (`True`) or setting
        - `geometry`: the tangent points of the profile (points of longitude,
          latitude, and elevation in meters)
        - `position`: the tangent point that represents it, at the sample
          elevation (or the nearest to it)
        - `rx_tx_pitch` and `rx_tx_yaw`: the direction (degrees) of the
          transmitter from the receiver, in the plane of its orbit (0 forward,
          -90 down) and in its local horizontal plane (0 forward, positive to
          the left)
        - `tp_tx_azimuth`: the azimuth (degrees) of the transmitter from the
          tangent point
        - `start` and `end`: when the profile starts and ends (UTC)
        - `time`: the time of `position` (UTC)
    """
    receivers = check_satellites(receivers, "receivers")
    transmitters = check_satellites(transmitters, "transmitters")
    check_time_window(start, end)
    # find the valid observation periods of all receivers and transmitters
    # together, scanning at half the shortest profile duration we must not skip
    # (decoupled from time_step so long mission durations don't blow up the
    # coarse scan), and sample them together
    obs = _sample_ro_arcs(
        receivers,
        transmitters,
        _find_ro_arcs(
            receivers,
            transmitters,
            start,
            end,
            max_yaw,
            (min_profile_duration / 2) / timedelta(days=1),
        ),
        time_step,
        range_elevation,
    )
    if len(obs) == 0:
        return _get_empty_ro_frame()
    # the sampled points of each observation, built at once
    profiles = shapely.multipoints(
        [
            [point["longitude"], point["latitude"], point["elevation"]]
            for o in obs
            for point in o["points"]
        ],
        indices=np.repeat(np.arange(len(obs)), [len(o["points"]) for o in obs]),
    )
    # format results
    return gpd.GeoDataFrame(
        [
            {
                "receiver": o["rx"],
                "transmitter": o["tx"],
                "is_rising": _is_rising(o["points"], sample_elevation),
                "geometry": profile,
                "position": Point(
                    sample["longitude"], sample["latitude"], sample["elevation"]
                ),
                "rx_tx_pitch": sample["rx_tx_pitch"],
                "rx_tx_yaw": sample["rx_tx_yaw"],
                "tp_tx_azimuth": sample["tp_tx_azimuth"],
                "start": o["points"][0]["time"],
                "end": o["points"][-1]["time"],
                "time": sample["time"],
            }
            for o, profile in zip(obs, profiles)
            for sample in [_interpolate_ro_point(o["points"], sample_elevation)]
        ],
        crs="EPSG:4326",
    ).sort_values("time", ignore_index=True)


def _group_receivers(
    receivers: list[Satellite], instrument_index: int | None
) -> list[list[tuple[Satellite, OccultationReceiver]]]:
    """
    Groups the occultation receivers that satellites carry (see
    `get_sounder_indices`) into the groups analyzed together: receivers with
    the same parameters of the analysis, each satellite at most once in a
    group (as each receiver is named by its satellite).

    Returns:
        list[list[tuple[Satellite, OccultationReceiver]]]: The groups of
            satellites and their receivers.
    """
    groups: dict[tuple, list[list[tuple[Satellite, OccultationReceiver]]]] = {}
    for satellite in receivers:
        for index in get_sounder_indices(
            satellite, instrument_index, OccultationReceiver
        ):
            receiver = satellite.instruments[index]
            key = (
                receiver.max_yaw,
                tuple(receiver.range_elevation),
                receiver.sample_elevation,
                receiver.min_profile_duration,
            )
            rounds = groups.setdefault(key, [])
            for members in rounds:
                if all(member.name != satellite.name for member, _ in members):
                    members.append((satellite, receiver))
                    break
            else:
                rounds.append([(satellite, receiver)])
    return [members for rounds in groups.values() for members in rounds]


def _get_constellation(transmitter: str) -> str | None:
    """
    Gets the identifier of the catalog system of a transmitter, by its name,
    or `None` if it is not a catalog spacecraft.
    """
    # pylint: disable-next=import-outside-toplevel
    from ..catalog.loader import get_spacecraft_system

    try:
        return get_spacecraft_system(transmitter).id
    except KeyError:
        return None


def _get_yield_keys(receiver: OccultationReceiver, satellite: str) -> dict[str, str]:
    """
    Gets the keys of a receiver's recording yield by constellation (an
    identifier or alias of a catalog system), by the system's identifier.
    """
    # pylint: disable-next=import-outside-toplevel
    from ..catalog.loader import get_system

    keys = {}
    for key in receiver.recording_yield:  # type: ignore[union-attr]
        try:
            keys[get_system(key).id] = key
        except KeyError as error:
            raise ValueError(
                f"receiver {receiver.name!r} of {satellite!r} has a recording "
                f"yield of {key!r}, which is not a catalog navigation system "
                "(see tatc.catalog.get_transmitters)"
            ) from error
    return keys


def _get_recording_yields(
    frame: pd.DataFrame, receivers: dict[str, OccultationReceiver]
) -> np.ndarray:
    """
    Gets the share of the occultations of each row of a frame that its
    receiver records (see `OccultationReceiver.get_recording_yield`). With a
    yield by constellation, the occultations of a constellation that the
    receiver does not track are not recorded, and those of a transmitter that
    is not a catalog spacecraft (whose constellation is unknown) are all
    recorded, with a warning.
    """
    constellations: dict[str, str | None] = {}
    keys: dict[str, dict[str, str]] = {}
    unidentified: set[str] = set()
    yields = np.ones(len(frame))
    for i, (satellite, transmitter, is_rising) in enumerate(
        zip(frame["receiver"], frame["transmitter"], frame["is_rising"])
    ):
        receiver = receivers[satellite]
        if not isinstance(receiver.recording_yield, dict):
            yields[i] = receiver.get_recording_yield(bool(is_rising))
            continue
        if transmitter not in constellations:
            constellations[transmitter] = _get_constellation(transmitter)
        constellation = constellations[transmitter]
        if constellation is None:
            unidentified.add(transmitter)
            continue
        if satellite not in keys:
            keys[satellite] = _get_yield_keys(receiver, satellite)
        key = keys[satellite].get(constellation)
        yields[i] = (
            0 if key is None else receiver.get_recording_yield(bool(is_rising), key)
        )
    if unidentified:
        warn(
            f"the transmitters {sorted(unidentified)} are not catalog spacecraft, "
            "so the recording yields by constellation of their receivers are "
            "unknown, and every one of their occultations is recorded (build "
            "transmitters with tatc.catalog.get_transmitters, or give receivers "
            "one recording yield of every constellation)"
        )
    return yields


def _draw_recordings(frame: pd.DataFrame, seed: int) -> np.ndarray:
    """
    Draws a number uniform in [0, 1) for each occultation of a frame, from a
    hash of its receiver, instrument, transmitter, direction, and time (to the
    nearest minute), so that an occultation has the same draw whatever the
    other receivers and transmitters of an analysis (and nearly whatever its
    time step).
    """
    minutes = np.round(
        (pd.to_datetime(frame["time"], utc=True) - pd.Timestamp(0, tz="UTC"))
        / pd.Timedelta(minutes=1)
    ).astype(np.int64)
    draws = np.empty(len(frame))
    for i, key in enumerate(
        zip(
            frame["receiver"],
            frame["instrument"],
            frame["transmitter"],
            frame["is_rising"].astype(bool),
            minutes,
        )
    ):
        digest = hashlib.blake2b(
            repr((seed, *key)).encode("utf-8"), digest_size=8
        ).digest()
        draws[i] = int.from_bytes(digest, "big") / 2**64
    return draws


def _record_occultations(
    frame: gpd.GeoDataFrame, receivers: dict[str, OccultationReceiver], seed: int
) -> gpd.GeoDataFrame:
    """
    Keeps the occultations of a frame that their receivers record, each with
    its recording yield as its probability.
    """
    # a yield by constellation drops those not tracked, even if each share is 1
    if frame.empty or all(
        receiver.records_all() and not isinstance(receiver.recording_yield, dict)
        for receiver in receivers.values()
    ):
        return frame
    kept = _draw_recordings(frame, seed) < _get_recording_yields(frame, receivers)
    return frame[kept].reset_index(drop=True)


def collect_occultations(
    receivers: Satellite | list[Satellite],
    transmitters: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    instrument_index: int | None = None,
    time_step: timedelta = timedelta(seconds=10),
    seed: int = 0,
) -> gpd.GeoDataFrame:
    """
    Collects the radio occultations of the occultation receivers that
    satellites carry (see `tatc.schemas.OccultationReceiver`), with each
    receiver's maximum yaw, range of elevations, sample elevation, and minimum
    profile duration (see `collect_ro_observations`). The transmitters are
    given: for example, the satellites of the catalog's navigation systems of
    a receiver's `constellations` (see `tatc.catalog.get_transmitters`), or
    those of current element sets. Each receiver's view is measured from the
    inertial velocity, without the attitude of its satellite's body.

    A receiver whose `recording_yield` is less than 1 records each occultation
    with that probability (of its direction, and of its transmitter's
    constellation if given by constellation, identified by the transmitter's
    name as a catalog spacecraft). With a yield by constellation, the
    occultations of transmitters of constellations that the receiver does not
    track are not recorded, and those of transmitters that are not catalog
    spacecraft (such as those named by other element sets) are all recorded,
    with a warning. Whether it is recorded is drawn from a hash
    of the `seed`, the receiver, the transmitter, the direction, and the time
    (to the nearest minute), so that an occultation is recorded or not
    whatever the other receivers and transmitters of the analysis: the
    occultations of a constellation analyzed alone are those it has in a
    larger architecture, as common random numbers. Another seed draws them
    again.

    Args:
        receivers (Satellite | list[Satellite]): The satellites that carry the
            occultation receivers.
        transmitters (Satellite | list[Satellite]): The satellites whose
            signals are received.
        start (datetime.datetime): The start of the analysis.
        end (datetime.datetime): The end of the analysis.
        instrument_index (int | None): The index of the occultation receiver
            on each satellite, or `None` (by default) for every one it
            carries.
        time_step (datetime.timedelta): The time step with which each
            occultation is sampled.
        seed (int): The seed of the draws of the occultations recorded by
            receivers whose recording yield is less than 1.

    Returns:
        geopandas.GeoDataFrame: A row for each occultation, sorted by time,
        with columns:

        - `receiver` and `instrument`: the names of the receiving satellite
          and of its receiver
        - `transmitter`: the name of the transmitting satellite
        - `is_rising`: whether it is rising (`True`) or setting
        - `geometry`: the tangent points of the profile (points of longitude,
          latitude, and elevation in meters)
        - `position`: the tangent point that represents it, at the sample
          elevation (or the nearest to it)
        - `rx_tx_pitch` and `rx_tx_yaw`: the direction (degrees) of the
          transmitter from the receiver, in the plane of its orbit (0 forward,
          -90 down) and in its local horizontal plane (0 forward, positive to
          the left)
        - `tp_tx_azimuth`: the azimuth (degrees) of the transmitter from the
          tangent point
        - `start` and `end`: when the profile starts and ends (UTC)
        - `time`: the time of `position` (UTC)

    Raises:
        ValueError: If a receiver's recording yield is given by constellation
            and one of them is not a catalog navigation system.

    Example:
        The occultations of a navigation satellite by a receiver over six
        hours::

            from datetime import datetime, timedelta, timezone

            from tatc.analysis import collect_occultations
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
    """
    receivers = check_satellites(receivers, "receivers")
    transmitters = check_satellites(transmitters, "transmitters")
    check_time_window(start, end)
    frames = []
    for members in _group_receivers(receivers, instrument_index):
        receiver = members[0][1]
        frame = collect_ro_observations(
            [satellite for satellite, _ in members],
            transmitters,
            start,
            end,
            time_step=time_step,
            sample_elevation=receiver.sample_elevation,
            max_yaw=receiver.max_yaw,
            range_elevation=receiver.range_elevation,
            min_profile_duration=receiver.min_profile_duration,
        )
        if not frame.empty:
            names = {satellite.name: sounder.name for satellite, sounder in members}
            frame.insert(1, "instrument", frame["receiver"].map(names))
            frame = _record_occultations(
                frame, {satellite.name: sounder for satellite, sounder in members}, seed
            )
        if not frame.empty:
            frames.append(frame)
    if len(frames) == 0:
        return _get_empty_ro_frame(instrument=True)
    if len(frames) == 1:
        return frames[0]
    return gpd.GeoDataFrame(
        pd.concat(frames, ignore_index=True), crs="EPSG:4326"
    ).sort_values("time", kind="stable", ignore_index=True)
