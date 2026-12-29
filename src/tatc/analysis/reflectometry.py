"""
Methods to collect the reflections of GNSS reflectometry receivers: the
specular points where the signals of navigation satellites reflect from the
Earth's surface toward them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta

import geopandas as gpd
import numpy as np
import pandas as pd

from ..constants import EARTH_POLAR_RADIUS
from .._core.ellipsoid import (
    compute_reflection_point,
    get_surface_normal,
    itrs_rotation,
    rectangular_to_geodetic,
)
from .._core.frames import NadirReference, VelocityFrame, compute_nadir_axes
from .._core.time import check_time_window, get_elapsed_time, to_time_from_offsets
from ..schemas import ReflectometryReceiver, Satellite
from ._frames import FLOAT, OBJECT, STRING, TIME, build_empty_frame
from ._inputs import check_satellites, get_sounder_indices

_CHUNK = 21600
"""The most times of the analysis propagated at once."""

_COLUMNS = {
    "time": TIME,
    "receiver": STRING,
    "instrument": STRING,
    "transmitter": STRING,
    "antenna": STRING,
    **dict.fromkeys(
        [
            "incidence_angle",
            "receiver_range",
            "transmitter_range",
            "off_nadir_angle",
            "azimuth",
            "gain",
            "range_corrected_gain",
        ],
        FLOAT,
    ),
}


def _get_empty_reflections() -> gpd.GeoDataFrame:
    """
    Gets an empty data frame of reflections.
    """
    return build_empty_frame({**_COLUMNS, "geometry": OBJECT})


def _get_body_axes(satellite: Satellite, track) -> tuple[np.ndarray, ...]:
    """
    Gets a satellite's Earth-fixed positions and the axes of its body (see
    `tatc._core.frames.compute_nadir_axes`): those of its attitude, if any, or
    otherwise its nadir axis toward the Earth's center, its forward axis along
    the inertial velocity, and its starboard axis completing them.

    Args:
        satellite (Satellite): The satellite.
        track (skyfield.positionlib.Geocentric): Its orbit track.

    Returns:
        tuple[numpy.ndarray, ...]: The positions (meters) and the forward,
            starboard, and nadir unit vectors (each of shape (3, N)).
    """
    position, nadir, forward, left = compute_nadir_axes(
        track, VelocityFrame.INERTIAL, NadirReference.GEOCENTRIC, satellite.attitude
    )
    return position, forward, -left, nadir


def _get_candidates(
    receiver: ReflectometryReceiver,
    body: tuple[np.ndarray, ...],
    transmitters_itrs: list[np.ndarray],
    observing: np.ndarray,
) -> dict[str, np.ndarray]:
    """
    Gets the reflections of a receiver from each transmitter at each time
    of a chunk at which it observes that its thresholds allow (before choosing
    those it tracks).

    Args:
        receiver (ReflectometryReceiver): The receiver.
        body (tuple[numpy.ndarray, ...]): The Earth-fixed positions (meters,
            shape (3, N)) of its satellite and the axes of the satellite's body
            (see `_get_body_axes`).
        transmitters_itrs (list[numpy.ndarray]): Each transmitter's
            Earth-fixed positions.
        observing (numpy.ndarray): Whether the receiver observes at each time
            (see `tatc.schemas.Instrument.is_observing`).

    Returns:
        dict[str, numpy.ndarray]: The time and transmitter indices of each
            reflection and its attributes.
    """
    # pylint: disable=too-many-locals
    receiver_itrs, *axes = body
    receiver_radius = np.linalg.norm(receiver_itrs, axis=0)
    receiver_horizon = np.arccos(np.minimum(EARTH_POLAR_RADIUS / receiver_radius, 1))
    parts: dict[str, list[np.ndarray]] = {}
    for index, transmitter in enumerate(transmitters_itrs):
        transmitter_radius = np.linalg.norm(transmitter, axis=0)
        # a surface point (of the polar radius, as a bound) sees both
        separation = np.arccos(
            np.clip(
                np.einsum("ij,ij->j", receiver_itrs, transmitter)
                / (receiver_radius * transmitter_radius),
                -1,
                1,
            )
        )
        times = np.flatnonzero(
            observing
            & (
                separation
                < receiver_horizon
                + np.arccos(np.minimum(EARTH_POLAR_RADIUS / transmitter_radius, 1))
            )
        )
        if len(times) == 0:
            continue
        rx = receiver_itrs[:, times]
        tx = transmitter[:, times]
        point = compute_reflection_point(rx, tx)
        # without reflections that the Earth blocks
        seen = np.isfinite(point[0])
        times, rx, tx, point = times[seen], rx[:, seen], tx[:, seen], point[:, seen]
        longitude, latitude, _ = rectangular_to_geodetic(point)
        normal = get_surface_normal(longitude, latitude)
        to_receiver = rx - point
        receiver_range = np.linalg.norm(to_receiver, axis=0)
        transmitter_range = np.linalg.norm(tx - point, axis=0)
        cosine = np.einsum("ij,ij->j", to_receiver, normal) / receiver_range
        incidence = np.degrees(np.arccos(np.clip(cosine, -1, 1)))
        # the direction toward the specular point in the body
        forward, starboard, nadir = (
            np.einsum("ij,ij->j", axis[:, times], -to_receiver) / receiver_range
            for axis in axes
        )
        off_nadir = np.degrees(np.arccos(np.clip(nadir, -1, 1)))
        azimuth = np.degrees(np.arctan2(starboard, forward)) % 360
        gain, antenna = receiver.get_gain(off_nadir, azimuth)
        corrected = (
            10 ** (gain / 10) / (receiver_range**2 * transmitter_range**2) * 1e27
        )
        kept = (incidence <= receiver.max_incidence_angle) & (
            corrected >= receiver.min_range_corrected_gain
        )
        for key, value in {
            "time": times,
            "transmitter": np.full(len(times), index),
            "longitude": longitude,
            "latitude": latitude,
            "incidence_angle": incidence,
            "receiver_range": receiver_range,
            "transmitter_range": transmitter_range,
            "off_nadir_angle": off_nadir,
            "azimuth": azimuth,
            "antenna": antenna,
            "gain": gain,
            "range_corrected_gain": corrected,
        }.items():
            parts.setdefault(key, []).append(value[kept])
    return {key: np.concatenate(value) for key, value in parts.items()}


def _select_tracked(candidates: dict[str, np.ndarray], limit: int | None) -> np.ndarray:
    """
    Selects the reflections tracked at each time: the `limit` of the greatest
    range-corrected gain (ties to the earlier transmitter), or every one for a
    `limit` of `None`.

    Returns:
        numpy.ndarray: The indices of the reflections tracked, by time.
    """
    order = np.lexsort(
        (
            candidates["transmitter"],
            -candidates["range_corrected_gain"],
            candidates["time"],
        )
    )
    if limit is None:
        return order
    times = candidates["time"][order]
    first = np.searchsorted(times, times, side="left")
    rank = np.arange(len(times)) - first
    return order[rank < limit]


def collect_reflections(
    receivers: Satellite | list[Satellite],
    transmitters: Satellite | list[Satellite],
    start: datetime,
    end: datetime,
    instrument_index: int | None = None,
    time_step: timedelta = timedelta(seconds=1),
) -> gpd.GeoDataFrame:
    """
    Collects the reflections tracked by the GNSS reflectometry receivers that
    satellites carry (see `tatc.schemas.ReflectometryReceiver`): at each time
    step, the specular points on the WGS 84 ellipsoid (see
    `tatc.utils.compute_reflection_point`) of the signals of the transmitters
    that both the receiver and the transmitter see above the horizon there,
    within the receiver's largest incidence angle and least range-corrected
    gain, of which each receiver tracks the `max_reflections` (if any) of the
    greatest range-corrected gain. The receivers' antennas are fixed in the
    bodies of their satellites, whose axes are those of a satellite's attitude
    (such as a roll held for days, in an `tatc.schemas.AttitudeSchedule`) or,
    without one, its nadir frame of the inertial velocity (with a geocentric
    nadir); give an attitude's `velocity_frame` as `inertial` for a roll from
    that frame, as an `tatc.schemas.Attitude` is by default in the Earth-fixed
    velocity frame. The receivers record no reflections in the blind intervals
    or in the non-observing segments of their satellites' attitudes (see
    `tatc.schemas.Instrument.is_observing`). The transmitters are given: for
    example, the satellites of the catalog's navigation systems of a receiver's
    `constellations` (see `tatc.catalog.get_transmitters`), or those of current
    element sets.

    Args:
        receivers (Satellite | list[Satellite]): The satellites that carry the
            reflectometry receivers.
        transmitters (Satellite | list[Satellite]): The satellites whose
            signals are reflected.
        start (datetime.datetime): The start of the analysis.
        end (datetime.datetime): The end of the analysis (exclusive).
        instrument_index (int | None): The index of the reflectometry
            receiver on each satellite, or `None` (by default) for every one
            it carries.
        time_step (datetime.timedelta): The time step of the reflections.

    Returns:
        geopandas.GeoDataFrame: A row for each reflection, sorted by time,
        with columns:

        - `time`: the time of the reflection (UTC)
        - `receiver` and `instrument`: the names of the receiving satellite
          and of its receiver
        - `transmitter`: the name of the transmitting satellite
        - `antenna`: the antenna that receives it
        - `geometry`: the specular point
        - `incidence_angle`: the angle of incidence there (degrees)
        - `receiver_range` and `transmitter_range`: the distances from it to
          the two satellites (meters)
        - `off_nadir_angle` and `azimuth`: its direction in the receiver's
          body (degrees)
        - `gain`: the antenna's gain toward the specular point (dBi)
        - `range_corrected_gain`: the linear gain over the squares of the two
          ranges, times 10^27
    """
    # pylint: disable=too-many-positional-arguments
    receivers = check_satellites(receivers, "receivers")
    transmitters = check_satellites(transmitters, "transmitters")
    check_time_window(start, end)
    if time_step <= timedelta(0):
        raise ValueError("the time step is positive")
    # each receiver by its index in the list (names need not be distinct)
    members = [
        (number, satellite, index, satellite.instruments[index])
        for number, satellite in enumerate(receivers)
        for index in get_sounder_indices(
            satellite, instrument_index, ReflectometryReceiver
        )
    ]
    if not members:
        return _get_empty_reflections()
    # (counted by whole microseconds, as rounding could add one at the end)
    count = -(-get_elapsed_time(start, end) // time_step)
    offsets = time_step.total_seconds() * np.arange(count)
    frames = []
    for begin in range(0, len(offsets), _CHUNK):
        chunk = offsets[begin : begin + _CHUNK]
        t = to_time_from_offsets(start, chunk)
        rotation = itrs_rotation(t)
        transmitters_itrs = [
            np.einsum(
                "ijn,jn->in",
                rotation,
                transmitter.orbit.to_gp_orbit().get_orbit_track_at_time(t).position.m,
            )
            for transmitter in transmitters
        ]
        tracks, bodies = {}, {}
        for number, satellite, index, receiver in members:
            if number not in bodies:
                tracks[number] = satellite.orbit.to_gp_orbit().get_orbit_track_at_time(
                    t
                )
                bodies[number] = _get_body_axes(satellite, tracks[number])
            # none in the blind intervals and non-observing segments of the
            # satellite's attitude
            candidates = _get_candidates(
                receiver,
                bodies[number],
                transmitters_itrs,
                satellite.get_instrument(index).is_observing(tracks[number]),
            )
            if not candidates:
                continue
            kept = _select_tracked(candidates, receiver.max_reflections)
            frames.append(
                pd.DataFrame(
                    {
                        "time": pd.Timestamp(start)
                        + pd.to_timedelta(chunk[candidates["time"][kept]], unit="s"),
                        "receiver": satellite.name,
                        "instrument": receiver.name,
                        "transmitter": np.array(
                            [transmitter.name for transmitter in transmitters],
                            dtype=object,
                        )[candidates["transmitter"][kept]],
                        "antenna": np.array(
                            [antenna.name for antenna in receiver.antennas],
                            dtype=object,
                        )[candidates["antenna"][kept]],
                        **{
                            key: candidates[key][kept]
                            for key, kind in _COLUMNS.items()
                            if kind == FLOAT
                        },
                        "longitude": candidates["longitude"][kept],
                        "latitude": candidates["latitude"][kept],
                    }
                )
            )
    if not frames:
        return _get_empty_reflections()
    frame = pd.concat(frames, ignore_index=True)
    frame["time"] = frame["time"].dt.tz_convert("UTC").astype(TIME)
    return gpd.GeoDataFrame(
        frame.drop(columns=["longitude", "latitude"]),
        geometry=gpd.points_from_xy(frame["longitude"], frame["latitude"]),
        crs="EPSG:4326",
    ).sort_values(["time", "receiver"], kind="stable", ignore_index=True)
