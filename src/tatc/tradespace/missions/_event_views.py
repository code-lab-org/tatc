"""
What the planners of responses to events need to know of satellites: their orbits
from the onset of an event, where their instruments see the ground, and in which light.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from datetime import datetime, timedelta
from typing import NamedTuple

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric

from ..._core.angles import wrap_degrees
from ..._core.ellipsoid import geodetic_to_rectangular
from ..._core.time import shift_time, to_utc
from ...constants import (
    EARTH_EQUATORIAL_RADIUS,
    EARTH_MEAN_RADIUS,
    EARTH_ROTATION_RATE,
)
from ...schemas import (
    AttitudeSchedule,
    ConicalInstrument,
    GeneralPerturbationsOrbit,
    GlintAttitude,
    Instrument,
    PointedInstrument,
    Satellite,
    TargetAttitude,
)
from ...schemas.instrument.conical import get_cone_ray
from ...schemas.orbit import AllOrbits
from ...schemas.orbit.gp_elements import GeneralPerturbationsElements
from ...sizing import get_mean_elements
from ...sizing._ground_passes import SolarLimits
from ...sizing.orbits import MAX_ECCENTRICITY
from ...sizing.transfers import DEEP_SPACE_PERIOD_S
from ...utils import compute_argument_of_latitude, compute_earth_central_angle
from ...utils._rays import compute_projected_rays
from ...utils.projection import ViewGeometry

_RAYS = 721
"""The rays across the view of an instrument by which to find its swath."""

_SAME_M = 2e3
"""The most difference (meters) of the edges of swaths taken as the same."""

_FIT_REVOLUTIONS = (1, 1, 15, 15, 15)
"""The revolutions after the onset at which an orbit without drag is matched to one with
it, in turn: more give a more exact mean motion. They are whole ones, after which the
effects of the eccentricity are the same."""


_PASSES = 3
"""The times to find from where a place is seen, each from the lag of the one before."""

_GLINT_PERIOD = timedelta(days=1)
"""The time for which a body that points at the glint of the sun is taken to point as on
the first pass of it, as the orbit and the sun turn."""

Period = tuple[datetime, datetime]
"""A start and an end."""


class View(NamedTuple):
    """
    Where an instrument sees the ground, by the distances (meters) of the edges of its
    swath from the ground track, positive to the left of the direction of motion, and
    when.
    """

    low: float
    high: float
    light: SolarLimits
    """The elevations of the sun at the place between which it is observed."""
    satellite_sunlit: bool | None
    """Whether the satellite must be in sunlight."""
    lag: float
    """The time (seconds) after the instrument sees a place at which the satellite is
    abreast of it, positive if it looks ahead."""
    spread: float
    """The most difference (seconds) of this time from that of a place in the view."""
    periods: tuple[Period, ...]
    """The periods in which the instrument sees there."""
    is_varied: bool
    """Whether the instrument may see a place at one time of the day and not at another,
    from the same place in the orbit, for other reasons than these."""

    @property
    def width(self) -> float:
        """The width (meters) of the swath."""
        return self.high - self.low

    @property
    def offset(self) -> float:
        """The distance (meters) of its center from the ground track."""
        return (self.high + self.low) / 2


def _wrap_half(angles: npt.ArrayLike) -> npt.NDArray:
    """Wraps angles to [-180, 180) degrees."""
    return (np.asarray(angles) + 180) % 360 - 180


def _get_normals(track: Geocentric) -> npt.NDArray:
    """Gets the unit normals of the orbit plane, to the left of the motion."""
    normals = np.cross(track.position.m, track.velocity.m_per_s, axis=0)
    return normals / np.linalg.norm(normals, axis=0)


def release_orbit(orbit: AllOrbits, start: datetime) -> AllOrbits | None:
    """
    Gets the orbit that a satellite follows from a time as it does with a maneuver,
    which is planned without drag: from where it is at that time (with the drag until
    then, or maintained on its repeat ground track), without drag, a repeat cycle, or
    later element sets.

    An orbit that is so already, or from which no maneuver can be planned (eccentric or
    high), is returned as it is, and `None` if it has decayed by then.
    """
    flown = orbit.to_gp_orbit()
    active = flown.elements[flown.get_element_index(start)]
    if (
        active.eccentricity > MAX_ECCENTRICITY
        or active.get_orbit_period().total_seconds() >= DEEP_SPACE_PERIOD_S
    ):
        return orbit
    follows = flown.repeat_cycle is None and (flown.remove_drag or not active.has_drag)
    if follows and len(flown.elements) == 1:
        return orbit
    flown = GeneralPerturbationsOrbit(
        elements=[active],
        remove_drag=flown.remove_drag,
        repeat_cycle=flown.repeat_cycle,
    )
    if follows:
        return flown
    # match the position, plane, and mean motion of an orbit without drag
    element = get_mean_elements(flown, start)
    for revolutions in _FIT_REVOLUTIONS:
        seconds = revolutions * element.get_nodal_period_and_day()[0]
        times = [start, shift_time(start, timedelta(seconds=seconds))]
        tracks = [
            item.get_orbit_track(times)
            for item in (flown, GeneralPerturbationsOrbit(elements=[element]))
        ]
        if not np.all(
            np.linalg.norm(tracks[0].position.m, axis=0) > EARTH_EQUATORIAL_RADIUS
        ):
            return None
        normals = [_get_normals(track) for track in tracks]
        tilts = [np.degrees(np.arccos(normal[2, 0])) for normal in normals]
        nodes = [
            np.degrees(np.arctan2(normal[0, 0], -normal[1, 0])) for normal in normals
        ]
        ahead = _wrap_half(
            np.subtract(
                *(
                    compute_argument_of_latitude(
                        track.position.m, track.velocity.m_per_s
                    )
                    for track in tracks
                )
            )
        )
        element = element.model_copy(
            update={
                "inclination": element.inclination + float(tilts[0] - tilts[1]),
                "ra_of_asc_node": wrap_degrees(
                    element.ra_of_asc_node + float(nodes[0] - nodes[1])
                ),
                "mean_anomaly": wrap_degrees(element.mean_anomaly + float(ahead[0])),
                "mean_motion": element.mean_motion
                + float(_wrap_half(ahead[1] - ahead[0])) / seconds,
            }
        )
    return GeneralPerturbationsOrbit(elements=[element], remove_drag=True)


def _get_periods(
    attitude: object, start: datetime, end: datetime
) -> list[tuple[object, list[Period]]]:
    """
    Gets the attitudes of a satellite from a start to an end, each with the periods in
    which the satellite observes in it, and in which it points about the same way as it
    passes a latitude.
    """
    if isinstance(attitude, AttitudeSchedule):
        parts: list[tuple[object, list[Period]]] = []
        starts = [to_utc(segment.start) for segment in attitude.segments]
        for k, segment in enumerate(attitude.segments):
            first = start if k == 0 else max(start, starts[k])
            last = end if k == len(starts) - 1 else min(end, starts[k + 1])
            if first >= last or not segment.observing:
                continue
            for item, periods in _get_periods(segment.attitude, first, last):
                # (an attitude may return, as of a satellite that yaws by turns)
                same = None
                if not isinstance(item, GlintAttitude):
                    same = next((part for part in parts if part[0] == item), None)
                if same is None:
                    parts.append((item, periods))
                else:
                    same[1].extend(periods)
        return parts
    if not isinstance(attitude, GlintAttitude):
        return [(attitude, [(start, end)])]
    parts = []
    while start < end:
        after = min(shift_time(start, _GLINT_PERIOD), end)
        parts.append((attitude, [(start, after)]))
        start = after
    return parts


def _get_track_over(
    element: GeneralPerturbationsElements,
    latitude: float,
    start: datetime,
    lags: Sequence[float] = (0.0, 0.0),
) -> Geocentric:
    """
    Gets a satellite in the orbit of an element without drag as it first passes a
    latitude (degrees) after a time, or the highest that it reaches, northward and
    southward, or by some lags (seconds) before.
    """
    orbit = GeneralPerturbationsOrbit(elements=[element], remove_drag=True)
    element = get_mean_elements(orbit, start)
    period, _ = element.get_nodal_period_and_day()
    sine = math.sin(math.radians(latitude)) / max(
        math.sin(math.radians(element.inclination)), 1e-9
    )
    north = math.degrees(math.asin(max(-1.0, min(1.0, sine))))
    position = element.arg_of_pericenter + element.mean_anomaly
    return orbit.get_orbit_track(
        [
            shift_time(
                start,
                timedelta(seconds=(angle - position) % 360 / 360 * period - lag),
            )
            for angle, lag in zip((north, 180 - north), lags)
        ]
    )


def _project_view(
    instrument: PointedInstrument | ConicalInstrument, track: Geocentric
) -> npt.NDArray:
    """
    Gets the longitudes and latitudes (degrees) on the ground of rays across the view
    of an instrument at each time of a track (a shape of 2, the rays, and the times).
    """
    if isinstance(instrument, ConicalInstrument):
        rays = np.array(
            [
                get_cone_ray(instrument.cone_angle, azimuth)
                for azimuth in instrument.scan_center_azimuth
                + np.linspace(-1, 1, _RAYS) * instrument.scan_half_width
            ]
        )
        return compute_projected_rays(
            track,
            instrument.view_frame,
            0,
            0,
            rays[:, :1],
            rays[:, 1:],
            angles=np.zeros(_RAYS),
        )[:2]
    # the line across the track through the center of the view, which observes a place
    # as it sweeps over it
    field = min(instrument.cross_track_field_of_view, 179.9)
    roll, pitch = instrument.get_roll_angle(track), instrument.get_pitch_angle(track)
    if ViewGeometry(instrument.view_geometry).is_scan:
        return compute_projected_rays(
            track,
            instrument.view_frame,
            0,
            0,
            np.linspace(-0.5, 0.5, _RAYS)[:, np.newaxis] * field + roll,
            angles=np.zeros(_RAYS),
            tilt_angle=pitch,
        )[:2]
    return compute_projected_rays(
        track,
        instrument.view_frame,
        field,
        0,
        roll,
        pitch,
        angles=np.degrees(np.arccos(np.linspace(-1, 1, _RAYS))),
    )[:2]


_Edges = tuple[float, float, float, float]
"""The edges (meters) of a swath, and its lag and spread (seconds, see `View`)."""


class _Reach(NamedTuple):
    """How far from a satellite an instrument may see (degrees about the center of the
    Earth)."""

    around: float
    """The farthest in any direction."""
    aside: float
    """The farthest from the ground track, where a pass lasts as long as it must."""


def _get_reach(
    instrument: Instrument,
    element: GeneralPerturbationsElements,
    min_elevation_angle: float,
) -> _Reach | None:
    """
    Gets how far an instrument may see: within its field of regard (about the nadir),
    from where a satellite is above the least elevation angle, and aside of the track
    for no less than its least access time. `None` if it sees nowhere for as long.
    """
    altitude = float(element.get_semimajor_axis()) - EARTH_MEAN_RADIUS
    around = min(
        float(compute_earth_central_angle(altitude, min_elevation_angle)),
        math.degrees(
            Instrument.get_swath_width(instrument, altitude) / 2 / EARTH_MEAN_RADIUS
        ),
    )
    # the motion relative to the ground, which turns with the Earth
    rate = 360 / element.get_nodal_period_and_day()[0] - math.degrees(
        EARTH_ROTATION_RATE
    ) * math.cos(math.radians(element.inclination))
    half = instrument.min_access_time.total_seconds() / 2 * rate
    if half >= around:
        return None
    share = math.cos(math.radians(around)) / math.cos(math.radians(half))
    return _Reach(around, math.degrees(math.acos(min(share, 1.0))))


def _get_lags(
    above: npt.NDArray, axes: tuple[npt.NDArray, npt.NDArray], rate: float
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Gets the times (seconds) after which a satellite is abreast of places (unit
    vectors), and the places then, which turn with the Earth, by the axes toward the
    satellite and along its motion, and its rate (radians per second).
    """
    lags = np.zeros(above.shape[1])
    turned = above
    for _ in range(4):
        angles = EARTH_ROTATION_RATE * lags
        turned = np.array(
            [
                np.cos(angles) * above[0] - np.sin(angles) * above[1],
                np.sin(angles) * above[0] + np.cos(angles) * above[1],
                above[2],
            ]
        )
        lags = np.arctan2(axes[1] @ turned, axes[0] @ turned) / rate
    return lags, turned


def _get_edges(
    instrument: PointedInstrument | ConicalInstrument,
    track: Geocentric,
    element: GeneralPerturbationsElements,
    reach: _Reach,
) -> list[_Edges | None]:
    """
    Gets the edges (meters) of the swath of an instrument at each time of a track, of
    the part of its view within its reach, and its lag and spread (see `View`), or
    `None` where there is no such part.
    """
    altitude = float(element.get_semimajor_axis()) - EARTH_MEAN_RADIUS
    rate = 2 * math.pi / element.get_nodal_period_and_day()[0]
    longitudes, latitudes = _project_view(instrument, track)
    rotation = itrs.rotation_at(track.t)
    normals = np.einsum("ij...,j...->i...", rotation, _get_normals(track))
    below = np.einsum("ij...,j...->i...", rotation, track.position.m)
    below = below / np.linalg.norm(below, axis=0)
    edges: list[_Edges | None] = []
    for k in range(normals.shape[1]):
        # (the places seen, and where a satellite is above them)
        ground, above = (
            places / np.linalg.norm(places, axis=0)
            for places in (
                geodetic_to_rectangular(longitudes[:, k], latitudes[:, k], height)
                for height in (0.0, altitude)
            )
        )
        away = np.degrees(np.arccos(np.clip(below[:, k] @ ground, -1, 1)))
        # the angle from the plane when the satellite is abreast, as it is planned to be
        lags, turned = _get_lags(
            above, (below[:, k], np.cross(normals[:, k], below[:, k])), rate
        )
        aside = np.degrees(np.arcsin(np.clip(normals[:, k] @ turned, -1, 1)))
        beyond = np.maximum(away - reach.around, np.abs(aside) - reach.aside)
        seen = beyond <= 0
        if not seen.any():
            edges.append(None)
            continue
        # with where the view reaches the limit, between two rays
        crossed = np.flatnonzero(seen[1:] != seen[:-1])
        share = beyond[crossed] / (beyond[crossed] - beyond[crossed + 1])
        values = np.radians(
            np.concatenate(
                [
                    aside[seen],
                    aside[crossed] + share * (aside[crossed + 1] - aside[crossed]),
                ]
            )
        )
        edges.append(
            (
                float(values.min()) * EARTH_MEAN_RADIUS,
                float(values.max()) * EARTH_MEAN_RADIUS,
                float(lags[seen].max() + lags[seen].min()) / 2,
                float(lags[seen].max() - lags[seen].min()) / 2,
            )
        )
    return edges


def _find_edges(
    satellite: Satellite,
    index: int,
    latitude: float,
    start: datetime,
    element: GeneralPerturbationsElements,
    min_elevation_angle: float,
) -> list[_Edges]:
    """
    Gets the edges (meters) of the swaths of an instrument of a satellite as it passes a
    latitude (degrees) after a time, and their lag and spread (see `View`): one, or two
    of passes northward and southward, if they differ.
    """
    instrument = satellite.get_instrument(index)
    reach = _get_reach(instrument, element, min_elevation_angle)
    if reach is None:
        return []
    half = math.radians(reach.aside) * EARTH_MEAN_RADIUS
    if not isinstance(instrument, (PointedInstrument, ConicalInstrument)):
        return [(-half, half, 0.0, 0.0)]
    # from where the satellite sees the place, before it passes it or after, as it may
    # point elsewhere there
    lags = [0.0, 0.0]
    for _ in range(_PASSES):
        found = _get_edges(
            instrument, _get_track_over(element, latitude, start, lags), element, reach
        )
        lags = [lag if item is None else item[2] for item, lag in zip(found, lags)]
    edges = [item for item in found if item is not None]
    if len(edges) == 2 and all(
        abs(a - b) <= _SAME_M for a, b in zip(edges[0][:2], edges[1][:2])
    ):
        low, high, lag, _ = (sum(pair) / 2 for pair in zip(*edges))
        edges = [(low, high, lag, max(edges[0][3], edges[1][3]))]
    if isinstance(satellite.attitude, (TargetAttitude, GlintAttitude)):
        # (where the body points depends on more than the place in the orbit)
        period = element.get_nodal_period_and_day()[0]
        edges.append((-half, half, 0.0, reach.around / 360 * period))
    return edges


def get_views(
    satellite: Satellite,
    instrument_index: int | None,
    latitude: float,
    period: Period,
    min_elevation_angle: float,
) -> list[View]:
    """
    Gets the views in which a satellite may observe a place at a latitude (degrees), as
    it passes over it in a period: of each of its instruments (or that of an index), in
    each of its attitudes, and, if that differs (as with an angle that varies along the
    orbit), of passes northward and southward.
    """
    indices = (
        range(len(satellite.instruments))
        if instrument_index is None
        else [instrument_index]
    )
    element = get_mean_elements(satellite.orbit, period[0])
    views: list[View] = []
    for attitude, periods in _get_periods(satellite.attitude, *period):
        pointed = satellite.model_copy(update={"attitude": attitude})
        for index in indices:
            instrument = satellite.instruments[index]
            for low, high, lag, spread in _find_edges(
                pointed,
                index,
                latitude,
                periods[0][0],
                element,
                min_elevation_angle,
            ):
                view = View(
                    low,
                    high,
                    SolarLimits.of(
                        instrument.req_target_sunlit,
                        instrument.min_target_solar_elevation,
                        instrument.max_target_solar_elevation,
                    ),
                    instrument.req_self_sunlit,
                    lag,
                    spread,
                    tuple(periods),
                    instrument.min_target_glint_angle is not None
                    or instrument.max_target_glint_angle is not None
                    or isinstance(attitude, (TargetAttitude, GlintAttitude)),
                )
                if high > low and view not in views:
                    views.append(view)
    return views
