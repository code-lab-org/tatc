"""
What the planners of responses to events need to know of satellites: their orbits
from the onset of an event, where their instruments see the ground, and in which light.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime, timedelta
from typing import NamedTuple

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs
from skyfield.positionlib import Geocentric

from ..._core.angles import wrap_degrees
from ..._core.ellipsoid import geodetic_to_rectangular
from ..._core.time import shift_time
from ...constants import EARTH_EQUATORIAL_RADIUS, EARTH_MEAN_RADIUS
from ...schemas import (
    ConicalInstrument,
    GeneralPerturbationsOrbit,
    Instrument,
    PointedInstrument,
    Satellite,
)
from ...schemas.instrument.conical import get_cone_ray
from ...schemas.orbit import AllOrbits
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


class View(NamedTuple):
    """
    Where an instrument sees the ground, by the distances (meters) of the edges of its
    swath from the ground track, positive to the left of the direction of motion, and
    in which light.
    """

    low: float
    high: float
    light: SolarLimits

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


def _get_track_over(
    satellite: Satellite, latitude: float, start: datetime
) -> Geocentric:
    """
    Gets the satellite as it first passes a latitude (degrees) after a time, or the
    highest that it reaches, northward and southward.
    """
    element = get_mean_elements(satellite.orbit, start)
    period, _ = element.get_nodal_period_and_day()
    sine = math.sin(math.radians(latitude)) / max(
        math.sin(math.radians(element.inclination)), 1e-9
    )
    north = math.degrees(math.asin(max(-1.0, min(1.0, sine))))
    position = element.arg_of_pericenter + element.mean_anomaly
    return satellite.orbit.to_gp_orbit().get_orbit_track(
        [
            shift_time(
                start, timedelta(seconds=(angle - position) % 360 / 360 * period)
            )
            for angle in (north, 180 - north)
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


def _get_edges(
    instrument: PointedInstrument | ConicalInstrument,
    track: Geocentric,
    altitude: float,
    reach: float,
) -> list[tuple[float, float]]:
    """
    Gets the edges (meters) of the swath of an instrument at each time of a track, of
    the part of its view within a reach (degrees at the center of the Earth) of the
    satellite. None where there is no such part.
    """
    longitudes, latitudes = _project_view(instrument, track)
    rotation = itrs.rotation_at(track.t)
    normals = np.einsum("ij...,j...->i...", rotation, _get_normals(track))
    below = np.einsum("ij...,j...->i...", rotation, track.position.m)
    edges = []
    for k in range(normals.shape[1]):
        ground = geodetic_to_rectangular(longitudes[:, k], latitudes[:, k])
        away = np.degrees(
            np.arccos(
                np.clip(
                    below[:, k]
                    @ ground
                    / np.linalg.norm(ground, axis=0)
                    / np.linalg.norm(below[:, k]),
                    -1,
                    1,
                )
            )
        )
        # the angle from the plane to where a satellite is above the ground
        above = geodetic_to_rectangular(longitudes[:, k], latitudes[:, k], altitude)
        aside = np.arcsin(normals[:, k] @ above / np.linalg.norm(above, axis=0))
        seen = away <= reach
        if not seen.any():
            continue
        # with where the view reaches the limit, between two rays
        crossed = np.flatnonzero(seen[1:] != seen[:-1])
        share = (reach - away[crossed]) / (away[crossed + 1] - away[crossed])
        values = np.concatenate(
            [
                aside[seen],
                aside[crossed] + share * (aside[crossed + 1] - aside[crossed]),
            ]
        )
        edges.append(
            (
                float(values.min()) * EARTH_MEAN_RADIUS,
                float(values.max()) * EARTH_MEAN_RADIUS,
            )
        )
    return edges


def get_views(
    satellite: Satellite,
    instrument_index: int | None,
    latitude: float,
    start: datetime,
    min_elevation_angle: float,
) -> list[View]:
    """
    Gets the views in which a satellite may observe a place at a latitude (degrees), as
    it passes over it after a time: of each of its instruments (or that of an index),
    and, if that differs (as with an angle that varies along the orbit), of passes
    northward and southward.
    """
    indices = (
        range(len(satellite.instruments))
        if instrument_index is None
        else [instrument_index]
    )
    altitude = (
        float(get_mean_elements(satellite.orbit, start).get_semimajor_axis())
        - EARTH_MEAN_RADIUS
    )
    visible = float(compute_earth_central_angle(altitude, min_elevation_angle))
    track = None
    views: list[View] = []
    for index in indices:
        instrument = satellite.get_instrument(index)
        if isinstance(instrument, (PointedInstrument, ConicalInstrument)):
            if track is None:
                track = _get_track_over(satellite, latitude, start)
            # (the field of regard is about the nadir)
            regard = Instrument.get_swath_width(instrument, altitude) / 2
            edges = _get_edges(
                instrument,
                track,
                altitude,
                min(visible, math.degrees(regard / EARTH_MEAN_RADIUS)),
            )
            if len(edges) == 2 and all(
                abs(a - b) <= _SAME_M for a, b in zip(edges[0], edges[1])
            ):
                low, high = (sum(pair) / 2 for pair in zip(edges[0], edges[1]))
                edges = [(low, high)]
        else:
            half = min(
                instrument.get_swath_width(altitude) / 2,
                math.radians(visible) * EARTH_MEAN_RADIUS,
            )
            edges = [(-half, half)]
        light = SolarLimits.of(
            instrument.req_target_sunlit,
            instrument.min_target_solar_elevation,
            instrument.max_target_solar_elevation,
        )
        for low, high in edges:
            view = View(low, high, light)
            if high > low and view not in views:
                views.append(view)
    return views
