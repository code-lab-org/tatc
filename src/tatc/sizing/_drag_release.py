"""
The orbit without drag that a satellite follows from a time at which it was still in
one with drag, or maintained on its repeat ground track.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np
import numpy.typing as npt
from skyfield.positionlib import Geocentric

from .._core.angles import wrap_degrees
from .._core.time import shift_time
from ..constants import EARTH_EQUATORIAL_RADIUS
from ..schemas.orbit import GeneralPerturbationsOrbit
from ..schemas.orbit.gp_elements import GeneralPerturbationsElements
from ..utils.orbital import compute_argument_of_latitude

_FIT_REVOLUTIONS = (1, 1, 15, 15, 15)
"""The revolutions after the time at which an orbit without drag is matched to one with
it, in turn: more give a more exact mean motion. They are whole ones, after which the
effects of the eccentricity are the same."""


def _wrap_half(angles: npt.ArrayLike) -> npt.NDArray:
    """Wraps angles to [-180, 180) degrees."""
    return (np.asarray(angles) + 180) % 360 - 180


def get_normals(track: Geocentric) -> npt.NDArray:
    """Gets the unit normals of the orbit plane, to the left of the motion."""
    normals = np.cross(track.position.m, track.velocity.m_per_s, axis=0)
    return normals / np.linalg.norm(normals, axis=0)


def fit_without_drag(
    orbit: GeneralPerturbationsOrbit,
    element: GeneralPerturbationsElements,
    start: datetime,
) -> GeneralPerturbationsElements | None:
    """
    Fits an element without drag, whose epoch is a time, to an orbit of one element
    from then: its position, plane, and mean motion over a day. `None` if the orbit has
    decayed by then.
    """
    for revolutions in _FIT_REVOLUTIONS:
        seconds = revolutions * element.get_nodal_period_and_day()[0]
        times = [start, shift_time(start, timedelta(seconds=seconds))]
        tracks = [
            item.get_orbit_track(times)
            for item in (orbit, GeneralPerturbationsOrbit(elements=[element]))
        ]
        if not np.all(
            np.linalg.norm(tracks[0].position.m, axis=0) > EARTH_EQUATORIAL_RADIUS
        ):
            return None
        normals = [get_normals(track) for track in tracks]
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
    return element
