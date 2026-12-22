"""
Object schemas for orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from collections.abc import Mapping
from typing import Annotated, Any

from pydantic import Discriminator, Tag

from ... import constants, utils
from .circular import CircularOrbit
from .geosynchronous import GeosynchronousOrbit
from .gp import GeneralPerturbationsOrbit
from .keplerian import KeplerianOrbit
from .molniya import MolniyaOrbit
from .precessing import PrecessingOrbit
from .repeat_ground_track import AscendingNode, RepeatGroundTrackOrbit
from .sun_synchronous import SunSynchronousOrbit
from .tundra import TundraOrbit
from .two_line_elements import TwoLineElements

_FIELD_TYPES = {
    "elements": "gp",
    "tle": "tle",
    "revolutions": "repeat",
    "semimajor_axis": "keplerian",
    "longitude": "geosynchronous",
    "local_time_period": "precessing",
    "equator_crossing_time": "sso",
}
"""The type of orbit that a field implies, for data that omits its type."""

_MAX_MOLNIYA_PERIGEE_ALTITUDE = (
    utils.orbital.mean_motion_to_semimajor_axis(720 / constants.EARTH_SIDEREAL_DAY_S)
    - constants.EARTH_MEAN_RADIUS
)
"""The altitude (meters) of a circular orbit of half a sidereal day, above which
a perigee is that of a Tundra orbit."""


def _get_orbit_type(value: Any) -> str | None:
    """
    Gets the discriminator of an orbit: its `type` or, for data that omits it,
    the type its fields imply (a circular orbit, if none does).

    Args:
        value (Any): The orbit object or data to validate or serialize.

    Returns:
        str | None: The type, or `None` if it cannot be determined.
    """
    if not isinstance(value, Mapping):
        return getattr(value, "type", None)
    if isinstance(value.get("type"), str):
        return value["type"]
    for field, orbit_type in _FIELD_TYPES.items():
        if field in value:
            return orbit_type
    if "perigee_altitude" in value:
        try:
            is_tundra = float(value["perigee_altitude"]) > _MAX_MOLNIYA_PERIGEE_ALTITUDE
        except (TypeError, ValueError):
            is_tundra = False
        return "tundra" if is_tundra else "molniya"
    return "circular"


AllOrbits = Annotated[
    Annotated[CircularOrbit, Tag("circular")]
    | Annotated[GeneralPerturbationsOrbit, Tag("gp")]
    | Annotated[GeosynchronousOrbit, Tag("geosynchronous")]
    | Annotated[KeplerianOrbit, Tag("keplerian")]
    | Annotated[MolniyaOrbit, Tag("molniya")]
    | Annotated[PrecessingOrbit, Tag("precessing")]
    | Annotated[RepeatGroundTrackOrbit, Tag("repeat")]
    | Annotated[SunSynchronousOrbit, Tag("sso")]
    | Annotated[TundraOrbit, Tag("tundra")]
    | Annotated[TwoLineElements, Tag("tle")],
    Discriminator(_get_orbit_type),
]
"""Orbits, identified by their `type` or, if omitted, by their fields."""

__all__ = [
    "AllOrbits",
    "AscendingNode",
    "CircularOrbit",
    "GeneralPerturbationsOrbit",
    "GeosynchronousOrbit",
    "KeplerianOrbit",
    "MolniyaOrbit",
    "PrecessingOrbit",
    "RepeatGroundTrackOrbit",
    "SunSynchronousOrbit",
    "TundraOrbit",
    "TwoLineElements",
]
