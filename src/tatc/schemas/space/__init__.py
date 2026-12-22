"""
Object schemas for space objects.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from collections.abc import Mapping
from typing import Annotated, Any

from pydantic import Discriminator, Tag

from .common_ground_track import CommonGroundTrackConstellation
from .mog import MOGConstellation
from .satellite import Satellite
from .soc import SOCConstellation
from .train import TrainConstellation
from .walker import WalkerConfiguration, WalkerConstellation, WalkerDistribution

_FIELD_TYPES = {
    "delays": "common_ground_track",
    "parallel_axis": "mog",
    "packing_distance": "soc",
    "interval": "train",
    "number_planes": "walker",
    "number_satellites": "walker",
}
"""The type of space object that a field implies, for data that omits its type
(in order: mutual orbiting groups and trains have a number of satellites, too)."""


def _get_space_object_type(value: Any) -> str | None:
    """
    Gets the discriminator of a space object: its `type` or, for data that
    omits it, the type its fields imply (a satellite, if none does).

    Args:
        value (Any): The space object or data to validate or serialize.

    Returns:
        str | None: The type, or `None` if it cannot be determined.
    """
    if not isinstance(value, Mapping):
        return getattr(value, "type", None)
    if isinstance(value.get("type"), str):
        return value["type"]
    for field, object_type in _FIELD_TYPES.items():
        if field in value:
            return object_type
    return "satellite"


AllSpaceObjects = Annotated[
    Annotated[CommonGroundTrackConstellation, Tag("common_ground_track")]
    | Annotated[MOGConstellation, Tag("mog")]
    | Annotated[Satellite, Tag("satellite")]
    | Annotated[SOCConstellation, Tag("soc")]
    | Annotated[TrainConstellation, Tag("train")]
    | Annotated[WalkerConstellation, Tag("walker")],
    Discriminator(_get_space_object_type),
]
"""Space objects, identified by their `type` or, if omitted, by their fields."""

__all__ = [
    "AllSpaceObjects",
    "CommonGroundTrackConstellation",
    "MOGConstellation",
    "SOCConstellation",
    "Satellite",
    "TrainConstellation",
    "WalkerConfiguration",
    "WalkerConstellation",
    "WalkerDistribution",
]
