"""
Object schemas for surface objects.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from collections.abc import Mapping
from typing import Annotated, Any

from pydantic import Discriminator, Tag

from .platform import SurfacePlatform
from .point import Point
from .radar import RadarBand, RadarStation
from .station import GroundStation
from .terrain import TerrainMask

AllSurfaceObjects = Point | GroundStation | RadarStation | SurfacePlatform

_PLATFORM_FIELDS = set(SurfacePlatform.model_fields) - set(RadarStation.model_fields)
_RADAR_FIELDS = set(RadarStation.model_fields) - set(SurfacePlatform.model_fields)


def _get_observing_type(value: Any) -> str | None:
    """
    Gets the discriminator of a fixed observing platform: the type its fields
    imply. Data with a `max_range` but no field of only one of the types are of
    a radar station.

    Args:
        value (Any): The platform object or data to validate or serialize.

    Returns:
        str | None: The type, or `None` if it is neither.
    """
    if isinstance(value, RadarStation):
        return "radar"
    if isinstance(value, SurfacePlatform):
        return "platform"
    if not isinstance(value, Mapping):
        return None
    if _PLATFORM_FIELDS.intersection(value):
        return "platform"
    if _RADAR_FIELDS.intersection(value) or "max_range" in value:
        return "radar"
    return "platform"


AllObservingSurfaceObjects = Annotated[
    Annotated[SurfacePlatform, Tag("platform")] | Annotated[RadarStation, Tag("radar")],
    Discriminator(_get_observing_type),
]
"""Surface platforms and radar stations, identified by their fields."""

__all__ = [
    "AllSurfaceObjects",
    "GroundStation",
    "Point",
    "RadarBand",
    "RadarStation",
    "SurfacePlatform",
    "TerrainMask",
]
