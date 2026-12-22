"""
Object schemas for catalog systems: satellite programs, radar networks, and
surface networks, in configurations validated against reference data (such as
the element sets of satellites, or the metadata of stations), and the platforms
built from them, gathered from the modules that define them: systems
(`tatc.catalog.systems`), networks (`tatc.catalog.networks`), and their
configurations (`tatc.catalog.system_configurations`). The orbits of satellite
systems are in `tatc.catalog.system_orbits`. Their records are those of
instrument entries (`tatc.catalog.records`), and their standard is
`tatc.catalog.system_standard`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Annotated, Any

from pydantic import Field, TypeAdapter

from .networks import GroundNetwork, RadarNetwork, StationTable, SurfaceNetwork
from .system_configurations import (
    GroundConfiguration,
    OrbitConfiguration,
    RadarConfiguration,
    SurfaceConfiguration,
)
from .systems import SatelliteSystem, Spacecraft, SystemEntry

__all__ = [
    "AnySystem",
    "GroundConfiguration",
    "GroundNetwork",
    "OrbitConfiguration",
    "RadarConfiguration",
    "RadarNetwork",
    "SatelliteSystem",
    "Spacecraft",
    "StationTable",
    "SurfaceConfiguration",
    "SurfaceNetwork",
    "SystemEntry",
    "parse_system",
]


AnySystem = Annotated[
    SatelliteSystem | RadarNetwork | SurfaceNetwork | GroundNetwork,
    Field(discriminator="system_class"),
]
"""A catalog system, by its `system_class`."""


_SYSTEM_ADAPTER: TypeAdapter[
    SatelliteSystem | RadarNetwork | SurfaceNetwork | GroundNetwork
] = TypeAdapter(AnySystem)


def parse_system(data: Mapping[str, Any]) -> SystemEntry:
    """
    Parses a system as the schema of its class: a `SatelliteSystem`, a
    `RadarNetwork`, a `SurfaceNetwork`, or a `GroundNetwork`.

    Args:
        data (Mapping[str, Any]): The system's fields.

    Returns:
        SystemEntry: The system.

    Raises:
        pydantic.ValidationError: If the data are not of a valid system.
    """
    return _SYSTEM_ADAPTER.validate_python(data)
