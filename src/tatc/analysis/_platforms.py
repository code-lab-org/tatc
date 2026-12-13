"""
The kinds of observing platforms that analyses take (satellites, aircraft,
fixed surface platforms, and radar stations), and how their results name them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

from pydantic import BaseModel

from ..schemas import Aircraft, RadarStation, Satellite, SurfacePlatform


@dataclass(frozen=True)
class PlatformKind:
    """
    A kind of observing platform, and how analyses name it.

    Attributes:
        schema (type): The schema of platforms of this kind.
        column (str): The column that names a platform in results.
        label (str): The kind, as named in errors.
        argument (str): The argument that takes platforms of this kind in
            the analyses of a single kind (such as `collect_ground_track`).
        fixed (bool): `True` if platforms of this kind do not move in the
            Earth-fixed frame, so that their footprints do not change with
            time (and may be collected without times).
        instrumented (bool): `True` if platforms of this kind carry
            instruments (`instruments`), `False` if a platform is itself the
            instrument (as a radar station is).
        default_elevation (Callable[[Any], float] | None): Gets the elevation
            (meters above the WGS 84 ellipsoid) at which to compute a
            platform's footprints if none is given, or `None` if one is
            required.
    """

    schema: type[BaseModel]
    column: str
    label: str
    argument: str
    fixed: bool = False
    instrumented: bool = True
    default_elevation: Callable[[Any], float] | None = None


def _get_ellipsoid_elevation(_: Any) -> float:
    """
    Gets the default elevation of the footprints of a moving platform (a
    satellite or an aircraft): the WGS 84 ellipsoid (zero), without a model
    of the terrain below it.

    Args:
        _ (Any): The platform.

    Returns:
        float: zero
    """
    return 0.0


def _get_ground_elevation(platform: Any) -> float:
    """
    Gets the default elevation of the footprints of a fixed surface
    platform: the ground below it (its `elevation`).

    Args:
        platform (Any): The platform.

    Returns:
        float: the ground elevation (meters)
    """
    return platform.elevation


SATELLITE = PlatformKind(
    Satellite,
    "satellite",
    "satellite",
    "satellites",
    default_elevation=_get_ellipsoid_elevation,
)
AIRCRAFT = PlatformKind(
    Aircraft,
    "aircraft",
    "aircraft",
    "aircraft",
    default_elevation=_get_ellipsoid_elevation,
)
SURFACE_PLATFORM = PlatformKind(
    SurfacePlatform,
    "surface_platform",
    "surface platform",
    "platforms",
    fixed=True,
    default_elevation=_get_ground_elevation,
)
RADAR_STATION = PlatformKind(
    RadarStation,
    "radar_station",
    "radar station",
    "stations",
    fixed=True,
    instrumented=False,
)

PLATFORM_KINDS = (SATELLITE, AIRCRAFT, SURFACE_PLATFORM, RADAR_STATION)
"""
The kinds of observing platforms, in the order their results are combined
and their columns are listed.
"""

PLATFORM_COLUMNS = tuple(kind.column for kind in PLATFORM_KINDS)
"""
Columns that name the observing platform of a result, one for each kind of
platform: satellites, aircraft, fixed surface platforms, and radar stations.
"""


def get_platform_kind(platform: object) -> PlatformKind | None:
    """
    Gets the kind of an observing platform (see `PLATFORM_KINDS`).

    Args:
        platform (object): The platform.

    Returns:
        PlatformKind | None: the kind, or `None` if it is not a platform
    """
    return next(
        (kind for kind in PLATFORM_KINDS if isinstance(platform, kind.schema)), None
    )
