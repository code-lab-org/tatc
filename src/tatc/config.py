"""
Configuration Settings.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import functools
import logging
import os
import pathlib

import yaml
from pydantic import BaseModel, Field, ValidationError
from yaml.parser import ParserError

logger = logging.getLogger(__name__)

_DEFAULTS_PATH = pathlib.Path(__file__).parent / "resources" / "defaults.yml"
"""The packaged defaults of the runtime configuration."""


class ConfigError(Exception):
    """Configuration error"""


class RuntimeConfiguration(BaseModel):
    """
    Runtime configuration settings.
    """

    footprint_points_elliptical: int = Field(
        default=32,
        description="Number of points for a SPICE elliptical footprint.",
        ge=4,
    )
    footprint_points_rectangular_side: int = Field(
        default=8,
        description="Number of points for a SPICE rectangular footprint side.",
        ge=1,
    )
    swept_footprint_max_substep: float = Field(
        default=5,
        description="Maximum time (seconds) between the points that trace the "
        + "ends of a swept instrument's cross-track line or scanned arc over a "
        + "time step (see `tatc.schemas.PointedInstrument.is_swept` and "
        + "`tatc.schemas.ConicalInstrument.is_swept`).",
        gt=0,
    )
    footprint_points_radar_azimuthal: int = Field(
        default=360,
        description="Number of azimuth samples used to build a terrain-"
        + "masked radar footprint (ignored when a RadarStation has no "
        + "terrain_mask, which uses a faster closed-form circle/annulus).",
        ge=4,
    )
    repeat_cycle_delta_position_m: float = Field(
        default=10000,
        description="Maximum difference in position (meters) for a valid repeat.",
        gt=0,
    )
    repeat_cycle_delta_velocity_m_per_s: float = Field(
        default=3,
        description="Maximum difference in velocity (meters/second) for a valid repeat.",
        gt=0,
    )
    repeat_cycle_delta_semimajor_axis_m: float = Field(
        default=100,
        description=(
            "Maximum difference (meters) between an element's semimajor axis "
            "and that of an exact repeat for a valid repeat, as for an element "
            "set taken within an orbit's maintenance band."
        ),
        ge=0,
    )
    repeat_cycle_search_duration_days: float = Field(
        default=30,
        description=(
            "Maximum duration for which to search for repeat cycles. Repeat "
            "cycles longer than about 40 days cannot be identified reliably "
            "from a single element set and should be declared instead."
        ),
    )
    repeat_cycle_consistency_threshold_s: float = Field(
        default=3600,
        description=(
            "Maximum allowed difference (seconds) between elements' "
            "independently-computed repeat cycles for a multi-element "
            "orbit to report one consistent repeat cycle."
        ),
        gt=0,
    )
    nutation_interpolation_minutes: float | None = Field(
        default=15,
        description=(
            "Step (minutes) of a cached table from which the IAU 2000A nutation "
            "angles, equation of the equinoxes, and precession-nutation matrix "
            "of orbit propagation times are interpolated linearly, rather than "
            "computed by Skyfield for every time (to within about "
            "a microarcsecond, at a small fraction of the cost), or None to "
            "compute them for every time (see "
            "`tatc._core.earth_orientation.interpolate_earth_orientation`)."
        ),
        gt=0,
    )


def load_yaml_config(path: pathlib.Path) -> RuntimeConfiguration:
    """
    Load configuration settings from a YAML file.

    Args:
      path (Path): The file path to load.

    Returns:
      RuntimeConfiguration: The loaded configuration settings.
    """
    if not os.path.exists(path):
        raise ConfigError("Couldn't load config file (not found)")
    with open(path, "r", encoding="utf-8") as f:
        try:
            config = yaml.safe_load(f)
        except ParserError as err:
            raise ConfigError(f"Couldn't parse config file - {err}") from err
    try:
        return RuntimeConfiguration(**config)
    except ValidationError as err:
        raise ConfigError(f"Couldn't validate config file - {err}") from err


@functools.lru_cache(maxsize=1)
def get_rc() -> RuntimeConfiguration:
    """
    Return the process-wide runtime configuration, loading it from the
    packaged defaults file on first access and caching it thereafter.

    Returns:
      RuntimeConfiguration: The runtime configuration settings.
    """
    try:
        return load_yaml_config(_DEFAULTS_PATH)
    except ConfigError as err:
        # fall back to default constructor, but warn since this masks a broken install
        logger.warning(
            "Falling back to hard-coded runtime configuration defaults: %s", err
        )
        return RuntimeConfiguration()


def reset_rc() -> None:
    """
    Clear the cached runtime configuration so the next call to get_rc()
    reloads it from disk. Intended for tests that need to exercise
    load-time behavior (e.g. a missing packaged defaults file); not
    needed in normal use.
    """
    get_rc.cache_clear()


def __getattr__(name: str):
    # Preserve `tatc.config.rc` as a read path onto the lazy singleton, for
    # backward compatibility with code written against the old eager global.
    if name == "rc":
        return get_rc()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
