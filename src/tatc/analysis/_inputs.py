"""
Checks of the inputs of analyses: the platforms (and their kinds), the
satellites (warning of low perigees) and the options of each, the instruments
that an analysis uses, and the chances of success of observations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Collection, Iterable, Mapping, Sequence
from datetime import timedelta
from typing import TypeVar

import geopandas as gpd
import numpy as np
import pandas as pd

from .. import constants
from .._core.warnings import warn
from ..schemas import (
    Aircraft,
    LimbSounder,
    OccultationReceiver,
    ReflectometryReceiver,
    Satellite,
    SurfacePlatform,
)
from ..schemas.space.base_constellation import BaseConstellation
from ._platforms import PLATFORM_KINDS, SATELLITE, PlatformKind, get_platform_kind

_Geometries = TypeVar("_Geometries", gpd.GeoDataFrame, gpd.GeoSeries)
_Option = TypeVar("_Option")

_MIN_PERIGEE_ALTITUDE = 100e3
"""
Perigee altitude (meters) below which a satellite's orbit is assumed to be
specified in the wrong units (see `warn_low_perigees`).
"""


def _get_constellation_hint(value: object) -> str:
    """
    Gets a hint for an error about a value that is not a platform: to pass
    the members of a constellation, which carries its lead member's name,
    orbit, and instruments (so that, without the error, it would be silently
    analyzed as that single satellite).

    Args:
        value (object): The value.

    Returns:
        str: the hint (beginning with a semicolon), or an empty string
    """
    if isinstance(value, BaseConstellation):
        return "; use its generate_members() method to pass its member satellites"
    return ""


def group_platforms(platforms: object) -> dict[PlatformKind, list]:
    """
    Groups observing platforms of any kinds by kind (see `PLATFORM_KINDS`),
    raising a `TypeError` for any other value.

    Args:
        platforms (object): A platform or a list of them.

    Returns:
        dict[PlatformKind, list]: the platforms of each kind, in their order
    """
    is_list = isinstance(platforms, (list, tuple))
    groups: dict[PlatformKind, list] = {kind: [] for kind in PLATFORM_KINDS}
    for i, platform in enumerate(platforms if is_list else [platforms]):  # type: ignore
        kind = get_platform_kind(platform)
        if kind is None:
            label = f"platforms[{i}]" if is_list else "platforms"
            names = [kind.schema.__name__ for kind in PLATFORM_KINDS]
            raise TypeError(
                f"{label} must be a {', '.join(names[:-1])}, or {names[-1]}, "
                f"not a {type(platform).__name__}{_get_constellation_hint(platform)}"
            )
        groups[kind].append(platform)
    for kind, members in groups.items():
        check_distinct_names(members, kind, "platforms")
    return groups


def check_distinct_names(platforms: list, kind: PlatformKind, name: str) -> None:
    """
    Checks that platforms of a kind have distinct names, raising a
    `ValueError` otherwise: results name each platform in the column of its
    kind (see `get_platforms`), so platforms of the same name would be
    merged (as in coincidences) or lost.

    Args:
        platforms (list): The platforms of the kind.
        kind (PlatformKind): The kind of platform.
        name (str): The argument name to report in the error message.
    """
    seen = set()
    for platform in platforms:
        if platform.name in seen:
            raise ValueError(
                f"{name} must have distinct names: more than one {kind.label} "
                f"is named {platform.name!r}"
            )
        seen.add(platform.name)


def check_instrument_names(satellite: Satellite, names: Iterable[object]) -> None:
    """
    Checks that the instruments that observations of a satellite name are
    each one of its instruments alone, raising a `ValueError` otherwise: the
    resources (data rate and power) of an observation by one of several of the
    same name (as of those not given one) are not known.

    Args:
        satellite (Satellite): The satellite.
        names (Iterable[object]): The names (missing for observations that
            name none).
    """
    carried = [instrument.name for instrument in satellite.instruments]
    for name in dict.fromkeys(names):
        if not pd.isna(name) and carried.count(name) > 1:
            raise ValueError(
                f"satellite {satellite.name!r} has more than one instrument named "
                f"{name!r}, so the one that observes is not known: give them "
                "distinct names"
            )


def _check_platform(platform: object, kind: PlatformKind, name: str) -> object:
    """
    Checks that `platform` is a platform of a kind (for example, an
    `Aircraft`), raising a `TypeError` otherwise (directing a constellation
    to its `generate_members` method, see `_get_constellation_hint`).

    Args:
        platform (object): The value to check.
        kind (PlatformKind): The kind of platform.
        name (str): The argument name to report in the error message.

    Returns:
        object: the checked platform.
    """
    if isinstance(platform, kind.schema):
        return platform
    article = "an" if kind.schema.__name__[0] in "AEIOU" else "a"
    raise TypeError(
        f"{name} must be {article} {kind.schema.__name__}, "
        f"not a {type(platform).__name__}{_get_constellation_hint(platform)}"
    )


def check_satellite(satellite: object, name: str = "satellite") -> Satellite:
    """
    Checks that `satellite` is a `Satellite`, raising a `TypeError` otherwise
    (see `_check_platform`).

    Args:
        satellite (object): the value to check.
        name (str): the argument name to report in the error message.

    Returns:
        Satellite: the checked satellite.
    """
    return _check_platform(satellite, SATELLITE, name)  # type: ignore


def check_platforms(
    value: object,
    kind: PlatformKind,
    name: str | None = None,
    allow_single: bool = True,
) -> list:
    """
    Checks that `value` is a list (or tuple) of platforms of a kind (for
    example, `Aircraft`) or, if `allow_single`, a single one, raising a
    `TypeError` otherwise (see `_check_platform`), and warns of satellites
    with low perigees (see `warn_low_perigees`).

    Args:
        value (object): The value to check.
        kind (PlatformKind): The kind of platform.
        name (str | None): The argument name to report in the error
            message, by default that of the kind (see `PlatformKind`).
        allow_single (bool): `True`, to also accept a single platform.

    Returns:
        list: the checked platforms, as a list.
    """
    name = kind.argument if name is None else name
    if isinstance(value, (list, tuple)):
        checked = [
            _check_platform(platform, kind, f"{name}[{i}]")
            for i, platform in enumerate(value)
        ]
    elif allow_single:
        checked = [_check_platform(value, kind, name)]
    else:
        raise TypeError(
            f"{name} must be a list of {kind.schema.__name__}s, "
            f"not a {type(value).__name__}{_get_constellation_hint(value)}"
        )
    if kind is SATELLITE:
        warn_low_perigees(checked)
    return checked


def check_satellites(
    satellites: object,
    name: str = "satellites",
    allow_single: bool = True,
) -> list[Satellite]:
    """
    Checks that `satellites` is a list (or tuple) of `Satellite`s (or, if
    `allow_single`, a single `Satellite`), raising a `TypeError` otherwise,
    and warns of low perigees (see `check_platforms`).

    Args:
        satellites (object): the value to check.
        name (str): the argument name to report in the error message.
        allow_single (bool): `True`, to also accept a single `Satellite`.

    Returns:
        list[Satellite]: the checked satellites, as a list.
    """
    return check_platforms(satellites, SATELLITE, name, allow_single)


def get_satellite_option(
    options: _Option | Mapping[str, _Option], name: str, label: str
) -> _Option:
    """
    Gets the option of a satellite (such as its agility), of one for all
    satellites or a mapping of satellites (by name), raising a `ValueError` if
    the mapping has none.

    Args:
        options (_Option | Mapping[str, _Option]): The option or options.
        name (str): The name of the satellite.
        label (str): What the option is, for the error message.

    Returns:
        _Option: the option
    """
    if not isinstance(options, Mapping):
        return options
    if name not in options:
        raise ValueError(f"no {label} of satellite {name!r}")
    return options[name]


def check_satellite_names(
    given: Iterable[object], names: Collection[str], label: str
) -> None:
    """
    Checks that the satellites that options or results name are among those of
    an analysis, raising a `ValueError` otherwise, so that none is silently
    left out.

    Args:
        given (Iterable[object]): The names given.
        names (Collection[str]): The names of the satellites.
        label (str): What names them, for the error message.
    """
    unknown = sorted({str(name) for name in given if name not in names})
    if unknown:
        raise ValueError(f"{label} of unknown satellites: {unknown[:5]}")


def warn_low_perigees(satellites: list[Satellite]) -> None:
    """
    Warns (once, for all of them) if any satellites have a perigee altitude
    below 100 km, as from an orbit altitude specified in kilometers rather
    than meters, which would otherwise silently give empty or invalid
    results. Warned here, once per analysis, rather than as each orbit is
    created, since orbits are also created internally (as for constellation
    members or conversions to general perturbations orbits).

    Args:
        satellites (list[Satellite]): the satellites to check. The warning
            refers to the code that called the analysis (see
            `tatc._core.warnings.warn`).
    """
    low = {}
    for satellite in satellites:
        orbit = satellite.orbit
        perigee = (
            orbit.get_semimajor_axis() * (1 - orbit.get_eccentricity())
            - constants.EARTH_MEAN_RADIUS
        )
        if perigee < _MIN_PERIGEE_ALTITUDE:
            low[satellite.name] = min(perigee, low.get(satellite.name, perigee))
    if low:
        names = ", ".join(repr(name) for name in list(low)[:3])
        if len(low) > 3:
            names += f", and {len(low) - 3} more"
        warn(
            f"satellites ({names}) have a perigee altitude below "
            f"{_MIN_PERIGEE_ALTITUDE / 1e3:.0f} km (as low as "
            f"{min(low.values()) / 1e3:.1f} km): check that orbit altitudes and "
            "semimajor axes are in meters"
        )


def get_quantile_names(name: str, quantiles: Sequence[float]) -> list[str]:
    """
    Gets the names of the columns of quantiles of a statistic (such as
    `"revisit p99.5"` of 0.995), raising a `ValueError` for those not from 0 to
    1 or repeated.

    Args:
        name (str): The name of the statistic.
        quantiles (Sequence[float]): The quantiles.

    Returns:
        list[str]: the name of each quantile's column
    """
    names = [f"{name} p{100 * q:g}" for q in quantiles]
    if any(not 0 <= q <= 1 for q in quantiles):
        raise ValueError(f"the quantiles must be from 0 to 1, not {list(quantiles)}")
    if len(set(names)) < len(names):
        raise ValueError(f"the quantiles must be distinct, not {list(quantiles)}")
    return names


def list_targets(targets: object) -> object:
    """
    Gets the geometries of targets given as a data frame or series of them, as
    a list in longitude/latitude coordinates (EPSG:4326, to which those of
    another coordinate reference system are converted), or otherwise the
    targets as given (one, or a list of them).

    Args:
        targets (object): A target, a list of them, or a data frame or series
            of their geometries.

    Returns:
        object: the target or list of targets
    """
    if isinstance(targets, gpd.GeoDataFrame):
        targets = targets.geometry
    if isinstance(targets, gpd.GeoSeries):
        return list(to_geographic(targets))
    return targets


def to_geographic(geometries: _Geometries) -> _Geometries:
    """
    Gets geometries in longitude/latitude coordinates (EPSG:4326, taken as
    their coordinates if they have no coordinate reference system).
    """
    if geometries.crs is None or geometries.crs.equals("EPSG:4326"):
        return geometries
    return geometries.to_crs("EPSG:4326")


def check_max_time_difference(max_time_difference: timedelta) -> pd.Timedelta:
    """
    Checks the maximum time difference of coincident observations.

    Args:
        max_time_difference (datetime.timedelta): The maximum time difference.

    Returns:
        pandas.Timedelta: the maximum time difference
    """
    value = pd.Timedelta(max_time_difference)
    if value < pd.Timedelta(0):
        raise ValueError(
            f"max_time_difference must be non-negative, not {max_time_difference}"
        )
    return value


def check_instrument_index(
    platform: Satellite | Aircraft | SurfacePlatform, instrument_index: int
) -> int:
    """
    Checks that `instrument_index` indexes one of a platform's instruments,
    raising an `IndexError` that names the platform otherwise.

    Args:
        platform (Satellite | Aircraft | SurfacePlatform): the platform.
        instrument_index (int): the instrument index.

    Returns:
        int: the checked instrument index.
    """
    count = len(platform.instruments)
    if not -count <= instrument_index < count:
        kind = get_platform_kind(platform)
        raise IndexError(
            f"instrument_index {instrument_index} is out of range for "
            f"{kind.label if kind is not None else 'platform'} "
            f"{platform.name!r}, which has {count} "
            f"instrument{'' if count == 1 else 's'}"
        )
    return instrument_index


def is_single(*values: object, instrument_index: int | None = 0) -> bool:
    """
    Checks whether an analysis of targets and satellites is of a single one
    of each (none of `values` is a list or tuple) and a single instrument
    (an integer `instrument_index`), so that its result is not combined
    (see `combine_results`).

    Args:
        values (object): The targets, satellites, or other inputs, each a
            single value or a list (or tuple) of them.
        instrument_index (int | None): The instrument index (None for every
            instrument).

    Returns:
        bool: True, if every input is single
    """
    return instrument_index is not None and not any(
        isinstance(value, (list, tuple)) for value in values
    )


_SOUNDER_ANALYSES = {
    LimbSounder: "collect_limb_soundings",
    OccultationReceiver: "collect_occultations",
    ReflectometryReceiver: "collect_reflections",
}
"""The analysis of the observations of each kind of sounder."""


def _get_sounder_analysis(instrument: object) -> str | None:
    """
    Gets the analysis of the observations of a sounder (of a kind of
    `_SOUNDER_ANALYSES`, or a subclass of one), or None for an instrument
    that views targets.
    """
    for kind, analysis in _SOUNDER_ANALYSES.items():
        if isinstance(instrument, kind):
            return analysis
    return None


def is_sounder(instrument: object) -> bool:
    """
    Determines whether an instrument is a sounder (see `_SOUNDER_ANALYSES`),
    which views no targets.
    """
    return _get_sounder_analysis(instrument) is not None


def get_instrument_indices(
    platform: Satellite | Aircraft | SurfacePlatform,
    instrument_index: int | None,
    sounders: bool = False,
) -> list[int]:
    """
    Gets the indices of a platform's instruments that view targets: the given
    index (see `check_instrument_index`), or, if None, every instrument's
    except those of sounders (see `tatc.schemas.LimbSounder`,
    `tatc.schemas.OccultationReceiver`, and
    `tatc.schemas.ReflectometryReceiver`), whose observations are collected
    with their own analyses. Raises a `ValueError` if the given index is a
    sounder's, unless `sounders` (for an analysis of the platform's own
    track, such as `collect_orbit_track`), which also includes them for None.

    Args:
        platform (Satellite | Aircraft | SurfacePlatform): The platform.
        instrument_index (int | None): The instrument index (None for every
            instrument that views targets).
        sounders (bool): True, to include sounders.

    Returns:
        list[int]: the instrument indices
    """
    if instrument_index is None:
        return [
            index
            for index, instrument in enumerate(platform.instruments)
            if sounders or not is_sounder(instrument)
        ]
    instrument = platform.instruments[
        check_instrument_index(platform, instrument_index)
    ]
    analysis = _get_sounder_analysis(instrument)
    if not sounders and analysis is not None:
        raise ValueError(
            f"instrument_index {instrument_index} of {platform.name!r} is the "
            f"{type(instrument).__name__} {instrument.name!r}, which has no view "
            "of targets: collect its observations with tatc.analysis."
            f"{analysis}"
        )
    return [instrument_index]


def get_sounder_indices(
    satellite: Satellite,
    instrument_index: int | None,
    kind: type[LimbSounder] | type[OccultationReceiver] | type[ReflectometryReceiver],
) -> list[int]:
    """
    Gets the indices of a satellite's sounders of a kind: the given index (see
    `check_instrument_index`), or every one of that kind if None. Raises a
    `ValueError` if the given index is another instrument's.

    Args:
        satellite (Satellite): The satellite.
        instrument_index (int | None): The instrument index (None for every
            sounder of the kind).
        kind (type[LimbSounder] | type[OccultationReceiver] | type[ReflectometryReceiver]):
            The kind of sounder.

    Returns:
        list[int]: the instrument indices
    """
    if instrument_index is None:
        return [
            index
            for index, instrument in enumerate(satellite.instruments)
            if isinstance(instrument, kind)
        ]
    instrument = satellite.instruments[
        check_instrument_index(satellite, instrument_index)
    ]
    if not isinstance(instrument, kind):
        raise ValueError(
            f"instrument_index {instrument_index} of {satellite.name!r} is the "
            f"{type(instrument).__name__} {instrument.name!r}, not "
            f"{'an' if kind.__name__[0] in 'AEIOU' else 'a'} {kind.__name__}"
        )
    return [instrument_index]


def get_chances(
    observations: pd.DataFrame, column: str, kept: np.ndarray | None = None
) -> np.ndarray:
    """
    Gets the chances that observations succeed (such as that their places
    are clear of clouds), of those `kept` (a mask, or all), checking that
    they are from 0 to 1.

    Raises:
        ValueError: If a chance is not from 0 to 1.
    """
    chances = np.asarray(observations[column], dtype=float)
    if kept is not None:
        chances = chances[kept]
    if not np.all((chances >= 0) & (chances <= 1)):
        raise ValueError(
            f"the chances of the observations ({column}) must be from 0 to 1"
        )
    return chances
