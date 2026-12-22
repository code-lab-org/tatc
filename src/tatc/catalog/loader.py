"""
Methods to load catalog entries from packaged resources.

Files are parsed on first use, and only for the entries requested, to avoid
slowing the import of the package.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
import json
import pathlib
from collections.abc import Callable, Iterator, Mapping, Sequence
from datetime import datetime
from enum import Enum
from typing import Any, TypeVar

import yaml

from ..schemas import (
    AttitudeSchedule,
    OccultationReceiver,
    ReflectometryReceiver,
    Satellite,
)
from ..schemas.orbit import AllOrbits
from ..schemas.space.base import AllAttitudes
from .entries import InstrumentEntry, InstrumentPayload
from .networks import _read_table
from .soundings import Reflection
from .standard import Grade, InstrumentClass, Tier
from .system_schemas import parse_system
from .system_standard import SystemClass, SystemGrade
from .systems import SatelliteSystem, Spacecraft, SystemEntry

_RESOURCES = pathlib.Path(__file__).parents[1] / "resources"
_ENTRIES = _RESOURCES / "instruments"
_RECORDS = _RESOURCES / "validation"
_SYSTEMS = _RESOURCES / "systems"
_SYSTEM_RECORDS = _RECORDS / "systems"

_RECEIVERS = (OccultationReceiver, ReflectometryReceiver)
"""The receivers of signals of navigation satellites (of constellations)."""

_SafeLoader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
"""
The safe loader of YAML files: that of LibYAML, about ten times faster, if PyYAML
is built with it (as its wheels are).
"""

_AnyEntry = TypeVar("_AnyEntry", InstrumentEntry, SystemEntry)


def _read_entry(
    entry_id: str, entries: pathlib.Path, records: pathlib.Path, kind: str
) -> dict[str, Any]:
    """
    Reads the fields of an entry (of an instrument or a system) and of its
    validation record, if any, from files.

    Args:
        entry_id (str): The identifier of the entry.
        entries (pathlib.Path): The directory of the files of entries.
        records (pathlib.Path): The directory of the files of records.
        kind (str): What the entry is, for the error message.

    Returns:
        dict[str, Any]: The fields.
    """
    with open(entries / f"{entry_id}.yml", "r", encoding="utf-8") as f:
        data = yaml.load(f, _SafeLoader)  # (a safe loader)
    if data.get("id") != entry_id:
        raise ValueError(f"the file of {kind} {entry_id!r} has id {data.get('id')!r}")
    record_path = records / f"{entry_id}.json"
    if record_path.exists():
        with open(record_path, "r", encoding="utf-8") as f:
            data["record"] = json.load(f)
    return data


def _find(
    name: str, ids: list[str], load: Callable[[str], _AnyEntry], kind: str
) -> _AnyEntry:
    """
    Finds an entry (of an instrument or a system) by its identifier, name, or
    one of its aliases, ignoring case. Only a name or alias loads other entries.

    Args:
        name (str): The identifier, name, or alias.
        ids (list[str]): The identifiers of the entries.
        load (Callable[[str], InstrumentEntry | SystemEntry]): Loads an entry.
        kind (str): What the entry is, for the error message.

    Returns:
        InstrumentEntry | SystemEntry: The cached entry, which callers must not
        modify.

    Raises:
        KeyError: If there is no such entry.
    """
    wanted = name.casefold()
    if wanted in ids:
        return load(wanted)
    for entry in map(load, ids):
        if wanted in (alias.casefold() for alias in (entry.name, *entry.aliases)):
            return entry
    raise KeyError(f"no catalog {kind} {name!r}: {ids}")


def _has_tier(
    entry: InstrumentEntry | SystemEntry, tier: Tier | None, grade: Enum | None
) -> bool:
    """
    Checks whether an entry has a configuration for a grade, if any, and a
    tier, if any: its own, or, with a grade, its tier for the grade.
    """
    if tier is None and grade is None:
        return True
    entry_tier = entry.get_tier(grade)
    return entry_tier is not None and tier in (None, entry_tier)


def get_entry_ids() -> list[str]:
    """
    Gets the identifiers of the catalog entries.

    Returns:
        list[str]: The sorted identifiers.
    """
    return sorted(path.stem for path in _ENTRIES.glob("*.yml"))


@functools.lru_cache(maxsize=None)
def _load_entry(entry_id: str) -> InstrumentEntry:
    """
    Loads an entry and its validation record, if any, from files.

    Args:
        entry_id (str): The identifier of the entry.

    Returns:
        InstrumentEntry: The entry, which callers must not modify.
    """
    return InstrumentEntry(**_read_entry(entry_id, _ENTRIES, _RECORDS, "entry"))


def find_entry(entry_id: str) -> InstrumentEntry:
    """
    Finds a catalog entry as `get_entry` does, without copying it, for the
    catalog's own use.

    Args:
        entry_id (str): The identifier, name, or alias.

    Returns:
        InstrumentEntry: The cached entry, which callers must not modify.

    Raises:
        KeyError: If there is no such entry.
    """
    return _find(entry_id, get_entry_ids(), _load_entry, "entry")


def get_entry(entry_id: str) -> InstrumentEntry:
    """
    Gets a catalog entry by its identifier, name, or one of its aliases (ignoring
    case).

    Args:
        entry_id (str): The identifier, name, or alias.

    Returns:
        InstrumentEntry: A copy of the entry.

    Raises:
        KeyError: If there is no such entry.

    Example:
        The VIIRS imager, and a satellite that carries it::

            from tatc.catalog import get_entry
            from tatc.schemas import CircularOrbit

            entry = get_entry("VIIRS")
            print(entry.summarize())
            satellite = entry.to_satellite(
                CircularOrbit(mean_altitude=824e3, inclination=98.7), time_step=10
            )
    """
    return find_entry(entry_id).model_copy(deep=True)


def list_entries(
    instrument_class: InstrumentClass | str | None = None,
    tier: Tier | str | None = None,
    *,
    platform: str | None = None,
    grade: Grade | str | None = None,
) -> list[InstrumentEntry]:
    """
    Lists catalog entries, optionally of one class or validation tier, that list
    a platform, or that have a configuration for a use (a grade). With a grade,
    the tier is the entry's for that use (see `InstrumentEntry.get_tier`): the
    lowest tier of its configurations that serve the grade, so that, for
    example, `list_entries(tier="validated", grade="coverage")` gives the
    entries validated for coverage, whatever their tier at other grades.

    Args:
        instrument_class (InstrumentClass | str | None): The class, if any.
        tier (Tier | str | None): The validation tier, if any: the entry's, or,
            with a grade, the entry's for the grade.
        platform (str | None): The identifier or name of a spacecraft of the
            catalog's systems (see `get_spacecraft`) that the entries list, if
            any.
        grade (Grade | str | None): The grade of a use that the entries have a
            configuration for, if any.

    Returns:
        list[InstrumentEntry]: Copies of the entries, sorted by identifier.
    """
    return [
        entry.model_copy(deep=True)
        for entry in find_entries(instrument_class, tier, platform, grade)
    ]


def find_entries(
    instrument_class: InstrumentClass | str | None = None,
    tier: Tier | str | None = None,
    platform: str | None = None,
    grade: Grade | str | None = None,
) -> Iterator[InstrumentEntry]:
    """
    Finds catalog entries as `list_entries` does, without copying them, for the
    catalog's own use.

    Args:
        instrument_class (InstrumentClass | str | None): The class, if any.
        tier (Tier | str | None): The validation tier, if any.
        platform (str | None): The identifier or name of a spacecraft, if any.
        grade (Grade | str | None): The grade of a use, if any.

    Yields:
        InstrumentEntry: Each cached entry, which callers must not modify.
    """
    if instrument_class is not None:
        instrument_class = InstrumentClass(instrument_class)
    tier = None if tier is None else Tier(tier)
    grade = None if grade is None else Grade(grade)
    if platform is not None:
        platform = find_platform(platform)
    for entry in map(_load_entry, get_entry_ids()):
        if (
            instrument_class in (None, entry.instrument_class)
            and (platform is None or platform in entry.platforms)
            and _has_tier(entry, tier, grade)
        ):
            yield entry


def find_reference(reference: str) -> tuple[InstrumentEntry, str | None]:
    """
    Finds the entry of a reference of a payload (see `build_payload`), and the
    name of the configuration that it gives after a colon, if any.

    Args:
        reference (str): The reference, such as `"atms"` or `"atms:swath"`.

    Returns:
        tuple[InstrumentEntry, str | None]: The cached entry, which callers must
        not modify, and the name of the configuration.

    Raises:
        KeyError: If there is no such entry.
    """
    entry_id, _, configuration = reference.partition(":")
    return find_entry(entry_id), configuration or None


def _select_reference(
    reference: str, grade: Grade | str | None, platform: str | None
) -> tuple[InstrumentEntry, str]:
    """
    Gets the entry and the key of the configuration of a reference of a payload
    (see `build_payload`).
    """
    entry, configuration = find_reference(reference)
    return entry, entry.select_configuration(
        configuration, grade=grade, platform=platform
    )


def build_payload(
    references: str | Sequence[str],
    *,
    orbit: AllOrbits,
    grade: Grade | str | None = None,
    time_step: float | None = None,
    attitude: AllAttitudes | AttitudeSchedule | None = None,
    platform: str | None = None,
    start: datetime | None = None,
    end: datetime | None = None,
) -> InstrumentPayload:
    """
    Builds the instruments of one or more catalog configurations for a
    satellite that carries them together, with the attitude they share, to be
    analyzed together. Each reference is the identifier of an entry (or of one
    of its aliases), optionally with a configuration after a colon (such as
    `"atms:swath_noaa_20"`, or `"atms:swath"` for the variant tested on the
    platform), whose configuration is otherwise selected by grade and platform
    (see `InstrumentEntry.select_configuration`). A configuration of
    `alternatives` gives only the instrument it analyzes by default. A sounder
    (of a configuration with a sounding) may be carried with other
    instruments: it follows them. A limb sounder or radio occultation receiver
    does not share their attitude (an `attitude` is not given to it), as its
    view is measured from the inertial velocity, but a reflectometry
    receiver's antennas are fixed in the body: they turn with the attitude of
    the instruments that view targets, if any, or else with `attitude`.
    Analyze a satellite of the payload
    (`InstrumentPayload.to_satellite`) with its `instrument_index`: an index of
    `None` analyzes the views of the instruments that view targets together
    (see `tatc.analysis.collect_observations`) and each sounder of a kind (see
    `tatc.analysis.collect_limb_soundings`,
    `tatc.analysis.collect_occultations`, and
    `tatc.analysis.collect_reflections`).

    Args:
        references (str | Sequence[str]): The references.
        orbit (AllOrbits): The orbit.
        grade (Grade | str | None): The grade of the use, if any, which every
            configuration must serve.
        time_step (float | None): The analysis time step (seconds), for
            configurations that tailor a field of view to it.
        attitude (AllAttitudes | AttitudeSchedule | None): An attitude to use
            instead of the validated one, in the velocity frame of every
            configuration except those of sounders (or, without instruments
            that view targets, of the reflectometry receivers).
        platform (str | None): The identifier or name of the platform modeled,
            if any.
        start (datetime.datetime | None): The start of the analysis, for
            configurations that schedule their tilt by day.
        end (datetime.datetime | None): The end of the analysis, for
            configurations that schedule their tilt by day.

    Returns:
        InstrumentPayload: The instruments, with an `instrument_index` of 0 for
        one instrument and `None` (analyzed together) for several.

    Raises:
        KeyError: If an entry is unknown.
        ValueError: If there are no references, a configuration is unknown or
            does not serve the grade, references select the same configuration,
            or the configurations have different attitudes.
    """
    references = [references] if isinstance(references, str) else list(references)
    if not references:
        raise ValueError("a payload needs at least one catalog reference")
    selected = [
        _select_reference(reference, grade, platform) for reference in references
    ]
    keys = [f"{entry.id}:{key}" for entry, key in selected]
    if len(set(keys)) != len(keys):
        raise ValueError(
            f"references {references} select a configuration more than once: {keys}"
        )
    soundings = [entry.configurations[key].sounding for entry, key in selected]
    # the attitude orients the instruments that view targets, if any, and
    # otherwise the antennas of reflectometry receivers; other sounders are
    # analyzed without one
    viewed = any(sounding is None for sounding in soundings)
    payloads = [
        entry.build(
            configuration=key,
            attitude=(
                attitude
                if sounding is None or (isinstance(sounding, Reflection) and not viewed)
                else None
            ),
            grade=grade,
            orbit=orbit,
            time_step=time_step,
            platform=platform,
            start=start,
            end=end,
        )
        for (entry, key), sounding in zip(selected, soundings)
    ]
    if len(payloads) == 1 and payloads[0].sounding is not None:
        return payloads[0]
    # the instruments that view targets, then the sounders
    payloads.sort(key=lambda payload: payload.sounding is not None)
    viewing = [payload for payload in payloads if payload.sounding is None]
    attitude = (
        viewing[0].attitude
        if viewing
        else next((p.attitude for p in payloads if p.attitude is not None), None)
    )
    for payload in viewing[1:]:
        if payload.attitude != attitude:
            raise ValueError(
                "the configurations have different attitudes of the body, so they "
                f"cannot be carried together: {references} (give an attitude to "
                "replace theirs)"
            )
    instruments = [
        instrument
        for payload in payloads
        for instrument in (
            payload.instruments
            if payload.instrument_index is None
            else [payload.instruments[payload.instrument_index]]
        )
    ]
    return InstrumentPayload(
        instruments=instruments,
        attitude=attitude,
        instrument_index=0 if len(instruments) == 1 else None,
        references=tuple(r for payload in payloads for r in payload.references),
        transferred=any(payload.transferred for payload in payloads),
        limitations=tuple(
            dict.fromkeys(text for payload in payloads for text in payload.limitations)
        ),
    )


def get_system_ids() -> list[str]:
    """
    Gets the identifiers of the catalog's systems.

    Returns:
        list[str]: The sorted identifiers.
    """
    return sorted(path.stem for path in _SYSTEMS.glob("*.yml"))


@functools.lru_cache(maxsize=None)
def _load_system(system_id: str) -> SystemEntry:
    """
    Loads a system and its validation record, if any, from files.

    Args:
        system_id (str): The identifier of the system.

    Returns:
        SystemEntry: The system, which callers must not modify.
    """
    return parse_system(_read_entry(system_id, _SYSTEMS, _SYSTEM_RECORDS, "system"))


def _find_system(system_id: str) -> SystemEntry:
    """
    Finds a catalog system as `get_system` does, without copying it.

    Returns:
        SystemEntry: The cached system, which callers must not modify.
    """
    return _find(system_id, get_system_ids(), _load_system, "system")


def get_system(system_id: str) -> SystemEntry:
    """
    Gets a catalog system by its identifier, name, or one of its aliases
    (ignoring case).

    Args:
        system_id (str): The identifier, name, or alias.

    Returns:
        SystemEntry: A copy of the system.

    Raises:
        KeyError: If there is no such system.

    Example:
        The Landsat satellites::

            from datetime import datetime, timezone

            from tatc.catalog import get_system

            system = get_system("landsat")
            print(system.get_members())
            satellites = system.build(
                epoch=datetime(2026, 7, 1, tzinfo=timezone.utc)
            )
    """
    return _find_system(system_id).model_copy(deep=True)


def _get_constellations(
    receiver: (
        OccultationReceiver | ReflectometryReceiver | Satellite | str | Sequence[Any]
    ),
) -> list[str]:
    """
    Gets the constellations that receivers track (see `get_transmitters`).
    """
    if isinstance(receiver, str):
        return [receiver]
    if isinstance(receiver, _RECEIVERS):
        return list(receiver.constellations)
    if isinstance(receiver, Satellite):
        receiver = [i for i in receiver.instruments if isinstance(i, _RECEIVERS)]
    return [name for item in receiver for name in _get_constellations(item)]


def get_transmitters(
    receiver: (
        OccultationReceiver
        | ReflectometryReceiver
        | Satellite
        | str
        | Sequence[OccultationReceiver | ReflectometryReceiver | Satellite | str]
    ),
    epoch: datetime | None = None,
    *,
    element_sets: Mapping[int, Sequence[str]] | None = None,
) -> list[Satellite]:
    """
    Builds the transmitters of radio occultation or GNSS reflectometry
    receivers: the satellites of the catalog's navigation systems of the
    constellations they track (see
    `tatc.schemas.OccultationReceiver.constellations` and
    `tatc.schemas.ReflectometryReceiver.constellations`), with idealized orbits
    (see `tatc.catalog.SatelliteSystem.build`): their planes, with each
    satellite's node and phase relative to the others, at an epoch (such as
    the start of an analysis). With `element_sets` (such as those of
    `tatc.utils.read_element_sets`), they are instead the satellites of the
    systems that have element sets (by NORAD catalog number), neither retired
    nor in storage, with the orbits of their element sets. The transmitters
    are named by their spacecraft, which identifies the constellation of
    each (as a receiver's `recording_yield` by constellation needs).

    Args:
        receiver (OccultationReceiver | ReflectometryReceiver | Satellite | str | Sequence):
            The receiver, a satellite (whose receivers' constellations are
            tracked), or the identifier (or alias) of a constellation (such as
            `"gps"`), or a sequence of them (such as `["gps", "galileo"]`, or
            the satellites of an analysis). Each constellation is built once.
        epoch (datetime.datetime | None): The epoch of the idealized orbits,
            without element sets.
        element_sets (Mapping[int, Sequence[str]] | None): The lines of the
            element sets of the transmitters, by NORAD catalog number, if their
            orbits are not idealized.

    Returns:
        list[Satellite]: The transmitters, by constellation.

    Raises:
        KeyError: If a constellation is not a catalog system.
        ValueError: If there are no constellations, a constellation is not a
            navigation system (whose `role` is `transmitting`), neither or
            both of an epoch and element sets are given, or no satellite of a
            constellation has element sets.
    """
    if (epoch is None) == (element_sets is None):
        raise ValueError("give an epoch or element sets (not both)")
    found = {}
    for constellation in _get_constellations(receiver):
        system = _find_system(constellation)
        if getattr(system, "role", None) != "transmitting":
            raise ValueError(f"{system.id} is not a navigation system")
        found[system.id] = system
    if not found:
        raise ValueError("the receiver tracks no constellations")
    return [
        satellite
        for system in found.values()
        for satellite in system.build(epoch=epoch, element_sets=element_sets)
    ]


def list_systems(
    system_class: SystemClass | str | None = None,
    tier: Tier | str | None = None,
    *,
    satellite: bool | None = None,
    grade: SystemGrade | str | None = None,
) -> list[SystemEntry]:
    """
    Lists catalog systems, optionally of one class or validation tier, only
    satellite systems (or only networks), or those with a configuration for a
    use (a grade). With a grade, the tier is the system's for that use (see
    `SystemEntry.get_tier`): the lowest tier of its configurations that serve
    the grade, so that, for example, `list_systems(tier="validated",
    grade="ground_track")` gives the systems validated for their ground tracks,
    whatever their tier at other grades.

    Args:
        system_class (SystemClass | str | None): The class, if any.
        tier (Tier | str | None): The validation tier, if any: the system's, or,
            with a grade, the system's for the grade.
        satellite (bool | None): `True` for satellite systems only, `False` for
            networks only, or `None` (the default) for both.
        grade (SystemGrade | str | None): The grade of a use that the systems
            have a configuration for, if any.

    Returns:
        list[SystemEntry]: Copies of the systems, sorted by identifier.
    """
    if system_class is not None:
        system_class = SystemClass(system_class)
    tier = None if tier is None else Tier(tier)
    grade = None if grade is None else SystemGrade(grade)
    return [
        entry.model_copy(deep=True)
        for entry in map(_load_system, get_system_ids())
        if system_class in (None, entry.system_class)
        and satellite in (None, entry.system_class.is_satellite())
        and _has_tier(entry, tier, grade)
    ]


@functools.lru_cache(maxsize=None)
def _get_spacecraft_systems() -> dict[str, tuple[Spacecraft, str]]:
    """
    Gets each spacecraft with the identifier of its system, by the spacecraft's
    identifier and name (in the case of `str.casefold`).

    Returns:
        dict[str, tuple[Spacecraft, str]]: The spacecraft, which callers must
        not modify, and the identifiers of their systems.

    Raises:
        ValueError: If a spacecraft belongs to several systems.
    """
    found: dict[str, tuple[Spacecraft, str]] = {}
    for system_id in get_system_ids():
        system = _load_system(system_id)
        if not isinstance(system, SatelliteSystem):
            continue
        for spacecraft in system.spacecraft:
            key = spacecraft.id.casefold()
            if key in found:
                raise ValueError(
                    f"spacecraft {spacecraft.id!r} belongs to systems "
                    f"{found[key][1]!r} and {system_id!r}"
                )
            found[key] = (spacecraft, system_id)
    # (an identifier takes precedence over another spacecraft's name)
    for spacecraft, system_id in list(found.values()):
        found.setdefault(spacecraft.name.casefold(), (spacecraft, system_id))
    return found


def _find_spacecraft(spacecraft: str) -> tuple[Spacecraft, str]:
    """
    Finds a spacecraft by its identifier or name (ignoring case), with the
    identifier of its system.
    """
    try:
        return _get_spacecraft_systems()[spacecraft.casefold()]
    except KeyError:
        raise KeyError(f"no catalog spacecraft {spacecraft!r}") from None


def find_platform(platform: str) -> str:
    """
    Finds the identifier of a platform given by the identifier or name of a
    spacecraft (ignoring case), for the catalog's own use.

    Args:
        platform (str): The identifier or name.

    Returns:
        str: The spacecraft's identifier, or the platform as given if it is not
        a cataloged spacecraft (such as a proposed satellite).
    """
    try:
        return _find_spacecraft(platform)[0].id
    except KeyError:
        return platform


def get_spacecraft(spacecraft: str) -> Spacecraft:
    """
    Gets a spacecraft of a catalog system by its identifier (which instrument
    entries list) or name, ignoring case.

    Args:
        spacecraft (str): The identifier or name of the spacecraft (such as
            `noaa-20` or `NOAA-20`).

    Returns:
        Spacecraft: A copy of the spacecraft.

    Raises:
        KeyError: If no system has such a spacecraft.
    """
    return _find_spacecraft(spacecraft)[0].model_copy(deep=True)


def get_spacecraft_system(spacecraft: str) -> SystemEntry:
    """
    Gets the system of a spacecraft.

    Args:
        spacecraft (str): The identifier or name of the spacecraft.

    Returns:
        SystemEntry: A copy of its system.

    Raises:
        KeyError: If no system has such a spacecraft.
    """
    return _load_system(_find_spacecraft(spacecraft)[1]).model_copy(deep=True)


def clear_cache() -> None:
    """
    Clears the catalog's cached entries, systems, records, and tables of
    stations, so that files rewritten during a session (as by the validation
    scripts) are read again.
    """
    _load_entry.cache_clear()
    _load_system.cache_clear()
    _get_spacecraft_systems.cache_clear()
    _read_table.cache_clear()
