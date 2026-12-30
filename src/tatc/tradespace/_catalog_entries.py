"""
The entries of the instrument and system catalog that a study uses, with the
sources of their values, for its record (see
`tatc.tradespace.record_study`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping, Sequence
from typing import Any

from pydantic import BaseModel

from ..catalog import (
    InstrumentEntry,
    SystemEntry,
    get_entry,
    get_entry_ids,
    get_spacecraft,
    get_system,
    get_system_ids,
)
from .inventory import Inventory, kind_of


def get_catalog_rows(
    inventory: Inventory, catalog: Iterable[str] | Mapping[str, str | None]
) -> list[dict[str, Any]]:
    """
    Gets a row for each value of the entries of the catalog that a study uses
    (see `record_study`), with its source (or a row for a configuration whose
    values have none).

    Raises:
        KeyError: if the catalog has no entry of a name, or no entry of the
            name has a configuration.
    """
    texts = {text.casefold() for text in inventory.texts}
    entries = _infer_entries(inventory, texts)
    chosen: dict[tuple[str, str], list[str]] = {}  # configurations, if given
    given = catalog if isinstance(catalog, Mapping) else dict.fromkeys(catalog)
    for text, configuration in given.items():
        name, _, reference = text.partition(":")
        if reference and configuration not in (None, reference):
            raise ValueError(f"two configurations of {text!r}: {configuration!r}")
        configuration = configuration or reference or None
        found = []
        for get in (get_entry, get_system):
            try:
                found.append(get(name))
            except KeyError:
                continue
        if not found:
            raise KeyError(f"the catalog has no instrument or system {name!r}")
        # (an instrument and a system may have the same name)
        having = [
            (entry, key)
            for entry in found
            if (key := _select(entry, configuration)) is not None
        ]
        if not having:
            known = [key for entry in found for key in entry.configurations]
            raise KeyError(f"no configuration {configuration!r} of {name!r}: {known}")
        for entry, key in having:
            entries.setdefault((kind_of(entry), entry.id), entry)
            keys = chosen.setdefault((kind_of(entry), entry.id), [])
            if key not in keys:
                keys.append(key)
    rows = []
    for (kind, _), entry in entries.items():
        if (kind, entry.id) in chosen:
            used, basis = chosen[kind, entry.id], "given"
        else:
            used, basis = _infer_configurations(entry, texts), "inferred"
        members = _spacecraft_in(entry, texts) or getattr(entry, "spacecraft", ())
        validations = entry.validation.configurations
        for key in used:
            common = {
                "id": entry.id,
                "name": entry.name,
                "kind": kind,
                "configuration": key,
                "basis": basis,
                "tier": validations[key].tier.value,
            }
            sources = dict.fromkeys(
                [
                    *_provenance_in(entry.configurations[key], members),
                    *(
                        (f"{member.id} {name}", origin, source)
                        for member in members
                        for name, origin, source in _provenance_in(member)
                    ),
                ]
            )
            rows += [
                {**common, "value": value, "origin": origin, "source": source}
                for value, origin, source in sources
            ] or [common]
    return rows


def _infer_entries(
    inventory: Inventory, texts: set[str]
) -> dict[tuple[str, str], InstrumentEntry | SystemEntry]:
    """
    Gets the entries of the catalog that a study holds, and those named among
    its texts, by kind and identifier, if its functions look up entries of the
    kind. A system may be built with instruments (its payload), so those named
    are of a study that looks up systems too, but by names that are not also
    of a system.
    """
    entries = dict(inventory.entries)
    kinds = inventory.catalog_kinds
    found = {}
    if "system" in kinds:
        systems = map(get_system, get_system_ids())
        found = {
            ("system", entry.id): entry
            for entry in systems
            if _is_named(entry, texts) or _spacecraft_in(entry, texts)
        }
        if "instrument" not in kinds:
            texts = texts - {
                name
                for entry in found.values()
                for item in (entry, *getattr(entry, "spacecraft", ()))
                for name in _names_of(item)
            }
    if kinds:
        words = texts | {text.partition(":")[0] for text in texts}
        for entry in map(get_entry, get_entry_ids()):
            if _is_named(entry, words):
                entries.setdefault(("instrument", entry.id), entry)
    for key, system in found.items():
        entries.setdefault(key, system)
    return entries


def _infer_configurations(
    entry: InstrumentEntry | SystemEntry, texts: set[str]
) -> list[str]:
    """
    Gets the configurations of an entry that a study may use: those of its
    references among the texts (such as `atms:swath_noaa_20`), and, unless it
    has only references, the default and those named among the texts, by
    their identifiers or those of their variants (such as `swath`), for any
    platform, and for the platforms among the texts.
    """
    names = _names_of(entry)
    carriers: list[str | None] = [None]  # (platforms)
    if isinstance(entry, InstrumentEntry):
        carriers += [
            carrier
            for carrier in dict.fromkeys(
                name for c in entry.configurations.values() for name in c.platforms
            )
            if not texts.isdisjoint(_platform_names(carrier))
        ]
    references = [text.partition(":") for text in sorted(texts)]
    referred = [part for name, _, part in references if part and name in names]
    words: list[str | None] = [*referred]
    if not referred or names & texts:
        words = [None, *sorted(texts), *referred]
    found = [_select(entry, word, carrier) for word in words for carrier in carriers]
    return [key for key in dict.fromkeys(found) if key is not None] or [
        entry.default_configuration
    ]


def _select(
    entry: InstrumentEntry | SystemEntry,
    configuration: str | None,
    carrier: str | None = None,
) -> str | None:
    """
    Gets the identifier of a configuration of an entry of the catalog by its
    name (ignoring case, or of a variant of an instrument, for a platform if
    given), of its default by `None`, or `None` if it has none of the name.
    """
    keys = {key.casefold(): key for key in entry.configurations}
    if configuration is not None:
        configuration = keys.get(configuration.casefold(), configuration)
    if isinstance(entry, InstrumentEntry):
        try:
            return entry.select_configuration(configuration, platform=carrier)
        except ValueError:
            return None
    if configuration is None:
        return entry.default_configuration
    return configuration if configuration in entry.configurations else None


def _platform_names(carrier: str) -> set[str]:
    """Gets the names of a platform of an instrument, without case."""
    try:
        return _names_of(get_spacecraft(carrier)) | {carrier.casefold()}
    except KeyError:  # one that is not a spacecraft of the catalog
        return {carrier.casefold()}


def _names_of(entry: Any) -> set[str]:
    """Gets the names of an entry or a spacecraft of the catalog (its
    identifier, its name, and its aliases), without case."""
    names = (entry.id, entry.name, *getattr(entry, "aliases", ()))
    return {name.casefold() for name in names}


def _is_named(entry: Any, texts: set[str]) -> bool:
    """Whether an entry or a spacecraft of the catalog is named (by its
    identifier, its name, or an alias, ignoring case) among texts."""
    return not texts.isdisjoint(_names_of(entry))


def _spacecraft_in(entry: InstrumentEntry | SystemEntry, texts: set[str]) -> list[Any]:
    """Gets the spacecraft of a system that are named among texts."""
    members = getattr(entry, "spacecraft", ())
    return [member for member in members if _is_named(member, texts)]


def _provenance_in(
    value: Any, members: Sequence[Any] = ()
) -> Iterator[tuple[str, str, str]]:
    """
    Gets the name, origin, and source of each value within a part of an entry
    of the catalog that has a provenance, which that of a system may give for
    each spacecraft (only those of the `members` used).
    """
    if isinstance(value, Mapping):
        items: Iterable[Any] = value.values()
    elif isinstance(value, (list, tuple)):
        items = value
    elif isinstance(value, BaseModel):
        for name, origin in (getattr(value, "provenance", None) or {}).items():
            if not isinstance(origin, Mapping):
                yield name, origin.kind, origin.source
            elif any(name == member.id for member in members):
                for part, source in origin.items():
                    yield f"{name} {part}", source.kind, source.source
        items = [
            getattr(value, name)
            for name in type(value).model_fields
            if name != "provenance"
        ]
    else:
        return
    for item in items:
        yield from _provenance_in(item, members)
