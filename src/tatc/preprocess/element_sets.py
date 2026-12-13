"""
Satellites of element-set files: the two-line (or three-line, with names)
element sets and orbit mean-elements messages (OMM, as CSV or JSON) of
catalogs such as CelesTrak's and Space-Track's, selected by name or catalog
number.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import csv
import json
import os
import re
from collections.abc import Iterable, Sequence
from numbers import Integral
from pathlib import Path

from ..schemas import Satellite
from ..schemas.instrument import AllInstruments
from ..schemas.orbit import GeneralPerturbationsOrbit
from ..schemas.orbit.gp_elements import GeneralPerturbationsElements

_TLE_LENGTH = 69
"""The length of each line of a two-line element set."""


def _read_text(source: str | os.PathLike | Iterable[str]) -> str:
    """
    Gets the text of a source of element sets: a path, the text (a string
    with a line break, or of JSON), or its lines.
    """
    if isinstance(source, os.PathLike) or (
        isinstance(source, str)
        and "\n" not in source
        and not source.lstrip().startswith(("[", "{"))
    ):
        return Path(source).read_text(encoding="utf-8")
    if isinstance(source, str):
        return source
    return "\n".join(line.rstrip("\r\n") for line in source)


def _is_line(line: str, number: str) -> bool:
    """Whether a line is line `number` (`"1"` or `"2"`) of an element set."""
    return line.startswith(number + " ") and len(line) == _TLE_LENGTH


def _parse_tle(text: str) -> list[GeneralPerturbationsElements]:
    """
    Parses two-line element sets, each optionally after a line of its name
    (with or without Space-Track's prefix `0 `).
    """
    lines = [line.rstrip() for line in text.splitlines() if line.strip()]
    elements, name, k = [], None, 0
    while k < len(lines):
        line = lines[k]
        if _is_line(line, "1"):
            if k + 1 == len(lines) or not _is_line(lines[k + 1], "2"):
                raise ValueError(
                    f"line {line!r} of an element set is not followed by its line 2"
                )
            parsed = GeneralPerturbationsElements.from_tle((line, lines[k + 1]))
            elements.append(parsed.model_copy(update={"object_name": name}))
            name, k = None, k + 2
        elif _is_line(line, "2"):
            raise ValueError(f"line {line!r} of an element set follows no line 1")
        else:
            name = (line[2:] if line.startswith("0 ") else line).strip()
            k += 1
    return elements


def _parse(text: str) -> list[GeneralPerturbationsElements]:
    """
    Parses element sets of any format: OMM as JSON (a list of messages, or
    one) or as CSV (with a header naming `NORAD_CAT_ID`), or two-line
    element sets.
    """
    stripped = text.lstrip()
    if stripped.startswith(("[", "{")):
        messages = json.loads(stripped)
        if isinstance(messages, dict):
            messages = [messages]
        return [GeneralPerturbationsElements.from_omm_dict(m) for m in messages]
    first = stripped.split("\n", 1)[0]
    if "NORAD_CAT_ID" in first:
        rows = csv.DictReader(stripped.splitlines())
        return [GeneralPerturbationsElements.from_omm_dict(row) for row in rows]
    return _parse_tle(text)


def satellites_from_element_sets(
    source: str | os.PathLike | Iterable[str],
    names: str | Sequence[str] | None = None,
    catalog_numbers: int | Sequence[int] | None = None,
    *,
    instruments: Sequence[AllInstruments] | None = None,
    remove_drag: bool = False,
) -> list[Satellite]:
    """
    Builds satellites from a file of element sets, such as a catalog's
    group of an operator's fleet or a history of a satellite's sets: two-line
    element sets (with or without a line of each one's name before it, as
    CelesTrak's and Space-Track's three-line sets), or orbit mean-elements
    messages (OMM) as JSON or CSV. The element sets of a satellite (by
    catalog number) are the elements of its orbit (see
    `tatc.schemas.GeneralPerturbationsOrbit`), whose name is that of its
    latest set (or its catalog number, if its sets have no names, and with
    its catalog number in parentheses, if other satellites have its name).

    A catalog's element sets are selected by name, as a constellation is
    by the names of its satellites (such as `"STARLINK"` or `"^FLOCK"`), or
    by catalog number: those that match any of the names (a regular
    expression, found anywhere in the name, ignoring case) or catalog
    numbers, or every set if neither is given::

        fleet = satellites_from_element_sets("active.txt", names="CAPELLA")

    Args:
        source (str | os.PathLike | Iterable[str]): The file of element sets
            (a path), its text (a string with a line break, or of JSON), or
            its lines.
        names (str | Sequence[str] | None): The regular expressions of the
            names of the satellites to select.
        catalog_numbers (int | Sequence[int] | None): The catalog numbers of
            the satellites to select.
        instruments (Sequence[AllInstruments] | None): The instruments of
            each satellite, or `None` for the default instrument of a
            satellite (see `tatc.schemas.Satellite`).
        remove_drag (bool): `True` to propagate the orbits without drag (see
            `tatc.schemas.GeneralPerturbationsOrbit`).

    Returns:
        list[Satellite]: the satellites, in the order of their first sets

    Raises:
        ValueError: if a line of an element set is missing, or a name or
            catalog number matches no element set.
    """
    patterns = [] if names is None else [names] if isinstance(names, str) else names
    if catalog_numbers is None:
        numbers = set()
    elif isinstance(catalog_numbers, Integral):
        numbers = {catalog_numbers}
    else:
        numbers = {int(number) for number in catalog_numbers}
    by_number: dict[int, list[GeneralPerturbationsElements]] = {}
    for element in _parse(_read_text(source)):
        by_number.setdefault(element.norad_cat_id, []).append(element)
    selected = _select(by_number, list(patterns), numbers)
    carried = {} if instruments is None else {"instruments": list(instruments)}
    return [
        Satellite(
            name=name,
            orbit=GeneralPerturbationsOrbit(elements=sets, remove_drag=remove_drag),
            **carried,
        )
        for name, sets in _label(selected).items()
    ]


def _name_of(sets: list[GeneralPerturbationsElements]) -> str | None:
    """Gets the name of a satellite's element sets: that of its latest named set."""
    named = [s for s in sets if s.object_name]
    return max(named, key=lambda s: s.epoch).object_name if named else None


def _select(
    by_number: dict[int, list[GeneralPerturbationsElements]],
    patterns: list[str],
    numbers: set[int],
) -> dict[int, list[GeneralPerturbationsElements]]:
    """
    Selects the element sets of satellites (by catalog number) whose names
    match a pattern or whose catalog numbers are given, or every one if none
    are (see `satellites_from_element_sets`), raising a `ValueError` if a
    pattern or catalog number matches none.
    """
    expressions = {pattern: re.compile(pattern, re.IGNORECASE) for pattern in patterns}
    matched: set[str] = set()
    selected = {}
    for number, sets in by_number.items():
        name = _name_of(sets)
        hits = {p for p, e in expressions.items() if name and e.search(name)}
        matched |= hits
        if hits or number in numbers or not (patterns or numbers):
            selected[number] = sets
    unmatched = [p for p in patterns if p not in matched]
    missing = sorted(numbers - set(by_number))
    if unmatched or missing:
        what = [f"names {unmatched}"] * bool(unmatched)
        what += [f"catalog numbers {missing}"] * bool(missing)
        raise ValueError(f"no element sets of {' or '.join(what)}")
    return selected


def _label(
    selected: dict[int, list[GeneralPerturbationsElements]],
) -> dict[str, list[GeneralPerturbationsElements]]:
    """
    Names the element sets of satellites (see `satellites_from_element_sets`):
    by their names, their catalog numbers (without names), or both (for a
    name of several satellites).
    """
    names = {number: _name_of(sets) for number, sets in selected.items()}
    counts: dict[str | None, int] = {}
    for name in names.values():
        counts[name] = counts.get(name, 0) + 1
    labeled = {}
    for number, sets in selected.items():
        name = names[number]
        if name is None:
            labeled[str(number)] = sets
        else:
            labeled[name if counts[name] == 1 else f"{name} ({number})"] = sets
    return labeled
