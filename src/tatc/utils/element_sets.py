"""
Reading files of two-line element sets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import os
import pathlib
from collections.abc import Callable, Iterable
from datetime import datetime, timedelta
from typing import NamedTuple, TypeVar

_T = TypeVar("_T")

# the letters of the first character of an Alpha-5 catalog number (without I
# and O), for the numbers from 100000
_ALPHA5 = "ABCDEFGHJKLMNPQRSTUVWXYZ"


def _parse_catalog_number(field: str) -> int:
    """
    Gets the NORAD catalog number of the field of an element set (columns 3 to
    7 of its lines), in the Alpha-5 format for numbers from 100000.
    """
    field = field.strip()
    if field[:1].isalpha():
        return (_ALPHA5.index(field[0].upper()) + 10) * 10000 + int(field[1:])
    return int(field)


def _parse_epoch(line: str) -> datetime:
    """Gets the epoch (UTC, naive) of the first line of an element set."""
    year = int(line[18:20])
    year += 2000 if year < 57 else 1900
    return datetime(year, 1, 1) + timedelta(days=float(line[20:32]) - 1)


class _ElementSet(NamedTuple):
    """A two-line element set, with the name of the line before it (if any)."""

    name: str | None
    catalog_number: int
    epoch: datetime
    lines: tuple[str, str]


def _is_line(line: str, number: int) -> bool:
    """Whether a line is line `number` (1 or 2) of an element set."""
    return line.startswith(f"{number} ") and len(line) >= 64


def _parse_element_sets(lines: Iterable[str], origin: str = "") -> list[_ElementSet]:
    """
    Parses the two-line element sets of lines, each with the name of the
    line before it, if any (with or without the prefix `0 ` of three-line
    sets): lines that are not element sets, other than blank lines, name the
    set that follows.

    Raises:
        ValueError: If a first line of an element set is not followed by its
            second line, of the same catalog number, or a second line follows
            no first line (at a line of the origin, such as a file).
    """
    rows = [line.rstrip() for line in lines]
    where = f"{origin}, " if origin else ""
    sets, name, index = [], None, 0
    while index < len(rows):
        line = rows[index]
        if _is_line(line, 1):
            second = rows[index + 1] if index + 1 < len(rows) else ""
            if not second.startswith("2 ") or second[2:7] != line[2:7]:
                raise ValueError(
                    f"{where}line {index + 1}: the first line of an element set "
                    "is not followed by its second line"
                )
            sets.append(
                _ElementSet(
                    name,
                    _parse_catalog_number(line[2:7]),
                    _parse_epoch(line),
                    (line, second),
                )
            )
            name, index = None, index + 2
            continue
        if _is_line(line, 2):
            raise ValueError(
                f"{where}line {index + 1}: the second line of an element set "
                "follows no first line"
            )
        if line.strip():
            name = (line[2:] if line.startswith("0 ") else line).strip()
        index += 1
    return sets


def _by_catalog_number(
    sets: Iterable[_T],
    catalog_number: Callable[[_T], int],
    epoch: Callable[[_T], datetime],
) -> dict[int, list[_T]]:
    """
    Groups element sets by catalog number (in order of first appearance), in
    order of epoch, keeping the last read of those of the same epoch.
    """
    grouped: dict[int, dict[datetime, _T]] = {}
    for element_set in sets:
        grouped.setdefault(catalog_number(element_set), {})[
            epoch(element_set)
        ] = element_set
    return {
        number: [epochs[at] for at in sorted(epochs)]
        for number, epochs in grouped.items()
    }


def read_element_sets(*paths: str | os.PathLike) -> dict[int, list[str]]:
    """
    Reads files of two-line element sets, with or without a line naming each
    satellite (such as CelesTrak's 3LE and TLE formats): the element sets of
    each satellite, by NORAD catalog number, as the lines of its element sets
    in order of epoch, from which `tatc.schemas.GeneralPerturbationsOrbit.from_tle`
    builds an orbit that switches between them (and with which
    `tatc.catalog.SatelliteSystem.build` builds a system's satellites). Of the
    element sets of a satellite with the same epoch (as in files that overlap),
    the last read is kept. Lines that are not element sets, such as names, are
    skipped. `tatc.preprocess.satellites_from_element_sets` reads element sets
    the same way, and orbit mean-elements messages, into satellites selected
    by name or catalog number.

    Args:
        *paths (str | os.PathLike): The files.

    Returns:
        dict[int, list[str]]: The lines of the element sets of each satellite,
            by catalog number (in order of first appearance).

    Raises:
        ValueError: If a first line of an element set is not followed by its
            second line, of the same catalog number, or a second line follows
            no first line.
    """
    sets: list[_ElementSet] = []
    for path in paths:
        # (a byte order mark, if any, is not part of the first line)
        text = pathlib.Path(path).read_text(encoding="utf-8-sig")
        sets.extend(_parse_element_sets(text.splitlines(), str(path)))
    grouped = _by_catalog_number(sets, lambda s: s.catalog_number, lambda s: s.epoch)
    return {
        number: [line for element_set in group for line in element_set.lines]
        for number, group in grouped.items()
    }
