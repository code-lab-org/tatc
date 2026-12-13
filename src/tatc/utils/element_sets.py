"""
Reading files of two-line element sets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import os
import pathlib
from datetime import datetime, timedelta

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
    skipped.

    Args:
        *paths (str | os.PathLike): The files.

    Returns:
        dict[int, list[str]]: The lines of the element sets of each satellite,
            by catalog number (in order of first appearance).

    Raises:
        ValueError: If a first line of an element set is not followed by its
            second line, of the same catalog number.
    """
    sets: dict[int, dict[datetime, list[str]]] = {}
    for path in paths:
        lines = [
            line.rstrip()
            # a byte order mark, if any, is not part of the first line
            for line in pathlib.Path(path).read_text(encoding="utf-8-sig").splitlines()
        ]
        for number, line in enumerate(lines):
            if not (line.startswith("1 ") and len(line) >= 64):
                continue
            second = lines[number + 1] if number + 1 < len(lines) else ""
            if not second.startswith("2 ") or second[2:7] != line[2:7]:
                raise ValueError(
                    f"{path}, line {number + 1}: the first line of an element set "
                    "is not followed by its second line"
                )
            catalog_number = _parse_catalog_number(line[2:7])
            sets.setdefault(catalog_number, {})[_parse_epoch(line)] = [line, second]
    return {
        catalog_number: [line for epoch in sorted(epochs) for line in epochs[epoch]]
        for catalog_number, epochs in sets.items()
    }
