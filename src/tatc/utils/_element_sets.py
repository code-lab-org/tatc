"""
Internal helpers parsing files of two-line element sets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Iterable
from datetime import datetime, timedelta
from typing import NamedTuple, TypeVar

_T = TypeVar("_T")

# the letters of the first character of an Alpha-5 catalog number (without I
# and O), for the numbers from 100000
ALPHA5 = "ABCDEFGHJKLMNPQRSTUVWXYZ"


def parse_catalog_number(field: str) -> int:
    """
    Gets the NORAD catalog number of the field of an element set (columns 3 to
    7 of its lines), in the Alpha-5 format for numbers from 100000.
    """
    field = field.strip()
    if field[:1].isalpha():
        return (ALPHA5.index(field[0].upper()) + 10) * 10000 + int(field[1:])
    return int(field)


def parse_epoch(line: str) -> datetime:
    """Gets the epoch (UTC, naive) of the first line of an element set."""
    year = int(line[18:20])
    year += 2000 if year < 57 else 1900
    return datetime(year, 1, 1) + timedelta(days=float(line[20:32]) - 1)


class ElementSet(NamedTuple):
    """A two-line element set, with the name of the line before it (if any)."""

    name: str | None
    catalog_number: int
    epoch: datetime
    lines: tuple[str, str]


def is_line(line: str, number: int) -> bool:
    """Whether a line is line `number` (1 or 2) of an element set."""
    return line.startswith(f"{number} ") and len(line) >= 64


_COLUMNS = (
    ((8, 23, 32, 34, 43, 52, 61, 63), " . .    "),
    ((7, 11, 16, 20, 25, 33, 37, 42, 46, 51), " . .  . . "),
)
"""The positions (from 0) in each line of an element set of the spaces between
its fields and the decimal points within them, and these characters."""


def compute_checksum(line: str) -> int:
    """Gets the checksum of the first 68 characters of a line of an element
    set: the last digit of the sum of its digits, with a minus sign as 1."""
    return sum(int(c) if c.isdigit() else c == "-" for c in line[:68]) % 10


def check_lines(first: str, second: str) -> None:
    """
    Checks the two lines of an element set: that they are its first and
    second lines, with their fields in their columns, of the same catalog
    number, and that their checksums (in column 69, which some files leave
    out) are those of their contents.

    Raises:
        ValueError: If they are not.
    """
    for number, line, (positions, characters) in zip((1, 2), (first, second), _COLUMNS):
        if not is_line(line, number) or any(
            line[p] != c for p, c in zip(positions, characters)
        ):
            raise ValueError(
                f"not line {number} of an element set, or its fields are not in "
                f"their columns: {line!r}"
            )
        checksum = line[68:69].strip()
        if checksum and checksum != str(compute_checksum(line)):
            raise ValueError(
                f"the checksum of line {number} of an element set is {checksum}, "
                f"not {compute_checksum(line)}, that of its contents, so that it "
                f"may be corrupted: {line!r}"
            )
    if first[2:7] != second[2:7]:
        raise ValueError(
            "the lines of an element set have different catalog numbers: "
            f"{first[2:7]!r} and {second[2:7]!r}"
        )


def parse_element_sets(lines: Iterable[str], origin: str = "") -> list[ElementSet]:
    """
    Parses the two-line element sets of lines, each with the name of the
    line before it, if any (with or without the prefix `0 ` of three-line
    sets): lines that are not element sets, other than blank lines, name the
    set that follows.

    Raises:
        ValueError: If a first line of an element set is not followed by its
            second line, of the same catalog number, or a second line follows
            no first line (at a line of the origin, such as a file), or if
            there are lines but no element sets (as of an error page).
    """
    rows = [line.rstrip() for line in lines]
    where = f"{origin}, " if origin else ""
    sets, name, index = [], None, 0
    while index < len(rows):
        line = rows[index]
        if is_line(line, 1):
            second = rows[index + 1] if index + 1 < len(rows) else ""
            if not second.startswith("2 ") or second[2:7] != line[2:7]:
                raise ValueError(
                    f"{where}line {index + 1}: the first line of an element set "
                    "is not followed by its second line"
                )
            sets.append(
                ElementSet(
                    name,
                    parse_catalog_number(line[2:7]),
                    parse_epoch(line),
                    (line, second),
                )
            )
            name, index = None, index + 2
            continue
        if is_line(line, 2):
            raise ValueError(
                f"{where}line {index + 1}: the second line of an element set "
                "follows no first line"
            )
        if line.strip():
            name = (line[2:] if line.startswith("0 ") else line).strip()
        index += 1
    if not sets and name is not None:
        raise ValueError(
            f"{where}no two-line element sets in the text, which ends with {name[:60]!r}"
        )
    return sets


def by_catalog_number(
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
