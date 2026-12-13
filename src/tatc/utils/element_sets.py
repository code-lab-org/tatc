"""
Reading files of two-line element sets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import os
import pathlib
from ._element_sets import ElementSet, by_catalog_number, parse_element_sets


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
    sets: list[ElementSet] = []
    for path in paths:
        # (a byte order mark, if any, is not part of the first line)
        text = pathlib.Path(path).read_text(encoding="utf-8-sig")
        sets.extend(parse_element_sets(text.splitlines(), str(path)))
    grouped = by_catalog_number(sets, lambda s: s.catalog_number, lambda s: s.epoch)
    return {
        number: [line for element_set in group for line in element_set.lines]
        for number, group in grouped.items()
    }
