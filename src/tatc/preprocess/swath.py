"""
Instruments sized for a swath at the altitude of each satellite.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TypeVar

import numpy as np

from ..schemas.instrument import Instrument
from ..schemas.space.base import SpaceSystem
from ..utils.observation import (
    field_of_regard_to_swath_width,
    swath_width_to_field_of_regard,
)

System = TypeVar("System", bound=SpaceSystem)


def _with_swath(
    system: System,
    swath_width: float,
    instrument_index: int,
    instrument: Instrument | None,
    elevation: float,
) -> System:
    """
    Gets a space system whose instrument (at an index) has the field of
    regard of a swath at the mean altitude of its orbit.
    """
    instruments = list(system.instruments)
    if not 0 <= instrument_index < len(instruments):
        raise ValueError(
            f"{system.name!r} has no instrument at index {instrument_index} "
            + f"(it has {len(instruments)})"
        )
    base = instrument if instrument is not None else instruments[instrument_index]
    if type(base) is not Instrument:  # pylint: disable=unidiomatic-typecheck
        raise TypeError(
            "the swath of a field of regard is that of an Instrument, not a "
            + f"{type(base).__name__} (instrument {base.name!r} of {system.name!r})"
        )
    altitude = system.orbit.get_mean_altitude()
    horizon = float(field_of_regard_to_swath_width(altitude, 180, elevation))
    field_of_regard = float(
        swath_width_to_field_of_regard(altitude, swath_width, elevation)
    )
    if (
        not 0 < swath_width <= horizon
        or not np.isfinite(field_of_regard)
        or not 0 < field_of_regard <= 180
    ):
        raise ValueError(
            f"a swath of {swath_width} m is not observable from {system.name!r} "
            + f"at {altitude:.0f} m"
        )
    instruments[instrument_index] = base.model_copy(
        update={"field_of_regard": field_of_regard}
    )
    return system.model_copy(update={"instruments": instruments})


def with_swath_width(
    systems: System | Sequence[System],
    swath_width: float,
    *,
    instrument_index: int = 0,
    instrument: Instrument | None = None,
    elevation: float = 0.0,
) -> System | list[System]:
    """
    Sizes an instrument of each satellite (or constellation) for a swath: its
    field of regard is that which spans the swath on the ground at the mean
    altitude of the satellite's orbit (see
    `tatc.utils.swath_width_to_field_of_regard`), so that satellites at
    different altitudes, such as a fleet built from element sets (see
    `satellites_from_element_sets`), observe swaths of the same width rather
    than fields of regard of the same angle::

        fleet = with_swath_width(satellites_from_element_sets("planet.txt"), 25e3)

    The altitude is that of the orbit's first element set (for an orbit of
    several, see `GeneralPerturbationsOrbit.get_mean_altitude`) or of a
    constellation's orbit (that of its members).

    Args:
        systems (SpaceSystem | Sequence[SpaceSystem]): The satellites or
            constellations.
        swath_width (float): The width (meters) of the swath on the ground.
        instrument_index (int): The index of the instrument to size (default
            0, the first).
        instrument (Instrument | None): An instrument to size in place of the
            one at the index (such as a camera named for the study), or
            `None` (default) to size the one at the index.
        elevation (float): The elevation (meters) of the swath above the mean
            Earth radius (default 0).

    Returns:
        SpaceSystem | list[SpaceSystem]: the satellites (or constellations),
            copied with the instrument sized, as one or a list, as given

    Raises:
        TypeError: If the instrument is not an `Instrument` (whose field of
            regard alone sets its swath).
        ValueError: If a satellite has no instrument at the index, or the
            swath is not positive or reaches beyond the horizon of its
            altitude.
    """
    if isinstance(systems, SpaceSystem):
        return _with_swath(
            systems, swath_width, instrument_index, instrument, elevation
        )
    return [
        _with_swath(system, swath_width, instrument_index, instrument, elevation)
        for system in systems
    ]
