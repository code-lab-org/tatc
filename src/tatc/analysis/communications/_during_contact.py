"""
The options of when satellites downlink the data they observe during a
contact (see `tatc.analysis.compute_latencies`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any, Literal

import numpy as np
import pandas as pd

DuringContact = Literal["next", "end", "immediate"]
DuringContactOptions = DuringContact | Mapping[str, DuringContact]
_DURING_CONTACT = ("next", "end", "immediate")


def check_during_contact_option(option: Any, satellite: Any = None) -> None:
    """
    Checks a `during_contact` option (see `compute_latencies`), of a
    satellite, if named.
    """
    if not isinstance(option, str) or option not in _DURING_CONTACT:
        of = "" if satellite is None else f" of {satellite!r}"
        raise ValueError(
            f"during_contact{of} must be 'next', 'end', or 'immediate', "
            + f"not {option!r}"
        )


def check_during_contact(during_contact: DuringContactOptions) -> None:
    """
    Checks a `during_contact` option (see `compute_latencies`), or each
    satellite's of a mapping of satellites' names to options.
    """
    if isinstance(during_contact, Mapping):
        for satellite, option in during_contact.items():
            check_during_contact_option(option, satellite)
    else:
        check_during_contact_option(during_contact)


def _get_satellite_options(
    during_contact: DuringContactOptions, satellites: Any
) -> dict[Any, DuringContact]:
    """
    Gets the `during_contact` option of each of the satellites named
    (missing names, of platforms other than satellites, are skipped): the
    option given, or that of a mapping (which must name each).
    """
    names = list(dict.fromkeys(s for s in satellites if not pd.isna(s)))
    if isinstance(during_contact, Mapping):
        missing = sorted(set(names) - set(during_contact), key=str)
        if missing:
            raise ValueError(
                f"during_contact gives no option for the satellites {missing}"
            )
        return {name: during_contact[name] for name in names}
    return {name: during_contact for name in names}


def get_during_contact(
    observations: pd.DataFrame,
    during_contact: DuringContactOptions,
) -> DuringContact | np.ndarray:
    """
    Gets the `during_contact` option of each observation (see
    `compute_latencies`): the option given, or that of each observation's
    satellite, of a mapping of satellites' names (`"end"` for the
    observations of other platforms, which are not downlinked).
    """
    check_during_contact(during_contact)
    if not isinstance(during_contact, Mapping):
        return during_contact
    if "satellite" not in observations.columns:
        return np.full(len(observations), "end", dtype=object)
    satellites = pd.Series(observations["satellite"].to_numpy(), dtype=object)
    named = satellites.notna().to_numpy()
    options = _get_satellite_options(during_contact, satellites[named])
    return np.array(
        [options[s] if n else "end" for s, n in zip(satellites, named)],
        dtype=object,
    )


def get_routed_options(
    rows: pd.DataFrame,
    during_contact: DuringContactOptions,
    downlinks: pd.DataFrame,
) -> DuringContact | np.ndarray:
    """
    Gets the `during_contact` option of each satellite that holds data with
    crosslinks, its own observations' or data that reaches it over them
    (see `get_during_contact`): of a mapping, which need not name the
    satellites without downlinks (which only route the data).
    """
    if not isinstance(during_contact, Mapping) or "satellite" not in rows.columns:
        return get_during_contact(rows, during_contact)
    downlinking = set(downlinks["satellite"])
    routing = {
        name: "end"
        for name in pd.unique(rows["satellite"])
        if not pd.isna(name) and name not in during_contact and name not in downlinking
    }
    return get_during_contact(rows, {**routing, **during_contact})
