"""
Methods to command satellites: the time each satellite receives a command
(such as a request to image a target) through its uplink contacts with
ground stations or relays (see `collect_downlinks` and
`collect_relay_contacts`, whose contacts carry commands up as they carry
data down), so that tasked observations follow their commands (see
`compute_event_responses` and `schedule_tasks`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta
from typing import Any

import numpy as np
import pandas as pd


def _get_utc(values: Any) -> pd.Series:
    """Gets times as timezone-aware (UTC) times in nanoseconds."""
    return pd.Series(pd.to_datetime(pd.Series(values), utc=True)).dt.as_unit("ns")


def compute_command_times(
    satellites: Any,
    times: Any,
    uplinks: pd.DataFrame,
    *,
    delay: timedelta = timedelta(0),
) -> pd.Series:
    """
    Computes the time each satellite receives a command that is ready at a
    time (plus a `delay`, such as to plan it): at once, if one of its uplink
    contacts is in progress then, or else at the start of its next contact
    (`NaT` if none). The contacts of a satellite may overlap (such as with
    several ground stations or relays), and carry commands instantaneously.

    Args:
        satellites (array-like): The name of the satellite of each command.
        times (array-like): The time each command is ready (times without
            time zones are UTC).
        uplinks (pandas.DataFrame): The uplink contacts: the `satellite`,
            `start`, and `end` of each (such as of `collect_downlinks` or
            `collect_relay_contacts`).
        delay (datetime.timedelta): The time from when a command is ready to
            when it may be sent.

    Returns:
        pandas.Series: the time each command is received (UTC), in the order
            given

    Raises:
        ValueError: if the uplinks lack a column, or the satellites and times
            differ in number.
    """
    missing = [c for c in ("satellite", "start", "end") if c not in uplinks.columns]
    if missing:
        raise ValueError(f"the uplinks have no columns {missing}")
    names = np.asarray(satellites, dtype=object)
    ready = _get_utc(times) + pd.Timedelta(delay)
    if len(names) != len(ready):
        raise ValueError("expected a time of each satellite's command")
    # (satellites as series of objects, as pandas would infer another dtype for
    # names than for none, and commands or contacts may have none)
    queries = pd.DataFrame(
        {
            "_row": np.arange(len(names)),
            "satellite": pd.Series(names, dtype=object),
            "ready": ready.array,
        }
    )
    contacts = pd.DataFrame(
        {
            "satellite": pd.Series(
                uplinks["satellite"].to_numpy(dtype=object), dtype=object
            ),
            "start": _get_utc(uplinks["start"]).array,
            "end": _get_utc(uplinks["end"]).array,
        }
    ).sort_values(["satellite", "start"], kind="stable")
    # the latest end of the contacts of each satellite started by each start,
    # so that a contact in progress is found among overlapping contacts
    contacts["reach"] = contacts.groupby("satellite", sort=False)["end"].cummax()
    contacts = contacts.sort_values("start", kind="stable")
    valid = queries["ready"].notna()
    ordered = queries[valid].sort_values("ready", kind="stable")
    before = pd.merge_asof(
        ordered,
        contacts[["satellite", "start", "reach"]],
        left_on="ready",
        right_on="start",
        by="satellite",
        direction="backward",
    )
    after = pd.merge_asof(
        ordered,
        contacts[["satellite", "start"]].rename(columns={"start": "next"}),
        left_on="ready",
        right_on="next",
        by="satellite",
        direction="forward",
    )
    in_progress = (before["reach"] >= before["ready"]).fillna(False)
    received = before["ready"].where(in_progress, after["next"])
    # (in the order given, with none for a command that is never ready)
    return pd.Series(received.array, index=ordered["_row"].to_numpy()).reindex(
        range(len(names))
    )
