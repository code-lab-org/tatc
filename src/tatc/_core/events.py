"""
The times of tables of events.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import pandas as pd


def get_event_times(events: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    """
    Gets when events begin (`onset`) and end (`expires`, if they have this column), as
    UTC times. An event without an end has none (NaT).

    Raises:
        ValueError: If there is no `onset` column, or an onset is missing.
    """
    if "onset" not in events.columns:
        raise ValueError("events require an onset column")
    onsets = pd.to_datetime(events["onset"], utc=True)
    if onsets.isna().any():
        raise ValueError("every event requires an onset")
    if "expires" in events.columns:
        return onsets, pd.to_datetime(events["expires"], utc=True)
    return onsets, pd.Series(pd.NaT, index=events.index, dtype="datetime64[ns, UTC]")
