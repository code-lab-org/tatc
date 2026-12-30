"""
Checks of the inputs of `tatc.analysis.tasking.schedule_tasks`: the dwell
times of requests, and given opportunities and their angles.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Collection
from datetime import timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd


def get_dwells(
    requests: gpd.GeoDataFrame, dwell: timedelta | None
) -> dict[Any, pd.Timedelta]:
    """
    Gets the dwell time of each request (by label): its own (a `timedelta`
    or seconds) or the given one.
    """
    times = pd.Series(pd.NaT, index=requests.index, dtype="timedelta64[ns]")
    if "dwell" in requests.columns:
        values = requests["dwell"]
        if pd.api.types.is_numeric_dtype(values):
            times = pd.to_timedelta(values, unit="s")
        else:
            # each a time, or seconds (not nanoseconds, as pandas reads them)
            times = pd.Series(
                [
                    (
                        pd.Timedelta(seconds=float(value))
                        if isinstance(value, (int, float, np.number))
                        and not isinstance(value, bool)
                        and not pd.isna(value)
                        else pd.Timedelta(value)
                    )
                    for value in values
                ],
                index=requests.index,
                dtype="timedelta64[ns]",
            )
    if dwell is not None:
        times = times.fillna(pd.Timedelta(dwell))
    if times.isna().any():
        raise ValueError("give a dwell time, or one for each request")
    if (times <= pd.Timedelta(0)).any():
        raise ValueError(f"dwell times must be positive, not {times.min()}")
    return times.to_dict()


def _check_angles(opportunities: pd.DataFrame) -> None:
    """
    Checks the angles of given opportunities: both roll and pitch (and
    optionally yaw), or none, each finite and with as many samples as the
    others of its opportunity.
    """
    names = [name for name in ("roll", "pitch", "yaw") if name in opportunities]
    if not names:
        return
    if not {"roll", "pitch"} <= set(names):
        raise ValueError(
            f"opportunities with {names} angles need both roll and pitch angles"
        )
    for row in opportunities[names].itertuples(index=False):
        samples = [np.atleast_1d(np.asarray(value, dtype=float)) for value in row]
        if any(not np.isfinite(values).all() for values in samples):
            raise ValueError(
                "the roll, pitch, and yaw angles of opportunities must be finite"
            )
        if len({len(values) for values in samples}) > 1:
            raise ValueError(
                "the roll, pitch, and yaw angles of an opportunity must have "
                + "as many samples"
            )


def check_opportunities(
    opportunities: gpd.GeoDataFrame,
    requests: gpd.GeoDataFrame,
    imagers: Collection[str],
    uplinks: pd.DataFrame | None,
    columns: tuple[str, ...],
) -> gpd.GeoDataFrame:
    """
    Checks given opportunities (see `schedule_tasks`), which need columns,
    and gets them with UTC times, in order of start, those of requests by the
    satellites that image (`imagers`, by name).
    """
    if uplinks is not None:
        raise ValueError(
            "uplinks apply to the opportunities that schedule_tasks collects, "
            + "not to given ones"
        )
    if not requests.index.is_unique:
        raise ValueError("the labels of the requests (their index) must be unique")
    missing = [column for column in columns if column not in opportunities.columns]
    if missing:
        raise ValueError(f"the opportunities lack the columns {missing}")
    unknown = set(opportunities["request"]) - set(requests.index)
    if unknown:
        raise ValueError(
            f"opportunities of unknown requests: {sorted(unknown, key=str)[:5]}"
        )
    unknown = set(opportunities["satellite"]) - set(imagers)
    if unknown:
        raise ValueError(
            f"opportunities of unknown satellites (or of only sounders): "
            f"{sorted(unknown, key=str)[:5]}"
        )
    _check_angles(opportunities)
    found = opportunities.assign(
        start=pd.to_datetime(opportunities["start"], utc=True),
        end=pd.to_datetime(opportunities["end"], utc=True),
    )
    return found.sort_values(["start", "satellite"], kind="stable").reset_index(
        drop=True
    )
