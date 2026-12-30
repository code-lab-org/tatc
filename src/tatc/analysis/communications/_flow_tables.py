"""
The tables of the results of data flow analyses (see
`tatc.analysis.DataFlowResult`), from the schedule and storage of a simulation
(see `simulate` of `tatc.analysis.communications._link_simulation`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from datetime import datetime, timedelta

import numpy as np
import pandas as pd

from ..._core.time import to_utc_timestamp
from ...schemas import GroundStation, Relay, Satellite
from ._link_simulation import LINK_COLUMNS, build_empty_schedule
from ._storage import Storage


def build_runs(
    schedule: pd.DataFrame, start: datetime, end: datetime, step: timedelta
) -> pd.DataFrame:
    """
    Builds the runs of a schedule of links (see `simulate`): consecutive
    cells of a contact and transmitter, with their `start`, `end` (at most
    that of the grid of time), `volume`, `mean_rate`, `transmit_time`, and
    `capacity`.
    """
    columns = LINK_COLUMNS
    if schedule.empty:
        return pd.DataFrame(
            {
                **build_empty_schedule()[columns],
                "start": pd.Series([], dtype="datetime64[ns, UTC]"),
                "end": pd.Series([], dtype="datetime64[ns, UTC]"),
                "volume": pd.Series([], dtype=float),
                "mean_rate": pd.Series([], dtype=float),
                "transmit_time": pd.Series([], dtype="timedelta64[ns]"),
                "capacity": pd.Series([], dtype=float),
            }
        )
    frame = schedule.sort_values(
        ["contact", "transmitter_index", "cell"], kind="stable"
    )
    new_run = (
        (frame["contact"].diff() != 0)
        | (frame["transmitter_index"].diff() != 0)
        | (frame["cell"].diff() != 1)
    )
    frame = frame.assign(
        _run=new_run.cumsum(),
        _seconds=frame["fraction"] * step.total_seconds(),
        _sending=frame["volume"] / frame["rate"],
    )
    runs = frame.groupby("_run", sort=False).agg(
        **{column: (column, "first") for column in columns},
        _first=("cell", "first"),
        _last=("cell", "last"),
        volume=("volume", "sum"),
        capacity=("capacity", "sum"),
        _seconds=("_seconds", "sum"),
        _sending=("_sending", "sum"),
    )
    reference = to_utc_timestamp(start)
    # times in nanoseconds, as of the other results
    runs["start"] = pd.DatetimeIndex(
        reference + runs["_first"].to_numpy() * step
    ).as_unit("ns")
    runs["end"] = np.minimum(
        pd.DatetimeIndex(reference + (runs["_last"].to_numpy() + 1) * step).as_unit(
            "ns"
        ),
        to_utc_timestamp(end).as_unit("ns"),
    )
    runs["mean_rate"] = runs["capacity"] / runs["_seconds"]
    runs["transmit_time"] = pd.to_timedelta(runs["_sending"], unit="s").dt.as_unit("ns")
    runs = runs.sort_values(["start", "satellite"], kind="stable").reset_index(
        drop=True
    )
    return runs[
        [
            *columns,
            "start",
            "end",
            "volume",
            "mean_rate",
            "transmit_time",
            "capacity",
        ]
    ]


def build_cell_links(
    schedule: pd.DataFrame, start: datetime, step: timedelta
) -> pd.DataFrame:
    """
    Builds the links of each cell of a schedule (see `simulate`), with the
    `start` and `end` of the contact within the cell and the `capacity`.
    """
    begins = schedule["begins"].to_numpy(dtype=float)
    ends = begins + schedule["fraction"].to_numpy(dtype=float) * step.total_seconds()
    begins, ends = (
        (to_utc_timestamp(start) + pd.to_timedelta(times, unit="s")).as_unit("ns")
        for times in (begins, ends)
    )
    links = schedule[LINK_COLUMNS].assign(
        start=begins, end=ends, capacity=schedule["capacity"]
    )
    return links.sort_values(["start", "satellite"], kind="stable").reset_index(
        drop=True
    )


def get_endpoint_by_cell(
    schedule: pd.DataFrame, n_cells: int
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the ground station and relay of the fastest link of a satellite in
    each cell (missing in cells without one).
    """
    ground_station = np.full(n_cells, None, dtype=object)
    relay = np.full(n_cells, None, dtype=object)
    if len(schedule):
        best = schedule.sort_values("rate", ascending=False, kind="stable")
        best = best.drop_duplicates("cell")
        cells = best["cell"].to_numpy()
        ground_station[cells] = best["ground_station"].to_numpy()
        relay[cells] = best["relay"].to_numpy()
    return ground_station, relay


def build_storage(
    storages: Mapping[str, Storage], start: datetime, lengths: np.ndarray
) -> pd.DataFrame:
    """
    Builds the table of the storage of each satellite at the end of each cell
    of the grid of time (see `DataFlowResult.storage`), of cells of lengths
    (seconds).
    """
    edges = to_utc_timestamp(start) + pd.to_timedelta(np.cumsum(lengths), unit="s")
    columns = ["satellite", "time", "backlog", "generated", "delivered", "lost"]
    if not storages:
        return pd.DataFrame(columns=columns)
    return pd.concat(
        [
            pd.DataFrame(
                {
                    "satellite": name,
                    "time": edges,
                    "backlog": storage.backlog,
                    "generated": np.cumsum(storage.generated),
                    "delivered": np.cumsum(storage.delivered),
                    "lost": np.cumsum(storage.lost),
                }
            )
            for name, storage in storages.items()
        ],
        ignore_index=True,
    )


def build_summary(
    satellites: Sequence[Satellite], storages: Mapping[str, Storage]
) -> pd.DataFrame:
    """
    Builds the summary of the data flow of each satellite (see
    `DataFlowResult.summary`) from its storage (by name).
    """
    summaries = []
    for satellite in satellites:
        storage = storages[satellite.name]
        generated = float(storage.generated.sum())
        lost = float(storage.lost.sum())
        summaries.append(
            {
                "satellite": satellite.name,
                "generated": generated,
                "delivered": float(storage.delivered.sum()),
                "lost": lost,
                "loss_fraction": lost / generated if generated > 0 else 0.0,
                "peak_backlog": float(
                    max(storage.initial_backlog, storage.backlog.max(initial=0))
                ),
                "final_backlog": float(
                    storage.backlog[-1]
                    if len(storage.backlog)
                    else storage.initial_backlog
                ),
                "storage": (
                    satellite.resources.storage if satellite.resources else None
                ),
            }
        )
    return pd.DataFrame(
        summaries,
        columns=[
            "satellite",
            "generated",
            "delivered",
            "lost",
            "loss_fraction",
            "peak_backlog",
            "final_backlog",
            "storage",
        ],
    )


def build_utilization(
    schedule: pd.DataFrame,
    ground_stations: Sequence[GroundStation],
    relays: Sequence[Relay],
    duration: float,
    step: timedelta,
) -> pd.DataFrame:
    """
    Builds the table of the utilization of each ground station and relay satellite: its
    antennas, the fraction of their time taken, and the volume received.
    """
    seconds = schedule["fraction"].to_numpy() * step.total_seconds()
    is_relay = schedule["relay"].notna().to_numpy()
    members = []
    for station in ground_stations:
        taken = ~is_relay & (schedule["ground_station"] == station.name).to_numpy()
        antennas = station.communications.antennas if station.communications else None
        members.append((station.name, None, None, antennas, taken))
    for relay in relays:
        antennas = relay.communications.antennas if relay.communications else None
        for relay_satellite in relay.satellites:
            taken = (schedule["relay"] == relay.name).to_numpy() & (
                schedule["relay_satellite"] == relay_satellite.name
            ).to_numpy()
            members.append((None, relay.name, relay_satellite.name, antennas, taken))
    return pd.DataFrame(
        [
            {
                "ground_station": station,
                "relay": relay,
                "relay_satellite": relay_satellite,
                "antennas": antennas,
                "busy_fraction": (
                    seconds[taken].sum() / (antennas * duration)
                    if antennas and duration > 0
                    else np.nan
                ),
                "volume": float(schedule["volume"].to_numpy()[taken].sum()),
            }
            for station, relay, relay_satellite, antennas, taken in members
        ],
        columns=[
            "ground_station",
            "relay",
            "relay_satellite",
            "antennas",
            "busy_fraction",
            "volume",
        ],
    )
