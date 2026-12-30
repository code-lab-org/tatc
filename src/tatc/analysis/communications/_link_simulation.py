"""
The simulation of the links and storage of satellites, cell by cell of a grid
of time (see `tatc.analysis.compute_data_flow`): the ground stations and relay
satellites that receive links, the links that satellites can take, and those
that they take.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from datetime import timedelta

import numpy as np
import pandas as pd

from ...schemas import GroundStation, Relay, Satellite
from ...schemas.communication import DataFlow
from ._observation_data import GenerationProfile
from ._storage import Storage
from .link_sampling import _get_terminals, compute_link_rates

ENDPOINT_COLUMNS = ["ground_station", "relay", "relay_satellite"]
"""The columns that identify the endpoint of a link."""

LINK_COLUMNS = ["satellite", "transmitter", "transmitter_index", *ENDPOINT_COLUMNS]
"""The columns that identify a link."""


def _index_transmitters(
    satellite: Satellite,
) -> tuple[Satellite, dict[str, tuple[int, str]]]:
    """
    Gets a copy of a satellite whose transmitters are named by their index
    (unnamed transmitters of the same band and link share a name), and the
    index and name of each transmitter by its name in the copy.
    """
    indexed = satellite
    communications = satellite.communications
    if communications is not None and communications.transmitters:
        indexed = satellite.model_copy(
            update={
                "communications": communications.model_copy(
                    update={
                        "transmitters": [
                            transmitter.model_copy(update={"name": str(index)})
                            for index, transmitter in enumerate(
                                communications.transmitters
                            )
                        ]
                    }
                )
            }
        )
    return indexed, {
        renamed.name: (index, terminal.name)
        for index, (renamed, terminal) in enumerate(
            zip(_get_terminals(indexed), _get_terminals(satellite))
        )
    }


def compute_indexed_rates(
    samples: pd.DataFrame,
    satellites: Sequence[Satellite],
    ground_stations: Sequence[GroundStation],
    relays: Sequence[Relay],
) -> pd.DataFrame:
    """
    Computes the rates of links (see `link_sampling.compute_link_rates`),
    with the `transmitter_index` of each transmitter within its satellite.
    """
    indexed = [_index_transmitters(satellite) for satellite in satellites]
    rates = compute_link_rates(
        samples, [renamed for renamed, _ in indexed], ground_stations, relays
    )
    keys = {
        (satellite.name, name): key
        for satellite, (_, names) in zip(satellites, indexed)
        for name, key in names.items()
    }
    found = [keys[pair] for pair in zip(rates["satellite"], rates["transmitter"])]
    return rates.assign(
        transmitter=pd.Series(
            [name for _, name in found], index=rates.index, dtype=object
        ),
        transmitter_index=np.array([index for index, _ in found], dtype="int64"),
    )


def _get_endpoint_key(row: tuple) -> tuple:
    """Gets the key of the endpoint of a link: a ground station or relay satellite."""
    ground_station, relay, relay_satellite = row
    if relay is not None:
        return ("relay", relay, relay_satellite)
    return ("ground_station", ground_station, None)


def build_empty_schedule() -> pd.DataFrame:
    """Gets an empty schedule of links (see `simulate`)."""
    return pd.DataFrame(
        {
            **{
                column: pd.Series([], dtype=object)
                for column in ["satellite", "transmitter", *ENDPOINT_COLUMNS]
            },
            "transmitter_index": pd.Series([], dtype="int64"),
            "contact": pd.Series([], dtype="int64"),
            "cell": pd.Series([], dtype="int64"),
            "begins": pd.Series([], dtype=float),
            "fraction": pd.Series([], dtype=float),
            "rate": pd.Series([], dtype=float),
            "capacity": pd.Series([], dtype=float),
            "volume": pd.Series([], dtype=float),
        }
    )


@dataclass(frozen=True)
class Endpoints:
    """The ground stations and relay satellites that receive links, by key."""

    index: dict[tuple, int]
    antennas: list[float]
    min_access_times: list[float]
    feeder_rates: list[float]

    @classmethod
    def of(
        cls, ground_stations: Sequence[GroundStation], relays: Sequence[Relay]
    ) -> Endpoints:
        """Gets the endpoints of ground stations and relays."""
        endpoints = cls({}, [], [], [])
        for station in ground_stations:
            endpoints.add(
                ("ground_station", station.name, None),
                station.communications.antennas if station.communications else np.inf,
                station.min_access_time,
                np.inf,
            )
        for relay in relays:
            communications = relay.communications
            for relay_satellite in relay.satellites:
                endpoints.add(
                    ("relay", relay.name, relay_satellite.name),
                    communications.antennas if communications else np.inf,
                    relay.min_access_time,
                    (
                        communications.feeder_rate
                        if communications and communications.feeder_rate
                        else np.inf
                    ),
                )
        return endpoints

    def add(
        self, key: tuple, antennas: float, min_access_time: timedelta, feeder: float
    ) -> None:
        """Adds an endpoint."""
        self.index[key] = len(self.antennas)
        self.antennas.append(antennas)
        self.min_access_times.append(min_access_time.total_seconds())
        self.feeder_rates.append(feeder)


class _Links:
    """
    The links that satellites can take in each cell of the grid of time (see
    `link_sampling.compute_link_rates`), sorted by cell and then by
    decreasing rate (a satellite's faster links first), from which links are
    scheduled cell by cell.
    """

    def __init__(
        self,
        rates: pd.DataFrame,
        satellites: Sequence[Satellite],
        endpoints: Endpoints,
        n_cells: int,
        step: timedelta,
    ):
        frame = rates[(rates["cell"] >= 0) & (rates["cell"] < n_cells)]
        sat_index = {s.name: i for i, s in enumerate(satellites)}
        frame = frame[frame["satellite"].isin(sat_index)].reset_index(drop=True)
        values = frame[ENDPOINT_COLUMNS].astype(object)
        values = values.where(values.notna(), None)
        keys = [_get_endpoint_key(row) for row in values.itertuples(index=False)]
        known = np.array([key in endpoints.index for key in keys], dtype=bool)
        frame = frame[known].reset_index(drop=True)
        endpoint = np.array(
            [endpoints.index[key] for key, ok in zip(keys, known) if ok], dtype=int
        )
        satellite = frame["satellite"].map(sat_index).to_numpy(dtype=int)
        # transmitters by their index within the satellite (names may repeat)
        transmitter = pd.factorize(
            pd.Series(list(zip(satellite, frame["transmitter_index"])), dtype=object)
        )[0]
        seconds = frame["fraction"].to_numpy(dtype=float) * step.total_seconds()
        # the time left in each contact of a transmitter from each cell
        remaining = (
            pd.Series(seconds[::-1])
            .groupby([frame["contact"].to_numpy()[::-1], transmitter[::-1]], sort=False)
            .cumsum()
            .to_numpy()[::-1]
        )
        order = np.lexsort(
            (-frame["rate"].to_numpy(dtype=float), frame["cell"].to_numpy())
        )
        self.frame = frame
        self.order = order
        self.bounds = np.searchsorted(
            frame["cell"].to_numpy()[order], np.arange(n_cells + 1)
        ).tolist()
        self.satellite = satellite[order].tolist()
        self.transmitter = transmitter[order].tolist()
        self.endpoint = endpoint[order].tolist()
        self.contact = frame["contact"].to_numpy()[order].tolist()
        self.rate = frame["rate"].to_numpy(dtype=float)[order].tolist()
        self.seconds = seconds[order].tolist()
        self.remaining = remaining[order].tolist()
        self.endpoints = endpoints

    def schedule(
        self,
        cell: int,
        wants: np.ndarray,
        waiting: np.ndarray,
        active: dict[int, int],
    ) -> list[tuple[int, float]]:
        """
        Schedules the links of a cell: links in progress (`active`, the contact
        of each transmitter) continue while their contacts last, then
        satellites that want links take free antennas, the longest `waiting`
        first (updated for those that request one), each its fastest link
        first, if its contact lasts the endpoint's minimum access time.

        Returns:
            list[tuple[int, float]]: The links taken (their rows, in sorted
                order) and their rates (bits per second).
        """
        first, last = self.bounds[cell], self.bounds[cell + 1]
        if last <= first:
            active.clear()
            return []
        endpoints = self.endpoints
        occupied: dict[int, int] = {}
        fed: dict[int, float] = {}
        busy: set[int] = set()
        grants: list[tuple[int, float]] = []

        def take(row: int) -> bool:
            endpoint = self.endpoint[row]
            rate = min(
                self.rate[row], endpoints.feeder_rates[endpoint] - fed.get(endpoint, 0)
            )
            if occupied.get(endpoint, 0) >= endpoints.antennas[endpoint] or rate <= 0:
                return False
            occupied[endpoint] = occupied.get(endpoint, 0) + 1
            fed[endpoint] = fed.get(endpoint, 0) + rate
            busy.add(self.transmitter[row])
            grants.append((row, rate))
            return True

        available = {
            (self.contact[r], self.transmitter[r]): r for r in range(first, last)
        }
        for transmitter, contact in list(active.items()):
            row = available.get((contact, transmitter))
            if row is None or not take(row):
                del active[transmitter]
        requests = [
            r
            for r in range(first, last)
            if self.transmitter[r] not in busy
            and wants[self.satellite[r]]
            and self.remaining[r] >= endpoints.min_access_times[self.endpoint[r]]
        ]
        for r in requests:
            waiting[self.satellite[r]] = min(waiting[self.satellite[r]], cell)
        requests.sort(
            key=lambda r: (waiting[self.satellite[r]], self.satellite[r], -self.rate[r])
        )
        for row in requests:
            if self.transmitter[row] not in busy and take(row):
                active[self.transmitter[row]] = self.contact[row]
        return grants


def _get_volume_to_come(
    profile: GenerationProfile | None, time: float, duration: float
) -> float:
    """
    Gets the volume that observations generate in a duration after a time
    (seconds): none for a satellite without a profile of its observations.
    """
    if profile is None:
        return 0.0
    now, last = profile.get_volume([time, time + duration])
    return float(last - now)


def simulate(
    rates: pd.DataFrame,
    satellites: Sequence[Satellite],
    endpoints: Endpoints,
    generation: np.ndarray,
    model: DataFlow,
    profiles: Sequence[GenerationProfile | None],
) -> tuple[pd.DataFrame, dict[str, Storage]]:
    """
    Simulates the links and storage of satellites cell by cell of the grid of
    time (see `compute_data_flow`).

    Args:
        rates (pandas.DataFrame): The rates of links in each cell (see
            `link_sampling.compute_link_rates`).
        satellites (Sequence[Satellite]): The satellites.
        endpoints (Endpoints): The ground stations and relay satellites.
        generation (numpy.ndarray): The volume each satellite generates in each
            cell (shape: satellites by cells).
        model (DataFlow): The options of the analysis.
        profiles (Sequence[GenerationProfile | None]): The profile of the data
            that each satellite generates by its observations, or `None` for
            one that generates data continuously.

    Returns:
        tuple[pandas.DataFrame, dict[str, Storage]]: The cells of the links
            taken, and the storage of each satellite.
    """
    n_sats, n_cells = generation.shape
    limits = np.array(
        [
            s.resources.storage if s.resources and s.resources.storage else np.inf
            for s in satellites
        ]
    )
    backlog = np.minimum(np.full(n_sats, float(model.initial_backlog)), limits)
    initial = backlog.copy()
    # without streaming, the data generated during a link's contact (the
    # newest stored), held until the end of the contact
    held = np.zeros(n_sats)
    lost = np.zeros((n_sats, n_cells))
    delivered = np.zeros((n_sats, n_cells))
    stored = np.zeros((n_sats, n_cells))
    links = _Links(rates, satellites, endpoints, n_cells, model.step)
    step_s = model.step.total_seconds()
    observing = [
        (s, profile) for s, profile in enumerate(profiles) if profile is not None
    ]

    active: dict[int, int] = {}  # the contact of each transmitter's link
    waiting = np.full(n_sats, np.inf)  # the cell since which each has waited
    taken: list[tuple[int, float, float]] = []
    for k in range(n_cells):
        # satellites want links while they store or generate more than the
        # minimum backlog (or always, holding links to the ends of contacts)
        wants = (
            backlog + generation[:, k] > model.min_backlog
            if model.release == "empty"
            else np.ones(n_sats, dtype=bool)
        )
        grants = links.schedule(k, wants, waiting, active)
        capacity = np.zeros(n_sats)
        later = np.zeros(n_sats)  # the capacity left in contacts after the cell
        rest = np.zeros(n_sats)  # the time left in contacts after the cell
        for row, rate in grants:
            s, left = links.satellite[row], links.remaining[row] - links.seconds[row]
            capacity[s] += rate * links.seconds[row]
            later[s] += rate * left
            rest[s] = max(rest[s], left)
        waiting[(capacity > 0) | ~wants] = np.inf
        # without streaming, links hold the data generated during their
        # contacts while the capacity left (at the current rates) can carry
        # the data stored and still to generate, to play it back at the ends
        # of the contacts
        holding = np.zeros(n_sats, dtype=bool)
        if not model.streaming:
            needed = backlog + generation[:, k] * (1 + rest / step_s)
            for s, profile in observing:
                # that of the observations still to come, not at the current rate
                if capacity[s] > 0:
                    needed[s] = (
                        backlog[s]
                        + generation[s, k]
                        + _get_volume_to_come(profile, step_s * (k + 1), rest[s])
                    )
            holding = (capacity > 0) & (later >= needed * (1 - 1e-9))
        # first in, first out storage, losing data generated while it is full
        sendable = np.where(holding, backlog - held, backlog + generation[:, k])
        delivered[:, k] = np.minimum(capacity, sendable)
        level = backlog + generation[:, k] - delivered[:, k]
        lost[:, k] = np.maximum(0.0, level - limits)
        stored[:, k] = backlog = np.minimum(level, limits)
        held = np.where(holding, held + generation[:, k] - lost[:, k], 0.0)
        for row, rate in grants:
            s, left = links.satellite[row], links.remaining[row] - links.seconds[row]
            # the volume delivered through each link, by its share of capacity
            share = rate * links.seconds[row] / capacity[s] if capacity[s] > 0 else 0
            taken.append((links.order[row], rate, share * delivered[s, k]))
            if (
                model.release == "empty"
                and backlog[s] <= 0
                and (
                    model.streaming
                    or generation[s, k] <= 0
                    and _get_volume_to_come(profiles[s], step_s * (k + 1), left) <= 0
                )
            ):
                # released once the satellite's storage empties (without
                # streaming, held while it generates data to play back, or
                # observations to come in the contact will)
                active.pop(links.transmitter[row], None)
    storages = {
        s.name: Storage(
            generated=generation[i],
            lost=lost[i],
            delivered=delivered[i],
            backlog=stored[i],
            initial_backlog=float(initial[i]),
            profile=profiles[i],
        )
        for i, s in enumerate(satellites)
    }
    if not taken:
        return build_empty_schedule(), storages
    rows, taken_rates, volumes = zip(*taken)
    schedule = links.frame.iloc[list(rows)][
        [
            "satellite",
            "transmitter",
            *ENDPOINT_COLUMNS,
            "transmitter_index",
            "contact",
            "cell",
            "fraction",
            "begins",
        ]
    ].reset_index(drop=True)
    schedule["rate"] = taken_rates
    schedule["capacity"] = (
        schedule["rate"] * schedule["fraction"] * model.step.total_seconds()
    )
    schedule["volume"] = volumes
    return schedule, storages
