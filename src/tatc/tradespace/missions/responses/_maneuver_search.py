"""
The search of the maneuvers of satellites that observe the most of events (see
`tatc.tradespace.missions.responses.maneuvers`): what the observations of each move cover of
the events, and the moves of each satellite that are worth the most together.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copy
import math
from collections.abc import Sequence
from datetime import datetime, timedelta
from typing import Any, Literal, NamedTuple

import geopandas as gpd
import numpy as np
import pandas as pd

from ...._core.events import get_event_times
from ...._core.geometry import hash_geometries
from ...._core.time import get_elapsed_time, to_utc_timestamp
from ....analysis import collect_observations
from ....schemas import Satellite
from ...executors import _get_executor, count_workers

ManeuverObjective = Literal["time", "events", "looks"]
"""What the maneuvers of satellites are chosen for (see `ManeuverPlanner`)."""

TOLERANCE = 1e-6
"""The tolerance of a delta-v (meters per second) and of a value, for rounding."""

_MOST_LABELS = 64
"""The most ways to reach a place that a search keeps, of more delta-v for more
value."""

_BLOCK = 60
"""The number of successive steps of time that a search leaves out together."""

_MARGIN = 60.0
"""The time (seconds) beyond the least of an access for which passes are observed
before and after a period, to see them as they are and not as the period cuts them."""


class Layer(NamedTuple):
    """
    The moves of a satellite at a decision, between each two of its places: their
    delta-v (infinite if not possible) and the rows of what it observes until
    the next decision (see `Coverage`).
    """

    costs: np.ndarray
    rows: np.ndarray


class Coverage:  # pylint: disable=too-many-instance-attributes
    """
    What the observations of satellites cover of events, as rows of the atoms of
    their value: the steps of time of each event, for the time in which it is in
    view, or the events themselves.
    """

    def __init__(
        self,
        events: gpd.GeoDataFrame,
        window: tuple[datetime, datetime],
        objective: ManeuverObjective,
        time_step: timedelta,
        instrument_index: int | None,
        min_elevation_angle: float,
    ):
        # pylint: disable=too-many-arguments,too-many-positional-arguments
        self.objective = objective
        self.instrument_index = instrument_index
        self.min_elevation_angle = min_elevation_angle
        self.horizon = get_elapsed_time(*window).total_seconds()
        self.origin = to_utc_timestamp(window[0])
        self.step = time_step.total_seconds()
        frame = events if events.crs is None else events.to_crs(4326)
        if not (frame.geometry.geom_type == "Point").all():
            raise ValueError("events must be at points")
        self.hashes = np.asarray(hash_geometries(frame.geometry), dtype=object)
        distinct = ~pd.Series(self.hashes).duplicated().to_numpy()
        self.points = gpd.GeoSeries(frame.geometry[distinct], crs=4326)
        self.places = self.hashes[distinct]
        onsets, expires = (
            self._get_seconds(times) for times in get_event_times(events)
        )
        if (expires < onsets).any():
            raise ValueError("an event expires before its onset")
        horizon = self.horizon
        expires = np.where(np.isnan(expires), horizon, expires)
        # (an event that is over before the first decision, or begins after the
        # end, has no time)
        self.onsets = np.clip(onsets, 0, horizon)
        self.expires = np.maximum(np.clip(expires, 0, horizon), self.onsets)
        values = np.ones(len(events))
        if "value" in events.columns:
            values = events["value"].to_numpy(dtype=float)
            if not ((values >= 0) & np.isfinite(values)).all():
                raise ValueError(
                    "the values of events must be finite, and zero or positive"
                )
        if objective == "time":
            # the steps whose middles are within each event
            self.first = np.ceil(self.onsets / self.step - 0.5).astype(int)
            counts = np.ceil(self.expires / self.step - 0.5).astype(int) - self.first
            self.offsets = np.concatenate([[0], np.cumsum(counts)])
            self.atom_events = np.repeat(np.arange(len(events)), counts)
            self.weights = values[self.atom_events] * self.step
        else:
            self.atom_events = np.arange(len(events))
            self.weights = values
        self._rows: list[np.ndarray] = [np.zeros(0, dtype=int)]
        self._matrix: Any = None

    def _get_seconds(self, times: pd.Series) -> np.ndarray:
        """Gets times as seconds from the first decision (or NaN)."""
        elapsed = pd.to_datetime(times, utc=True) - self.origin
        return elapsed.dt.total_seconds().to_numpy()

    def observe(
        self, satellites: list[Satellite], start: float, end: float
    ) -> gpd.GeoDataFrame | None:
        """
        Collects the observations of the events by satellites between two times
        (seconds from the first decision), or `None` without events then. Those in
        progress at these times are not cut there, but go on for a while.
        """
        active = (
            (self.onsets < end) & (self.expires > start) & (self.expires > self.onsets)
        )
        if not active.any():
            return None
        margin = _MARGIN + max(
            (
                instrument.min_access_time.total_seconds()
                for satellite in satellites
                for instrument in satellite.instruments
            ),
            default=0.0,
        )
        start = max(start, self.onsets[active].min()) - margin
        end = min(end, self.expires[active].max()) + margin
        start, end = max(start, 0.0), min(end, self.horizon)
        observations = collect_observations(
            self.points[np.isin(self.places, self.hashes[active])],
            satellites,
            (self.origin + pd.Timedelta(seconds=start)).to_pydatetime(warn=False),
            (self.origin + pd.Timedelta(seconds=end)).to_pydatetime(warn=False),
            instrument_index=self.instrument_index,
            min_elevation_angle=self.min_elevation_angle,
        )
        begins = self._get_seconds(observations["start"])
        ends = self._get_seconds(observations["end"])
        kept = np.zeros(len(observations), dtype=bool)
        hashes = observations["target_hash"].to_numpy(dtype=object)
        for event in np.flatnonzero(active):
            kept |= (
                (hashes == self.hashes[event])
                & (ends > self.onsets[event])
                & (begins < self.expires[event])
            )
        return observations[kept].reset_index(drop=True)

    def get_atoms(
        self,
        observations: gpd.GeoDataFrame | None,
        start: float,
        end: float,
        arrives: bool = False,
    ) -> np.ndarray:
        """
        Gets the atoms that observations cover between two times (seconds from the
        first decision): the steps of time, or the events (once for each
        observation). A look at an event is of the period in which it begins, as it
        would count twice if of each that it spans, unless the satellite arrives at
        its place at the start, and so begins all of its looks there.
        """
        if observations is None or observations.empty:
            return self._rows[0]
        begins = self._get_seconds(observations["start"])
        ends = self._get_seconds(observations["end"])
        hashes = observations["target_hash"].to_numpy(dtype=object)
        atoms = [self._rows[0]]
        for event in np.flatnonzero(np.isin(self.hashes, hashes)):
            here = hashes == self.hashes[event]
            lows = np.maximum(begins[here], self.onsets[event])
            highs = np.minimum(ends[here], self.expires[event])
            if self.objective == "looks" and not arrives:
                highs = np.where((lows >= start) & (lows < end), highs, lows)
            else:
                lows, highs = np.maximum(lows, start), np.minimum(highs, end)
            for low, high in zip(lows, highs):
                if high <= low:
                    continue
                if self.objective != "time":
                    atoms.append(np.array([event]))
                    continue
                steps = np.arange(
                    math.ceil(low / self.step - 0.5), math.ceil(high / self.step - 0.5)
                )
                atoms.append(self.offsets[event] + steps - self.first[event])
        found = np.concatenate(atoms)
        return found if self.objective == "looks" else np.unique(found)

    def add(
        self,
        observations: gpd.GeoDataFrame | None,
        start: float,
        end: float,
        arrives: bool = False,
    ) -> int:
        """
        Adds a row of the atoms of observations between two times (see `get_atoms`),
        returning its index.
        """
        return self.add_atoms(self.get_atoms(observations, start, end, arrives))

    def add_atoms(self, atoms: np.ndarray) -> int:
        """Adds a row of atoms, returning its index."""
        if len(atoms) == 0:
            return 0
        self._rows.append(atoms)
        self._matrix = None
        return len(self._rows) - 1

    def find_atoms(
        self, tasks: Sequence[tuple[Satellite, tuple[float, float]]], n_jobs: int = 1
    ) -> list[np.ndarray]:
        """
        Gets the atoms that each of some satellites observes, between two times of its
        own (seconds from the first decision), with a number of worker processes.
        """
        workers = count_workers(n_jobs, len(tasks))
        if workers <= 1:
            return _find_atoms(self, tasks)
        # (without the rows, which workers do not need)
        bare = copy.copy(self)
        bare._rows, bare._matrix = self._rows[:1], None
        size = math.ceil(len(tasks) / (4 * workers))
        executor = _get_executor(workers)
        found = [
            executor.submit(_find_atoms, bare, tasks[first : first + size])
            for first in range(0, len(tasks), size)
        ]
        return [atoms for future in found for atoms in future.result()]

    @property
    def matrix(self) -> Any:
        """scipy.sparse.csr_array: How often each row (of observations) covers each
        atom (as columns)."""
        from scipy.sparse import csr_array  # pylint: disable=import-outside-toplevel

        if self._matrix is None:
            counts = [len(row) for row in self._rows]
            self._matrix = csr_array(
                (
                    np.ones(sum(counts)),
                    np.concatenate(self._rows),
                    np.concatenate([[0], np.cumsum(counts)]),
                ),
                shape=(len(self._rows), len(self.weights)),
            )
            self._matrix.sum_duplicates()
        return self._matrix

    def count(self, rows: np.ndarray) -> np.ndarray:
        """Counts how often rows cover each atom."""
        return np.asarray(self.matrix[np.asarray(rows, dtype=int)].sum(axis=0)).ravel()

    def get_values(self, counts: np.ndarray) -> np.ndarray:
        """
        Gets the value of each atom of which there are counts: once, but for looks,
        each of which counts.
        """
        times = counts if self.objective == "looks" else counts > 0
        return self.weights * times

    def sum_by_event(self, values: np.ndarray) -> np.ndarray:
        """Sums the values of atoms by event."""
        return np.bincount(self.atom_events, values, minlength=len(self.hashes))


def _find_atoms(
    coverage: Coverage, tasks: Sequence[tuple[Satellite, tuple[float, float]]]
) -> list[np.ndarray]:
    """Gets the atoms of some satellites (see `Coverage.find_atoms`)."""
    return [
        coverage.get_atoms(coverage.observe([satellite], *period), *period)
        for satellite, period in tasks
    ]


def keep_efficient(costs: np.ndarray, values: np.ndarray) -> np.ndarray:
    """
    Gets the indices of the ways to a place that no other reaches for less delta-v
    and at least as much value, in order of their costs, thinned to `_MOST_LABELS`.
    """
    order = np.lexsort((-values, costs))
    ranked = values[order]
    best = np.maximum.accumulate(ranked)
    kept = order[np.concatenate([[True], ranked[1:] > best[:-1] + TOLERANCE])]
    if len(kept) > _MOST_LABELS:
        chosen = np.linspace(0, len(kept) - 1, _MOST_LABELS).round().astype(int)
        kept = kept[chosen]
    return kept


def find_path(
    layers: Sequence[Layer],
    worth: np.ndarray,
    budget: float,
    seen: tuple[np.ndarray, np.ndarray] | None,
) -> list[int]:
    """
    Finds the places of a satellite after each decision that are worth the most
    within its delta-v budget, and of these, those of the least delta-v.

    Args:
        layers (Sequence[Layer]): The moves at each decision.
        worth (numpy.ndarray): The value of each row of observations.
        budget (float): The most delta-v.
        seen (tuple | None): Which events each row observes, and the value of
            each, if an event counts once however often the satellite observes it.

    Returns:
        list[int]: the places
    """
    places, spent = np.zeros(1, dtype=int), np.zeros(1)
    values = np.zeros(1)
    before = None if seen is None else np.zeros((1, seen[0].shape[1]), dtype=bool)
    steps = []
    for layer in layers:
        parts: list[tuple[int, np.ndarray, np.ndarray, np.ndarray]] = []
        reached = np.unique(places)
        possible = np.isfinite(layer.costs[reached]).any(axis=0)
        for target in np.flatnonzero(possible):
            costs = spent + layer.costs[places, target]
            # (an impossible move is not within an infinite budget)
            ways = np.flatnonzero(np.isfinite(costs) & (costs <= budget + TOLERANCE))
            if len(ways) == 0:
                continue
            rows = layer.rows[places[ways], target]
            if seen is None or before is None:
                gains = worth[rows]
            else:
                gains = (seen[0][rows] & ~before[ways]) @ seen[1]
            totals = values[ways] + gains
            kept = keep_efficient(costs[ways], totals)
            parts.append((int(target), ways[kept], costs[ways[kept]], totals[kept]))
        last = places
        origins = np.concatenate([part[1] for part in parts])
        places = np.concatenate([np.full(len(part[1]), part[0]) for part in parts])
        spent = np.concatenate([part[2] for part in parts])
        values = np.concatenate([part[3] for part in parts])
        if seen is not None and before is not None:
            before = before[origins] | seen[0][layer.rows[last[origins], places]]
        steps.append((origins, places))
    nearly = np.flatnonzero(values >= values.max() - TOLERANCE)
    way = int(nearly[np.argmin(spent[nearly])])
    path = []
    for origins, places in reversed(steps):
        path.append(int(places[way]))
        way = int(origins[way])
    return path[::-1]


def is_better(new: tuple[float, float], old: tuple[float, float]) -> bool:
    """
    Gets whether a value and delta-v (negative) are better: of more value, or of
    the same for less delta-v.
    """
    if abs(new[0] - old[0]) > TOLERANCE:
        return new[0] > old[0]
    return new[1] > old[1] + TOLERANCE


class Search:
    """
    A search of the places of satellites after each decision that are worth the most:
    the best path of each satellite given those of the others, in turn, until none
    improves; and again, after two satellites (or one of one) take paths that are the
    best for a random part of the value.

    Args:
        coverage (Coverage): What each row of observations covers.
        layers (list[list[Layer]]): The moves of each satellite at each decision.
        budgets (list[float]): The most delta-v of each satellite.
    """

    def __init__(
        self,
        coverage: Coverage,
        layers: list[list[Layer]],
        budgets: list[float],
    ):
        self.coverage = coverage
        self.layers = layers
        self.budgets = budgets
        self.matrix = coverage.matrix
        # (every look counts, whatever the others observe)
        self.apart = coverage.objective == "looks"
        self.seen = (
            (self.matrix.toarray() > 0) if coverage.objective == "events" else None
        )

    def find(self, index: int, weights: np.ndarray) -> list[int]:
        """Finds the best path of a satellite, with the weights of the atoms."""
        return find_path(
            self.layers[index],
            self.matrix @ weights,
            self.budgets[index],
            None if self.seen is None else (self.seen, weights),
        )

    def measure(self, index: int, path: list[int]) -> tuple[np.ndarray, float]:
        """Gets how often a path covers each atom, and its delta-v."""
        moves = list(zip(self.layers[index], zip([0, *path[:-1]], path)))
        counts = self.coverage.count(
            np.array([layer.rows[move] for layer, move in moves])
        )
        return counts, sum(float(layer.costs[move]) for layer, move in moves)

    def improve(
        self, paths: list[list[int]], order: Sequence[int]
    ) -> tuple[tuple[float, float], list[list[int]]]:
        """
        Improves the paths of the satellites in turn, in an order, until none does,
        returning the value and delta-v (negative) of the paths, and the paths.
        """
        paths = list(paths)
        measures = [self.measure(k, path) for k, path in enumerate(paths)]
        total = np.sum([counts for counts, _ in measures], axis=0)
        weights = self.coverage.weights
        score, best = (-math.inf, 0.0), paths
        while True:
            for k in order:
                others = total - measures[k][0]
                paths[k] = self.find(k, weights * (self.apart | (others <= 0)))
                measures[k] = self.measure(k, paths[k])
                total = others + measures[k][0]
            new = (
                float(self.coverage.get_values(total).sum()),
                -sum(spent for _, spent in measures),
            )
            if not is_better(new, score):
                return score, best
            score, best = new, list(paths)

    def run(self, restarts: int, seed: int) -> list[list[int]]:
        """Searches from the satellites at their places, and restarts."""
        count = len(self.layers)
        rng = np.random.default_rng(seed)
        score, best = self.improve(
            [[0] * len(own) for own in self.layers], range(count)
        )
        if self.apart or (count == 1 and self.seen is None):
            return best  # (the best of each satellite is that of all)
        weights = self.coverage.weights
        # (blocks of the steps of time: those of a pass are worth little apart)
        size = _BLOCK if self.coverage.objective == "time" else 1
        for _ in range(restarts):
            paths = list(best)
            for k in rng.choice(count, min(count, 2), replace=False):
                blocks = rng.random(len(weights) // size + 1) < 0.5
                kept = np.repeat(blocks, size)[: len(weights)]
                paths[k] = self.find(int(k), weights * kept)
            new, paths = self.improve(paths, rng.permutation(count).tolist())
            if is_better(new, score):
                score, best = new, paths
        return best
