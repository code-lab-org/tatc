"""
The scheduling of images on the timelines of agile satellites (see
`tatc.analysis.tasking.schedule_tasks`): the best place of the image of a
request, and a search that improves a schedule.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import time as clock
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from functools import partial
from typing import Any

import numpy as np
import numpy.typing as npt
import pandas as pd

from ..schemas.agility import Agility
from ._pointing import _Pointing, compute_off_nadir
from ._tasking_energy import EnergyLimit, EnergyState
from ._tasking_storage import StorageLimit, _State
from ._timelines import _ANGLE_TOLERANCE, _fit, _fit_least, _Image, get_slew_times

_Place = tuple[int, int, pd.Timestamp, float]
"""A place for an image: its opportunity, its position on the timeline of the
opportunity's satellite, its start, and its cost."""

Timelines = dict[str, list[_Image]]
"""The images of each satellite (by name), in order."""

_MOST_REMOVED = 8
"""The most images that a step of the search removes."""

_MOST_ADDED = 8
"""The most requests without images that a step of the search tries to add
where it removed images."""

_EXPLORING = 0.7
"""The share of a search in which it may lower the value of the schedule, to
find others: it then improves the best that it found."""


def _get_least_sizes(angles: npt.NDArray) -> npt.NDArray:
    """
    Gets the least absolute value of an angle between each two of its samples,
    as interpolated: zero between those of opposite signs.
    """
    if len(angles) == 1:
        return np.abs(angles)
    before, after = angles[:-1], angles[1:]
    least = np.minimum(np.abs(before), np.abs(after))
    return np.where(before * after < 0, 0.0, least)


@dataclass
class Scheduler:
    """
    Places the images of requests on the timelines of satellites.

    Attributes:
        records (Mapping[int, Any]): The opportunities (by label).
        by_request (Mapping[Any, Sequence[int]]): The labels of the
            opportunities of each request, in order of start.
        pointing_of (Callable[[int], _Pointing]): Gets the pointing of an
            opportunity.
        agility_of (Callable[[str], Agility]): Gets the agility of a satellite.
        reach_of (Callable[[str], float | None]): Gets the off-nadir reach of a
            satellite (degrees), or `None` for no limit.
        limit_of (Callable[[str], tuple[float, int] | None]): Gets the orbital
            period (seconds) of a satellite and the most images in each of its
            orbits, or `None` for no limit.
        dwells (Mapping[Any, pandas.Timedelta]): The dwell time of each request.
        bounds (Mapping[Any, tuple[pandas.Timestamp, pandas.Timestamp]]): The
            times from and by which each request may be imaged.
        start (pandas.Timestamp): The start of the period.
        volume_of (Callable[[Any, str], float]): Gets the volume (bits) of the
            image of a request by a satellite.
        prefer (str): The preferred time of an image (see
            `tatc.analysis.tasking.PREFERENCES`).
        storages (dict[str, StorageLimit]): The limits of the storage of
            satellites (by name), if any.
        batteries (dict[str, EnergyLimit]): The limits of the batteries of
            satellites (by name), if any.
        committed (Timelines): The fixed images of satellites (by name), if any.
        released_of (Callable[[str], pandas.Timestamp | None]): Gets the time
            before which a satellite does not slew to other images, or `None`
            for the start of the period.
    """

    records: Mapping[int, Any]
    by_request: Mapping[Any, Sequence[int]]
    pointing_of: Callable[[int], _Pointing]
    agility_of: Callable[[str], Agility]
    reach_of: Callable[[str], float | None]
    limit_of: Callable[[str], tuple[float, int] | None]
    dwells: Mapping[Any, pd.Timedelta]
    bounds: Mapping[Any, tuple[pd.Timestamp, pd.Timestamp]]
    start: pd.Timestamp
    volume_of: Callable[[Any, str], float]
    prefer: str = "earliest"
    storages: dict[str, StorageLimit] = field(default_factory=dict)
    batteries: dict[str, EnergyLimit] = field(default_factory=dict)
    committed: Timelines = field(default_factory=dict)
    released_of: Callable[[str], pd.Timestamp | None] = lambda name: None
    _least: dict[int, float] = field(default_factory=dict)
    _states: dict[str, tuple[list[_Image], int, _State]] = field(default_factory=dict)
    _charges: dict[str, tuple[list[_Image], int, EnergyState]] = field(
        default_factory=dict
    )

    def _get_room(
        self, timeline: list[_Image], request: Any, name: str
    ) -> tuple[npt.NDArray, npt.NDArray] | None:
        """
        Gets the first and last times of the image of a request in each gap
        of the timeline of a satellite for which there is room to store it, or
        `None` without a limit. Keeps the state of the last timeline of each
        satellite, which changes only as images are inserted in it.
        """
        storage = self.storages.get(name)
        if storage is None:
            return None
        kept = self._states.get(name)
        if kept is None or kept[0] is not timeline or kept[1] != len(timeline):
            kept = (timeline, len(timeline), storage.get_state(timeline))
            self._states[name] = kept
        return storage.get_spans(
            kept[2],
            self.volume_of(request, name),
            self.dwells[request].total_seconds(),
        )

    def get_charge(self, timeline: list[_Image], name: str) -> EnergyState:
        """
        Gets the state of the battery of a satellite with its timeline, kept as
        by `_get_room`.
        """
        kept = self._charges.get(name)
        if kept is None or kept[0] is not timeline or kept[1] != len(timeline):
            slews = get_slew_times(timeline, self.agility_of(name))
            state = self.batteries[name].get_state(timeline, slews)
            kept = (timeline, len(timeline), state)
            self._charges[name] = kept
        return kept[2]

    def is_powered(self, timelines: Timelines) -> bool:
        """
        Gets whether the batteries power timelines. As images are removed,
        those left may need more energy in an eclipse, for longer slews.
        """
        return all(
            battery.is_within(self.get_charge(timelines[name], name))
            for name, battery in self.batteries.items()
        )

    def can_share(self, name: str) -> bool:
        """Gets whether images of a satellite share its storage or battery."""
        return name in self.storages or name in self.batteries

    def get_sharing(
        self, timeline: list[_Image], name: str, span: tuple[int, int], share: float
    ) -> tuple[list[_Image], npt.NDArray]:
        """
        Gets the images of a timeline that share the storage or the battery of
        a satellite with one during a span (nanoseconds), and what each takes
        of it: its volume, or the time of its slew and dwell. A share (from 0
        to 1) chooses which, of a satellite with limits of both.
        """
        if name not in self.batteries or (name in self.storages and share < 0.5):
            images = self.storages[name].get_busy_images(timeline, span)
            return images, np.array([image.volume for image in images]) + 1.0
        state = self.get_charge(timeline, name)
        images = self.batteries[name].get_busy_images(state, timeline, span)
        return images, np.array(
            [i.slew[1] + (i.end - i.start).total_seconds() for i in images]
        )

    def _fit(
        self,
        fit: Callable,
        timelines: Timelines,
        request: Any,
        index: int,
        is_limited: bool = True,
    ):
        """
        Fits the image of a request in an opportunity to its timeline, with or
        without the limit of the battery.
        """
        name = self.records[index].satellite
        power = None
        if is_limited and name in self.batteries:
            power = partial(
                self.batteries[name].can_power, self.get_charge(timelines[name], name)
            )
        return fit(
            timelines[name],
            self.records[index],
            self.pointing_of(index),
            self.agility_of(name),
            self.dwells[request],
            self.start,
            self.reach_of(name),
            limit=self.limit_of(name),
            bounds=self.bounds[request],
            room=self._get_room(timelines[name], request, name),
            power=power,
            released=self.released_of(name),
        )

    def _find_earliest(
        self, timelines: Timelines, request: Any, is_limited: bool = True
    ) -> _Place | None:
        """
        Finds the earliest time at which the image of a request fits a
        timeline, of its opportunities in order of start (none of which can
        image it before it starts).
        """
        best: _Place | None = None
        earliest: pd.Timestamp | None = None
        for index in self.by_request.get(request, []):
            if earliest is not None and self.records[index].start >= earliest:
                break
            fitted = self._fit(_fit, timelines, request, index, is_limited)
            if fitted is not None and (earliest is None or fitted[1] < earliest):
                earliest = fitted[1]
                cost = (earliest - self.start).total_seconds()
                best = (index, *fitted, cost)
        return best

    def _get_least(self, index: int) -> float:
        """
        Gets a lower bound of the off-nadir angle of an image in an
        opportunity: that of the least roll and pitch angles between each two
        samples (zero if of opposite signs), less a tolerance.
        """
        if index not in self._least:
            pointing = self.pointing_of(index)
            self._least[index] = (
                float(
                    np.min(
                        compute_off_nadir(
                            _get_least_sizes(pointing.roll),
                            _get_least_sizes(pointing.pitch),
                        )
                    )
                )
                - _ANGLE_TOLERANCE
            )
        return self._least[index]

    def _find_least_off_nadir(
        self, timelines: Timelines, request: Any, is_limited: bool = True
    ) -> _Place | None:
        """
        Finds the time closest to nadir at which the image of a request fits
        a timeline, of its opportunities in order of their least angles.
        """
        best: _Place | None = None
        least: tuple[float, pd.Timestamp] = (np.inf, pd.Timestamp.max)
        for index in sorted(self.by_request.get(request, []), key=self._get_least):
            if self._get_least(index) >= least[0]:
                break
            fitted = self._fit(_fit_least, timelines, request, index, is_limited)
            if fitted is not None and (
                fitted[2] < least[0] or (fitted[2] == least[0] and fitted[1] < least[1])
            ):
                best, least = (index, *fitted), (fitted[2], fitted[1])
        return best

    def can_image(self, request: Any) -> bool:
        """
        Gets whether the image of a request fits a timeline without others
        (besides the committed ones).
        If not, it fits none, as a slew by way of another view is no quicker
        (unless a table of slew times has long slews that take longer than
        the short ones that make them up). This is without the limit of the
        battery, which may power a slew from another view but not from nadir.
        """
        empty: Timelines = {
            self.records[index].satellite: list(
                self.committed.get(self.records[index].satellite, [])
            )
            for index in self.by_request.get(request, [])
        }
        if self._find_earliest(empty, request, False) is not None:
            return True
        return (
            self.prefer == "least_off_nadir"
            and self._find_least_off_nadir(empty, request, False) is not None
        )

    def insert(
        self, timelines: Timelines, request: Any, *, prefer: str | None = None
    ) -> bool:
        """
        Inserts the image of a request in the timelines at its preferred
        time (by the preference of the scheduler, unless given), if it fits
        any, and returns whether it does.
        """
        find = (
            self._find_least_off_nadir
            if (prefer or self.prefer) == "least_off_nadir"
            else self._find_earliest
        )
        best = find(timelines, request)
        if best is None:
            return False
        index, position, time, cost = best
        name = self.records[index].satellite
        pointing = self.pointing_of(index)
        finish = time + self.dwells[request]
        timelines[name].insert(
            position,
            _Image(
                request,
                name,
                index,
                time,
                finish,
                pointing.view(time),
                pointing.view(finish),
                cost,
                self.volume_of(request, name),
            ),
        )
        return True


def _get_value(
    timelines: Timelines, profits: Mapping[Any, float]
) -> tuple[float, int, float]:
    """
    Gets the value of a schedule, to compare with others: its total profit,
    then its number of images, and then the least total cost of their times.
    (Fixed images are of every schedule.)
    """
    images = [i for timeline in timelines.values() for i in timeline if not i.fixed]
    return (
        round(math.fsum(profits[image.request] for image in images), 9),
        len(images),
        -round(math.fsum(image.cost for image in images), 6),
    )


class _Search:
    """
    A local search of schedules (see `improve_schedule`), of the requests
    that can be imaged (by number): others would take its steps in vain, the
    more so the higher their profit.
    """

    def __init__(
        self,
        scheduler: Scheduler,
        profits: Mapping[Any, float],
        rng: np.random.Generator,
    ):
        self.scheduler = scheduler
        self.rng = rng
        self.labels = [request for request in profits if scheduler.can_image(request)]
        self.numbers = {request: k for k, request in enumerate(self.labels)}
        # (a request without profit may be chosen, but seldom)
        profit = np.array([profits[request] for request in self.labels], dtype=float)
        self.weights = np.maximum(
            profit, 1e-6 * max(1.0, np.abs(profit).max(initial=0))
        )
        # the opportunities of each satellite: the start and end (nanoseconds)
        # and the number of the request of each
        rows: dict[str, list[tuple[int, int, int]]] = {}
        for k, request in enumerate(self.labels):
            for index in scheduler.by_request[request]:
                record = scheduler.records[index]
                rows.setdefault(record.satellite, []).append(
                    (record.start.value, record.end.value, k)
                )
        self.windows = {
            name: np.array(values, dtype=np.int64).T for name, values in rows.items()
        }

    def _is_imaged(self, timelines: Timelines) -> np.ndarray:
        """Gets whether each request has an image in a schedule."""
        imaged = np.zeros(len(self.labels), dtype=bool)
        images = [i for line in timelines.values() for i in line if not i.fixed]
        imaged[[self.numbers[image.request] for image in images]] = True
        return imaged

    def _choose(self, imaged: np.ndarray) -> tuple[int, Any]:
        """
        Chooses a request, more often one without an image and of high
        profit, and one of its opportunities.
        """
        among = np.flatnonzero(~imaged)
        if len(among) == 0 or self.rng.random() < 0.1:
            among = np.arange(len(self.labels))
        share = self.weights[among] / self.weights[among].sum()
        chosen = int(self.rng.choice(among, p=share))
        options = self.scheduler.by_request[self.labels[chosen]]
        index = options[int(self.rng.integers(len(options)))]
        return chosen, self.scheduler.records[index]

    def _choose_removed(self, line: list[_Image], span: tuple[int, int]) -> list[int]:
        """
        Chooses images of a timeline to remove: those nearest to a time of a
        span (nanoseconds) during which they are, in order.
        """
        near = [
            i
            for i in line
            if i.end.value > span[0] and i.start.value < span[1] and not i.fixed
        ]
        moment = int(self.rng.integers(span[0], max(span[1], span[0] + 1)))
        near.sort(key=lambda i: abs((i.start.value + i.end.value) // 2 - moment))
        count = int(self.rng.integers(1, _MOST_REMOVED + 1))
        near = sorted(near[:count], key=lambda i: i.start)
        return [self.numbers[image.request] for image in near]

    def _choose_sharing(self, name: str, line: list[_Image], span: tuple[int, int]):
        """
        Chooses images of a timeline to remove, to store or power others during
        a span (nanoseconds): those that share the storage or the battery with
        one then, more often of low profit for what they take. Returns them,
        and the span that they and the given one take.
        """
        # (a random number only for a satellite with limits of both)
        both = name in self.scheduler.storages and name in self.scheduler.batteries
        among, taken = self.scheduler.get_sharing(
            line, name, span, self.rng.random() if both else 0.0
        )
        free = [k for k, image in enumerate(among) if not image.fixed]
        among, taken = [among[k] for k in free], taken[free]
        if not among:
            return [], span
        numbers = np.array([self.numbers[image.request] for image in among])
        share = taken / self.weights[numbers]
        count = min(int(self.rng.integers(1, _MOST_REMOVED + 1)), len(among))
        chosen = np.sort(
            self.rng.choice(len(among), count, replace=False, p=share / share.sum())
        )
        return [int(k) for k in numbers[chosen]], (
            min(span[0], among[chosen[0]].start.value),
            max(span[1], among[chosen[-1]].end.value),
        )

    def _choose_added(
        self, name: str, span: tuple[int, int], imaged: np.ndarray
    ) -> set[int]:
        """
        Chooses requests without images that have opportunities of a
        satellite during a span (nanoseconds).
        """
        start, end, owner = self.windows[name]
        others = np.unique(owner[(end > span[0]) & (start < span[1]) & ~imaged[owner]])
        if len(others) > _MOST_ADDED:
            share = self.weights[others] / self.weights[others].sum()
            others = self.rng.choice(others, size=_MOST_ADDED, replace=False, p=share)
        return {int(k) for k in others}

    def _order(
        self,
        removed: list[int],
        others: set[int],
        chosen: int,
        window: tuple[str, tuple[int, int]],
    ) -> list[int]:
        """
        Orders requests in which to insert their images. Half of the time,
        keeps the removed images in order of their times, with the chosen
        request at a random place among them, and then the others. Otherwise,
        orders all by the middles of their opportunities of a satellite
        during a span (a window), or by their profits, each varied at random,
        or at random.
        """
        rng = self.rng
        numbers = np.array(sorted({*removed, *others, chosen}))
        rule = rng.integers(6)
        if rule == 0:
            name, span = window
            start, end, owner = self.windows[name]
            during = (end > span[0]) & (start < span[1])
            middle = dict(zip(owner[during], (start[during] + end[during]) / 2))
            times = np.array([middle.get(k, span[1]) for k in numbers], dtype=float)
            spread = rng.random() * 0.2 * (span[1] - span[0])
            varied = times + rng.normal(0, 1, len(numbers)) * spread
            return [int(k) for k in numbers[np.argsort(varied)]]
        if rule == 1:
            varied = self.weights[numbers] * rng.random(len(numbers))
            return [int(k) for k in numbers[np.argsort(-varied)]]
        if rule == 2:
            return [int(k) for k in rng.permutation(numbers)]
        kept = [k for k in removed if k != chosen]
        kept.insert(int(rng.integers(len(kept) + 1)), chosen)
        rest = rng.permutation(sorted(others - set(kept)))
        return kept + [int(k) for k in rest]

    def _insert(self, timelines: Timelines, order: list[int]) -> None:
        """
        Inserts the images of requests in order. Unless the earliest times
        are preferred, at times inserts them at those, which leave the most
        room for others, and then moves each to its preferred time.
        """
        requests = [self.labels[k] for k in order]
        if self.scheduler.prefer == "earliest" or self.rng.random() < 0.3:
            for request in requests:
                self.scheduler.insert(timelines, request)
            return
        moved = [
            r
            for r in requests
            if self.scheduler.insert(timelines, r, prefer="earliest")
        ]
        for request in moved:
            _remove(timelines, {request})
            self.scheduler.insert(timelines, request)

    def step(self, timelines: Timelines) -> Timelines:
        """
        Gets a schedule that differs from another about an opportunity of a
        request.
        """
        imaged = self._is_imaged(timelines)
        chosen, record = self._choose(imaged)
        name, span = record.satellite, (record.start.value, record.end.value)
        if self.scheduler.can_share(name) and self.rng.random() < 0.5:
            removed, span = self._choose_sharing(name, timelines[name], span)
        else:
            removed = self._choose_removed(timelines[name], span)
        if imaged[chosen] and chosen not in removed:
            removed.append(chosen)
        others = self._choose_added(name, span, imaged)
        trial = {name: list(timeline) for name, timeline in timelines.items()}
        _remove(trial, {self.labels[k] for k in removed})
        self._insert(trial, self._order(removed, others, chosen, (name, span)))
        return trial if self.scheduler.is_powered(trial) else timelines


def _remove(timelines: Timelines, requests: set) -> None:
    """Removes the images of requests from timelines, but for fixed ones."""
    for name, timeline in timelines.items():
        if any(i.request in requests and not i.fixed for i in timeline):
            timelines[name] = [
                i for i in timeline if i.fixed or i.request not in requests
            ]


def improve_schedule(
    scheduler: Scheduler,
    timelines: Timelines,
    profits: Mapping[Any, float],
    iterations: int,
    *,
    time_limit: float | None = None,
    seed: int = 0,
) -> Timelines:
    """
    Improves a schedule by a local search: each step removes a few images
    that are near each other on a satellite's timeline, during an opportunity
    of a request (more often one without an image, of high profit), and
    inserts them again with it and others without images there, in another
    order. In the first part of the search, keeps the steps whose total
    profit is below that of the best schedule found by no more than a random
    loss, less and less (of the best, rather than of the last, so that small
    losses do not add up); in the last, starts from the best schedule found,
    and keeps those that do not lower its value (see `_get_value`). The result
    is the best found, and so never worse than the given one.

    Args:
        scheduler (Scheduler): The scheduler.
        timelines (Timelines): The schedule (not changed).
        profits (Mapping[Any, float]): The profit of each request.
        iterations (int): The number of steps.
        time_limit (float | None): The time (seconds) after which to stop, or
            `None` for no limit.
        seed (int): The seed of the random choices.

    Returns:
        Timelines: the improved schedule
    """
    began = clock.monotonic()
    search = _Search(scheduler, profits, np.random.default_rng(seed))
    if not search.labels:
        return timelines
    value = _get_value(timelines, profits)
    best, most = timelines, value
    # the scale of the losses to accept at first: the mean profit of a request
    loss = float(np.mean(search.weights))
    exploring = True
    for k in range(iterations):
        done = k / iterations
        if time_limit is not None:
            elapsed = clock.monotonic() - began
            if elapsed >= time_limit:
                break
            done = max(done, elapsed / time_limit)
        if exploring and done >= _EXPLORING:
            exploring, timelines, value = False, best, most
        trial = search.step(timelines)
        found = _get_value(trial, profits)
        if exploring:
            allowed = loss * (1 - done / _EXPLORING) * search.rng.exponential()
            keeps = found[0] >= most[0] - allowed
        else:
            keeps = found >= value
        if keeps:
            timelines, value = trial, found
        if found > most:
            best, most = trial, found
    return best
