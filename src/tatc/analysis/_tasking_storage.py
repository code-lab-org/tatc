"""
The onboard storage of satellites as they carry out a schedule of images (see
`tatc.analysis.tasking.schedule_tasks`): the times at which there is room for
the data of an image, with downlinks that empty the storage.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
from collections.abc import Callable, Collection, Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta
from typing import Any

import numpy as np
import numpy.typing as npt
import pandas as pd

from .._core.time import to_utc_timestamp
from ..schemas import Satellite
from .communications._observation_data import _get_rates, get_column
from .communications.link_sampling import _get_terminals
from ._timelines import _Image

_TOLERANCE = 1e-12
"""The tolerance of the volume stored beyond the capacity of a storage, as a
share of it, for rounding (no more than that of a data flow, which otherwise
loses it)."""


@dataclass(frozen=True)
class _Drain:
    """
    The volume (bits) that downlinks can send by each time (seconds from the
    start of the period), linear between times and constant after the last.
    """

    seconds: npt.NDArray
    volumes: npt.NDArray

    def get_volume(self, seconds: npt.NDArray) -> npt.NDArray:
        """Gets the volume that downlinks can send by times."""
        return np.interp(seconds, self.seconds, self.volumes)

    def _get_times(self, volumes: npt.NDArray, side: Any) -> npt.NDArray:
        """
        Gets the first (`left`) or last (`right`) times by which downlinks can
        send volumes, infinite for those that they cannot (or do not exceed).
        """
        index = np.searchsorted(self.volumes, volumes, side=side)
        times = np.full(len(volumes), np.inf)
        times[index == 0] = self.seconds[0]
        rows = np.flatnonzero((index > 0) & (index < len(self.volumes)))
        after = index[rows]
        low, high = self.volumes[after - 1], self.volumes[after]
        first, last = self.seconds[after - 1], self.seconds[after]
        share = (volumes[rows] - low) / (high - low)
        times[rows] = first + share * (last - first)
        return times

    def get_first_times(self, volumes: npt.NDArray) -> npt.NDArray:
        """Gets the first times by which downlinks can send volumes."""
        return self._get_times(volumes, "left")

    def get_last_times(self, volumes: npt.NDArray) -> npt.NDArray:
        """Gets the last times by which downlinks send no more than volumes."""
        return self._get_times(volumes, "right")


@dataclass(frozen=True)
class _State:
    """
    The state of a storage with the images of a timeline: at the start of the
    period, and then for each image (volumes in bits).

    Attributes:
        times (numpy.typing.NDArray): The time (seconds from the start of the
            period) from which another image may follow: the end of each.
        total (numpy.typing.NDArray): The volume of the images so far.
        idle (numpy.typing.NDArray): The volume that the downlinks could send
            by the end of each but do not, for want of data.
        before (numpy.typing.NDArray): The volume stored as each starts.
        excess (numpy.typing.NDArray): The most by which the volume of the
            images through a later one exceeds that which the downlinks could
            send by its start (negative infinity after the last).
    """

    times: npt.NDArray
    total: npt.NDArray
    idle: npt.NDArray
    before: npt.NDArray
    excess: npt.NDArray


@dataclass(frozen=True)
class StorageLimit:
    """
    The limit of the storage of a satellite, which has room for all of the
    data of each image from its start, and holds it until the downlinks send
    it, first in, first out, from its end. As the satellite generates the data
    over the image, and may send it as it does, it stores no more than this.

    Attributes:
        capacity (float): The capacity (bits).
        drain (_Drain): The volume that the downlinks can send by each time.
        start (pandas.Timestamp): The start of the period, with none stored.
    """

    capacity: float
    drain: _Drain
    start: pd.Timestamp

    def get_state(self, timeline: Sequence[_Image]) -> _State:
        """Gets the state of the storage with the images of a timeline."""
        starts, ends = (
            np.array([0.0, *((t - self.start).total_seconds() for t in times)])
            for times in ([i.start for i in timeline], [i.end for i in timeline])
        )
        volumes = np.array([0.0, *(i.volume for i in timeline)])
        total = np.cumsum(volumes)
        sendable = self.drain.get_volume(starts)
        # the storage is empty as each image ends, but for its data, if the
        # downlinks could send more than the images before it by then
        idle = np.maximum.accumulate(self.drain.get_volume(ends) - (total - volumes))
        before = np.maximum(0, total - volumes - sendable + np.r_[0.0, idle[:-1]])
        excess = np.r_[(total - sendable)[1:], -np.inf]
        return _State(
            ends, total, idle, before, np.maximum.accumulate(excess[::-1])[::-1]
        )

    def is_within(self, timeline: Sequence[_Image]) -> bool:
        """Gets whether the storage has room for the images of a timeline."""
        stored = self.get_state(timeline).before[1:]
        volumes = np.array([image.volume for image in timeline])
        return bool(np.all(stored + volumes <= self.capacity * (1 + _TOLERANCE)))

    def get_spans(
        self, state: _State, volume: float, dwell: float
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Gets the first and last times (seconds from the start of the period)
        at which an image with a volume (bits) and dwell time (seconds) may
        start in each gap of a timeline (before its first image, between each
        two, and after its last), of a state: from when downlinks have made
        room for it, to when they still send enough after its end and before
        each later image to leave room for that. A gap without such times has
        the last before the first.
        """
        room = self.capacity * (1 + _TOLERANCE) - volume
        if room < 0:
            return np.full(len(state.times), np.inf), np.full(len(state.times), -np.inf)
        first = np.maximum(
            self.drain.get_first_times(np.maximum(state.total + state.idle - room, 0)),
            state.times,
        )
        last = np.full(len(first), np.inf)
        rows = np.flatnonzero(np.isfinite(state.excess))
        last[rows] = (
            self.drain.get_last_times((room + state.total - state.excess)[rows]) - dwell
        )
        # no time leaves room for a later image if the downlinks have data to
        # send throughout, to which the volume of this one only adds
        last[(state.excess + state.idle > room) | np.isinf(first)] = -np.inf
        return first, last

    def get_busy_images(
        self, timeline: Sequence[_Image], span: tuple[int, int]
    ) -> list[_Image]:
        """
        Gets the images of a timeline that share the storage with one during a
        span (nanoseconds): those since it was last empty before the span, to
        those before it is next empty after it.
        """
        if not timeline:
            return []
        empty = self.get_state(timeline).before[1:] <= _TOLERANCE * self.capacity
        starts = np.array([i.start.value for i in timeline])
        before = np.flatnonzero(empty & (starts <= span[0]))
        after = np.flatnonzero(empty & (starts >= span[1]))
        first = before[-1] if len(before) else 0
        last = after[0] if len(after) else len(timeline)
        return list(timeline[first:last])


def _get_link_rate(satellite: Satellite, link: str) -> float | None:
    """
    Gets the highest rate (bits per second) of the transmitters of a satellite
    for a link, or `None` without one of a known rate.
    """
    rates = [
        (
            terminal.rate
            if terminal.transmitter is None
            else terminal.transmitter.get_max_data_rate()
        )
        for terminal in _get_terminals(satellite)
        if terminal.link == link
    ]
    known = [rate for rate in rates if rate is not None and np.isfinite(rate)]
    return max(known) if known else None


def combine_downlinks(
    downlinks: pd.DataFrame,
    period: tuple[datetime, datetime],
    get_rates: Callable[[pd.DataFrame, npt.NDArray], npt.NDArray] | None = None,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Combines the downlinks of a satellite during a period: the times (seconds
    from its start, from 0) at which they change, and the total of their rates
    between each two. Of downlinks at once by a transmitter (by its
    `transmitter_index`, or else its name, or else by a satellite, without
    either), only the fastest counts.

    Args:
        downlinks (pandas.DataFrame): The downlinks of the satellite.
        period (tuple[datetime.datetime, datetime.datetime]): The period.
        get_rates (Callable | None): Gets the rates of downlinks, given with
            their durations (seconds), or `None` for 1 each, so that the total
            is the number of transmitters that send.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: The times and
            rates.
    """
    if len(downlinks) == 0:
        return np.zeros(1), np.zeros(0)
    origin = to_utc_timestamp(period[0])
    duration = (to_utc_timestamp(period[1]) - origin).total_seconds()
    starts, ends = (
        (pd.to_datetime(downlinks[column], utc=True) - origin)
        .dt.total_seconds()
        .to_numpy(dtype=float)
        for column in ("start", "end")
    )
    # (a missing time is of no downlink)
    rows = (ends > starts) & (ends > 0) & (starts < duration)
    downlinks, starts, ends = downlinks[rows], starts[rows], ends[rows]
    rates = (
        np.ones(len(downlinks))
        if get_rates is None
        else get_rates(downlinks, ends - starts)
    )
    starts, ends = np.clip(starts, 0, duration), np.clip(ends, 0, duration)
    edges = np.unique(np.concatenate([[0.0], starts, ends]))
    total = np.zeros(len(edges) - 1)
    # (unnamed transmitters of a satellite may share a name)
    names, indices = (
        get_column(downlinks, column) for column in ("transmitter", "transmitter_index")
    )
    transmitters: dict[tuple, npt.NDArray] = {}
    for k, (name, index) in enumerate(zip(names, indices)):
        key = ("name", name) if index is None else ("index", index)
        fastest = transmitters.setdefault(key, np.zeros(len(total)))
        first, last = np.searchsorted(edges, (starts[k], ends[k]))
        fastest[first:last] = np.maximum(fastest[first:last], rates[k])
    for fastest in transmitters.values():
        total += fastest
    return edges, total


def _get_rates_of_links(
    satellite: Satellite, downlinks: pd.DataFrame, durations: npt.NDArray
) -> npt.NDArray:
    """
    Gets the rates (bits per second) of the downlinks of a satellite: the
    `capacity` of each, if given, over its duration (seconds), or else the
    highest rate of its transmitters.
    """
    rates = np.full(len(downlinks), np.nan)
    if "capacity" in downlinks.columns:
        given = pd.to_numeric(downlinks["capacity"]).to_numpy(
            dtype=float, na_value=np.nan
        )
        if np.any(given < 0) or np.any(np.isinf(given)):
            raise ValueError(
                "the capacities of downlinks must be finite and not negative"
            )
        rates = given / durations
    relays = pd.notna(get_column(downlinks, "relay"))
    for link, among in (("downlink", ~relays), ("crosslink", relays)):
        unknown = among & np.isnan(rates)
        if unknown.any():
            rate = _get_link_rate(satellite, link)
            if rate is None:
                raise ValueError(
                    f"the rate of the {link}s of satellite {satellite.name!r} is not "
                    + "known: give the capacity (bits) of each, or its "
                    + "transmitter's maximum data rate"
                )
            rates[unknown] = rate
    return rates


def select_downlinks(
    downlinks: pd.DataFrame | None, names: Collection[str]
) -> dict[str, pd.DataFrame]:
    """
    Selects the downlinks of each satellite that has any, by name. (Those that
    name none are left out.)

    Args:
        downlinks (pandas.DataFrame | None): The downlinks (see
            `schedule_tasks`), or `None` for none.
        names (Collection[str]): The names of the satellites.

    Returns:
        dict[str, pandas.DataFrame]: The downlinks.

    Raises:
        ValueError: If downlinks lack columns or are of unknown satellites.
    """
    if downlinks is None or len(downlinks) == 0:
        return {}
    missing = {"satellite", "start", "end"} - set(downlinks.columns)
    if missing:
        raise ValueError(f"downlinks without columns {sorted(missing)}")
    owners = get_column(downlinks, "satellite")
    unknown = sorted({str(n) for n in owners if n is not None and n not in names})
    if unknown:
        raise ValueError(f"downlinks of unknown satellites: {unknown[:5]}")
    return {
        name: downlinks[owners == name]
        for name in dict.fromkeys(owners)
        if name is not None
    }


def _get_drain(
    satellite: Satellite, downlinks: pd.DataFrame, period: tuple[datetime, datetime]
) -> _Drain:
    """
    Gets the volume that the downlinks of a satellite can send by each time of
    a period (see `combine_downlinks`).
    """
    edges, rates = combine_downlinks(
        downlinks, period, functools.partial(_get_rates_of_links, satellite)
    )
    return _Drain(edges, np.r_[0.0, np.cumsum(rates * np.diff(edges))])


def get_storage_limits(
    satellites: Sequence[Satellite],
    names: Collection[str],
    downlinks: pd.DataFrame,
    period: tuple[datetime, datetime],
) -> dict[str, StorageLimit]:
    """
    Gets the limit of the storage of each satellite with a capacity (by name),
    with downlinks during a period.

    Args:
        satellites (Sequence[Satellite]): The satellites that image targets.
        names (Collection[str]): The names of all satellites, among them those
            of the downlinks. (Downlinks that name none are left out.)
        downlinks (pandas.DataFrame): The downlinks (see `schedule_tasks`).
        period (tuple[datetime.datetime, datetime.datetime]): The period.

    Returns:
        dict[str, StorageLimit]: The limits.

    Raises:
        ValueError: If downlinks lack columns or are of unknown satellites, or
            the volume that one can send is not known or is negative.
    """
    selected = select_downlinks(downlinks, names)
    return {
        satellite.name: StorageLimit(
            satellite.resources.storage,
            _get_drain(satellite, selected.get(satellite.name, pd.DataFrame()), period),
            to_utc_timestamp(period[0]),
        )
        for satellite in satellites
        if satellite.resources and satellite.resources.storage
    }


def _get_request_volumes(requests: pd.DataFrame, strict: bool) -> dict[Any, float]:
    """
    Gets the volume (bits) given for the image of each request (by label) with
    one. One that is not a number, or is negative or infinite, raises a
    `ValueError` if strict, or else is `NaN`.
    """
    if "volume" not in requests.columns:
        return {}
    given = requests["volume"].dropna()
    volumes = pd.to_numeric(given, errors="raise" if strict else "coerce").to_numpy(
        dtype=float, na_value=np.nan, copy=True
    )
    wrong = (volumes < 0) | np.isinf(volumes)
    if strict and wrong.any():
        raise ValueError("the volumes of requests must be finite and not negative")
    volumes[wrong] = np.nan
    return dict(zip(given.index, volumes.tolist()))


def _get_image_rate(satellite: Satellite, instrument: str, strict: bool) -> float:
    """
    Gets the rate (bits per second) at which a satellite generates data as an
    instrument (by name) images. One that is not known raises a `ValueError`
    if strict, or else is `NaN`.
    """
    try:
        rate = float(_get_rates(satellite, np.array([instrument], dtype=object))[0][0])
    except ValueError:  # (of one of several instruments of the same name)
        if strict:
            raise
        return np.nan
    if strict and np.isnan(rate):
        raise ValueError(
            f"the volume of images by satellite {satellite.name!r} is not known: give "
            + "the data_rate of its instrument's resources, or the volume "
            + "of each request and committed image"
        )
    return rate


def get_volume_function(
    requests: pd.DataFrame,
    dwells: Mapping[Any, pd.Timedelta],
    imagers: Mapping[str, tuple[Satellite, str]],
    limited: Collection[str] | None,
) -> Callable[..., float]:
    """
    Gets a function of the volume (bits) of the image of a request by a
    satellite (by name): that given for the request, or else the rate at which
    the satellite generates data as it observes (see
    `tatc.analysis.compute_observation_volumes`) over the dwell time (or that
    of the image, if given, as for one of a request not among them), `NaN` if
    not known.

    Args:
        requests (pandas.DataFrame): The requests.
        dwells (Mapping[Any, pandas.Timedelta]): The dwell time of each.
        imagers (Mapping[str, tuple[Satellite, str]]): Each satellite that
            images, and the name of its instrument that does.
        limited (Collection[str] | None): The names of the satellites with a
            limit of storage, of which volumes must be known, or `None` if
            volumes limit no images, and those that are not possible are `NaN`.

    Returns:
        Callable[..., float]: The function, of a request, the name of a
            satellite, and optionally the duration of the image.

    Raises:
        ValueError: If volumes limit images, and one given is not possible, or
            that of an image by a satellite with a limit is not known.
    """
    given = _get_request_volumes(requests, limited is not None)
    rates: dict[str, float] = {}
    if len(given) < len(requests):
        rates = {
            name: _get_image_rate(satellite, instrument, name in (limited or ()))
            for name, (satellite, instrument) in imagers.items()
        }

    def get_volume(request: Any, name: str, duration: timedelta | None = None) -> float:
        if request in given:
            return given[request]
        if name not in rates:  # (of a request not among those with volumes)
            rates[name] = _get_image_rate(*imagers[name], name in (limited or ()))
        time = dwells[request] if duration is None else duration
        return rates[name] * time.total_seconds()

    return get_volume
