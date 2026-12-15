"""
Methods to measure how quickly observations respond to events: the time from
an event's onset (such as a fire's ignition or a storm's formation) to the
first observation of its place (its first look), and to the delivery of that
observation's data.

Events may be given (`compute_event_responses`: each with its place, onset,
and optional expiry), or taken to begin at any time of a period, with equal
chance or with a given density of onsets, such as a season of fires
(`compute_response_statistics`: the distribution of the responses, computed
exactly from the times of the observations of each target). With a budget of
captures (such as the images a satellite's energy allows), `select_captures`
chooses the observations of each target that minimize the mean response.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import datetime, timedelta
from typing import Literal

import geopandas as gpd
import numpy as np
import pandas as pd

from .._core.geometry import hash_geometries
from .._core.time import check_time_window
from .._core.results import get_observation_times
from .communications.commanding import compute_command_times
from .coverage_metrics import _get_targets
from .communications.latency_sampling import _find_downlinks

RESPONSE_COLUMNS = (
    "commanded",
    "first_look",
    "response",
    "looks",
    "delivered",
    "delivery",
)
"""tuple[str, ...]: The columns that `compute_event_responses` adds to events
(`commanded` only with uplinks, and `delivered` and `delivery` only for
observations with downlinks)."""


def _get_times(values: pd.Series) -> pd.Series:
    """
    Gets times as timezone-aware (UTC) times, of times without time zones in
    UTC.
    """
    return pd.to_datetime(values, utc=True)


def compute_event_responses(
    observations: pd.DataFrame,
    events: gpd.GeoDataFrame,
    *,
    time_column: str | None = None,
    uplinks: pd.DataFrame | None = None,
    command_delay: timedelta = timedelta(0),
    downlinks: pd.DataFrame | None = None,
    during_contact: Literal["next", "end", "immediate"] = "end",
) -> gpd.GeoDataFrame:
    """
    Computes the response of observations to events: for each event (a place,
    such as a point or a region, observed as targets are, and its `onset`),
    the time of the first observation of its place at or after its onset
    (`first_look`), the time from its onset to then (`response`), and the
    number of its observations (`looks`) from its onset to its `expires`
    time, if given (after which its observations do not count, as for an
    event that has ended). With the downlinks of the observations (their
    `downlinked` times, see `compute_latencies`, `compute_data_flow`, and
    `evaluate_architecture`, or the `downlinks` themselves), it also gives
    the earliest delivery of the data of those observations (`delivered`,
    which may come from a later look than the first) and the time from the
    onset to then (`delivery`).

    With `uplinks` (the contacts of the satellites with ground stations or
    relays, see `collect_downlinks` and `collect_relay_contacts`), the
    satellites observe an event only once commanded: each receives a
    command for the event at its first uplink contact at or after the onset
    (plus a `command_delay`, such as to plan it, see
    `compute_command_times`), and an observation by a satellite counts from
    then, taken at its time or, if it is in progress when the command is
    received (before its `end`), at once. The earliest command of the
    satellites that observe an event's place is its `commanded` time. The
    observations of other platforms (without a satellite, such as fixed
    radars) need no command. Commanded observations may be taken later than
    observed, so their deliveries follow from the `downlinks` (with
    `during_contact`, see `compute_latencies`) rather than their
    `downlinked` times.

    Args:
        observations (pandas.DataFrame): The observations, with the
            `target_hash` and time (`time_column`) of each, and optionally
            their `downlinked` times (or, with uplinks or downlinks, their
            `satellite` and `end`).
        events (geopandas.GeoDataFrame): The events: the place of each (its
            geometry, identified by its hash as observations identify their
            targets, so that observations of the same places are those of the
            events), its `onset`, optionally its `expires` time (`NaT` for
            none), and other columns (such as an identifier or priority),
            which the result keeps. Times without time zones are UTC.
        time_column (str | None): The column of the times of the
            observations, or `None` (default) for the first of `epoch`,
            `time`, or `closest_time`, or else the midpoint of `start` and
            `end` (such as `"start"` for commanded observations taken as soon
            as their targets are in view).
        uplinks (pandas.DataFrame | None): The uplink contacts of the
            satellites, by which they are commanded, or `None` for
            observations that need no command.
        command_delay (datetime.timedelta): The time from an event's onset
            to when its command may be sent.
        downlinks (pandas.DataFrame | None): The downlink contacts of the
            satellites (see `collect_downlinks`), for the deliveries of the
            observations, or `None` for their `downlinked` times, if any.
        during_contact (str): How observations made during a downlink
            contact are downlinked (see `compute_latencies`).

    Returns:
        geopandas.GeoDataFrame: the events, with the columns of their
            responses (see `RESPONSE_COLUMNS`): `NaT` (and no `looks`) for
            events without observations

    Raises:
        ValueError: If the events have no `onset` column, an onset is
            missing, or commanded observations have `downlinked` times but
            no downlinks are given.
    """
    if "onset" not in events.columns:
        raise ValueError("events require an onset column")
    onset = _get_times(events["onset"])
    if onset.isna().any():
        raise ValueError("every event requires an onset")
    if uplinks is not None and downlinks is None and "downlinked" in observations:
        raise ValueError(
            "commanded observations may be taken later than observed: give the "
            + "downlinks for their deliveries, rather than their downlinked times"
        )
    expires = (
        _get_times(events["expires"])
        if "expires" in events.columns
        else pd.Series(pd.NaT, index=events.index, dtype="datetime64[ns, UTC]")
    )
    times = get_observation_times(observations, time_column)
    platforms = uplinks is not None or downlinks is not None
    satellites = (
        observations["satellite"].to_numpy(dtype=object)
        if "satellite" in observations.columns
        else np.full(len(observations), None, dtype=object)
    )
    looks = pd.DataFrame(
        {
            "target_hash": observations["target_hash"].to_numpy(),
            "time": times.array,
            **(
                {
                    "satellite": satellites,
                    "end": (
                        _get_times(observations["end"]).array
                        if "end" in observations.columns
                        else times.array
                    ),
                }
                if platforms
                else {}
            ),
            **(
                {"downlinked": _get_times(observations["downlinked"]).array}
                if "downlinked" in observations.columns and downlinks is None
                else {}
            ),
        }
    )
    delivered = "downlinked" in looks.columns or downlinks is not None
    places = pd.DataFrame(
        {
            "event": np.arange(len(events)),
            "target_hash": hash_geometries(events.geometry),
            "onset": onset.array,
            "expires": expires.array,
        }
    )
    matched = places.merge(looks, on="target_hash")
    if uplinks is not None:
        matched = _commanded(matched, uplinks, command_delay)
    matched = matched[
        (matched["time"] >= matched["onset"])
        & (matched["expires"].isna() | (matched["time"] <= matched["expires"]))
    ]
    if downlinks is not None:
        matched = matched.assign(
            downlinked=_find_downlinks(
                pd.DataFrame(
                    {
                        "satellite": matched["satellite"].to_numpy(dtype=object),
                        "epoch": matched["time"].array,
                        # (a commanded observation is taken at an instant)
                        "end": (
                            matched["time"]
                            if uplinks is not None
                            else matched[["time", "end"]].max(axis=1)
                        ).array,
                    }
                ),
                downlinks,
                during_contact,
            )["downlinked"].to_numpy()
        )
    grouped = matched.groupby("event")
    # times in nanoseconds, whatever the units of the inputs
    first = grouped["time"].min().reindex(places["event"]).dt.as_unit("ns")
    counts = grouped.size().reindex(places["event"], fill_value=0)
    onsets = places["onset"].dt.as_unit("ns").array
    columns = {}
    if uplinks is not None:
        commanded = grouped["commanded"].min().reindex(places["event"]).dt.as_unit("ns")
        columns["commanded"] = commanded.array
    columns.update(
        {
            "first_look": first.array,
            "response": first.array - onsets,
            "looks": counts.to_numpy().astype(int),
        }
    )
    if delivered:
        earliest = (
            pd.to_datetime(grouped["downlinked"].min(), utc=True)
            .reindex(places["event"])
            .dt.as_unit("ns")
        )
        columns["delivered"] = earliest.array
        columns["delivery"] = earliest.array - onsets
    result = events.copy()
    for name, values in columns.items():
        result[name] = pd.Series(values, index=events.index)
    return result


def _commanded(
    matched: pd.DataFrame, uplinks: pd.DataFrame, delay: timedelta
) -> pd.DataFrame:
    """
    Gets the observations of events that their satellites make once
    commanded (see `compute_event_responses`): each satellite's command for
    an event (`commanded`), and the time of each observation that ends no
    sooner (its time, or the command's, if later). Observations of other
    platforms need no command.
    """
    pairs = matched[["event", "satellite", "onset"]].drop_duplicates(
        ["event", "satellite"]
    )
    tasked = pairs["satellite"].notna().to_numpy()
    pairs = pairs.assign(
        commanded=pd.Series(pd.NaT, index=pairs.index, dtype="datetime64[ns, UTC]")
    )
    received = compute_command_times(
        pairs["satellite"].to_numpy()[tasked],
        pairs["onset"][tasked],
        uplinks,
        delay=delay,
    )
    pairs.loc[tasked, "commanded"] = received.to_numpy()
    matched = matched.merge(
        pairs[["event", "satellite", "commanded"]],
        on=["event", "satellite"],
        how="left",
    )
    untasked = matched["satellite"].isna()
    ends = matched["end"].fillna(matched["time"])
    kept = untasked | (matched["commanded"].notna() & (ends >= matched["commanded"]))
    matched = matched[kept.to_numpy()].copy()
    later = matched["commanded"].notna() & (matched["commanded"] > matched["time"])
    matched.loc[later, "time"] = matched.loc[later, "commanded"]
    return matched


def _get_onset_density(
    density: pd.Series | None, start: pd.Timestamp, end: pd.Timestamp
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets a density of onsets over a period (see `compute_response_statistics`)
    as the times (seconds from the start, the first no later than 0) at which
    its piecewise-constant rates begin and the rates (per second), scaled so
    that the onsets of the period sum to one: uniform without a density.

    Raises:
        ValueError: If the density's times are not timezone-aware, distinct,
            and in order, or its values are not finite and non-negative, or
            it has no onsets during the period.
    """
    length = (end - start).total_seconds()
    if density is None:
        return np.zeros(1), np.full(1, 1 / length)
    index = density.index
    if not isinstance(index, pd.DatetimeIndex) or index.tz is None:
        raise ValueError("the density of onsets must have timezone-aware times")
    if not index.is_monotonic_increasing or not index.is_unique:
        raise ValueError(
            "the times of the density of onsets must be distinct and in order"
        )
    rates = np.asarray(density, dtype=float)
    if not np.all(np.isfinite(rates)) or np.any(rates < 0):
        raise ValueError("the density of onsets must be finite and non-negative")
    breaks = np.asarray((index - start).total_seconds(), dtype=float)
    if len(breaks) == 0 or breaks[0] > 0:
        # no onsets before the first time
        breaks = np.concatenate([[0.0], breaks])
        rates = np.concatenate([[0.0], rates])
    ends = np.clip(np.concatenate([breaks[1:], [length]]), 0, length)
    total = float(np.sum(rates * np.clip(ends - np.clip(breaks, 0, length), 0, None)))
    if total <= 0:
        raise ValueError("the density of onsets has no onsets during the period")
    return breaks, rates / total


def _get_waits(
    look: np.ndarray,
    answer: np.ndarray,
    length: float,
    breaks: np.ndarray,
    rates: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the waits for events whose onsets have a piecewise-constant density
    over a period (from 0 to its length, seconds; see `_get_onset_density`)
    of a target's looks (their times, seconds, in order) and the answers to
    them (the time each answers an event that begins before it: its own
    time, or the delivery of its data, infinite if never): an onset after
    one look and before the next (or after the start of the period, before
    the first) is answered by the earliest answer of the next look and those
    after it, so that, within a piece of constant density, its wait falls
    uniformly within an interval.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: the low and high
            ends of the interval of the waits of each piece of onsets that is
            answered (the length of each is that of its onsets), and the
            density of its onsets (per second)
    """
    # the earliest answer of each look and those after it
    earliest = np.minimum.accumulate(answer[::-1])[::-1]
    inside = breaks[(breaks > 0) & (breaks < length)]
    edges = np.unique(np.concatenate([[0.0, length], np.clip(look, 0, length), inside]))
    low_onset, high_onset = edges[:-1], edges[1:]
    # the next look at or after the onsets of each piece
    following = np.searchsorted(look, high_onset, side="left")
    answered = following < len(look)
    rate = rates[np.searchsorted(breaks, low_onset, side="right") - 1]
    answers = np.full(len(low_onset), np.inf)
    answers[answered] = earliest[following[answered]]
    kept = np.isfinite(answers) & (rate > 0)
    return (
        (answers - high_onset)[kept],
        (answers - low_onset)[kept],
        rate[kept],
    )


def _get_wait_statistics(
    low: np.ndarray,
    high: np.ndarray,
    rate: np.ndarray,
    quantiles: Sequence[float],
    deadline: float | None,
) -> dict[str, float]:
    """
    Gets the statistics of the waits of a mixture of uniform intervals of
    waits (see `_get_waits`), each of the density of its onsets (per second,
    of onsets that sum to one over the period): the fraction of onsets
    answered, the mean, quantiles, and longest of their waits, and the
    fraction of onsets answered within a deadline.
    """
    answered = float(np.sum(rate * (high - low)))
    if answered <= 0:
        return {
            "response": np.nan,
            **{f"q{q}": np.nan for q in quantiles},
            "max": np.nan,
            "answered": 0.0,
            "within": 0.0,
        }
    mean = float(np.sum(rate * (high**2 - low**2) / 2)) / answered
    # the distribution function of the waits: piecewise linear, whose slope
    # is the density of the onsets of the intervals that contain the wait
    points = np.concatenate([low, high])
    steps = np.concatenate([rate, -rate])
    order = np.argsort(points, kind="stable")
    points, steps = points[order], steps[order]
    slopes = np.cumsum(steps)[:-1]
    # rounding can leave slopes just off zero between the intervals
    slopes[slopes < 1e-9 * float(np.max(rate))] = 0.0
    values = np.concatenate([[0.0], np.cumsum(slopes * np.diff(points))])

    def cumulative(wait: float) -> float:
        return float(np.interp(wait, points, values))

    statistics = {"response": mean, "max": float(points[-1]), "answered": answered}
    for q in quantiles:
        # rounding can leave the cumulative waits just short of all answered
        target = min(q * answered, values[-1])
        j = int(np.searchsorted(values, target, side="left"))
        if j == 0:
            statistics[f"q{q}"] = float(points[0])
        else:
            slope = slopes[j - 1]
            statistics[f"q{q}"] = float(
                points[j - 1] + ((target - values[j - 1]) / slope if slope > 0 else 0.0)
            )
    statistics["within"] = (
        np.nan if deadline is None else cumulative(deadline) if deadline >= 0 else 0.0
    )
    return statistics


def compute_response_statistics(
    observations: pd.DataFrame,
    start: datetime,
    end: datetime,
    *,
    quantiles: Sequence[float] = (0.5, 0.9),
    deadline: timedelta | None = None,
    delivered: bool = False,
    targets: gpd.GeoDataFrame | gpd.GeoSeries | None = None,
    time_column: str | None = None,
    onset_density: pd.Series | None = None,
) -> gpd.GeoDataFrame:
    """
    Computes statistics of the responses of each target's observations to
    events whose onsets are equally likely at any time of a period (or
    follow a given density of onsets): the time from an event's onset to the
    next observation of its place (or, with `delivered`, to the earliest
    delivery of the data of an observation at or after its onset, by their
    `downlinked` times). Its distribution follows exactly from the times of
    the observations: an onset in a gap between observations waits for the
    next, so that the waits of each gap are uniform, and their mixture is
    weighted by the lengths of the gaps. Long gaps thus count more than in a
    mean revisit (the mean wait for a first look is the sum of the squares
    of the gaps over twice the period).

    A density of onsets (`onset_density`, such as of the fires of past
    years by the day of the year, for a season of fires) gives the relative
    rate of onsets (onsets per unit of time, in any unit) from each of its
    times until the next, and the last until the end of the period, with no
    onsets before the first. The gaps are then split where the rate changes,
    so that the waits of each piece are uniform, weighted by its onsets, and
    the statistics remain exact. A density applies to every target: for
    densities of different targets, compute the statistics of the
    observations of each.

    Onsets after a target's last observation (or, with `delivered`, the last
    one delivered) are not answered: `responded` is the fraction of onsets
    answered, and the mean (`response`), quantiles (`response p50`, ...),
    and longest (`max_response`) waits are of those answered. Observations
    after the end of the period answer onsets before it, if given.

    Args:
        observations (pandas.DataFrame): The observations, with the
            `target_hash` and time (`time_column`) of each, and, with
            `delivered`, their `downlinked` times (see `compute_latencies`).
        start (datetime.datetime): The start of the period of onsets.
        end (datetime.datetime): The end of the period of onsets.
        quantiles (Sequence[float]): The quantiles of the waits (from 0 to
            1), each in a column named by its percentage (`response p50`,
            `response p99.5`, ...).
        deadline (datetime.timedelta | None): A deadline, for the fraction of
            all onsets answered within it (`within_deadline`), or `None`.
        delivered (bool): `True` for the waits for the delivery of data,
            rather than for the observations.
        targets (geopandas.GeoDataFrame | geopandas.GeoSeries | None): The
            targets, including those not observed (whose onsets are not
            answered), with the other columns of a data frame of targets,
            or `None` for those observed.
        time_column (str | None): The column of the times of the
            observations, or `None` (default) for the first of `epoch`,
            `time`, or `closest_time`, or else the midpoint of `start` and
            `end`.
        onset_density (pandas.Series | None): The relative rates of onsets
            (non-negative), indexed by the timezone-aware times (distinct,
            in order) from which they hold, or `None` (default) for onsets
            equally likely at any time.

    Returns:
        geopandas.GeoDataFrame: a row per target, with `responded`,
            `response`, its quantiles, `max_response`, and, with a deadline,
            `within_deadline`

    Raises:
        ValueError: If the period is empty or its times are not
            timezone-aware, a quantile is not from 0 to 1 or is repeated,
            `delivered` observations have no `downlinked` column, or the
            density of onsets is invalid (times without time zones or out
            of order, negative or infinite rates, or no onsets during the
            period).
    """
    names = [f"response p{100 * q:g}" for q in quantiles]
    if any(not 0 <= q <= 1 for q in quantiles):
        raise ValueError(f"the quantiles must be from 0 to 1, not {list(quantiles)}")
    if len(set(names)) < len(names):
        raise ValueError(f"the quantiles must be distinct, not {list(quantiles)}")
    check_time_window(start, end)
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    length = (end - start).total_seconds()
    if length <= 0:
        raise ValueError("the period must end after it starts")
    if delivered and "downlinked" not in observations.columns:
        raise ValueError("delivered responses require downlinked times")
    breaks, rates = _get_onset_density(onset_density, start, end)
    result = _get_targets(observations, targets)
    times = get_observation_times(observations, time_column)
    seconds = np.asarray((times - start).dt.total_seconds(), dtype=float)
    if delivered:
        downlinked = _get_times(observations["downlinked"])
        answers = np.asarray((downlinked - start).dt.total_seconds(), dtype=float)
        answers = np.where(np.isnan(answers), np.inf, answers)
    else:
        answers = seconds
    # observations without times answer no onsets
    timed = ~np.isnan(seconds)
    seconds, answers = seconds[timed], answers[timed]
    codes, keys = pd.factorize(observations["target_hash"].to_numpy()[timed])
    order = np.lexsort((seconds, codes))
    bounds = np.searchsorted(codes[order], np.arange(len(keys) + 1))
    limit = deadline.total_seconds() if deadline is not None else None
    statistics = []
    for k in range(len(keys)):
        rows = order[bounds[k] : bounds[k + 1]]
        low, high, rate = _get_waits(
            seconds[rows], answers[rows], length, breaks, rates
        )
        statistics.append(_get_wait_statistics(low, high, rate, quantiles, limit))
    index = pd.Index(keys).get_indexer(result["target_hash"].to_numpy())
    nothing = np.empty(0)
    empty = _get_wait_statistics(nothing, nothing, nothing, quantiles, limit)

    def column(name: str) -> np.ndarray:
        return np.array(
            [statistics[i][name] if i >= 0 else empty[name] for i in index], dtype=float
        )

    columns: dict[str, object] = {
        "responded": column("answered"),
        "response": pd.to_timedelta(column("response"), unit="s"),
        **{
            name: pd.to_timedelta(column(f"q{q}"), unit="s")
            for name, q in zip(names, quantiles)
        },
        "max_response": pd.to_timedelta(column("max"), unit="s"),
    }
    if deadline is not None:
        columns["within_deadline"] = column("within")
    return result.assign(**columns)


def _get_cumulative_onsets(
    times: np.ndarray, breaks: np.ndarray, rates: np.ndarray, length: float
) -> np.ndarray:
    """
    Gets the fraction of the onsets of a period (see `_get_onset_density`)
    from its start to each time (seconds from the start, within the period).
    """
    ends = np.concatenate([breaks[1:], [length]])
    knots = np.concatenate([np.clip(breaks, 0, length), [length]])
    masses = rates * np.clip(np.clip(ends, 0, length) - knots[:-1], 0, None)
    values = np.concatenate([[0.0], np.cumsum(masses)])
    # knots repeat (before the start or after the end) with equal values
    knots, first = np.unique(knots, return_index=True)
    return np.interp(times, knots, values[first])


def _select_looks(looks: list[float], cumulative: list[float], count: int) -> list[int]:
    """
    Selects `count` of a target's looks (times, as fractions of a period, in
    order and distinct) that minimize the mean wait of onsets for the next
    selected look, or for the end of the period after the last, of onsets
    whose cumulative fraction at each look is given (see `select_captures`).

    The mean wait, less the mean onset (a constant), is the sum of each
    selected look's time times the onsets since the previous one, plus the
    end's (one) times those after the last. A dynamic program over the
    number of looks selected and the last finds its minimum: each step is the
    least of lines of the time of the next look (whose slopes, minus the
    cumulative onsets at earlier looks, decrease), found on their lower
    envelope, so that it takes time in proportion to the looks times the
    count (rather than its square, as Cheng and Lucia's Algorithm 1).

    Returns:
        list[int]: the positions of the selected looks, in order
    """
    n = len(looks)
    if count >= n:
        return list(range(n))
    if count <= 0:
        return []
    # the j-th candidate of the r-th selected look (from 0) is look r + j
    width = n - count + 1
    previous = [looks[j] * cumulative[j] for j in range(width)]
    paths = np.empty((count, width), dtype=np.int32)
    for r in range(1, count):
        current = [0.0] * width
        path = paths[r]
        slopes: list[float] = []
        intercepts: list[float] = []
        ids: list[int] = []
        pointer = 0
        for j in range(width):
            s = r + j
            # the line of the previous selected look at look s - 1
            slope, intercept = -cumulative[s - 1], previous[j]
            add = True
            if slopes and slopes[-1] == slope:
                if intercepts[-1] <= intercept:
                    add = False
                else:
                    slopes.pop()
                    intercepts.pop()
                    ids.pop()
            if add:
                while len(slopes) >= 2 and (intercept - intercepts[-2]) * (
                    slopes[-2] - slopes[-1]
                ) <= (intercepts[-1] - intercepts[-2]) * (slopes[-2] - slope):
                    slopes.pop()
                    intercepts.pop()
                    ids.pop()
                slopes.append(slope)
                intercepts.append(intercept)
                ids.append(j)
            pointer = min(pointer, len(slopes) - 1)
            x = looks[s]
            while (
                pointer + 1 < len(slopes)
                and slopes[pointer + 1] * x + intercepts[pointer + 1]
                <= slopes[pointer] * x + intercepts[pointer]
            ):
                pointer += 1
            current[j] = x * cumulative[s] + slopes[pointer] * x + intercepts[pointer]
            path[j] = ids[pointer]
        previous = current
    totals = [previous[j] + 1.0 - cumulative[count - 1 + j] for j in range(width)]
    j = int(np.argmin(totals))
    selected = [count - 1 + j]
    for r in range(count - 1, 0, -1):
        j = int(paths[r][j])
        selected.append(r - 1 + j)
    return selected[::-1]


def select_captures(
    observations: pd.DataFrame,
    start: datetime,
    end: datetime,
    captures: int,
    *,
    onset_density: pd.Series | None = None,
    time_column: str | None = None,
) -> pd.DataFrame:
    """
    Selects, for each target, the observations to capture (such as images
    that a satellite's energy allows it to take and process) within a budget
    of captures, that minimize the mean response to events whose onsets are
    equally likely at any time of a period (or follow a given density of
    onsets, see `compute_response_statistics`): an onset waits for the next
    capture, and one after the last capture waits until the end of the
    period, as though captured then (so that the captures cover the whole
    period, as Cheng and Lucia's Geoduck scheduler counts them).

    The selection is exact: a dynamic program (Cheng and Lucia, "Geoduck:
    Nanosatellite Constellation Scheduling for Low Latency Event Detection,"
    SenSys 2025), evaluated on the lower envelopes of lines, in time
    proportional to a target's observations times its captures. More
    captures never lengthen the mean response, so a target with no more
    observations than captures captures all of them. Observations at the
    same time capture once (the first of them), and those outside the period
    are not captured.

    The responses of the captures follow from `compute_response_statistics`
    (with the same density), which leaves onsets after the last capture
    unanswered (`responded`) rather than waiting until the end.

    Args:
        observations (pandas.DataFrame): The observations, with the
            `target_hash` and time (`time_column`) of each.
        start (datetime.datetime): The start of the period of onsets.
        end (datetime.datetime): The end of the period of onsets.
        captures (int): The most observations of each target to capture.
        onset_density (pandas.Series | None): The relative rates of onsets
            (non-negative), indexed by the timezone-aware times (distinct,
            in order) from which they hold, or `None` (default) for onsets
            equally likely at any time.
        time_column (str | None): The column of the times of the
            observations, or `None` (default) for the first of `epoch`,
            `time`, or `closest_time`, or else the midpoint of `start` and
            `end`.

    Returns:
        pandas.DataFrame: the observations captured, in their order

    Raises:
        ValueError: If the period is empty or its times are not
            timezone-aware, the captures are not a non-negative integer, or
            the density of onsets is invalid (see
            `compute_response_statistics`).
    """
    if isinstance(captures, bool) or not isinstance(captures, (int, np.integer)):
        raise ValueError(f"the captures must be an integer, not {captures!r}")
    if captures < 0:
        raise ValueError(f"the captures must be non-negative, not {captures}")
    check_time_window(start, end)
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    length = (end - start).total_seconds()
    if length <= 0:
        raise ValueError("the period must end after it starts")
    breaks, rates = _get_onset_density(onset_density, start, end)
    times = get_observation_times(observations, time_column)
    seconds = np.asarray((times - start).dt.total_seconds(), dtype=float)
    candidates = np.flatnonzero((seconds >= 0) & (seconds <= length))
    codes, keys = pd.factorize(observations["target_hash"].to_numpy()[candidates])
    # each target's distinct times, in order (the first observation of each)
    order = np.lexsort((candidates, seconds[candidates], codes))
    codes, positions = codes[order], candidates[order]
    distinct = np.ones(len(positions), dtype=bool)
    distinct[1:] = (codes[1:] != codes[:-1]) | (
        seconds[positions[1:]] != seconds[positions[:-1]]
    )
    codes, positions = codes[distinct], positions[distinct]
    bounds = np.searchsorted(codes, np.arange(len(keys) + 1))
    cumulative = _get_cumulative_onsets(seconds[positions], breaks, rates, length)
    looks = seconds[positions] / length
    selected = []
    for k in range(len(keys)):
        rows = slice(bounds[k], bounds[k + 1])
        chosen = _select_looks(
            looks[rows].tolist(), cumulative[rows].tolist(), int(captures)
        )
        selected.append(positions[rows][chosen])
    kept = np.sort(np.concatenate([np.empty(0, dtype=int), *selected]))
    return observations.iloc[kept]
