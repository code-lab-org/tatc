"""
Methods to measure how quickly observations respond to events: the time from
an event's onset (such as a fire's ignition or a storm's formation) to the
first observation of its place (its first look), and to the delivery of that
observation's data.

Events may be given (`compute_event_responses`: each with its place, onset,
and optional expiry), or taken to begin at any time of a period, with equal
chance or with a given density of onsets, such as a season of fires
(`compute_response_statistics`: the distribution of the responses, computed
exactly from the times of the observations of each target). A density of
onsets may be estimated from the times of past events
(`estimate_onset_density`). With a budget of captures (such as the images a
satellite's energy allows), `select_captures` chooses the observations of
each target that minimize the mean response.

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
from .._core.time import check_time_window, get_seconds
from .._core.results import get_observation_times
from .communications.commanding import compute_command_times
from ._inputs import get_chances, get_quantile_names, to_geographic
from ._targets import get_targets
from .communications._downlinks import check_durations, downlink_data
from .communications._during_contact import (
    DuringContactOptions,
    check_during_contact,
)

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


_ANY_EVENT = -2
"""The position of the event of an observation that may answer any (that of one
which is not among the events is -1)."""


def _get_times(values: pd.Series) -> pd.Series:
    """
    Gets times as timezone-aware (UTC) times, of times without time zones in
    UTC.
    """
    return pd.to_datetime(values, utc=True)


def _get_intervals(
    observations: pd.DataFrame, time_column: str | None
) -> tuple[pd.Series, pd.Series]:
    """
    Gets the `start` and `end` of observations treated as intervals.

    Raises:
        ValueError: If a column of times is also given, the observations have
            no `start` or `end`, or one ends before it starts.
    """
    if time_column is not None:
        raise ValueError(
            "observations as intervals span their start and end: give no time_column"
        )
    if not {"start", "end"}.issubset(observations.columns):
        raise ValueError("observations as intervals require start and end columns")
    start, end = _get_times(observations["start"]), _get_times(observations["end"])
    if (end < start).any():
        raise ValueError("an observation ends before it starts")
    return start, end


def compute_event_responses(
    observations: pd.DataFrame,
    events: gpd.GeoDataFrame,
    *,
    time_column: str | None = None,
    uplinks: pd.DataFrame | None = None,
    command_delay: timedelta = timedelta(0),
    downlinks: pd.DataFrame | None = None,
    during_contact: DuringContactOptions = "end",
    crosslinks: pd.DataFrame | None = None,
    crosslink_time: timedelta = timedelta(0),
    buffer_time: timedelta = timedelta(0),
    as_intervals: bool = False,
    event_column: str | None = None,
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
    `downlinked` times. With `crosslinks` (see `collect_crosslinks`), the
    data of each observation is also routed through other satellites to the
    earliest downlink of any of them (see `compute_latencies`).

    Each observation is of one time (such as an image of each pass) unless
    `as_intervals`: then it observes throughout, from its `start` to its
    `end` (such as the view of a geosynchronous satellite), so that an event
    that begins (or is commanded) during it is observed at once, and one that
    begins before it, at its start. The data of what it observes of an event
    is that of the instant it first does so, delivered from then by the
    `downlinks`, or at the observation's `downlinked` time, if no earlier
    (otherwise it had been sent before the event, which it does not deliver).

    Some observations may be made only because of an event, such as by a
    satellite launched for it or moved to observe it (see
    `tatc.tradespace.compare_responses`). With an `event_column`, which names
    the event of each such observation, they count for that event alone, as
    they would not have been made for another at the same place.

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
        during_contact (str | Mapping[str, str]): How observations made
            during a downlink contact are downlinked (see
            `compute_latencies`), or a mapping of each satellite's name to
            its option, which must name every satellite of the
            observations (with crosslinks, every satellite with downlinks
            that the data reaches).
        crosslinks (pandas.DataFrame | None): The crosslinks of the
            satellites, through which the data of observations is routed
            to the `downlinks` (see `compute_latencies`), or `None`.
        crosslink_time (datetime.timedelta): The time to establish a
            crosslink and transfer data over it.
        buffer_time (datetime.timedelta): The time a satellite buffers data
            it receives over a crosslink before it can send it on.
        as_intervals (bool): `True` for observations that observe throughout,
            from their `start` to their `end` (without a `time_column`), or
            `False` (default) for observations of one time each.
        event_column (str | None): The column of the observations with the
            label (in the index of the events) of the only event that each
            may answer, missing for those that may answer any, or `None`
            (default) if all may.

    Returns:
        geopandas.GeoDataFrame: the events, with the columns of their
            responses (see `RESPONSE_COLUMNS`): `NaT` (and no `looks`) for
            events without observations

    Raises:
        ValueError: If the events have no `onset` column, an onset is
            missing, commanded observations have `downlinked` times but
            no downlinks are given, crosslinks are given without downlinks,
            a time of crosslinks is negative, or observations as intervals
            have no `start` or `end`, end before they start, or are given
            with a `time_column`, or the observations lack the
            `event_column`, or the events have a repeated label.
    """
    if "onset" not in events.columns:
        raise ValueError("events require an onset column")
    if event_column is not None:
        if event_column not in observations.columns:
            raise ValueError(f"the observations have no column {event_column!r}")
        if not events.index.is_unique:
            raise ValueError("observations name events by labels, which must differ")
    check_during_contact(during_contact)
    check_durations(crosslink_time=crosslink_time, buffer_time=buffer_time)
    if crosslinks is not None and downlinks is None:
        raise ValueError("crosslinks route data to downlinks: give the downlinks")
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
    platforms = uplinks is not None or downlinks is not None
    if as_intervals:
        times, ends = _get_intervals(observations, time_column)
    else:
        times = get_observation_times(observations, time_column)
        # (the ends are only of use, and only read, with contacts)
        ends = (
            _get_times(observations["end"])
            if platforms and "end" in observations
            else times
        )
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
                {}
                if event_column is None
                else {"answers": _get_answers(observations[event_column], events)}
            ),
            **({"satellite": satellites} if platforms else {}),
            **({"end": ends.array} if platforms or as_intervals else {}),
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
            "target_hash": hash_geometries(to_geographic(events.geometry)),
            "onset": onset.array,
            "expires": expires.array,
        }
    )
    matched = places.merge(looks, on="target_hash")
    if event_column is not None:
        matched = matched[
            (matched["answers"] == _ANY_EVENT)
            | (matched["answers"] == matched["event"])
        ]
    if as_intervals:
        # an event that begins during an observation is observed at once (but
        # not by one without a start, whose maximum would be the onset)
        matched = matched[
            matched["time"].notna() & (matched["end"] >= matched["onset"])
        ]
        matched = matched.assign(time=matched[["time", "onset"]].max(axis=1))
    if uplinks is not None:
        matched = _commanded(matched, uplinks, command_delay)
    matched = matched[
        (matched["time"] >= matched["onset"])
        & (matched["expires"].isna() | (matched["time"] <= matched["expires"]))
    ]
    if downlinks is not None:
        taken = pd.DataFrame(
            {
                "satellite": matched["satellite"].to_numpy(dtype=object),
                "epoch": matched["time"].array,
                # (a commanded observation, or that of an interval, is taken at
                # an instant)
                "end": (
                    matched["time"]
                    if uplinks is not None or as_intervals
                    else matched[["time", "end"]].max(axis=1)
                ).array,
            }
        )
        matched = matched.assign(
            downlinked=downlink_data(
                taken,
                downlinks,
                during_contact,
                crosslinks,
                crosslink_time=crosslink_time,
                buffer_time=buffer_time,
            )["downlinked"].to_numpy()
        )
    elif as_intervals and "downlinked" in matched.columns:
        # data sent before the event was observed does not deliver it
        matched = matched.assign(
            downlinked=matched["downlinked"].where(
                matched["downlinked"] >= matched["time"]
            )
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


def _get_answers(labels: pd.Series, events: gpd.GeoDataFrame) -> np.ndarray:
    """
    Gets the position of the only event that each observation may answer, by its
    label, or `_ANY_EVENT` for those without one. Labels of other events match none.
    """
    positions = events.index.get_indexer(pd.Index(labels))
    return np.where(labels.isna().to_numpy(), _ANY_EVENT, positions)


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
    received = compute_command_times(
        pairs["satellite"].to_numpy()[tasked],
        pairs["onset"][tasked],
        uplinks,
        delay=delay,
    )
    pairs = pairs.assign(
        commanded=pd.Series(received.array, index=pairs.index[tasked]).reindex(
            pairs.index
        )
    )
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


def _get_period(
    start: datetime, end: datetime
) -> tuple[pd.Timestamp, pd.Timestamp, float]:
    """
    Gets the start and end of a period of onsets, as timestamps, and its
    length (seconds).

    Raises:
        ValueError: If the times are not timezone-aware, or the period does
            not end after it starts.
    """
    check_time_window(start, end)
    start, end = pd.Timestamp(start), pd.Timestamp(end)
    length = (end - start).total_seconds()
    if length <= 0:
        raise ValueError("the period must end after it starts")
    return start, end, length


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
    breaks = get_seconds(index, start)
    if len(breaks) == 0 or breaks[0] > 0:
        # no onsets before the first time
        breaks = np.concatenate([[0.0], breaks])
        rates = np.concatenate([[0.0], rates])
    ends = np.clip(np.concatenate([breaks[1:], [length]]), 0, length)
    total = float(np.sum(rates * np.clip(ends - np.clip(breaks, 0, length), 0, None)))
    if total <= 0:
        raise ValueError("the density of onsets has no onsets during the period")
    return breaks, rates / total


def _get_pieces(
    look: np.ndarray, length: float, breaks: np.ndarray, rates: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Divides the onsets of events over a period (from 0 to its length, seconds) into the
    pieces between looks (their times, in order) and the breaks of their density: the low
    and high ends of each, the next look at or after it, and its density (per second).
    """
    inside = breaks[(breaks > 0) & (breaks < length)]
    edges = np.unique(np.concatenate([[0.0, length], np.clip(look, 0, length), inside]))
    low, high = edges[:-1], edges[1:]
    following = np.searchsorted(look, high, side="left")
    return low, high, following, rates[np.searchsorted(breaks, low, side="right") - 1]


def _get_waits(
    look: np.ndarray,
    answer: np.ndarray,
    length: float,
    breaks: np.ndarray,
    rates: np.ndarray,
    *,
    at_end: bool = False,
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
    uniformly within an interval. With `at_end`, the onsets that no look
    answers are answered at the end of the period (as though observed and
    delivered then), and the others keep their answers (also those after the
    end, of looks or deliveries after it).

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: the low and high
            ends of the interval of the waits of each piece of onsets that is
            answered (the length of each is that of its onsets), and the
            density of its onsets (per second)
    """
    # the earliest answer of each look and those after it
    earliest = np.minimum.accumulate(answer[::-1])[::-1]
    low_onset, high_onset, following, rate = _get_pieces(look, length, breaks, rates)
    answered = following < len(look)
    answers = np.full(len(low_onset), np.inf)
    answers[answered] = earliest[following[answered]]
    if at_end:
        answers[~np.isfinite(answers)] = length
    kept = np.isfinite(answers) & (rate > 0)
    return (
        (answers - high_onset)[kept],
        (answers - low_onset)[kept],
        rate[kept],
    )


_NEGLIGIBLE = 1e-12
"""float: The chance of an onset that none of the remaining observations
answers (each succeeding independently) below which they are not followed
further (see `_get_probable_waits`)."""


def _get_probable_waits(
    look: np.ndarray,
    answer: np.ndarray,
    probability: np.ndarray,
    length: float,
    breaks: np.ndarray,
    rates: np.ndarray,
    *,
    at_end: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the waits of `_get_waits` for looks that each succeed with a
    probability, independently of the others (such as that the sky is clear):
    an onset is answered by the earliest answer of the successful looks at
    or after it. For the onsets of each piece (see `_get_waits`), the looks
    that follow are taken in order of their answers, and each answers with
    the chance that it succeeds and that none of those with earlier answers
    did, so that its waits fall uniformly within an interval, weighted by
    that chance. Looks are followed until the chance that none has answered
    is negligible; with `at_end`, that chance (if not negligible) is answered
    at the end of the period.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: the low and high
            ends of the interval of the waits of each piece of onsets and
            look that answers it, and the density of its onsets (per second)
            times the chance that the look answers them
    """
    low_onset, high_onset, following, rate = _get_pieces(look, length, breaks, rates)
    # looks without answers (never delivered) answer nothing
    chance = np.where(np.isfinite(answer), probability, 0.0)
    # the looks that may answer, in order of their answers (and of time, for
    # equal answers): in order of time, unless deliveries are out of order
    possible = np.flatnonzero(chance > 0)
    possible = possible[np.lexsort((possible, answer[possible]))]
    in_order = bool(np.all(np.diff(possible) > 0))
    lows, highs, weights = [], [], []
    for piece in np.flatnonzero(rate > 0):
        if in_order:
            begin = int(np.searchsorted(possible, following[piece], side="left"))
            candidates = possible[begin:]
        else:
            candidates = possible[possible >= following[piece]]
        # the chance that each candidate is the first to answer, following
        # more of them until the chance that none has answered is negligible
        size = 64
        while True:
            missed = np.cumprod(1 - chance[candidates[:size]])
            if size >= len(candidates) or missed[-1] <= _NEGLIGIBLE:
                break
            size *= 4
        before = np.concatenate([[1.0], missed])[: len(missed)]
        count = int(np.searchsorted(-before, -_NEGLIGIBLE, side="left"))
        candidates = candidates[:count]
        first = chance[candidates] * before[:count]
        times = answer[candidates]
        remaining = float(missed[count - 1]) if count > 0 else 1.0
        if at_end and remaining > _NEGLIGIBLE:
            times = np.append(times, length)
            first = np.append(first, remaining)
        lows.append(times - high_onset[piece])
        highs.append(times - low_onset[piece])
        weights.append(rate[piece] * first)
    if not lows:
        return np.empty(0), np.empty(0), np.empty(0)
    low, high, weight = (np.concatenate(v) for v in (lows, highs, weights))
    kept = weight > 0
    return low[kept], high[kept], weight[kept]


def _get_wait_statistics(
    low: np.ndarray,
    high: np.ndarray,
    rate: np.ndarray,
    quantiles: Sequence[float],
    deadline: float | None,
    immediate: float = 0,
) -> dict[str, float]:
    """
    Gets the statistics of the waits of a mixture of uniform intervals of
    waits (see `_get_waits`), each of the density of its onsets (per second,
    of onsets that sum to one over the period), and of the fraction of onsets
    answered at once (`immediate`, without a wait): the fraction of onsets
    answered, the mean, quantiles, and longest of their waits, and the
    fraction of onsets answered within a deadline.
    """
    answered = float(np.sum(rate * (high - low))) + immediate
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
    if immediate > 0:
        # the distribution starts at no wait, from the onsets answered at once
        points, steps = np.append(0.0, points), np.append(0.0, steps)
    order = np.argsort(points, kind="stable")
    points, steps = points[order], steps[order]
    slopes = np.cumsum(steps)[:-1]
    # rounding can leave slopes just off zero between the intervals
    slopes[slopes < 1e-9 * float(np.max(rate, initial=0))] = 0.0
    values = immediate + np.concatenate([[0.0], np.cumsum(slopes * np.diff(points))])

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


def _split_immediate(
    low: np.ndarray, high: np.ndarray, rate: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """
    Splits waits (see `_get_waits`) that reach below zero, of onsets after
    the start of the observation that answers them, into those above zero and
    the fraction of onsets answered at once.
    """
    immediate = float(np.sum(rate * (np.minimum(high, 0) - np.minimum(low, 0))))
    kept = high > 0
    return np.maximum(low, 0)[kept], high[kept], rate[kept], immediate


def _get_unobserved_statistics(
    length: float,
    breaks: np.ndarray,
    rates: np.ndarray,
    quantiles: Sequence[float],
    deadline: float | None,
    *,
    at_end: bool,
) -> dict[str, float]:
    """
    Gets the statistics of the waits of a target without observations (see
    `_get_wait_statistics`): none answered, or, `at_end`, all answered at the
    end of the period.
    """
    nothing = np.empty(0)
    waits = _get_waits(nothing, nothing, length, breaks, rates, at_end=at_end)
    return _get_wait_statistics(*waits, quantiles, deadline)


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
    answer_at_end: bool = False,
    probability_column: str | None = None,
    as_intervals: bool = False,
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
    observations of each (see `estimate_onset_density` for a density of the
    times of past events).

    Onsets after a target's last observation (or, with `delivered`, the last
    one delivered) are not answered: `responded` is the fraction of onsets
    answered, and the mean (`response`), quantiles (`response p50`, ...),
    and longest (`max_response`) waits are of those answered. Observations
    after the end of the period answer onsets before it, if given. With
    `answer_at_end`, such onsets wait until the end of the period instead,
    as though observed (and delivered) then, so that every onset is answered
    (also those of targets not observed): the convention of
    `select_captures`, whose captures minimize the mean response so counted.

    Observations may succeed only by chance (`probability_column`), such as
    an optical image whose place is clear of clouds (see
    `sample_climatology` for chances from a climatology of clouds), each
    independently of the others: an onset is then answered by the first
    successful observation after it (or, with `delivered`, the earliest
    delivery of those successful), and the statistics remain exact, over
    the onsets and the chances. `responded` is then the chance that an onset
    is answered, and the quantiles of the waits answer such questions as how
    long it takes to have a 90% chance of a clear image (`response p90`, of
    the onsets answered, or of all of them with `answer_at_end` and a period
    whose end follows enough observations). Observations are followed until
    the chance that none has answered an onset is negligible (1e-12), so
    that `max_response` is the longest wait of a chance above that.

    Each observation is of one time (such as an image of each pass, by
    default at its middle), so that an onset later in the same pass waits for
    the next. With `as_intervals`, it observes throughout, from its `start`
    to its `end`: an onset during it is answered at once, and one in a gap
    waits until the next start. The difference is small for the short passes
    of low orbits, but large for those of high ones (a geosynchronous
    satellite always in view answers every onset at once). With `delivered`,
    an observation's data is delivered at its one `downlinked` time, also
    that of onsets during it, or, for those after its data was sent, by
    another observation. With `probability_column`, an observation succeeds
    or not as a whole, for all of the onsets that it may answer.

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
        answer_at_end (bool): `True` to answer the onsets that no
            observation answers (those after the last observation, or, with
            `delivered`, after the last delivered) at the end of the period,
            or `False` (default) to leave them unanswered.
        probability_column (str | None): The column of the chance (from 0 to
            1) that each observation succeeds, independently of the others
            (such as that its place is clear of clouds), or `None` (default)
            for observations that all succeed.
        as_intervals (bool): `True` for observations that observe throughout,
            from their `start` to their `end` (without a `time_column`), or
            `False` (default) for observations of one time each.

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
            period), the chances of the observations (with times) are not
            from 0 to 1, or observations as intervals have no `start` or
            `end`, end before they start, or are given with a `time_column`.
    """
    names = get_quantile_names("response", quantiles)
    start, end, length = _get_period(start, end)
    if delivered and "downlinked" not in observations.columns:
        raise ValueError("delivered responses require downlinked times")
    breaks, rates = _get_onset_density(onset_density, start, end)
    result = get_targets(observations, targets)
    # the last onset that each observation answers, and when it answers
    if as_intervals:
        starts, times = _get_intervals(observations, time_column)
        times = times.where(starts.notna())
        # (onsets after its start, at once: see _split_immediate)
        answers = get_seconds(starts, start)
    else:
        times = get_observation_times(observations, time_column)
        answers = get_seconds(times, start)
    seconds = get_seconds(times, start)
    if delivered:
        downlinked = _get_times(observations["downlinked"])
        answers = get_seconds(downlinked, start)
        answers = np.where(np.isnan(answers), np.inf, answers)
        if as_intervals:
            # data sent during an observation does not deliver later onsets
            seconds = np.minimum(seconds, answers)
    # observations without times answer no onsets
    timed = ~np.isnan(seconds)
    seconds, answers = seconds[timed], answers[timed]
    if probability_column is not None:
        chances = get_chances(observations, probability_column, timed)
    codes, keys = pd.factorize(observations["target_hash"].to_numpy()[timed])
    order = np.lexsort((seconds, codes))
    bounds = np.searchsorted(codes[order], np.arange(len(keys) + 1))
    limit = deadline.total_seconds() if deadline is not None else None
    statistics = []
    for k in range(len(keys)):
        rows = order[bounds[k] : bounds[k + 1]]
        if probability_column is None:
            low, high, rate = _get_waits(
                seconds[rows],
                answers[rows],
                length,
                breaks,
                rates,
                at_end=answer_at_end,
            )
        else:
            low, high, rate = _get_probable_waits(
                seconds[rows],
                answers[rows],
                chances[rows],
                length,
                breaks,
                rates,
                at_end=answer_at_end,
            )
        immediate = 0.0
        if as_intervals:
            low, high, rate, immediate = _split_immediate(low, high, rate)
        statistics.append(
            _get_wait_statistics(low, high, rate, quantiles, limit, immediate)
        )
    index = pd.Index(keys).get_indexer(result["target_hash"].to_numpy())
    empty = _get_unobserved_statistics(
        length, breaks, rates, quantiles, limit, at_end=answer_at_end
    )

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
    (with the same density): with `answer_at_end`, as the selection counts
    them, or else with onsets after the last capture unanswered
    (`responded`).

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
    start, end, length = _get_period(start, end)
    breaks, rates = _get_onset_density(onset_density, start, end)
    times = get_observation_times(observations, time_column)
    seconds = get_seconds(times, start)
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


def _get_bandwidth(
    positions: np.ndarray, weights: np.ndarray, period: float | None
) -> float:
    """
    Gets the bandwidth (seconds) of a Gaussian kernel density of events at
    positions (seconds) with weights, by Scott's rule: the standard deviation
    of the positions (their circular standard deviation over a period)
    times the number of events (the sum of the weights) to the power -1/5,
    and at most the period.
    """
    total = float(np.sum(weights))
    if period is None:
        mean = float(np.sum(weights * positions)) / total
        spread = np.sqrt(float(np.sum(weights * (positions - mean) ** 2)) / total)
    else:
        angles = 2 * np.pi * positions / period
        resultant = abs(complex(np.sum(weights * np.exp(1j * angles)))) / total
        # rounding can leave the resultant of events at one phase just above one
        resultant = min(resultant, 1.0)
        spread = (
            period / (2 * np.pi) * np.sqrt(-2 * np.log(resultant))
            if resultant > 0
            else np.inf
        )
    bandwidth = spread * total**-0.2
    return float(min(bandwidth, period)) if period is not None else float(bandwidth)


def _get_event_weights(
    count: int, weights: Sequence[float] | np.ndarray | pd.Series | None
) -> np.ndarray:
    """
    Gets the weights of a number of events (one each, if `None`), checked
    to be one for each event, finite, non-negative, and not all zero.
    """
    values = (
        np.ones(count) if weights is None else np.asarray(weights, dtype=float).ravel()
    )
    if len(values) != count:
        raise ValueError(
            f"the weights must be one for each event ({count}), not {len(values)}"
        )
    if not np.all(np.isfinite(values)) or np.any(values < 0):
        raise ValueError("the weights of the events must be finite and non-negative")
    if not np.any(values > 0):
        raise ValueError("the events have no positive weight")
    return values


def _get_cumulative_mass(
    points: np.ndarray, centers: np.ndarray, weights: np.ndarray, width: float | None
) -> np.ndarray:
    """
    Gets the mass of events (at centers, seconds, with weights) before each
    point (seconds): of a Gaussian kernel of each (of a standard deviation
    `width`, seconds), or of the events themselves (without a width).
    """
    if not width:
        order = np.argsort(centers)
        cumulative = np.concatenate([[0.0], np.cumsum(weights[order])])
        return cumulative[np.searchsorted(centers[order], points, side="left")]
    # pylint: disable-next=import-outside-toplevel,no-name-in-module
    from scipy.special import ndtr

    result = np.zeros(len(points))
    # events a chunk, so that each holds about 2^22 values of kernels and points
    size = max(1, 2**22 // len(points))
    for chunk in range(0, len(centers), size):
        kernels = ndtr((points[None, :] - centers[chunk : chunk + size, None]) / width)
        result += weights[chunk : chunk + size] @ kernels
    return result


def _get_step_masses(
    positions: np.ndarray,
    weights: np.ndarray,
    edges: np.ndarray,
    width: float | None,
    period: float | None,
) -> np.ndarray:
    """
    Gets the masses of events (at positions, seconds, with weights) in each
    step between edges (seconds): of a Gaussian kernel of each (of a
    standard deviation `width`, seconds), integrated exactly over each
    step, or of the events themselves (without a width), repeated every
    period (seconds), if any.

    With a period, the mass from the start to a time is that of the whole
    periods before it and of its phase in the period, of the repetitions of
    the events that reach one period: a few, however long the analysis.
    """
    if period is None:
        return np.diff(_get_cumulative_mass(edges, positions, weights, width))
    # the repetitions of each event that may reach one period
    reach = 8 * width if width else 0.0
    shifts = period * np.arange(
        np.floor(-reach / period) - 1, np.ceil((period + reach) / period) + 1
    )
    centers = (positions[:, None] + shifts[None, :]).ravel()
    repeated = np.repeat(weights, len(shifts))
    phases, inverse = np.unique(
        np.concatenate([[0.0, period], np.mod(edges, period)]), return_inverse=True
    )
    cumulative = _get_cumulative_mass(phases, centers, repeated, width)
    cumulative = cumulative[inverse] - cumulative[inverse[0]]
    whole = cumulative[1]  # the mass of one period
    return np.diff(np.floor(edges / period) * whole + cumulative[2:])


def estimate_onset_density(
    events: pd.Series | pd.DatetimeIndex | Sequence[datetime],
    start: datetime,
    end: datetime,
    *,
    weights: Sequence[float] | np.ndarray | pd.Series | None = None,
    period: timedelta | None = None,
    bandwidth: timedelta | Literal["scott"] | None = "scott",
    step: timedelta = timedelta(days=1),
    uniform_fraction: float = 0.0,
) -> pd.Series:
    """
    Estimates a density of onsets over a period (see
    `compute_response_statistics` and `select_captures`) from the times of
    past events, such as the fires or landslides of past years: a Gaussian
    kernel density of their times, integrated exactly over each step of the
    period, as relative rates (whose mean over the period is one).

    With a `period` of repetition (such as a year), each event counts at its
    phase in the period (its time from `start`, modulo the period) in every
    repetition, and the kernel wraps around the period, so that the events of
    past years give a season over the period of analysis. A year of
    365.2425 days (the mean of the calendar) keeps the events of past years
    on their days of the year, within a day over centuries; one of 365 days
    shifts them by a day every four years.

    A density of the events themselves (without smoothing, `bandwidth=None`)
    is zero on the steps without events, on which a schedule that trusts it
    (such as `select_captures`) observes nothing, so that the next events of
    those steps wait long: smooth the events, as Scott's rule does by
    default (the standard deviation of their times, or their circular
    standard deviation over a period, times their number, the sum of their
    weights, to the power -1/5), or mix the density with a uniform density
    (`uniform_fraction`). Events at one time have no spread, so that Scott's
    rule gives their counts in each step, as without smoothing.

    Args:
        events (pandas.Series | pandas.DatetimeIndex | Sequence[datetime.datetime]):
            The timezone-aware times of the events.
        start (datetime.datetime): The start of the period of onsets.
        end (datetime.datetime): The end of the period of onsets.
        weights (Sequence[float] | numpy.ndarray | pandas.Series | None): The
            weights (non-negative) of the events, such as their counts on a
            day, or `None` (default) for one each.
        period (datetime.timedelta | None): The period of repetition of the
            events (such as a year), or `None` (default) to count the
            events at their own times.
        bandwidth (datetime.timedelta | str | None): The standard deviation
            of the kernel, `"scott"` (default) for Scott's rule, or `None`
            for the events without smoothing (their counts in each step).
        step (datetime.timedelta): The duration of each step of the density
            (from `start`; the last may be shorter).
        uniform_fraction (float): The fraction (from 0 to 1) of the density
            that is uniform over the period (default 0).

    Returns:
        pandas.Series: the relative rates of onsets (`onset_density`),
            indexed by the start of each step

    Raises:
        ValueError: If the period is empty or its times are not
            timezone-aware, the events are not timezone-aware or have no
            positive weight (or, without a period and smoothing, none falls
            within the period), the weights are negative or not finite or
            not one for each event, or the period of repetition, bandwidth,
            or step is not positive, or the uniform fraction is not from 0
            to 1.
    """
    start, end, length = _get_period(start, end)
    times = pd.DatetimeIndex(events)
    if len(times) > 0 and times.tz is None:
        raise ValueError("the times of the events must be timezone-aware")
    values = _get_event_weights(len(times), weights)
    if step.total_seconds() <= 0:
        raise ValueError(f"the step must be positive, not {step}")
    if period is not None and period.total_seconds() <= 0:
        raise ValueError(f"the period of repetition must be positive, not {period}")
    if not 0 <= uniform_fraction <= 1:
        raise ValueError(
            f"the uniform fraction must be from 0 to 1, not {uniform_fraction}"
        )
    repeat = None if period is None else period.total_seconds()
    positions = get_seconds(times, start)
    if repeat is not None:
        positions = np.mod(positions, repeat)
    positions, values = positions[values > 0], values[values > 0]
    # the events at the same position, together
    positions, inverse = np.unique(positions, return_inverse=True)
    values = np.bincount(inverse, weights=values)
    if isinstance(bandwidth, str):
        if bandwidth != "scott":
            raise ValueError(f"the bandwidth must be 'scott', not {bandwidth!r}")
        width = _get_bandwidth(positions, values, repeat)
    else:
        width = None if bandwidth is None else bandwidth.total_seconds()
        if width is not None and width <= 0:
            raise ValueError(f"the bandwidth must be positive, not {bandwidth}")
    # (steps by whole microseconds, as rounding could add one of no length)
    count = -((start - end) // step)
    edges = np.append(step.total_seconds() * np.arange(count), length)
    masses = _get_step_masses(positions, values, edges, width, repeat)
    total = float(np.sum(masses))
    if total <= 0:
        raise ValueError("no events fall within the period")
    rates = masses / np.diff(edges) / (total / length)
    rates = (1 - uniform_fraction) * rates + uniform_fraction
    index = pd.DatetimeIndex(start + pd.to_timedelta(edges[:-1], unit="s"))
    return pd.Series(rates, index=index, name="onset_density")
