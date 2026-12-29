"""
Selection of ground stations (and their providers) for the contacts of
satellites, by integer programs: the stations of the most data (or minutes)
of contact, of the least maximum gap between contacts, or of the least cost
of ground station services, as Eddy, Ho, and Kochenderfer (2025, "Optimal
Ground Station Selection for Low-Earth Orbiting Satellites") and Kim, Eddy,
Srinivas, and Kochenderfer (2026, "Scalable Ground Station Selection for
Large LEO Constellations") select them. The programs are solved with HiGHS
through `scipy.optimize.milp`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import time
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta
from typing import Any, Literal

import numpy as np
import pandas as pd

from ...analysis.communications._contacts import get_cliques, get_contact_values
from ..._core.time import to_utc_timestamp
from ...constants import JULIAN_YEAR_S
from .cost import GroundServicePrices, _get_station_prices, price_ground_services


@dataclass
class StationSelection:  # pylint: disable=too-many-instance-attributes
    """
    The stations selected for the contacts of satellites (see
    `select_ground_stations`).
    """

    stations: list[str]
    """list[str]: The stations selected, in the order of the candidates."""
    providers: list[Any] | None
    """list | None: The providers selected (of the stations), or `None`
    without providers."""
    contacts: pd.DataFrame
    """pandas.DataFrame: The contacts scheduled at the stations (rows of the
    contacts, with their index), sorted by start: those of the most value
    (or of the least cost), or the chains of each satellite's least maximum
    gap."""
    objective: float | pd.Timedelta
    """float | pandas.Timedelta: The value of the contacts, the maximum gap,
    or the cost (by the objective)."""
    bound: float | pd.Timedelta
    """float | pandas.Timedelta: The bound of the objective (the most value,
    or the least gap or cost, of any selection): equal to the objective (to
    the tolerance) if it is optimal."""
    optimal: bool
    """bool: Whether the selection is optimal (to the tolerance), rather
    than the best found by the time limit."""
    seconds: float
    """float: The time to solve (seconds)."""
    costs: pd.DataFrame | None = None
    """pandas.DataFrame | None: The costs of the stations' services for the
    contacts scheduled (see `price_ground_services`), with prices."""


class _Program:
    """The sparse constraints of an integer program of binary variables."""

    def __init__(self, size: int):
        self.size = size
        self.rows: list[np.ndarray] = []
        self.cols: list[np.ndarray] = []
        self.vals: list[np.ndarray] = []
        self.lower: list[float] = []
        self.upper: list[float] = []

    def add(
        self,
        cols: Any,
        vals: Any = 1.0,
        lower: float = -np.inf,
        upper: float = np.inf,
    ) -> None:
        """Adds a row of the constraints, `lower <= vals @ x[cols] <= upper`."""
        cols = np.asarray(cols, dtype=int)
        vals = np.broadcast_to(np.asarray(vals, dtype=float), cols.shape)
        self.rows.append(np.full(len(cols), len(self.lower)))
        self.cols.append(cols)
        self.vals.append(vals)
        self.lower.append(lower)
        self.upper.append(upper)

    def solve(
        self, objective: np.ndarray, time_limit: float | None, mip_gap: float
    ) -> Any:
        """Minimizes the objective (scaled to a largest coefficient of 100)
        with HiGHS, returning the result (the objective and bound in the
        units of the objective)."""
        # pylint: disable-next=import-outside-toplevel
        from scipy.optimize import Bounds, LinearConstraint, OptimizeResult, milp
        from scipy.sparse import coo_array  # pylint: disable=import-outside-toplevel

        if self.size == 0:
            # (no variables, as without stations, which HiGHS does not solve:
            # every row is zero)
            feasible = all(low <= 0 for low in self.lower) and all(
                high >= 0 for high in self.upper
            )
            return OptimizeResult(
                x=np.zeros(0) if feasible else None,
                fun=0.0 if feasible else None,
                mip_dual_bound=0.0 if feasible else None,
                status=0 if feasible else 2,
                message="there are no stations or contacts",
            )
        scale = np.abs(objective).max() / 100 if np.any(objective) else 1.0
        options: dict[str, Any] = {"mip_rel_gap": mip_gap}
        if time_limit is not None:
            options["time_limit"] = time_limit
        constraints = []
        if self.lower:
            matrix = coo_array(
                (
                    np.concatenate(self.vals),
                    (np.concatenate(self.rows), np.concatenate(self.cols)),
                ),
                shape=(len(self.lower), self.size),
            ).tocsr()
            constraints = [LinearConstraint(matrix, self.lower, self.upper)]
        result = milp(
            objective / scale,
            constraints=constraints,
            integrality=np.ones(self.size),
            bounds=Bounds(0, 1),
            options=options,
        )
        if result.x is not None:
            result.fun *= scale
            result.mip_dual_bound *= scale
        return result


@dataclass
class _Candidates:  # pylint: disable=too-many-instance-attributes
    """The candidate stations, their providers, and their contacts during the
    period (see `select_ground_stations`), in seconds from its start, clipped
    to it, with the durations of the contacts before they were clipped."""

    names: list[str]
    satellites: np.ndarray
    providers: list[Any] | None
    provider_of: np.ndarray | None
    frame: pd.DataFrame
    station: np.ndarray
    starts: np.ndarray
    ends: np.ndarray
    duration: float
    lengths: np.ndarray

    def share(self) -> np.ndarray:
        """Gets the share of each contact within the period (1 for a
        contact without duration)."""
        clipped = self.ends - self.starts
        return np.divide(
            clipped,
            self.lengths,
            out=np.ones_like(clipped),
            where=self.lengths > 0,
        )


def _get_candidates(
    contacts: pd.DataFrame,
    start: datetime,
    end: datetime,
    stations: Sequence[str] | Mapping[str, Any] | None,
) -> _Candidates:
    """Gets the candidate stations and their contacts in the period."""
    missing = [
        column
        for column in ["satellite", "ground_station", "start", "end"]
        if column not in contacts.columns
    ]
    if missing:
        raise ValueError(f"the contacts have no columns {missing}")
    begin, stop = to_utc_timestamp(start), to_utc_timestamp(end)
    duration = (stop - begin).total_seconds()
    if duration <= 0:
        raise ValueError("the period must end after its start")
    if stations is None:
        stations = list(pd.unique(contacts["ground_station"]))
    if isinstance(stations, str):
        raise TypeError("expected a sequence or mapping of stations")
    names = list(stations)
    if len(set(names)) != len(names):
        raise ValueError("the candidate stations must be distinct")
    providers, provider_of = None, None
    if isinstance(stations, Mapping):
        providers = list(pd.unique(np.asarray(list(stations.values()), dtype=object)))
        provider_of = pd.Index(providers).get_indexer(list(stations.values()))
    # the contacts of the candidates during the period, clipped to it
    times = [
        (pd.to_datetime(contacts[column], utc=True) - begin)
        .dt.total_seconds()
        .to_numpy(dtype=float)
        for column in ["start", "end"]
    ]
    inside = (
        contacts["ground_station"].isin(names).to_numpy()
        & (times[1] > 0)
        & (times[0] < duration)
    )
    frame = contacts[inside]
    return _Candidates(
        names,
        pd.unique(contacts["satellite"].to_numpy()),
        providers,
        provider_of,
        frame,
        pd.Index(names).get_indexer(frame["ground_station"]),
        np.maximum(times[0][inside], 0.0),
        np.minimum(times[1][inside], duration),
        duration,
        times[1][inside] - times[0][inside],
    )


def _chain(
    starts: np.ndarray, ends: np.ndarray, duration: float, turnaround: float
) -> tuple[float, list[int]]:
    """
    Gets the least maximum gap of a satellite's chain of contacts that do not
    overlap (from the start of the period to its first contact, between
    them, and from its last to the end), by dynamic programming, and the
    contacts of the chain (indices of those given, in order).
    """
    if len(starts) == 0:
        return duration, []
    order = np.argsort(starts, kind="stable")
    starts, ends = starts[order], ends[order]
    reach = np.empty(len(order))
    previous = np.full(len(order), -1)
    for j, start in enumerate(starts):
        before = np.flatnonzero(ends[:j] + turnaround <= start)
        reach[j] = start
        if len(before):
            gaps = np.maximum(reach[before], start - ends[before])
            best = int(np.argmin(gaps))
            if gaps[best] < reach[j]:
                reach[j], previous[j] = gaps[best], before[best]
    total = np.maximum(reach, duration - ends)
    last = int(np.argmin(total))
    chain = []
    while last >= 0:
        chain.append(int(order[last]))
        last = previous[last]
    return float(min(total.min(), duration)), chain[::-1]


def _chains(
    candidates: _Candidates, chosen: np.ndarray, turnaround: float
) -> tuple[float, list[int]]:
    """Gets the maximum of the satellites' least maximum gaps at the chosen
    stations (indices of candidates), and the contacts of their chains
    (positions in the candidates' contacts)."""
    selected = np.isin(candidates.station, chosen)
    satellites = candidates.frame["satellite"].to_numpy()
    worst, kept = 0.0, []
    for name in candidates.satellites:
        mine = np.flatnonzero(selected & (satellites == name))
        gap, chain = _chain(
            candidates.starts[mine],
            candidates.ends[mine],
            candidates.duration,
            turnaround,
        )
        worst = max(worst, gap)
        kept.extend(mine[chain])
    return worst, kept


def _covers(candidates: _Candidates, gap: float) -> list[frozenset[int]]:
    """
    Gets the sets of stations of which one must be selected for every
    satellite to have no gap longer than `gap`: for each satellite, those
    with a contact during the `gap` after the start of the period and after
    the end of each of its contacts (without supersets of others). A
    satellite without contacts has the period as its gap at any stations,
    and needs none.
    """
    covers = set()
    satellites = candidates.frame["satellite"].to_numpy()
    for name in candidates.satellites:
        mine = satellites == name
        if not mine.any():
            continue
        starts, ends = candidates.starts[mine], candidates.ends[mine]
        stations = candidates.station[mine]
        for moment in np.concatenate([[0.0], ends[ends + gap < candidates.duration]]):
            covers.add(
                frozenset(stations[(starts < moment + gap) & (ends > moment)].tolist())
            )
    kept: list[frozenset[int]] = []
    for cover in sorted(covers, key=len):
        if not any(other <= cover for other in kept):
            kept.append(cover)
    return kept


def _cover_program(
    candidates: _Candidates,
    covers: list[frozenset[int]],
    cuts: list[frozenset[int]],
    max_stations: int | None,
    max_providers: int | None,
) -> _Program:
    """
    Gets the program of the stations that cover the gaps (see `_covers`),
    without the sets cut (a station outside each must be selected), of at
    most the stations (exactly, without providers: more never lengthen a
    gap) and providers (every station of each, without a limit of
    stations).
    """
    count = len(candidates.names)
    groups = 0 if max_providers is None else len(candidates.providers)
    program = _Program(groups + count)
    for cover in covers:
        program.add(groups + np.array(sorted(cover)), lower=1)
    for cut in cuts:
        program.add(groups + np.setdiff1d(np.arange(count), list(cut)), lower=1)
    if max_providers is not None:
        for index, provider in enumerate(candidates.provider_of):
            every = 0 if max_stations is None else -np.inf
            program.add([groups + index, provider], [1, -1], every, 0)
        program.add(np.arange(groups), upper=max_providers)
    if max_stations is not None:
        needed = min(max_stations, count)
        exact = -np.inf if max_providers is not None else needed
        program.add(groups + np.arange(count), lower=exact, upper=needed)
    return program


def _select_gap(  # pylint: disable=too-many-branches
    candidates: _Candidates,
    limits: tuple[int | None, int | None],
    *,
    turnaround: float,
    tolerance: float,
    time_limit: float | None,
) -> tuple[np.ndarray, float, float, bool]:
    """
    Gets the stations of the least maximum gap (Kim et al.'s eq. 3), of at
    most the limits of stations and providers, by bisection on the gap,
    whose feasibility is a set cover of the stations (the longest time
    without any contact), with cuts of the sets whose chains of contacts
    that do not overlap have a longer gap (which exclude their subsets as
    well, as fewer stations never shorten a gap): the chosen stations, the
    gap, its lower bound, and whether it is optimal (within the tolerance).
    """
    everything = np.arange(len(candidates.names))
    lower, _ = _chains(candidates, everything, turnaround)
    if limits == (None, None):
        return everything, lower, lower, True
    groups = 0 if limits[1] is None else len(candidates.providers)
    upper, best, cuts = candidates.duration, None, {}
    started = time.perf_counter()

    def remaining() -> float | None:
        """The time left to solve (seconds), or `None` without a limit."""
        if time_limit is None:
            return None
        return time_limit - (time.perf_counter() - started)

    def stop(reason: str) -> None:
        """Stops at the time limit, which needs a selection found."""
        if best is None:
            raise RuntimeError(f"no stations were found by the time limit: {reason}")

    timed_out = False
    while not timed_out and (best is None or upper - lower > tolerance):
        left = remaining()
        if best is not None and left is not None and left <= 0:
            break  # (at the time limit, between the solves of gaps)
        gap = upper if best is None else (upper + lower) / 2
        covers = _covers(candidates, gap)
        chosen = None
        while all(len(cover) for cover in covers):
            left = remaining()
            if left is not None and left <= 0:
                stop("the limit passed")
                timed_out = True
                break
            program = _cover_program(
                candidates, covers, [c for c, v in cuts.items() if v > gap], *limits
            )
            result = program.solve(np.zeros(program.size), left, 1e-4)
            if result.status == 2:  # (infeasible)
                chosen = None
                break
            if result.x is None:
                if result.status == 1:  # (the time limit)
                    stop(result.message)
                    timed_out = True
                    break
                raise RuntimeError(f"no stations were found: {result.message}")
            chosen = np.flatnonzero(result.x[groups:] > 0.5)
            value, _ = _chains(candidates, chosen, turnaround)
            if value <= gap:
                break
            cuts[frozenset(chosen.tolist())] = value
            chosen = None
        if timed_out:
            break
        if chosen is not None:
            best, upper = chosen, value
        elif best is None:
            raise RuntimeError("no stations give every satellite a contact")
        else:
            lower = gap
    return best, upper, lower, upper - lower <= tolerance


def _get_prices(
    candidates: _Candidates,
    prices: GroundServicePrices | Mapping[Any, GroundServicePrices],
) -> pd.DataFrame:
    """Gets the prices of each candidate station, in order."""
    stations = (
        dict(
            zip(
                candidates.names,
                [candidates.providers[p] for p in candidates.provider_of],
            )
        )
        if candidates.providers is not None
        else candidates.names
    )
    return _get_station_prices(stations, prices).reset_index(drop=True)


def _select_program(  # pylint: disable=too-many-arguments,too-many-locals,too-many-statements,too-many-branches
    candidates: _Candidates,
    objective: str,
    values: np.ndarray,
    *,
    max_stations: int | None,
    max_providers: int | None,
    antennas: int | Mapping[str, int] | None,
    turnaround: float,
    table: pd.DataFrame | None,
    max_cost_per_month: float | None,
    min_value_per_day: float | None,
    years: float,
    time_limit: float | None,
    mip_gap: float,
) -> tuple[np.ndarray, np.ndarray, float, float, bool]:
    """
    Gets the stations and contacts of the most value or the least cost (Eddy
    et al.'s Appendices C and D, Kim et al.'s eq. 2): the chosen stations and
    contacts (positions), the objective, its bound, and whether it is
    optimal (within the tolerance).
    """
    frame = candidates.frame
    count, contacts = len(candidates.names), len(frame)
    # the providers of the stations (one, of stations without providers, as
    # `price_ground_services` groups them), whose integration is a cost
    provider_of = candidates.provider_of
    if provider_of is None:
        provider_of = np.zeros(count, dtype=int)
    with_providers = max_providers is not None or (
        table is not None and bool(table["integration"].any())
    )
    groups = 0
    if with_providers:
        groups = 1 if candidates.providers is None else len(candidates.providers)
    pairs = pd.MultiIndex.from_arrays(
        [frame["satellite"].to_numpy(), candidates.station]
    )
    licensed = table is not None and bool(table["license"].any())
    unique_pairs = pairs.unique() if licensed else pairs[:0]
    xs, cs, vs = groups, groups + count, groups + count + contacts
    program = _Program(vs + len(unique_pairs))
    if with_providers:
        for index, provider in enumerate(provider_of):
            program.add([xs + index, provider], [1, -1], upper=0)
        if max_providers is not None:
            program.add(np.arange(groups), upper=max_providers)
    if max_stations is not None:
        program.add(xs + np.arange(count), upper=max_stations)
    pair_of = unique_pairs.get_indexer(pairs) if licensed else None
    for k in range(contacts):  # each contact needs its station (and license)
        program.add([cs + k, xs + candidates.station[k]], [1, -1], upper=0)
        if licensed:
            program.add([cs + k, vs + pair_of[k]], [1, -1], upper=0)
    ends = candidates.ends + turnaround
    satellites = frame["satellite"].to_numpy()
    for name in pd.unique(satellites):
        for clique in get_cliques(
            candidates.starts, ends, np.flatnonzero(satellites == name)
        ):
            if len(clique) > 1:
                program.add(cs + clique, upper=1)
    if antennas is not None:
        for index, name in enumerate(candidates.names):
            limit = antennas.get(name) if isinstance(antennas, Mapping) else antennas
            if limit is None:
                continue
            members = np.flatnonzero(candidates.station == index)
            for clique in get_cliques(candidates.starts, ends, members):
                if len(clique) > limit:
                    program.add(cs + clique, upper=limit)
    # the prices of the contacts in the period, and the costs of the program
    period_years = candidates.duration / JULIAN_YEAR_S
    usage = np.zeros(contacts)
    cost = np.zeros(program.size)
    if table is not None:
        minutes = (candidates.ends - candidates.starts) / 60
        price = table.iloc[candidates.station]
        usage = (
            price["per_minute"].to_numpy()
            * np.maximum(minutes, price["minimum_minutes"].to_numpy())
            + price["per_pass"].to_numpy()
        )
        if with_providers:
            cost[:groups] = (
                table.groupby(provider_of)["integration"]
                .max()
                .reindex(range(groups), fill_value=0.0)
                .to_numpy()
            )
        cost[xs:cs] = (
            table["setup"].to_numpy() + years * 12 * table["per_month"].to_numpy()
        )
        cost[cs:vs] = usage * years / period_years
        if licensed:
            cost[vs:] = table["license"].to_numpy()[unique_pairs.get_level_values(1)]
    if max_cost_per_month is not None:
        months = period_years * 12
        row = np.concatenate([table["per_month"].to_numpy(), usage / months])
        scale = max_cost_per_month if max_cost_per_month > 0 else 1.0
        program.add(np.r_[xs:cs, cs:vs], row / scale, upper=max_cost_per_month / scale)
    if min_value_per_day is not None and min_value_per_day > 0:
        # the starts of the windows of a day, hourly, and the last day's
        last = candidates.duration - 86400
        moments = np.append(np.arange(0.0, last, 3600.0), last)
        for name in candidates.satellites:
            mine = np.flatnonzero(satellites == name)
            for moment in moments:
                inside = mine[
                    (candidates.starts[mine] <= moment + 86400)
                    & (candidates.ends[mine] >= moment)
                ]
                scale = min_value_per_day
                program.add(cs + inside, values[inside] / scale, lower=1.0)
                # (valid covers: a contact needs its station, license, provider)
                program.add(xs + np.unique(candidates.station[inside]), lower=1)
                if licensed:
                    program.add(vs + np.unique(pair_of[inside]), lower=1)
                if with_providers:
                    program.add(
                        np.unique(provider_of[candidates.station[inside]]), lower=1
                    )
    if objective == "value":
        goal = np.zeros(program.size)
        goal[cs:vs] = -values
    else:
        goal = cost
    result = program.solve(goal, time_limit, mip_gap)
    if result.x is None:
        raise RuntimeError(f"no stations were found: {result.message}")
    x = result.x > 0.5
    # the stations (and providers and licenses) of the scheduled contacts: the
    # others add no value (a solver may select them at will) but may add costs,
    # and every constraint holds without them
    # (those of no value as well: every constraint holds without them)
    scheduled = np.flatnonzero(x[cs:vs])
    scheduled = scheduled[values[scheduled] > 0]
    used = np.unique(candidates.station[scheduled])
    x[xs:cs] = False
    x[xs + used] = True
    if with_providers:
        x[:groups] = False
        x[np.unique(provider_of[used])] = True
    if licensed:
        x[vs:] = False
        x[vs + np.unique(pair_of[scheduled])] = True
    sign = -1.0 if objective == "value" else 1.0
    return (
        used,
        scheduled,
        sign * result.fun if objective == "value" else float(cost @ x),
        sign * result.mip_dual_bound,
        result.status == 0,
    )


def _check_options(objective: str, options: Mapping[str, Any]) -> None:
    """Checks the options of a selection fit its objective (see
    `select_ground_stations`)."""
    if objective not in ("value", "gap", "cost"):
        raise ValueError(
            f"objective must be 'value', 'gap', or 'cost', not {objective!r}"
        )
    if options["prices"] is None and (
        objective == "cost" or options["max_cost_per_month"] is not None
    ):
        raise ValueError("the cost and the cap of monthly costs need prices")
    if objective == "cost" and not (options["min_value_per_day"] or 0) > 0:
        raise ValueError(
            "the least cost needs a daily value (without one, no stations cost least)"
        )
    unfit = ["antennas", "prices", "max_cost_per_month", "min_value_per_day"]
    if objective == "gap" and any(options[name] is not None for name in unfit):
        raise ValueError(
            "the least maximum gap takes no antennas, prices, caps, or daily values"
        )
    if options["turnaround"] < timedelta(0):
        raise ValueError("the turnaround must not be negative")
    for name in ["max_stations", "max_providers"]:
        if options[name] is not None and options[name] < 1:
            raise ValueError(f"{name} must be at least 1")
    if options["max_providers"] is not None and not isinstance(
        options["stations"], Mapping
    ):
        raise ValueError("a limit of providers needs the provider of each station")
    antennas = options["antennas"]
    counts = (
        []
        if antennas is None
        else antennas.values() if isinstance(antennas, Mapping) else [antennas]
    )
    if any(
        isinstance(count, bool) or int(count) != count or count < 0 for count in counts
    ):
        raise ValueError("the antennas of a station must be a non-negative integer")
    if options["time_limit"] is not None and options["time_limit"] <= 0:
        raise ValueError("the time limit must be positive")
    if options["gap_tolerance"] <= timedelta(0):
        raise ValueError("the tolerance of the gap must be positive")
    if options["years"] < 0:
        raise ValueError("the years of the costs must not be negative")


def select_ground_stations(  # pylint: disable=too-many-arguments,too-many-locals
    contacts: pd.DataFrame,
    start: datetime,
    end: datetime,
    *,
    objective: Literal["value", "gap", "cost"] = "value",
    stations: Sequence[str] | Mapping[str, Any] | None = None,
    max_stations: int | None = None,
    max_providers: int | None = None,
    value: str | None = None,
    antennas: int | Mapping[str, int] | None = None,
    turnaround: timedelta = timedelta(0),
    prices: GroundServicePrices | Mapping[Any, GroundServicePrices] | None = None,
    max_cost_per_month: float | None = None,
    min_value_per_day: float | None = None,
    years: float = 1.0,
    time_limit: float | None = None,
    mip_gap: float = 1e-4,
    gap_tolerance: timedelta = timedelta(seconds=1),
) -> StationSelection:
    """
    Selects ground stations (and their providers) for the contacts of
    satellites in a period (such as of `tatc.analysis.collect_downlinks`
    with candidate stations, of a surrogate window scaled to a mission), by
    integer programs solved exactly (to the tolerances) with HiGHS through
    `scipy.optimize.milp`:

    * `"value"`: the most value (such as data, or minutes) of the contacts
      scheduled at the selected stations (see
      `tatc.analysis.schedule_contacts`), as Kim et al.'s maximum data (eq.
      2) and Eddy et al.'s (Appendix D, with a cap on monthly costs).
    * `"gap"`: the least maximum gap of every satellite: from the start of
      the period to its first contact, between contacts of a chain that do
      not overlap, and from its last to the end, as Kim et al.'s eq. 3. It
      is found by bisection on the gap (to `gap_tolerance`), whose
      feasibility is a set cover of the stations, with cuts of sets whose
      chains have a longer gap.
    * `"cost"`: the least cost of the services (see `GroundServicePrices`:
      providers' integration, and stations' setup, licenses, monthly fees,
      and contacts over `years`), as Eddy et al.'s (Appendix C, with value
      each day, which it needs). Stations without providers share one
      integration, as `price_ground_services` prices them.

    The programs schedule a satellite's contacts one at a time, each
    station's at most its antennas at a time (if limited), and each contact
    at a selected station (of a selected provider, with a license of its
    satellite at the station, with prices of licenses). They write the
    contacts that may not overlap as cliques of the interval graph (those in
    progress at each start), which is equivalent to pairwise exclusions and
    tighter. With `"value"` and `"cost"`, the stations selected are those of
    the contacts scheduled (with their providers and licenses): others add
    no value, and a solver may select them at will.

    The contacts are those during the period, clipped to it: a contact that
    crosses an edge of the period counts for its part within it (minutes,
    and a value in proportion), as `price_ground_services` prices it.

    Args:
        contacts (pandas.DataFrame): The contacts: the `satellite`,
            `ground_station`, `start`, and `end` of each (such as those
            longer than a least duration), and the column of its value
            (finite). Every satellite of the contacts counts, also one without
            contacts at the candidates (whose gap is the period, at any
            stations, and whose daily value is not met).
        start (datetime.datetime): The start of the period of the contacts.
        end (datetime.datetime): The end of the period of the contacts.
        objective (str): `"value"`, `"gap"`, or `"cost"`.
        stations (Sequence[str] | Mapping[str, Any] | None): The candidate
            stations, or the provider of each by name, or `None` for those
            of the contacts (without providers).
        max_stations (int | None): The most stations selected, or `None`
            for any number. With `"gap"`, exactly this many (more stations
            never lengthen a gap).
        max_providers (int | None): The most providers selected (with
            providers), or `None` for any number. With `"gap"` without
            `max_stations`, every station of exactly this many.
        value (str | None): The column of the value of each contact (such as
            its data), or `None` for its minutes.
        antennas (int | Mapping[str, int] | None): The antennas of every
            station, or of each station by name (others without limits), or
            `None` for stations without limits (not with `"gap"`).
        turnaround (datetime.timedelta): The least time between the contacts
            of a satellite, and between those of an antenna.
        prices (GroundServicePrices | Mapping | None): The prices of every
            station, or of each provider (or station) by name (see
            `price_ground_services`), for the cost and the cap of monthly
            costs.
        max_cost_per_month (float | None): The cap on the monthly costs: the
            stations' fees and the contacts of the period priced a month.
        min_value_per_day (float | None): The least value of each
            satellite's contacts in every day of the period (windows of a
            day stepped hourly, and the last day of the period, of the
            contacts during each), which must last at least a day: positive
            with `"cost"`.
        years (float): The years of the costs (of the fees and contacts,
            scaled from the period), with those paid once (not negative).
        time_limit (float | None): The limit of the time to solve
            (seconds), or `None` without limit: the best selection found is
            returned, not optimal.
        mip_gap (float): The relative tolerance of the optimum (of
            `"value"` and `"cost"`).
        gap_tolerance (datetime.timedelta): The tolerance of the least
            maximum gap (positive).

    Returns:
        StationSelection: the stations (none without contacts), their
            providers, the contacts scheduled, the objective and its bound,
            and (with prices) the costs of the services

    Raises:
        ValueError: if the contacts lack a column, the period is empty (or
            shorter than a day, with daily values), a value is not finite, a
            station's antennas are not a non-negative integer, the time
            limit or the tolerance of the gap is not positive, the years are
            negative, or the options do not fit the objective (such as
            `"cost"` without prices or a daily value).
        RuntimeError: if no stations are found (such as by the time
            limit).
    """
    _check_options(
        objective,
        {
            "stations": stations,
            "max_stations": max_stations,
            "max_providers": max_providers,
            "antennas": antennas,
            "turnaround": turnaround,
            "prices": prices,
            "max_cost_per_month": max_cost_per_month,
            "min_value_per_day": min_value_per_day,
            "time_limit": time_limit,
            "gap_tolerance": gap_tolerance,
            "years": years,
        },
    )
    candidates = _get_candidates(contacts, start, end, stations)
    if min_value_per_day is not None and candidates.duration < 86400:
        raise ValueError("daily values need a period of at least a day")
    frame = candidates.frame
    if value is None:
        values = (candidates.ends - candidates.starts) / 60
    else:
        values = get_contact_values(frame, value) * candidates.share()
    table = None if prices is None else _get_prices(candidates, prices)
    started = time.perf_counter()
    if objective == "gap":
        chosen, gap, lower, optimal = _select_gap(
            candidates,
            (max_stations, max_providers),
            turnaround=turnaround.total_seconds(),
            tolerance=gap_tolerance.total_seconds(),
            time_limit=time_limit,
        )
        _, kept = _chains(candidates, chosen, turnaround.total_seconds())
        scheduled = np.array(sorted(kept), dtype=int)
        result: tuple[Any, Any, bool] = (
            pd.Timedelta(seconds=gap),
            pd.Timedelta(seconds=lower),
            optimal,
        )
    else:
        chosen, scheduled, goal, bound, optimal = _select_program(
            candidates,
            objective,
            values,
            max_stations=max_stations,
            max_providers=max_providers,
            antennas=antennas,
            turnaround=turnaround.total_seconds(),
            table=table,
            max_cost_per_month=max_cost_per_month,
            min_value_per_day=min_value_per_day,
            years=years,
            time_limit=time_limit,
            mip_gap=mip_gap,
        )
        if objective == "value":
            goal = float(values[scheduled].sum())
        result = (goal, bound, optimal)
    seconds = time.perf_counter() - started
    names = [candidates.names[index] for index in chosen]
    providers = None
    if candidates.providers is not None:
        used = sorted(set(candidates.provider_of[chosen].tolist()))
        providers = [candidates.providers[index] for index in used]
    order = np.argsort(candidates.starts[scheduled], kind="stable")
    selected = frame.iloc[scheduled[order]]
    costs = None
    if prices is not None:
        leased = (
            {name: stations[name] for name in names}
            if isinstance(stations, Mapping)
            else names
        )
        costs = price_ground_services(selected, start, end, leased, prices)
    return StationSelection(
        names, providers, selected, result[0], result[1], result[2], seconds, costs
    )
