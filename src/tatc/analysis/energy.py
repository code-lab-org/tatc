"""
Balance of the electrical energy of satellites as they carry out a plan:
the loads of their imaging, slews, and links, and the charge of the batteries
that power them in eclipse.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from typing import TypeVar

import numpy as np
import numpy.typing as npt
import pandas as pd

from .._core.time import (
    check_aware,
    check_time_window,
    to_time_from_offsets,
    to_utc_timestamp,
)
from ..constants import de421
from ..schemas import PowerLoads, PowerSupply, Satellite
from ._inputs import check_instrument_names, check_satellites

_Option = TypeVar("_Option", PowerLoads, PowerSupply)

_BISECTIONS = 12
"""The bisections by which to find each entry to and exit from eclipse within
a cell (to 1/4096 of it)."""

_LONGEST_CELL = 60.0
"""The longest cell (seconds) over which to balance energy, into which longer
steps are divided: much shorter than an eclipse."""


@dataclass(frozen=True)
class EnergyBalance:
    """
    The balance of the energy of satellites (see `compute_energy_balance`).

    Attributes:
        states (pandas.DataFrame): The state of each satellite over each step
            of time: `satellite`, the `time` of its end, the mean `load`
            (watts), the fraction `sunlit`, and at its end, the `charge` of
            the battery (as a fraction of its capacity) and the cumulative
            `unmet_energy` (watt-hours).
        activities (pandas.DataFrame): For each satellite and activity
            (`idle`, `imaging`, `slewing`, and `transmitting`): its `duration`
            (totaled over the instruments or links at once; of links, the time
            that they send, if known) and `energy` (watt-hours).
        summary (pandas.DataFrame): For each satellite: its `mean_load` and
            `peak_load` (watts, the most over a step), `energy` (watt-hours),
            `sunlit_fraction`, the least charge of its battery and its final
            charge (`min_charge` and `final_charge`),
            the time its battery is discharged below its allowed depth, or is
            empty and does not power its loads (`time_below`) and when it
            first is (`first_below`, missing if never), the `unmet_energy`
            (watt-hours) that its loads need once the battery is empty, and
            whether its supply is `sufficient` (never either).
    """

    states: pd.DataFrame
    activities: pd.DataFrame
    summary: pd.DataFrame


def _get_option(
    options: _Option | Mapping[str, _Option], satellite: Satellite, label: str
) -> _Option:
    """
    Gets the option of a satellite, of one for all satellites or a mapping of
    satellites (by name).
    """
    if not isinstance(options, Mapping):
        return options
    if satellite.name not in options:
        raise ValueError(f"no {label} of satellite {satellite.name!r}")
    return options[satellite.name]


def _check_names(
    names: set[str], options: object, frames: Mapping[str, pd.DataFrame | None]
) -> None:
    """
    Checks that options, observations, and links are of the satellites, so
    that none is silently left out of the balance (but for those that name no
    satellite, as of platforms of other kinds).
    """
    given = {
        label: set(frame["satellite"].dropna())
        for label, frame in frames.items()
        if frame is not None and len(frame)
    }
    if isinstance(options, Mapping):
        given["a supply or loads"] = set(options)
    for label, found in given.items():
        if found - names:
            unknown = sorted(str(name) for name in found - names)[:5]
            raise ValueError(f"{label} of unknown satellites: {unknown}")


def _select(frame: pd.DataFrame | None, name: str) -> pd.DataFrame:
    """
    Selects the observations or links of a satellite, without those that have
    no start or end (missing).
    """
    if frame is None:
        return pd.DataFrame()
    rows = frame[frame["satellite"] == name]
    if len(rows) == 0:
        return rows
    return rows[rows["start"].notna() & rows["end"].notna()]


def _get_seconds(times: pd.Series, origin: pd.Timestamp) -> npt.NDArray:
    """Gets times as seconds from an origin."""
    return (
        (pd.to_datetime(times, utc=True) - origin)
        .dt.total_seconds()
        .to_numpy(dtype=float)
    )


def _get_durations(
    starts: npt.NDArray,
    ends: npt.NDArray,
    edges: npt.NDArray,
    shares: npt.NDArray | float = 1.0,
) -> npt.NDArray:
    """
    Gets the total time (seconds) that periods take in each cell between
    edges, which counts periods at the same time each, or a share of the time
    of each.
    """
    starts, ends = (np.clip(x, edges[0], edges[-1]) for x in (starts, ends))
    ends = np.maximum(starts, ends)
    times = np.concatenate([starts, ends])
    signs = np.outer([1.0, -1.0], np.broadcast_to(shares, len(starts))).ravel()
    order = np.argsort(times, kind="stable")
    times, signs = times[order], signs[order]
    # the time taken by an edge: that since each start, less that since each end
    index = np.searchsorted(times, edges, side="right")
    counts = np.r_[0.0, np.cumsum(signs)][index]
    sums = np.r_[0.0, np.cumsum(signs * times)][index]
    return np.maximum(np.diff(counts * edges - sums), 0)


def _get_union_durations(
    starts: npt.NDArray, ends: npt.NDArray, edges: npt.NDArray
) -> npt.NDArray:
    """
    Gets the time (seconds) in each cell between edges that at least one
    period takes.
    """
    if len(starts) == 0:
        return np.zeros(len(edges) - 1)
    order = np.argsort(starts, kind="stable")
    starts, ends = starts[order], np.maximum.accumulate(ends[order])
    first = np.r_[True, starts[1:] > ends[:-1]]
    return _get_durations(starts[first], ends[np.r_[first[1:], True]], edges)


def _get_sunlit_fractions(
    satellite: Satellite, start: datetime, edges: npt.NDArray
) -> npt.NDArray:
    """
    Gets the fraction of each cell between edges (seconds from the start) in
    which a satellite is sunlit, by its state at each edge and a search for
    the time it changes between them.
    """

    def is_sunlit(seconds: npt.NDArray) -> npt.NDArray:
        track = satellite.get_track(to_time_from_offsets(start, seconds))
        return np.asarray(track.is_sunlit(de421), dtype=bool)

    lit = is_sunlit(edges)
    fractions = lit[:-1].astype(float)
    cells = np.flatnonzero(lit[1:] != lit[:-1])
    if len(cells):
        low, high = edges[cells], edges[cells + 1]
        for _ in range(_BISECTIONS):
            middle = (low + high) / 2
            same = is_sunlit(middle) == lit[cells]
            low, high = np.where(same, middle, low), np.where(same, high, middle)
        share = ((low + high) / 2 - edges[cells]) / np.diff(edges)[cells]
        fractions[cells] = np.where(lit[cells], share, 1 - share)
    return fractions


def _get_imaging(
    satellite: Satellite,
    observations: pd.DataFrame,
    load: float | None,
    origin: pd.Timestamp,
    edges: npt.NDArray,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Gets the time (seconds) and energy (joules) in each cell that the
    instruments of a satellite take to observe, once for observations at the
    same time by an instrument.
    """
    time, energy = np.zeros(len(edges) - 1), np.zeros(len(edges) - 1)
    if len(observations) == 0:
        return time, energy
    starts, ends = (_get_seconds(observations[c], origin) for c in ("start", "end"))
    powers = {
        instrument.name: instrument.resources.power
        for instrument in reversed(satellite.instruments)
        if instrument.resources is not None
    }
    only = satellite.instruments[0].name if len(satellite.instruments) == 1 else ""
    names = np.full(len(observations), only, dtype=object)
    if "instrument" in observations.columns:
        named = observations["instrument"].notna().to_numpy()
        names[named] = observations["instrument"].astype(object).to_numpy()[named]
    check_instrument_names(satellite, names)
    for name in dict.fromkeys(names):
        power = powers.get(name) if load is None else load
        if power is None:
            raise ValueError(
                f"the power of instrument {name!r} of satellite "
                f"{satellite.name!r} is not known: give the imaging load, or the "
                "power of its resources"
            )
        rows = names == name
        taken = _get_union_durations(starts[rows], ends[rows], edges)
        time += taken
        energy += taken * power
    return time, energy


def _get_slewing(
    observations: pd.DataFrame, origin: pd.Timestamp, edges: npt.NDArray
) -> npt.NDArray:
    """
    Gets the time (seconds) in each cell that a satellite takes to slew to
    its observations: the `slew_time` before the start of each, if given.
    """
    if len(observations) == 0 or "slew_time" not in observations.columns:
        return np.zeros(len(edges) - 1)
    slews = pd.to_timedelta(observations["slew_time"]).dt.total_seconds()
    starts = _get_seconds(observations["start"], origin)
    return _get_union_durations(
        starts - slews.fillna(0).to_numpy(dtype=float), starts, edges
    )


def _get_sending(
    links: pd.DataFrame, origin: pd.Timestamp, edges: npt.NDArray
) -> npt.NDArray:
    """
    Gets the time (seconds) in each cell that a satellite transmits over its
    links, each counted: the `transmit_time` of each, if given, evenly from
    its start to its end, or else all of that time.
    """
    if len(links) == 0:
        return np.zeros(len(edges) - 1)
    starts, ends = (_get_seconds(links[c], origin) for c in ("start", "end"))
    shares = np.ones(len(links))
    if "transmit_time" in links.columns:
        times = pd.to_timedelta(links["transmit_time"]).dt.total_seconds()
        given = times.notna().to_numpy() & (ends > starts)
        shares[given] = np.clip(
            times.to_numpy(dtype=float)[given] / (ends - starts)[given], 0, 1
        )
    return _get_durations(starts, ends, edges, shares)


def _simulate_charge(
    supply: PowerSupply,
    load: npt.NDArray,
    sunlit: npt.NDArray,
    lengths: npt.NDArray,
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Simulates the charge of a battery (watt-hours) at the end of each cell,
    and the energy (watt-hours) in each that its loads need and do not get,
    with a mean load (watts) and the fraction sunlit of each cell.
    """
    hours = lengths / 3600
    direct = supply.array_power * supply.daylight_efficiency
    # the arrays charge the battery with the power that the load does not take
    surplus = np.maximum(supply.array_power - load / supply.daylight_efficiency, 0)
    charging = surplus * supply.eclipse_efficiency / supply.discharge_efficiency
    # and the battery powers the load that the arrays do not
    drawn = np.maximum(load - direct, 0) * sunlit + load * (1 - sunlit)
    changes = (charging * sunlit - drawn / supply.discharge_efficiency) * hours
    charges, unmet = np.empty(len(load)), np.zeros(len(load))
    charge = supply.initial_charge * supply.battery_capacity
    for i, change in enumerate(changes.tolist()):
        charge += change
        if charge < 0:
            unmet[i] = -charge * supply.discharge_efficiency
            charge = 0.0
        charge = min(charge, supply.battery_capacity)
        charges[i] = charge
    return charges, unmet


def compute_energy_balance(
    satellites: Satellite | Sequence[Satellite],
    start: datetime,
    end: datetime,
    supply: PowerSupply | Mapping[str, PowerSupply],
    loads: PowerLoads | Mapping[str, PowerLoads],
    *,
    observations: pd.DataFrame | None = None,
    links: pd.DataFrame | None = None,
    step: timedelta = timedelta(seconds=30),
) -> EnergyBalance:
    """
    Computes the balance of the electrical energy of satellites as they carry
    out a plan: whether their solar arrays and batteries power their loads
    through each eclipse.

    The load of a satellite is its idle load, and those of its activities
    while they last: the instruments that observe, from the `start` to the
    `end` of each observation (once for observations at the same time by an
    instrument); its slews, for the `slew_time` before each observation, if
    given (as by `schedule_tasks`); and each link as it transmits, from the
    `start` to the `end` of the links that a data flow takes (the `schedule`
    of `compute_data_flow`), or of contacts, if all are used. A link with a
    `transmit_time` (as of a data flow) transmits for only that time, taken
    evenly from its start to its end. Observations and links without a start or
    end (missing) take no energy.

    While sunlit, the arrays power the load, at the efficiency of that path,
    and charge the battery with the rest of their power. The battery powers
    the load in eclipse, and the part of it beyond the power of the arrays
    in sunlight. The charge at the end of each `step` (in parts of at most a
    minute, so that a longer one does not miss an eclipse) follows from the
    mean load over it and the time in it that the satellite is sunlit. The power
    of the arrays in sunlight is constant: the turns of a satellite to its
    targets, which turn its arrays from the sun, do not change it.

    Compare the final charge with the initial, too: a plan that ends with
    less over whole orbits cannot be repeated without end, though its
    battery lasts through it.

    Args:
        satellites (Satellite | Sequence[Satellite]): The satellites.
        start (datetime.datetime): The start of the balance.
        end (datetime.datetime): The end of the balance.
        supply (PowerSupply | Mapping[str, PowerSupply]): The solar arrays and
            battery of the satellites, or of each (by name).
        loads (PowerLoads | Mapping[str, PowerLoads]): The loads of the
            satellites, or of each (by name).
        observations (pandas.DataFrame | None): The observations, such as
            those of `schedule_tasks` (`TaskingPlan.observations`), each with
            its `satellite`, `start`, and `end`, and optionally its
            `instrument` and `slew_time`, or `None` for none. Those of no
            satellite (missing, as of other platforms) are left out.
        links (pandas.DataFrame | None): The links or contacts, each with its
            `satellite`, `start`, and `end`, and optionally its
            `transmit_time`, or `None` for none.
        step (datetime.timedelta): The step of time of the states.

    Returns:
        EnergyBalance: The balance.

    Raises:
        ValueError: If the end does not follow the start or either has no time
            zone, the step is not positive, satellites have the same name, a
            supply, load, observation, or link is of an unknown satellite, a
            satellite has no supply or loads, the load of an instrument that
            observes or of a link is not known, or observations name one of
            several instruments of the same name.
    """
    check_aware("start", start)
    check_aware("end", end)
    # (the time between two in a time zone is otherwise that of its clocks,
    # which may change between them)
    start, end = start.astimezone(timezone.utc), end.astimezone(timezone.utc)
    check_time_window(start, end)
    if step <= timedelta(0):
        raise ValueError("the step must be positive")
    if end <= start:
        raise ValueError("the end must be after the start")
    members = check_satellites(satellites)
    names = {satellite.name for satellite in members}
    if len(names) < len(members):
        raise ValueError(
            "satellites must have different names, by which observations and "
            "links are of each"
        )
    frames = {"observations": observations, "links": links}
    _check_names(names, supply, frames)
    _check_names(names, loads, {})
    origin = to_utc_timestamp(start)
    duration = (end - start).total_seconds()
    # (cells by whole microseconds, as rounding could add one of no length)
    n_cells = -((start - end) // step)
    bounds = np.append(step.total_seconds() * np.arange(n_cells), duration)
    parts_per_step = max(1, int(np.ceil(step.total_seconds() / _LONGEST_CELL)))
    shares = np.arange(parts_per_step) / parts_per_step
    edges = np.append(
        (bounds[:-1, None] + np.diff(bounds)[:, None] * shares).ravel(), duration
    )
    lengths = np.diff(edges)

    def total(values: npt.NDArray) -> npt.NDArray:
        """Totals the values of cells over each step."""
        return values.reshape(-1, parts_per_step).sum(axis=1)

    states, activities, summary = [], [], []
    for satellite in members:
        source = _get_option(supply, satellite, "supply")
        load = _get_option(loads, satellite, "loads")
        observed, linked = (_select(frame, satellite.name) for frame in frames.values())
        if len(linked) and load.transmitting is None:
            raise ValueError(
                f"the transmitting load of satellite {satellite.name!r}, which "
                "has links, is not known: give it"
            )
        imaging = _get_imaging(satellite, observed, load.imaging, origin, edges)
        slewing = _get_slewing(observed, origin, edges)
        sending = _get_sending(linked, origin, edges)
        parts = {
            "idle": (lengths, lengths * load.idle),
            "imaging": imaging,
            "slewing": (slewing, slewing * load.slewing),
            "transmitting": (sending, sending * (load.transmitting or 0.0)),
        }
        energies = np.sum([energy for _, energy in parts.values()], axis=0)
        # (parts of a step of microseconds may have no length)
        power = np.divide(
            energies, lengths, out=np.zeros(len(lengths)), where=lengths > 0
        )
        sunlit = _get_sunlit_fractions(satellite, start, edges)
        charges, unmet = _simulate_charge(source, power, sunlit, lengths)
        charge = charges / source.battery_capacity
        # (beyond rounding), or empty with loads to power, as at any depth
        below = (charge < 1 - source.depth_of_discharge - 1e-9) | (
            unmet > 1e-9 * source.battery_capacity
        )
        times = origin + pd.to_timedelta(edges[1:], unit="s")
        mean_load = total(energies) / np.diff(bounds)
        # the cell at the end of each step
        last = slice(parts_per_step - 1, None, parts_per_step)
        states.append(
            pd.DataFrame(
                {
                    "satellite": pd.Series([satellite.name] * n_cells, dtype=object),
                    "time": pd.DatetimeIndex(times[last]).as_unit("ns"),
                    "load": mean_load,
                    "sunlit": total(sunlit * lengths) / np.diff(bounds),
                    "charge": charge[last],
                    "unmet_energy": np.cumsum(unmet)[last],
                }
            )
        )
        activities += [
            {
                "satellite": satellite.name,
                "activity": activity,
                "duration": pd.Timedelta(seconds=float(time.sum())),
                "energy": float(energy.sum()) / 3600,
            }
            for activity, (time, energy) in parts.items()
        ]
        summary.append(
            {
                "satellite": satellite.name,
                "mean_load": float(energies.sum()) / duration,
                "peak_load": float(mean_load.max()),
                "energy": float(energies.sum()) / 3600,
                "sunlit_fraction": float(np.average(sunlit, weights=lengths)),
                "min_charge": min(float(charge.min()), source.initial_charge),
                "final_charge": float(charge[-1]),
                "time_below": pd.Timedelta(seconds=float(lengths[below].sum())),
                "first_below": times[np.argmax(below)] if below.any() else pd.NaT,
                "unmet_energy": float(unmet.sum()),
                "sufficient": not bool(below.any()),
            }
        )
    totals = pd.DataFrame(summary)
    totals["first_below"] = pd.to_datetime(totals["first_below"], utc=True)
    return EnergyBalance(
        pd.concat(states, ignore_index=True), pd.DataFrame(activities), totals
    )
