"""
The batteries of satellites as they carry out a schedule of images (see
`tatc.analysis.tasking.schedule_tasks`): the times at which there is energy
for an image and its slews, by the model of
`tatc.analysis.compute_energy_balance`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timezone

import numpy as np
import numpy.typing as npt
import pandas as pd

from .._core.time import to_utc_timestamp
from ..schemas import PowerLoads, PowerSupply, Satellite
from ._tasking_storage import combine_downlinks, select_downlinks
from ._timelines import _Image
from .communications._observation_data import get_column
from .communications.link_sampling import _get_terminals
from .energy import _check_names, _find_sunlight, _get_option

_TOLERANCE = 1e-9
"""The tolerance of the energy discharged beyond that allowed, as a share of
it, for rounding."""


@dataclass(frozen=True)
class EnergyState:
    """
    The energy discharged from a battery (joules, below its full charge) with
    the images of a timeline, at times (seconds from the start of the period)
    between which it changes linearly while the battery is not full.

    Attributes:
        times (numpy.typing.NDArray): The times.
        drawn (numpy.typing.NDArray): The energy drawn by each, less that of
            charging, as if the battery could be more than full.
        spilled (numpy.typing.NDArray): The energy of charging by each that a
            full battery did not take.
        later (numpy.typing.NDArray): The most drawn at or after each.
    """

    times: npt.NDArray
    drawn: npt.NDArray
    spilled: npt.NDArray
    later: npt.NDArray

    @classmethod
    def of(cls, times: npt.NDArray, drawn: npt.NDArray) -> EnergyState:
        """Gets the state with an energy drawn by each time."""
        return cls(
            times,
            drawn,
            np.maximum(-np.minimum.accumulate(drawn), 0),
            np.maximum.accumulate(drawn[::-1])[::-1],
        )

    @property
    def discharged(self) -> npt.NDArray:
        """numpy.typing.NDArray: The energy discharged at each time."""
        return self.drawn + self.spilled

    def get_spilled(self, seconds: npt.ArrayLike) -> npt.NDArray:
        """Gets the energy of charging not taken by times."""
        index = np.searchsorted(self.times, seconds, side="right")
        drawn = np.interp(seconds, self.times, self.drawn)
        return np.maximum(self.spilled[np.maximum(index - 1, 0)], -drawn)

    def get_most_drawn(self, seconds: npt.NDArray) -> npt.NDArray:
        """Gets the most energy drawn at or after times."""
        index = np.searchsorted(self.times, seconds, side="right")
        drawn = np.interp(seconds, self.times, self.drawn)
        return np.maximum(drawn, np.append(self.later, -np.inf)[index])

    def get_most_discharged(
        self, begins: npt.NDArray, ends: npt.NDArray, added: npt.NDArray
    ) -> npt.NDArray:
        """
        Gets the most energy discharged from the beginnings of periods on, if
        more is drawn over each (or a bound just above it). Charging that a
        full battery does not take makes up for energy drawn before it, and
        not for that drawn after it: all that is added counts from the
        beginning, but makes up only from the end.
        """
        return self.get_most_drawn(begins) + self.get_spilled(ends) + added


@dataclass(frozen=True)
class EnergyLimit:
    """
    The limit of the battery of a satellite, whose arrays, idle load, and
    links charge and discharge it whatever its images.

    Attributes:
        allowed (float): The energy (joules) that may be discharged.
        times (numpy.typing.NDArray): The times (seconds from the start of the
            period) at which it enters or exits eclipse, or its links start or
            end, with the start and end of the period.
        drawn (numpy.typing.NDArray): The energy (joules) drawn by each time
            without images, less that of charging, from that discharged at
            the start.
        imaging (numpy.typing.NDArray): The energy that imaging adds, if at all
            times by each.
        slewing (numpy.typing.NDArray): The energy that slewing adds, if at all
            times by each.
        start (pandas.Timestamp): The start of the period.
    """

    allowed: float
    times: npt.NDArray
    drawn: npt.NDArray
    imaging: npt.NDArray
    slewing: npt.NDArray
    start: pd.Timestamp

    def get_state(
        self, timeline: Sequence[_Image], slews: Sequence[float]
    ) -> EnergyState:
        """
        Gets the state of the battery with the images of a timeline, and the
        time (seconds) of the slew to each.
        """
        if len(timeline) == 0:
            return EnergyState.of(self.times, self.drawn)
        starts, ends = (
            np.array([(t - self.start).total_seconds() for t in times])
            for times in zip(*((image.start, image.end) for image in timeline))
        )
        begins = starts - np.asarray(slews)
        times = np.unique(np.concatenate([self.times, begins, starts, ends]))
        times = times[(times >= 0) & (times <= self.times[-1])]
        drawn, imaging, slewing = (
            np.interp(times, self.times, values)
            for values in (self.drawn, self.imaging, self.slewing)
        )
        middles = (times[1:] + times[:-1]) / 2
        index = np.searchsorted(begins, middles, side="right") - 1
        is_active = (index >= 0) & (middles < ends[index])
        is_slewing = is_active & (middles < starts[index])
        added = np.where(
            is_slewing, np.diff(slewing), np.where(is_active, np.diff(imaging), 0.0)
        )
        return EnergyState.of(times, drawn + np.r_[0.0, np.cumsum(added)])

    def is_within(self, state: EnergyState) -> bool:
        """Gets whether a state never discharges more than is allowed."""
        return bool(state.discharged.max() <= self.allowed * (1 + _TOLERANCE))

    def can_power(
        self,
        state: EnergyState,
        seconds: npt.NDArray,
        dwell: float,
        slews: npt.NDArray,
        following: tuple[float, float, npt.NDArray] | None,
    ) -> npt.NDArray:
        """
        Gets whether the battery can power an image, besides those of a
        state, that starts at times, from the start of the slew to it to the
        end of the period.

        Args:
            state (EnergyState): The state.
            seconds (numpy.typing.NDArray): The times (seconds from the start
                of the period).
            dwell (float): The dwell time (seconds).
            slews (numpy.typing.NDArray): The time of the slew to the image at
                each time.
            following (tuple[float, float, numpy.typing.NDArray] | None): The
                start of the next image, the time of the slew to it without
                this one, and with this one at each time, or `None` for none.

        Returns:
            numpy.typing.NDArray: Whether it can, at each time.
        """

        def get_slewing(times: npt.ArrayLike) -> npt.NDArray:
            return np.interp(times, self.times, self.slewing)

        begins, ends = seconds - slews, seconds + dwell
        added = get_slewing(seconds) - get_slewing(begins)
        added += np.interp(ends, self.times, self.imaging)
        added -= np.interp(seconds, self.times, self.imaging)
        most = state.get_most_discharged(begins, ends, added)
        if following is not None:
            start, former, latter = following
            longer = get_slewing(start - former) - get_slewing(start - latter)
            # what is left of the energy of the image adds to that of a longer
            # slew to the next (a shorter one saves energy only later)
            left = state.get_spilled(start) - state.get_spilled(ends)
            later = state.get_most_discharged(
                start - latter,
                np.full(len(seconds), start),
                longer + np.maximum(added - left, 0),
            )
            most = np.where(longer > 0, np.maximum(most, later), most)
        return most <= self.allowed * (1 + _TOLERANCE)

    def get_busy_images(
        self, state: EnergyState, timeline: Sequence[_Image], span: tuple[int, int]
    ) -> list[_Image]:
        """
        Gets the images of a timeline whose energy the battery draws with that
        of one during a span (nanoseconds): those since it was last full
        before the span, to those before it is next full after it.
        """
        first, last = ((time - self.start.value) * 1e-9 for time in span)
        full = state.times[state.discharged <= _TOLERANCE * self.allowed]
        before, after = full[full <= first], full[full >= last]
        begin = before[-1] if len(before) else -np.inf
        end = after[0] if len(after) else np.inf
        return [
            image
            for image in timeline
            if begin <= (image.start - self.start).total_seconds() < end
        ]


def _get_battery_power(
    supply: PowerSupply, load: npt.NDArray, sunlit: npt.NDArray
) -> npt.NDArray:
    """
    Gets the power (watts) drawn from a battery by loads, negative as it
    charges, while sunlit or not (see `compute_energy_balance`).
    """
    direct = supply.array_power * supply.daylight_efficiency
    surplus = np.maximum(supply.array_power - load / supply.daylight_efficiency, 0)
    drawn = np.where(sunlit, np.maximum(load - direct, 0), load)
    return (
        drawn - np.where(sunlit, surplus * supply.eclipse_efficiency, 0)
    ) / supply.discharge_efficiency


def _name_transmitters(satellite: Satellite, downlinks: pd.DataFrame) -> pd.DataFrame:
    """
    Names the transmitters of the downlinks of a satellite that name none: one
    downlink by each of its transmitters for that link, since a data flow may
    send by all of them at once, even to one station (of several antennas).
    """
    names, indices, relays = (
        get_column(downlinks, column)
        for column in ("transmitter", "transmitter_index", "relay")
    )
    links = [terminal.link for terminal in _get_terminals(satellite)]
    # (one that is not known, for a satellite without any for the link)
    among = {
        link: [k for k, other in enumerate(links) if other == link] or [None]
        for link in ("downlink", "crosslink")
    }
    found = [
        (
            among["downlink" if relay is None else "crosslink"]
            if name is None and index is None
            else [index]
        )
        for name, index, relay in zip(names, indices, relays)
    ]
    return downlinks.assign(
        transmitter_index=pd.Series(found, index=downlinks.index, dtype=object)
    ).explode("transmitter_index", ignore_index=True)


def _get_energy_limit(
    satellite: Satellite,
    instrument_index: int,
    options: tuple[PowerSupply, PowerLoads],
    downlinks: pd.DataFrame | None,
    period: tuple[datetime, datetime],
) -> EnergyLimit:
    """
    Gets the limit of the battery of a satellite (see `get_energy_limits`).
    """
    supply, loads = options
    instrument = satellite.instruments[instrument_index]
    imaging = loads.imaging
    if imaging is None and instrument.resources is not None:
        imaging = instrument.resources.power
    if imaging is None:
        raise ValueError(
            f"the power of instrument {instrument.name!r} of satellite "
            f"{satellite.name!r} is not known: give the imaging load, or the "
            "power of its resources"
        )
    start = period[0].astimezone(timezone.utc)
    origin = to_utc_timestamp(start)
    duration = (to_utc_timestamp(period[1]) - origin).total_seconds()
    is_lit, turns = _find_sunlight(satellite, start, duration)
    links = np.zeros(1), np.zeros(0)
    if downlinks is not None:
        links = combine_downlinks(_name_transmitters(satellite, downlinks), period)
        if links[1].any() and loads.transmitting is None:
            raise ValueError(
                f"the transmitting load of satellite {satellite.name!r}, which "
                "has downlinks, is not known: give it"
            )
    times = np.unique(np.concatenate([[0.0, duration], turns, links[0]]))
    middles = (times[1:] + times[:-1]) / 2
    sunlit = (np.searchsorted(turns, middles) % 2 == 0) == is_lit
    sending = np.append(links[1], 0.0)[
        np.searchsorted(links[0], middles, side="right") - 1
    ]
    base = loads.idle + sending * (loads.transmitting or 0.0)

    def accumulate(load: npt.NDArray) -> npt.NDArray:
        power = _get_battery_power(supply, load, sunlit)
        return np.r_[0.0, np.cumsum(power * np.diff(times))]

    capacity = supply.battery_capacity * 3600
    drawn = accumulate(base)
    limit = EnergyLimit(
        allowed=supply.depth_of_discharge * capacity,
        times=times,
        drawn=(1 - supply.initial_charge) * capacity + drawn,
        imaging=accumulate(base + imaging) - drawn,
        slewing=accumulate(base + loads.slewing) - drawn,
        start=origin,
    )
    state = limit.get_state([], [])
    if not limit.is_within(state):
        below = np.argmax(state.discharged > limit.allowed * (1 + _TOLERANCE))
        time = (origin + pd.Timedelta(seconds=float(times[below]))).round("s")
        raise ValueError(
            f"the supply of satellite {satellite.name!r} does not power its idle "
            f"load and downlinks, without images: its battery is below its "
            f"allowed charge by {time}. It transmits throughout its downlinks, by "
            "all of its transmitters if they name none: give those that it needs, "
            "or a larger supply"
        )
    return limit


def get_energy_limits(
    imagers: Mapping[str, tuple[Satellite, int]],
    names: set[str],
    supply: PowerSupply | Mapping[str, PowerSupply],
    loads: PowerLoads | Mapping[str, PowerLoads],
    downlinks: pd.DataFrame | None,
    period: tuple[datetime, datetime],
) -> dict[str, EnergyLimit]:
    """
    Gets the limit of the battery of each satellite that images (by name).

    Args:
        imagers (Mapping[str, tuple[Satellite, int]]): Each satellite that
            images, and the index of its instrument that does.
        names (set[str]): The names of all satellites.
        supply (PowerSupply | Mapping[str, PowerSupply]): The supply of the
            satellites, or of each.
        loads (PowerLoads | Mapping[str, PowerLoads]): The loads of the
            satellites, or of each.
        downlinks (pandas.DataFrame | None): The downlinks, throughout which
            satellites transmit (see `schedule_tasks`).
        period (tuple[datetime.datetime, datetime.datetime]): The period.

    Returns:
        dict[str, EnergyLimit]: The limits.

    Raises:
        ValueError: If a satellite has no supply or loads, the load of its
            instrument or downlinks is not known, or its supply does not power
            it without images, or a supply or loads are of an unknown
            satellite.
    """
    _check_names(names, supply, {})
    _check_names(names, loads, {})
    selected = select_downlinks(downlinks, names)
    return {
        name: _get_energy_limit(
            satellite,
            index,
            (
                _get_option(supply, satellite, "supply"),
                _get_option(loads, satellite, "loads"),
            ),
            selected.get(name),
            period,
        )
        for name, (satellite, index) in imagers.items()
    }
