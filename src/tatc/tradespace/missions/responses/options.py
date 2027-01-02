"""
Comparisons of the ways in which a constellation may respond to events that are not
foreseen, such as earthquakes, fires, and floods: with the satellites it has, with
more of them in orbit beforehand, by maneuvers of its satellites to pass over the
place sooner, and by the launch of another on demand.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import heapq
import itertools
import math
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import datetime, timedelta
from typing import NamedTuple

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely import geometry as geo

from ...._core.time import shift_time
from ....analysis import collect_observations, compute_event_responses
from ....constants import EARTH_MEAN_RADIUS
from ....schemas import GeneralPerturbationsOrbit, GroundStation, Point, Satellite
from ....sizing import Flyover, LaunchPlan, get_mean_elements
from ....sizing._ground_passes import SolarLimits
from ....sizing.flyovers import search_flyovers
from ....sizing.launches import find_launches, select_inclinations
from ...executors import _count_processors, _get_executor
from ._views import View, get_views, release_orbit

_MARGIN_M = 10e3
"""The width (meters) by which the swath of a planned flyover is narrower than that of
the instrument (or wider, for a launch, whose flyovers are each confirmed), for the
differences of the plan from the propagated orbit."""

_MARGIN_SHARE = 0.2
"""The greatest share of the width of the swath to leave out as its margin."""

_MARGIN_SUN = 0.1
"""The elevation of the sun (degrees) by which a planned flyover is within the limits of
the instrument, for the same differences."""

_SUN_RATE = 15 / 3600
"""The most change of the elevation of the sun (degrees per second)."""

_SHARES = (1.0, 0.95, 0.7, 0.4, 0.1)
"""The shares of the width of a swath in which flyovers are planned, in turn: a narrower
one if the instrument does not observe as planned in one wider."""

_SLIGHT_SHADOW_MARGIN = 0.1
"""The margin (degrees) by which the sun has set or risen on a satellite that must be in
its shadow or light, first, and then `_SHADOW_MARGIN`, in each share of a swath."""

_SHADOW_MARGIN = 1.0
"""The margin for a launch, which may wait some minutes for it, and for a maneuver that
is not observed with less."""

_SHADOW_SPREAD_S = 10.0
"""The spread (seconds) of a view beyond which the margin may not be enough."""

_REPEAT = timedelta(hours=1)
"""The time between the liftoffs tried for a flyover that may be observed at one time of
the day and not at another, for reasons that are not planned for."""

_MATCH = timedelta(minutes=10)
"""The time around that of a planned flyover in which to confirm its observation."""

_SEARCH = timedelta(minutes=30)
"""The time around that of a planned flyover in which to look for its observation, for
all of its pass."""


@dataclass(frozen=True)
class ManeuverOnDemand:
    """
    Maneuvers of the satellites of a constellation to observe an event sooner: one
    satellite moves along its orbit to pass over the place of the event (see
    `tatc.sizing.find_flyovers`), if it observes it sooner than all would without.

    Of all satellites and flyovers, the soonest is chosen or, of those at most a
    `tolerance` later than it, that of the least delta-v (none, if the constellation
    observes the event by then).
    """

    delta_v: float
    """float: The most delta-v (meters per second) for each event."""
    notice: timedelta = timedelta(0)
    """datetime.timedelta: The time from the onset to when a satellite may maneuver,
    such as to learn of the event, decide, and command it."""
    tolerance: timedelta = timedelta(hours=1)
    """datetime.timedelta: The time by which an observation may be later than the
    soonest for the sake of less delta-v."""
    acceleration: float | None = None
    """float | None: The acceleration (meters per second squared) of continuous
    thrust, or `None` for impulses."""
    min_altitude: float = 300e3
    """float: The least altitude (meters) at which a satellite may drift."""

    def __post_init__(self) -> None:
        if self.delta_v < 0:
            raise ValueError("the delta-v must not be negative")
        for name in ("notice", "tolerance"):
            if getattr(self, name) < timedelta(0):
                raise ValueError(f"the {name} must not be negative")


@dataclass(frozen=True)
class LaunchOnDemand:
    """
    Launches of a satellite kept on the ground to observe an event (see
    `tatc.sizing.plan_launch`), if it observes it sooner than the satellites in orbit.
    """

    satellite: Satellite
    """Satellite: The satellite, whose orbit gives its altitude and inclination (its
    plane and position along it follow from the launch)."""
    site: Point | GroundStation
    """Point | GroundStation: The launch site."""
    notice: timedelta
    """datetime.timedelta: The time from the onset to the earliest liftoff, such as to
    learn of the event, decide, and prepare the launch."""
    checkout: timedelta = timedelta(hours=37)
    """datetime.timedelta: The time from the liftoff to when the satellite can
    observe (by default, that of the Victus Nox demonstration of 2023)."""
    inclinations: Sequence[float] | None = None
    """Sequence[float] | None: The inclinations (degrees) among which to choose for
    each event, or `None` for that of the satellite's orbit."""
    window: timedelta = timedelta(days=1)
    """datetime.timedelta: The most time for which a launch may wait for a flyover in
    the light (or the attitude of the satellite, if it changes with time) in which the
    instrument observes."""
    min_gain: timedelta = timedelta(0)
    """datetime.timedelta: The least time by which the observation is to be sooner than
    that of the satellites in orbit, for a launch to be made."""
    cost: float = 0.0
    """float: The cost of each launch, with its satellite."""

    def __post_init__(self) -> None:
        for name in ("notice", "checkout", "window", "min_gain"):
            if getattr(self, name) < timedelta(0):
                raise ValueError(f"the {name} must not be negative")
        if self.inclinations is not None and np.size(self.inclinations) == 0:
            raise ValueError("give at least one inclination, or None")


@dataclass(frozen=True)
class ResponseOption:
    """
    A way to respond to events: the satellites in orbit, and what is done with an
    event (see `compare_responses`).
    """

    satellites: Sequence[Satellite] = ()
    """Sequence[Satellite]: The satellites in orbit before the events, of distinct
    names."""
    maneuver: ManeuverOnDemand | None = None
    """ManeuverOnDemand | None: The maneuvers of these satellites for an event."""
    launch: LaunchOnDemand | None = None
    """LaunchOnDemand | None: The launch of another satellite for an event."""
    annual_cost: float = 0.0
    """float: The cost of each year, whether or not there are events, such as that of
    the satellites over their lives, or of a launch vehicle kept ready."""

    def __post_init__(self) -> None:
        names = [satellite.name for satellite in self.satellites]
        if len(set(names)) < len(names):
            raise ValueError("the satellites of an option must have distinct names")
        if self.maneuver is not None and not names:
            raise ValueError("maneuvers require satellites in orbit")


class _Event(NamedTuple):
    """An event, and the period in which it may be observed."""

    label: object
    geometry: geo.Point
    place: Point
    start: datetime
    end: datetime


@dataclass
class ResponseComparison:
    """
    The responses of several options to the same events (see `compare_responses`).
    """

    responses: gpd.GeoDataFrame
    """geopandas.GeoDataFrame: A row per option and event, with the columns of the
    events, the `option` and the label of the `event`, the time of the `first_look`,
    the time from the onset to it (`response`), the number of `looks`, the `satellite`
    that observes it first, the one that `maneuvered` (`None` for none) and its
    `delta_v` (meters per second), and the time of the `liftoff` (`NaT` for none)."""
    observations: gpd.GeoDataFrame
    """geopandas.GeoDataFrame: The observations of the events by each `option`, of each
    `event` (see `compute_event_responses` and its `event_column`, such as to follow
    their data to the ground)."""
    options: dict[str, ResponseOption] = field(repr=False)
    """dict[str, ResponseOption]: The options, by their names."""

    def summarize(
        self,
        quantiles: Sequence[float] = (0.5, 0.9),
        deadline: timedelta | None = None,
    ) -> pd.DataFrame:
        """
        Summarizes the responses of each option.

        Args:
            quantiles (Sequence[float]): The quantiles of the time to the first
                observation of an event, among all events.
            deadline (datetime.timedelta | None): A time, for the fraction of the
                events observed within it, or `None`.

        Returns:
            pandas.DataFrame: a row per option, with the fraction of the events
                observed (`observed`) and, with a deadline, within it
                (`within_deadline`), the quantiles of the response (`response p50`, as
                that of an event which was observed no later: `NaT` if it is one not
                observed), the mean number of `looks`, the fractions of the events for
                which a satellite `maneuvered` or was `launched`, and the mean
                `delta_v` of an event (meters per second)

        Raises:
            ValueError: If a quantile is not from 0 to 1.
        """
        if any(not 0 <= quantile <= 1 for quantile in quantiles):
            raise ValueError("the quantiles must be from 0 to 1")
        rows = {}
        for name in self.options:
            part = self.responses[self.responses["option"] == name]
            waits = part["response"]
            row: dict[str, object] = {"observed": waits.notna().mean()}
            if deadline is not None:
                row["within_deadline"] = (waits <= deadline).mean()
            ordered = waits.sort_values(na_position="last")
            for quantile in quantiles:
                index = max(math.ceil(quantile * len(ordered) - 1e-9) - 1, 0)
                row[f"response p{100 * quantile:g}"] = ordered.iloc[index]
            row["looks"] = part["looks"].mean()
            row["maneuvered"] = part["maneuvered"].notna().mean()
            row["launched"] = part["liftoff"].notna().mean()
            row["delta_v"] = part["delta_v"].mean()
            rows[name] = row
        return pd.DataFrame.from_dict(rows, orient="index").rename_axis("option")

    def compute_annual_costs(self, events_per_year: Sequence[float]) -> pd.DataFrame:
        """
        Computes the expected cost of each option in a year, by how often there are
        events like those compared: its annual cost, and that of its launches, for the
        fraction of the events for which it makes one.

        Args:
            events_per_year (Sequence[float]): The mean numbers of events in a year.

        Returns:
            pandas.DataFrame: the cost of each option (a column of each) for each number
                of events (a row of each)

        Raises:
            ValueError: If a number of events is negative.
        """
        rates = np.asarray(events_per_year, dtype=float)
        if np.any(rates < 0):
            raise ValueError("the number of events must not be negative")
        costs = {}
        for name, option in self.options.items():
            part = self.responses[self.responses["option"] == name]
            launched = part["liftoff"].notna().mean()
            per_event = 0.0 if option.launch is None else option.launch.cost * launched
            costs[name] = option.annual_cost + rates * per_event
        return pd.DataFrame(costs, index=pd.Index(rates, name="events_per_year"))


_RESULT_COLUMNS = (
    "option",
    "event",
    "first_look",
    "response",
    "looks",
    "satellite",
    "maneuvered",
    "delta_v",
    "liftoff",
)
"""The columns that `compare_responses` adds to those of the events."""


def _list_events(events: gpd.GeoDataFrame, horizon: timedelta) -> list[_Event]:
    """Lists the events, each with the period in which it may be observed."""
    if "onset" not in events.columns:
        raise ValueError("events require an onset column")
    if not events.index.is_unique:
        raise ValueError("the labels of the events must differ")
    taken = [name for name in _RESULT_COLUMNS if name in events.columns]
    if taken:
        raise ValueError(f"the events have columns of the result: {taken}")
    places = events.geometry if events.crs is None else events.geometry.to_crs(4326)
    onsets = pd.to_datetime(events["onset"], utc=True)
    ends = onsets + horizon
    if "expires" in events.columns:
        expires = pd.to_datetime(events["expires"], utc=True)
        ends = ends.where(expires.isna() | (expires > ends), expires)
    listed = []
    for label, place, onset, end in zip(events.index, places, onsets, ends):
        if not isinstance(place, geo.Point) or place.is_empty:
            raise ValueError("the places of events must be points")
        if pd.isna(onset):
            raise ValueError("every event requires an onset")
        if end <= onset:
            raise ValueError("an event expires before its onset")
        listed.append(
            _Event(
                label=label,
                geometry=place,
                place=Point(latitude=place.y, longitude=place.x),
                start=onset.to_pydatetime(),
                end=end.to_pydatetime(),
            )
        )
    return listed


def _concatenate(frames: list[gpd.GeoDataFrame]) -> gpd.GeoDataFrame:
    """Joins observations, of which there may be none."""
    if frames:
        return gpd.GeoDataFrame(pd.concat(frames, ignore_index=True))
    return gpd.GeoDataFrame(
        {
            "target_hash": pd.Series(dtype=object),
            "satellite": pd.Series(dtype=object),
            **{
                column: pd.Series(dtype="datetime64[ns, UTC]")
                for column in ("start", "epoch", "end")
            },
            "option": pd.Series(dtype=object),
            "event": pd.Series(dtype=object),
        },
        geometry=[],
        crs="EPSG:4326",
    )


def _get_responses(
    name: str,
    listed: list[_Event],
    events: gpd.GeoDataFrame,
    observations: gpd.GeoDataFrame,
    actions: list[dict[str, object]],
    as_intervals: bool,
) -> gpd.GeoDataFrame:
    """Gets the responses of an option, by its observations and what it does."""
    # pylint: disable=too-many-arguments,too-many-positional-arguments
    answered = compute_event_responses(
        observations,
        events.assign(expires=pd.to_datetime([event.end for event in listed])),
        event_column="event",
        as_intervals=as_intervals,
    )
    first = (
        observations.sort_values(_get_look_column(as_intervals), kind="stable")
        .drop_duplicates("event")
        .set_index("event")["satellite"]
        .reindex(events.index)
    )
    result = events.copy()
    result["option"] = name
    result["event"] = events.index
    for column in ("first_look", "response", "looks"):
        result[column] = answered[column]
    result["satellite"] = pd.Series(
        [None if pd.isna(value) else value for value in first],
        index=events.index,
        dtype=object,
    )
    for column, dtype in (
        ("maneuvered", object),
        ("delta_v", float),
        ("liftoff", "datetime64[ns, UTC]"),
    ):
        result[column] = pd.Series(
            [action[column] for action in actions], index=events.index, dtype=dtype
        )
    return result


def _get_look_column(as_intervals: bool) -> str:
    """Gets the column of the time at which an observation (from the onset of its event
    at the earliest) observes the event."""
    return "start" if as_intervals else "epoch"


class _Observer:
    """
    Collects the observations of events by satellites, keeping those of the satellites
    that several options share, and when they first observe an event. If any option
    maneuvers, all satellites are `released`: followed from the onset in the model of the
    maneuvers (see `release_orbit`), so that the options differ by what they do, and not
    by their models.
    """

    def __init__(
        self,
        instrument_index: int | None,
        min_elevation_angle: float,
        as_intervals: bool,
        released: bool,
    ):
        self.instrument_index = instrument_index
        self.look_column = _get_look_column(as_intervals)
        self.min_elevation_angle = min_elevation_angle
        self.released = released
        self._kept: dict[
            tuple[int, object], tuple[Satellite | None, gpd.GeoDataFrame | None]
        ] = {}

    def observe(
        self, event: _Event, satellite: Satellite, start: datetime, end: datetime
    ) -> gpd.GeoDataFrame:
        """Gets the observations of an event by a satellite in a period."""
        return collect_observations(
            event.geometry,
            satellite,
            start,
            end,
            instrument_index=self.instrument_index,
            min_elevation_angle=self.min_elevation_angle,
        )

    def observe_all(
        self, event: _Event, satellites: Sequence[Satellite]
    ) -> tuple[list[Satellite], dict[str, gpd.GeoDataFrame]]:
        """
        Gets the satellites of an option as they are followed from the onset of an
        event (but those that have decayed), and the observations by each.
        """
        flown, looks = [], {}
        for satellite in satellites:
            key = (id(satellite), event.label)
            if key not in self._kept:
                self._kept[key] = self._follow(event, satellite)
            follower, made = self._kept[key]
            if follower is not None and made is not None:
                flown.append(follower)
                looks[satellite.name] = made
        return flown, looks

    def get_first(self, looks: Iterable[pd.DataFrame]) -> pd.Timestamp | None:
        """Gets the time of the first look of observations, or `None`."""
        times = [frame[self.look_column].min() for frame in looks if len(frame) > 0]
        return min(times, default=None)

    def _follow(
        self, event: _Event, satellite: Satellite
    ) -> tuple[Satellite | None, gpd.GeoDataFrame | None]:
        """Gets a satellite as it is followed from an event, and its observations."""
        if self.released:
            orbit = release_orbit(satellite.orbit, event.start)
            if orbit is None:
                return None, None
            if orbit is not satellite.orbit:
                satellite = satellite.model_copy(update={"orbit": orbit})
        return satellite, self.observe(event, satellite, event.start, event.end)

    def confirm(
        self,
        event: _Event,
        satellite: Satellite,
        time: datetime,
        start: datetime,
        view: View,
    ) -> bool:
        """
        Gets whether a satellite, which observes from a start, observes an event at a
        planned flyover in a view of its instrument (which may not see all that is
        within its swath).
        """
        time = shift_time(time, timedelta(seconds=-view.lag))
        match = _MATCH + timedelta(seconds=view.spread)
        looks = self.observe(
            event,
            satellite,
            max(start, shift_time(time, -_SEARCH - match)),
            min(event.end, shift_time(time, _SEARCH + match)),
        )
        return bool(((looks["epoch"] - time).abs() <= match).any())

    def get_views(
        self, event: _Event, satellite: Satellite, start: datetime
    ) -> list[View]:
        """
        Gets the views of a satellite in which to plan flyovers of an event (see
        `get_views`).
        """
        return [
            view
            for view in get_views(
                satellite,
                self.instrument_index,
                event.place.latitude,
                (start, event.end),
                self.min_elevation_angle,
            )
            if view.light.low <= view.light.high
        ]


def _narrow_light(view: View, spread: float) -> SolarLimits:
    """
    Gets the limits of the sun at a place for a planned flyover in a view, with a margin
    for the differences of the plan, and for a spread (seconds) of when it is seen.
    """
    low, high = view.light
    margin = min(_MARGIN_SUN + _SUN_RATE * spread, _MARGIN_SHARE * (high - low))
    return SolarLimits(low + margin, high - margin)


def _get_altitude(satellite: Satellite, time: datetime) -> float:
    """Gets the mean altitude (meters) of a satellite at a time."""
    element = get_mean_elements(satellite.orbit, time)
    return float(element.get_semimajor_axis()) - EARTH_MEAN_RADIUS


class _Candidate(NamedTuple):
    """A flyover that a satellite may make, in a view of an instrument."""

    flyover: Flyover
    satellite: Satellite
    view: View
    source: tuple[int, int]
    """The positions of the view and of the share and margins planned for."""


class _ManeuverSearch:
    """
    The flyovers that the satellites of an option may make for an event before it is
    observed without a maneuver. Those of narrower swaths are added where the instrument
    does not observe what is planned in wider ones.
    """

    def __init__(
        self,
        event: _Event,
        plan: ManeuverOnDemand,
        views: list[tuple[Satellite, View]],
        last: datetime,
    ):
        self.event = event
        self.plan = plan
        self.views = views
        self.last = last
        self.candidates: list[_Candidate] = []
        self._planned: set[tuple[int, int]] = set()
        for k in range(len(views)):
            self._add(k, 0)

    def _add(self, index: int, level: int) -> None:
        """Adds the flyovers in a share of the swath of a view."""
        satellite, view = self.views[index]
        # (with the lesser and the greater margins of the light, if any is required)
        is_lit = view.satellite_sunlit is not None or not view.light.is_any
        step, is_wary = divmod(level, 2) if is_lit else (level, 0)
        if step >= len(_SHARES) or (index, level) in self._planned:
            return
        self._planned.add((index, level))
        width = _SHARES[step] * view.width
        begin = shift_time(self.event.start, self.plan.notice)
        below = SolarLimits.of_satellite(
            view.satellite_sunlit,
            _get_altitude(satellite, begin),
            _SHADOW_MARGIN if is_wary else _SLIGHT_SHADOW_MARGIN,
        )
        missed, found = False, False
        for start, end in view.periods:
            if start >= self.last:
                continue
            for flyover in search_flyovers(
                satellite.orbit,
                self.event.place,
                begin,
                min(end, self.last),
                swath_width=width - min(_MARGIN_M, _MARGIN_SHARE * width),
                swath_offset=view.offset,
                delta_v=self.plan.delta_v,
                acceleration=self.plan.acceleration,
                min_altitude=self.plan.min_altitude,
                # (first as if seen in the middle of the view)
                light=_narrow_light(view, view.spread if is_wary else 0.0),
                below=below,
                lag=view.lag,
                earliest=start,
            ):
                if flyover.delta_v > 0:
                    found = True
                    self.candidates.append(
                        _Candidate(flyover, satellite, view, (index, level))
                    )
                elif self.last - flyover.time > _MATCH + timedelta(
                    seconds=abs(view.lag) + view.spread
                ):
                    # (the satellite passes so by itself, and does not observe)
                    missed = True
        # (or there is none with these margins, after one that is not observed)
        if missed or (level > 0 and not found):
            self._add(index, level + 1)

    def reject(self, candidate: _Candidate) -> None:
        """Removes a flyover that is not observed, and adds those of less swath."""
        self.candidates.remove(candidate)
        index, level = candidate.source
        self._add(index, level + 1)


def _maneuver(
    event: _Event,
    plan: ManeuverOnDemand,
    satellites: list[Satellite],
    looks: dict[str, gpd.GeoDataFrame],
    observer: _Observer,
) -> tuple[str, float] | None:
    """
    Chooses the maneuver of a satellite for an event, and replaces its observations by
    those that it then makes. Returns its name and the delta-v, or `None` without one.
    """
    begin = shift_time(event.start, plan.notice)
    if begin >= event.end:
        return None
    first = observer.get_first(looks.values())
    last = event.end if first is None else first.floor("us").to_pydatetime()
    if last <= begin:
        return None
    search = _ManeuverSearch(
        event,
        plan,
        [
            (satellite, view)
            for satellite in satellites
            for view in observer.get_views(event, satellite, begin)
        ],
        last,
    )
    while search.candidates:
        soonest = min(item.flyover.time for item in search.candidates) + plan.tolerance
        if first is not None and first <= soonest:
            return None
        chosen = min(
            (item for item in search.candidates if item.flyover.time <= soonest),
            key=lambda item: (item.flyover.delta_v, item.flyover.time),
        )
        satellite, time = chosen.satellite, chosen.flyover.time
        transfer = chosen.flyover.get_transfer()
        moved = satellite.model_copy(update={"orbit": transfer.orbit})
        if observer.confirm(event, moved, time, event.start, chosen.view):
            made = observer.observe(event, moved, event.start, event.end)
            if first is None or observer.get_first([made]) < first:
                looks[satellite.name] = made
                return satellite.name, transfer.delta_v
        search.reject(chosen)
    return None


def _list_launches(
    event: _Event, plan: LaunchOnDemand, begin: datetime, observer: _Observer
) -> Iterator[tuple[LaunchPlan, View]]:
    """
    Lists the launches whose satellites pass over an event from a time, in order of
    their flyovers, each with the view in which it is to observe.
    """
    # (the satellite is on the ground: the drag of its orbit does not lower it)
    given = plan.satellite.orbit.to_gp_orbit()
    active = given.elements[given.get_element_index(begin)]
    element = get_mean_elements(
        GeneralPerturbationsOrbit(elements=[active], remove_drag=True), begin
    )
    altitude = float(element.get_semimajor_axis()) - EARTH_MEAN_RADIUS
    launches = []
    for inclination in select_inclinations(
        plan.site,
        element.inclination if plan.inclinations is None else plan.inclinations,
    ):
        # (an instrument may see elsewhere from an orbit of another inclination)
        orbit = GeneralPerturbationsOrbit(
            elements=[element.model_copy(update={"inclination": inclination})],
            remove_drag=True,
        )
        for view in observer.get_views(
            event, plan.satellite.model_copy(update={"orbit": orbit}), begin
        ):
            is_always = view.periods == ((begin, event.end),)
            # (what is not planned for may reject the first liftoff for a pass, as a
            # change of attitude during it, but not a later one)
            is_repeated = (
                view.is_varied
                or not is_always
                or (
                    view.satellite_sunlit is not None and view.spread > _SHADOW_SPREAD_S
                )
            )
            found = find_launches(
                plan.site,
                event.place,
                begin,
                altitude=altitude,
                inclination=inclination,
                # (wider, not to miss a pass near its edge, as each is confirmed)
                swath_width=view.width + _MARGIN_M,
                swath_offset=view.offset,
                window=plan.window,
                checkout=plan.checkout,
                horizon=event.end - begin,
                light=_narrow_light(view, view.spread),
                below=SolarLimits.of_satellite(
                    view.satellite_sunlit, altitude, _SHADOW_MARGIN
                ),
                lag=view.lag,
                periods=None if is_always else view.periods,
                repeat=_REPEAT if is_repeated else None,
            )
            launches.append(zip(found, itertools.repeat(view)))
    return heapq.merge(*launches, key=lambda item: item[0].flyover)


def _launch(
    event: _Event,
    plan: LaunchOnDemand,
    looks: dict[str, gpd.GeoDataFrame],
    observer: _Observer,
) -> datetime | None:
    """
    Launches a satellite for an event, if it observes it sooner, and adds its
    observations. Returns the time of the liftoff, or `None` without one.
    """
    name = plan.satellite.name
    if name in looks:
        raise ValueError(f"the satellite to launch has the name of another: {name!r}")
    begin = shift_time(event.start, plan.notice)
    if begin >= event.end:
        return None
    first = observer.get_first(looks.values())
    last = None if first is None else first - plan.min_gain
    # the soonest of all inclinations, directions, and passes that observes the event
    for launch, view in _list_launches(event, plan, begin, observer):
        if last is not None and launch.flyover >= last:
            return None
        satellite = plan.satellite.model_copy(update={"orbit": launch.orbit})
        if not observer.confirm(event, satellite, launch.flyover, launch.ready, view):
            continue
        made = observer.observe(event, satellite, launch.ready, event.end)
        if last is not None and observer.get_first([made]) >= last:
            return None
        looks[name] = made
        return launch.liftoff
    return None


_Responses = dict[str, tuple[list[dict[str, object]], list[gpd.GeoDataFrame]]]
"""What is done for each event, and the observations, by each option."""


def _respond(
    events: list[_Event],
    options: dict[str, ResponseOption],
    instrument_index: int | None,
    min_elevation_angle: float,
    as_intervals: bool,
) -> _Responses:
    """Responds to events by each option (also in a worker process)."""
    observer = _Observer(
        instrument_index,
        min_elevation_angle,
        as_intervals,
        any(option.maneuver is not None for option in options.values()),
    )
    result: _Responses = {name: ([], []) for name in options}
    for event in events:
        for name, option in options.items():
            satellites, looks = observer.observe_all(event, option.satellites)
            moved = liftoff = None
            if option.maneuver is not None:
                moved = _maneuver(event, option.maneuver, satellites, looks, observer)
            if option.launch is not None:
                liftoff = _launch(event, option.launch, looks, observer)
            actions, found = result[name]
            actions.append(
                {
                    "maneuvered": None if moved is None else moved[0],
                    "delta_v": 0.0 if moved is None else moved[1],
                    "liftoff": liftoff,
                }
            )
            found += [
                frame.assign(
                    option=name,
                    # (a label may be a tuple)
                    event=pd.Series([event.label] * len(frame), frame.index),
                )
                for frame in looks.values()
                if len(frame) > 0
            ]
    return result


def compare_responses(
    events: gpd.GeoDataFrame,
    options: Mapping[str, ResponseOption],
    horizon: timedelta,
    *,
    instrument_index: int | None = 0,
    min_elevation_angle: float = 0.0,
    as_intervals: bool = False,
    n_jobs: int = 1,
) -> ResponseComparison:
    """
    Compares ways to respond to events that are not foreseen: how soon each observes
    their places, and how often.

    An option has satellites in orbit, and may also move one of them to pass over the
    place of an event sooner (`ManeuverOnDemand`), launch another (`LaunchOnDemand`), or
    both, of which the launch is made only if it is sooner still. Compare, for example,
    the satellites of a constellation alone, more of them, the same with maneuvers, and
    the same with a launch on demand, for events drawn at random places and times.

    What is done for an event follows from the orbits alone, as known at its onset. It
    is done if it is to observe the event sooner than the satellites otherwise would,
    and what is observed is then collected from the orbits that result (also during
    maneuvers). Each event is taken by itself, with the constellation as it is without
    the others: the option's satellites return to their places before the next, whose
    delta-v is not counted, and another is ready to launch.

    Maneuvers are planned without drag. If any option has them, the satellites of all
    options are followed from the onset of each event without drag, a repeat cycle, or
    later element sets, from where their orbits have them then. An option is thus not
    sooner for a difference of the models of its orbits.

    The swath of an instrument and the light it requires are those by which
    `collect_observations` observes: a `PointedInstrument` sees its field of view, at
    its roll and pitch angles, within its field of regard.

    Each maneuver or launch is confirmed to observe the event, but a sooner one may be
    missed: where the light is at its limit for only a part of a wide conical scan, as
    a satellite changes attitude during a pass, or if one that points at the glint of
    the sun must also observe at some glint angles. Launches with such angles also take
    the longest (up to about half a minute for an event).

    The first observation is that of any satellite, at the middle of its pass, unless
    `as_intervals`: then it is at the start of its view, or at the onset of an event that
    begins in view, as of a satellite in a geosynchronous orbit or a high one, whose
    views are long. (Maneuvers and launches are still planned for the middle of their
    passes, which is to be before the others observe the event.) For the
    delivery of data, give the `observations` of the result, for an option, to
    `compute_event_responses` with `downlinks` and `event_column="event"` (and the same
    `as_intervals`).

    Args:
        events (geopandas.GeoDataFrame): The events, as for `compute_event_responses`:
            points, with their `onset`, and optionally their `expires` time.
        options (Mapping[str, ResponseOption]): The options, by their names.
        horizon (datetime.timedelta): The time after the onset of an event for which
            it is observed, if it does not expire sooner.
        instrument_index (int | None): The index of the instrument of each satellite,
            or `None` for all of them.
        min_elevation_angle (float): The least elevation angle (degrees) of a satellite
            at which a place is observed.
        as_intervals (bool): `True` for satellites that observe throughout their views,
            or `False` (default) at the middle of each, as for
            `compute_event_responses`.
        n_jobs (int): The number of worker processes (1 for this process, -1 for as
            many as it has processors), which need joblib. Each event takes about a
            twentieth of a second for each satellite and week of the horizon.

    Returns:
        ResponseComparison: the comparison

    Raises:
        OrbitError: If a satellite that maneuvers is not in a near-circular orbit (a
            `ValueError`).
        ValueError: If there are no events or options, an event is not a point or has
            no onset, the labels of events are repeated, the events have a column of
            the result, or a launch cannot reach its inclinations.

    Example:
        Two satellites, alone and with maneuvers, for an event::

            from datetime import datetime, timedelta, timezone

            import geopandas as gpd
            from shapely.geometry import Point

            from tatc.schemas import CircularOrbit, Instrument, Satellite
            from tatc.tradespace import (
                ManeuverOnDemand,
                ResponseOption,
                compare_responses,
            )

            start = datetime(2026, 1, 1, tzinfo=timezone.utc)
            satellites = [
                Satellite(
                    name=f"Imager {k}",
                    orbit=CircularOrbit(
                        mean_altitude=500e3,
                        inclination=60,
                        right_ascension_ascending_node=90 * k,
                        epoch=start,
                    ),
                    instruments=[Instrument(name="Camera", field_of_regard=30)],
                )
                for k in range(2)
            ]
            comparison = compare_responses(
                gpd.GeoDataFrame(
                    {"onset": [start]}, geometry=[Point(-118.2, 34.1)], crs="EPSG:4326"
                ),
                {
                    "As they are": ResponseOption(satellites),
                    "Maneuvers": ResponseOption(
                        satellites, maneuver=ManeuverOnDemand(delta_v=20)
                    ),
                },
                horizon=timedelta(days=5),
            )
            comparison.summarize()
    """
    if len(events) == 0 or len(options) == 0:
        raise ValueError("give at least one event and one option")
    if horizon <= timedelta(0):
        raise ValueError("the horizon must be positive")
    if n_jobs == 0 or n_jobs < -1:
        raise ValueError("n_jobs must be positive or -1")
    listed = _list_events(events, horizon)
    options = dict(options)
    how = (instrument_index, min_elevation_angle, as_intervals)
    workers = min(_count_processors() if n_jobs == -1 else n_jobs, len(listed))
    if workers == 1:
        parts = [_respond(listed, options, *how)]
    else:
        # (several for each worker, as events differ in the time that they take)
        size = math.ceil(len(listed) / (workers * 4))
        futures = [
            _get_executor(workers).submit(
                _respond,
                listed[k : k + size],
                options,
                *how,
            )
            for k in range(0, len(listed), size)
        ]
        parts = [future.result() for future in futures]
    responses, observations = [], []
    for name in options:
        made = _concatenate([frame for part in parts for frame in part[name][1]])
        actions = [action for part in parts for action in part[name][0]]
        responses.append(
            _get_responses(name, listed, events, made, actions, as_intervals)
        )
        if len(made) > 0:
            observations.append(made)
    return ResponseComparison(
        responses=gpd.GeoDataFrame(
            pd.concat(responses, ignore_index=True),
            geometry=events.geometry.name,
            crs=events.crs,
        ),
        observations=_concatenate(observations),
        options=options,
    )
