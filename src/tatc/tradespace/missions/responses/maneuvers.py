"""
Maneuvers of satellites chosen for the observation of events, such as storms and
fires: which satellites move along their orbits (or to other orbit planes), when,
and by how much, to observe the most with a limited delta-v.

At each of a sequence of times of decision, each satellite stays at its place or
moves to another, as in the multi-stage constellation reconfiguration problem of
Lee, Williams Rogers, Pearl, Chen, and Ho (2025, "Deterministic Multistage
Constellation Reconfiguration Using Integer Programming and Sequential
Decision-Making Methods"). Here, moves take time: a satellite observes from the
orbit in which it drifts to its next place.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta
from typing import Any, NamedTuple

import geopandas as gpd
import numpy as np
import pandas as pd

from ...._core.angles import wrap_degrees, wrap_half
from ...._core.time import (
    check_aware,
    get_elapsed_time,
    shift_time,
)
from ....analysis import collect_observations
from ....constants import EARTH_MEAN_RADIUS
from ....schemas import GeneralPerturbationsOrbit, Satellite
from ....sizing import (
    OrbitError,
    OrbitManeuver,
    get_argument_of_latitude,
    get_mean_elements,
    plan_plane_change,
    plan_transfer,
)
from ...executors import count_workers
from ._maneuver_search import (
    TOLERANCE,
    Coverage,
    Layer,
    ManeuverObjective,
    Search,
    is_better,
)

_SAME_PHASE = 1e-6
"""The difference of phases (degrees) of one place, for rounding."""

_ROUNDS = 8
"""The most searches of a plan, each with what the satellites of the last observe."""

_MANEUVER_COLUMNS = [
    "satellite",
    "start",
    "end",
    "phase_change",
    "node_change",
    "inclination_change",
    "drift_altitude",
    "delta_v",
]


class _Move(NamedTuple):
    """A move of a satellite: its orbit from then, and its maneuvers."""

    orbit: GeneralPerturbationsOrbit
    end: datetime
    maneuvers: list[OrbitManeuver]
    phase_change: float
    node_change: float
    inclination_change: float
    drift_altitude: float

    @property
    def delta_v(self) -> float:
        """float: The delta-v (meters per second)."""
        return sum(maneuver.delta_v for maneuver in self.maneuvers)


@dataclass
class ManeuverPlan:
    """
    The maneuvers chosen for a constellation (see `ManeuverPlanner`).
    """

    satellites: list[Satellite]
    """list[Satellite]: The satellites, whose orbits follow their maneuvers from the
    first decision, for any analysis (without drag)."""
    maneuvers: pd.DataFrame
    """pandas.DataFrame: The moves of the satellites: the `satellite`, the `start` (a
    time of decision) and `end` of the move, its `phase_change`, `node_change`, and
    `inclination_change` (degrees), the `drift_altitude` (meters), and the `delta_v`
    (meters per second)."""
    observations: gpd.GeoDataFrame
    """geopandas.GeoDataFrame: The observations of the events by the satellites (see
    `collect_observations`)."""
    events: gpd.GeoDataFrame
    """geopandas.GeoDataFrame: The events, with the value of what is observed of each
    by the plan (`observed`) and without maneuvers (`baseline`)."""
    value: float
    """float: The value of the observations."""
    baseline: float
    """float: The value of the observations of the satellites without maneuvers."""

    @property
    def delta_v(self) -> pd.Series:
        """pandas.Series: The delta-v (meters per second) of each satellite."""
        return (
            self.maneuvers.groupby("satellite")["delta_v"]
            .sum()
            .reindex([satellite.name for satellite in self.satellites], fill_value=0.0)
        )


class _Places:
    """
    The places to which a satellite may move: positions along its orbit, evenly
    spaced ahead of its own, in its orbit plane and others. The first is its own.
    """

    def __init__(
        self,
        satellite: Satellite,
        start: datetime,
        phases: int,
        plane_changes: Sequence[tuple[float, float]],
    ):
        self.satellite = satellite
        self.phases = phases
        self.planes = [(0.0, 0.0)]
        for inclination, node in plane_changes:
            if (inclination, node) not in self.planes:
                self.planes.append((float(inclination), float(node)))
        orbit = satellite.orbit.to_gp_orbit()
        if orbit.get_element_index(start) < len(orbit.elements) - 1:
            raise ValueError(
                f"the orbit of satellite {satellite.name!r} changes after the first "
                "decision, as by a maneuver: decide first after its last change, or "
                "give its orbit without later changes (see `get_mean_elements`)"
            )
        self.element = get_mean_elements(orbit, start)
        self.altitude = float(self.element.get_semimajor_axis()) - EARTH_MEAN_RADIUS
        for inclination, _ in self.planes:
            if not 0 <= self.element.inclination + inclination <= 180:
                raise ValueError("an inclination must be from 0 to 180 degrees")
        self._orbits: dict[int, GeneralPerturbationsOrbit] = {}

    def __len__(self) -> int:
        return len(self.planes) * self.phases

    def get_orbit(self, place: int) -> GeneralPerturbationsOrbit:
        """Gets the orbit of a place."""
        if place not in self._orbits:
            plane, position = divmod(place, self.phases)
            inclination, node = self.planes[plane]
            element = self.element
            self._orbits[place] = GeneralPerturbationsOrbit(
                elements=[
                    element.model_copy(
                        update={
                            "inclination": element.inclination + inclination,
                            "ra_of_asc_node": wrap_degrees(
                                element.ra_of_asc_node + node
                            ),
                            "mean_anomaly": wrap_degrees(
                                element.mean_anomaly + position * 360 / self.phases
                            ),
                        }
                    )
                ],
                remove_drag=True,
            )
        return self._orbits[place]

    def compare(
        self, source: int, target: int, time: datetime
    ) -> tuple[float, float, float]:
        """
        Gets the changes of the inclination, node, and phase (degrees) from a place
        to another at a time.
        """
        before, after = (
            get_mean_elements(self.get_orbit(place), time) for place in (source, target)
        )
        return (
            after.inclination - before.inclination,
            wrap_half(after.ra_of_asc_node - before.ra_of_asc_node),
            wrap_half(
                get_argument_of_latitude(self.get_orbit(target), time)
                - get_argument_of_latitude(self.get_orbit(source), time)
            ),
        )

    def at(self, orbit: Any) -> Satellite:
        """Gets the satellite in another orbit."""
        return self.satellite.model_copy(update={"orbit": orbit})

    def move(  # pylint: disable=too-many-arguments,too-many-positional-arguments
        self,
        orbit: GeneralPerturbationsOrbit,
        source: int,
        target: int,
        start: datetime,
        deadline: datetime,
        min_altitude: float,
    ) -> _Move | None:
        """
        Moves the satellite, in an orbit at (or near) a place, to another place by a
        deadline, for the least delta-v, or returns `None` if it cannot: first to
        its plane, by one burn, and then along it, by a drift.
        """
        maneuvers: list[OrbitManeuver] = []
        time, inclination, node = start, 0.0, 0.0
        if source // self.phases != target // self.phases:
            inclination, node, _ = self.compare(source, target, start)
            change = plan_plane_change(
                orbit, start, node_change=node, inclination_change=inclination
            )
            orbit, time = change.orbit, change.end
            maneuvers += change.maneuvers
            if time > deadline:
                return None
        phase = wrap_half(
            get_argument_of_latitude(self.get_orbit(target), time)
            - get_argument_of_latitude(orbit, time)
        )
        if abs(phase) <= _SAME_PHASE:
            return _Move(orbit, time, maneuvers, 0.0, node, inclination, self.altitude)
        left = get_elapsed_time(time, deadline)
        if left <= timedelta(0):
            return None
        try:
            transfer = plan_transfer(
                orbit,
                time,
                # (rounded, as one move is made by many satellites and times)
                phase_change=round(phase, 6),
                duration=left,
                min_altitude=min_altitude,
            )
        except OrbitError:
            raise
        except ValueError:
            return None
        return _Move(
            transfer.orbit,
            transfer.end,
            maneuvers + transfer.maneuvers,
            phase,
            node,
            inclination,
            transfer.drift_altitude,
        )


class ManeuverPlanner:  # pylint: disable=too-few-public-methods
    """
    Chooses the maneuvers of satellites that observe the most of events with a
    limited delta-v (the change of velocity that their propulsion provides): which
    satellites move, when, and to where.

    At each time of `decisions`, each satellite stays at its place or moves to
    another: one of a number of `phases` evenly spaced along its orbit and, with
    `plane_changes`, in other orbit planes. A move along the orbit takes the least
    delta-v that arrives by the next decision (or within `move_time`), at an
    altitude where the satellite drifts ahead or behind (see `plan_transfer`). A
    move to another plane first takes one burn where the planes cross (see
    `plan_plane_change`), which is far more costly. Satellites observe throughout,
    also while they drift.

    The events are given as to `compute_event_responses`: points with their `onset`,
    their optional `expires` time, and an optional `value` (1 by default). Give a
    storm as a row for each point of its track, with the time until the next as its
    `expires`, so that the satellites follow it. All events are known at the first
    decision, as from a perfect forecast: to see what a forecast is worth, plan with
    the events of the forecast, and observe those that take place with the
    satellites of the plan.

    The value of a plan is, by the `objective`:

    - `"time"`: the time (seconds) in which at least one satellite has each event in
      view, times its value.
    - `"events"`: the value of the events observed at least once. Give an event for
      each period of a storm (such as 6 hours) to value an observation in each.
    - `"looks"`: the number of observations of each event, times its value.

    The moves of each satellite are the best for it given those of the others, which
    are chosen in turn until none improves, and again after random changes (each way
    to a place is kept only if no other takes less delta-v for more value). Such a
    plan may not be the best of all, but it is never of less value
    than that without maneuvers. Of plans of one value, it has the least delta-v.

    A satellite arrives at the position of a place, but only near its node, which
    drifts meanwhile, so that it does not pass over events quite as from the place
    itself, by which moves are first compared. They are chosen again with what the
    satellites observe from the orbits that they follow, until that changes no move, and
    the best of these plans is given.

    A satellite that drifts higher sees farther with the same instrument, and a plan
    for the time in view may choose this for its oblique views near the horizon. Give
    the `min_elevation_angle` of the views that are of use.

    The satellites are taken to hold their altitude against drag from the first
    decision, the delta-v of which is not counted. They start from where their orbits
    have them then, with the drag since their epochs, or on their repeat cycles. Their
    orbits may not change after the first decision, as those of the satellites of
    another plan that still maneuver then. To plan again from a time at which they are
    at their places, give the orbits that they have then, without the maneuvers planned
    for later (the elements of `get_mean_elements` at that time).

    A planner keeps the observations of each move, to plan for several budgets.
    The first plan takes the most time: some hundredths of a second for each move of
    a satellite between two places at a decision, whose number grows with the square
    of the number of places (with 12 phases and 8 decisions, about a thousand for each
    satellite).

    Args:
        satellites (Satellite | Sequence[Satellite]): The satellites, in near-circular
            orbits, of distinct names.
        events (geopandas.GeoDataFrame): The events.
        decisions (Sequence[datetime.datetime]): The times at which satellites may
            start to move, in order, of which the first is also the start of the
            observations.
        end (datetime.datetime): The end of the observations.
        phases (int): The number of positions along each orbit.
        plane_changes (Sequence | Mapping): The changes of the inclination and of the
            right ascension of the ascending node (degrees, as pairs) of the other
            planes to which satellites may move, relative to their own at the first
            decision, or those of each satellite by its name.
        objective (str): What a plan is chosen for.
        move_time (datetime.timedelta | None): The most time of each move, or `None`
            for that until the next decision (or the end).
        instant (bool): Whether satellites are at once at the places to which they
            move, for the delta-v that takes the `move_time` along the orbit, and
            that of a burn to another plane. No satellite can: this is the assumption
            of studies that leave out the time of maneuvers, for comparison with them.
        min_altitude (float): The least altitude (meters) at which to drift.
        min_elevation_angle (float): The least elevation angle (degrees) of a
            satellite at which it observes an event (see `collect_observations`).
        time_step (datetime.timedelta): The step in which the time of events in view
            is counted.
        instrument_index (int | None): The instrument that observes, or `None` for
            all of each satellite.
        n_jobs (int): The number of worker processes that observe the moves (1 for this
            process, -1 for as many as there are processors), which need joblib. Those
            of satellites that are at once at their places (`instant`) are few.

    Raises:
        OrbitError: If an orbit is not near-circular, has decayed by the first
            decision, or has a period of 225 minutes or longer (a `ValueError`).
        ValueError: If an argument is invalid, or an orbit changes after the first
            decision.

    Example:
        Two satellites that may move each day to observe a place for longer::

            from datetime import datetime, timedelta, timezone

            import geopandas as gpd
            from shapely import Point

            from tatc.schemas import CircularOrbit, Instrument, Satellite
            from tatc.tradespace import ManeuverPlanner

            start = datetime(2026, 9, 1, tzinfo=timezone.utc)
            day = timedelta(days=1)
            satellites = [
                Satellite(
                    name=f"Satellite {k}",
                    orbit=CircularOrbit(
                        mean_altitude=600e3,
                        inclination=50,
                        right_ascension_ascending_node=90 * k,
                        epoch=start,
                    ),
                    instruments=[Instrument(name="Imager", field_of_regard=90)],
                )
                for k in range(2)
            ]
            events = gpd.GeoDataFrame(
                {"onset": [start + day], "expires": [start + 3 * day]},
                geometry=[Point(-75, 25)],
                crs="EPSG:4326",
            )
            planner = ManeuverPlanner(
                satellites, events, [start, start + day], start + 3 * day, phases=4
            )
            plan = planner.plan(delta_v=50)
            plan.maneuvers, plan.value, plan.baseline
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(  # pylint: disable=too-many-arguments,too-many-locals
        self,
        satellites: Satellite | Sequence[Satellite],
        events: gpd.GeoDataFrame,
        decisions: Sequence[datetime],
        end: datetime,
        *,
        phases: int = 12,
        plane_changes: (
            Sequence[tuple[float, float]] | Mapping[str, Sequence[tuple[float, float]]]
        ) = (),
        objective: ManeuverObjective = "time",
        move_time: timedelta | None = None,
        instant: bool = False,
        min_altitude: float = 300e3,
        min_elevation_angle: float = 0.0,
        time_step: timedelta = timedelta(seconds=10),
        instrument_index: int | None = 0,
        n_jobs: int = 1,
    ):
        self.satellites = (
            [satellites] if isinstance(satellites, Satellite) else list(satellites)
        )
        names = [satellite.name for satellite in self.satellites]
        if not names:
            raise ValueError("at least one satellite is required")
        if len(set(names)) < len(names):
            raise ValueError("the names of satellites must be distinct")
        if objective not in ("time", "events", "looks"):
            raise ValueError("the objective must be 'time', 'events', or 'looks'")
        if phases < 1:
            raise ValueError("phases must be at least 1")
        if time_step <= timedelta(0):
            raise ValueError("time_step must be positive")
        self.times = [*decisions, end]
        for time in self.times:
            check_aware("a time of decision and the end", time)
        lengths = [get_elapsed_time(*pair) for pair in zip(self.times, self.times[1:])]
        if not lengths or min(lengths) <= timedelta(0):
            raise ValueError("decisions must be in order, before the end")
        if move_time is not None and not timedelta(0) < move_time <= min(lengths):
            raise ValueError(
                "move_time must be positive, and at most the least time between "
                "decisions (and to the end)"
            )
        self.events = events
        self.instant = instant
        self.min_altitude = min_altitude
        count_workers(n_jobs, 1)  # (raises if it is invalid)
        self.n_jobs = n_jobs
        self._deadlines = [
            shift_time(time, length if move_time is None else move_time)
            for time, length in zip(self.times, lengths)
        ]
        self._seconds = np.concatenate(
            [[0.0], np.cumsum([length.total_seconds() for length in lengths])]
        )
        self._coverage = Coverage(
            events,
            (self.times[0], end),
            objective,
            time_step,
            instrument_index,
            min_elevation_angle,
        )
        if isinstance(plane_changes, Mapping):
            unknown = set(plane_changes) - set(names)
            if unknown:
                raise ValueError(f"no satellites are named {sorted(unknown)}")
            changes = [plane_changes.get(name, ()) for name in names]
        else:
            changes = [plane_changes] * len(names)
        self._places = [
            _Places(satellite, self.times[0], phases, change)
            for satellite, change in zip(self.satellites, changes)
        ]
        # the delta-v (NaN until known) and row (-1 until known) of each move
        shapes = [(len(lengths), len(places), len(places)) for places in self._places]
        self._costs = [np.full(shape, np.nan) for shape in shapes if not instant]
        self._rows = [np.full(shape, -1) for shape in shapes if not instant]
        self._jumps: list[list[Layer]] | None = None

    def plan(
        self,
        delta_v: float | Mapping[str, float],
        *,
        restarts: int = 20,
        seed: int = 0,
    ) -> ManeuverPlan:
        """
        Plans the maneuvers of the satellites within a delta-v budget.

        Args:
            delta_v (float | Mapping[str, float]): The most delta-v (meters per
                second) of each satellite, or that of each by its name (those not
                named do not move).
            restarts (int): The number of times to change the best moves found at
                random and improve them again, for a better plan.
            seed (int): The seed of the random changes.

        Returns:
            ManeuverPlan: the plan

        Raises:
            ValueError: If a delta-v or the number of restarts is negative, or a
                delta-v is that of an unknown satellite.
        """
        names = [satellite.name for satellite in self.satellites]
        if isinstance(delta_v, Mapping):
            unknown = set(delta_v) - set(names)
            if unknown:
                raise ValueError(f"no satellites are named {sorted(unknown)}")
            budgets = [float(delta_v.get(name, 0.0)) for name in names]
        else:
            budgets = [float(delta_v)] * len(names)
        if not all(budget >= 0 for budget in budgets):
            raise ValueError("delta_v must be zero or positive")
        if restarts < 0:
            raise ValueError("restarts must be zero or positive")
        layers = (
            [self._get_jumps(k) for k in range(len(names))]
            if self.instant
            else self._get_moves(budgets)
        )
        stay = [[0] * (len(self.times) - 1) for _ in names]
        chosen = self._follow(stay)
        # (in full, from the orbits followed one after another)
        first = observations, values = self._assess(chosen)
        tried, score = [stay], (float(values.sum()), 0.0)
        for _ in range(_ROUNDS):
            paths = Search(self._coverage, layers, budgets).run(restarts, seed)
            if paths in tried:
                break
            tried.append(paths)
            followed = self._follow(paths)
            found = self._assess(followed)
            new = float(found[1].sum()), -float(followed[1]["delta_v"].sum())
            if is_better(new, score):
                score, chosen, (observations, values) = new, followed, found
            layers = self._correct(layers, paths, found[0])
        if observations is None:
            observations = collect_observations(
                self._coverage.points, chosen[0], self.times[0], self.times[0]
            )
        return ManeuverPlan(
            satellites=chosen[0],
            maneuvers=chosen[1],
            observations=observations,
            events=self.events.assign(
                observed=self._coverage.sum_by_event(values),
                baseline=self._coverage.sum_by_event(first[1]),
            ),
            value=float(values.sum()),
            baseline=float(first[1].sum()),
        )

    def _assess(
        self, followed: tuple[list[Satellite], pd.DataFrame]
    ) -> tuple[gpd.GeoDataFrame | None, np.ndarray]:
        """
        Gets the observations of satellites that follow their paths, and the value
        of each atom that these cover.
        """
        observations = self._coverage.observe(
            followed[0], 0.0, float(self._seconds[-1])
        )
        counts = np.bincount(
            self._coverage.get_atoms(observations, 0.0, float(self._seconds[-1])),
            minlength=len(self._coverage.weights),
        )
        return observations, self._coverage.get_values(counts)

    def _correct(
        self,
        layers: list[list[Layer]],
        paths: list[list[int]],
        observations: gpd.GeoDataFrame | None,
    ) -> list[list[Layer]]:
        """
        Gets the moves with those of paths as the satellites that follow them observe:
        not from the places themselves, but from where their last moves left them (near
        these, but of other nodes, which drifted with them).
        """
        corrected = []
        for satellite, moves, path in zip(self.satellites, layers, paths):
            own = observations
            if own is not None:
                own = own[own["satellite"] == satellite.name]
            corrected.append([])
            for k, (layer, move) in enumerate(zip(moves, zip([0, *path[:-1]], path))):
                rows = layer.rows.copy()
                rows[move] = self._coverage.add(own, *self._get_period(k))
                corrected[-1].append(Layer(layer.costs, rows))
        return corrected

    def _get_moves(self, budgets: list[float]) -> list[list[Layer]]:
        """
        Gets the moves of each satellite between places that it can reach within its
        delta-v, and plans and observes those not yet known.
        """
        layers = []
        found: list[tuple[int, int, int, int]] = []
        tasks: list[tuple[Satellite, tuple[float, float]]] = []
        for index, budget in enumerate(budgets):
            moves, orbits = self._plan_moves(index, budget)
            layers.append(moves)
            for (decision, *move), orbit in orbits.items():
                found.append((index, decision, *move))
                tasks.append(
                    (self._places[index].at(orbit), self._get_period(decision))
                )
        for (index, *move), atoms in zip(
            found, self._coverage.find_atoms(tasks, self.n_jobs)
        ):
            self._rows[index][tuple(move)] = self._coverage.add_atoms(atoms)
        return layers

    def _plan_moves(
        self, index: int, budget: float
    ) -> tuple[list[Layer], dict[tuple[int, int, int], Any]]:
        """
        Plans the moves of a satellite (see `_get_moves`), returning them and the orbits
        after those whose observations are not yet known, by decision and places.
        """
        places = self._places[index]
        orbits: dict[tuple[int, int, int], Any] = {}
        spent = np.full(len(places), np.inf)
        spent[0] = 0.0
        layers = []
        for k, (start, deadline) in enumerate(zip(self.times, self._deadlines)):
            costs, rows = self._costs[index][k], self._rows[index][k]
            planned = rows >= 0
            reached = np.isfinite(spent) & (spent <= budget + TOLERANCE)
            for source in np.flatnonzero(reached):
                left = budget + TOLERANCE - spent[source]
                for target in range(len(places)):
                    cost = costs[source, target]
                    if planned[source, target] or cost > left or np.isinf(cost):
                        continue
                    orbit = places.get_orbit(source)
                    if source == target:
                        costs[source, target] = 0.0
                    else:
                        move = places.move(
                            orbit, source, target, start, deadline, self.min_altitude
                        )
                        costs[source, target] = np.inf if move is None else move.delta_v
                        if move is None or move.delta_v > left:
                            continue
                        orbit = move.orbit
                    planned[source, target] = True
                    orbits[k, int(source), target] = orbit
            known = np.where(planned, costs, np.inf)
            layers.append(Layer(known, rows))
            spent = (spent[:, None] + known).min(axis=0)
        return layers, orbits

    def _get_jumps(self, index: int) -> list[Layer]:
        """
        Gets the moves of a satellite that is at once at the places to which it
        moves: the delta-v to the plane, and that along it.
        """
        if self._jumps is None:
            self._jumps = [self._build_jumps(places) for places in self._places]
        return self._jumps[index]

    def _build_jumps(self, places: _Places) -> list[Layer]:
        """Builds the moves of `_get_jumps`."""
        phases = places.phases
        plane, position = np.divmod(np.arange(len(places)), phases)
        ahead = (position[None, :] - position[:, None]) % phases
        stays = np.eye(len(places), dtype=bool)
        layers = []
        for k, (start, deadline) in enumerate(zip(self.times, self._deadlines)):
            shifts = [
                self._get_shifts(places, each, each, start, deadline)
                for each in range(len(places.planes))
            ]
            costs = np.zeros((len(shifts), len(shifts), phases))
            for source, target in np.ndindex(costs.shape[:2]):
                costs[source, target] = shifts[target]
                if source == target:
                    continue
                inclination, node, _ = places.compare(
                    source * phases, target * phases, start
                )
                turn = plan_plane_change(
                    places.get_orbit(source * phases),
                    start,
                    node_change=node,
                    inclination_change=inclination,
                )
                if turn.maneuvers:
                    costs[source, target] += turn.delta_v
                else:
                    # (places along one orbit, from different nodes)
                    costs[source, target] = self._get_shifts(
                        places, source, target, start, deadline
                    )
            period = self._get_period(k)
            seen = [
                self._coverage.observe([places.at(places.get_orbit(place))], *period)
                for place in range(len(places))
            ]
            rows = np.array([self._coverage.add(each, *period) for each in seen])
            arrivals = rows
            if self._coverage.objective == "looks":
                arrivals = np.array(
                    [self._coverage.add(each, *period, arrives=True) for each in seen]
                )
            layers.append(
                Layer(
                    costs[plane[:, None], plane, ahead], np.where(stays, rows, arrivals)
                )
            )
        return layers

    def _get_shifts(  # pylint: disable=too-many-arguments,too-many-positional-arguments
        self,
        places: _Places,
        source: int,
        target: int,
        start: datetime,
        deadline: datetime,
    ) -> np.ndarray:
        """
        Gets the delta-v (infinite if not possible) from the first place of a plane
        to each of a plane, of the same orbit.
        """
        first = source * places.phases
        shifts = np.zeros(places.phases)
        for ahead in range(places.phases):
            place = target * places.phases + ahead
            if place != first:
                move = places.move(
                    places.get_orbit(first),
                    first,
                    place,
                    start,
                    deadline,
                    self.min_altitude,
                )
                shifts[ahead] = np.inf if move is None else move.delta_v
        return shifts

    def _get_period(self, decision: int) -> tuple[float, float]:
        """Gets the times (seconds) from a decision to the next."""
        return self._seconds[decision], self._seconds[decision + 1]

    def _follow(self, paths: list[list[int]]) -> tuple[list[Satellite], pd.DataFrame]:
        """
        Gets the satellites that follow paths of places, by each move from the orbit
        after the last, and a table of their moves.
        """
        satellites, rows = [], []
        for index, (places, path) in enumerate(zip(self._places, paths)):
            orbit = places.get_orbit(0)
            for k, (source, target) in enumerate(zip([0, *path[:-1]], path)):
                if target == source:
                    continue
                start = self.times[k]
                if self.instant:
                    inclination, node, phase = places.compare(source, target, start)
                    cost = float(self._get_jumps(index)[k].costs[source, target])
                    row = (start, phase, node, inclination, places.altitude, cost)
                else:
                    move = places.move(
                        orbit,
                        source,
                        target,
                        start,
                        self._deadlines[k],
                        self.min_altitude,
                    )
                    assert move is not None  # (as planned from the place itself)
                    orbit = move.orbit
                    row = (
                        move.end,
                        move.phase_change,
                        move.node_change,
                        move.inclination_change,
                        move.drift_altitude,
                        move.delta_v,
                    )
                rows.append((places.satellite.name, start, *row))
            if self.instant:
                orbit = self._jump(places, path)
            satellites.append(places.at(orbit))
        table = pd.DataFrame(rows, columns=_MANEUVER_COLUMNS)
        for column in ("start", "end"):
            table[column] = pd.to_datetime(table[column], utc=True)
        return satellites, table.astype({name: float for name in _MANEUVER_COLUMNS[3:]})

    def _jump(self, places: _Places, path: list[int]) -> GeneralPerturbationsOrbit:
        """Gets the orbit of a satellite that is at once at each place of a path."""
        elements, switches = [places.element], []
        for start, source, target in zip(self.times, [0, *path[:-1]], path):
            if target != source:
                elements.append(get_mean_elements(places.get_orbit(target), start))
                switches.append(start)
        return GeneralPerturbationsOrbit(
            elements=elements,
            remove_drag=True,
            element_switch_times=switches or None,
        )
