"""
Events of the deployments of constellations: the production and launches of
satellites (see `Deployment` and `MissionHistory`), their booking on the
production lines and at the launch slots of a schedule, which plans and
simulations share, and values given for each type of satellite.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import bisect
import heapq
import itertools
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, NamedTuple

from ...constants import JULIAN_YEAR_S
from ..nodes import Infeasible

if TYPE_CHECKING:
    from ...sizing import OrbitTransfer
    from .deployment import Deployment, DeploymentSchedule

_TOLERANCE = 1e-9
"""The tolerance of the times of launches (years) and of the satellites that
fit the mass capacity of a launch, for the rounding of floats."""

_PerType = float | Mapping[Any, float]
"""A value for every type of satellite, or for each (a mapping by type)."""


class _ExceedsLaunch(Infeasible, ValueError):
    """
    Raised when a satellite exceeds the mass capacity of a launch: its design
    is infeasible (see `Infeasible`), and it is a `ValueError` as it was
    before designs were sized.
    """


def _per_type(value: Any, kind: Any, name: str) -> Any:
    """
    Gets the value of a type of satellite of a value for every type or a
    mapping of each (see `_PerType`), raising a `ValueError` if the mapping
    lacks the type (`name` names the value in the error).
    """
    if isinstance(value, Mapping):
        if kind not in value:
            raise ValueError(f"no {name} of satellites of type {kind!r}")
        return value[kind]
    return value


def _per_type_values(value: Any) -> list:
    """
    Gets the values of every type of satellite of a value for every type or a
    mapping of each (see `_PerType`), such as to validate them.
    """
    return list(value.values()) if isinstance(value, Mapping) else [value]


def _lot_years(schedule: DeploymentSchedule, kind: Any) -> float | None:
    """
    Gets the time to produce a lot of satellites of a type (see
    `DeploymentSchedule.lot_years`), or `None` for production on its line.
    """
    if schedule.lot_years is None:
        return None
    return _per_type(schedule.lot_years, kind, "lot years")


def _production_years(schedule: DeploymentSchedule, kind: Any, count: int) -> float:
    """
    Gets the time to produce satellites of a type: a lot (whatever its
    number, see `DeploymentSchedule.lot_years`), or on its line at its rate
    (0 for production that takes no time).
    """
    lot = _lot_years(schedule, kind)
    if lot is not None:
        return float(lot)
    rate = _per_type(schedule.production_rate, kind, "production rate")
    return 0.0 if rate is None else count / rate


def _next_slot(
    schedule: DeploymentSchedule, booked: Sequence[float], ready: float
) -> float:
    """
    Gets the earliest time of a launch at or after a time that keeps the
    launch interval from the launches booked before (in order), as plans and
    simulations book every launch: of deployments, replacements,
    restorations, and spares.
    """
    interval = schedule.launch_interval
    time = ready
    if interval <= 0:
        return time
    # from the first launch that may be within the interval, to the first after
    # a gap that fits the launch (to the rounding of sums of intervals)
    for index in range(bisect.bisect_right(booked, ready - interval), len(booked)):
        other = booked[index]
        if other >= time + interval - _TOLERANCE:
            break
        if other > time - interval + _TOLERANCE:
            time = other + interval
    return time


def _per_launch(
    schedule: DeploymentSchedule,
    mass: float | None = None,
    plane: tuple[int, Any] | None = None,
) -> float:
    """
    Gets the most satellites of a launch (to a plane: its index and values,
    for a capacity in mass that is a function of the plane), by the capacity
    of launches in number and in mass (of satellites of a mass, kg), infinite
    if not limited, raising a `ValueError` if a capacity in mass lacks the
    mass (or the plane), and `Infeasible` (also a `ValueError`) if a
    satellite exceeds it.
    """
    capacity = (
        math.inf if schedule.launch_capacity is None else schedule.launch_capacity
    )
    mass_capacity = schedule.launch_mass_capacity
    if callable(mass_capacity):
        if plane is None:
            raise ValueError("a launch capacity of each plane needs the plane")
        mass_capacity = float(mass_capacity(*plane))
    if mass_capacity is not None:
        if mass is None:
            raise ValueError("a launch capacity in mass requires masses")
        fits = math.floor(mass_capacity / mass + _TOLERANCE)
        if fits < 1:
            raise _ExceedsLaunch(
                f"a satellite ({mass:.4g} kg) exceeds the mass capacity of a "
                + f"launch ({mass_capacity:.4g} kg)",
                violation=mass / mass_capacity - 1,
            )
        capacity = min(capacity, fits)
    return capacity


def _split(
    schedule: DeploymentSchedule,
    satellites: int,
    mass: float | None = None,
    plane: tuple[int, Any] | None = None,
) -> list[int]:
    """
    Gets the satellites of each launch of a plane: as few launches as carry
    them (see `_per_launch`, at least one), sharing them evenly.
    """
    capacity = _per_launch(schedule, mass, plane)
    count = max(1, math.ceil(satellites / capacity)) if capacity < math.inf else 1
    return [
        satellites // count + (1 if j < satellites % count else 0) for j in range(count)
    ]


class PlannedPlane(NamedTuple):
    """A plane of a deployment (see `Deployment.planes`)."""

    kind: Any
    """Any: The type of its satellites."""
    satellites: int
    """int: The number of satellites of the layout (its positions)."""
    orbit_spares: int
    """int: The number of spares in orbit."""


@dataclass(frozen=True)
class Launch:
    """
    A launch of satellites of a plane (see `Deployment` and
    `MissionHistory`).
    """

    time: float
    """float: The time (years from the start of development)."""
    plane: int
    """int: The plane (its index, in the order of the layouts' planes)."""
    kind: Any
    """Any: The type of its satellites."""
    first: int
    """int: The position in its plane of its first satellite (-1 for the
    launches of restorations and spares)."""
    satellites: int
    """int: The number of satellites (including spares)."""
    generation: int = 0
    """int: The generation (0 for the first, others planned replacements)."""
    purpose: str = "deployment"
    """str: `"deployment"`, `"replacement"` (planned, at the end of a
    design life), `"restoration"` (of failed satellites), or `"spare"` (a
    spare in orbit replenished)."""
    failed: bool = False
    """bool: Whether the launch failed, losing its satellites."""
    vehicle: int | None = None
    """int | None: The launch that carries these satellites with those of
    other planes (see `DeploymentSchedule.planes_per_launch`), or of other types
    (see `JointResupply`), or `None` for a launch of these satellites alone. The
    records of the same vehicle are one launch: priced, counted, and failing together."""
    late: float = 0.0
    """float: How much later it flies than it was booked (years), by a delay, a
    stand-down after a failure, or those of the launches before it (see
    `FailureModel`)."""
    transfers: tuple[OrbitTransfer, ...] = field(default=(), repr=False)
    """tuple[OrbitTransfer, ...]: The transfer of each of its satellites from
    the injection orbit to its place (see `MissionTransfers`), or none for
    satellites launched directly to their places, and for launches of
    restorations and spares."""
    parking: int | None = None
    """int | None: The parking orbit to which it carries spares (its index, see
    `RestorationPolicy.resupply`), for the planes of the type of its plane, which is
    then the first of these, or `None` for a launch to its plane."""

    @property
    def places(self) -> list[tuple[int, int]]:
        """list[tuple[int, int]]: The plane and position of each of its
        satellites (of spares, positions after those of the layout)."""
        return [(self.plane, self.first + k) for k in range(self.satellites)]

    @property
    def arrivals(self) -> tuple[float, ...]:
        """tuple[float, ...]: The time at which each of its satellites reaches
        its place (years from the start of development): that of the launch,
        without transfers."""
        if not self.transfers:
            return (self.time,) * self.satellites
        return tuple(
            self.time + transfer.duration.total_seconds() / JULIAN_YEAR_S
            for transfer in self.transfers
        )


def count_launches(launches: Sequence[Launch], failed: bool = False) -> int:
    """
    Counts launches, each vehicle once (see `Launch.vehicle`).

    Args:
        launches (Sequence[Launch]): The records of the launches.
        failed (bool): Whether to count only the launches that failed.

    Returns:
        int: the number of launches
    """
    alone, vehicles = 0, set()
    for launch in launches:
        if failed and not launch.failed:
            continue
        if launch.vehicle is None:
            alone += 1
        else:
            vehicles.add(launch.vehicle)
    return alone + len(vehicles)


@dataclass(frozen=True)
class Production:
    """
    The production of satellites of a type (see `Deployment` and
    `MissionHistory`).
    """

    kind: Any
    """Any: The type of the satellites."""
    begin: float
    """float: The start of their production (years)."""
    end: float
    """float: The end of their production (years)."""
    satellites: int
    """int: The number of satellites."""
    purpose: str = "deployment"
    """str: `"deployment"`, `"replacement"`, `"restoration"`, or `"spare"`."""


@dataclass
class _Vehicle:
    """A shared launch as it is filled (see `_Manifest.share`)."""

    kind: Any
    capacity: float
    ready: float
    loaded: int = 0
    portions: list[tuple[int, int, int]] = field(default_factory=list)

    def takes(self, plane: int, capacity: float, limit: int | None) -> bool:
        """Whether it takes more satellites of a plane (of its type, and of a
        capacity), with at most `limit` planes."""
        if min(self.capacity, capacity) <= self.loaded:
            return False
        planes = {portion[0] for portion in self.portions}
        return limit is None or plane in planes or len(planes) < limit

    def load(
        self, plane: int, first: int, count: int, capacity: float, ready: float
    ) -> int:
        """Loads satellites of a plane from a position, as many as fit,
        returning their number."""
        self.capacity = min(self.capacity, capacity)
        take = int(min(count, self.capacity - self.loaded))
        self.portions.append((plane, first, take))
        self.loaded += take
        self.ready = max(self.ready, ready)
        return take


class _Manifest:
    """
    The production and launches of a deployment as they are booked, which
    plans (see `DeploymentSchedule.plan`) and simulations (of the stages they
    deploy, and of restorations) share: the production line of each type of
    satellite, the launches booked (which later ones keep the launch
    interval from, see `_next_slot`), and the production
    added.

    Args:
        deployment (Deployment): The deployment: its schedule, planes, masses,
            and values of planes, which a plan fills as it goes.
        production (list[Production]): The production, to which it adds.
        lines (dict | None): The time from which each type's line is free, or
            `None` for the end of its development.
        booked (list[float] | None): The times of the launches booked, in
            order, or `None` for none.
        late (Callable | None): A function of a type of satellite that gives how
            late its next batch is produced, or `None` for none (see
            `FailureModel.production_delay_years`).
    """

    def __init__(
        self,
        deployment: Deployment,
        production: list[Production],
        lines: dict[Any, float] | None = None,
        booked: list[float] | None = None,
        late: Callable[[Any], float] | None = None,
    ):
        self.deployment, self.schedule = deployment, deployment.schedule
        self.production = production
        self.lines = dict(deployment.development) if lines is None else lines
        self.booked = [] if booked is None else booked
        self.late = late
        # the planned replacements of a sustained constellation due after the end, if
        # its policy anticipates satellites that run out (see `Deployment.upcoming`)
        self.upcoming: list[Launch] = []
        # the time until which launches stand down (see `FailureModel`), and those
        # that wait have flown
        self.grounded = -math.inf
        # the vehicles of shared launches, after those of the deployment
        self.vehicles = itertools.count(
            1
            + max(
                (l.vehicle for l in deployment.launches if l.vehicle is not None),
                default=-1,
            )
        )

    @classmethod
    def resume(
        cls,
        deployment: Deployment,
        production: list[Production],
        late: Callable[[Any], float] | None = None,
    ) -> _Manifest:
        """
        Gets the manifest of a planned deployment as its simulations continue
        it: each type's line free after the production of its planes (or its
        development), and the launches of the plan booked.
        """
        lines = {
            kind: max(
                (
                    batch.end
                    for batch in deployment.production
                    if batch.kind == kind and batch.purpose == "deployment"
                ),
                default=developed,
            )
            for kind, developed in deployment.development.items()
        }
        booked = sorted({launch.time for launch in deployment.launches})
        manifest = cls(deployment, production, lines, booked, late)
        manifest.upcoming = list(deployment.upcoming)
        return manifest

    def plane(self, plane: int) -> tuple[int, Any]:
        """The index and values of a plane (see `DeploymentSchedule`)."""
        values = self.deployment.plane_values
        return plane, values[plane] if plane < len(values) else None

    def capacity(self, plane: int) -> float:
        """The most satellites of a launch to a plane (see `_per_launch`)."""
        kind = self.deployment.planes[plane].kind
        return _per_launch(
            self.schedule, self.deployment.masses.get(kind), self.plane(plane)
        )

    def next_production(
        self, earliest: float, kind: Any, count: int
    ) -> tuple[float, float]:
        """
        Gets the start and end of the production of satellites on their
        type's line, from a time (after the work before them); or, in lots
        (see `DeploymentSchedule.lot_years`), apart from the line, from the
        time (after the development of their type), without producing them.
        """
        if _lot_years(self.schedule, kind) is None:
            begin = max(self.lines[kind], earliest)
        else:
            begin = max(self.deployment.development.get(kind, 0.0), earliest)
        return begin, begin + _production_years(self.schedule, kind, count)

    def produce(
        self, earliest: float, kind: Any, count: int, purpose: str = "deployment"
    ) -> float:
        """
        Produces satellites from a time (see `next_production`), returning
        when they are ready (late, if they are).
        """
        begin, ready = self.next_production(earliest, kind, count)
        if self.late is not None:
            ready += self.late(kind)
        self.lines[kind] = ready
        self.production.append(Production(kind, begin, ready, count, purpose))
        return ready

    def next_slot(self, ready: float) -> float:
        """
        Gets the earliest launch at or after a time that keeps the launch
        interval (see `_next_slot`), after any stand-down and the launches that
        wait for it, without booking it.
        """
        return _next_slot(self.schedule, self.booked, max(ready, self.grounded))

    def slot(self, ready: float) -> float:
        """
        Books the earliest launch at or after a time that keeps the launch
        interval (see `_next_slot`), returning its time.
        """
        time = self.next_slot(ready)
        bisect.insort(self.booked, time)
        return time

    def rebook(self, time: float | None, later: float | None) -> None:
        """Books a launch for a later time, in place of the time booked, if any (or
        `None` for a launch that waits or does not fly)."""
        if time is not None:
            index = bisect.bisect_left(self.booked, time)
            if index < len(self.booked) and self.booked[index] == time:
                del self.booked[index]
        if later is not None:
            bisect.insort(self.booked, later)

    def launch(self, plane: int, ready: float, first: int = 0) -> list[Launch]:
        """
        Launches the satellites of a plane (and its spares in orbit) when
        they are ready, from a position (after those filled otherwise, such
        as by a reconfiguration): in as many launches as they need (see
        `_split`), each at the next launch slot.
        """
        kind, size, spares = self.deployment.planes[plane]
        launches = []
        for satellites in _split(
            self.schedule,
            size + spares - first,
            self.deployment.masses.get(kind),
            self.plane(plane),
        ):
            launches.append(Launch(self.slot(ready), plane, kind, first, satellites))
            first += satellites
        return launches

    def share(self, ready: Sequence[tuple[float, int, int]]) -> dict[int, list[Launch]]:
        """
        Launches the satellites of planes (and their spares in orbit) on
        shared launches (see `DeploymentSchedule.planes_per_launch`), in the
        order the planes are ready: each launch is filled with the satellites
        of planes of a type, up to its capacity (the least of its planes')
        and number of planes, and flies at the next launch slot once they
        are all ready (each plane from a position, see `launch`). The
        launches of several types are filled at the same time, and fly in the
        order they are ready, as are those of planes of several inclinations, if
        satellites transfer from the injection orbits of their launches (see
        `MissionTransfers`). Returns the launches of each plane.
        """
        limit = self.schedule.planes_per_launch
        vehicles: list[_Vehicle] = []
        # that of each type (and, from an injection orbit, of each inclination)
        filling: dict[tuple[Any, int], _Vehicle] = {}
        planner = self.deployment.planner
        for time, plane, first in ready:
            kind, size, spares = self.deployment.planes[plane]
            capacity = self.capacity(plane)
            remaining = size + spares - first
            key = (kind, 0 if planner is None else planner.launch_group(plane))
            while remaining > 0:
                vehicle = filling.get(key)
                if vehicle is None or not vehicle.takes(plane, capacity, limit):
                    vehicle = filling[key] = _Vehicle(kind, capacity, time)
                    vehicles.append(vehicle)
                take = vehicle.load(plane, first, remaining, capacity, time)
                first, remaining = first + take, remaining - take
        vehicles.sort(key=lambda vehicle: vehicle.ready)
        launches: dict[int, list[Launch]] = {}
        for vehicle in vehicles:
            time = self.slot(vehicle.ready)
            shared = len(vehicle.portions) > 1
            identity = next(self.vehicles) if shared else None
            for plane, first, count in vehicle.portions:
                launches.setdefault(plane, []).append(
                    Launch(time, plane, vehicle.kind, first, count, vehicle=identity)
                )
        return launches

    def deploy(
        self,
        planes: Sequence[int],
        earliest: float,
        end: float | None = None,
        filled: Mapping[int, int] | None = None,
    ) -> list[Launch]:
        """
        Deploys planes, as a plan deploys those that are not staged and a
        simulation the planes of a stage (with the transfers of their
        satellites, see `Launch.transfers`): produces the satellites of each
        (and its spares in orbit) on its type's line from a time (after the
        work before them), in order; launches each plane when they are ready
        (see `launch`, or `share` for launches shared by planes), in the
        order the planes are ready; and adds the planned replacements of
        their satellites (see `replace`). Returns
        the launches, then the replacements. A plane produced as a lot (see
        `DeploymentSchedule.lot_years`) is produced just before its first
        launch, which may wait for a slot. The positions of a plane that are
        `filled` otherwise (its first ones, such as by satellites moved into
        it, see `Stage.reconfigure`) are neither produced nor launched.
        """
        filled = {} if filled is None else filled
        ready = []
        for plane in planes:
            kind, size, spares = self.deployment.planes[plane]
            count = size + spares - filled.get(plane, 0)
            if count > 0:
                time = self.produce(earliest, kind, count)
                ready.append((time, plane, len(self.production) - 1))
        if not ready:
            return []
        ready.sort(key=lambda item: item[0])
        if self.schedule.planes_per_launch == 1:
            of_plane = {
                plane: self.launch(plane, time, filled.get(plane, 0))
                for time, plane, _ in ready
            }
        else:
            of_plane = self.share(
                [(time, plane, filled.get(plane, 0)) for time, plane, _ in ready]
            )
        launches = []
        for _, plane, index in ready:
            launched = of_plane[plane]
            launches.extend(launched)
            batch = self.production[index]
            lot = _lot_years(self.schedule, batch.kind)
            first = min(launch.time for launch in launched)
            if lot is not None and first > batch.end:
                # (just in time for the launch)
                self.production[index] = Production(
                    batch.kind, first - lot, first, batch.satellites, batch.purpose
                )
        if end is None:  # a mission that begins at the first launch
            end = min(launch.time for launch in launches) + self.schedule.years
        known = len(self.upcoming)
        launches += self.replace(launches, end)
        planner = self.deployment.planner
        if planner is None:
            return launches
        begin = end - self.schedule.years
        self.upcoming[known:] = planner.launch(self.upcoming[known:], begin)
        return planner.launch(launches, begin)

    def _late(
        self, portions: Sequence[tuple[int, int, int]], time: float, end: float
    ) -> bool:
        """Whether the satellites of a launch (by plane, first position, and
        number), before the end of a mission, all reach their places after it."""
        planner = self.deployment.planner
        if planner is None or time >= end - 1e-9:
            return False
        places = [
            (plane, first + k) for plane, first, count in portions for k in range(count)
        ]
        begin = end - self.schedule.years
        return time + planner.soonest(places, time - begin) >= end - 1e-9

    def replace(self, launches: Sequence[Launch], end: float) -> list[Launch]:
        """
        Adds the planned replacements of the satellites of launches at the end
        of their design life (see `DeploymentSchedule`), returning their
        launches: of the positions of the layout that a launch carries (not
        of spares in orbit, which do not age), each produced just before it
        is needed (at the production rate, apart from the line) and launched
        at the next launch slot then, in the order they are needed, and
        replaced in turn a design life after that launch (whether or not its
        satellites drift to their places from there). A replacement that no
        slot before the end of the mission launches, or whose satellites would
        all reach their places after it, is not produced, but
        for a sustained constellation, whose replacements are produced after
        the end (their production begun within the development years of
        their type after it), though not launched. The satellites of a
        shared launch (see `share`) are replaced together, on a shared
        launch.
        """
        schedule = self.schedule
        queue: list = []
        order = itertools.count()
        # the positions of the layout that each launch (or shared vehicle)
        # carries, which its replacements carry again
        carried: dict[Any, list] = {}
        for index, launch in enumerate(launches):
            built = self.deployment.planes[launch.plane].satellites
            count = min(launch.first + launch.satellites, built) - launch.first
            key = (None, index) if launch.vehicle is None else launch.vehicle
            entry = carried.setdefault(key, [launch.time, launch.kind, []])
            if count > 0:
                entry[2].append((launch.plane, launch.first, count))
        for time, kind, portions in carried.values():
            life = _per_type(schedule.design_life, kind, "design life")
            if life is not None and portions:
                item = (kind, tuple(portions), life)
                heapq.heappush(queue, (time + life, next(order), 1, item))
        replacements = []
        while queue:
            need, _, generation, item = heapq.heappop(queue)
            kind, portions, life = item
            count = sum(portion[2] for portion in portions)
            begin = need - _production_years(schedule, kind, count)
            time = math.inf
            if need < end - 1e-9:
                time = _next_slot(schedule, self.booked, need)
                if not schedule.sustained and self._late(portions, time, end):
                    time = math.inf
            flies = time < end - 1e-9
            anticipated = (
                schedule.sustained and self.deployment.policy.anticipation_years > 0
            )
            if flies or anticipated:
                vehicle = next(self.vehicles) if len(portions) > 1 else None
                (replacements if flies else self.upcoming).extend(
                    Launch(
                        time if time < math.inf else need,
                        plane,
                        kind,
                        first,
                        carried_count,
                        generation,
                        "replacement",
                        vehicle=vehicle,
                    )
                    for plane, first, carried_count in portions
                )
            if flies:
                bisect.insort(self.booked, time)
                following = time + life
            elif (
                schedule.sustained
                and begin
                < end
                + float(_per_type(schedule.development_years, kind, "development"))
                - 1e-9
            ):
                following = need + life  # produced after the end, not launched
            else:
                continue
            self.production.append(Production(kind, begin, need, count, "replacement"))
            heapq.heappush(queue, (following, next(order), generation + 1, item))
        return replacements
