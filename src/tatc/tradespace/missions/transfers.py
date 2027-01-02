"""
Transfers of the satellites of missions between orbits (`MissionTransfers`):
from the injection orbits of their launches to their places in the
constellation, by drifting to the planes that launches share; into the planes of
later stages; and of spares in orbit to the places of failed satellites. Their
times and delta-v follow from the orbits of the satellites (see
`tatc.sizing.plan_transfer`), rather than being given.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import itertools
import math
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, replace
from datetime import datetime, timedelta
from functools import cached_property
from typing import TYPE_CHECKING, Any

from ..._core.time import shift_time
from ...constants import EARTH_MEAN_RADIUS, JULIAN_YEAR_S
from ...schemas import Satellite
from ...sizing import (
    OrbitTransfer,
    SpacecraftSizing,
    compute_transfer_delta_v,
    plan_launch_transfers,
    plan_transfer,
    plan_transfer_to,
)
from ...sizing.transfers import SAME_INCLINATION
from ..nodes import Infeasible

if TYPE_CHECKING:
    from .deployment import Stage
    from .events import Launch, PlannedPlane
    from .failures import RestorationPolicy
    from .mission import Capability


def to_years(duration: timedelta) -> float:
    """
    Gets a duration in (Julian) years.

    Args:
        duration (datetime.timedelta): The duration.

    Returns:
        float: the years
    """
    return duration.total_seconds() / JULIAN_YEAR_S


@dataclass(frozen=True)
class MissionTransfers:
    """
    How the satellites of a mission move between orbits (see
    `MissionPlan.transfers` and `DeploymentSchedule.plan`).

    With an `injection_altitude`, each launch injects its satellites together in
    a circular orbit at that altitude, and each then raises (or lowers) its orbit
    to its place in the constellation. The satellites of the planes that share a
    launch (see `DeploymentSchedule.planes_per_launch`) reach their planes by
    drifting: the plane of an orbit at another altitude turns at another rate, so
    that one plane is reached at once and the others in turn, over months (see
    `tatc.sizing.plan_launch_transfers`). Planes of different inclinations do not
    share a launch then. By default, satellites wait in the injection
    orbit, which takes the least delta-v; with a `launch_delta_v`, each drifts at
    the altitude from which it arrives the soonest within that delta-v.

    A satellite operates from its arrival. Its life, its design life, and the
    cost of its operations are from its launch, and a planned replacement takes
    over when it arrives. With `observe`, the satellites of the deployment (and of
    its stages) operate from their launch, and observe from their transfer orbits
    on the way: the phases of the mission are then evaluated with these orbits, at
    the dates of its windows, which the plan must have (see
    `MissionPlan.window_years`). These should be several in the time of a
    transfer: a warning tells if none is during the longest, whose orbit would then be
    evaluated at a date after the satellite arrives.

    With a `delta_v`, the time to reconfigure a constellation (see
    `Stage.transfer_years`) and for a spare in orbit to take the place of a
    failed satellite (see `RestorationPolicy.drift_years`) are computed where they
    are `None`: the soonest that each satellite arrives within that delta-v. A
    spare is taken to start from the other side of its plane, the farthest it may
    be, as the position of spares is not modeled. A satellite in orbit may be a
    spare without being planned as one, such as a restoration that arrives after a
    planned replacement, so a policy that computes this time needs the `delta_v`
    whether or not it plans spares in orbit. The time in which the satellites left
    in a plane spread along it after a failure is computed in the same way (see
    `RestorationPolicy.respacings`).

    A satellite whose plane is reconfigured while it is on its way first reaches
    its place there, and moves on from it. Those launched to the plane later are
    injected for the places of the satellites moved from there instead (which must
    be of one inclination with the others of their launch).

    The transfers of satellites of near-circular orbits with periods below 225
    minutes are modeled, without drag (see `tatc.sizing.plan_transfer`). A design
    whose satellites cannot reach their places is infeasible (see `Infeasible`).

    Args:
        injection_altitude (float | None): The mean altitude (meters) of the
            orbit in which launches inject satellites, or `None` to launch them
            directly to their places.
        launch_delta_v (float | None): The most delta-v (meters per second) of
            the transfer of a satellite from its injection to its place, or
            `None` to wait in the injection orbit for the least.
        delta_v (float | None): The most delta-v (meters per second) of each
            later transfer of a satellite (into the planes of a stage, of a spare,
            or along its plane), or `None` if the plan has no transfers to compute. A
            satellite is sized for as many of them as it may make.
        acceleration (float | None): The acceleration (meters per second squared)
            of continuous thrust, or `None` for impulses.
        min_altitude (float): The least altitude (meters) at which to drift.
        observe (bool): Whether satellites observe on the way from their
            injection to their places.

    Example:
        Six planes on one launch, whose satellites observe as they drift::

            from tatc.tradespace import (
                DeploymentSchedule,
                MissionPlan,
                MissionTransfers,
            )

            schedule = DeploymentSchedule(years=5, planes_per_launch=None)
            transfers = MissionTransfers(injection_altitude=516e3, observe=True)
            plan = MissionPlan(schedule, transfers=transfers, window_years=0.1)
    """

    injection_altitude: float | None = None
    launch_delta_v: float | None = None
    delta_v: float | None = None
    acceleration: float | None = None
    min_altitude: float = 300e3
    observe: bool = False

    def __post_init__(self):
        for name in ("injection_altitude", "delta_v", "launch_delta_v", "acceleration"):
            value = getattr(self, name)
            if value is not None and not value > 0:
                raise ValueError(f"{name} must be positive")
        if self.min_altitude < 0:
            raise ValueError("min_altitude must not be negative")
        if self.injection_altitude is None:
            if self.launch_delta_v is not None:
                raise ValueError("launch_delta_v needs an injection_altitude")
            if self.observe:
                raise ValueError("observe needs an injection_altitude")

    def size(
        self, sizing: SpacecraftSizing, satellite: Satellite, moves: int = 0
    ) -> SpacecraftSizing:
        """
        Gets the assumptions by which to size a satellite with the delta-v of its
        transfers: from the injection altitude (in place of the injection of the
        sizing, as the orbit is circular and of the inclination of the satellite),
        with all of the `launch_delta_v`, if given, and of the `delta_v`, for each
        time that it may move later.

        Args:
            sizing (SpacecraftSizing): The assumptions of its sizing.
            satellite (Satellite): The satellite.
            moves (int): The most times that it may move later: as a spare, by
                each stage that reconfigures its plane in turn, and to keep its
                plane evenly spaced.

        Returns:
            SpacecraftSizing: the assumptions
        """
        update: dict[str, Any] = {}
        other = sizing.other_delta_v
        if self.injection_altitude is not None:
            update["injection_altitude"] = self.injection_altitude
            update["injection_apogee_altitude"] = None
            update["injection_inclination"] = None
            if self.launch_delta_v is not None:
                elements = satellite.orbit.to_gp_orbit().elements[0]
                raising = compute_transfer_delta_v(
                    self.injection_altitude,
                    float(elements.get_semimajor_axis()) - EARTH_MEAN_RADIUS,
                )
                other += max(self.launch_delta_v - float(raising), 0.0)
        if self.delta_v is not None:
            other += moves * self.delta_v
        update["other_delta_v"] = other
        return sizing.model_copy(update=update)


def _count_moves(stages: Sequence[Stage]) -> int:
    """
    Counts the most moves of a satellite over times to compute, by stages that
    reconfigure in turn the planes of those before them: each after the other, as a
    satellite moves with the first stage that reconfigures its plane.
    """

    def count(index: int, before: frozenset[int]) -> int:
        """The most moves from that of a stage, after those of others."""
        stage, before = stages[index], before | {index}
        following = (
            count(k, before)
            for k, other in enumerate(stages)
            if k not in before
            and set(other.reconfigure) & set(stage.planes)
            and (
                other.on_failure
                or stage.on_failure
                or max(other.times) >= min(stage.times)
            )
        )
        return int(stage.transfer_years is None) + max(following, default=0)

    return max(
        (count(k, frozenset()) for k, stage in enumerate(stages) if stage.reconfigure),
        default=0,
    )


def check_transfers(
    transfers: MissionTransfers | None,
    policy: RestorationPolicy,
    stages: Sequence[Stage],
    capability: Capability | None,
) -> int:
    """
    Checks the transfers of a deployment, returning the most times that one of its
    satellites may move after it is launched, over times to compute.

    Args:
        transfers (MissionTransfers | None): The transfers, if any.
        policy (RestorationPolicy): The policy of its spares.
        stages (Sequence[Stage]): Its stages.
        capability (Capability | None): The capability of its satellites.

    Returns:
        int: the most times

    Raises:
        ValueError: If a time is to be computed without a delta-v, or satellites
            observe on the way in a mission without windows.
    """
    # (a restoration that is not needed when it arrives is a spare in orbit, whether
    # or not the policy has any)
    crosses = policy.restore and policy.drift_years is None
    moves = int(crosses) + _count_moves(stages)
    if policy.respace_years is None:
        moves += policy.respacings
    if moves and (transfers is None or transfers.delta_v is None):
        raise ValueError(
            "a drift_years, transfer_years, or respace_years of None is computed from "
            + "the delta_v of the transfers of the plan (see MissionTransfers)"
        )
    if transfers is not None and transfers.observe:
        if capability is None or capability.windows is None:
            raise ValueError(
                "satellites that observe in transfer need the windows of their "
                + "mission (see MissionPlan.window_years)"
            )
    return moves


class TransferPlanner:
    """
    The transfers of the satellites of a deployment, planned from their orbits at
    the dates of the mission, each once.

    Args:
        transfers (MissionTransfers): The transfers.
        planes (Sequence[PlannedPlane]): The planes of the deployment.
        satellites (Sequence[Satellite | str]): Their satellites, in order.
        start (datetime.datetime | None): The date of the first launch, or `None`
            for the epoch of the first satellite.

    Raises:
        ValueError: If the satellites are given by name, without orbits, or are
            not those of the planes.
    """

    def __init__(
        self,
        transfers: MissionTransfers,
        planes: Sequence[PlannedPlane],
        satellites: Sequence[Satellite | str],
        start: datetime | None = None,
    ):
        if not all(isinstance(satellite, Satellite) for satellite in satellites):
            raise ValueError(
                "transfers need the satellites of a capability, not their names"
            )
        if len(satellites) != sum(plane.satellites for plane in planes):
            raise ValueError("the satellites are not those of the planes")
        self.transfers = transfers
        self.planes = planes
        self.orbits = [satellite.orbit for satellite in satellites]
        self.offsets = [
            0,
            *itertools.accumulate(plane.satellites for plane in planes),
        ]
        if start is None:
            start = self.orbits[0].to_gp_orbit().elements[0].epoch
        self.start = start
        self._memory: dict[Any, Any] = {}

    def _orbit(self, plane: int, position: int) -> Any:
        """The orbit of a position of a plane (of its first, for its spares)."""
        built = self.planes[plane].satellites
        return self.orbits[self.offsets[plane] + (position if position < built else 0)]

    def _plan(self, key: Any, plan: Callable[[], Any]) -> Any:
        """Plans transfers once, those that are not possible as `Infeasible`."""
        if key not in self._memory:
            try:
                self._memory[key] = plan()
            except (ValueError, OverflowError) as error:
                # (of a transfer that takes longer than dates can tell)
                late = isinstance(error, OverflowError)
                reason = "it would take thousands of years" if late else error
                raise Infeasible(f"a satellite cannot reach its place: {reason}") from (
                    error
                )
        return self._memory[key]

    @cached_property
    def _launch_groups(self) -> dict[int, int]:
        """The group of planes of one inclination of each plane."""
        inclinations = sorted(
            (self._orbit(index, 0).to_gp_orbit().elements[0].inclination, index)
            for index, plane in enumerate(self.planes)
            if plane.satellites > 0
        )
        groups, group, lowest = {}, 0, -math.inf
        for inclination, index in inclinations:
            if inclination - lowest > SAME_INCLINATION:
                group, lowest = group + 1, inclination
            groups[index] = group
        return groups

    def launch_group(self, plane: int) -> int:
        """
        Gets the group of the planes with which a plane may share a launch: any,
        without an injection, or else those of its inclination, as a launch injects
        its satellites at one.

        Args:
            plane (int): The plane.

        Returns:
            int: the index of the group
        """
        if self.transfers.injection_altitude is None:
            return 0
        return self._launch_groups[plane]

    def _date(self, since_launch: float) -> datetime:
        """The date of a time of the mission (years after the first launch)."""
        return shift_time(
            self.start, timedelta(seconds=round(since_launch * JULIAN_YEAR_S))
        )

    def _inject(
        self, places: tuple[tuple[int, int], ...], start: datetime
    ) -> tuple[OrbitTransfer, ...]:
        """Plans the transfers of a launch at a date to places (by plane and
        position)."""
        return self._plan(
            (places, start),
            lambda: tuple(
                plan_launch_transfers(
                    [self._orbit(*place) for place in places],
                    start,
                    self.transfers.injection_altitude,
                    delta_v=self.transfers.launch_delta_v,
                    acceleration=self.transfers.acceleration,
                    min_altitude=self.transfers.min_altitude,
                )
            ),
        )

    def inject(
        self, places: Iterable[tuple[int, int]], since_launch: float
    ) -> tuple[OrbitTransfer, ...]:
        """
        Gets the transfers of the satellites of one launch from their injection to
        their places.

        Args:
            places (Iterable[tuple[int, int]]): The plane and position of each.
            since_launch (float): The time of the launch (years after the first).

        Returns:
            tuple[OrbitTransfer, ...]: the transfer of each
        """
        return self._inject(tuple(places), self._date(since_launch))

    def soonest(self, places: Iterable[tuple[int, int]], since_launch: float) -> float:
        """
        Gets the time (years) in which the first of the satellites of one launch
        reaches its place (none without an injection).

        Args:
            places (Iterable[tuple[int, int]]): The plane and position of each.
            since_launch (float): The time of the launch (years after the first).

        Returns:
            float: the time
        """
        if self.transfers.injection_altitude is None:
            return 0.0
        planned = self.inject(places, since_launch)
        return min(to_years(transfer.duration) for transfer in planned)

    def launch(self, launches: Iterable[Launch], begin: float) -> list[Launch]:
        """
        Adds the transfers of their satellites to launches (see
        `Launch.transfers`), those of a shared vehicle together.

        Args:
            launches (Iterable[Launch]): The launches.
            begin (float): The time of the first launch of the mission (years).

        Returns:
            list[Launch]: the launches, in order
        """
        launches = list(launches)
        if self.transfers.injection_altitude is None:
            return launches
        vehicles: dict[Any, list[int]] = {}
        for index, launch in enumerate(launches):
            key = (launch.vehicle, None if launch.vehicle is not None else index)
            vehicles.setdefault(key, []).append(index)
        for indices in vehicles.values():
            places = [place for index in indices for place in launches[index].places]
            planned = iter(self.inject(places, launches[indices[0]].time - begin))
            for index in indices:
                launch = launches[index]
                transfers = tuple(itertools.islice(planned, launch.satellites))
                launches[index] = replace(launch, transfers=transfers)
        return launches

    def restore(self, plane: int, positions: Sequence[int]) -> list[float]:
        """
        Gets the times (years) in which the satellites of a launch to one plane
        reach their positions, which do not depend on its date.

        Args:
            plane (int): The plane.
            positions (Sequence[int]): The positions.

        Returns:
            list[float]: the time of each
        """
        if self.transfers.injection_altitude is None:
            return [0.0] * len(positions)
        places = tuple((plane, position) for position in positions)
        return [to_years(t.duration) for t in self._inject(places, self.start)]

    def move(
        self, source: tuple[int, int], target: tuple[int, int], since_launch: float
    ) -> float:
        """
        Gets the time (years) in which a satellite moves to another place.

        Args:
            source (tuple[int, int]): Its plane and position.
            target (tuple[int, int]): Those to which it moves.
            since_launch (float): When it starts (years after the first launch).

        Returns:
            float: the time
        """
        start = self._date(since_launch)
        return self._plan(
            (source, target, start),
            lambda: to_years(
                plan_transfer_to(
                    self._orbit(*source),
                    self._orbit(*target),
                    start,
                    delta_v=self.transfers.delta_v,
                    acceleration=self.transfers.acceleration,
                    min_altitude=self.transfers.min_altitude,
                ).duration
            ),
        )

    @cached_property
    def _shapes(self) -> dict[int, int]:
        """The first plane of the altitude and inclination of each plane, whose right
        ascensions, and those of its satellites, keep their distances."""
        shapes: dict[int, int] = {}
        found: list[tuple[int, float, float]] = []
        for index, plane in enumerate(self.planes):
            if plane.satellites == 0:
                continue
            elements = self._orbit(index, 0).to_gp_orbit().elements[0]
            axis, tilt = float(elements.get_semimajor_axis()), elements.inclination
            same = (
                k for k, a, i in found if abs(a - axis) < 1 and abs(i - tilt) < 1e-6
            )
            shapes[index] = next(same, index)
            if shapes[index] == index:
                found.append((index, axis, tilt))
        return shapes

    def distinct_trips(self) -> list[tuple[tuple[int, int], tuple[int, int]]]:
        """
        Gets the trips between satellites that show whether all are possible within a
        delta-v (see `visit`): between the first planes of each two altitudes and
        inclinations, and for each of these, between the two planes the farthest apart
        in right ascension, and across the plane of the most satellites.

        Returns:
            list[tuple[tuple[int, int], tuple[int, int]]]: the plane and position of the
                source and of the target of each
        """
        groups: dict[int, list[int]] = {}
        for plane, shape in self._shapes.items():
            groups.setdefault(shape, []).append(plane)
        trips = [
            ((source, 0), (target, 0))
            for source, target in itertools.permutations(groups, 2)
        ]
        nodes = {
            plane: self._orbit(plane, 0).get_right_ascension_ascending_node()
            for plane in self._shapes
        }

        def separate(pair: tuple[int, int]) -> float:
            return abs((nodes[pair[0]] - nodes[pair[1]] + 180) % 360 - 180)

        for planes in groups.values():
            if len(planes) > 1:
                source, target = max(itertools.combinations(planes, 2), key=separate)
                trips.append(((source, 0), (target, 0)))
            largest = max(planes, key=lambda plane: self.planes[plane].satellites)
            if self.planes[largest].satellites > 1:
                across = self.planes[largest].satellites // 2
                trips.append(((largest, 0), (largest, across)))
        return trips

    def visit(
        self,
        source: tuple[int, int],
        target: tuple[int, int],
        since_launch: float,
        delta_v: float,
    ) -> float:
        """
        Gets the time (years) in which a servicer travels from one satellite to
        another, which does not depend on the date between planes of one altitude and
        inclination.

        Args:
            source (tuple[int, int]): The plane and position where it is.
            target (tuple[int, int]): Those of the satellite.
            since_launch (float): When it starts (years after the first launch).
            delta_v (float): The most delta-v (meters per second) that it uses.

        Returns:
            float: the time
        """
        if source == target:
            return 0.0
        fixed = self._shapes[source[0]] == self._shapes[target[0]]
        start = self.start if fixed else self._date(since_launch)
        return self._plan(
            (source, target, start, delta_v),
            lambda: to_years(
                plan_transfer_to(
                    self._orbit(*source),
                    self._orbit(*target),
                    start,
                    delta_v=delta_v,
                    acceleration=self.transfers.acceleration,
                    min_altitude=self.transfers.min_altitude,
                ).duration
            ),
        )

    def spare(self, plane: int) -> float:
        """
        Gets the time (years) in which a spare in orbit crosses to the other side
        of its plane.

        Args:
            plane (int): The plane.

        Returns:
            float: the time
        """
        return self._along(plane, 180.0)

    def shift(self, plane: int, change: float) -> float:
        """
        Gets the time (years) in which satellites move along their plane, ahead or
        behind, whichever takes longer.

        Args:
            plane (int): The plane.
            change (float): The size of the change of their positions (degrees).

        Returns:
            float: the time
        """
        return max(self._along(plane, sign * round(change, 6)) for sign in (1, -1))

    def _along(self, plane: int, change: float) -> float:
        """The time (years) of a change of position (degrees) along a plane."""
        return self._plan(
            ("along", plane, change),
            lambda: to_years(
                plan_transfer(
                    self._orbit(plane, 0),
                    self.start,
                    phase_change=change,
                    delta_v=self.transfers.delta_v,
                    acceleration=self.transfers.acceleration,
                    min_altitude=self.transfers.min_altitude,
                ).duration
            ),
        )
