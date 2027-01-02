"""
Simulated missions: the history of a deployment with failures and
restorations (see `Deployment.simulate`, whose simulation is in the module
`simulation`), the decisions of the rules of its stages, the phases of a
mission in which constant sets of satellites operate, and their evaluation
over the study's representative period and combination over the mission;
and the mission of a replicate of a design of an observation study
(`Mission`), which an evaluation plans (see `MissionPlan`) and summarizes
into its record.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass, field, replace
from datetime import datetime, timedelta
from functools import cached_property, partial
from typing import TYPE_CHECKING, Any, NamedTuple

import numpy as np
import pandas as pd

from ..._core.time import get_elapsed_time, shift_time
from ...constants import JULIAN_YEAR_S
from ...schemas import Satellite
from .cache import get_satellite_key
from ..criteria import Requirement
from .events import Launch, PlannedPlane, Production, count_launches
from ..memory import Forgetful
from ..references import _given_design, _given_period

if TYPE_CHECKING:
    from .cashflows import Economics
    from .cost import CostEstimate, CostModel
    from .deployment import Deployment, DeploymentSchedule
    from .parking import Resupply
    from .servicing import Servicing
    from .plans import Failures
    from ...sizing import OrbitTransfer
    from ..processes import Paths
    from ..space import Design


@dataclass(frozen=True)
class Phase:
    """
    A phase of a mission, in which a set of satellites operates (see
    `MissionHistory.phases`).
    """

    start: float
    """float: The start (years from the start of development)."""
    end: float
    """float: The end (years from the start of development)."""
    satellites: tuple[str, ...]
    """tuple[str, ...]: The names of the satellites that operate."""
    transfers: Mapping[str, OrbitTransfer] = field(
        default_factory=dict, repr=False, hash=False
    )
    """Mapping[str, OrbitTransfer]: The transfers of those that observe on the
    way to their places, by name (see `MissionTransfers.observe`)."""
    shifts: Mapping[str, float] = field(default_factory=dict, repr=False, hash=False)
    """Mapping[str, float]: The shifts along their planes (degrees, positive ahead)
    of those that left their places after others failed, by name (see
    `RestorationPolicy.respacings`)."""
    lost: Mapping[str, tuple[str, ...]] = field(
        default_factory=dict, repr=False, hash=False
    )
    """Mapping[str, tuple[str, ...]]: The instruments that failed of those that
    operate without them, by name (see `FailureModel.instruments`)."""

    @property
    def duration(self) -> float:
        """float: The duration (years)."""
        return self.end - self.start


_PHASE_COLUMNS = ("start", "end", "duration", "satellites")
"""The columns of the evaluations of phases that are not metrics (see
`evaluate_phases`)."""


def _names(satellites: Sequence[Satellite | str]) -> list[str]:
    return [s.name if isinstance(s, Satellite) else str(s) for s in satellites]


def _position_names(
    planes: Sequence[PlannedPlane], satellites: Sequence[Satellite | str]
) -> dict[tuple[int, int], str]:
    """
    Gets the name of the satellite at each position of each plane (by plane
    and position) of satellites in the order of the planes, without spares
    (see `MissionHistory.phases`), raising a `ValueError` if their numbers
    differ, or if several satellites have the same name (whose observations
    are not apart).
    """
    names = _names(satellites)
    positions = [
        (plane, position)
        for plane, (_, built, _) in enumerate(planes)
        for position in range(built)
    ]
    if len(names) != len(positions):
        raise ValueError(
            f"expected {len(positions)} satellites for the planes, not {len(names)}"
        )
    if len(set(names)) != len(names):
        raise ValueError("the satellites of the planes need distinct names")
    return dict(zip(positions, names))


def _operates(
    operating: Mapping[tuple[int, int], Sequence[tuple[float, float]]],
    positions: Sequence[tuple[int, int]],
    bounds: np.ndarray,
) -> np.ndarray:
    """
    Gets whether the satellite at each position (columns) operates in each of
    the periods between bounds (rows), at the middle of the period, from the
    intervals in which each operates (see `MissionHistory.operating`).
    """
    spans = [
        (column, start, stop)
        for column, position in enumerate(positions)
        for start, stop in operating.get(position, ())
    ]
    middles = (bounds[:-1] + bounds[1:]) / 2
    changes = np.zeros((len(middles) + 1, len(positions)), dtype=int)
    if spans:
        columns, starts, stops = (np.array(values) for values in zip(*spans))
        # each change applies to the periods whose middles are at or after it
        np.add.at(changes, (np.searchsorted(middles, starts), columns), 1)
        np.add.at(changes, (np.searchsorted(middles, stops), columns), -1)
    return np.cumsum(changes, axis=0)[:-1] > 0


def _satellite_keys(satellites: Sequence[Satellite | str]) -> dict[str, str]:
    """
    Gets the keys of satellites in a cache of their metrics (see
    `PhaseCache`), by name: of their content (see `get_satellite_key`), or
    their names, if given as names.
    """
    return {
        name: get_satellite_key(s) if isinstance(s, Satellite) else name
        for name, s in zip(_names(satellites), satellites)
    }


class Failure(NamedTuple):
    """A failure of a satellite (see `MissionHistory.failures`)."""

    time: float
    """float: The time of the failure (years from the start of development)."""
    plane: int
    """int: The plane (its index)."""
    position: int
    """int: The position in the plane."""
    cause: str
    """str: `"life"`, `"launch"` (lost in a launch), `"propellant"` (that ran out, see
    `PropellantSupply`), or `"instruments"` (all of which failed, see
    `FailureModel.instruments`)."""


class Impairment(NamedTuple):
    """
    A satellite that operates without one of its instruments, which failed (see
    `FailureModel.instruments` and `MissionHistory.impairments`).
    """

    time: float
    """float: The time from which it does (years from the start of development): the
    failure of the instrument, or the arrival of the satellite, if later."""
    end: float
    """float: The time until which it operates there."""
    plane: int
    """int: The plane (its index)."""
    position: int
    """int: The position in the plane."""
    instrument: str
    """str: The name of the instrument."""


class Restoration(NamedTuple):
    """A restoration of a failed satellite (see `MissionHistory.restorations`)."""

    plane: int
    """int: The plane (its index)."""
    position: int
    """int: The position in the plane."""
    failed: float
    """float: The time of the failure (years from the start of development): of the
    satellite, or of its critical instrument, or if it still operated, the time of the
    restoration (see `RestorationPolicy.anticipation_years`)."""
    restored: float
    """float: The time of the restoration."""
    source: str
    """str: `"orbit"` (a spare in orbit), `"ground"` (a spare on the ground),
    `"production"` (a satellite produced when needed), or `"service"` (the same
    satellite, refueled or repaired, see `RestorationPolicy.servicing`)."""


class Move(NamedTuple):
    """
    A satellite moved by a reconfiguration (see `Stage.reconfigure` and
    `MissionHistory.moves`), or retired by it.
    """

    time: float
    """float: The start of the move (years from the start of development)."""
    plane: int
    """int: The plane it left (its index)."""
    position: int
    """int: The position it left."""
    to_plane: int | None
    """int | None: The plane it moved to, or `None` if retired."""
    to_position: int | None
    """int | None: The position it moved to, or `None` if retired."""
    arrival: float
    """float: The time it arrived (its start, if retired)."""


class Arrival(NamedTuple):
    """
    A satellite that operates from its launch while it transfers to its place
    (see `MissionTransfers.observe` and `MissionHistory.transfers`).
    """

    time: float
    """float: The time of its launch (years from the start of development)."""
    arrival: float
    """float: The time at which it arrives, if it does not fail before."""
    end: float
    """float: The time until which it operates in transfer: its arrival, or
    before, its failure, its retirement, or the end of the mission."""
    plane: int
    """int: The plane (its index)."""
    position: int
    """int: The position in the plane."""
    transfer: OrbitTransfer
    """OrbitTransfer: Its transfer."""


class Respacing(NamedTuple):
    """
    A satellite that operates away from its place, to which it moved along its
    plane after others failed (see `RestorationPolicy.respacings` and
    `MissionHistory.respaced`).
    """

    time: float
    """float: The time at which it arrived there (years from the start of
    development)."""
    end: float
    """float: The time until which it operates there: its failure or replacement
    in its place, the arrival of its next move, or the end of the mission."""
    plane: int
    """int: The plane (its index)."""
    position: int
    """int: The position in the plane."""
    shift: float
    """float: Its shift along the plane from the place of the position (degrees,
    positive ahead)."""


@dataclass
class MissionHistory:
    """
    The history of a simulated mission (see `Deployment.simulate`): what is
    produced and launched (as a deployment, which a `CostModel` prices), when
    satellites fail and are restored, and when each operates.
    """

    deployment: Deployment
    """Deployment: The planned deployment."""
    production: list[Production] = field(default_factory=list)
    """list[Production]: The production of satellites, in order."""
    launches: list[Launch] = field(default_factory=list)
    """list[Launch]: The launches, in order."""
    unflown: list[Launch] = field(default_factory=list)
    """list[Launch]: The planned launches booked before the end of the mission that
    did not fly, at the times for which they were booked: those late until after
    the end (see `FailureModel`), and those of satellites without a place to go to,
    as a reconfiguration retired their planes before (see `Stage.reconfigure`)."""
    operating: dict[tuple[int, int], list[tuple[float, float]]] = field(
        default_factory=dict
    )
    """dict: The intervals in which the satellite at each position of each
    plane (by plane and position) operates."""
    parked: list[tuple[float, float, int]] = field(default_factory=list)
    """list: The intervals in which spares wait in orbit, and their number."""
    failures: list[Failure] = field(default_factory=list)
    """list[Failure]: The failures: their time, plane, position, and cause
    (see `Failure.cause`)."""
    spare_failures: list[tuple[float, int | None]] | None = None
    """list | None: When spares in orbit failed as they waited, or on the way to their
    planes, and their planes (`None` in a parking orbit), if they age (see
    `FailureModel.spare_aging`)."""
    restorations: list[Restoration] = field(default_factory=list)
    """list[Restoration]: The restorations: their plane, position, the time
    of the failure and of the restoration, and the source (`"orbit"`,
    `"ground"`, `"production"`, or `"service"`)."""
    moves: list[Move] = field(default_factory=list)
    """list[Move]: The satellites moved by reconfigurations (see
    `Stage.reconfigure`), and those retired by them."""
    retired: dict[tuple[int, int], float] = field(default_factory=dict)
    """dict: When each position (by plane and position) was retired by a
    reconfiguration without a satellite moved from it, whether its satellite
    operated until then or not (years from the start of development)."""
    moved_to: dict[tuple[int, int], tuple[int, int]] = field(default_factory=dict)
    """dict: The position (by plane and position) to which a reconfiguration
    moved the satellites of each position, whether one operated there then or
    not."""
    redirected: dict[tuple[int, int], float] = field(default_factory=dict)
    """dict: When the first satellite of each position (by plane and position)
    reaches it, of those launched there rather than to the position for which they
    were booked, as a reconfiguration retired its plane before (years from the start
    of development)."""
    transfers: list[Arrival] = field(default_factory=list)
    """list[Arrival]: The satellites that operate from their launch, on the way
    to their places (see `MissionTransfers.observe`)."""
    respaced: list[Respacing] = field(default_factory=list)
    """list[Respacing]: The satellites that operate away from their places, after
    others of their planes failed (see `RestorationPolicy.respacings`)."""
    respacings: int = 0
    """int: The moves of satellites along their planes, each of one satellite, to
    space them evenly after others fail or are restored."""
    stored: list[tuple[float, float, int]] = field(default_factory=list)
    """list: The intervals in which satellites wait on the ground for a plane, or for
    those that share them, and their number (see `OrderPolicy.ground_spares`)."""
    transits: list[tuple[float, float, int]] = field(default_factory=list)
    """list: The intervals in which satellites transfer from their launch to
    their places without operating, and their number."""
    resupplies: list[Resupply] = field(default_factory=list)
    """list[Resupply]: The orders of spares that parking orbits sent to planes (see
    `RestorationPolicy.resupply`)."""
    stocks: list[tuple[float, float, int, int]] = field(default_factory=list)
    """list: The intervals in which the spares of each parking orbit are constant, from
    the first launch of its type: its index, and their number (also among those
    `parked`)."""
    instruments: dict[tuple[int, int], tuple[str, ...]] = field(default_factory=dict)
    """dict: The instruments that may fail of the satellites of each position (by plane
    and position), if any may (see `FailureModel.instruments`)."""
    impairments: list[Impairment] = field(default_factory=list)
    """list[Impairment]: The satellites that operate without an instrument that
    failed, by instrument."""
    instrument_failures: int = 0
    """int: The instruments that failed of satellites that operated."""
    servicings: list[Servicing] = field(default_factory=list)
    """list[Servicing]: The visits of servicers to satellites, in the order in which
    they started (see `RestorationPolicy.servicing`)."""
    weight: float = 1.0
    """float: The likelihood ratio of the history, drawn from stressed
    failures (see `Deployment.simulate_many`), or 1."""
    decided: list[float | None] = field(default_factory=list)
    """list: When the rule of each stage of the deployment decided to deploy
    it (years from the start of development, see `Stage`), or `None` if it
    did not."""

    @property
    def schedule(self) -> DeploymentSchedule:
        """DeploymentSchedule: The schedule of the deployment."""
        return self.deployment.schedule

    @property
    def planes(self) -> list[PlannedPlane]:
        """list[PlannedPlane]: The planes of the deployment."""
        return self.deployment.planes

    @property
    def development(self) -> dict[Any, float]:
        """dict: The end of the development of each type of satellite."""
        return self.deployment.development

    @property
    def masses(self) -> dict[Any, float | None]:
        """dict: The mass of each type of satellite, if given."""
        return self.deployment.masses

    @property
    def begin(self) -> float:
        """float: The beginning of the mission (its planned first launch)."""
        return self.deployment.begin

    @property
    def end(self) -> float:
        """float: The end of the mission."""
        return self.deployment.end

    @property
    def deployed(self) -> float:
        """float: The time by which the satellites of the first generation
        are launched and reach their places (years, see `Launch.arrivals`),
        whether their launches succeed or not: of the planes that are not
        staged, and of the stages that this history deployed (see
        `decided`). It is infinite if the deployment does not finish within
        the mission (a launch of the first generation booked at or after its
        end, or a satellite that reaches its place then), as is the time
        until the mission meets a requirement that it never meets (see
        `summarize_phases`)."""
        launched = [0] * len(self.planes)
        for launch in self.launches:
            if launch.purpose == "deployment":
                launched[launch.plane] += launch.satellites
        gone = {plane for plane, _ in [*self.retired, *self.moved_to]}
        for launch in self.unflown:  # (not needed any more)
            if launch.purpose == "deployment" and launch.plane in gone:
                launched[launch.plane] += launch.satellites
        # the first satellite moved into each position (not its replacements)
        moved: dict[tuple[int, int], float] = {}
        for move in self.moves:
            if move.to_plane is not None and move.to_position is not None:
                moved.setdefault((move.to_plane, move.to_position), move.arrival)
        for place, arrival in self.redirected.items():
            moved.setdefault(place, arrival)
        for plane, _ in moved:
            launched[plane] += 1
        stage_of = {
            plane: index
            for index, stage in enumerate(self.deployment.stages)
            for plane in stage.planes
        }
        for plane, (_, satellites, spares) in enumerate(self.planes):
            index = stage_of.get(plane)
            if index is not None and (
                index >= len(self.decided) or self.decided[index] is None
            ):
                continue  # a stage that is not deployed
            if launched[plane] < satellites + spares:
                return math.inf
        latest = max(
            [
                max(launch.arrivals)
                for launch in self.launches
                if launch.purpose == "deployment"
            ]
            + list(moved.values())
        )
        return latest if latest < self.end else math.inf

    def in_orbit(self) -> list[tuple[float, float, int]]:
        """
        Gets the intervals in which satellites are in orbit (operating,
        transferring from their launch to their places, or spares waiting), for
        the cost of their operations.

        Returns:
            list: the intervals, and the number of satellites in each
        """
        spans = [
            (start, stop, 1)
            for intervals in self.operating.values()
            for start, stop in intervals
        ]
        return spans + self.transits + list(self.parked)

    def in_transfer(self, time: float) -> dict[tuple[int, int], OrbitTransfer]:
        """
        Gets the transfers of the satellites that operate on the way to their
        places at a time (see `transfers`).

        Args:
            time (float): The time (years from the start of development).

        Returns:
            dict[tuple[int, int], OrbitTransfer]: the transfer of each, by
                plane and position
        """
        return {
            (item.plane, item.position): item.transfer
            for item in self.transfers
            if item.time <= time < item.end
        }

    def shifted(self, time: float) -> dict[tuple[int, int], float]:
        """
        Gets the shifts of the satellites that operate away from their places at a
        time (see `respaced`).

        Args:
            time (float): The time (years from the start of development).

        Returns:
            dict[tuple[int, int], float]: the shift of each along its plane
                (degrees), by plane and position
        """
        return {
            (item.plane, item.position): item.shift
            for item in self.respaced
            if item.time <= time < item.end
        }

    def impaired(self, time: float) -> dict[tuple[int, int], tuple[str, ...]]:
        """
        Gets the instruments that failed of the satellites that operate without them at
        a time (see `impairments`).

        Args:
            time (float): The time (years from the start of development).

        Returns:
            dict[tuple[int, int], tuple[str, ...]]: the names of those of each, in
                order, by plane and position
        """
        lost: dict[tuple[int, int], list[str]] = {}
        for item in self.impairments:
            if item.time <= time < item.end:
                lost.setdefault((item.plane, item.position), []).append(item.instrument)
        return {place: tuple(sorted(names)) for place, names in lost.items()}

    def phases(self, satellites: Sequence[Satellite | str]) -> list[Phase]:
        """
        Gets the phases of the mission, from its beginning to its end, in
        which constant sets of satellites operate, in their places, on the way to
        them (see `Phase.transfers`), or away from them (see `Phase.shifts`), with the
        same instruments (see `Phase.lost`).

        The satellites are those built for the layouts of the deployment
        (see `build_constellation`), in the order of their planes (and of
        several layouts, in the order given to `DeploymentSchedule.plan`),
        without spares: the satellite at each position of each plane is the
        one (and its replacements) that operates there.

        Args:
            satellites (Sequence[Satellite | str]): The satellites (or their
                names), in the order of the planes.

        Returns:
            list[Phase]: the phases, in order
        """
        named = _position_names(self.planes, satellites)
        names = np.array(list(named.values()), dtype=object)
        begin, end = self.begin, self.end
        events = {begin, end}
        for spans in self.operating.values():
            for span in spans:
                events.update(span)
        events.update(item.end for item in self.transfers)
        for item in self.respaced:
            events.update((item.time, item.end))
        for item in self.impairments:
            events.update((item.time, item.end))
        times = np.array(sorted(time for time in events if begin <= time <= end))
        active = _operates(self.operating, list(named), times)
        spans_in_transfer: dict[tuple[int, int], list[tuple[float, float]]] = {}
        for item in self.transfers:
            spans_in_transfer.setdefault((item.plane, item.position), []).append(
                (item.time, item.end)
            )
        arriving = active & _operates(spans_in_transfer, list(named), times)
        shifts = np.zeros(active.shape)
        columns = {place: column for column, place in enumerate(named)}
        middles = (times[:-1] + times[1:]) / 2
        for item in self.respaced:
            first, last = np.searchsorted(middles, (item.time, item.end))
            shifts[first:last, columns[item.plane, item.position]] = item.shift
        # (the instruments lost, as the digits of a binary number)
        digits = {name: 2**k for k, name in enumerate(self._failing)}
        lost = np.zeros(active.shape, dtype=object if len(digits) > 62 else np.int64)
        for item in self.impairments:
            first, last = np.searchsorted(middles, (item.time, item.end))
            lost[first:last, columns[item.plane, item.position]] += digits[
                item.instrument
            ]
        # the periods of a duration, and those whose satellites change
        kept = np.flatnonzero(np.diff(times) > 1e-12)
        changed = np.any(
            (active[kept[1:]] != active[kept[:-1]])
            | (arriving[kept[1:]] != arriving[kept[:-1]])
            | (shifts[kept[1:]] != shifts[kept[:-1]])
            | (lost[kept[1:]] != lost[kept[:-1]]),
            axis=1,
        )
        firsts = kept[np.concatenate([[True], changed])]
        lasts = kept[np.concatenate([changed, [True]])]
        return [
            Phase(
                float(times[first]),
                float(times[last + 1]),
                tuple(names[active[first]].tolist()),
                {
                    named[place]: transfer
                    for place, transfer in self.in_transfer(
                        float(times[first] + times[first + 1]) / 2
                    ).items()
                },
                {
                    names[column]: float(shifts[first, column])
                    for column in np.flatnonzero(shifts[first])
                },
                {
                    names[column]: tuple(
                        name
                        for name, digit in digits.items()
                        if int(lost[first, column]) & digit
                    )
                    for column in np.flatnonzero(lost[first])
                },
            )
            for first, last in zip(firsts, lasts)
        ]

    @property
    def _failing(self) -> list[str]:
        """The names of the instruments that may fail, in order."""
        return sorted({name for names in self.instruments.values() for name in names})

    def _servicing_metrics(self) -> dict[str, float]:
        """Gets the metrics of the servicing of satellites (see `metrics`)."""
        policy = self.deployment.policy.servicing
        done = [item for item in self.servicings if item.done]
        waits = [item.completed - item.requested for item in done]
        metrics = {
            "repairs": float(sum(item.purpose == "repair" for item in done)),
            "refuels": float(sum(item.purpose == "refuel" for item in done)),
            "service years": float(np.mean(waits)) if waits else math.nan,
        }
        if policy.servicers is not None:
            used = sum(
                min(item.freed, self.end) - item.begun for item in self.servicings
            )
            years = self.end - self.begin - policy.available_years
            metrics["servicer use"] = (
                used / years / policy.servicers if years > 0 else math.nan
            )
        return metrics

    def metrics(self) -> dict[str, float]:
        """
        Gets measures of the mission as metrics of an evaluation: the
        failures of satellites (`failures`, including those lost in
        launches), the launches that failed (`launch failures`), the
        restorations (`restorations`), the spares used (`spares used`), the
        mean time from failure to restoration (`restoration years`, `NaN`
        without restorations), the moves of satellites along their planes
        (`respacings`, if the policy has any), the satellites repaired (`repairs`) and
        refueled (`refuels`) in orbit, the mean time from the request of these services
        to their completion (`service years`, `NaN` without any), and the share of the
        time of the servicers in which they are in use (`servicer use`, if their number
        is given; all four if the policy has any, see `RestorationPolicy.servicing`),
        the orders of spares that parking
        orbits sent to planes (`resupplies`) and the share of the time for which a
        parking orbit has too few for one (`parking outage`, both if the policy has any, see
        `RestorationPolicy.resupply`), and the availability of the
        satellites
        (`availability`: their years of operation, as a share of those
        possible from the times for which the launches that deploy them were
        booked, whether these succeeded or not, and were late or never flew (see
        `FailureModel` and `unflown`), and of the stages that this history
        deployed; or, if they do not observe on the way (see `MissionTransfers`),
        from their planned arrival, or that of a satellite that restored them
        sooner; to the end of the mission, or to the reconfiguration that
        retired them, see `retired`). Also the failures for lack of propellant
        (`depletions`, if it limits the lives of satellites, see `PropellantSupply`),
        the spares that failed in orbit as they waited, or on the way to their planes
        (`spare failures`, if they age, see `FailureModel.spare_aging`), and, if
        instruments may fail (see `FailureModel.instruments`), those that did while
        their satellites operated (`instrument failures`) and the availability of each,
        by its name (such as `availability Imager`), of the satellites that carry it.

        Returns:
            dict[str, float]: the metrics
        """
        operated = sum(b - a for spans in self.operating.values() for a, b in spans)
        built = [b for _, b, _ in self.planes]
        transfers = self.deployment.transfers
        observe = transfers is not None and transfers.observe
        possible = 0.0
        carried = dict.fromkeys(self._failing, 0.0)
        for launch in [*self.launches, *self.unflown]:
            if launch.purpose != "deployment":
                continue
            starts = (launch.time,) * launch.satellites if observe else launch.arrivals
            for place, start in zip(launch.places, starts):
                start -= launch.late
                if place[1] < built[launch.plane]:
                    end = self.end
                    position: tuple[int, int] | None = place
                    while position is not None:  # (and those it is moved to)
                        # (or once another launched later operates in its place)
                        for span in self.operating.get(position, ())[:1]:
                            start = min(start, span[0])
                        end = min(end, self.retired.get(position, end))
                        position = self.moved_to.get(position)
                    possible += max(end - start, 0.0)
                    for name in self.instruments.get(place, ()):
                        carried[name] += max(end - start, 0.0)
        delays = [r.restored - r.failed for r in self.restorations]
        metrics = {
            "failures": float(len(self.failures)),
            "launch failures": float(count_launches(self.launches, failed=True)),
            "restorations": float(len(self.restorations)),
            "spares used": float(
                sum(r.source in ("orbit", "ground") for r in self.restorations)
            ),
            "restoration years": float(np.mean(delays)) if delays else math.nan,
            "availability": operated / possible if possible > 0 else math.nan,
        }
        if self.spare_failures is not None:
            metrics["spare failures"] = float(len(self.spare_failures))
        if self.deployment.policy.respacings > 0:
            metrics["respacings"] = float(self.respacings)
        if self.deployment.policy.servicing is not None:
            metrics.update(self._servicing_metrics())
        if self.deployment.propellant is not None:
            metrics["depletions"] = float(
                sum(failure.cause == "propellant" for failure in self.failures)
            )
        if carried:
            metrics["instrument failures"] = float(self.instrument_failures)
        for name, years in carried.items():
            worked = sum(
                b - a
                for place, spans in self.operating.items()
                if name in self.instruments.get(place, ())
                for a, b in spans
            ) - sum(
                item.end - item.time
                for item in self.impairments
                if item.instrument == name
            )
            metrics[f"availability {name}"] = worked / years if years > 0 else math.nan
        if self.deployment.parking:
            metrics["resupplies"] = float(len(self.resupplies))
            held = sum(stop - start for start, stop, *_ in self.stocks)
            sizes = [item.policy.order for item in self.deployment.parking]
            empty = sum(
                stop - start for start, stop, k, n in self.stocks if n < sizes[k]
            )
            metrics["parking outage"] = empty / held if held > 0 else math.nan
        if self.deployment.stages:
            metrics["stages deployed"] = float(
                sum(time is not None for time in self.decided)
            )
        return metrics


@dataclass(frozen=True)
class Decision:
    """
    What the rule of a stage of a deployment knows when it decides whether to
    deploy the stage (see `Stage`): the satellites operating and the history
    so far, and the capability of the satellites operating (see
    `capability`), such as for a stage deployed only if the satellites in
    orbit fall short of a requirement. Its time is from the start of
    development, as every time of a mission (see `since_launch` for the
    time after the first launch, as of the times of the stage).
    """

    time: float
    """float: The time of the decision (years from the start of
    development)."""
    stage: int
    """int: The stage (its index)."""
    satellites_operating: int
    """int: The number of satellites operating."""
    history: MissionHistory
    """MissionHistory: The history of the mission so far: its production,
    launches, failures, restorations, and the periods of operation that
    have ended."""
    stages_deployed: tuple[int, ...]
    """tuple[int, ...]: The stages deployed so far (their indices)."""
    _measure: Callable[[], dict[str, float]] | None = field(
        default=None, repr=False, compare=False
    )
    scenario: int | None = None
    """int | None: The scenario of the uncertain processes that the mission
    follows (see `value`), or `None` for the only one."""

    def value(self, paths: Paths) -> float:
        """
        Gets the value of an uncertain process (see `Paths`, such as a
        value of the design drawn by `Uncertain.process`) at the decision,
        in the scenario of the mission: known by then, as a rule of a stage
        may read it (see `Threshold`)::

            Stage([1], DECISIONS, lambda decision: decision.value(design.demand) > capacity)

        Args:
            paths (Paths): The sample paths of the process.

        Returns:
            float: the value

        Raises:
            ValueError: if the paths have several scenarios and the mission
                follows none (see `Deployment.simulate` and
                `Deployment.planned_scenarios`).
        """
        return paths.at(self.since_launch, paths.scenario(self.scenario))

    @property
    def since_launch(self) -> float:
        """float: The time of the decision after the first launch (years), as
        the times of stages are given (see `Stage`)."""
        return self.time - self.history.begin

    @cached_property
    def capability(self) -> dict[str, float]:
        """dict[str, float]: The metrics of the satellites operating at the
        decision, as of a phase in which they operate (see `Capability`):
        the capability of the satellites in orbit then, evaluated only if a
        rule reads it. It is the capability that the evaluation computes,
        as if the mission measured it exactly and at once: a rule that
        decides from an estimate adds its error (such as from an uncertain
        parameter of the design), and one that waits for a measurement
        decides later.

        Raises:
            ValueError: if the deployment has no capability (see
                `Deployment.capability`, which the evaluations of an
                `ObservationStudy` with a `MissionPlan` give)."""
        if self._measure is None:
            raise ValueError(
                "the capability of the satellites at a decision needs a "
                + "deployment with a capability (see Deployment.capability), "
                + "as the evaluations of an ObservationStudy with a plan give"
            )
        return dict(self._measure())


def evaluate_phases(
    phases: Sequence[Phase],
    observations: pd.DataFrame,
    metric: Callable[..., Mapping[str, float]],
    *,
    design: Any = None,
) -> pd.DataFrame:
    """
    Evaluates the phases of a mission: a metric of the observations of the
    satellites that operate in each phase, over the study's representative
    period (the observations of the full constellation, by satellite, such
    as from a `SatelliteCache`, filtered to those of each phase). Phases of
    the same satellites are evaluated once.

    The phases are quasi-static: each is evaluated over the same window, as
    if the geometry of the constellation (and the season) were that of the
    window throughout the mission. This misses the drift of the relative
    nodes of shells of different inclinations or altitudes (which precess at
    different rates), the drift of the local times of planes that are not
    sun-synchronous, and seasons (for metrics that depend on the sun, or on
    fields that vary with the seasons). The phases of a plan with several
    windows (see `MissionPlan.window_years` and `MissionWindows`) are
    evaluated at their own dates instead. Replicates of one window average
    over these if the epoch of the window is an uncertain parameter drawn
    over the mission (see `Observations`), as are the relative nodes of
    shells (such as the nodes of `planes_space`). A constellation whose
    planes share an altitude and inclination keeps its geometry, so that
    only seasons remain.

    Args:
        phases (Sequence[Phase]): The phases (see `MissionHistory.phases`).
        observations (pandas.DataFrame): The observations of every
            satellite, with their names (`satellite`).
        metric (Callable): A function of the observations of a phase (which
            may be empty) that gives its metrics (and of the design, if it
            has a parameter named `design`, as the metrics of a study).
        design (Design | None): The (realized) design of the mission, for a
            metric with a parameter named `design`.

    Returns:
        pandas.DataFrame: a row per phase: its `start`, `end`, `duration`,
            number of `satellites`, and metrics

    Raises:
        ValueError: If satellites of a phase are away from their places (see
            `Phase.shifts`) or on their way there (see `Phase.transfers`), where the
            observations are not, or have lost an instrument (see `Phase.lost`) of
            observations that do not name theirs.
    """
    if any(phase.shifts or phase.transfers for phase in phases):
        raise ValueError(
            "satellites away from their places need the observations of a capability "
            + "(see Capability.evaluate)"
        )
    given = _given_design(metric, design)
    return _evaluate_phases(
        phases,
        lambda phase: given(
            _subset(observations, frozenset(phase.satellites), lost=phase.lost)
        ),
        lambda phase: (frozenset(phase.satellites), frozenset(phase.lost.items())),
    )


def summarize_phases(
    phases: pd.DataFrame,
    *,
    metrics: Sequence[str] | None = None,
    requirements: Sequence[Requirement] = (),
) -> dict[str, float]:
    """
    Summarizes the capability of a mission over its phases (see
    `evaluate_phases`): the mean of each metric weighted by the durations of
    the phases (`<metric> mission`, over the mission, from its first launch),
    and, for each requirement on a metric, the time (years from the start of
    development) at which a phase first meets it (`<metric> time`, infinite
    if none does).

    Args:
        phases (pandas.DataFrame): The metrics of each phase (see
            `evaluate_phases`).
        metrics (Sequence[str] | None): The metrics, or `None` for every
            column other than those of the phases (`start`, `end`,
            `duration`, and `satellites`).
        requirements (Sequence[Requirement]): Requirements on metrics, at
            most one of each metric (whose time it names).

    Returns:
        dict[str, float]: the summary, as metrics of an evaluation

    Raises:
        ValueError: if two requirements are of the same metric.
    """
    named = [requirement.name for requirement in requirements]
    repeated = sorted({name for name in named if named.count(name) > 1})
    if repeated:
        raise ValueError(
            f"requirements on phases of the same metrics: {repeated} (the time "
            + "until a phase meets a requirement is named by its metric)"
        )
    if metrics is None:
        metrics = [column for column in phases.columns if column not in _PHASE_COLUMNS]
    weights = phases["duration"].to_numpy(dtype=float)
    summary = {}
    for name in metrics:
        values = phases[name].to_numpy(dtype=float)
        summary[f"{name} mission"] = float(np.sum(values * weights) / np.sum(weights))
    for requirement in requirements:
        met = requirement.met(phases[requirement.name].to_numpy(dtype=float))
        starts = phases["start"].to_numpy(dtype=float)[met]
        summary[f"{requirement.name} time"] = (
            float(starts[0]) if len(starts) > 0 else math.inf
        )
    return summary


def _evaluate_phases(
    phases: Sequence[Phase],
    metric: Callable[[Phase], Mapping[str, float]],
    key: Callable[[Phase], Any],
) -> pd.DataFrame:
    """
    Evaluates phases with their metrics (see `evaluate_phases`), once for
    those of the same key (such as of the same satellites).
    """
    rows: list[dict] = []
    evaluated: dict[Any, dict] = {}
    for phase in phases:
        name = key(phase)
        if name not in evaluated:
            evaluated[name] = dict(metric(phase))
        rows.append(
            {
                "start": phase.start,
                "end": phase.end,
                "duration": phase.duration,
                "satellites": len(phase.satellites),
                **evaluated[name],
            }
        )
    return pd.DataFrame(rows)


def _subset(
    observations: pd.DataFrame,
    names: frozenset,
    planned: frozenset | None = None,
    lost: Mapping[str, tuple[str, ...]] | None = None,
) -> pd.DataFrame:
    """
    The observations of the satellites of names (none if not by satellite),
    without those of the instruments that each has `lost`, if any,
    and, if the `planned` satellites are given, those of every platform that
    is not planned (such as of a baseline, see `Capability`), which operate
    throughout.
    """
    if "satellite" in observations.columns:
        satellites = observations["satellite"]
        if planned is None:
            kept = satellites.isin(names)
        else:
            kept = ~satellites.isin(planned - names)
        if lost and "instrument" not in observations.columns:
            raise ValueError(
                "satellites that lose instruments need observations with the names of "
                + "theirs (instrument)"
            )
        for name, instruments in (lost or {}).items():
            kept &= (satellites != name) | ~observations["instrument"].isin(instruments)
        return observations[kept]
    if planned is not None:
        return observations
    return observations.iloc[0:0]


@dataclass(frozen=True)
class MissionWindows:
    """
    The windows over which the phases of a mission are evaluated at their own
    dates (see `Capability`), rather than all over the one window of its
    first launch (see `evaluate_phases`): one in each of the equal intervals
    of at most `window_years` into which the mission is divided, at the
    middle of the interval, a whole number of days after the window of the
    first launch (which it follows at the same time of day). The satellites'
    orbits are propagated to each window, so that shells of different
    altitudes or inclinations drift apart, and local times and seasons change,
    over the mission, as if each satellite held its own orbit against drag.

    Intervals much shorter than the drifts and seasons approximate the mean
    of a metric over the mission closely (as the midpoint rule does), at the
    cost of the observations of every platform in each window.
    """

    mission_years: float
    """float: The duration of the mission (years)."""
    window_years: float
    """float: The longest interval (years) of which a window is evaluated."""
    observe: Callable[[timedelta], pd.DataFrame] = field(repr=False)
    """Callable: A function of the time from the window of the first launch
    to another that gives the observations of every platform over it (as
    those of a `Capability`), also called, if satellites observe in transfer (see
    `MissionTransfers.observe`), with a mapping of names to satellites in their
    transfer orbits, which it observes in place of those of these names."""

    def __post_init__(self):
        if not self.mission_years > 0:
            raise ValueError("mission_years must be positive")
        if not self.window_years > 0:
            raise ValueError("window_years must be positive")

    @cached_property
    def count(self) -> int:
        """int: The number of windows."""
        return max(math.ceil(self.mission_years / self.window_years - 1e-9), 1)

    @cached_property
    def bounds(self) -> np.ndarray:
        """numpy.ndarray: The bounds of the intervals (years after the first
        launch), from 0 to the end of the mission."""
        return np.linspace(0, self.mission_years, self.count + 1)

    def index(self, since_launch: float) -> int:
        """
        Gets the interval of a time.

        Args:
            since_launch (float): The time (years after the first launch).

        Returns:
            int: the index of the interval (the first, or last, of a time
                before, or after, the mission)
        """
        index = math.floor(since_launch / self.mission_years * self.count + 1e-9)
        return min(max(index, 0), self.count - 1)

    def shift(self, index: int) -> timedelta:
        """
        Gets the time from the window of the first launch to that of an
        interval.

        Args:
            index (int): The interval.

        Returns:
            timedelta: the time, in whole days
        """
        middle = (index + 0.5) * self.mission_years / self.count
        return timedelta(days=round(middle * JULIAN_YEAR_S / 86400))


def _split_phases(phases: Sequence[Phase], bounds: np.ndarray) -> list[Phase]:
    """
    Splits the phases of a mission, the first of which starts it, at bounds
    (years after the first launch).
    """
    split = []
    for phase in phases:
        times = phases[0].start + bounds
        inside = times[(times > phase.start + 1e-9) & (times < phase.end - 1e-9)]
        edges = [phase.start, *inside.tolist(), phase.end]
        split.extend(
            replace(phase, start=start, end=end)
            for start, end in zip(edges[:-1], edges[1:])
        )
    return split


def _as_cache(metric: Callable[..., Mapping[str, float]] | PhaseCache) -> PhaseCache:
    """Gets a cache of a metric (see `PhaseCache`), or the cache given."""
    return metric if isinstance(metric, PhaseCache) else PhaseCache(metric)


class PhaseCache(Forgetful):
    """
    A cache of a metric of the phases of missions (see `evaluate_phases`),
    keyed by a context that identifies the observations (such as the seed of
    a replicate's sample of targets and the analysis period) and by the
    content of the satellites that operate (see `get_satellite_key`), so that
    the phases of missions with the same satellites (of other histories,
    policies, or designs, in the same replicate) are evaluated once. The
    capabilities of the satellites of missions share it (see `Capability`).

    The metric must depend only on the observations (of the one window of
    the observations, see `evaluate_phases`), not on the names of the
    satellites. A metric with a parameter named `design` is given the design
    of the mission (see `Capability`), on which it must depend only through
    what the context identifies (such as a scenario), and one with parameters
    named `start` and `end` the period of the observations, which the context
    identifies, too. Copies sent to the
    parallel workers of a study start with an empty memory, which the
    evaluations of a chunk share (consecutive evaluations of the same
    replicate, see `Study`).

    Args:
        metric (Callable): A function of the observations of a phase (which
            may be empty) that gives its metrics.
    """

    _forgotten = ("_memory",)

    def __init__(self, metric: Callable[..., Mapping[str, float]]):
        self.metric = metric
        self.hits = 0
        """int: The phases taken from the cache."""
        self.misses = 0
        """int: The phases evaluated."""
        self._memory: dict = {}

    def __fingerprint__(self) -> dict:
        """
        Gets what identifies the cache in a definition (see
        `tatc.tradespace.fingerprint`), such as of a study whose functions refer
        to it: its metric, not the results it holds nor their counts.

        Returns:
            dict: the metric
        """
        return {"metric": self.metric}

    def _metrics_of(
        self,
        keys: Mapping[str, str],
        observations: pd.DataFrame | Callable[[], pd.DataFrame],
        *,
        context: Any = None,
        design: Any = None,
        period: tuple[datetime, datetime] | None = None,
        planned: frozenset | None = None,
        lost: Mapping[str, tuple[str, ...]] | None = None,
    ) -> dict[str, float]:
        """
        Gets the metrics of satellites that operate together, by their keys
        in the cache (by their names in the observations), from the cache if
        they are in it (keyed by the context and the keys, with those of
        satellites of the same content counted, as each observes), or else
        of their observations (or of a function that gets them, called only
        then), kept with those of the platforms that are not `planned`, if
        given (see `_subset`), which the context must identify, and without those
        of the instruments that satellites have `lost`, given the
        design and the period of the observations if the metric takes them.
        """
        names = [
            f"{key} without {lost[name]}" if lost and name in lost else key
            for name, key in keys.items()
        ]
        key = (context, tuple(sorted(names)))
        if key in self._memory:
            self.hits += 1
        else:
            self.misses += 1
            metric = _given_period(_given_design(self.metric, design), period)
            if callable(observations):
                observations = observations()
            subset = _subset(observations, frozenset(keys), planned, lost)
            self._memory[key] = dict(metric(subset))
        return dict(self._memory[key])

    def clear(self) -> None:
        """
        Clears the cache and its statistics.
        """
        self._memory.clear()
        self.hits = self.misses = 0

    def __repr__(self) -> str:
        return (
            f"PhaseCache({len(self._memory)} results, "
            + f"{self.hits} hits, {self.misses} misses)"
        )


class Capability:
    """
    The capability of the satellites that operate together at a time of a
    mission: the metrics of their observations, as of a phase in which they
    operate (over the study's representative period, see
    `evaluate_phases`), which the rules of stages read at their decisions
    (see `Decision.capability` and `Deployment.capability`). The
    evaluations of an `ObservationStudy` with a `MissionPlan` give their
    deployments the capability of their satellites, with the cache of their
    phases: the satellites operating at a decision are those of a phase of
    the mission, which the evaluation evaluates anyway.

    A capability also evaluates the phases of the mission's histories (see
    `evaluate`, `evaluate_histories`, and `exact_expectations`), with its
    cache.

    With `windows`, the satellites that operate at a time of the mission are
    evaluated over the window of that time (see `MissionWindows`), whose
    observations are found when first needed and kept, and phases are split
    at the bounds of their intervals.

    Args:
        satellites (Sequence[Satellite | str]): The satellites (or their
            names), in the order of the planes (see `MissionHistory.phases`).
        observations (pandas.DataFrame): The observations of every
            satellite, with their names (`satellite`), and of other
            platforms (such as those of a baseline, see `ObservationStudy`),
            which operate together with the satellites at every time.
        metric (Callable | PhaseCache): A function of the observations of
            satellites (which may be empty) that gives their metrics, or a
            cache of one (which keys satellites by their content, or by the
            names given for them).
        context (Any): A hashable identifier of the observations, for a
            cache (see `PhaseCache`), including those of the other platforms.
        design (Design | None): The (realized) design of the mission, for a
            metric with a parameter named `design`.
        period (tuple[datetime.datetime, datetime.datetime] | None): The
            start and end of the period of the `observations`, for a metric
            with parameters named `start` and `end`, which is given those of
            the window over which it is evaluated.
        windows (MissionWindows | None): The windows of the mission, if
            several, whose first launch is at the window of the
            `observations`, or `None` to evaluate every phase over that one.
        observe (Callable | None): A function of a mapping of names to satellites
            in other orbits that gives the observations with them in place of
            those of these names, for the satellites that move after others fail
            (see `RestorationPolicy.respacings`) in a mission without windows, if
            any do.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(
        self,
        satellites: Sequence[Satellite | str],
        observations: pd.DataFrame,
        metric: Callable[..., Mapping[str, float]] | PhaseCache,
        *,
        context: Any = None,
        design: Any = None,
        period: tuple[datetime, datetime] | None = None,
        windows: MissionWindows | None = None,
        observe: Callable[[Mapping[str, Satellite]], pd.DataFrame] | None = None,
    ):
        self.satellites = list(satellites)
        """list: The satellites (or their names), in the order of the planes."""
        self.observations = observations
        """pandas.DataFrame: The observations of every satellite."""
        self.metric = metric
        """Callable | PhaseCache: The metric, or a cache of one."""
        self.context = context
        """Any: The identifier of the observations, for a cache."""
        self.design = design
        """Design | None: The (realized) design of the mission."""
        self.period = period
        """tuple[datetime.datetime, datetime.datetime] | None: The period of
        the observations."""
        self.windows = windows
        """MissionWindows | None: The windows of the mission, if several."""
        self.observe = observe
        """Callable | None: The function that observes satellites in other
        orbits, if any."""
        self._observed: dict[int, pd.DataFrame] = {}
        self.names = _names(self.satellites)
        """list[str]: The names of the satellites, in the order of the
        planes."""

    @cached_property
    def _keys(self) -> dict[str, str]:
        """The keys of the satellites in a cache, by name."""
        return _satellite_keys(self.satellites)

    @cached_property
    def _cache(self) -> PhaseCache:
        """The cache of the metric (that given, or one of its own)."""
        return _as_cache(self.metric)

    def evaluate(self, phases: Sequence[Phase]) -> pd.DataFrame:
        """
        Evaluates the phases of a mission of the satellites (see
        `evaluate_phases`): the metrics of the satellites that operate in
        each, each set evaluated once (by the cache, with the context and the
        design, see `PhaseCache`), or, with several windows, once in each,
        with the phases split at the bounds of their intervals.

        Args:
            phases (Sequence[Phase]): The phases (of the satellites, see
                `MissionHistory.phases`), the first of which starts the
                mission.

        Returns:
            pandas.DataFrame: a row per phase: its `start`, `end`,
                `duration`, number of `satellites`, and metrics
        """
        windows = self.windows
        if windows is None or not phases:
            return _evaluate_phases(
                phases,
                lambda phase: self(
                    phase.satellites, None, phase.transfers, phase.shifts, phase.lost
                ),
                lambda phase: (
                    frozenset(phase.satellites),
                    frozenset(phase.transfers),
                    frozenset(phase.shifts.items()),
                    frozenset(phase.lost.items()),
                ),
            )
        begin = phases[0].start

        def middle(phase: Phase) -> float:
            return (phase.start + phase.end) / 2 - begin

        return _evaluate_phases(
            _split_phases(phases, windows.bounds),
            lambda phase: self(
                phase.satellites,
                middle(phase),
                phase.transfers,
                phase.shifts,
                phase.lost,
            ),
            lambda phase: (
                frozenset(phase.satellites),
                frozenset(phase.transfers),
                frozenset(phase.shifts.items()),
                frozenset(phase.lost.items()),
                windows.index(middle(phase)),
            ),
        )

    def _observe(
        self, index: int, moving: Mapping[str, Satellite] | None = None
    ) -> pd.DataFrame:
        """Gets the observations over a window (found once, and kept), or with
        satellites in other orbits, by name, in place of theirs."""
        if moving:
            return self.windows.observe(self.windows.shift(index), moving)
        if index not in self._observed:
            self._observed[index] = self.windows.observe(self.windows.shift(index))
        return self._observed[index]

    def __call__(
        self,
        names: Iterable[str],
        since_launch: float | None = None,
        transfers: Mapping[str, OrbitTransfer] | None = None,
        shifts: Mapping[str, float] | None = None,
        lost: Mapping[str, tuple[str, ...]] | None = None,
    ) -> dict[str, float]:
        """
        Gets the metrics of satellites that operate together.

        Args:
            names (Iterable[str]): The names of the satellites.
            since_launch (float | None): The time (years after the first
                launch) at which they operate, over whose window they are
                evaluated if the mission has several (see `MissionWindows`),
                or `None` for the window of the first launch.
            transfers (Mapping[str, OrbitTransfer] | None): The transfers of
                those that are on the way to their places, by name, whose orbits
                they are in (in a mission with several windows), if any.
            shifts (Mapping[str, float] | None): The shifts along their planes
                (degrees, positive ahead) of those that are away from their
                places, by name, if any (see `Phase.shifts`).
            lost (Mapping[str, tuple[str, ...]] | None): The instruments that
                failed of those that operate without them, by name, if any (see
                `Phase.lost`).

        Returns:
            dict[str, float]: the metrics
        """
        names = frozenset(names)
        unknown = names - set(self.names)
        if unknown:
            raise ValueError(f"satellites that are not given: {sorted(unknown)}")
        keys = {name: self._keys[name] for name in names}
        moving = {}
        if transfers:
            if self.windows is None or since_launch is None:
                raise ValueError("satellites in transfer need the windows of a mission")
            moving = {
                satellite.name: satellite.model_copy(
                    update={"orbit": transfers[satellite.name].orbit}
                )
                for satellite in self.satellites
                if satellite.name in names and satellite.name in transfers
            }
        if shifts:
            if self.observe is None and (self.windows is None or since_launch is None):
                raise ValueError(
                    "satellites away from their places need windows, or a function "
                    + "that observes them (see Capability)"
                )
            for satellite in self.satellites:
                if satellite.name in names and satellite.name in shifts:
                    orbit = satellite.orbit.get_derived_orbit(shifts[satellite.name], 0)
                    moving[satellite.name] = satellite.model_copy(
                        update={"orbit": orbit}
                    )
        keys.update(_satellite_keys(list(moving.values())))
        observations: Any = self.observations
        if moving and self.observe is not None:
            observations = partial(self.observe, moving)
        context, period = self.context, self.period
        if self.windows is not None and since_launch is not None:
            index = self.windows.index(since_launch)
            shift = self.windows.shift(index)
            observations = partial(self._observe, index, moving)
            context = (context, "window", shift)
            if period is not None:
                start = shift_time(period[0], shift)
                period = start, shift_time(start, get_elapsed_time(*period))
        return self._cache._metrics_of(
            keys,
            observations,
            context=context,
            design=self.design,
            period=period,
            planned=frozenset(self.names),
            lost=lost,
        )

    def _at(
        self,
        planes: Sequence[PlannedPlane],
        positions: Iterable[tuple[int, int]],
        since_launch: float | None = None,
        transfers: Mapping[tuple[int, int], OrbitTransfer] | None = None,
        shifts: Mapping[tuple[int, int], float] | None = None,
        lost: Mapping[tuple[int, int], tuple[str, ...]] | None = None,
    ) -> dict[str, float]:
        """
        Gets the metrics of the satellites at positions (by plane and
        position, as are the `transfers` of those on their way, the `shifts`
        of those away from their places, and the instruments that others have
        `lost`) of the planes of a deployment (see `Deployment.planes`), as the
        phases of its missions name them (see `MissionHistory.phases`), at a time
        (years after the first launch, see `__call__`).
        """
        named = _position_names(planes, self.names)
        names = [named[plane, position] for plane, position in positions]
        moving = {named[place]: value for place, value in (transfers or {}).items()}
        away = {named[place]: value for place, value in (shifts or {}).items()}
        without = {named[place]: value for place, value in (lost or {}).items()}
        return self(names, since_launch, moving, away, without)


@dataclass(frozen=True, eq=False)
class Mission:
    """
    The mission of a replicate of a design, as the evaluation of an
    observation study plans it (see `MissionPlan.plan_mission` and
    `ObservationStudy.mission_of`): its planned deployment (with the policy
    that restores the failures of its satellites, and the capability of its
    satellites: their observations, and the cache of the metrics of their
    phases), its cost model and growth, the failures of its satellites, and
    the study's requirements on its phases, from which follow the metrics of
    its phases (`phases`, of the history of the mission without failures,
    see `Deployment.planned`), its cost estimate (`estimate`), and the
    histories of its failures (`histories`).
    """

    design: Design
    """Design: The realized design."""
    deployment: Deployment
    """Deployment: The planned deployment, with its policy (see
    `Deployment.policy`) and the capability of its satellites (which the
    rules of its stages read, see `Deployment.capability`)."""
    cost_model: CostModel | None
    """CostModel | None: The cost model (with the growth of its components
    drawn), if any."""
    growth: Any
    """Any: The growth of the costs (see `CostModel.estimate`)."""
    failures: Failures | None = None
    """Failures | None: The failures of the satellites, if any."""
    requirements: tuple[Requirement, ...] | None = None
    """tuple[Requirement, ...] | None: The requirements on the metrics of
    its phases, whose times its evaluation and histories give (see
    `summarize_phases`), or `None` if the phases of a mission without
    failures are not summarized (with failures, they always are)."""
    sizing: Mapping[str, float] | None = None
    """Mapping[str, float] | None: The columns of the sizing of its
    satellites (see `MissionPlan.sizing`), if sized."""
    economics: Economics | None = None
    """Economics | None: The costs and income of the mission (see
    `Economics` and `MissionPlan.income`), whose cash flows its evaluation
    records if it has income (or follows several scenarios of uncertain
    processes), or `None`."""

    @property
    def capability(self) -> Capability:
        """Capability: The capability of the satellites (that of the
        deployment)."""
        return self.deployment.capability

    def phases(self) -> pd.DataFrame:
        """
        Gets the metrics of the phases of the mission without failures (see
        `Deployment.phases` and `evaluate_phases`), which the evaluation of
        a study with `phases` summarizes (see `summarize_phases`).

        Returns:
            pandas.DataFrame: a row per phase: its `start`, `end`,
                `duration`, number of `satellites`, and metrics
        """
        satellites = self.capability.satellites
        return self.capability.evaluate(self.deployment.phases(satellites))

    def estimate(self) -> CostEstimate:
        """
        Gets the cost estimate of the mission without failures (see
        `CostModel.estimate` of its deployment), with its growth: the costs
        of the evaluation of a study without failures (those of a study with
        failures are the means of those of its histories, see `histories`).

        Returns:
            CostEstimate: the estimate

        Raises:
            ValueError: if the plan has no cost model.
        """
        if self.cost_model is None:
            raise ValueError("the mission plan has no cost model")
        return self.cost_model.estimate(self.deployment, self.growth)

    def histories(self) -> pd.DataFrame:
        """
        Gets the histories of the failures of the mission, which the
        evaluation of a study with failures summarizes (see `Failures` and
        `evaluate_histories`): a row per history, with the mean of each
        metric over its phases, the times until they meet the requirements
        (see `requirements`), the measures of its mission, and its costs.

        Returns:
            pandas.DataFrame: a row per history

        Raises:
            ValueError: if the mission has no failures.
        """
        if self.failures is None:
            raise ValueError("the study has no failures")
        # pylint: disable-next=protected-access
        return self.failures._evaluate(self)

    def _record(self) -> dict[str, float]:
        """
        Gets the metrics of the mission that its evaluation records:
        `deployed` (see `Deployment.deployed`, of the history without
        failures) and `stages deployed` (of a staged deployment, the stages
        that its rules deploy without failures); the columns of the sizing
        of its satellites, if sized (see `MissionPlan.sizing`); and the
        summary of the
        histories of its failures (see `Failures`), or else its costs (see
        `estimate` and `CostEstimate.metrics`) and, with requirements (or
        none, `()`), the summary of its phases (see `summarize_phases`).
        """
        economics = self.economics
        if economics is not None and economics.scenario_count(self.deployment) > 1:
            return self._record_scenarios(economics)
        planned = self.deployment.planned()
        record = {"deployed": planned.deployed}
        if self.deployment.stages:
            record["stages deployed"] = planned.metrics()["stages deployed"]
        if self.sizing is not None:
            record.update(self.sizing)
        if self.failures is not None:
            # pylint: disable-next=protected-access
            record.update(self.failures._summarize(self))
            return record
        if economics is not None and economics.income:
            record.update(economics.estimate(self.deployment, self.growth).metrics())
        elif self.cost_model is not None:
            record.update(self.estimate().metrics())
        if self.requirements is not None:
            record.update(
                summarize_phases(self.phases(), requirements=self.requirements)
            )
        return record

    def _record_scenarios(self, economics: Economics) -> dict[str, float]:
        """
        Gets the metrics of a mission in several scenarios of the uncertain
        processes that its stages or income read: the summary of its cash
        flows over the scenarios (see `Economics.scenarios` and
        `summarize_scenarios`), with the columns of its sizing.
        """
        if self.failures is not None or self.requirements is not None:
            raise ValueError(
                "the failures and phases of a mission in several scenarios of "
                + "uncertain processes are not summarized: evaluate its cash "
                + "flows (see Economics.scenarios), or a scenario at a time"
            )
        record = dict(self.sizing or {})
        record.update(economics.summary(self.deployment, self.growth))
        return record
