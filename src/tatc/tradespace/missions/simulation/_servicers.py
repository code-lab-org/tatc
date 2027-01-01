"""
The servicers of a mission as it is simulated, which refuel and repair its satellites
(see `ServicingPolicy`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections import deque
from collections.abc import Iterable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Any

from ..delays import Delay
from ..servicing import (
    Servicing,
    ServicingPolicy,
    ServicingPurpose,
    get_servicer_places,
)

if TYPE_CHECKING:
    from ..transfers import TransferPlanner
    from ._simulation import Simulation


@dataclass
class _Visit:
    """A service that a satellite needs, until it is done or canceled: its key is that
    of its random numbers, and its index that of its record in the history."""

    plane: int
    position: int
    craft: Any
    purpose: ServicingPurpose
    requested: float
    key: tuple[int, ...]
    canceled: bool = False
    index: int | None = None


class Servicers:
    """
    The servicers of a mission as it is simulated, and the satellites that they
    service.

    Args:
        simulation (Simulation): The simulation of the mission, whose satellites need them.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(self, simulation: Simulation):
        self.simulation = simulation
        deployment = simulation.deployment
        self.policy: ServicingPolicy = simulation.policy.servicing
        self.planner: TransferPlanner | None = deployment.servicing
        self.history = simulation.history
        self.start = deployment.begin
        self.begin = deployment.begin + self.policy.available_years
        # the satellites that wait for a servicer, all those to be serviced, the place
        # of each servicer that is free, and the satellites serviced among the spares
        # of each plane
        self.waiting: deque[_Visit] = deque()
        self.visits: list[_Visit] = []
        self.free: dict[int, tuple[int, int]] = {}
        self.kept: dict[int, deque[Any]] = {}
        if self.policy.servicers is not None:
            places = get_servicer_places(
                self.policy.servicers,
                [(k, plane.satellites) for k, plane in enumerate(deployment.planes)],
            )
            self.free = dict(enumerate(places))

    # --- satellites that need a service

    def _may(self, craft: Any, known: float) -> bool:
        """Whether a satellite whose need is known at a time may be serviced."""
        most = self.policy.max_services
        return known >= self.begin and (most is None or craft.services < most)

    def _key(self, place: tuple[int, int], craft: Any) -> tuple[int, ...]:
        """The key of the next random numbers of a satellite in its place."""
        craft.faults += 1
        return *place, self.simulation.slots[place].generation, craft.faults

    def _is_repairable(self, place: tuple[int, int], craft: Any, known: float) -> bool:
        """Draws whether a satellite that failed can be repaired (once not, never), or
        gets what was drawn for the same failure: that of a critical instrument, which
        was also its last."""
        if craft.refused or self.policy.repairable == 0 or not self._may(craft, known):
            return False
        if craft.drawn == known:
            return True
        craft.drawn = known
        (uniform,) = self.simulation.draws.uniforms((7, *self._key(place, craft)), 1)
        craft.refused = not uniform < self.policy.repairable
        return not craft.refused

    def _call(
        self,
        known: float,
        place: tuple[int, int],
        craft: Any,
        purpose: ServicingPurpose,
    ) -> None:
        """Requests the service of a satellite once its need is known."""
        visit = _Visit(*place, craft, purpose, known, self._key(place, craft))
        craft.visit = visit
        self.visits.append(visit)
        self.simulation.schedule(known, self.request, visit)

    def awaits(self, craft: Any) -> bool:
        """Whether a satellite (if any) is to be serviced."""
        return craft is not None and craft.visit is not None

    def fail(self, place: tuple[int, int], craft: Any, cause: str, known: float):
        """A satellite fails, which is serviced if it may be."""
        if cause == "propellant":
            if craft.visit is None and self.policy.refuel and self._may(craft, known):
                self._call(known, place, craft, "refuel")
            return
        if not self._is_repairable(place, craft, known):
            self.cancel(craft)
        elif craft.visit is None:
            self._call(known, place, craft, "repair")
        else:
            craft.visit.purpose = "repair"

    def impair(self, place: tuple[int, int], craft: Any, known: float) -> bool:
        """Whether a satellite that loses a critical instrument is to be repaired."""
        if craft.visit is not None and craft.visit.purpose == "repair":
            return True
        if not self._is_repairable(place, craft, known):
            return False
        if craft.visit is None:
            self._call(known, place, craft, "repair")
        else:
            craft.visit.purpose = "repair"
        return True

    def foresee(self, place: tuple[int, int], craft: Any, time: float) -> bool:
        """Whether a satellite that is foreseen to run out of propellant is to be
        serviced before."""
        if craft.visit is None:
            if not self.policy.refuel or not self._may(craft, time):
                return False
            self._call(time, place, craft, "refuel")
        return True

    def cancel(self, craft: Any) -> None:
        """A satellite (if any) is no longer to be serviced."""
        if self.awaits(craft):
            craft.visit.canceled = True
            self.visits.remove(craft.visit)
            craft.visit = None

    def retire(self, planes: Iterable[int]) -> None:
        """The satellites of planes are no longer serviced."""
        planes = set(planes)
        for visit in [visit for visit in self.visits if visit.plane in planes]:
            self.cancel(visit.craft)
        for plane in planes:
            self.kept.pop(plane, None)

    # --- spares that were serviced

    def keep(self, plane: int, craft: Any) -> None:
        """A satellite that was serviced (if it is given) is a spare of a plane."""
        if craft is not None:
            self.kept.setdefault(plane, deque()).append(craft)

    def take(self, plane: int) -> Any:
        """Takes a spare of a plane that was serviced, before others, or `None`."""
        kept = self.kept.get(plane)
        return kept.popleft() if kept else None

    # --- servicers

    def request(self, time: float, visit: _Visit) -> None:
        """A satellite is known to need a service."""
        self.waiting.append(visit)
        self._assign(time)

    def _draw(self, value: float | Delay, stream: int, visit: _Visit) -> float:
        """Draws a time of a visit, or gets its mean in a mission without failures."""
        if not isinstance(value, Delay):
            return float(value)
        if self.simulation.draws.seed is None:
            return value.mean
        return self.simulation.draws.delay(value, (stream, *visit.key))

    def _find(self, time: float, visit: _Visit) -> tuple[int | None, float]:
        """The servicer that reaches a satellite the soonest, and its travel (years)."""
        if self.planner is None:
            travel = self._draw(self.policy.travel_years, 8, visit)
            return (min(self.free) if self.free else None), travel
        place = visit.plane, visit.position
        travels = {
            servicer: self.planner.visit(
                origin, place, time - self.start, self.policy.servicer_delta_v
            )
            for servicer, origin in self.free.items()
        }
        servicer = min(travels, key=lambda k: (travels[k], k))
        return servicer, travels[servicer]

    def _assign(self, time: float) -> None:
        """Servicers that are free travel to the satellites that wait, in order."""
        while self.waiting:
            if self.waiting[0].canceled:
                self.waiting.popleft()
                continue
            if self.policy.servicers is not None and not self.free:
                return
            visit = self.waiting.popleft()
            servicer, travel = self._find(time, visit)
            completed = time + travel + self._draw(self.policy.service_years, 9, visit)
            freed = completed + self._draw(self.policy.turnaround_years, 10, visit)
            visit.index = len(self.history.servicings)
            self.history.servicings.append(
                Servicing(
                    visit.requested,
                    time,
                    completed,
                    freed,
                    visit.plane,
                    visit.position,
                    visit.purpose,
                    servicer,
                    False,
                )
            )
            self.simulation.schedule(completed, self.finish, visit)
            if servicer is not None:
                del self.free[servicer]
                place = visit.plane, visit.position
                self.simulation.schedule(freed, self.release, servicer, place)

    def release(self, time: float, servicer: int, place: tuple[int, int]) -> None:
        """A servicer is free again, where it was."""
        self.free[servicer] = place
        self._assign(time)

    def finish(self, time: float, visit: _Visit) -> None:
        """A satellite is serviced, unless it is not to be any longer."""
        record = self.history.servicings[visit.index]
        if visit.canceled:
            return
        self.history.servicings[visit.index] = record._replace(
            purpose=visit.purpose, done=True
        )
        self.visits.remove(visit)
        craft = visit.craft
        craft.visit, craft.services = None, craft.services + 1
        self.simulation.return_serviced(
            time, visit.plane, visit.position, craft, visit.purpose == "repair"
        )
