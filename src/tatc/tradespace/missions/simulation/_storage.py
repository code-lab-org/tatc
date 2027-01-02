"""
The spares in orbit of a simulated mission that age while they wait, and may fail before
they are needed (see `FailureModel.spare_aging`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from ._state import Destination

if TYPE_CHECKING:
    from ._simulation import Simulation


@dataclass(eq=False)
class StoredSpare:
    """
    A spare that ages in orbit: the life that it had left when it was launched (or became
    a spare), as that of a satellite that operates, how fast it ages relative to one, and
    the satellite that it is, if it was not launched as a spare: one that was refueled
    (see `Servicers`), or was not needed where it went.
    """

    stored: float
    """float: When it was launched, or became a spare (years from the start of
    development)."""
    left: float
    """float: The life left then (years of operation)."""
    aging: float
    """float: The years of operation by which it ages in a year."""
    craft: Any = None
    """Any: The satellite, if it was not launched as a spare, whose life goes on."""
    services: int = 0
    """int: The times that it was serviced."""
    lives: dict[str, float] = field(default_factory=dict)
    """dict[str, float]: The life left then of each instrument that may fail (years of
    operation), unless it is that of a satellite given."""
    blind: float = math.inf
    """float: The years of operation in which it loses all of its instruments."""
    lost: bool = False
    """bool: Whether it failed on the way to its plane."""
    place: Destination | None = None
    """Destination: Where it waits, or is on the way to (see `Storage`)."""

    @property
    def fails(self) -> float:
        """float: When it fails, or has lost all of its instruments, if it is still a
        spare then."""
        if self.aging == 0:
            return math.inf
        return self.stored + min(self.left, self.blind) / self.aging

    @property
    def cause(self) -> str:
        """str: Why it fails (see `Failure.cause`)."""
        return "life" if self.left <= self.blind else "instruments"

    def age(self, time: float) -> float:
        """Gets the years of operation by which it has aged as a spare until a time."""
        return self.aging * (time - self.stored)

    def rest(self, time: float) -> float:
        """Gets the life left at a time (years of operation)."""
        return max(self.left - self.age(time), 0.0)


class Storage:
    """
    The spares that wait in the planes and parking orbits of a mission as it is
    simulated, or are on the way to them, each with its life, and those that failed
    without it being known yet, by plane or parking orbit (see `Destination`).

    Args:
        simulation (Simulation): The simulation of the mission.
    """

    def __init__(self, simulation: Simulation):
        self.simulation = simulation
        deployment = simulation.deployment
        kinds = [plane.kind for plane in deployment.planes]
        # the type of each place, and the planes to which its spares may go
        self.kinds: dict[Destination, Any] = {}
        self.goals: dict[Destination, list[int]] = {}
        for plane, place in enumerate(simulation.planes):
            self.kinds[place], self.goals[place] = kinds[plane], [plane]
        for item, place in zip(deployment.parking, simulation.parking):
            self.kinds[place] = item.kind
            self.goals[place] = [k for k, kind in enumerate(kinds) if kind == item.kind]
        self.spares: dict[Destination, list[StoredSpare]] = {k: [] for k in self.kinds}
        self.unknown: dict[Destination, list[StoredSpare]] = {k: [] for k in self.kinds}
        # (when each on its way arrives, and whether it was ordered, see `Stocks`)
        self.coming: dict[Destination, dict[StoredSpare, tuple[float, bool]]] = {
            k: {} for k in self.kinds
        }
        self.numbers = dict.fromkeys(self.kinds, 0)

    def _get_carried(self, planes: Sequence[int]) -> list[tuple[tuple[str, ...], int]]:
        """Gets the instruments of each position of planes that may fail, and the number
        of all of its instruments."""
        simulation = self.simulation
        return [
            (
                simulation.lives.carried.get((plane, position), ()),
                simulation.lives.numbers.get((plane, position), 0),
            )
            for plane in planes
            for position in range(simulation.deployment.planes[plane].satellites)
        ]

    def _get_blind(self, planes: Sequence[int], lives: dict[str, float]) -> float:
        """Gets when a spare for planes has lost all of its instruments, by the life of
        each. If they differ by position, it is of use while it would be in any."""
        return max(
            (
                (
                    max(lives[name] for name in names)
                    if names and len(names) == number
                    else math.inf
                )
                for names, number in self._get_carried(planes)
            ),
            default=math.inf,
        )

    def _draw(self, time: float, place: Destination) -> StoredSpare:
        """Launches a spare, drawing its life and those of its instruments."""
        simulation = self.simulation
        kind = self.kinds[place]
        # (drawn by its number, whatever the position that it may take)
        self.numbers[place] += 1
        key, remaining = (place.index, self.numbers[place]), simulation.end - time
        carried = {
            name for names, _ in self._get_carried(self.goals[place]) for name in names
        }
        lives = {
            name: simulation.draws.life(life, (12, *key, index), remaining)
            for index, (name, life) in enumerate(
                (simulation.model.instruments or {}).items()
            )
            if name in carried
        }
        return StoredSpare(
            time,
            simulation.draws.life(
                simulation.model.life_of(kind), (11, *key), remaining
            ),
            simulation.model.spare_aging_of(kind),
            lives=lives,
            blind=self._get_blind(self.goals[place], lives),
            place=place,
        )

    def _watch(self, spare: StoredSpare, time: float = 0.0) -> None:
        """A spare fails later, or at a time if it has by then, if that is before the end
        of the mission."""
        if spare.fails < self.simulation.end:
            self.simulation.schedule(max(spare.fails, time), self.fail, spare)

    def launch(
        self, time: float, arrival: float, place: Destination, ordered: bool
    ) -> StoredSpare:
        """A spare is launched, and ages on the way to its plane."""
        spare = self._draw(time, place)
        self.coming[place][spare] = arrival, ordered
        self._watch(spare)
        return spare

    def send(
        self,
        time: float,
        arrival: float,
        parking: Destination,
        plane: Destination,
        count: int,
    ) -> list[StoredSpare]:
        """Spares of a parking orbit (its place) go to a plane that ordered them, and age
        on the way. They are of use there only while any of the instruments of its
        satellites works, which may be others than those of the other planes: one
        without any has failed as it is sent."""
        spares = [self.take(parking) for _ in range(count)]
        for spare in spares:
            spare.place = plane
            self.coming[plane][spare] = arrival, True
            expected, spare.blind = spare.fails, self._get_blind(
                [plane.plane], spare.lives
            )
            if spare.fails < expected:
                self._watch(spare, time)
        return spares

    def receive(
        self, plane: Destination, spares: Sequence[StoredSpare]
    ) -> list[StoredSpare]:
        """Spares launched to a plane arrive there: gets those not known to have failed
        on the way."""
        coming = self.coming[plane]
        return [spare for spare in spares if coming.pop(spare, None) is not None]

    def store(self, time: float, place: Destination, item: Any = None) -> bool:
        """A satellite is a spare of a plane (or another place): a new one, one that was
        serviced or was not needed where it went, or a spare that arrives, or was not
        needed after all. Returns whether it waits: not if it failed on the way, which is
        not known yet."""
        if isinstance(item, StoredSpare):
            # (which aged meanwhile, so that it fails when it would have)
            (self.unknown if item.lost else self.spares)[place].append(item)
            return not item.lost
        if item is not None and not item.renewed:
            # (as it did not age since it stopped)
            spare = StoredSpare(
                time,
                max(item.fails - item.paused, 0.0),
                self.simulation.model.spare_aging_of(self.kinds[place]),
                item,
                blind=max(item.blind - item.paused, 0.0),
                place=place,
            )
        else:
            spare = self._draw(time, place)
        spare.services = 0 if item is None else item.services
        self.spares[place].append(spare)
        self._watch(spare)
        return True

    def take(self, place: Destination) -> StoredSpare:
        """Takes a spare of a plane: one that was serviced, or else the one that has
        waited the longest."""
        spares = self.spares[place]
        index = next((k for k, item in enumerate(spares) if item.services > 0), 0)
        return spares.pop(index)

    def fail(self, time: float, spare: StoredSpare) -> None:
        """A spare fails, if it still waits, or is on the way to its plane (and did not
        fail there before, see `send`)."""
        place = spare.place
        waits = spare in self.spares[place]
        if waits:
            self.spares[place].remove(spare)
            self.unknown[place].append(spare)
        elif spare in self.coming[place] and not spare.lost:
            spare.lost = True
        else:
            return
        self.simulation.spares.lose(time, place, waits)
        known = time + self.simulation.policy.detection_years
        self.simulation.schedule(known, self.discover, place, spare)

    def discover(
        self, time: float, place: Destination, spare: StoredSpare | None
    ) -> bool:
        """A spare of a plane (or another place) is known to have failed, or all of those
        that did, as the plane needs one and has none (but for those on their way):
        returns whether any is found that waited."""
        if spare in self.coming[place]:
            arrival, ordered = self.coming[place].pop(spare)
            self.simulation.spares.miss(time, place, arrival, ordered)
            return False
        found = [k for k in self.unknown[place] if spare is None or k is spare]
        for item in found:
            self.unknown[place].remove(item)
        if found:
            self.simulation.spares.replace(time, place, len(found), spare is None)
        return bool(found)

    def retire(self, place: Destination) -> None:
        """The spares of a plane are no longer needed."""
        self.spares[place].clear()
        self.unknown[place].clear()
        self.coming[place].clear()
