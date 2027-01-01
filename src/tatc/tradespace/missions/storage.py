"""
The spares in orbit of a simulated mission that age while they wait, and may fail before
they are needed (see `FailureModel.spare_aging`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Any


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
    place: int = -1
    """int: Where it waits, or is on the way to (see `Storage`)."""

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
    without it being known yet. Their places are the planes, by index, and then the
    parking orbits.

    Args:
        simulation (Any): The simulation of the mission.
    """

    def __init__(self, simulation: Any):
        self.simulation = simulation
        deployment = simulation.deployment
        self.planes = len(deployment.planes)
        kinds = [plane.kind for plane in deployment.planes]
        # the type of each place, and the planes to which its spares may go
        self.kinds = [*kinds, *(item.kind for item in deployment.parking)]
        self.goals = [
            *([plane] for plane in range(self.planes)),
            *(
                [plane for plane, kind in enumerate(kinds) if kind == item.kind]
                for item in deployment.parking
            ),
        ]
        places = range(len(self.kinds))
        self.spares: list[list[StoredSpare]] = [[] for _ in places]
        self.unknown: list[list[StoredSpare]] = [[] for _ in places]
        # (when each on its way arrives, and whether it was ordered, see `Stocks`)
        self.coming: list[dict[StoredSpare, tuple[float, bool]]] = [{} for _ in places]
        self.numbers = [0] * len(places)

    def _get_carried(self, planes: Sequence[int]) -> list[tuple[tuple[str, ...], int]]:
        """Gets the instruments of each position of planes that may fail, and the number
        of all of its instruments."""
        simulation = self.simulation
        return [
            (
                simulation.carried.get((plane, position), ()),
                simulation.numbers.get((plane, position), 0),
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

    def _draw(self, time: float, place: int) -> StoredSpare:
        """Launches a spare, drawing its life and those of its instruments."""
        simulation = self.simulation
        kind = self.kinds[place]
        # (drawn by its number, whatever the position that it may take)
        self.numbers[place] += 1
        key, remaining = (place, self.numbers[place]), simulation.end - time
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
            self.simulation.push_storage(max(spare.fails, time), "fail", spare)

    def launch(
        self, time: float, arrival: float, plane: int, ordered: bool
    ) -> StoredSpare:
        """A spare is launched, and ages on the way to its plane."""
        spare = self._draw(time, plane)
        self.coming[plane][spare] = arrival, ordered
        self._watch(spare)
        return spare

    def send(
        self, time: float, arrival: float, parking: int, plane: int, count: int
    ) -> list[StoredSpare]:
        """Spares of a parking orbit (its place) go to a plane that ordered them, and age
        on the way. They are of use there only while any of the instruments of its
        satellites works, which may be others than those of the other planes: one
        without any has failed as it is sent."""
        spares = [self.take(parking) for _ in range(count)]
        for spare in spares:
            spare.place = plane
            self.coming[plane][spare] = arrival, True
            expected, spare.blind = spare.fails, self._get_blind([plane], spare.lives)
            if spare.fails < expected:
                self._watch(spare, time)
        return spares

    def receive(self, plane: int, spares: Sequence[StoredSpare]) -> list[StoredSpare]:
        """Spares launched to a plane arrive there: gets those not known to have failed
        on the way."""
        coming = self.coming[plane]
        return [spare for spare in spares if coming.pop(spare, None) is not None]

    def store(self, time: float, plane: int, item: Any = None) -> bool:
        """A satellite is a spare of a plane (or another place): a new one, one that was
        serviced or was not needed where it went, or a spare that arrives, or was not
        needed after all. Returns whether it waits: not if it failed on the way, which is
        not known yet."""
        if isinstance(item, StoredSpare):
            # (which aged meanwhile, so that it fails when it would have)
            (self.unknown if item.lost else self.spares)[plane].append(item)
            return not item.lost
        if item is not None and not item.renewed:
            # (as it did not age since it stopped)
            spare = StoredSpare(
                time,
                max(item.fails - item.paused, 0.0),
                self.simulation.model.spare_aging_of(self.kinds[plane]),
                item,
                blind=max(item.blind - item.paused, 0.0),
                place=plane,
            )
        else:
            spare = self._draw(time, plane)
        spare.services = 0 if item is None else item.services
        self.spares[plane].append(spare)
        self._watch(spare)
        return True

    def take(self, plane: int) -> StoredSpare:
        """Takes a spare of a plane: one that was serviced, or else the one that has
        waited the longest."""
        spares = self.spares[plane]
        index = next((k for k, item in enumerate(spares) if item.services > 0), 0)
        return spares.pop(index)

    def fail(self, time: float, spare: StoredSpare) -> None:
        """A spare fails, if it still waits, or is on the way to its plane (and did not
        fail there before, see `send`)."""
        plane = spare.place
        waits = spare in self.spares[plane]
        if waits:
            self.spares[plane].remove(spare)
            self.unknown[plane].append(spare)
        elif spare in self.coming[plane] and not spare.lost:
            spare.lost = True
        else:
            return
        self.simulation.lose_spare(time, plane, waits)
        known = time + self.simulation.policy.detection_years
        self.simulation.push_storage(known, "discover", plane, spare)

    def discover(self, time: float, plane: int, spare: StoredSpare | None) -> None:
        """A spare of a plane (or another place) is known to have failed, or all of those
        that did, as the plane needs one and has none (but for those on their way)."""
        if spare in self.coming[plane]:
            arrival, ordered = self.coming[plane].pop(spare)
            self.simulation.miss_spare(time, plane, arrival, ordered)
            return
        found = [k for k in self.unknown[plane] if spare is None or k is spare]
        for item in found:
            self.unknown[plane].remove(item)
        if found:
            self.simulation.replace_spares(time, plane, len(found), spare is None)

    def retire(self, plane: int) -> None:
        """The spares of a plane are no longer needed."""
        self.spares[plane].clear()
        self.unknown[plane].clear()
        self.coming[plane].clear()
