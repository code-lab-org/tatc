"""
The spares in orbit of a simulated mission that age while they wait, and may fail before
they are needed (see `FailureModel.spare_aging`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any


@dataclass(eq=False)
class StoredSpare:
    """
    A spare that ages in orbit: the life that it had left when it was stored, as that of
    a satellite that operates, how fast it ages relative to one, and the satellite that
    it is, if it operated before and was refueled (see `Servicers`).
    """

    stored: float
    """float: When it was stored (years from the start of development)."""
    left: float
    """float: The life left then (years of operation)."""
    aging: float
    """float: The years of operation by which it ages in a year."""
    craft: Any = None
    """Any: The satellite, if it operated before, whose life goes on."""
    services: int = 0
    """int: The times that it was serviced."""

    @property
    def fails(self) -> float:
        """float: When it fails, if it is still a spare then."""
        return self.stored + self.left / self.aging if self.aging > 0 else math.inf

    def age(self, time: float) -> float:
        """Gets the years of operation by which it has aged as a spare until a time."""
        return self.aging * (time - self.stored)

    def rest(self, time: float) -> float:
        """Gets the life left at a time (years of operation)."""
        return max(self.left - self.age(time), 0.0)


class Storage:
    """
    The spares that wait in the planes of a mission as it is simulated, each with its
    life, and those that failed without it being known yet.

    Args:
        simulation (Any): The simulation of the mission.
    """

    def __init__(self, simulation: Any):
        self.simulation = simulation
        planes = range(len(simulation.deployment.planes))
        self.spares: list[list[StoredSpare]] = [[] for _ in planes]
        self.unknown: list[list[StoredSpare]] = [[] for _ in planes]
        self.numbers = [0] * len(planes)

    def store(self, time: float, plane: int, item: Any = None) -> None:
        """A satellite is a spare of a plane: a new one, one that was serviced, or a
        spare that was not needed after all."""
        simulation = self.simulation
        kind = simulation.deployment.planes[plane].kind
        if isinstance(item, StoredSpare):
            # (which aged meanwhile, so that it fails when it would have)
            self.spares[plane].append(item)
            return
        goes_on = item is not None and not item.renewed
        if goes_on:
            left = max(item.fails - item.paused, 0.0)  # (as it did not age since)
        else:
            # (drawn by its number, whatever the position that it may take)
            self.numbers[plane] += 1
            left = simulation.draws.life(
                simulation.model.life_of(kind),
                (11, plane, self.numbers[plane]),
                simulation.end - time,
            )
        spare = StoredSpare(
            time,
            left,
            simulation.model.spare_aging_of(kind),
            item if goes_on else None,
            0 if item is None else item.services,
        )
        self.spares[plane].append(spare)
        if spare.fails < simulation.end:
            simulation.push_storage(spare.fails, "fail", plane, spare)

    def take(self, plane: int) -> StoredSpare:
        """Takes a spare of a plane: one that was serviced, or else the one that has
        waited the longest."""
        spares = self.spares[plane]
        index = next((k for k, item in enumerate(spares) if item.services > 0), 0)
        return spares.pop(index)

    def fail(self, time: float, plane: int, spare: StoredSpare) -> None:
        """A spare fails, if it still waits."""
        if spare not in self.spares[plane]:
            return
        self.spares[plane].remove(spare)
        self.unknown[plane].append(spare)
        self.simulation.lose_spare(time, plane)
        known = time + self.simulation.policy.detection_years
        self.simulation.push_storage(known, "discover", plane, spare)

    def discover(self, time: float, plane: int, spare: StoredSpare | None) -> None:
        """A spare of a plane is known to have failed, or all of those that did, as the
        plane needs one and has none."""
        found = [k for k in self.unknown[plane] if spare is None or k is spare]
        for item in found:
            self.unknown[plane].remove(item)
        if found:
            self.simulation.replace_spares(time, plane, len(found), spare is None)

    def retire(self, plane: int) -> None:
        """The spares of a plane are no longer needed."""
        self.spares[plane].clear()
        self.unknown[plane].clear()
