"""
The state of a mission as it is simulated: its satellites (`Craft`), the positions of its
planes (`Slot`), where its spares go (`Destination`), and what the parts of the simulation
share (`Part`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, NamedTuple

if TYPE_CHECKING:
    from ._simulation import Simulation


@dataclass
class Craft:  # pylint: disable=too-many-instance-attributes
    """
    A satellite from its launch, wherever it is: when it would fail, run out of
    propellant (see `PropellantSupply`), and have lost all of its instruments, and
    when each of those that it loses fails, in order. Also the instruments known to
    have failed, the delta-v of its moves, and the times that it moved along its plane
    (see `RestorationPolicy.respacings`). If it replaced one before that ran out of
    propellant, also when that would have, and if it is a planned replacement on its
    way, its key in those planned (see `Simulation.replaced`).

    Of one that may be serviced (see `Servicers`): since when it uses the propellant
    that it has, the times that it was serviced, the number of its random numbers, when
    it was last known to need a repair that is drawn, whether it cannot be repaired, the
    service that it awaits, since when it does not age (waiting to operate again), and
    whether it is as good as new once it does, or has the propellant that it had left (as
    one that was not needed, and becomes a spare, see `Storage`).
    """

    kind: Any
    launched: float
    fails: float = math.inf
    empty: float = math.inf
    blind: float = math.inf
    instruments: tuple[tuple[float, str], ...] = ()
    known: set[str] = field(default_factory=set)
    spent: float = 0.0
    moves: int = 0
    after: float = -math.inf
    planned: tuple[tuple[int, int], int] | None = None
    filled: float = 0.0
    services: int = 0
    faults: int = 0
    drawn: float | None = None
    refused: bool = False
    visit: Any = None
    paused: float = 0.0
    renewed: bool = False
    unfilled: bool = False

    @property
    def ends(self) -> float:
        """float: When it stops operating."""
        return min(self.fails, self.empty, self.blind)

    @property
    def cause(self) -> str:
        """str: Why it stops operating (see `Failure.cause`)."""
        if self.fails == self.ends:
            return "life"
        return "propellant" if self.empty == self.ends else "instruments"


@dataclass
class Slot:  # pylint: disable=too-many-instance-attributes
    """
    The state of a position of a plane: the generation of its satellite,
    when it began to operate (or `None`), when it failed, whether it awaits
    restoration, the generation of the last satellite launched to it, and the
    restorations on their way to it (see `MissionTransfers`). Also its satellite,
    the index in the history of its stay away from its place, if any (see
    `RestorationPolicy.respacings`), those of the failures of its instruments, when it
    was found to need a replacement while it operates (kept until it is replaced, also
    once it fails), and when it lost a critical instrument, if that is why. Also whether
    that replacement is ordered or on its way, for which the satellite is not serviced
    any longer, and the time at which a restoration is requested, if one is since a
    satellite last took the position.
    """

    generation: int = -1
    latest: int = -1
    coming: int = 0
    up: float | None = None
    down: float | None = None
    pending: bool = False
    craft: Craft | None = None
    away: int | None = None
    lost: list[int] = field(default_factory=list)
    worn: float | None = None
    impaired: float | None = None
    relieved: bool = False
    requested: float | None = None

    @property
    def is_open(self) -> bool:
        """bool: Whether a restoration takes the position: its satellite failed, or
        needs a replacement."""
        return self.up is None or self.worn is not None

    @property
    def spared(self) -> float:
        """float: When the satellite that operates would run out of propellant, if it
        is to be replaced before only as that is foreseen."""
        foreseen = self.up is not None and self.worn is not None
        return self.craft.empty if foreseen and self.impaired is None else -math.inf

    def needed(self, time: float) -> float:
        """Gets since when a satellite that is restored at a time was needed: the
        failure of the former, or of its critical instrument, or if it still
        operates, then."""
        since = [self.impaired, self.down if self.up is None else None]
        return min((value for value in since if value is not None), default=time)


class Destination(NamedTuple):
    """
    Where launches of restorations and spares go, and spares wait: a plane, or a parking
    orbit (by its index).
    """

    index: int
    """int: The index, of planes first and then parking orbits, in the keys of random
    numbers."""
    plane: int | None = None
    parking: int | None = None


class Part:
    """
    A part of the simulation of a mission (see `Simulation`), with the state that only it
    changes, and what all parts read.

    Args:
        simulation (Simulation): The simulation.
    """

    # pylint: disable=too-many-instance-attributes, too-few-public-methods

    def __init__(self, simulation: Simulation):
        self.simulation = simulation
        self.deployment, self.policy = simulation.deployment, simulation.policy
        self.model, self.draws = simulation.model, simulation.draws
        self.history, self.slots = simulation.history, simulation.slots
        self.begin, self.end = simulation.begin, simulation.end
