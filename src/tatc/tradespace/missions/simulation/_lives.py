"""
The lives of the satellites of a mission as it is simulated: when each fails, loses its
instruments, and runs out of propellant.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from typing import TYPE_CHECKING

from ._state import Craft, Part
from ._storage import StoredSpare

if TYPE_CHECKING:
    from ..propellant import PropellantSupply
    from ._simulation import Simulation


class Lives(Part):
    """
    The lives of the satellites of a mission: drawn as they are launched, and shortened by
    the delta-v of their moves.
    """

    def __init__(self, simulation: Simulation):
        super().__init__(simulation)
        fails = self.draws.seed is not None
        # the propellant of the satellites, if it limits their lives, and the factor of
        # its use in this history
        self.propellant: PropellantSupply | None = self.deployment.propellant
        self.factor = 1.0
        if fails and self.propellant is not None and self.propellant.spread:
            self.factor = self.propellant.factor(float(self.draws.uniforms((5,), 1)[0]))
        # the instruments of each position that may fail, and the number of all
        self.carried: dict[tuple[int, int], tuple[str, ...]] = {}
        self.numbers: dict[tuple[int, int], int] = {}
        if fails and self.model.loses_instruments:
            self.carried, self.numbers = self._get_instruments()
            self.history.instruments = dict(self.carried)

    def _get_instruments(self) -> tuple[dict, dict]:
        """Gets the instruments of each position that may fail, and the number of
        all of its instruments (see `FailureModel.instruments`)."""
        lives = self.model.instruments
        failing = {name for name, life in lives.items() if life is not None}
        names = self.deployment.instrument_names()
        if names is None:
            # (of satellites that are not given, each carries those of the model)
            names = dict.fromkeys(self.slots, tuple(lives))
        known = {name for items in names.values() for name in items}
        if set(lives) - known:
            raise ValueError(
                f"no satellites have instruments named {sorted(set(lives) - known)}"
            )
        return (
            {
                place: tuple(name for name in items if name in failing)
                for place, items in names.items()
            },
            {place: len(items) for place, items in names.items()},
        )

    def draw(
        self, plane: int, position: int, generation: int, start: float = 0.0
    ) -> float:
        """Draws the life of a satellite launched to a position."""
        if self.draws.seed is None:
            return math.inf  # nothing fails without a seed
        life = self.model.life_of(self.deployment.planes[plane].kind)
        key = (0, plane, position, generation)
        return self.draws.life(life, key, self.end - start)

    def launch(
        self,
        time: float,
        plane: int,
        position: int,
        generation: int,
        spare: StoredSpare | None = None,
    ) -> Craft:
        """Launches a satellite (or starts to operate a spare, which did not age
        before, or is given), drawing its life and those of its instruments."""
        aged = 0.0 if spare is None else spare.age(time)
        craft = Craft(self.deployment.planes[plane].kind, time - aged, filled=time)
        if spare is None:
            craft.fails = time + self.draw(plane, position, generation, time)
        else:
            craft.fails = time + spare.rest(time)
        carried = self.carried.get((plane, position), ())
        if carried:
            key = (plane, position, generation)
            lives = self.model.instruments
            order = {name: index for index, name in enumerate(lives)}
            drawn = (
                {
                    name: self.draws.life(
                        lives[name], (6, *key, order[name]), self.end - time
                    )
                    for name in carried
                }
                if spare is None
                else spare.lives
            )
            times = [(time - aged + drawn[name], name) for name in carried]
            craft.instruments = tuple(sorted(times))
            if len(times) == self.numbers[plane, position]:
                craft.blind = craft.instruments[-1][0]
        self.spend(time, craft, 0.0)
        return craft

    def spend(self, time: float, craft: Craft, delta_v: float) -> None:
        """A satellite moves by a delta-v, for which it runs out of propellant
        sooner, if its propellant limits its life."""
        if self.propellant is not None:
            craft.spent += delta_v
            craft.empty = max(self.get_end(craft), time)

    def get_end(self, craft: Craft, delta_v: float = 0.0) -> float:
        """When a satellite runs out of propellant, if it also moves by a delta-v."""
        # (whose use is by the time after the first launch)
        return self.begin + self.propellant.until(
            craft.kind, craft.filled - self.begin, craft.spent + delta_v, self.factor
        )

    def resume(self, time: float, craft: Craft) -> Craft:
        """A satellite that was refueled operates again, with all of its propellant (or
        one that was not, with the rest of it), and the rest of its life and those of its
        instruments, which did not age since it stopped."""
        waited = time - craft.paused
        craft.fails += waited
        craft.instruments = tuple(
            (failed + waited if failed > craft.paused else failed, name)
            for failed, name in craft.instruments
        )
        if craft.blind < math.inf:
            craft.blind = craft.instruments[-1][0]
        if craft.unfilled:
            craft.unfilled = False
        else:
            craft.filled, craft.spent, craft.moves = time, 0.0, 0
        self.spend(time, craft, 0.0)
        return craft
