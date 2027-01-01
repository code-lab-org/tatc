"""
The satellites left in the planes of a mission as they move along them to be evenly
spaced, after others fail (see `RestorationPolicy.respacings`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from ..mission import Respacing
from ._state import Part, Slot

if TYPE_CHECKING:
    from ._simulation import Simulation


class Respacer(Part):
    """
    The satellites of a mission that are away from their places along their planes, or on
    the way.
    """

    def __init__(self, simulation: Simulation):
        super().__init__(simulation)
        # the places to which satellites move, if the policy respaces them, and the shifts
        # to which those of each plane are moving, by position
        self.plan = self.deployment.spacing
        self.going: dict[int, dict[int, float]] = {}

    def _in_place(self, time: float, plane: int) -> list[int]:
        """The positions of a plane whose satellites operate in the plane, not on
        the way to it."""
        positions = []
        for position in range(self.deployment.planes[plane].satellites):
            index = self.simulation.drifting.get((plane, position))
            if self.slots[plane, position].up is not None and (
                index is None or self.history.transfers[index].arrival <= time
            ):
                positions.append(position)
        return positions

    def get_shift(self, plane: int, position: int) -> float:
        """The shift of a satellite from its place along its plane (degrees)."""
        index = self.slots[plane, position].away
        return 0.0 if index is None else self.history.respaced[index].shift

    def _on_respace(self, time: float, plane: int) -> None:
        """
        The satellites of a plane start to move to where they are evenly spaced
        without those known to have failed, if they are not there or on the way
        already and each that must move has the moves left (see
        `RestorationPolicy.respacings`), and the propellant for them (see
        `PropellantSupply`).
        They arrive together, after the time of the longest move: also from where
        those on the way were going, as they may be anywhere between.
        """
        if plane in self.simulation.retired:
            return
        built = range(self.deployment.planes[plane].satellites)
        targets = self.plan.get_shifts(
            plane, [k for k in built if self.simulation.is_missing(time, plane, k)]
        )
        going = self.going.get(plane, {})
        longest, moving, to = 0.0, [], {}
        for position in self._in_place(time, plane):
            shift = self.get_shift(plane, position)
            heading = going.get(position, shift)
            to[position] = targets[position]
            if targets[position] != heading:
                # (and back again, if those that failed are to be restored)
                back = self.policy.restore and targets[position] != 0
                moving.append((position, 2 if back else 1))
            longest = max(
                longest, *(abs(targets[position] - value) for value in (shift, heading))
            )
        crafts = {k: self.slots[plane, k].craft for k, _ in moving}
        if not moving or any(
            crafts[k].moves + needed > self.policy.respacings for k, needed in moving
        ):
            return
        arrival = time + self.plan.get_years(plane, longest)
        spends = (
            self.simulation.lives.propellant is not None
            and self.policy.respace_years is None
        )
        if spends:
            delta_v = self.deployment.transfers.delta_v
            if any(
                self.simulation.lives.get_end(crafts[k], n * delta_v) <= arrival
                for k, n in moving
            ):
                return
        for craft in crafts.values():
            craft.moves += 1
        self.history.respacings += len(moving)
        self.going[plane] = to
        self.simulation.schedule(arrival, self.__on_respaced, plane, to)
        for position, craft in crafts.items() if spends else ():
            self.simulation.lives.spend(time, craft, delta_v)
            self.simulation.expect(time, plane, position)

    def __on_respaced(self, time: float, plane: int, targets: dict[int, float]) -> None:
        """The satellites of a plane arrive where they move, unless they were moved
        elsewhere meanwhile."""
        if self.going.get(plane) is not targets or plane in self.simulation.retired:
            return
        del self.going[plane]
        for position in self._in_place(time, plane):
            if position in targets:
                self.place(time, plane, position, targets[position])

    def watch(self, time: float, plane: int) -> None:
        """The satellites of a plane may move at a time, after all else then (such as the
        restoration of the one that failed), if the policy respaces them."""
        if self.plan is not None:
            self.simulation.schedule(time, self._on_respace, plane, rank=1)

    def place(self, time: float, plane: int, position: int, shift: float) -> None:
        """A satellite operates at a shift from its place along its plane."""
        slot = self.slots[plane, position]
        if shift == self.get_shift(plane, position):
            return
        self.leave(time, slot)
        if shift != 0:
            slot.away = len(self.history.respaced)
            self.history.respaced.append(
                Respacing(time, self.end, plane, position, shift)
            )

    def leave(self, time: float, slot: Slot) -> None:
        """A satellite no longer operates away from its place, if it did."""
        if slot.away is not None:
            item = self.history.respaced[slot.away]
            self.history.respaced[slot.away] = item._replace(end=time)
            slot.away = None

    def drop(self, plane: int, position: int) -> None:
        """A satellite that failed no longer moves."""
        self.going.get(plane, {}).pop(position, None)
