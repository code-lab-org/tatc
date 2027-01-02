"""
The spares in the planes of a mission as it is simulated, and on their way there, whether
they age (see `Storage`) or not.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from ._state import Craft, Destination, Part
from ._storage import Storage

if TYPE_CHECKING:
    from ._simulation import Simulation


class Spares(Part):
    """
    The spares in orbit of a mission: those that wait in its planes, and where each goes.
    """

    def __init__(self, simulation: Simulation):
        super().__init__(simulation)
        # the spares that wait in each plane, and since when, and their lives, if they age
        self.counts = dict.fromkeys(range(len(self.deployment.planes)), 0)
        self.since: dict[int, float] = {}
        self.storage: Storage | None = None
        if self.draws.seed is not None and self.model.ages_spares:
            self.storage = Storage(simulation)
            self.history.spare_failures = []

    def _on_activate(
        self, time: float, plane: int, position: int, source: str, craft: Any
    ) -> None:
        """A spare arrives at the place of a failed satellite."""
        slot = self.slots[plane, position]
        if plane in self.simulation.retired:
            return  # (of a retired plane)
        if not slot.is_open:
            self.store(time, plane, [craft])  # not needed: back to waiting
            return
        self.simulation.restore(time, plane, position, source, craft)

    def launch(
        self,
        time: float,
        arrival: float,
        plane: int,
        count: int,
        *,
        ordered: bool = False,
    ) -> None:
        """Launches spares to a plane, where they wait once they arrive: those ordered
        (or planned), or satellites that are not needed otherwise."""
        spares: list[Any] = [None] * count
        if arrival <= time:
            self._on_spares(time, plane, spares, ordered)
            return
        end = min(arrival, self.end)
        if self.storage is None:
            self.history.transits.append((time, end, count))
        else:
            place = self.simulation.planes[plane]
            spares = [
                self.storage.launch(time, arrival, place, ordered) for _ in spares
            ]
            self._transit(time, end, spares)
        self.simulation.schedule(arrival, self._on_spares, plane, spares, ordered)

    def _transit(self, time: float, end: float, spares: Sequence[Any]) -> None:
        """Spares that age are on the way, until they fail."""
        self.history.transits.extend(
            (time, min(end, spare.fails), 1) for spare in spares if spare.fails > time
        )

    def send_parked(
        self, time: float, arrival: float, parking: int, plane: int, count: int
    ) -> None:
        """Spares of a parking orbit go to a plane that ordered them."""
        end = min(arrival, self.end)
        if self.storage is None:
            spares: list[Any] = [None] * count
            self.history.transits.append((time, end, count))
        else:
            destinations = (
                self.simulation.parking[parking],
                self.simulation.planes[plane],
            )
            spares = self.storage.send(time, arrival, *destinations, count)
            self._transit(time, end, spares)
        self.simulation.schedule(arrival, self._on_spares, plane, spares, True)

    def _on_spares(
        self, time: float, plane: int, spares: list[Any], ordered: bool
    ) -> None:
        """Spares arrive in a plane (that is not retired since): new ones, or those
        given, if they age, but for those known to have failed on the way."""
        if plane in self.simulation.retired:
            return
        if self.storage is not None and spares[0] is not None:
            spares = self.storage.receive(self.simulation.planes[plane], spares)
        if ordered and self.simulation.stocks is not None:
            self.simulation.stocks.arrive(time, plane, spares)
        else:
            self.store(time, plane, spares)

    def store(self, time: float, plane: int, spares: Sequence[Any] = (None,)) -> None:
        """Spares wait in a plane, or take the places that wait for them: new ones
        (`None`), or those given (serviced, not needed after all, or that aged on their
        way)."""
        count = len(spares)
        if self.storage is not None:
            place = self.simulation.planes[plane]
            count = sum(self.storage.store(time, place, item) for item in spares)
        elif self.simulation.services is not None:
            for item in spares:
                self.simulation.services.keep(plane, item)
        self.park(time, plane, count)
        stocks = self.simulation.stocks
        if stocks is not None and stocks.fill(time, plane):
            stocks.order(time, plane)

    def use(self, time: float, plane: int, position: int) -> None:
        """A spare of a plane starts to drift to the place of a failed satellite."""
        self.simulation.relieve(plane, position)
        self.park(time, plane, -1)
        drift = self.policy.drift_years
        if drift is None:
            drift = self.deployment.planner.spare(plane)
        craft = (
            None
            if self.simulation.services is None
            else self.simulation.services.take(plane)
        )
        if self.storage is not None:
            craft = self.storage.take(self.simulation.planes[plane])
            if craft.fails < time + drift:
                self.simulation.schedule(
                    craft.fails, self._on_stray, plane, position, craft.cause
                )
                return
        self.simulation.schedule(
            time + drift, self._on_activate, plane, position, "orbit", craft
        )

    def _on_stray(self, time: float, plane: int, position: int, cause: str) -> None:
        """A spare fails on its way to the place of a failed satellite."""
        if plane not in self.simulation.retired:
            self.simulation.lose(time, plane, position, "orbit", cause)

    def lose(self, time: float, place: Destination, waits: bool) -> None:
        """A spare of a plane (or parking orbit) fails as it waits, or on the way there."""
        if place.parking is None:
            self.park(time, place.plane, -int(waits))
        else:
            self.simulation.stocks.keep(time, place.parking, -1)
        self.history.spare_failures.append((time, place.plane))
        self.simulation.stages.alert(time)

    def miss(self, time: float, place: Destination, arrival: float, ordered: bool):
        """A spare that was to arrive in a plane at a time is known to have failed on
        the way."""
        if ordered and self.simulation.stocks is not None:
            self.simulation.stocks.miss(place.plane, arrival)
        self.replace(time, place, 1)

    def replace(
        self, time: float, place: Destination, count: int, needed: bool = False
    ) -> None:
        """Spares of a plane (or parking orbit) are known to have failed, in place of
        which its policy may order others (if it orders at reorder points and one is
        needed, only after the places that wait are filled, see `Stocks.fill`), unless
        the plane has (or awaits) as many as it is to have, such as with a satellite that
        was not needed."""
        plane, stocks = place.plane, self.simulation.stocks
        if plane is None:
            stocks.order_parking(time, place.parking)
        elif stocks is not None:
            if not needed:
                stocks.order(time, plane)
        elif self.policy.restore and self.policy.replenish:
            kind = self.deployment.planes[plane].kind
            bookings = self.simulation.bookings
            ordered = sum(
                item[0] == "spare"
                for booking in bookings.open.get(place, ())
                for item in booking.items
            )
            held = self.count_known(plane) + len(self.storage.coming[place]) + ordered
            for _ in range(min(count, self.policy.orbit_spares_of(kind) - held)):
                bookings.replenish(time, plane)

    # --- spares that age

    def discover(self, time: float, place: Destination) -> bool:
        """The spares of a plane (or parking orbit) that failed are known, as it needs
        them: returns whether there are any."""
        return self.storage is not None and self.storage.discover(time, place, None)

    def count_unknown(self, place: Destination) -> int:
        """The spares of a plane (or parking orbit) that failed without it being known
        yet."""
        return 0 if self.storage is None else len(self.storage.unknown[place])

    def count_known(self, plane: int) -> int:
        """The spares in orbit of a plane, with those not yet known to have failed."""
        return self.counts[plane] + self.count_unknown(self.simulation.planes[plane])

    def store_parked(self, time: float, parking: int, count: int) -> None:
        """Spares are launched to a parking orbit."""
        if self.storage is not None:
            for _ in range(count):
                self.storage.store(time, self.simulation.parking[parking])

    # --- spares that wait

    def park(self, time: float, plane: int, change: int) -> None:
        """Changes the spares that wait in a plane."""
        if change == 0:
            return
        if self.counts[plane] > 0:
            since = self.since[plane]
            if time > since:
                self.history.parked.append((since, time, self.counts[plane]))
        self.counts[plane] += change
        self.since[plane] = time

    def keep(self, time: float, plane: int, craft: Craft) -> None:
        """A satellite that arrives in a plane is not needed, and is a spare: a new one, or
        if spares age, one that goes on with its life and the propellant that it has."""
        if self.storage is None:
            self.store(time, plane)
            return
        craft.paused, craft.unfilled = time, True
        self.store(time, plane, [craft])

    def retire(self, time: float, plane: int) -> None:
        """The spares of a plane are no longer needed."""
        if self.counts[plane] > 0:
            self.park(time, plane, -self.counts[plane])
        if self.storage is not None:
            self.storage.retire(self.simulation.planes[plane])

    def finish(self) -> None:
        """Ends the mission."""
        for plane, since in self.since.items():
            if self.counts[plane] > 0:
                self.history.parked.append((since, self.end, self.counts[plane]))
