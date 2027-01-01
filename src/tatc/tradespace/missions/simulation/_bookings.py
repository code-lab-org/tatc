"""
The launches of restorations and spares of a mission as it is simulated, and the
satellites that are produced for them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any

from ..events import Launch
from ..mission import Failure
from ._state import Destination, Part

if TYPE_CHECKING:
    from ._simulation import Simulation


@dataclass
class Booking:  # pylint: disable=too-many-instance-attributes
    """
    A launch of restorations or spares, open to more until it flies: at its time,
    or in its turn if it waits (see `Launches.clear`), late by the time since
    that for which it was first booked. Its destination is its plane, or a parking orbit
    (of spares for the planes of the type, see `Stocks`), or one that types share (its
    plane is of the first), with the spares of each type by the index of its stock.
    """

    time: float
    plane: int
    kind: Any
    destination: Destination
    items: list = field(default_factory=list)
    order: int = 0
    booked: float = 0.0
    turn: int | None = None
    loads: dict[int, int] | None = None


class Bookings(Part):
    """
    The satellites that restore others, or are spares, as they are ordered: produced (or
    taken from the ground), and booked on launches to their planes or parking orbits.
    """

    def __init__(self, simulation: Simulation):
        super().__init__(simulation)
        # the spares on the ground of each type, the launches open to others by their
        # destination, and the number of those booked
        self.ground: dict[Any, int] = {}
        self.open: dict[Destination, list[Booking]] = {}
        self.counts: dict[Destination, int] = {}

    def start(self) -> None:
        """Produces the first spares on the ground."""
        for kind in self.deployment.development:
            count = self.policy.ground_spares_of(kind)
            if count > 0:
                ready = self.simulation.launches.manifest.produce(
                    0.0, kind, count, "spare"
                )
                self.ground.setdefault(kind, 0)
                self.simulation.schedule(ready, self._on_stock, kind, count)

    def _on_stock(self, time: float, kind: Any, count: int) -> None:
        """Spares on the ground are produced."""
        del time
        self.ground[kind] = self.ground.get(kind, 0) + count

    def order_restoration(self, time: float, plane: int, position: int) -> bool:
        """Restores a position by a satellite from the ground, or from production,
        returning whether it is to arrive."""
        kind = self.deployment.planes[plane].kind
        if self.ground.get(kind, 0) > 0:
            launched, operating = self._get_use(plane, time)
            arrives = operating < self.end or self.deployment.schedule.sustained
            if launched < self.end and not arrives:
                return False  # (it would arrive after the mission, as any other)
            self.ground[kind] -= 1
            self._book(plane, kind, time, ("slot", position, "ground"))
            if self.policy.replenish:
                ready = self._produce(time, kind, "spare")
                if ready is not None:
                    self.simulation.schedule(ready, self._on_stock, kind, 1)
            return arrives
        ready = self._produce(time, kind, "restoration", plane)
        if ready is not None:
            self._book(plane, kind, ready, ("slot", position, "production"))
        return ready is not None

    def replenish(self, time: float, plane: int) -> None:
        """Orders a spare of a plane in place of one that was used, or failed."""
        kind = self.deployment.planes[plane].kind
        ready = self._produce(time, kind, "spare", plane)
        if ready is not None:
            self._book(plane, kind, ready, ("spare",))

    def on_booking(self, time: float, booking: Booking) -> None:
        """A launch is due, which is open to more until it flies."""
        key = (1, booking.destination.index, booking.order)
        if self.simulation.launches.clear(time, key, booking):
            self.fly(time, booking)

    def fly(self, time: float, booking: Booking) -> bool:
        """A launch of restorations or spares flies."""
        key = (1, booking.destination.index, booking.order)
        self.open[booking.destination].remove(booking)
        failed = self.simulation.launches.fails(*key)
        if failed:
            self.simulation.launches.stand_down(time, key)
        spare = all(item[0] == "spare" for item in booking.items)
        parking = booking.destination.parking
        loads = booking.loads or {parking: len(booking.items)}
        vehicle = (
            next(self.simulation.launches.manifest.vehicles) if len(loads) > 1 else None
        )
        for stock, count in loads.items():
            to = booking if stock is None else self.deployment.parking[stock]
            self.history.launches.append(
                Launch(
                    time,
                    to.plane,
                    to.kind,
                    -1,
                    count,
                    purpose="spare" if spare else "restoration",
                    failed=failed,
                    vehicle=vehicle,
                    late=time - booking.booked,
                    parking=stock,
                )
            )
        if failed:
            self.simulation.stages.alert(time)
        if parking is not None:
            self.simulation.stocks.arrive_parking(time, loads, failed)
            return True
        if failed and self.simulation.stocks is not None:
            self.simulation.stocks.lose(time, booking.plane, len(booking.items))
        years = self._get_transfer_years(
            booking.plane,
            [0 if item[0] == "spare" else item[1] for item in booking.items],
        )
        for item, transfer in zip(booking.items, years):
            if booking.plane in self.simulation.retired:
                break  # (to a retired plane)
            if item[0] == "spare":
                if not failed:
                    self.simulation.spares.launch(
                        time, time + transfer, booking.plane, 1, ordered=True
                    )
                continue
            _, position, source = item
            slot = self.slots[booking.plane, position]
            if failed:
                slot.pending = False
                self.history.failures.append(
                    Failure(time, booking.plane, position, "launch")
                )
                if self.policy.restore:
                    self.simulation.request(
                        time + max(self.policy.detection_years, 1e-6),
                        booking.plane,
                        position,
                    )
            else:
                self.simulation.send(
                    time, time + transfer, booking.plane, position, source
                )
        return True

    def _get_transfer_years(self, plane: int, positions: Sequence[int]) -> list[float]:
        """The time in which each satellite of a launch of restorations reaches
        its position (none without transfers)."""
        planner = self.deployment.planner
        if planner is None:
            return [0.0] * len(positions)
        return planner.restore(plane, positions)

    def order_spares(
        self, time: float, plane: int, count: int, parking: int | None = None
    ) -> float | None:
        """Orders spares of a plane from the ground (or of a parking orbit for the
        planes of its type), which share a launch, returning when they are expected, or
        `None` if they are not produced (see `_produce`)."""
        kind = self.deployment.planes[plane].kind
        ready = self._produce(time, kind, "spare", plane, count, parking)
        if ready is None:
            return None
        _, arrival = self._get_use(plane, ready, count, parking)
        self._book(plane, kind, ready, ("spare",), count, parking)
        return arrival

    def order_joint(self, time: float, loads: dict[int, int]) -> bool:
        """Orders spares of several types for a parking orbit that they share, in a launch
        of their own once all are ready, by the index of the stock of each type there:
        returns whether they are produced (see `_produce`)."""
        parking = self.deployment.parking
        items = [(parking[index].kind, count) for index, count in loads.items()]
        earliest = time + self.policy.procurement_years
        if not self.deployment.schedule.sustained:
            ready = max(
                self.simulation.launches.manifest.next_production(earliest, *item)[1]
                for item in items
            )
            if self.simulation.launches.manifest.next_slot(ready) >= self.end:
                return False
        ready = max(
            self.simulation.launches.manifest.produce(earliest, *item, "spare")
            for item in items
        )
        first = next(iter(loads))
        self._add_booking(
            Booking(
                self.simulation.launches.manifest.slot(ready),
                parking[first].plane,
                parking[first].kind,
                self.simulation.parking[parking[first].orbit],
                [("spare",)] * sum(loads.values()),
                loads=loads,
            )
        )
        return True

    def stock_spares(self, time: float, plane: int, count: int) -> float:
        """Produces the first satellites on the ground for a plane from a time,
        returning when they are ready."""
        kind = self.deployment.planes[plane].kind
        return self.simulation.launches.manifest.produce(time, kind, count, "spare")

    def build_spares(
        self, time: float, plane: int, count: int, wait: float
    ) -> float | None:
        """Produces satellites on the ground for a plane, returning when they are ready,
        or `None` if they could not be launched, after a wait, before the end of the
        mission (see `_produce`)."""
        kind = self.deployment.planes[plane].kind
        return self._produce(time, kind, "spare", plane, count, wait=wait)

    def launch_spares(self, ready: float, plane: int, count: int) -> float | None:
        """Launches satellites on the ground to a plane once they are ready, returning
        when they are expected, or `None` if it is not before the end of the mission."""
        _, arrival = self._get_use(plane, ready, count)
        if arrival >= self.end and not self.deployment.schedule.sustained:
            return None
        self._book(plane, self.deployment.planes[plane].kind, ready, ("spare",), count)
        return arrival

    def _produce(
        self,
        time: float,
        kind: Any,
        purpose: str,
        plane: int | None = None,
        count: int = 1,
        parking: int | None = None,
        wait: float = 0.0,
    ) -> float | None:
        """
        Orders satellites when they are needed, returning when they are ready, or
        `None` if it is not produced: if its launch to a plane, after a wait (or, without
        one, its stocking on the ground) would not be before the end of a
        mission that is not sustained, as of planned replacements (see
        `_Manifest.replace`).
        """
        earliest = time + self.policy.procurement_years
        if not self.deployment.schedule.sustained:
            _, used = self.simulation.launches.manifest.next_production(
                earliest, kind, count
            )
            if plane is not None:
                _, used = self._get_use(plane, used + wait, count, parking)
            if used >= self.end:
                return None
        return self.simulation.launches.manifest.produce(earliest, kind, count, purpose)

    def _get_use(
        self, plane: int, ready: float, count: int = 1, parking: int | None = None
    ) -> tuple[float, float]:
        """Gets the time of the launch of a plane (or to a parking orbit) for items
        that are ready at a time (see `_find_launch`), and that at which they reach
        it."""
        booking, slot = self._find_launch(plane, ready, count, parking)
        time = slot if booking is None else self._get_flight(booking)
        if parking is not None:
            return time, time
        return time, time + self._get_transfer_years(plane, [0])[0]

    def _find_launch(
        self, plane: int, ready: float, count: int = 1, parking: int | None = None
    ) -> tuple[Booking | None, float]:
        """
        Gets the launch of a plane (or to a parking orbit) for items that are ready
        at a time: an open one that has room and flies once they are ready, but no
        later than a new one would, or else `None`, and the time of a new one
        (at the next launch slot after waiting the batch years).
        """
        latest = self.simulation.launches.manifest.next_slot(
            ready + self.policy.batch_years
        )
        capacity = self.simulation.launches.manifest.capacity(plane)
        destination = self.simulation.get_destination(plane, parking)
        for booking in self.open.get(destination, []):
            time = self._get_flight(booking)
            if ready <= time <= latest and len(booking.items) + count <= capacity:
                return booking, latest
        return None, latest

    def _get_flight(self, booking: Booking) -> float:
        """The time at which a launch of restorations or spares is to fly: in its
        turn, if it waits."""
        if booking.turn is None:
            return booking.time
        interval = self.deployment.schedule.launch_interval
        return (
            self.simulation.launches.release
            + (booking.turn - self.simulation.launches.waited) * interval
        )

    def _book(
        self,
        plane: int,
        kind: Any,
        ready: float,
        item: tuple,
        count: int = 1,
        parking: int | None = None,
    ) -> None:
        """
        Books an item (or several alike) that is ready at a time on a launch of a
        plane, or to a parking orbit (see `_find_launch`).
        """
        booking, _ = self._find_launch(plane, ready, count, parking)
        if booking is not None:
            booking.items.extend([item] * count)
            return
        time = self.simulation.launches.manifest.slot(ready + self.policy.batch_years)
        self._add_booking(
            Booking(
                time,
                plane,
                kind,
                self.simulation.get_destination(plane, parking),
                [item] * count,
            )
        )

    def _add_booking(self, booking: Booking) -> None:
        """Adds a launch of a plane, or to a parking orbit."""
        destination = booking.destination
        booking.booked = booking.time
        booking.order = self.counts.get(destination, 0)
        self.counts[destination] = booking.order + 1
        self.open.setdefault(destination, []).append(booking)
        self.simulation.schedule(booking.time, self.on_booking, booking)
