"""
The launches of a mission as it is simulated: those planned, as they fly, and when
launches fly that are late, or that wait as launches stand down after a failure.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections import deque
from collections.abc import Sequence
from dataclasses import replace
from typing import TYPE_CHECKING, Any

from ..events import _TOLERANCE, Launch, _Manifest
from ..mission import Arrival
from ._bookings import Booking
from ._state import Part

if TYPE_CHECKING:
    from ._simulation import Simulation


class Launches(Part):
    """
    The launches of a mission: the production lines and launch slots of all of them, those
    that are late, and those planned.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(self, simulation: Simulation):
        super().__init__(simulation)
        # the production lines and the launches booked, after the plan's
        fails = self.draws.seed is not None
        late = fails and self.model.delays_production
        self.manifest = _Manifest.resume(
            self.deployment,
            self.history.production,
            self._production_delay if late else None,
        )
        self.batches: dict[Any, int] = {}
        # whether launches may fly later than booked (see `clear`), those whose
        # delay is drawn, the time until which launches stand down, that of the last
        # flown, and those that wait for these, of which the first flies at the
        # release, and the number of those that waited before
        self.holds = fails and self.model.holds_launches
        self.delayed: set[tuple] = set()
        self.grounded = self.flown = self.release = -math.inf
        self.waiting: deque[Booking | tuple[Launch, ...]] = deque()
        self.waited = 0
        # the positions whose first satellite is late, but is to fly
        self.awaited: set[tuple[int, int]] = set()
        # whether satellites operate from their launch, on the way to their places
        transfers = self.deployment.transfers
        self.observe = transfers is not None and transfers.observe

    # --- launches that are late

    def fails(self, *key: int) -> bool:
        """Draws whether a launch fails (by its key)."""
        return self.draws.launch_fails(self.model.launch, (1, *key))

    def _production_delay(self, kind: Any) -> float:
        """Draws how late the next batch of a type of satellite is produced."""
        order = self.batches.get(kind, 0)
        self.batches[kind] = order + 1
        line = list(self.deployment.development).index(kind)
        delay = self.model.production_delay_of(kind)
        return self.draws.delay(delay, (3, line, order))

    def clear(
        self, time: float, key: tuple, item: Booking | tuple[Launch, ...]
    ) -> bool:
        """
        Gets whether a launch due at a time flies then, or else has it fly later:
        after its delay, if any (drawn once, by its key), and then in its turn after
        those that wait already, if launches stand down after a failure, or if the
        launch before it flew less than the interval before.
        """
        if not self.holds:
            return True
        if key not in self.delayed:
            self.delayed.add(key)
            booked = isinstance(item, Booking)
            kind = item.kind if booked else item[0].kind
            delay = self.model.launch_delay_of(kind)
            later = time + self.draws.delay(delay, (2, *key))
            if later > time + _TOLERANCE:
                self.manifest.rebook(time, later)
                self._postpone(item, later)
                if booked:
                    fly = self.simulation.bookings.on_booking
                else:
                    fly = self._on_planned
                    self._reschedule(time, item, later)
                self.simulation.schedule(later, fly, item, rank=-1)
                return False
        ready = self._next_flight()
        if not self.waiting and ready <= time + _TOLERANCE:
            self.flown = time
            return True
        self.manifest.rebook(time, None)
        self._postpone(item, None)
        self.waiting.append(item)
        if len(self.waiting) == 1:
            self.release = max(time, ready)
            self.simulation.schedule(self.release, self._on_release, rank=-1)
        self._hold()
        self._reschedule_waiting(time)
        return False

    def _postpone(
        self, item: Booking | tuple[Launch, ...], later: float | None
    ) -> None:
        """A launch flies at a later time, or in its turn (`None`)."""
        if isinstance(item, Booking):
            if later is None:
                item.turn = self.waited + len(self.waiting)
            else:
                item.time = later
        elif later is None or later < self.end:
            self.awaited.update(
                place
                for launch in item
                if launch.purpose == "deployment"
                for place in launch.places
            )

    def _next_flight(self) -> float:
        """The earliest time at which a launch may fly after those flown."""
        interval = self.deployment.schedule.launch_interval
        return max(self.grounded, self.flown + interval)

    def _hold(self) -> None:
        """Launches are booked after those that wait, which fly before them."""
        interval = self.deployment.schedule.launch_interval
        self.manifest.grounded = (
            self.release + len(self.waiting) * interval
            if self.waiting
            else self.grounded
        )

    def _on_release(self, time: float) -> None:
        """The launch that waited the longest flies, and the next one after it."""
        flies = False
        while self.waiting and not flies:
            item = self.waiting.popleft()
            self.waited += 1
            if isinstance(item, Booking):
                flies = self.simulation.bookings.fly(time, item)
            else:
                flies = self._fly_planned(time, item)
        if flies:
            self.flown = time
            self.manifest.rebook(None, time)
        if self.waiting:
            self.release = self._next_flight()
            self.simulation.schedule(self.release, self._on_release, rank=-1)
        self._hold()
        self._reschedule_waiting(time)

    def _reschedule_waiting(self, time: float) -> None:
        """The launches that wait are to fly in turn from the release."""
        interval = self.deployment.schedule.launch_interval
        waiting = self.waiting if self.simulation.anticipates else ()
        for index, item in enumerate(waiting):
            if not isinstance(item, Booking):
                self._reschedule(time, item, self.release + index * interval)

    def _reschedule(
        self, time: float, launches: Sequence[Launch], flight: float
    ) -> None:
        """The planned replacements of a launch are to fly at another time."""
        for launch in launches:
            if launch.purpose == "replacement":
                for place, arrival in zip(launch.places, launch.arrivals):
                    key = (place, launch.generation)
                    self.simulation.expect_planned(
                        time, key, arrival + flight - launch.time
                    )

    def stand_down(self, time: float, key: tuple) -> None:
        """No launch flies for a time after one that failed (drawn by its key)."""
        if self.holds:
            years = self.draws.delay(self.model.stand_down_years, (4, *key))
            self.grounded = max(self.grounded, time + years)
            self._hold()

    # --- planned launches

    def plan(self, launches: Sequence[Launch], start: float = 0.0) -> None:
        """Plans launches (the records of a shared vehicle as one), whose production may
        start at a time."""
        vehicles: dict[Any, list[Launch]] = {}
        for index, launch in enumerate(launches):
            key = (launch.vehicle, index if launch.vehicle is None else None)
            vehicles.setdefault(key, []).append(launch)
        for items in vehicles.values():
            self.simulation.schedule(items[0].time, self._on_planned, tuple(items))
        # (also those due after the end, of a sustained constellation)
        upcoming, self.manifest.upcoming = self.manifest.upcoming, []
        for launch in [*launches, *upcoming] if self.simulation.anticipates else ():
            if launch.purpose == "replacement":
                for place, arrival in zip(launch.places, launch.arrivals):
                    self.simulation.replaced.setdefault(place, {})[
                        launch.generation
                    ] = arrival
        if self.simulation.stocks is not None:
            self.simulation.stocks.expect(launches, start)

    def _on_planned(self, time: float, launches: tuple[Launch, ...]) -> None:
        """A planned launch is due."""
        if not self._is_needed(launches):
            self.manifest.rebook(time, None)
            self._cancel(launches)
        elif self.clear(time, self._key(launches), launches):
            self._fly_planned(time, launches)

    def _key(self, launches: Sequence[Launch]) -> tuple:
        """The key of the draws of a planned launch: of its first satellite."""
        return 0, launches[0].plane, launches[0].first, launches[0].generation

    def _is_needed(self, launches: Sequence[Launch]) -> bool:
        """Whether a planned launch has a satellite with a place to go to, or a spare
        of a plane that is not retired."""
        return any(
            self.simulation.target(*place) is not None
            for l in launches
            for place in l.places
        )

    def _cancel(self, launches: Sequence[Launch]) -> None:
        """A planned launch to planes retired meanwhile does not fly."""
        self.history.unflown.extend(launches)

    def _fly_planned(self, time: float, launches: tuple[Launch, ...]) -> bool:
        """A planned launch flies (its records, if it is shared), unless none of its
        satellites has a place to go to."""
        if not self._is_needed(launches):
            self._cancel(launches)
            return False
        key = self._key(launches)
        late = time > launches[0].time
        if late:
            launches = tuple(
                replace(launch, time=time, late=time - launch.time)
                for launch in launches
            )
        if late or any(launch.plane in self.simulation.retired for launch in launches):
            launches = self._transfer(launches)
        failed = self.fails(*key)
        if failed:
            self.stand_down(time, key)
        for launch in launches:
            self._carry(time, replace(launch, failed=failed))
        if failed:  # (also of spares or replacements alone)
            self.simulation.stages.alert(time)
        return True

    def _carry(self, time: float, launch: Launch) -> None:
        """A planned launch carries satellites to their places."""
        # pylint: disable=too-many-branches
        self.history.launches.append(launch)
        built = self.deployment.planes[launch.plane].satellites
        replaces = launch.purpose != "deployment"
        spares: dict[float, int] = {}
        for index, (place, arrival) in enumerate(zip(launch.places, launch.arrivals)):
            self.awaited.discard(place)
            if place[1] >= built:
                # a spare in orbit of a deployment (planned replacements carry
                # none: spares in orbit do not age)
                spares[arrival] = spares.get(arrival, 0) + 1
                continue
            target = self.simulation.target(*place)
            if target is None:
                continue
            planned = (place, launch.generation) if replaces else None
            if planned is not None:
                self.simulation.expect_planned(
                    time, planned, None if launch.failed else arrival
                )
            else:
                self._redirect(place, arrival)
            if launch.failed:
                if not replaces:
                    self.simulation.fail(time, *target, "launch")
            elif arrival > time and self.observe and not replaces:
                if self.slots[target].up is not None:
                    # (not needed, as its planned replacement is there already)
                    self.simulation.spares.launch(time, arrival, target[0], 1)
                    continue
                # (operating on the way, in its transfer orbit)
                self.simulation.up(time, *target)
                self.simulation.drifting[target] = len(self.history.transfers)
                self.history.transfers.append(
                    Arrival(time, arrival, arrival, *target, launch.transfers[index])
                )
                self.simulation.spacing.watch(arrival, target[0])
            else:
                source = "replacement" if replaces else None
                self.simulation.send(time, arrival, *target, source, planned)
        if launch.plane in self.simulation.retired:
            return
        if not launch.failed:
            for arrival, count in spares.items():
                self.simulation.spares.launch(
                    time, arrival, launch.plane, count, ordered=True
                )
        elif spares and self.simulation.stocks is not None:
            self.simulation.stocks.lose(time, launch.plane, sum(spares.values()))

    def _redirect(self, place: tuple[int, int], arrival: float) -> None:
        """The first satellite of a position of a plane retired before its launch
        goes to those to which it would have moved."""
        following = self.history.moved_to.get(place)
        while place[0] in self.simulation.retired and following is not None:
            self.history.redirected.setdefault(following, arrival)
            place, following = following, self.history.moved_to.get(following)

    def _transfer(self, launches: Sequence[Launch]) -> tuple[Launch, ...]:
        """Plans the transfers of the satellites of a launch at its time (its
        records, if it is shared), if they have any, from the injection to their
        places, or of retired planes, those of the satellites moved from there (see
        `Simulation.target`)."""
        if not any(launch.transfers for launch in launches):
            return tuple(launches)
        places = [place for launch in launches for place in launch.places]
        targets = {place: self.simulation.target(*place) for place in places}
        flown = {place: to for place, to in targets.items() if to is not None}
        planned = self.deployment.planner.inject(
            flown.values(), launches[0].time - self.deployment.begin
        )
        transfers = dict(zip(flown, planned))
        return tuple(
            replace(
                launch,
                transfers=tuple(
                    transfers.get(place, transfer)
                    for place, transfer in zip(launch.places, launch.transfers)
                ),
            )
            for launch in launches
        )

    def finish(self) -> None:
        """Ends the mission: the planned launches that were to fly before did not."""
        late = [
            payload[0]
            for _, event, payload in self.simulation.events
            if event == self._on_planned
        ]
        for item in [*self.waiting, *late]:
            if not isinstance(item, Booking):
                self.history.unflown.extend(l for l in item if l.time < self.end)
