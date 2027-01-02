"""
The spares of a mission as it is simulated that are ordered by reorder points, or by a rule
(see `RestorationPolicy.resupply`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections import deque
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

from ..events import Launch
from ..ordering import OrderPolicy, OrderState, PlaneOrder, PlaneStock
from ..parking import Resupply
from ..resupply import JointResupply, fill_launch

if TYPE_CHECKING:
    from ..deployment import Deployment
    from ._simulation import Simulation


class Stocks:
    """
    The spares of a mission as it is simulated: in its planes and parking orbits,
    ordered, and needed. An inventory position is the spares on hand, less the
    failures (or orders) that wait for them, plus those ordered.

    Args:
        simulation (Simulation): The simulation of the mission, which produces, books, and
            launches what they order.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(self, simulation: Simulation):
        self.simulation = simulation
        deployment: Deployment = simulation.deployment
        resupply = deployment.policy.resupply
        self.joint = resupply if isinstance(resupply, JointResupply) else None
        self.begin, self.end = deployment.begin, simulation.end
        self.history = simulation.history
        self.policies = [
            deployment.policy.resupply_of(plane.kind) for plane in deployment.planes
        ]
        count = len(deployment.planes)
        # the positions of each plane that wait for a spare (and when they failed), the
        # spares ordered (or launched with the plane) that have not arrived, and the
        # orders that wait for a parking orbit in line with the plane
        self.waiting: list[deque[tuple[int, float]]] = [deque() for _ in range(count)]
        self.ordered = [0] * count
        # when those of an `OrderPolicy` are expected, the soonest first
        self.expected: list[list[float]] = [[] for _ in range(count)]
        self.reviewed: set[int] = set()
        self.deciding: set[int] = set()  # (those launched)
        # the satellites of each plane on the ground and since when, and when those in
        # production for it are ready, the soonest first: by the index of their stock,
        # which is the first plane of those that share it
        kinds = [plane.kind for plane in deployment.planes]
        self.stocks = [
            kinds.index(kind) if getattr(policy, "shared_ground", False) else plane
            for plane, (kind, policy) in enumerate(zip(kinds, self.policies))
        ]
        self.ground = [0] * count
        self.grounded = [self.begin] * count
        self.building: list[list[float]] = [[] for _ in range(count)]
        self.ready: set[int] = set()  # (planes that have not decided since any were)
        self.seeking = [0] * count
        # the spares on hand in each parking orbit, the orders of planes that wait for
        # them (by plane), and those that the parking orbit ordered from the ground; and
        # since when it has those on hand (`None` before its type is launched)
        self.parking = deployment.parking
        self.parked = [0] * len(self.parking)
        self.since: list[float | None] = [None] * len(self.parking)
        self.owed: list[deque[int]] = [deque() for _ in self.parking]
        self.coming = [0] * len(self.parking)

    # --- planes

    def start(self, time: float, parking: int) -> None:
        """A parking orbit orders its first spares, at the first launch of its type."""
        if self.since[parking] is not None:
            return
        self.since[parking] = time
        if self.joint is None:
            self.order_parking(time, parking)
        else:  # (with those of other types launched at the same time)
            self.simulation.schedule(time, self.order_parking, parking, rank=1)

    def expect(self, launches: Sequence[Launch], time: float = 0.0) -> None:
        """Planned launches, whose production may start at a time, carry the first spares
        of planes, and the first of a type starts its parking orbits."""
        for parking, item in enumerate(self.parking):
            times = [launch.time for launch in launches if launch.kind == item.kind]
            if times and self.since[parking] is None:
                self.simulation.schedule(min(times), self.start, parking)
        for launch in launches:
            built = self.simulation.deployment.planes[launch.plane].satellites
            spares = launch.first + launch.satellites - max(built, launch.first)
            if launch.purpose == "deployment" and spares > 0:
                self.ordered[launch.plane] += spares
                for arrival in launch.arrivals[-spares:]:
                    self._await(launch.plane, arrival, 1)
        for launch in launches:
            self.watch(launch.time, launch.plane, time)

    def watch(self, time: float, plane: int, start: float) -> None:
        """A plane that orders spares by a rule first decides at a time, if it does not
        already: once it is launched, or filled by satellites of other planes. Its first
        satellites on the ground are produced from the start of its production, after
        those launched (which are to be produced before), or those that it shares with
        others, from the start of the first of these."""
        policy = self.policies[plane]
        if plane not in self.reviewed and isinstance(policy, OrderPolicy):
            first = not any(self._shares(plane, other) for other in self.reviewed)
            self.reviewed.add(plane)
            if policy.ground_spares > 0 and first:
                count = policy.ground_spares
                ready = self.simulation.bookings.stock_spares(start, plane, count)
                self._build(plane, ready, count)
            self.simulation.schedule(time, self.review, plane, rank=1)

    def request(self, time: float, plane: int, position: int) -> bool:
        """The satellite of a position is known to have failed, which takes a spare
        of its plane, or waits for one: returns whether one is there or ordered."""
        self.waiting[plane].append(
            (position, self.simulation.failed_at(plane, position))
        )
        self.fill(time, plane)
        self.order(time, plane)
        # (those ordered go to the positions that wait in order, of which it is last)
        waiting = self.waiting[plane]
        waits = bool(waiting) and waiting[-1][0] == position
        return not waits or len(waiting) <= self.ordered[plane]

    def fill(self, time: float, plane: int) -> bool:
        """The spares of a plane take the places that wait for them: returns whether
        others are found to have failed, in place of which it is then to order."""
        self._forget(plane)
        waiting = self.waiting[plane]
        while waiting and self.simulation.spares.counts[plane] > 0:
            self.simulation.spares.use(time, plane, waiting.popleft()[0])
        # (those that failed are known as the plane needs them)
        return bool(waiting) and self.simulation.spares.discover(
            time, self.simulation.planes[plane]
        )

    def _forget(self, plane: int) -> None:
        """Positions that were restored otherwise, as by their planned replacement,
        no longer wait."""
        self.waiting[plane] = deque(
            (position, failed)
            for position, failed in self.waiting[plane]
            if self.simulation.failed_at(plane, position) == failed
        )

    def order(self, time: float, plane: int) -> None:
        """A plane orders spares while its inventory position is at its reorder
        point, unless they would be launched after the end of the mission."""
        if plane in self.simulation.retired:
            return
        policy = self.policies[plane]
        if isinstance(policy, OrderPolicy):
            if policy.review_years is None:
                self._decide(time, plane)
            return
        self._forget(plane)
        while (
            self.simulation.spares.count_known(plane)
            - len(self.waiting[plane])
            + self.ordered[plane]
            <= policy.reorder
        ):
            if not policy.parking_orbits:
                if (
                    self.simulation.bookings.order_spares(time, plane, policy.order)
                    is None
                ):
                    return
                self.ordered[plane] += policy.order
                continue
            self.ordered[plane] += policy.order
            if policy.reserve:
                self._reserve(time, plane)
            else:
                self.seeking[plane] += 1
                if self.seeking[plane] == 1:
                    self._seek(time, plane)

    def _await(self, plane: int, arrival: float, count: int) -> None:
        """Spares ordered for a plane are expected."""
        self.expected[plane] = sorted([*self.expected[plane], *[arrival] * count])

    def _shares(self, plane: int, other: int) -> bool:
        """Whether two planes have the same satellites on the ground."""
        return self.stocks[plane] == self.stocks[other]

    def _build(self, plane: int, ready: float, count: int) -> None:
        """Satellites are in production for the ground."""
        stock = self.stocks[plane]
        self.building[stock] = sorted([*self.building[stock], *[ready] * count])
        self.simulation.schedule(ready, self.stock, stock)

    def _stock(self, time: float, stock: int, change: int) -> None:
        """Changes the satellites of a stock on the ground."""
        if self.ground[stock] > 0 and time > self.grounded[stock]:
            self.history.stored.append((self.grounded[stock], time, self.ground[stock]))
        self.ground[stock] += change
        self.grounded[stock] = time

    def _collect(self, time: float, stock: int) -> None:
        """The satellites in production that are ready are on the ground."""
        building = self.building[stock]
        count = sum(ready <= time for ready in building)
        if count > 0:
            del building[:count]
            self._stock(time, stock, count)
            self.ready.update(k for k, item in enumerate(self.stocks) if item == stock)

    def stock(self, time: float, stock: int) -> None:
        """Satellites bought for a stock are ready, for which its planes decide again,
        unless they do at reviews, or did at the same time."""
        retired = self.simulation.retired
        planes = [
            plane
            for plane, item in enumerate(self.stocks)
            if item == stock and plane not in retired
        ]
        if not planes:
            return
        self._collect(time, stock)
        # (which the decision of another plane may have done, see `_state`)
        for plane in planes:
            if plane in self.ready and plane in self.deciding:
                if self.policies[plane].review_years is None:
                    self._decide(time, plane)

    def review(self, time: float, plane: int) -> None:
        """A plane that orders spares by a rule decides as it is launched (or filled),
        and then at each review, if it has any."""
        if plane in self.simulation.retired:
            return
        due = self.simulation.next_due(time)
        if due is not None:
            # (at the same time but for rounding, such as the arrival of an order)
            self.simulation.schedule(due, self.review, plane, rank=1)
            return
        self.deciding.add(plane)
        self._decide(time, plane)
        years = self.policies[plane].review_years
        if years is not None:
            self.simulation.schedule(time + years, self.review, plane, rank=1)

    def _state(self, time: float, plane: int) -> OrderState:
        """What the rule of a plane knows."""
        deployment = self.simulation.deployment
        for other in range(len(deployment.planes)):
            self._forget(other)
            self._collect(time, other)
        stock = self.stocks[plane]
        sharing = getattr(self.policies[plane], "shared_ground", False)
        others = self.reviewed - self.simulation.retired
        return OrderState(
            time=time - self.begin,
            remaining=self.end - time,
            plane=plane,
            satellites=deployment.planes[plane].satellites,
            missing=len(self.waiting[plane]),
            spares=self.simulation.spares.count_known(plane),
            ordered=self._times(time, self.expected[plane]),
            ages=self.simulation.get_ages(time, plane),
            planes=tuple(
                PlaneStock(
                    item.satellites - len(self.waiting[other]),
                    self.simulation.spares.count_known(other),
                    self.ordered[other],
                    self.ground[self.stocks[other]]
                    + len(self.building[self.stocks[other]]),
                    sharing and other in others and self._shares(plane, other),
                    self._times(time, self.expected[other]),
                )
                for other, item in enumerate(deployment.planes)
            ),
            ground=self.ground[stock],
            building=self._times(time, self.building[stock]),
        )

    @staticmethod
    def _times(time: float, later: Sequence[float]) -> tuple[float, ...]:
        """The time left until each of some later ones."""
        return tuple(max(when - time, 0.0) for when in later)

    def _decide(self, time: float, plane: int) -> None:
        """A plane orders as many spares as its rule decides."""
        policy = self.policies[plane]
        state = self._state(time, plane)
        self.ready.discard(plane)
        count = policy.decide(state)
        capacity = self.simulation.launches.manifest.capacity(plane)
        if isinstance(count, PlaneOrder):
            self._launch(time, plane, count.launch, capacity)
            if count.buy > 0:
                ready = self.simulation.bookings.build_spares(
                    time, plane, count.buy, policy.launch_years
                )
                if ready is not None:
                    self._build(plane, ready, count.buy)
            return
        while count > 0:
            size = int(min(count, capacity))
            arrival = self.simulation.bookings.order_spares(time, plane, size)
            if arrival is None:
                return
            self.ordered[plane] += size
            self._await(plane, arrival, size)
            count -= size

    def _launch(self, time: float, plane: int, count: int, capacity: float) -> None:
        """A plane launches satellites from the ground, in as few launches as have room
        for them, unless they would arrive after the end of the mission."""
        while count > 0:
            size = int(min(count, capacity))
            arrival = self.simulation.bookings.launch_spares(
                time + self.policies[plane].launch_years, plane, size
            )
            if arrival is None:
                return
            self._stock(time, self.stocks[plane], -size)
            self.ordered[plane] += size
            self._await(plane, arrival, size)
            count -= size

    def arrive(self, time: float, plane: int, spares: Sequence[Any]) -> None:
        """Spares ordered arrive in a plane, unless it is retired meanwhile: new ones,
        or those given (see `Spares.store`)."""
        count = len(spares)
        self.ordered[plane] -= count
        del self.expected[plane][:count]
        if plane in self.simulation.retired:
            return
        self.simulation.spares.store(time, plane, spares)

    def miss(self, plane: int, arrival: float) -> None:
        """A spare ordered, which was to arrive at a time, is known to have failed on the
        way."""
        self.ordered[plane] -= 1
        expected = self.expected[plane]
        if expected:
            expected.remove(min(expected, key=lambda when: abs(when - arrival)))

    def lose(self, time: float, plane: int, count: int) -> None:
        """The launch of spares to a plane fails, which orders others once it is
        known (and expects them until then)."""
        policy = self.policies[plane]
        if isinstance(policy, OrderPolicy) and policy.review_years is not None:
            # (known to a review at the same time, which orders others)
            known = time + self.simulation.policy.detection_years
            self.simulation.schedule(known, self.replace, plane, count)
            return
        self._later(time, self.replace, plane, count)

    def replace(self, time: float, plane: int, count: int) -> None:
        """The spares of a plane are known to be lost in their launch."""
        self.ordered[plane] -= count
        del self.expected[plane][:count]
        self.order(time, plane)

    def _later(self, time: float, action: Callable[..., None], *payload: Any) -> None:
        """Schedules an action once a failure is known."""
        known = time + max(self.simulation.policy.detection_years, 1e-6)
        self.simulation.schedule(known, action, *payload)

    # --- parking orbits

    def _wait(self, time: float, plane: int, parking: int, again: bool = False):
        """The time for a parking orbit to drift to a plane."""
        return self.parking[parking].wait(plane, time - self.begin, again)

    def _of(self, plane: int) -> list[int]:
        """The parking orbits of a plane."""
        kind = self.simulation.deployment.planes[plane].kind
        return [k for k, item in enumerate(self.parking) if item.kind == kind]

    def _can_fill(self, time: float, parking: int) -> bool:
        """Whether a parking orbit has the spares of an order of a plane. If not, those
        that failed are known, as it needs them."""
        if self.parked[parking] >= self.parking[parking].policy.order:
            return True
        self.simulation.spares.discover(time, self.simulation.parking[parking])
        return False

    def _reserve(self, time: float, plane: int) -> None:
        """An order of a plane reserves spares of the parking orbit with any that
        first drifts to it, or waits for those of the first."""
        orbits = sorted(self._of(plane), key=lambda k: self._wait(time, plane, k))
        parking = next((k for k in orbits if self._can_fill(time, k)), None)
        if parking is None:
            parking = orbits[0]
            self.owed[parking].append(plane)
        else:
            self._send(time, parking, plane, self._wait(time, plane, parking))
        self.order_parking(time, parking)

    def _seek(self, time: float, plane: int, after: int | None = None) -> None:
        """The orders of a plane wait for the next parking orbit in line with it."""
        waits = {k: self._wait(time, plane, k, k == after) for k in self._of(plane)}
        parking = min(waits, key=waits.__getitem__)
        self.simulation.schedule(time + waits[parking], self.align, plane, parking)

    def align(self, time: float, plane: int, parking: int) -> None:
        """A parking orbit in line with a plane sends the spares that it has."""
        if plane in self.simulation.retired:
            return
        while self.seeking[plane] > 0 and self._can_fill(time, parking):
            self.seeking[plane] -= 1
            self._send(time, parking, plane, 0.0)
        if self.seeking[plane] > 0:
            self._seek(time, plane, parking)
        self.order_parking(time, parking)

    def _send(self, time: float, parking: int, plane: int, wait: float) -> None:
        """A parking orbit sends an order to a plane, after its drift to it."""
        arrival = time + wait + self.parking[parking].flights[plane]
        count = self.policies[plane].order
        self.keep(time, parking, -count)
        self.history.resupplies.append(Resupply(time, arrival, parking, plane, count))
        self.simulation.spares.send_parked(time, arrival, parking, plane, count)

    def _position(self, parking: int) -> int:
        """The inventory position of a parking orbit: the orders of planes that its
        spares fill, with those not yet known to have failed."""
        held = self.parked[parking] + self.simulation.spares.count_unknown(
            self.simulation.parking[parking]
        )
        orders = held // self.parking[parking].policy.order
        return orders - len(self.owed[parking]) + self.coming[parking]

    def order_parking(self, time: float, parking: int) -> None:
        """A parking orbit orders spares from the ground while its inventory position is
        at its reorder point, unless they would be launched after the end, or those of
        every type if they share launches."""
        if self.joint is not None:
            self._order_joint(time, parking)
            return
        item = self.parking[parking]
        policy = item.policy
        while self._position(parking) <= policy.parking_reorder:
            arrival = self.simulation.bookings.order_spares(
                time, item.plane, policy.launch_size, parking
            )
            if arrival is None:
                return
            self.coming[parking] += policy.parking_order

    def _order_joint(self, time: float, last: int) -> None:
        """A parking orbit orders launches of what it lacks of the types launched so far,
        while it fills enough of one, after an order of a type."""
        kinds = [
            parking
            for parking, item in enumerate(self.parking)
            if item.orbit == self.parking[last].orbit
            and self.since[parking] is not None
        ]
        items = [self.parking[parking] for parking in kinds]
        slots = [self.joint.slots_of(item.kind) for item in items]
        levels = [self.joint.level_of(item.kind) for item in items]
        while True:
            # (with more than its level if orders of planes retired since did not take it)
            orders = fill_launch(
                [max(level - self._position(k), 0) for level, k in zip(levels, kinds)],
                slots,
                self.joint.policy.launch_slots,
                self.joint.launch_capacity,
                kinds.index(last),
            )
            loads = {
                parking: count * item.policy.order
                for parking, item, count in zip(kinds, items, orders)
                if count > 0
            }
            if not loads or not self.simulation.bookings.order_joint(time, loads):
                return
            for parking, count in loads.items():
                self.coming[parking] += count // self.parking[parking].policy.order

    def arrive_parking(self, time: float, loads: dict[int, int], failed: bool) -> None:
        """A launch of spares reaches a parking orbit (each type with a stock of its own
        there), or fails."""
        if failed:
            self._later(time, self.replace_parking, loads)
            return
        for parking, count in loads.items():
            self._receive(time, parking, count)

    def _receive(self, time: float, parking: int, count: int) -> None:
        """Spares reach a parking orbit, which sends them to the planes that wait."""
        policy = self.parking[parking].policy
        self.coming[parking] -= count // policy.order
        self.keep(time, parking, count)
        self.simulation.spares.store_parked(time, parking, count)
        owed = self.owed[parking]
        while owed and self.parked[parking] >= policy.order:
            plane = owed.popleft()
            if plane not in self.simulation.retired:
                self._send(time, parking, plane, self._wait(time, plane, parking))

    def replace_parking(self, time: float, loads: dict[int, int]) -> None:
        """The orders of a parking orbit are known to be lost in their launch."""
        for parking, count in loads.items():
            self.coming[parking] -= count // self.parking[parking].policy.order
        for parking in loads:
            self.order_parking(time, parking)

    def keep(self, time: float, parking: int, change: int) -> None:
        """Changes the spares on hand in a parking orbit."""
        since, held = self.since[parking], self.parked[parking]
        if since is not None and time > since:
            self.history.stocks.append((since, time, parking, held))
            if held > 0:
                self.history.parked.append((since, time, held))
        self.parked[parking] += change
        self.since[parking] = time

    def finish(self) -> None:
        """Ends the mission."""
        for stock in range(len(self.ground)):
            self._stock(self.end, stock, 0)
        for parking in range(len(self.parking)):
            self.keep(self.end, parking, 0)
