"""
The simulation of the spares of a constellation: the failures, orders, and drifts of each
plane and parking orbit, for the simulation of policies of one constellation (see
`simulate_spares`) or of several (see `simulate_joint_spares`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import heapq
import math
from collections import deque
from collections.abc import Sequence

import numpy as np

from ..delays import Delay
from ..resupply import SparesPolicy
from ..servicing import ServicingPolicy
from .chain import SparesCost, SparesMetrics, SupplyChain, get_parking_transfers


class SparesSimulation:  # pylint: disable=too-many-instance-attributes
    """A simulation of the spares of a constellation (see `simulate_spares`)."""

    def __init__(
        self,
        chain: SupplyChain,
        policy: SparesPolicy,
        costs: SparesCost,
        rng: np.random.Generator,
        start: float,
        servicing: ServicingPolicy | None = None,
    ):
        self.chain, self.policy, self.costs, self.rng = chain, policy, costs, rng
        self.start = start
        self.events: list[tuple[float, int, str, int, float]] = []
        self.sequence = 0
        self.time = 0.0
        # the planes: spares on hand, failures waiting, spares ordered
        size = chain.planes
        position = policy.reorder + rng.integers(1, policy.order + 1, size)
        self.on_hand: list[int] = np.maximum(position, 0).tolist()
        self.waiting: list[int] = np.maximum(-position, 0).tolist()
        self.ordered = [0] * size
        self.plane_angles = 2 * math.pi * np.arange(size) / size
        # the parking orbits: spares on hand, orders of the planes waiting, orders
        count = policy.parking_orbits
        self.transfers = get_parking_transfers(chain, policy) if count else None
        position = policy.parking_reorder + rng.integers(
            1, policy.parking_order + 1, count
        )
        self.parked: list[int] = (policy.order * position).tolist()
        self.parking_waiting: list[deque[tuple[int, float]]] = [
            deque() for _ in range(count)
        ]
        self.parking_ordered = [0] * count
        # the orders of each plane that wait for a parking orbit in line with it, and
        # whether one was before (if the parking orbits do not reserve spares)
        self.seeking: list[deque[tuple[float, bool]]] = [deque() for _ in range(size)]
        # the planes of the orders sent from parking orbits, and their spares (by event)
        self.sent: dict[int, list[int]] = {}
        self.drifting = 0  # (those spares)
        self.parking_angles = 2 * math.pi * np.arange(count) / count + rng.uniform(
            0, 2 * math.pi
        )
        # (the mass of each satellite launched)
        self.mass = chain.dry_mass + (self.transfers.propellant if count else 0.0)
        # the tallies (from the start)
        self.plane_area = self.parking_area = self.drifting_area = 0.0
        self.waiting_area = self.empty_area = 0.0
        self.failures = self.filled = self.spare_failures = 0
        self.requests = self.parking_filled = 0
        self.lead_times: list[float] = []
        self.launched = self.transferred = 0
        self.launch_cost = 0.0
        # the times that each satellite was repaired, of those that operate and of the
        # spares of each plane, and those that are being repaired
        self.servicing = servicing
        self.operating = [[0] * (chain.satellites_per_plane - n) for n in self.waiting]
        self.spares = [deque([0] * n) for n in self.on_hand]
        self.repairing = self.repaired = 0
        self.repairing_area = 0.0

    def schedule(self, time: float, kind: str, index: int, ordered: float = 0.0) -> int:
        """Schedules an event, returning its number."""
        self.sequence += 1
        heapq.heappush(self.events, (time, self.sequence, kind, index, ordered))
        return self.sequence

    def advance(self, time: float) -> None:
        """Advances the time, accumulating the stocks from the start."""
        elapsed = time - max(self.time, self.start)
        if elapsed > 0:
            self.plane_area += sum(self.on_hand) * elapsed
            self.parking_area += sum(self.parked) * elapsed
            self.drifting_area += self.drifting * elapsed
            self.waiting_area += sum(self.waiting) * elapsed
            order = self.policy.order
            self.empty_area += sum(held < order for held in self.parked) * elapsed
            self.repairing_area += self.repairing * elapsed
        self.time = time

    def count_units(self, parking: int) -> int:
        """Counts the orders of the planes that a parking orbit can fill."""
        return self.parked[parking] // self.policy.order

    @property
    def counting(self) -> bool:
        """bool: Whether the tallies count."""
        return self.time >= self.start

    def launch(self) -> float:
        """Launches spares from the ground: gets their arrival."""
        chain, size = self.chain, self.policy.launch_size
        if self.counting:
            self.launched += size
            self.launch_cost += self.costs.price_launch(size, self.mass)
        wait = self.rng.exponential(chain.launch_wait_years)
        return self.time + chain.procurement_years + wait

    def get_drifts(self, plane: int) -> np.ndarray:
        """Gets the times for the parking orbits to drift to a plane."""
        drift = self.transfers.drift
        relative = self.parking_angles - self.plane_angles[plane] + drift * self.time
        return np.mod(-np.sign(drift) * relative, 2 * math.pi) / abs(drift)

    def transfer(
        self, plane: int, parking: int, ordered: float, drift: float | None = None
    ) -> None:
        """Transfers an order of a plane from a parking orbit, after its drift."""
        self.parked[parking] -= self.policy.order
        self.drifting += self.policy.order
        if self.counting:
            self.transferred += self.policy.order
        if drift is None:
            drift = self.get_drifts(plane)[parking]
        number = self.schedule(
            self.time + drift + self.transfers.flight, "plane", plane, ordered
        )
        self.sent[number] = [plane, self.policy.order]

    def order_plane(self, plane: int) -> None:
        """Orders spares for a plane while its position is at its reorder point."""
        policy = self.policy
        while (
            self.on_hand[plane] - self.waiting[plane] + self.ordered[plane]
            <= policy.reorder
        ):
            self.ordered[plane] += policy.order
            if not policy.parking_orbits:
                self.schedule(self.launch(), "plane", plane, self.time)
                continue
            if not policy.reserve:
                self.seeking[plane].append((self.time, False))
                if len(self.seeking[plane]) == 1:
                    self.seek(plane)
                continue
            drifts = self.get_drifts(plane)
            first = int(np.argmin(drifts))
            stocked = np.flatnonzero(np.array(self.parked) >= policy.order)
            if self.counting:
                self.requests += 1
                self.parking_filled += self.count_units(first) > 0
            if stocked.size:
                parking = int(stocked[np.argmin(drifts[stocked])])
                self.transfer(plane, parking, self.time, drifts[parking])
            else:
                parking = first
                self.parking_waiting[parking].append((plane, self.time))
            self.order_parking(parking)

    def seek(self, plane: int, after: int | None = None) -> None:
        """Waits for the next parking orbit in line with a plane, after another."""
        drifts = self.get_drifts(plane)
        if after is not None:
            drifts[after] = self.transfers.cycle
        parking = int(np.argmin(drifts))
        self.schedule(self.time + drifts[parking], "align", plane, float(parking))

    def align(self, plane: int, parking: int) -> None:
        """A parking orbit in line with a plane sends it the spares that it has, and
        the other orders of the plane wait for the next."""
        waiting = self.seeking[plane]
        if self.counting:
            first = [k for k, (_, seen) in enumerate(waiting) if not seen]
            self.requests += len(first)
            units = self.count_units(parking)
            self.parking_filled += sum(k < units for k in first)
        while waiting and self.count_units(parking) > 0:
            self.transfer(plane, parking, waiting.popleft()[0], 0.0)
        self.seeking[plane] = deque((ordered, True) for ordered, _ in waiting)
        if waiting:
            self.seek(plane, parking)
        self.order_parking(parking)

    def order_parking(self, parking: int) -> None:
        """Orders spares for a parking orbit while its position is at its reorder point."""
        policy = self.policy
        while (
            self.count_units(parking)
            - len(self.parking_waiting[parking])
            + self.parking_ordered[parking]
            <= policy.parking_reorder
        ):
            self.parking_ordered[parking] += policy.parking_order
            self.schedule(self.launch(), "parking", parking, policy.parking_order)

    def fail(self) -> None:
        """Fails a satellite of a random plane, unless none of it operates."""
        plane = int(self.rng.integers(self.chain.planes))
        if self.waiting[plane] >= self.chain.satellites_per_plane:
            return
        if self.counting:
            self.failures += 1
            self.filled += self.on_hand[plane] > 0
        if self.servicing is not None:
            self.repair(plane)
        if self.on_hand[plane] > 0:
            self.on_hand[plane] -= 1
        else:
            self.waiting[plane] += 1
        self.order_plane(plane)

    def fail_spare(self) -> None:
        """Fails a random spare in orbit, in place of which others are ordered."""
        self.spare_failures += self.counting
        index = int(self.rng.integers(self.in_orbit))
        if index < sum(self.on_hand):
            plane = int(np.searchsorted(np.cumsum(self.on_hand), index, "right"))
            self.on_hand[plane] -= 1
            if self.servicing is not None:
                spares = self.spares[plane]
                del spares[int(self.rng.integers(len(spares)))]
            self.order_plane(plane)
            return
        index -= sum(self.on_hand)
        if index < sum(self.parked):
            parking = int(np.searchsorted(np.cumsum(self.parked), index, "right"))
            self.parked[parking] -= 1
            self.order_parking(parking)
            return
        # (on the way to a plane, before its transfer)
        orders = list(self.sent.values())
        index -= sum(self.parked)
        order = orders[
            int(np.searchsorted(np.cumsum([n for _, n in orders]), index, "right"))
        ]
        order[1] -= 1
        self.drifting -= 1
        self.ordered[order[0]] -= 1
        self.transferred -= self.counting
        self.order_plane(order[0])

    @property
    def in_orbit(self) -> int:
        """int: The spares in orbit."""
        return sum(self.on_hand) + sum(self.parked) + self.drifting

    def draw(self, value: float | Delay) -> float:
        """Draws a time of the servicing of a satellite."""
        if isinstance(value, Delay):
            return value.from_uniform(self.rng.random())
        return float(value)

    def repair(self, plane: int) -> None:
        """A satellite of a plane that fails is repaired, if it can be, and a spare, if
        any, operates in its place."""
        operating, servicing = self.operating[plane], self.servicing
        times = operating.pop(int(self.rng.integers(len(operating))))
        most = servicing.max_services
        if self.rng.random() < servicing.repairable and (most is None or times < most):
            self.repairing += 1
            years = self.draw(servicing.travel_years) + self.draw(
                servicing.service_years
            )
            self.schedule(self.time + years, "repaired", plane, times + 1)
        if self.spares[plane]:
            operating.append(self.spares[plane].popleft())

    def supply(self, plane: int, times: Sequence[int]) -> None:
        """Receives spares of a plane, by the times that each was repaired, which
        replace its failures waiting."""
        replaced = min(self.waiting[plane], len(times))
        self.waiting[plane] -= replaced
        self.on_hand[plane] += len(times) - replaced
        if self.servicing is not None:
            self.operating[plane].extend(times[:replaced])
            self.spares[plane].extend(times[replaced:])

    def arrive_repaired(self, plane: int, times: int) -> None:
        """A satellite of a plane is repaired, which is then a spare."""
        self.repairing -= 1
        self.repaired += self.counting
        self.supply(plane, [times])

    def arrive_plane(self, plane: int, ordered: float, number: int) -> None:
        """Receives an order of a plane (by its event), which replaces its failures
        waiting."""
        if self.counting:
            self.lead_times.append(self.time - ordered)
        count = self.policy.order
        if self.policy.parking_orbits:
            _, count = self.sent.pop(number)
            self.drifting -= count
        self.ordered[plane] -= count
        self.supply(plane, [0] * count)

    def arrive_parking(self, parking: int, orders: int) -> None:
        """Receives a launch to a parking orbit (of a number of orders of the planes),
        which fills the orders waiting."""
        self.parking_ordered[parking] -= orders
        self.parked[parking] += orders * self.policy.order
        waiting = self.parking_waiting[parking]
        while waiting and self.count_units(parking) > 0:
            plane, ordered = waiting.popleft()
            self.transfer(plane, parking, ordered)

    def run(self, end: float) -> SparesMetrics:
        """Runs the simulation to an end, and gets the metrics from the start."""
        self.begin()
        while True:
            aging = self.chain.spare_failure_rate * self.in_orbit
            if aging > 0:
                # (drawn again after every event, as the failures have no memory)
                failed = self.time + self.rng.exponential(1 / aging)
                if failed < min(self.events[0][0], end):
                    self.advance(failed)
                    self.fail_spare()
                    continue
            if self.events[0][0] >= end:
                break
            self.step()
        self.advance(end)
        return self.measure(end - self.start)

    def begin(self) -> None:
        """Schedules the first failure of a satellite."""
        self.schedule(self.rng.exponential(1 / self.chain.failures), "failure", 0)

    def step(self) -> None:
        """Advances to the next event."""
        time, number, kind, index, value = heapq.heappop(self.events)
        self.advance(time)
        if kind == "failure":
            self.fail()
            wait = self.rng.exponential(1 / self.chain.failures)
            self.schedule(time + wait, "failure", 0)
        elif kind == "plane":
            self.arrive_plane(index, value, number)
        elif kind == "align":
            self.align(index, int(value))
        elif kind == "repaired":
            self.arrive_repaired(index, int(value))
        else:
            self.arrive_parking(index, int(value))

    def measure(self, years: float) -> SparesMetrics:
        """Gets the metrics of the tallies over a duration (years)."""
        chain, costs = self.chain, self.costs
        count = self.policy.parking_orbits
        plane_fill = self.filled / self.failures if self.failures else math.nan
        if not count:
            parking_fill = 1.0
        elif self.requests:
            parking_fill = self.parking_filled / self.requests
        else:
            parking_fill = math.nan
        propellant = self.transfers.propellant if count else 0.0
        held = self.plane_area + self.parking_area + self.repairing_area
        if costs.hold_drifting:
            held += self.drifting_area
        shortage = self.waiting_area / years / chain.planes
        return SparesMetrics(
            plane_stock=self.plane_area / years / chain.planes,
            parking_stock=self.parking_area / years / count if count else 0.0,
            drifting_stock=self.drifting_area / years,
            plane_fill_rate=plane_fill,
            parking_fill_rate=parking_fill,
            total_fill_rate=plane_fill**chain.planes * parking_fill**count,
            lead_time=float(np.mean(self.lead_times)) if self.lead_times else math.nan,
            plane_shortage=shortage,
            availability=1 - shortage / chain.satellites_per_plane,
            parking_outage=self.empty_area / years / count if count else 0.0,
            manufacturing=costs.satellite * self.launched / years,
            holding=costs.holding * held / years,
            launch=self.launch_cost / years,
            maneuvering=costs.maneuvering * propellant * self.transferred / years,
            repairing_stock=self.repairing_area / years / chain.planes,
            repairs=self.repaired / years,
            repairing=costs.repair * self.repaired / years,
            spare_failures=self.spare_failures / years,
        )


def get_warmup(
    chain: SupplyChain, policy: SparesPolicy, years: float, repair_years: float = 0.0
) -> float:
    """
    Gets the default warm-up of a simulation: twice the time for its stocks
    to settle from their start, with no orders outstanding and no satellites in
    repair (the mean lead time of a launch, and with parking orbits a full drift
    cycle and a transfer, and the mean time of a repair, if any), at most the years of
    each run.
    """
    lead = chain.procurement_years + chain.launch_wait_years + repair_years
    if policy.parking_orbits:
        transfers = get_parking_transfers(chain, policy)
        lead += transfers.cycle + transfers.flight
    return min(2 * lead, years)
