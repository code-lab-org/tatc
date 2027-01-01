"""
Spares of several constellations (or types of satellite) that share launches and parking
orbits, by the joint replenishment policy of Kim, Sung, Hwang, and Ahn (2025, "Joint
Replenishment Strategy for Multiple Satellite Constellations with Shared Launch
Opportunities"). Each plane orders spares from the parking orbits as if its constellation
were alone (see `SparesPolicy`), but the parking orbits hold the spares of all of them, and
order launches with what each constellation lacks once it fills enough of a launch.

`evaluate_joint_spares` evaluates a policy in steady state by a Markov chain of what waits
for the next launch, and `simulate_joint_spares` by a simulation of the failures, orders,
and drifts of each plane and parking orbit. Compare them with `evaluate_spares` of each
constellation, to see what sharing launches saves.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, fields, replace
from typing import Any, NamedTuple

import numpy as np
import pandas as pd
from scipy.special import gammaln

from ..nodes import Infeasible
from .cost import LaunchCost
from .resupply import SparesPolicy
from .spares import (
    SparesCost,
    SparesMetrics,
    SupplyChain,
    _get_ground_times,
    _get_metrics,
    _get_parking_times,
    _get_plane_stocks,
    _get_warmup,
    _MeanStocks,
    _Simulation,
    get_parking_transfers,
)

_INCLINATION_TOLERANCE = 0.01
"""float: The most by which the inclinations of constellations that share parking orbits
may differ (degrees)."""
_LOWEST = "availability", "plane_fill_rate", "parking_fill_rate"
"""tuple[str]: The metrics whose total is the lowest of the constellations."""


def _to_counts(name: str, values: Sequence[Any]) -> tuple[int, ...]:
    """Gets whole numbers from values, one for each constellation."""
    if any(value != int(value) for value in values):
        raise ValueError(f"{name} must be whole numbers")
    return tuple(int(value) for value in values)


def _get_lowest(values: Sequence[float]) -> float:
    """Gets the lowest of values, without those that are not known (NaN), if any is."""
    return min((value for value in values if not math.isnan(value)), default=math.nan)


@dataclass(frozen=True)
class JointSupplyChain:
    """
    Constellations whose spares share launches and parking orbits. They have planes of one
    inclination, which parking orbits need to be in line with each in turn, but may differ
    in all else. Several types of satellite in the same planes are also as many
    constellations.

    The launches of the constellations (`SupplyChain.procurement_years`,
    `SupplyChain.launch_wait_years`, and `SupplyChain.launch_capacity`) are not used, but
    the shared ones, which may be of another launcher.

    Args:
        chains (Sequence[SupplyChain]): Each constellation.
        procurement_years (float): The time to procure the spares of a shared launch
            (years).
        launch_wait_years (float): The mean time to wait for a shared launch after its
            procurement (years).
        launch_capacity (int): The slots of a shared launch.
        sizes (Sequence[int] | None): The slots that a satellite of each constellation
            takes, or `None` for 1 each.
    """

    chains: Sequence[SupplyChain]
    procurement_years: float
    launch_wait_years: float
    launch_capacity: int
    sizes: Sequence[int] | None = None

    def __post_init__(self):
        chains = tuple(self.chains)
        sizes = (1,) * len(chains) if self.sizes is None else tuple(self.sizes)
        if not chains:
            raise ValueError("give at least one constellation")
        if len(sizes) != len(chains):
            raise ValueError("give the size of the satellites of each constellation")
        object.__setattr__(self, "chains", chains)
        object.__setattr__(self, "sizes", _to_counts("sizes", sizes))
        object.__setattr__(
            self,
            "launch_capacity",
            _to_counts("launch_capacity", [self.launch_capacity])[0],
        )
        if min(self.sizes) < 1 or self.launch_capacity < 1:
            raise ValueError("the sizes and the launch capacity must be at least 1")
        if self.procurement_years < 0 or self.launch_wait_years < 0:
            raise ValueError("the lead times must not be negative")
        inclinations = [chain.inclination for chain in chains]
        if max(inclinations) - min(inclinations) > _INCLINATION_TOLERANCE:
            raise ValueError(
                "constellations that share parking orbits need planes of one inclination"
            )

    def get_chain(self, index: int) -> SupplyChain:
        """
        Gets a constellation with the lead times of the shared launches.

        Args:
            index (int): Its index.

        Returns:
            SupplyChain: the constellation
        """
        return replace(
            self.chains[index],
            procurement_years=self.procurement_years,
            launch_wait_years=self.launch_wait_years,
        )


@dataclass(frozen=True)
class JointSparesPolicy:
    """
    The policy of the spares of constellations that share launches and parking orbits. Each
    plane of a constellation orders `orders` spares once its inventory position falls to
    `reorders`, from the parking orbit with spares of its constellation that first drifts
    to it, as with a `SparesPolicy`. Each parking orbit holds spares of every
    constellation, up to `parking_levels` orders of its planes. It lacks those that the
    planes have ordered since, and once all that it lacks takes `launch_slots` of a launch
    or more, a launch replaces all of it, unless the last order no longer fits, which then
    waits for the next launch: a (U, S) policy.

    With one constellation, it is a `SparesPolicy` with launches of as many orders as
    reach `launch_slots`.

    Args:
        orders (Sequence[int]): The order quantity of each plane of each constellation
            (satellites).
        reorders (Sequence[int]): The reorder point of each plane of each constellation
            (satellites).
        parking_levels (Sequence[int]): The most spares of each constellation in each
            parking orbit, with those ordered (in orders of its planes).
        launch_slots (int): The slots of a launch that are ordered at least, but for the
            last order if it does not fit. The parking levels of all constellations take
            as many at least, as a launch is otherwise ordered only once orders wait for
            spares, if ever.
        parking_altitude (float): The altitude of the parking orbits (meters), at the
            inclination of the planes.
        parking_orbits (int): The parking orbits, equally spaced in right ascension.
        flight_years (Sequence[float | None] | None): The time for spares of each
            constellation to rise from a parking orbit to a plane in line with it, such as
            by low thrust, or `None` for that of a Hohmann transfer.
    """

    orders: Sequence[int]
    reorders: Sequence[int]
    parking_levels: Sequence[int]
    launch_slots: int
    parking_altitude: float
    parking_orbits: int = 1
    flight_years: Sequence[float | None] | None = None

    def __post_init__(self):
        for name in ("orders", "reorders", "parking_levels"):
            object.__setattr__(self, name, _to_counts(name, getattr(self, name)))
        for name in ("launch_slots", "parking_orbits"):
            object.__setattr__(self, name, _to_counts(name, [getattr(self, name)])[0])
        flights = self.flight_years
        flights = (None,) * len(self.orders) if flights is None else tuple(flights)
        object.__setattr__(self, "flight_years", flights)
        count = len(self.orders)
        if not count == len(self.reorders) == len(self.parking_levels) == len(flights):
            raise ValueError("give the policy of each constellation")
        if min(self.parking_levels, default=1) < 1:
            raise ValueError("the parking levels must be at least 1")
        if self.launch_slots < 1 or self.parking_orbits < 1:
            raise ValueError("the launch slots and parking orbits must be at least 1")
        self.get_policies()  # (which checks the others)

    def get_policies(self) -> list[SparesPolicy]:
        """
        Gets the policy of the planes of each constellation. Those of its parking orbits
        (`SparesPolicy.parking_order` and `SparesPolicy.parking_reorder`) are not used.

        Returns:
            list[SparesPolicy]: the policies
        """
        return [
            SparesPolicy(
                order=order,
                reorder=reorder,
                parking_orbits=self.parking_orbits,
                parking_altitude=self.parking_altitude,
                flight_years=flight,
            )
            for order, reorder, flight in zip(
                self.orders, self.reorders, self.flight_years
            )
        ]


@dataclass(frozen=True)
class JointSparesMetrics:
    """
    The metrics of the spares of constellations that share launches and parking orbits.
    """

    constellations: tuple[SparesMetrics, ...]
    """tuple[SparesMetrics]: The metrics of each constellation. The cost of its launches is
    that of its satellites and, of the cost of each launch, the share of the slots that it
    takes over the years."""
    launches: float
    """float: The launches each year."""
    launch_fill: float
    """float: The mean share of the slots of a launch that are filled."""

    @property
    def cost(self) -> float:
        """float: The total cost each year."""
        return sum(metrics.cost for metrics in self.constellations)

    def metrics(self) -> dict[str, float]:
        """
        Gets the metrics as those of an evaluation (see `Study`): the total of each cost,
        the launches and how full they are, the lowest `availability` and fill rates of
        the constellations, and the metrics of each constellation with its index after
        their names, such as `cost_0`. A fill rate of a constellation without failures or
        orders in a simulation is NaN, and is left out of the lowest.

        Returns:
            dict[str, float]: the metrics
        """
        each = [metrics.metrics() for metrics in self.constellations]
        values = {
            name: sum(metrics[name] for metrics in each)
            for name in ("cost", "manufacturing", "holding", "launch", "maneuvering")
        }
        values |= {
            name: _get_lowest([metrics[name] for metrics in each]) for name in _LOWEST
        }
        values |= {f.name: getattr(self, f.name) for f in fields(self)[1:]}
        for index, metrics in enumerate(each):
            values |= {f"{name}_{index}": value for name, value in metrics.items()}
        return values


def _check(
    supply: JointSupplyChain, policy: JointSparesPolicy, costs: Sequence[SparesCost]
) -> tuple[int, ...]:
    """
    Checks a policy and costs against the constellations.

    Returns:
        tuple[int]: the slots of an order of a plane of each constellation
    """
    if len(policy.orders) != len(supply.chains):
        raise ValueError("give the policy of each constellation")
    if len(costs) != len(supply.chains):
        raise ValueError("give the costs of each constellation")
    for chain, reorder in zip(supply.chains, policy.reorders):
        if reorder <= -chain.satellites_per_plane:
            raise ValueError("a plane must order spares before all its satellites fail")
    if policy.launch_slots > supply.launch_capacity:
        raise Infeasible(
            f"launches of {policy.launch_slots} slots exceed the capacity of "
            + f"{supply.launch_capacity}",
            violation=policy.launch_slots - supply.launch_capacity,
        )
    slots = tuple(size * order for size, order in zip(supply.sizes, policy.orders))
    if max(slots) >= policy.launch_slots:
        raise Infeasible(
            f"an order of a plane of {max(slots)} slots is a launch of its own: orders "
            + f"of less than the {policy.launch_slots} slots of a launch share it",
            violation=max(slots) - policy.launch_slots + 1,
        )
    held = sum(level * size for level, size in zip(policy.parking_levels, slots))
    if held < policy.launch_slots:
        raise Infeasible(
            f"parking orbits with spares of at most {held} slots run out of them before "
            + f"they lack the {policy.launch_slots} slots of a launch",
            violation=policy.launch_slots - held,
        )
    return slots


class _Orders(NamedTuple):
    """What the parking orbits lack as they wait for their next launch, in steady state."""

    launches: float  # (of each order of a plane)
    lacking: list[np.ndarray]  # (how often each number of orders of each constellation)


def _get_orders(
    slots: Sequence[int], rates: np.ndarray, trigger: int, capacity: int
) -> _Orders:
    """
    Gets how often a parking orbit lacks each number of orders of each constellation, and
    how often an order of a plane leads to a launch, if the planes order at random with
    rates.

    The orders since a launch are a Markov chain (Li and Schmidt, in the study), which only
    adds orders until the next launch. Whether that comes depends only on their slots, so
    the chain of the slots and the orders of one constellation is enough for how often that
    constellation lacks each number. It starts again with no orders, or with the one that
    did not fit.
    """
    shares = rates / rates.sum()
    count = len(slots)
    lacking, launches = [], 0.0
    for index, own in enumerate(slots):
        # (by where it starts, the slots, and the orders of the constellation)
        visits = np.zeros((count + 1, trigger, (trigger - 1) // own + 1))
        visits[0, 0, 0] = 1
        for start, size in enumerate(slots):
            visits[start + 1, size, int(start == index)] = 1
        for filled in range(trigger):
            for other, size in enumerate(slots):
                if filled + size >= trigger:
                    continue
                moved = shares[other] * visits[:, filled]
                if other == index:
                    visits[:, filled + size, 1:] += moved[:, :-1]
                else:
                    visits[:, filled + size] += moved
        # how often a launch leaves each start for the next
        filled = visits.sum(axis=2)
        nexts = np.zeros((count + 1, count + 1))
        for other, size in enumerate(slots):
            last = np.arange(trigger - size, trigger)
            fits = last + size <= capacity
            nexts[:, 0] += shares[other] * filled[:, last[fits]].sum(axis=1)
            nexts[:, other + 1] += shares[other] * filled[:, last[~fits]].sum(axis=1)
        starts = np.linalg.lstsq(
            np.vstack([nexts.T - np.eye(count + 1), np.ones(count + 1)]),
            np.append(np.zeros(count + 1), 1),
            rcond=None,
        )[0]
        visits = np.tensordot(np.maximum(starts, 0), visits, 1)
        launches = float(1 / visits.sum())
        lacking.append(visits.sum(axis=0) * launches)
    return _Orders(launches, lacking)


def _count_orders(
    chain: SupplyChain,
    order: int,
    parking_orbits: int,
    times: np.ndarray,
    weights: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the probability of each number of orders that the planes of a constellation send
    to a parking orbit in lead times (the nodes and weights of a quadrature): those until
    any time, and those until another order, which is not counted.

    Each plane orders once every `order` failures, from any of the parking orbits. These
    orders are more regular than random ones at their rate, as the study takes them to be
    (Eq. 35): few planes order twice in a lead time, and that of an order least of all.
    """
    used = weights > 1e-9
    means, weights = chain.plane_failures * times[used], weights[used]
    means = np.maximum(means, 1e-300)
    failures = np.arange(int(means.max() + 10 * math.sqrt(means.max())) + 20)
    random = np.exp(
        failures * np.log(means[:, None]) - means[:, None] - gammaln(failures + 1)
    )
    # (the orders of a plane, from the transform of their probabilities)
    mean = chain.planes * means.max() / order / parking_orbits
    size = int(mean + 10 * math.sqrt(mean)) + 20
    turns = np.exp(-2j * math.pi * np.arange(size) / size)[:, None]
    turns = 1 + (turns - 1) / parking_orbits
    whole, part = np.divmod(failures, order)
    any_time = random @ (turns**whole * (1 + part / order * (turns - 1))).T
    until_order = random @ (turns**whole).T
    others = any_time ** (chain.planes - 1)
    counts = [
        np.maximum(np.fft.ifft(weights @ (others * own)).real, 0)
        for own in (any_time, until_order)
    ]
    return counts[0] / counts[0].sum(), counts[1] / counts[1].sum()


class _ParkingStock(NamedTuple):
    """The spares of a constellation in a parking orbit, in steady state."""

    fill: float  # (the share of the orders of planes that find spares)
    orders: float  # (the mean orders on hand)
    outage: float  # (the share of the time without spares)


def _get_parking_stock(
    level: int, lacking: np.ndarray, since: np.ndarray, before: np.ndarray
) -> _ParkingStock:
    """
    Gets the spares of a constellation in a parking orbit from its level, how often it
    lacks each number of orders, and the probability of each number of orders in the lead
    time of a launch (until any time, and before an order): the level, less what it lacked
    a lead time ago and the orders since (Eqs. 47 to 49 of the study).

    The fill rate of the study (Eq. 50) is rather of the mean orders that wait at any
    time, of those of a launch, which is far too high if launches are large.
    """
    used = np.convolve(lacking, since)[:level]
    return _ParkingStock(
        fill=float(np.convolve(lacking, before)[:level].sum()),
        orders=float(used @ (level - np.arange(len(used)))),
        outage=1 - float(used.sum()),
    )


def evaluate_joint_spares(
    supply: JointSupplyChain,
    policy: JointSparesPolicy,
    costs: Sequence[SparesCost],
    launch: LaunchCost,
) -> JointSparesMetrics:
    """
    Evaluates a policy of the spares of constellations that share launches and parking
    orbits, in steady state, by the analytic model of Kim et al. (2025). The stocks of the
    planes are those of `evaluate_spares`, and so are their limits. What each parking orbit
    lacks as it waits for a launch is a Markov chain of orders of random planes, from which
    the launches, and the spares of each constellation left at the end of a lead time, are
    found.

    The fill rates of the parking orbits are not the study's, which are far too high for
    large launches of few constellations. They count the orders of each plane, once every
    so many failures, and are somewhat low if these orders are large: compare
    constellations that share launches with each of them alone in a `JointSupplyChain`, and
    check policies with `simulate_joint_spares`. The model assumes that few orders find no
    spares in the parking orbits. Simulate the policy otherwise, and for spares that fail
    in orbit.

    Args:
        supply (JointSupplyChain): The constellations and their launches.
        policy (JointSparesPolicy): The policy.
        costs (Sequence[SparesCost]): The costs of each constellation, without those of its
            own launches (`SparesCost.launches`), which are not used.
        launch (LaunchCost): The cost of a shared launch.

    Returns:
        JointSparesMetrics: the metrics of the policy

    Raises:
        ValueError: if there are not as many policies or costs as constellations, or spares
            fail in orbit.
        Infeasible: if a launch exceeds the launch capacity, an order of a plane fills a
            launch by itself, the parking levels take fewer slots than a launch, or the
            parking orbits do not drift relative to the planes.
    """
    slots = _check(supply, policy, costs)
    if any(chain.spare_failure_rate > 0 for chain in supply.chains):
        raise ValueError(
            "the analytic model is of spares that do not fail: simulate the policy (see "
            + "simulate_joint_spares)"
        )
    count = policy.parking_orbits
    rates = np.array(
        [
            chain.failures / order / count
            for chain, order in zip(supply.chains, policy.orders)
        ]
    )
    orders = _get_orders(slots, rates, policy.launch_slots, supply.launch_capacity)
    launches = float(orders.launches * rates.sum() * count)
    filled = float(rates @ slots * count)  # slots each year
    times = _get_ground_times(supply.get_chain(0))
    constellations = []
    for index, (chain, planes) in enumerate(zip(supply.chains, policy.get_policies())):
        transfers = get_parking_transfers(chain, planes)
        parking = _get_parking_stock(
            policy.parking_levels[index],
            orders.lacking[index],
            *_count_orders(chain, planes.order, count, *times),
        )
        lead_times = _get_parking_times(transfers, count, parking.fill)
        plane_fill, stock, shortage = _get_plane_stocks(chain, planes, 0.0, *lead_times)
        lead = float(lead_times[0] @ lead_times[1])
        share = launches * float(rates[index] * slots[index] * count) / filled
        mass = chain.dry_mass + transfers.propellant
        constellations.append(
            _get_metrics(
                chain,
                costs[index],
                _MeanStocks(
                    plane_fill=plane_fill,
                    plane_stock=stock,
                    shortage=shortage,
                    arriving=chain.plane_failures,
                    lead=lead,
                    drifting=chain.plane_failures * lead,
                    parking_fill=parking.fill,
                    parking_stock=parking.orders * planes.order,
                    outage=parking.outage,
                ),
                _get_launch_cost(launch, share * launch.per_launch, mass),
                transfers=transfers,
                parking_orbits=count,
            )
        )
    return JointSparesMetrics(
        constellations=tuple(constellations),
        launches=launches,
        launch_fill=filled / launches / supply.launch_capacity,
    )


def _get_launch_cost(launch: LaunchCost, vehicles: float, mass: float):
    """Gets a function of the cost of the launches of each year of a constellation from
    its satellites launched, with its share of the cost of the vehicles."""
    return lambda satellites: vehicles + launch.price(satellites, mass, shared=True)


class _Constellation(_Simulation):
    """The simulation of one of the constellations that share launches (see
    `simulate_joint_spares`)."""

    def __init__(
        self,
        chain: SupplyChain,
        policy: SparesPolicy,
        costs: SparesCost,
        rng: np.random.Generator,
        start: float,
        shared: _JointSimulation,
    ):
        super().__init__(chain, policy, costs, rng, start)
        self.shared = shared

    @property
    def aging(self) -> float:
        """float: The failures of its spares in orbit each year."""
        return self.chain.spare_failure_rate * self.in_orbit

    def get_position(self, parking: int) -> int:
        """Gets the inventory position of a parking orbit (in orders of the planes)."""
        return int(
            self.units[parking]
            - len(self.parking_waiting[parking])
            + self.parking_ordered[parking]
        )

    def order_parking(self, parking: int) -> None:
        """Orders the launches of a parking orbit, with those of the others."""
        self.shared.order_launches(parking, self)


class _JointSimulation:  # pylint: disable=too-many-instance-attributes
    """A simulation of the spares of constellations that share launches and parking orbits
    (see `simulate_joint_spares`)."""

    def __init__(
        self,
        supply: JointSupplyChain,
        policy: JointSparesPolicy,
        costs: Sequence[SparesCost],
        launch: LaunchCost,
        rng: np.random.Generator,
        start: float,
    ):
        self.supply, self.policy, self.launch = supply, policy, launch
        self.rng, self.start = rng, start
        self.slots = [size * order for size, order in zip(supply.sizes, policy.orders)]
        self.time = 0.0
        self.launches = 0
        self.members = [
            _Constellation(chain, planes, cost, rng, start, self)
            for chain, planes, cost in zip(supply.chains, policy.get_policies(), costs)
        ]
        # each parking orbit starts at a random time since its last launch, about as in
        # steady state
        rates = np.array(
            [chain.failures / n for chain, n in zip(supply.chains, policy.orders)]
        )
        for parking in range(policy.parking_orbits):
            lacking = np.zeros(len(rates), dtype=int)
            until = rng.uniform(0, policy.launch_slots)
            while True:
                index = int(rng.choice(len(rates), p=rates / rates.sum()))
                lacking[index] += 1
                if lacking @ self.slots >= until:
                    lacking[index] -= 1
                    break
            for member, level, orders in zip(
                self.members, policy.parking_levels, lacking
            ):
                position = level - int(orders)
                member.parked[parking] = max(position, 0) * member.policy.order

    def order_launches(self, parking: int, last: _Constellation) -> None:
        """Orders launches of what a parking orbit lacks while it takes enough slots,
        without the last order (of a constellation) if they no longer fit."""
        while True:
            lacking = [
                level - member.get_position(parking)
                for level, member in zip(self.policy.parking_levels, self.members)
            ]
            if np.dot(lacking, self.slots) < self.policy.launch_slots:
                return
            if np.dot(lacking, self.slots) > self.supply.launch_capacity:
                lacking[self.members.index(last)] -= 1
            self.fly(parking, lacking)

    def fly(self, parking: int, orders: Sequence[int]) -> None:
        """Launches orders of each constellation to a parking orbit."""
        counting = self.time >= self.start
        self.launches += counting
        wait = self.rng.exponential(self.supply.launch_wait_years)
        arrival = self.time + self.supply.procurement_years + wait
        for member, count in zip(self.members, orders):
            if count:
                member.parking_ordered[parking] += count
                member.launched += counting * count * member.policy.order
                member.schedule(arrival, "parking", parking, count)

    def run(self, end: float) -> JointSparesMetrics:
        """Runs the simulation to an end, and gets the metrics from the start."""
        for member in self.members:
            member.begin()
        while True:
            member = min(self.members, key=lambda member: member.events[0][0])
            time = member.events[0][0]
            aging = np.array([member.aging for member in self.members])
            if aging.sum() > 0:
                # (drawn again after every event, as the failures have no memory)
                failed = self.time + self.rng.exponential(1 / aging.sum())
                if failed < min(time, end):
                    self.time = failed
                    index = self.rng.choice(len(aging), p=aging / aging.sum())
                    self.members[index].advance(failed)
                    self.members[index].fail_spare()
                    continue
            if time >= end:
                break
            self.time = time
            member.step()
        return self.measure(end)

    def measure(self, end: float) -> JointSparesMetrics:
        """Gets the metrics from the start to an end."""
        years = end - self.start
        filled = [
            size * member.launched
            for size, member in zip(self.supply.sizes, self.members)
        ]
        total = max(sum(filled), 1)
        for member, slots in zip(self.members, filled):
            member.advance(end)
            vehicles = self.launch.per_launch * self.launches * slots / total
            member.launch_cost = vehicles + self.launch.price(
                member.launched, member.mass, shared=True
            )
        capacity = self.launches * self.supply.launch_capacity
        return JointSparesMetrics(
            constellations=tuple(member.measure(years) for member in self.members),
            launches=self.launches / years,
            launch_fill=sum(filled) / capacity if capacity else math.nan,
        )


def simulate_joint_spares(
    supply: JointSupplyChain,
    policy: JointSparesPolicy,
    costs: Sequence[SparesCost],
    launch: LaunchCost,
    *,
    years: float = 15.0,
    warmup_years: float | None = None,
    runs: int = 100,
    seed: int | np.random.Generator | None = 0,
) -> pd.DataFrame:
    """
    Simulates a policy of the spares of constellations that share launches and parking
    orbits, to check `evaluate_joint_spares`, or with spares that fail in orbit
    (`SupplyChain.spare_failure_rate`), others of which are ordered in their place. The
    failures, and the orders and transfers of each plane, are those of `simulate_spares`.
    Each launch goes to one parking orbit, where all its spares arrive at once.

    Args:
        supply (JointSupplyChain): The constellations and their launches.
        policy (JointSparesPolicy): The policy.
        costs (Sequence[SparesCost]): The costs of each constellation, without those of its
            own launches (`SparesCost.launches`), which are not used.
        launch (LaunchCost): The cost of a shared launch.
        years (float): The years of each run, after the warm-up.
        warmup_years (float | None): The years of each run before its metrics, or `None`
            for the longest default of the constellations (see `simulate_spares`).
        runs (int): The runs.
        seed (int | numpy.random.Generator | None): The seed of the random numbers, or a
            generator.

    Returns:
        pandas.DataFrame: the metrics of each run (see `JointSparesMetrics.metrics`),
            indexed by run

    Raises:
        ValueError: if there are not as many policies or costs as constellations.
        Infeasible: if a launch exceeds the launch capacity, an order of a plane fills a
            launch by itself, the parking levels take fewer slots than a launch, or the
            parking orbits do not drift relative to the planes.
    """
    if years <= 0 or runs < 1 or (warmup_years is not None and warmup_years < 0):
        raise ValueError("give a positive duration, a warm-up, and runs")
    _check(supply, policy, costs)
    if warmup_years is None:
        warmup_years = max(
            _get_warmup(supply.get_chain(index), planes, years)
            for index, planes in enumerate(policy.get_policies())
        )
    rng = np.random.default_rng(seed)
    records = [
        _JointSimulation(supply, policy, costs, launch, rng, warmup_years)
        .run(warmup_years + years)
        .metrics()
        for _ in range(runs)
    ]
    return pd.DataFrame.from_records(records).rename_axis("run")
