"""
Spares for the failed satellites of a constellation, by the multi-echelon
inventory policies of Jakob, Shimizu, Yoshikawa, and Ho (2019, "Optimal
Satellite Constellation Spare Strategy Using Multi-Echelon Inventory
Control"): spares in each plane, resupplied from spares in parking orbits
below the planes, which drift in right ascension relative to the planes (by
J2 nodal regression) until they share a plane, resupplied in turn by
launches from the ground. Each stock is replenished by an (s, Q) policy: an
order of Q when its inventory position falls to its reorder point s.

`evaluate_spares` evaluates a policy by the study's analytic model (of the
fill rates, stocks, and cost of each year in steady state), and
`simulate_spares` by a simulation of the failures, orders, and drifts of
each plane and parking orbit.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import heapq
import math
from collections import deque
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field, fields
from typing import Any, NamedTuple

import numpy as np
import pandas as pd

from ...sizing import compute_propellant_mass, compute_transfer_delta_v
from ..nodes import Infeasible, Integer, Real
from ..space import DesignSpace
from ..values import Scope
from .aging import AgingStock, find_fixed_point
from .cost import LaunchCost
from .delays import Delay
from .resupply import SparesPolicy, get_parking_drift, set_counts
from .servicing import ServicingPolicy

_QUADRATURE = 48
"""int: The nodes of the quadratures over lead times."""


@dataclass(frozen=True)
class SupplyChain:  # pylint: disable=too-many-instance-attributes
    """
    A constellation of circular orbits in planes equally spaced in right
    ascension, the failures of its satellites, and the launches of its
    spares: each launch waits for a launch opportunity (exponentially
    distributed) after a procurement time (constant).

    Args:
        planes (int): The planes.
        satellites_per_plane (int): The satellites of each plane.
        altitude (float): The altitude of the planes (meters, above the
            mean radius of the Earth).
        inclination (float): The inclination of the planes (degrees).
        failure_rate (float): The failures of each satellite each year.
        procurement_years (float): The time to procure the spares of a
            launch (years).
        launch_wait_years (float): The mean time to wait for a launch
            after its procurement (years).
        launch_capacity (int): The most satellites of a launch.
        dry_mass (float): The dry mass of a satellite (kg).
        specific_impulse (float): The specific impulse of the propulsion
            that transfers a spare from a parking orbit (seconds).
        spare_failure_rate (float): The failures of each spare in orbit each year: a
            share of `failure_rate` (see `FailureModel.spare_aging` for its values).
    """

    planes: int
    satellites_per_plane: int
    altitude: float
    inclination: float
    failure_rate: float
    procurement_years: float
    launch_wait_years: float
    launch_capacity: int
    dry_mass: float = 0.0
    specific_impulse: float = 300.0
    spare_failure_rate: float = 0.0

    def __post_init__(self):
        set_counts(self, "planes", "satellites_per_plane", "launch_capacity")
        if self.planes < 1 or self.satellites_per_plane < 1:
            raise ValueError("a constellation needs planes and satellites")
        if self.failure_rate <= 0:
            raise ValueError("the failure rate must be positive")
        if self.spare_failure_rate < 0:
            raise ValueError("the failure rate of spares must not be negative")
        if self.procurement_years < 0 or self.launch_wait_years < 0:
            raise ValueError("the lead times must not be negative")
        if self.launch_capacity < 1:
            raise ValueError("the launch capacity must be at least 1")
        if self.altitude < 0:
            raise ValueError("the altitude must not be negative")
        if not 0 <= self.inclination <= 180:
            raise ValueError("the inclination must be from 0 to 180 degrees")
        if self.dry_mass < 0:
            raise ValueError("the dry mass must not be negative")
        if self.specific_impulse <= 0:
            raise ValueError("the specific impulse must be positive")

    @property
    def plane_failures(self) -> float:
        """float: The failures of each plane each year."""
        return self.satellites_per_plane * self.failure_rate

    @property
    def failures(self) -> float:
        """float: The failures of the constellation each year."""
        return self.planes * self.plane_failures


@dataclass(frozen=True)
class SparesCost:
    """
    The costs of spares: of manufacturing each satellite, of holding each
    spare each year, of each launch (the cheapest of `launches`, such as a
    dedicated launch and a price per satellite), and of each kg of
    propellant to transfer a spare from a parking orbit. As in Jakob et al.
    (2019), holding charges the spares of the planes and the parking orbits,
    but not the spares that drift from the parking orbits to their planes
    (`SparesMetrics.drifting_stock`), unless `hold_drifting`. It also charges the
    satellites that wait to be repaired in orbit, as in Kim et al. (2026).

    Args:
        satellite (float): The cost of each satellite.
        holding (float): The cost of holding each spare each year.
        launches (Sequence[LaunchCost]): The prices of a launch, of which
            each launch pays the cheapest (of its satellites, and their
            mass with the propellant of their transfers).
        maneuvering (float): The cost of each kg of propellant.
        hold_drifting (bool): Whether holding also charges the spares that
            drift from the parking orbits to their planes.
        repair (float): The cost of repairing a satellite in orbit.
    """

    satellite: float
    holding: float
    launches: Sequence[LaunchCost] = field(default_factory=lambda: (LaunchCost(),))
    maneuvering: float = 0.0
    hold_drifting: bool = False
    repair: float = 0.0

    def __post_init__(self):
        object.__setattr__(self, "launches", tuple(self.launches))
        if not self.launches:
            raise ValueError("give at least one price of a launch")
        if min(self.satellite, self.holding, self.maneuvering, self.repair) < 0:
            raise ValueError("the costs must not be negative")

    def price_launch(self, satellites: int, mass: float) -> float:
        """
        Prices a launch: the cheapest of the prices of a launch.

        Args:
            satellites (int): The satellites of the launch.
            mass (float): The mass of each satellite (kg).

        Returns:
            float: the cost of the launch
        """
        return min(launch.price(satellites, mass) for launch in self.launches)


@dataclass(frozen=True)
class SparesMetrics:  # pylint: disable=too-many-instance-attributes
    """
    The metrics of a spares policy: its mean stocks, fill rates, and lead
    time, the satellites that are missing meanwhile, and its costs of each year.
    """

    plane_stock: float
    """float: The mean spares of each plane."""
    parking_stock: float
    """float: The mean spares of each parking orbit (satellites)."""
    drifting_stock: float
    """float: The mean spares sent from the parking orbits that have not
    arrived at their planes, as they drift to the planes and transfer to
    them (in all, 0 without parking orbits), which the stocks of neither
    the planes nor the parking orbits hold."""
    plane_fill_rate: float
    """float: The share of the failures of the planes that find a spare in
    their plane."""
    parking_fill_rate: float
    """float: The share of the orders of the planes that find spares in the
    first parking orbit to drift to their plane (1 without parking
    orbits)."""
    total_fill_rate: float
    """float: The fill rates of the planes and the parking orbits, each to
    the power of their number, as the study's bound of the constellation's
    fill rate."""
    lead_time: float
    """float: The mean time from an order of a plane to its arrival
    (years)."""
    plane_shortage: float
    """float: The mean satellites missing from each plane: its failures that
    wait for spares (the expected shortage)."""
    availability: float
    """float: The mean share of the satellites of the constellation that operate,
    as the others wait for spares."""
    parking_outage: float
    """float: The share of the time for which a parking orbit has too few spares for an
    order of a plane (0 without parking orbits)."""
    manufacturing: float
    """float: The cost of the satellites manufactured each year."""
    holding: float
    """float: The cost of holding the spares each year (with those that
    drift to their planes if `SparesCost.hold_drifting`)."""
    launch: float
    """float: The cost of the launches each year."""
    maneuvering: float
    """float: The cost of the propellant of the transfers each year."""
    repairing_stock: float = 0.0
    """float: The mean satellites of each plane that wait to be repaired in orbit."""
    repairs: float = 0.0
    """float: The satellites repaired each year."""
    repairing: float = 0.0
    """float: The cost of repairing satellites each year."""
    spare_failures: float = 0.0
    """float: The spares that fail in orbit each year."""

    @property
    def cost(self) -> float:
        """float: The total cost each year."""
        return (
            self.manufacturing
            + self.holding
            + self.launch
            + self.maneuvering
            + self.repairing
        )

    def metrics(self) -> dict[str, float]:
        """
        Gets the metrics, with the total cost (`cost`), as metrics of an
        evaluation (see `Study`).

        Returns:
            dict[str, float]: the metrics
        """
        values = {f.name: getattr(self, f.name) for f in fields(self)}
        return {**values, "cost": self.cost}


@dataclass(frozen=True)
class ParkingTransfers:
    """
    The transfers of spares from parking orbits to the planes of a
    constellation (see `get_parking_transfers`).
    """

    drift: float
    """float: The rate of the right ascension of the parking orbits relative
    to the planes (radians per year)."""
    delta_v: float
    """float: The delta-v of a Hohmann transfer from a parking orbit to a
    plane (meters per second)."""
    flight: float
    """float: The time of flight of a transfer (years): half the period of
    its ellipse, or that of the policy (see `SparesPolicy.flight_years`)."""
    propellant: float
    """float: The propellant of each transfer (kg)."""

    @property
    def cycle(self) -> float:
        """float: The time for a parking orbit to drift once around the
        planes, back to the same plane (years)."""
        return 2 * math.pi / abs(self.drift)


def get_parking_transfers(chain: SupplyChain, policy: SparesPolicy) -> ParkingTransfers:
    """
    Gets the transfers of spares from a policy's parking orbits to the planes
    of a constellation: the drift of the parking orbits relative to the
    planes, by J2 nodal regression (see `compute_j2_raan_rate`), and the
    delta-v (see `compute_transfer_delta_v`), time of flight, and propellant
    (see `compute_propellant_mass`, of the satellites' dry mass and specific
    impulse) of a Hohmann transfer (Eqs. 2 to 4 of Jakob et al., 2019).

    Args:
        chain (SupplyChain): The constellation and its launches.
        policy (SparesPolicy): The policy, with parking orbits.

    Returns:
        ParkingTransfers: the transfers

    Raises:
        ValueError: if the policy has no parking orbits.
        Infeasible: if the parking orbits do not drift relative to the planes.
    """
    if not policy.parking_orbits:
        raise ValueError("the policy has no parking orbits")
    drift, flight = get_parking_drift(
        chain.altitude, chain.inclination, policy.parking_altitude
    )
    if policy.flight_years is not None:
        flight = policy.flight_years
    delta_v = compute_transfer_delta_v(policy.parking_altitude, chain.altitude)
    return ParkingTransfers(
        drift=drift,
        delta_v=delta_v,
        flight=flight,
        propellant=compute_propellant_mass(
            chain.dry_mass, delta_v, chain.specific_impulse
        ),
    )


def _get_shortage(reorder: int, mean: np.ndarray) -> np.ndarray:
    """
    Gets the expected shortage of Poisson demands of means over a reorder
    point: the expectation of the demand beyond it (Eq. 5 of the study).
    """
    k = np.arange(reorder + 1)[:, None]
    factorials = np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, reorder + 1)))])
    with np.errstate(divide="ignore", invalid="ignore"):
        powers = np.where(k == 0, 0.0, k * np.log(mean[None, :]))
    below = np.exp(powers - mean[None, :] - factorials[:, None])  # Poisson
    return mean - reorder + ((reorder - k) * below).sum(axis=0)


def _get_repaired_echelon(
    policy: SparesPolicy,
    rate: float,
    times: np.ndarray,
    weights: np.ndarray,
    repaired: float,
) -> tuple[float, float, float]:
    """
    Gets the fill rate, the mean stock, and the mean failures that wait, of a plane
    that orders spares by an (s, Q) policy, with Poisson failures of a rate (each year)
    over lead times (the nodes and weights of a quadrature), of which a share returns
    as repaired spares (also a Poisson process, independent of the failures).

    The failures of a lead time less the spares repaired in it have a Skellam
    distribution (Eq. 12 of Kim et al., 2026), found from its characteristic function:
    its Bessel functions underflow for many failures of which few are repaired. The inventory position before it is that
    of a random walk, which rises with repairs and falls with failures, and is raised by
    an order at the reorder point: a number equally often each of the `order` ones above
    the reorder point, as without repairs, and a geometric number of repaired spares
    beyond it, which the study leaves out.
    """
    mean = rate * times
    spread = 10 * math.sqrt(float(mean.max()) * (1 + repaired)) + 10
    net = np.arange(-int(spread), int(mean.max() * (1 - repaired) + spread) + 1)
    # (the transform of the probabilities, those of negative numbers at the end)
    turns = np.exp(-2j * math.pi * np.arange(len(net)) / len(net))[:, None]
    transform = np.exp(mean * (turns - 1 + repaired * (1 / turns - 1))) @ weights
    demand = np.maximum(np.roll(np.fft.ifft(transform).real, -net[0]), 0)
    extra = np.arange(int(-30 / math.log(repaired)) + 1)
    position = np.convolve(
        np.full(policy.order, 1 / policy.order), (1 - repaired) * repaired**extra
    )
    level = np.convolve(position, demand[::-1])  # spares on hand, less those that wait
    levels = policy.reorder + 1 - net[-1] + np.arange(len(level))
    return (
        float(level[levels > 0].sum()),
        float(level @ np.maximum(levels, 0)),
        float(level @ np.maximum(-levels, 0)),
    )


def _get_backorders(
    order: int, reorder: int, rate: float, times: np.ndarray, weights: np.ndarray
) -> tuple[float, float]:
    """
    Gets the mean number of demands that wait for stock, and the share of the time
    without stock, of an (s, Q) policy with Poisson demands of a rate (each year) over
    lead times (the nodes and weights of a quadrature): those of the demands of a
    lead time beyond the inventory position, which is equally often each of the
    `order` numbers above the reorder point.
    """
    mean = rate * times
    waiting = empty = 0.0
    for position in range(reorder + 1, reorder + order + 1):
        if position <= 0:
            waiting += float(weights @ mean) - position
            empty += 1.0
        else:
            shortage = _get_shortage(position, mean)
            waiting += float(weights @ shortage)
            # (the demands reach the position: one less has that much more beyond it)
            empty += float(weights @ (_get_shortage(position - 1, mean) - shortage))
    return max(waiting / order, 0.0), min(max(empty / order, 0.0), 1.0)


def _get_ground_times(chain: SupplyChain) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the nodes and weights of a quadrature over the lead times of a
    launch from the ground: a procurement time and an exponential wait.
    """
    nodes, weights = np.polynomial.laguerre.laggauss(_QUADRATURE)
    return chain.procurement_years + chain.launch_wait_years * nodes, weights


def _get_echelon(
    order: int, reorder: int, rate: float, times: np.ndarray, weights: np.ndarray
) -> tuple[float, float]:
    """
    Gets the fill rate (Eq. 6) and mean stock (Eq. 7) of an (s, Q) policy
    with Poisson demands of a rate (each year) over lead times (the nodes
    and weights of a quadrature), each kept at least 0.
    """
    shortage = float(
        weights @ _get_shortage(max(reorder, 0), rate * times) - min(reorder, 0)
    )
    lead = float(weights @ times)
    return (
        max(0.0, 1 - shortage / order),
        max(0.0, order / 2 + reorder - rate * lead + 0.5),
    )


def _get_parking_times(
    transfers: ParkingTransfers, count: int, available: float
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the nodes and weights of a quadrature over the lead times of the
    orders of a plane from parking orbits: the i-th parking orbit to drift
    to the plane is the first with spares with a probability proportional
    to `available * (1 - available) ** (i - 1)` (the sum of Eq. 11), and a
    time uniformly distributed between the drifts of i - 1 and i spacings
    (Eq. 12).
    """
    i = np.arange(1, count + 1)
    shares = available * (1 - available) ** (i - 1)
    shares = shares / shares.sum() if shares.sum() > 0 else np.full(count, 1 / count)
    spacing = transfers.cycle / count
    nodes, weights = np.polynomial.legendre.leggauss(_QUADRATURE)
    times = transfers.flight + spacing * (i[:, None] - 1 + (nodes + 1) / 2)
    return times.ravel(), (shares[:, None] * weights / 2).ravel()


class _MeanStocks(NamedTuple):
    """The fill rates and mean stocks of the planes and parking orbits of a
    constellation in steady state (see `SparesMetrics`)."""

    plane_fill: float
    plane_stock: float
    shortage: float
    arriving: float  # (spares at each plane each year)
    lead: float
    drifting: float = 0.0  # (to each plane)
    parking_fill: float = 1.0
    parking_stock: float = 0.0  # (satellites)
    outage: float = 0.0


def _get_aging_stocks(
    chain: SupplyChain,
    policy: SparesPolicy,
    repaired: float,
    transfers: ParkingTransfers | None,
) -> _MeanStocks:
    """
    Gets the mean stocks of a constellation whose spares fail as they wait: those of the
    planes depend on the lead times from the parking orbits, which depend on the spares
    that the planes order, to replace also those that failed, and are found by
    iteration.
    """
    aging, count = chain.spare_failure_rate, policy.parking_orbits
    replaced = chain.plane_failures * (1 - repaired)
    ground_times = _get_ground_times(chain)
    launch = chain.procurement_years, chain.launch_wait_years
    plane = AgingStock(
        lowest=policy.reorder + 1,
        order=policy.order,
        demand=chain.plane_failures,
        aging=aging,
        repaired=chain.plane_failures * repaired,
        extra=int(-30 / math.log(repaired)) if repaired > 0 else 0,
    )

    def get_stocks(sent: float) -> _MeanStocks:
        """Gets the stocks if the parking orbits send spares to each plane at a rate."""
        lead_times, fill, parking_stock, drifting = ground_times, 1.0, 0.0, 0.0
        if transfers is not None:
            parking = AgingStock(
                lowest=(policy.parking_reorder + 1) * policy.order,
                order=policy.launch_size,
                demand=sent * chain.planes / count / policy.order,
                aging=aging,
                size=policy.order,
            )
            levels, shares = parking.get_levels(*ground_times, launch)
            fill = float(shares[levels >= policy.order].sum())
            parking_stock = float(shares @ parking.get_on_hand(levels))
            lead_times = times, weights = _get_parking_times(transfers, count, fill)
            # (as those sent fail on the way)
            drifting = sent * float(weights @ -np.expm1(-aging * times)) / aging
        levels, shares = plane.get_levels(
            *lead_times, launch if transfers is None else None
        )
        plane_stock = float(shares @ np.maximum(levels, 0))
        return _MeanStocks(
            plane_fill=float(shares[levels > 0].sum()),
            plane_stock=plane_stock,
            shortage=float(shares @ np.maximum(-levels, 0)),
            arriving=replaced + aging * plane_stock,
            drifting=drifting,
            parking_fill=fill,
            parking_stock=parking_stock,
            lead=float(lead_times[0] @ lead_times[1]),
            outage=1 - fill,
        )

    def get_sent(sent: np.ndarray) -> np.ndarray:
        """Gets the rate at which spares are sent, with those that fail on the way."""
        stocks = get_stocks(float(sent[0]))
        return np.array([stocks.arriving + aging * stocks.drifting])

    if transfers is None:
        return get_stocks(0.0)
    return get_stocks(float(find_fixed_point(get_sent, np.array([replaced]))[0]))


def _check_policy(chain: SupplyChain, policy: SparesPolicy) -> None:
    """
    Checks the reorder point of a policy against the satellites of a plane, and its
    launches against the launch capacity.

    Raises:
        ValueError: if a plane orders spares only without satellites.
        Infeasible: if a launch exceeds the launch capacity.
    """
    if policy.reorder <= -chain.satellites_per_plane:
        raise ValueError("a plane must order spares before all its satellites fail")
    if policy.launch_size > chain.launch_capacity:
        raise Infeasible(
            f"launches of {policy.launch_size} spares exceed the capacity "
            f"of {chain.launch_capacity}",
            violation=policy.launch_size - chain.launch_capacity,
        )


def _get_mean(value: float | Delay) -> float:
    """Gets the mean of a time of a policy (years)."""
    return value.mean if isinstance(value, Delay) else float(value)


def _get_repairs(servicing: ServicingPolicy | None) -> tuple[float, float]:
    """
    Gets the share of the failures of a constellation that are repaired in orbit (Eqs.
    9 and 10 of Kim et al., 2026), and the mean time of a repair (years).

    Raises:
        ValueError: if the repairs wait for a servicer, or start later, which the
            models of spares do not include.
    """
    if servicing is None or servicing.repairable == 0:
        return 0.0, 0.0
    if servicing.servicers is not None or servicing.available_years > 0:
        raise ValueError(
            "the spares of a supply chain are repaired whenever they fail, without a "
            + "number of servicers or a time before: simulate a mission (see "
            + "RestorationPolicy.servicing)"
        )
    share, most = servicing.repairable, servicing.max_services
    if most is None:
        repaired = share
    else:
        # (of satellites that are each repaired up to a number of times)
        powers = [share**k for k in range(most + 1)]
        repaired = 1 - 1 / sum(powers)
    if repaired >= 1:
        raise ValueError("satellites that are all repaired need no spares")
    lead = _get_mean(servicing.travel_years) + _get_mean(servicing.service_years)
    return repaired, lead


def _get_plane_stocks(
    chain: SupplyChain,
    policy: SparesPolicy,
    repaired: float,
    times: np.ndarray,
    weights: np.ndarray,
) -> tuple[float, float, float]:
    """
    Gets the fill rate, the mean stock, and the mean failures that wait, of each plane
    of a constellation whose spares do not fail, over the lead times of its orders (the
    nodes and weights of a quadrature).
    """
    rate = chain.plane_failures
    if repaired > 0:
        return _get_repaired_echelon(policy, rate, times, weights, repaired)
    fill, stock = _get_echelon(policy.order, policy.reorder, rate, times, weights)
    shortage, _ = _get_backorders(policy.order, policy.reorder, rate, times, weights)
    return fill, stock, shortage


def _get_mean_stocks(
    chain: SupplyChain,
    policy: SparesPolicy,
    repaired: float,
    transfers: ParkingTransfers | None,
) -> _MeanStocks:
    """
    Gets the mean stocks of a constellation whose spares do not fail, by the expected
    shortages of their orders (Eqs. 5 to 7).
    """
    replaced = chain.plane_failures * (1 - repaired)
    times, weights = _get_ground_times(chain)
    fill, parking_stock, outage = 1.0, 0.0, 0.0
    if transfers is not None:
        # (the orders of planes of each parking orbit)
        rate = replaced * chain.planes / policy.order / policy.parking_orbits
        levels = policy.parking_order, policy.parking_reorder, rate, times, weights
        fill, orders = _get_echelon(*levels)
        parking_stock = orders * policy.order  # satellites
        _, outage = _get_backorders(*levels)
        times, weights = _get_parking_times(transfers, policy.parking_orbits, fill)
    lead = float(weights @ times)
    plane_fill, plane_stock, shortage = _get_plane_stocks(
        chain, policy, repaired, times, weights
    )
    return _MeanStocks(
        plane_fill=plane_fill,
        plane_stock=plane_stock,
        shortage=shortage,
        arriving=replaced,
        lead=lead,
        drifting=0.0 if transfers is None else replaced * lead,
        parking_fill=fill,
        parking_stock=parking_stock,
        outage=outage,
    )


def _get_metrics(  # pylint: disable=too-many-arguments
    chain: SupplyChain,
    costs: SparesCost,
    stocks: _MeanStocks,
    get_launch_cost: Callable[[float], float],
    *,
    transfers: ParkingTransfers | None = None,
    parking_orbits: int = 0,
    repaired: float = 0.0,
    repair_years: float = 0.0,
) -> SparesMetrics:
    """
    Gets the metrics of a constellation from its mean stocks, and the cost of the
    launches of each year from the satellites that are launched.
    """
    propellant = 0.0 if transfers is None else transfers.propellant
    repairs = chain.failures * repaired
    drifting = stocks.drifting * chain.planes
    parked = stocks.parking_stock * parking_orbits
    held = stocks.plane_stock * chain.planes + parked
    spare_failures = chain.spare_failure_rate * (held + drifting)
    # (of satellites that are replaced, and spares)
    failures = chain.failures - repairs + spare_failures
    shortage = min(stocks.shortage, float(chain.satellites_per_plane))
    return SparesMetrics(
        plane_stock=stocks.plane_stock,
        parking_stock=stocks.parking_stock,
        drifting_stock=drifting,
        plane_fill_rate=stocks.plane_fill,
        parking_fill_rate=stocks.parking_fill,
        total_fill_rate=stocks.plane_fill**chain.planes
        * stocks.parking_fill**parking_orbits,
        lead_time=stocks.lead,
        plane_shortage=shortage,
        availability=1 - shortage / chain.satellites_per_plane,
        parking_outage=stocks.outage,
        manufacturing=costs.satellite * failures,
        holding=costs.holding
        * (held + (drifting if costs.hold_drifting else 0.0) + repairs * repair_years),
        launch=get_launch_cost(failures),
        maneuvering=costs.maneuvering * propellant * stocks.arriving * chain.planes,
        repairing_stock=repairs * repair_years / chain.planes,
        repairs=repairs,
        repairing=costs.repair * repairs,
        spare_failures=spare_failures,
    )


def evaluate_spares(
    chain: SupplyChain,
    policy: SparesPolicy,
    costs: SparesCost,
    servicing: ServicingPolicy | None = None,
) -> SparesMetrics:
    """
    Evaluates a spares policy by the analytic model of Jakob et al. (2019):
    the expected shortages of Poisson failures over the lead times of the
    orders (Eq. 5), from which the fill rates (Eq. 6) and mean stocks
    (Eq. 7) of the planes and the parking orbits, and the costs of each
    year of manufacturing, holding, launches, and transfers (Eqs. 21 to
    26). The lead time of an order of a plane is that of a launch (the
    procurement time and an exponential wait) without parking orbits, or
    with them the drift of the first parking orbit with spares to the plane
    and the flight of a Hohmann transfer to the plane (see
    `get_parking_transfers`). The parking orbits share the orders of the
    planes equally. The model assumes that few failures wait for spares, as
    in policies of high fill rates: the lead times of the planes' orders
    leave out the waits of those that find no parking orbit with spares, and
    for policies of many shortages its fill rates and stocks are poor, and
    kept at least 0. The satellites missing (`SparesMetrics.plane_shortage`) are the
    failures of a lead time beyond the inventory position, and the share of the time
    for which a parking orbit has no spares likewise, as the study does not give
    them. As in the study, the spares sent to a plane leave the
    stock of their parking orbit when they are ordered; those that drift to
    their planes (the failures of a year times the mean lead time of the
    planes' orders, by Little's law, with parking orbits) are held only if
    `SparesCost.hold_drifting`.

    Servicers may also repair satellites that fail in orbit, which become spares of
    their planes once they are (`servicing`, whose refueling is not modeled), as in
    Kim, Sung, Hwang, and Ahn (2026, "On-Orbit Servicing-Integrated Maintenance
    Strategy for Satellite Constellation"). The planes then order spares for the other
    failures only, and the demands of a lead time are less the repairs completed in it.
    The stock of a plane also includes the repaired spares beyond those that it orders
    (`r / (1 - r)` of them on average, where `r` is the share of failures that are
    repaired), which the study leaves out. That is an upper bound, close if at most about half
    of the failures are repaired: `simulate_spares` finds fewer for larger shares.

    Spares may also fail in orbit, as they wait in the planes and the parking orbits and
    drift between them, if `SupplyChain.spare_failure_rate` is more than 0, which the
    studies leave out. Others are ordered in their place, as they are if a satellite
    fails. The level of each stock is then a Markov chain: its inventory position, and
    the failures of satellites and spares in the lead time after it. The spares ordered
    that are still on the ground do not fail, and are estimated from the time since each
    order. Its fill rates and stocks are those of this distribution, rather than of Eqs.
    6 and 7, which count fewer spares if orders wait: compare policies with a rate that
    is almost 0 (such as 1e-9), rather than 0, to see what the failures of spares cost.

    The stocks are those in steady state. Spares that fail leave a parking orbit with
    some that are too few for an order of a plane (of more than one), and wait for the
    next launch, which takes about as long to settle as an order of them takes to fail.
    If that is much longer than a mission, its parking orbits hold fewer spares
    than this (see `simulate_spares`). If a parking orbit would lose less than one spare
    in 100 years, it is taken to have spares for whole orders only. If a large share of
    the spares fail within a lead time, the planes have fewer than this.

    Args:
        chain (SupplyChain): The constellation and its launches.
        policy (SparesPolicy): The policy.
        costs (SparesCost): The costs.
        servicing (ServicingPolicy | None): How satellites are repaired in orbit, by
            servicers that are always free, or `None` if they are not.

    Returns:
        SparesMetrics: the metrics of the policy

    Raises:
        ValueError: if the parking orbits do not reserve the spares of orders (see
            `SparesPolicy.reserve`), which the model assumes, if the servicers are of
            a number or are available later, or if all satellites are repaired.
        Infeasible: if a launch exceeds the launch capacity, or parking
            orbits do not drift relative to the planes.
    """
    _check_policy(chain, policy)
    if policy.parking_orbits and not policy.reserve:
        raise ValueError(
            "the analytic model is of parking orbits that reserve spares: simulate "
            + "the policy (see simulate_spares)"
        )
    repaired, repair_years = _get_repairs(servicing)
    transfers = get_parking_transfers(chain, policy) if policy.parking_orbits else None
    if chain.spare_failure_rate > 0:
        stocks = _get_aging_stocks(chain, policy, repaired, transfers)
    else:
        stocks = _get_mean_stocks(chain, policy, repaired, transfers)
    mass = chain.dry_mass + (0.0 if transfers is None else transfers.propellant)
    price = costs.price_launch(policy.launch_size, mass)
    return _get_metrics(
        chain,
        costs,
        stocks,
        lambda satellites: price * satellites / policy.launch_size,
        transfers=transfers,
        parking_orbits=policy.parking_orbits,
        repaired=repaired,
        repair_years=repair_years,
    )


class _Simulation:  # pylint: disable=too-many-instance-attributes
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
        self.on_hand = np.maximum(position, 0)
        self.waiting = np.maximum(-position, 0)
        self.ordered = np.zeros(size, dtype=int)
        self.plane_angles = 2 * math.pi * np.arange(size) / size
        # the parking orbits: spares on hand, orders of the planes waiting, orders
        count = policy.parking_orbits
        self.transfers = get_parking_transfers(chain, policy) if count else None
        self.parked = policy.order * (
            policy.parking_reorder + rng.integers(1, policy.parking_order + 1, count)
        )
        self.parking_waiting: list[deque[tuple[int, float]]] = [
            deque() for _ in range(count)
        ]
        self.parking_ordered = np.zeros(count, dtype=int)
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
            self.plane_area += self.on_hand.sum() * elapsed
            self.parking_area += self.parked.sum() * elapsed
            self.drifting_area += self.drifting * elapsed
            self.waiting_area += self.waiting.sum() * elapsed
            self.empty_area += np.count_nonzero(self.units == 0) * elapsed
            self.repairing_area += self.repairing * elapsed
        self.time = time

    @property
    def units(self) -> np.ndarray:
        """numpy.ndarray: The orders of the planes that each parking orbit can fill."""
        return self.parked // self.policy.order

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
            stocked = np.flatnonzero(self.units > 0)
            if self.counting:
                self.requests += 1
                self.parking_filled += bool(self.units[first] > 0)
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
            self.parking_filled += sum(k < self.units[parking] for k in first)
        while waiting and self.units[parking] > 0:
            self.transfer(plane, parking, waiting.popleft()[0], 0.0)
        self.seeking[plane] = deque((ordered, True) for ordered, _ in waiting)
        if waiting:
            self.seek(plane, parking)
        self.order_parking(parking)

    def order_parking(self, parking: int) -> None:
        """Orders spares for a parking orbit while its position is at its reorder point."""
        policy = self.policy
        while (
            self.units[parking]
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
            self.filled += bool(self.on_hand[plane] > 0)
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
        if index < self.on_hand.sum():
            plane = int(np.searchsorted(np.cumsum(self.on_hand), index, "right"))
            self.on_hand[plane] -= 1
            if self.servicing is not None:
                spares = self.spares[plane]
                del spares[int(self.rng.integers(len(spares)))]
            self.order_plane(plane)
            return
        index -= self.on_hand.sum()
        if index < self.parked.sum():
            parking = int(np.searchsorted(np.cumsum(self.parked), index, "right"))
            self.parked[parking] -= 1
            self.order_parking(parking)
            return
        # (on the way to a plane, before its transfer)
        orders = list(self.sent.values())
        index -= self.parked.sum()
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
        return int(self.on_hand.sum() + self.parked.sum()) + self.drifting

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
        while waiting and self.units[parking] > 0:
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


def _get_warmup(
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


def simulate_spares(
    chain: SupplyChain,
    policy: SparesPolicy,
    costs: SparesCost,
    *,
    years: float = 15.0,
    warmup_years: float | None = None,
    runs: int = 100,
    seed: int | np.random.Generator | None = 0,
    servicing: ServicingPolicy | None = None,
) -> pd.DataFrame:
    """
    Simulates a spares policy, as Jakob et al. (2019) check their analytic
    model (see `evaluate_spares`): satellites of random planes fail as a
    Poisson process (at a constant rate, until none of a plane operates), and
    each failure takes a spare of its plane, or waits for one. Each plane orders
    spares when its inventory position falls to its reorder point: from the
    ground (a launch, after the procurement time and an exponential wait), or
    from the parking orbit with spares
    that first drifts to the plane (by their nodal regression, from a random
    offset of their right ascensions), whose spares arrive after the drift
    and the flight of a Hohmann transfer. An order of a plane that finds no
    parking orbit with spares waits for the next launch to the first that
    drifts to it. The parking orbits order launches by their policy. The
    stocks of each plane and parking orbit start uniformly distributed
    over their inventory positions, with no orders outstanding, so they
    start higher than in steady state until the first orders arrive, and no
    satellite is in repair: by
    default, each run warms up for twice the mean lead time of a launch (and
    with parking orbits a full drift cycle and a transfer, see
    `ParkingTransfers.cycle`, and with repairs the mean time of one), at most
    `years`. If the parking orbits do not
    reserve spares (see `SparesPolicy.reserve`), an order of a plane waits for the
    next parking orbit in line with the plane that has spares then. Spares in orbit may
    also fail as a Poisson process (`SupplyChain.spare_failure_rate`), also on the way
    to their plane, before their transfer.

    The metrics are those of each run after its warm-up: the mean spares on
    hand and drifting to their planes (from when they leave their parking
    orbit to their arrival), the share of failures with a spare in their
    plane, the share of the orders of the planes whose first parking orbit
    to drift to them had spares, the mean lead time of the orders of the
    planes that arrived, and the costs of the satellites and launches
    ordered from the ground, the spares held, and the propellant of the
    transfers. As in `evaluate_spares`, the spares sent to a plane leave
    their parking orbit's stock when they are ordered, and those that drift
    to their planes are held only if `SparesCost.hold_drifting`. The total
    fill rate is the study's bound (see `SparesMetrics.total_fill_rate`), of
    the fill rates of the run.

    Args:
        chain (SupplyChain): The constellation and its launches.
        policy (SparesPolicy): The policy.
        costs (SparesCost): The costs.
        years (float): The years of each run, after the warm-up.
        warmup_years (float | None): The years of each run before its
            metrics, or `None` for the default.
        runs (int): The runs.
        seed (int | numpy.random.Generator | None): The seed of the random
            numbers, or a generator.
        servicing (ServicingPolicy | None): How satellites are repaired in orbit (see
            `evaluate_spares`), or `None` if they are not.

    Returns:
        pandas.DataFrame: the metrics of each run (see `SparesMetrics`),
            with the total cost, indexed by run

    Raises:
        Infeasible: if a launch exceeds the launch capacity, or parking
            orbits do not drift relative to the planes.
    """
    if years <= 0 or runs < 1 or (warmup_years is not None and warmup_years < 0):
        raise ValueError("give a positive duration, a warm-up, and runs")
    _check_policy(chain, policy)
    repaired, repair_years = _get_repairs(servicing)
    if warmup_years is None:
        warmup_years = _get_warmup(chain, policy, years, repair_years)
    rng = np.random.default_rng(seed)
    records = [
        _Simulation(
            chain, policy, costs, rng, warmup_years, servicing if repaired else None
        )
        .run(warmup_years + years)
        .metrics()
        for _ in range(runs)
    ]
    return pd.DataFrame.from_records(records).rename_axis("run")


def spares_space(
    *,
    order: Any = Integer(1, 10),
    reorder: Any = Integer(1, 10),
    parking_orbits: Any = Integer(1, 20),
    parking_altitude: Any = Real(700e3, 1000e3),
    parking_order: Any = Integer(1, 10),
    parking_reorder: Any = Integer(1, 10),
    reserve: Any = True,
    constraints: Sequence[Callable[[Scope], Any]] = (),
) -> DesignSpace:
    """
    Gets a fragment of a design space of spares policies (see
    `SparesPolicy`), by default with the bounds of the optimization of Jakob
    et al. (2019): 1 to 10 of each order quantity and reorder point, 1 to
    20 parking orbits, and parking altitudes of 700 to 1,000 km. Each
    field is a node of a design space (such as a design variable) or a
    value (`None` for no parking altitude). A design's policy is configured
    from the values of the fragment (see `configure`)::

        space = DesignSpace(spares=spares_space(reorder=Integer(0, 10)))
        policy = configure(SparesPolicy(), design.spares)

    Args:
        order (Any): The order quantity of each plane.
        reorder (Any): The reorder point of each plane.
        parking_orbits (Any): The parking orbits.
        parking_altitude (Any): The altitude of the parking orbits (meters).
        parking_order (Any): The order quantity of each parking orbit.
        parking_reorder (Any): The reorder point of each parking orbit.
        reserve (Any): Whether the parking orbits reserve the spares of orders.
        constraints (Sequence[Callable]): Other constraints of the fragment.

    Returns:
        DesignSpace: the fragment
    """
    return DesignSpace(
        constraints=list(constraints),
        order=order,
        reorder=reorder,
        parking_orbits=parking_orbits,
        parking_altitude=parking_altitude,
        parking_order=parking_order,
        parking_reorder=parking_reorder,
        reserve=reserve,
    )
