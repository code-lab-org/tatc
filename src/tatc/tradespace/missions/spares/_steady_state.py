"""
The stocks of the spares of a constellation in steady state, by the analytic model of
Jakob, Shimizu, Yoshikawa, and Ho (2019), of spares that fail as they wait, and of
satellites that are repaired, for the evaluation of policies of one constellation
(see `evaluate_spares`) or of several (see `evaluate_joint_spares`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable
from functools import cache
from typing import NamedTuple

import numpy as np
from scipy.special import gammainc  # pylint: disable=no-name-in-module

from ..delays import Delay
from ..resupply import SparesPolicy
from ..servicing import ServicingPolicy
from ._aging import AgingStock, find_fixed_point
from .chain import ParkingTransfers, SparesCost, SparesMetrics, SupplyChain

_QUADRATURE = 48
"""int: The nodes of the quadratures over lead times."""


@cache
def _get_nodes(name: str) -> tuple[np.ndarray, np.ndarray]:
    """Gets the nodes and weights of a quadrature, by the name of its polynomials."""
    polynomials = {
        "laguerre": np.polynomial.laguerre.laggauss,
        "legendre": np.polynomial.legendre.leggauss,
    }
    nodes, weights = polynomials[name](_QUADRATURE)
    nodes.flags.writeable = weights.flags.writeable = False
    return nodes, weights


def _get_chance(demand: np.ndarray, mean: np.ndarray) -> np.ndarray:
    """Gets the probability that Poisson demands of means are at least a demand."""
    return np.where(demand > 0, gammainc(np.maximum(demand, 1), mean), 1.0)


def get_shortage(reorder: int | np.ndarray, mean: np.ndarray) -> np.ndarray:
    """
    Gets the expected shortage of Poisson demands of means over a reorder
    point: the expectation of the demand beyond it (Eq. 5 of the study).
    """
    reorder = np.asarray(reorder)
    return mean * _get_chance(reorder, mean) - reorder * _get_chance(reorder + 1, mean)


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
    its Bessel functions underflow for many failures of which few are repaired. The
    inventory position before it is that of a random walk, which rises with repairs and
    falls with failures, and is raised by an order at the reorder point: a number equally
    often each of the `order` ones above the reorder point, as without repairs, and a
    geometric number of repaired spares beyond it, which the study leaves out.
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
    positions = np.arange(reorder + 1, reorder + order + 1)[:, None]
    shortages = get_shortage(np.maximum(positions, 0), mean) - np.minimum(positions, 0)
    waiting = float((shortages @ weights).sum())
    empty = float((_get_chance(positions, mean) @ weights).sum())
    return max(waiting / order, 0.0), min(max(empty / order, 0.0), 1.0)


def get_ground_times(chain: SupplyChain) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the nodes and weights of a quadrature over the lead times of a
    launch from the ground: a procurement time and an exponential wait.
    """
    nodes, weights = _get_nodes("laguerre")
    return chain.procurement_years + chain.launch_wait_years * nodes, weights


def _get_launch_times(chain: SupplyChain, order: int) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the nodes and weights of a quadrature over the lead times of orders of a number
    of units from the ground (see `get_ground_times`), or only their mean for orders of
    one. Each of these follows a demand, and may arrive before others: of Poisson demands,
    as many are then on order as there are demands in a mean lead time, whatever its
    distribution (Palm's theorem).
    """
    if order == 1:
        mean = chain.procurement_years + chain.launch_wait_years
        return np.array([mean]), np.ones(1)
    return get_ground_times(chain)


def _get_echelon(
    order: int, reorder: int, rate: float, times: np.ndarray, weights: np.ndarray
) -> tuple[float, float, float, float]:
    """
    Gets the fill rate and the mean stock of an (s, Q) policy with Poisson demands of a
    rate (each year) over lead times (the nodes and weights of a quadrature), and the
    demands that wait and the share of the time without stock (see `_get_backorders`).

    The fill rate (Eq. 6) and the mean stock (Eq. 7) are those of the study, each kept at
    least 0, but for what these leave out: the fill rate of orders of one, and the stock
    if orders are only made once demands wait, or of one, are those of the distribution of
    the demands.
    """
    waiting, empty = _get_backorders(order, reorder, rate, times, weights)
    stock = order / 2 + reorder - rate * float(weights @ times) + 0.5
    if order == 1:
        return 1 - empty, max(stock + waiting, 0.0), waiting, empty
    if reorder < 0:
        stock += waiting
    shortage = float(
        weights @ get_shortage(max(reorder, 0), rate * times) - min(reorder, 0)
    )
    return max(0.0, 1 - shortage / order), max(0.0, stock), waiting, empty


def get_parking_times(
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
    nodes, weights = _get_nodes("legendre")
    times = transfers.flight + spacing * (i[:, None] - 1 + (nodes + 1) / 2)
    return times.ravel(), (shares[:, None] * weights / 2).ravel()


class MeanStocks(NamedTuple):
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


def get_aging_stocks(
    chain: SupplyChain,
    policy: SparesPolicy,
    repaired: float,
    transfers: ParkingTransfers | None,
) -> MeanStocks:
    """
    Gets the mean stocks of a constellation whose spares fail as they wait: those of the
    planes depend on the lead times from the parking orbits, which depend on the spares
    that the planes order, to replace also those that failed, and are found by
    iteration.
    """
    aging, count = chain.spare_failure_rate, policy.parking_orbits
    replaced = chain.plane_failures * (1 - repaired)
    ground_times = _get_launch_times(
        chain, policy.order if transfers is None else policy.parking_order
    )
    launch = chain.procurement_years, chain.launch_wait_years
    plane = AgingStock(
        lowest=policy.reorder + 1,
        order=policy.order,
        demand=chain.plane_failures,
        aging=aging,
        repaired=chain.plane_failures * repaired,
        extra=int(-30 / math.log(repaired)) if repaired > 0 else 0,
    )

    def get_stocks(sent: float) -> MeanStocks:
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
            lead_times = times, weights = get_parking_times(transfers, count, fill)
            # (as those sent fail on the way)
            drifting = sent * float(weights @ -np.expm1(-aging * times)) / aging
        levels, shares = plane.get_levels(
            *lead_times, launch if transfers is None else None
        )
        plane_stock = float(shares @ np.maximum(levels, 0))
        return MeanStocks(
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


def get_mean(value: float | Delay) -> float:
    """Gets the mean of a time of a policy (years)."""
    return value.mean if isinstance(value, Delay) else float(value)


def get_repairs(servicing: ServicingPolicy | None) -> tuple[float, float]:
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
    lead = get_mean(servicing.travel_years) + get_mean(servicing.service_years)
    return repaired, lead


def get_plane_stocks(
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
    return _get_echelon(policy.order, policy.reorder, rate, times, weights)[:3]


def get_mean_stocks(
    chain: SupplyChain,
    policy: SparesPolicy,
    repaired: float,
    transfers: ParkingTransfers | None,
) -> MeanStocks:
    """
    Gets the mean stocks of a constellation whose spares do not fail, by the expected
    shortages of their orders (Eqs. 5 to 7).
    """
    replaced = chain.plane_failures * (1 - repaired)
    times, weights = _get_launch_times(chain, policy.order)
    fill, parking_stock, outage = 1.0, 0.0, 0.0
    if transfers is not None:
        times, weights = _get_launch_times(chain, policy.parking_order)
        # (the orders of planes of each parking orbit)
        rate = replaced * chain.planes / policy.order / policy.parking_orbits
        fill, orders, _, outage = _get_echelon(
            policy.parking_order, policy.parking_reorder, rate, times, weights
        )
        parking_stock = orders * policy.order  # satellites
        times, weights = get_parking_times(transfers, policy.parking_orbits, fill)
    lead = float(weights @ times)
    plane_fill, plane_stock, shortage = get_plane_stocks(
        chain, policy, repaired, times, weights
    )
    return MeanStocks(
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


def get_metrics(  # pylint: disable=too-many-arguments
    chain: SupplyChain,
    costs: SparesCost,
    stocks: MeanStocks,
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
