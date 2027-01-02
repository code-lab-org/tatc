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

from collections.abc import Callable, Sequence
from typing import Any

import numpy as np
import pandas as pd

from ...nodes import Infeasible, Integer, Real
from ...space import DesignSpace
from ...values import Scope
from ..resupply import SparesPolicy
from ..servicing import ServicingPolicy
from ._simulation import SparesSimulation, get_warmup
from ._steady_state import get_aging_stocks, get_mean_stocks, get_metrics, get_repairs
from .chain import SparesCost, SparesMetrics, SupplyChain, get_parking_transfers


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

    Orders of one (`SparesPolicy.order`, or `parking_order` of a parking orbit) have the
    exact fill rates and stocks of Poisson failures, where the study's equations have far
    fewer spares: an order may arrive before one placed sooner, so that only the mean lead
    time matters (Palm's theorem). Larger orders are still taken to arrive in turn. Their
    fill rates are thus too low if the wait for a launch is random and longer than the
    time between orders: simulate such policies (see `simulate_spares`).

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
    repaired, repair_years = get_repairs(servicing)
    transfers = get_parking_transfers(chain, policy) if policy.parking_orbits else None
    if chain.spare_failure_rate > 0:
        stocks = get_aging_stocks(chain, policy, repaired, transfers)
    else:
        stocks = get_mean_stocks(chain, policy, repaired, transfers)
    mass = chain.dry_mass + (0.0 if transfers is None else transfers.propellant)
    price = costs.price_launch(policy.launch_size, mass)
    return get_metrics(
        chain,
        costs,
        stocks,
        lambda satellites: price * satellites / policy.launch_size,
        transfers=transfers,
        parking_orbits=policy.parking_orbits,
        repaired=repaired,
        repair_years=repair_years,
    )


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
    repaired, repair_years = get_repairs(servicing)
    if warmup_years is None:
        warmup_years = get_warmup(chain, policy, years, repair_years)
    rng = np.random.default_rng(seed)
    records = [
        SparesSimulation(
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
