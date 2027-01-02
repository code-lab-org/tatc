"""
The constellations whose spares are evaluated (see `evaluate_spares`): their failures and
launches (`SupplyChain`), the costs of their spares (`SparesCost`), the transfers of
spares from parking orbits to their planes, and the metrics of their policies
(`SparesMetrics`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field, fields

from ....sizing import compute_propellant_mass, compute_transfer_delta_v
from ..cost import LaunchCost
from ..parking import get_parking_drift
from .._counts import set_counts
from ..resupply import SparesPolicy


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
