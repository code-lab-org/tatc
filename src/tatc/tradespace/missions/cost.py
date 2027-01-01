"""
Life-cycle cost of constellations for trade studies: the development,
production, launch, and operations of the satellites of a deployment (see
`DeploymentSchedule`), with learning in production, replacements over the
mission, and spares, dated for their present value and annual costs.

TAT-C does not include cost-estimating relationships, whose common forms are
restricted or need calibration to an organization's experience: the costs of
each type of satellite (such as the satellites of each payload) and of
launches and operations are given, as values or functions of a design (such
as a mass-based relationship, as a `MissionPlan` of each design sizes them),
in a currency of the user's choice and constant-year amounts. Cost risk
enters as uncertain growth factors (see `CostModel.estimate`), drawn for
each replicate like other uncertain parameters, so that statistics of the
cost over replicates (such as a 0.7 `Quantile`) are objectives or
requirements: of every cost, of each element, or of each element of each
type of satellite.

The costs of a type of satellite may also be the sum of those of its
components (such as its bus and instruments, see `Component`), each with an
uncertain growth by its maturity (such as a `Triangular` distribution, wider
for new components than for existing ones), correlated between the
components (`CostModel.correlation`), as in formal risk assessments of cost
estimates. Their growth is drawn from scores of the components and a common
score (`CostModel.draw`), uncertain parameters of the design space
(`risk_space`) that common random numbers give alike to every design of a
replicate: designs that share a component share its growth, so that the
costs of designs are correlated by what they share (as in M. W. Maier, K.
L. Yeakel, and E. B. Wendoloski, "Cost Variance Analysis in Constellation
Architecture Studies," IEEE Systems Journal 17(2), 2023), and comparisons
between them (such as the probability that one costs more than another, see
`exceedance`) see the differences of their costs.

A deployment dates the costs: development of each type of satellite (and
of each later block of its production, see `SatelliteCost.block_size`),
production of its satellites, launches, replacements, operations from
launch to the end of the mission, and the ground segment (its stations, and
antennas leased by the contacts of the satellites operating, see
`GroundCost`), so that each design's costs follow from
its satellites and planes. The costs of a constellation sustained after the
end of its mission (such as of an operational program over the period of a
study, see `DeploymentSchedule`) are those incurred by the end, which count
the units in production then by the share produced. The dated costs give
the present value of the cost at a discount rate, and the cost of each year
(such as its peak, for annual budgets)::

    def evaluate(satellites, design):
        deployment = SCHEDULE.plan(design.layout, kind=design.payload)
        cost = MODEL.estimate(deployment, growth={"development": design.growth})
        return cost.metrics()

(as an `ObservationStudy` with a `MissionPlan` does for each design).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import math
import numbers
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any, Literal

import numpy as np
import pandas as pd

from ..._core.time import to_utc_timestamp
from ...constants import JULIAN_YEAR_S
from .deployment import Deployment
from ._per_type import per_type
from .events import count_launches
from .mission import MissionHistory
from .resupply import JointResupply
from ..nodes import Uncertain
from ..space import DesignSpace
from ..values import is_number

ELEMENTS = ("development", "production", "launch", "operations", "ground")
"""The elements of the cost of a constellation."""

_PATH_CHARACTERS = (".", "[", "]")
"""Characters of the paths of values of designs, which names of scores lack."""

COMMON = "common"
"""The name of the common score of the growth of components (see
`CostModel.draw`), which no component may have."""


@dataclass(frozen=True)
class Triangular:
    """
    A triangular distribution of the growth of a cost, from `low` to `high`
    and most likely `mode` (by default 1, the estimate), such as of a
    component of a given maturity: wider and skewed further up for new
    components than for existing ones. For example, formal risk assessments
    of satellites have used growths from 0.827 to 2.274 for new components,
    0.904 to 1.708 for modified ones, and 0.981 to 1.140 for existing ones
    (M. W. Maier, K. L. Yeakel, and E. B. Wendoloski, "Cost Variance Analysis
    in Constellation Architecture Studies," IEEE Systems Journal 17(2),
    2023, Table I): `Triangular(0.827, 2.274)`. (The mode is given by name,
    as the bounds of such tables are, unlike the arguments of
    `Uncertain.triangular`, which are in order of value.)

    Args:
        low (float): The lowest growth.
        high (float): The highest growth.
        mode (float): The most likely growth.
    """

    low: float
    high: float
    _: dataclasses.KW_ONLY
    mode: float = 1.0

    def __post_init__(self):
        if not 0 <= self.low <= self.mode <= self.high or self.low == self.high:
            raise ValueError("growth must satisfy 0 <= low <= mode <= high, low < high")

    def mean(self) -> float:
        """
        Gets the mean growth.

        Returns:
            float: the mean
        """
        return (self.low + self.mode + self.high) / 3

    def std(self) -> float:
        """
        Gets the standard deviation of the growth.

        Returns:
            float: the standard deviation
        """
        a, b, c = self.low, self.mode, self.high
        return math.sqrt((a * a + b * b + c * c - a * b - a * c - b * c) / 18)

    def ppf(self, q: float) -> float:
        """
        Gets the quantile of the growth at a probability (the inverse of its
        cumulative distribution).

        Args:
            q (float): The probability, in [0, 1].

        Returns:
            float: the growth
        """
        low, mode, high = self.low, self.mode, self.high
        split = (mode - low) / (high - low)
        if q <= split:
            return low + math.sqrt(q * (high - low) * (mode - low))
        return high - math.sqrt((1 - q) * (high - low) * (high - mode))


@dataclass(frozen=True)
class Component:
    """
    A component of a type of satellite (such as its bus, an instrument, or
    its software), whose costs of development and of its first unit grow by
    the same factor: a number, or a distribution (an object with methods
    `ppf` and `mean`, such as `Triangular`). A component's growth is drawn
    from the distribution by its score (see `CostModel.draw`), and is
    otherwise the mean of the distribution, so that estimates without drawn
    growth are expected costs.

    Components are identified by name: those of the same name draw the same
    score, in every type of satellite and design (such as an instrument
    that several types carry), and the types of satellites of a cost model
    that carry a component develop it once (see `CostModel.estimate`).

    Args:
        name (str): The name.
        development (float): The nonrecurring cost.
        first_unit (float): The recurring cost of the first unit.
        growth (Any): The growth factor of its costs, or its distribution.
    """

    name: str
    development: float = 0.0
    first_unit: float = 0.0
    growth: Any = 1.0

    def __post_init__(self):
        if not isinstance(self.name, str) or not self.name:
            raise ValueError("a component needs a name")
        if self.development < 0 or self.first_unit < 0:
            raise ValueError("costs must not be negative")
        if is_number(self.growth):
            if self.growth < 0:
                raise ValueError("growth must not be negative")
        elif not (hasattr(self.growth, "ppf") and hasattr(self.growth, "mean")):
            raise TypeError(
                "growth must be a number or a distribution with methods ppf and mean"
            )

    @property
    def uncertain(self) -> bool:
        """bool: Whether its growth is drawn from a distribution."""
        return not is_number(self.growth)

    @property
    def factor(self) -> float:
        """float: Its growth factor (or the mean of its distribution)."""
        if self.uncertain:
            return float(self.growth.mean())
        return float(self.growth)


@dataclass(frozen=True)
class SatelliteCost:
    """
    The cost of a type of satellite (bus and payload): a nonrecurring
    `development` cost, and the recurring cost of its units, from that of
    the first (`first_unit`, the theoretical first unit) by a learning curve:
    unit `k` costs `first_unit * k ** log2(learning_rate)`, so that each
    doubling of the units built costs `learning_rate` times as much per unit
    (typically 0.85 to 0.95 for satellites, 1 for no learning). With the
    cumulative-average curve (Wright's, `learning_curve="cumulative"`), the
    average cost of the first `n` units is `first_unit * n **
    log2(learning_rate)` instead, so that `n` units cost `first_unit * n **
    (1 + log2(learning_rate))`, which learns faster than the unit curve
    (Crawford's) of the same rate.

    The costs may also be, or include, those of its components (such as its
    bus and instruments, see `Component`), each with its growth: the costs
    of the type are its own and those of its components, grown by their
    factors (`total_development` and `total_first_unit`, of the type
    alone). The growths of components may be correlated (when drawn, see
    `CostModel.correlation`).

    Satellites may be produced in blocks of `block_size` units, each block
    after the first a new design of the type (as its components become
    obsolete over a long mission of replacements): its development is
    repeated (a share of it, `redevelopment`, 1 for a full redesign) before
    its first unit is produced, and the learning curve restarts with its
    first unit, so that a type replaced over decades costs the development
    and first units of each block (as in M. W. Maier, K. L. Yeakel, and E.
    B. Wendoloski, "Cost Variance Analysis in Constellation Architecture
    Studies," IEEE Systems Journal 17(2), 2023). Smaller blocks cost more
    developments and first units for the same satellites.

    Args:
        development (float): The nonrecurring cost (besides that of its
            components).
        first_unit (float): The recurring cost of the first unit (besides
            that of its components).
        learning_rate (float): The learning rate, in (0, 1].
        learning_curve (str): `"unit"` (default) or `"cumulative"` (the
            cumulative average).
        components (Sequence[Component]): The components, if any, of
            distinct names.
        block_size (int | None): The units of each block of production, or
            `None` for one block of every unit.
        redevelopment (float): The share of the development (with that of
            its components, `total_development`) repeated for each block
            after the first.
    """

    development: float = 0.0
    first_unit: float = 0.0
    learning_rate: float = 1.0
    learning_curve: Literal["unit", "cumulative"] = "unit"
    components: Sequence[Component] = ()
    block_size: int | None = None
    redevelopment: float = 1.0

    def __post_init__(self):
        if not 0 < self.learning_rate <= 1:
            raise ValueError("learning_rate must be in (0, 1]")
        if self.learning_curve not in ("unit", "cumulative"):
            raise ValueError("learning_curve must be 'unit' or 'cumulative'")
        if self.development < 0 or self.first_unit < 0:
            raise ValueError("costs must not be negative")
        if self.block_size is not None and (
            isinstance(self.block_size, bool)
            or not isinstance(self.block_size, numbers.Integral)
            or self.block_size < 1
        ):
            raise ValueError("block_size must be a positive integer (or None)")
        if self.redevelopment < 0:
            raise ValueError("redevelopment must not be negative")
        components = tuple(self.components)
        if not all(isinstance(c, Component) for c in components):
            raise TypeError("components must be Components")
        names = [c.name for c in components]
        if len(set(names)) < len(names):
            raise ValueError(
                "the components of a type of satellite need distinct names"
            )
        object.__setattr__(self, "components", components)

    @property
    def total_development(self) -> float:
        """float: The nonrecurring cost, with those of its components grown
        by their factors (of the type alone: types that share a component
        develop it once, see `CostModel.estimate`)."""
        return self.development + sum(c.development * c.factor for c in self.components)

    @property
    def total_first_unit(self) -> float:
        """float: The recurring cost of the first unit, with those of its
        components grown by their factors."""
        return self.first_unit + sum(c.first_unit * c.factor for c in self.components)

    def production(self, units: int) -> float:
        """
        Gets the recurring cost of building units (the sum of the costs of
        units 1 to `units` on the learning curve, from `total_first_unit`,
        which restarts with each block).

        Args:
            units (int): The number of units.

        Returns:
            float: the cost
        """
        if units <= 0:
            return 0.0
        exponent = math.log2(self.learning_rate)
        size = units if self.block_size is None else int(self.block_size)
        full, rest = divmod(units, size)

        def curve(count: int) -> float:
            if self.learning_curve == "cumulative":
                return float(count ** (1 + exponent)) if count > 0 else 0.0
            return float(np.sum(np.arange(1, count + 1) ** exponent))

        blocks = full * curve(size) if full > 0 else 0.0
        return float(self.total_first_unit * (blocks + curve(rest)))

    def blocks(self, units: int) -> int:
        """
        Gets the number of blocks of production that building units starts.

        Args:
            units (int): The number of units.

        Returns:
            int: the blocks (1 for any units without a block size)
        """
        if units <= 0:
            return 0
        if self.block_size is None:
            return 1
        return -(-units // int(self.block_size))


@dataclass(frozen=True)
class LaunchCost:
    """
    The cost of launches: of each launch of a deployment (dedicated
    launches, see `DeploymentSchedule` for their capacity), and prices per
    satellite and per kg (as of rideshares). Give the fields of the launch
    service of a study and leave the others zero.

    Args:
        per_launch (float): The cost of a launch.
        per_satellite (float): The cost of launching each satellite.
        per_kg (float): The cost of launching each kg of satellite.
    """

    per_launch: float = 0.0
    per_satellite: float = 0.0
    per_kg: float = 0.0

    def price(
        self, satellites: int, mass: float = 0.0, *, shared: bool = False
    ) -> float:
        """
        Prices a launch: the cost of the launch, unless it shares a vehicle
        whose cost is already paid (see `Launch.vehicle`), and of each of
        its satellites and their mass.

        Args:
            satellites (int): The satellites of the launch.
            mass (float): The mass of each satellite (kg).
            shared (bool): Whether the launch shares a vehicle already paid.

        Returns:
            float: the cost of the launch
        """
        vehicle = 0.0 if shared else self.per_launch
        return vehicle + satellites * (self.per_satellite + self.per_kg * mass)


@dataclass(frozen=True)
class OperationsCost:
    """
    The cost of operating a constellation: a fixed cost per year (such as
    the mission operations center), a cost per satellite and year, a
    cost of each satellite moved by a reconfiguration (see
    `Stage.reconfigure`), when it starts to move, and the costs of servicing
    satellites in orbit (see `RestorationPolicy.servicing`): of each repair and each
    refueling, when its servicer starts to travel (also if it is then no longer
    needed), and of each of a number of servicers, when they are available.

    Args:
        per_year (float): The fixed cost of each year.
        per_satellite_year (float): The cost of each satellite in each year.
        per_move (float): The cost of moving each satellite.
        per_repair (float): The cost of repairing a satellite in orbit.
        per_refuel (float): The cost of refueling a satellite in orbit.
        per_servicer (float): The cost of each servicer, with its development and its
            launch.
    """

    per_year: float = 0.0
    per_satellite_year: float = 0.0
    per_move: float = 0.0
    per_repair: float = 0.0
    per_refuel: float = 0.0
    per_servicer: float = 0.0


@dataclass(frozen=True)
class GroundCost:  # pylint: disable=too-many-instance-attributes
    """
    The cost of a ground segment: the stations a mission builds and
    operates, and the antennas it leases (such as of a ground station
    service, priced by the minute or the pass of contact). Its development
    (a fixed cost, such as a control center or a first station, and that of
    each station) is spread with the satellites' development (from the
    start of development to the end of that of the first type of
    satellite), and its operations (a fixed cost a year, and that of each
    station) over the mission. Leased antennas are paid for each satellite
    operating, by the cost of its contacts in a year (see `lease_rate`, from
    the contacts of `collect_downlinks`), so that a deployment's leases grow
    with its satellites, and their licenses (such as with each leased
    station) are paid for each satellite launched. The stations are those of
    a design (such as a value of the design space, read by a function of the
    design that gives its cost model), so that they are a decision of costs
    as well as of latency. The costs of a ground station service (its
    integration, setup, licenses, monthly fees, and contacts) are those of
    `GroundCost.from_services`.

    Stations may also be staged: built only if (and when) a stage of the
    deployment is decided (see `Stage`, such as a stage without planes
    whose rule is a `Threshold` of a partner's defection), developed over
    `build_years` from the decision and then operated, so that a
    contingency is designed (and priced in the scenarios that need it, see
    `Economics.scenarios`) rather than assumed.

    Args:
        stations (int): The stations built.
        development (float): The fixed cost of developing the ground
            segment.
        per_station (float): The cost of developing each station.
        per_year (float): The fixed cost of operating the ground segment
            each year.
        per_station_year (float): The cost of operating each station each
            year.
        lease_per_satellite_year (float): The cost of the leased contacts
            of each satellite operating, each year.
        license_per_satellite (float): The cost of the licenses of each
            satellite launched (such as with each leased station), paid at
            its launch.
        staged (Mapping[int, int] | None): The stations built at the
            decision of each stage (by its index in the deployment's
            stages), if any, at the costs of each station.
        build_years (float): The time to build staged stations, from the
            decision of their stage.
    """

    stations: int = 0
    development: float = 0.0
    per_station: float = 0.0
    per_year: float = 0.0
    per_station_year: float = 0.0
    lease_per_satellite_year: float = 0.0
    license_per_satellite: float = 0.0
    staged: Mapping[int, int] | None = None
    build_years: float = 0.0

    def __post_init__(self):
        if self.stations < 0:
            raise ValueError("stations must be non-negative")
        if any(count < 0 or index < 0 for index, count in (self.staged or {}).items()):
            raise ValueError("staged stations must be non-negative, of stages")
        if self.build_years < 0:
            raise ValueError("build_years must not be negative")

    @classmethod
    def from_services(
        cls, costs: pd.DataFrame, satellites: int, **fields: Any
    ) -> GroundCost:
        """
        Gets the cost of a ground segment of leased stations from the costs
        of the ground station services of a network (see
        `price_ground_services`, for the satellites of its contacts): the
        providers' integration and the stations' setup as its development,
        the stations' monthly fees as its operations, and the licenses and
        contacts of each satellite (as the satellites operating and
        launched grow, so do they).

        Args:
            costs (pandas.DataFrame): The costs of the services (see
                `price_ground_services`).
            satellites (int): The satellites of the contacts priced.
            **fields: Other fields of the cost (such as of stations built).

        Returns:
            GroundCost: the cost of the ground segment

        Raises:
            ValueError: if there are no satellites, or a field is given that
                the services set.
        """
        if satellites <= 0:
            raise ValueError("expected the satellites of the contacts")
        totals = costs[
            ["integration", "setup", "licenses", "fees_per_year", "usage_per_year"]
        ].sum()
        values = {
            "development": float(totals["integration"] + totals["setup"]),
            "per_year": float(totals["fees_per_year"]),
            "license_per_satellite": float(totals["licenses"] / satellites),
            "lease_per_satellite_year": float(totals["usage_per_year"] / satellites),
        }
        given = sorted(set(values) & set(fields))
        if given:
            raise ValueError(f"the services set the fields {given}")
        return cls(**values, **fields)


def lease_rate(
    contacts: pd.DataFrame,
    start: Any,
    end: Any,
    *,
    per_minute: float = 0.0,
    per_pass: float = 0.0,
    minimum_minutes: float = 0.0,
    satellites: int | None = None,
) -> float:
    """
    Gets the cost of leased antennas for each satellite and year (see
    `GroundCost.lease_per_satellite_year`): of every contact of the
    satellites in a period (such as of `collect_downlinks` with the leased
    stations), priced by the minute (each contact billed at least
    `minimum_minutes`) and by the pass, divided by the satellites and the
    years of the period.

    Args:
        contacts (pandas.DataFrame): The contacts: the `start` and `end` of
            each, and its `satellite` (unless `satellites` is given).
        start (datetime.datetime): The start of the period of the contacts.
        end (datetime.datetime): The end of the period of the contacts.
        per_minute (float): The price of each minute of contact.
        per_pass (float): The price of each contact.
        minimum_minutes (float): The least minutes billed for a contact.
        satellites (int | None): The satellites of the contacts, or `None`
            for those that have contacts.

    Returns:
        float: the cost of each satellite and year

    Raises:
        ValueError: if the period is empty, or there are no satellites.
    """
    years = (pd.Timestamp(end) - pd.Timestamp(start)).total_seconds() / JULIAN_YEAR_S
    if years <= 0:
        raise ValueError("the period of the contacts must have a duration")
    if satellites is None:
        satellites = int(contacts["satellite"].nunique()) if len(contacts) else 0
    if satellites <= 0:
        raise ValueError("expected the satellites of the contacts")
    if len(contacts) == 0:
        return 0.0
    minutes = (
        pd.to_datetime(contacts["end"]) - pd.to_datetime(contacts["start"])
    ).dt.total_seconds().to_numpy(dtype=float) / 60
    billed = np.maximum(minutes, minimum_minutes)
    total = per_minute * billed.sum() + per_pass * len(billed)
    return float(total / satellites / years)


@dataclass(frozen=True)
class GroundServicePrices:
    """
    The prices of a ground station service (ground station as a service,
    GSaaS) of a provider (see `price_ground_services`): an integration of
    the mission with the provider, the setup and monthly fee of each station
    leased (paid whether or not it is used), a license of each satellite at
    each station, and the contacts, priced by the minute (each billed at
    least `minimum_minutes`) or by the pass. Prices of a station may differ
    from those of others of its provider (see `price_ground_services`).

    Args:
        integration (float): The cost of integrating with the provider (once).
        setup (float): The cost of setting up each station (once).
        per_month (float): The fee of each station each month.
        license (float): The license of each satellite at each station
            (once).
        per_minute (float): The price of each minute of contact.
        per_pass (float): The price of each contact.
        minimum_minutes (float): The least minutes billed for a contact.
    """

    integration: float = 0.0
    setup: float = 0.0
    per_month: float = 0.0
    license: float = 0.0
    per_minute: float = 0.0
    per_pass: float = 0.0
    minimum_minutes: float = 0.0

    def __post_init__(self):
        if any(value < 0 for value in dataclasses.astuple(self)):
            raise ValueError("the prices must not be negative")


def _get_station_prices(
    stations: Mapping[str, Any] | Sequence[str],
    prices: GroundServicePrices | Mapping[Any, GroundServicePrices],
) -> pd.DataFrame:
    """
    Gets the provider and prices of each leased station (see
    `price_ground_services`).
    """
    if isinstance(stations, Mapping):
        providers = dict(stations)
    elif isinstance(stations, str):
        raise TypeError("expected a sequence or mapping of stations")
    else:
        providers = {name: None for name in stations}
    rows = []
    for name, provider in providers.items():
        if isinstance(prices, GroundServicePrices):
            price = prices
        elif name in prices:
            price = prices[name]
        elif provider in prices:
            price = prices[provider]
        else:
            raise ValueError(f"no prices of station {name!r} (of {provider!r})")
        rows.append({"station": name, "provider": provider, **vars(price)})
    columns = ["station", "provider", *vars(GroundServicePrices())]
    return pd.DataFrame(rows, columns=columns)


def price_ground_services(
    contacts: pd.DataFrame,
    start: Any,
    end: Any,
    stations: Mapping[str, Any] | Sequence[str],
    prices: GroundServicePrices | Mapping[Any, GroundServicePrices],
    *,
    licenses: Literal["contacted", "all"] = "contacted",
    satellites: Sequence[str] | None = None,
) -> pd.DataFrame:
    """
    Prices the ground station services of a network of leased stations for
    the contacts of satellites in a period (such as of `collect_downlinks`,
    or those scheduled by `tatc.analysis.schedule_contacts`, which uses the
    contacts it schedules), by provider: its costs once (the integration of
    each provider with stations, the setup of each station, and the licenses
    of satellites at stations) and each year (the monthly fees of each
    station, and its contacts in the period scaled to a year), as Eddy, Ho,
    and Kochenderfer (2025) price a network. `GroundCost.from_services`
    gives the cost of the ground segment of a mission.

    Args:
        contacts (pandas.DataFrame): The contacts: the `start`, `end`,
            `satellite`, and `ground_station` of each (those of other
            stations, and outside the period, are ignored, and those that
            cross an edge of the period are priced for their minutes within
            it).
        start (datetime.datetime): The start of the period of the contacts.
        end (datetime.datetime): The end of the period of the contacts.
        stations (Mapping[str, Any] | Sequence[str]): The leased stations:
            their names, or the provider of each by name.
        prices (GroundServicePrices | Mapping[Any, GroundServicePrices]):
            The prices of every station, or of each provider (or station) by
            name, a station's own over its provider's.
        licenses (str): The licenses of each satellite: at the stations it
            contacts (`"contacted"`), or at every station (`"all"`).
        satellites (Sequence[str] | None): The satellites licensed at every
            station (with `"all"`), or `None` for those of the contacts.

    Returns:
        pandas.DataFrame: a row of each provider (indexed by `provider`,
            `None` for stations without one), with its `stations`,
            `licensed` (pairs of satellite and station), `contacts`,
            `minutes`, and costs: `integration`, `setup`, `licenses`,
            `fees_per_year`, `usage_per_year`, `once` (the sum of the
            first three), and `per_year` (the sum of the last two)

    Raises:
        ValueError: if the period is empty, a station has no prices, or
            licenses are not `"contacted"` or `"all"`.
    """
    begin, stop = to_utc_timestamp(start), to_utc_timestamp(end)
    years = (stop - begin).total_seconds() / JULIAN_YEAR_S
    if years <= 0:
        raise ValueError("the period of the contacts must have a duration")
    if licenses not in ("contacted", "all"):
        raise ValueError(f"licenses must be 'contacted' or 'all', not {licenses!r}")
    table = _get_station_prices(stations, prices).set_index("station")
    # the contacts of the stations during the period, clipped to it
    starts = pd.to_datetime(contacts["start"], utc=True)
    ends = pd.to_datetime(contacts["end"], utc=True)
    inside = contacts["ground_station"].isin(table.index) & (ends > begin)
    inside &= starts < stop
    used = contacts[inside]
    minutes = (
        ends[inside].clip(upper=stop) - starts[inside].clip(lower=begin)
    ).dt.total_seconds().to_numpy(dtype=float) / 60
    price = table.loc[used["ground_station"]]
    billed = np.maximum(minutes, price["minimum_minutes"].to_numpy())
    usage = (
        pd.DataFrame(
            {
                "station": used["ground_station"].to_numpy(),
                "contacts": 1,
                "minutes": minutes,
                "usage": price["per_minute"].to_numpy() * billed
                + price["per_pass"].to_numpy(),
            }
        )
        .groupby("station")[["contacts", "minutes", "usage"]]
        .sum()
    )
    if licenses == "all":
        names = contacts["satellite"].unique() if satellites is None else satellites
        table["licensed"] = len(pd.unique(np.asarray(names, dtype=object)))
    else:
        table["licensed"] = (
            used.groupby("ground_station")["satellite"].nunique().reindex(table.index)
        )
    table = table.join(usage).fillna({"licensed": 0, "contacts": 0, "minutes": 0})
    table = table.fillna({"usage": 0.0})
    table["licenses"] = table["license"] * table["licensed"]
    table["fees_per_year"] = table["per_month"] * 12
    table["usage_per_year"] = table["usage"] / years
    table["stations"] = 1
    table["provider"] = table["provider"].astype(object)
    grouped = table.groupby("provider", dropna=False, sort=True)
    costs = grouped[
        [
            "stations",
            "licensed",
            "contacts",
            "minutes",
            "setup",
            "licenses",
            "fees_per_year",
            "usage_per_year",
        ]
    ].sum()
    costs.insert(4, "integration", grouped["integration"].max())
    costs[["licensed", "contacts"]] = costs[["licensed", "contacts"]].astype(int)
    costs["once"] = costs["integration"] + costs["setup"] + costs["licenses"]
    costs["per_year"] = costs["fees_per_year"] + costs["usage_per_year"]
    # (the group of stations without providers is `None`, not NaN)
    costs.index = pd.Index(
        [None if pd.isna(name) else name for name in costs.index],
        dtype=object,
        name="provider",
    )
    return costs


def _spread(
    amount: float, begin: float, end: float, until: float = math.inf
) -> list[tuple[float, float]]:
    """
    Spreads an amount evenly from `begin` to `end` (years), in parts within
    the years from the start of development (so that each falls in its year
    of `CostEstimate.annual`), each dated at its middle (or at `begin`, if it
    has no duration), the parts before `until` (the end of a sustained
    mission).
    """
    if end <= begin:
        return [(begin, amount)] if begin < until else []
    flows = []
    time, stop = begin, min(end, until)
    while time < stop - 1e-12:
        step = min(math.floor(time + 1e-9) + 1 - time, stop - time)
        flows.append((time + step / 2, amount * step / (end - begin)))
        time += step
    return flows


@dataclass
class CostEstimate:
    """
    An estimate of the life-cycle cost of a constellation (see
    `CostModel.estimate`).
    """

    development: float = 0.0
    """float: The nonrecurring cost of the types of satellites."""
    production: float = 0.0
    """float: The recurring cost of the units built."""
    launch: float = 0.0
    """float: The cost of launches."""
    operations: float = 0.0
    """float: The cost of operations."""
    ground: float = 0.0
    """float: The cost of the ground segment (see `GroundCost`)."""
    units: dict[Any, int] = field(default_factory=dict)
    """dict: The units built of each type of satellite, by type (`None` for
    the satellites of a deployment of one type without a type), including
    replacements and spares, and those in production at the end of a
    sustained mission."""
    launches: int = 0
    """int: The launches (including those that fail)."""
    flows: list[tuple[float, str, float]] = field(default_factory=list)
    """list: The dated costs: the time (years from the start of
    development), element, and amount of each."""
    present: dict[str, float] = field(default_factory=dict)
    """dict: The present value of each element."""
    blocks: dict[Any, int] = field(default_factory=dict)
    """dict: The blocks of production of each type of satellite, by type
    (see `units` and `SatelliteCost.block_size`)."""

    @property
    def total(self) -> float:
        """float: The total cost."""
        return (
            self.development
            + self.production
            + self.launch
            + self.operations
            + self.ground
        )

    @property
    def present_value(self) -> float:
        """float: The present value of the total cost."""
        return float(sum(self.present.values()))

    def annual(self) -> pd.DataFrame:
        """
        Gets the cost of each year (from the start of development), by
        element and in total.

        Returns:
            pandas.DataFrame: a row per year, a column per element, and the
                `total`
        """
        if len(self.flows) == 0:
            return pd.DataFrame(columns=[*ELEMENTS, "total"])
        # summed with numpy, as a pivot table is slow for the metrics of
        # each evaluation of a study
        times, elements, amounts = zip(*self.flows)
        years = np.floor(np.asarray(times, dtype=float)).astype(int)
        first = int(years.min())
        columns = {element: k for k, element in enumerate(ELEMENTS)}
        rows = [k for k, element in enumerate(elements) if element in columns]
        table = np.zeros((int(years.max()) - first + 1, len(ELEMENTS) + 1))
        np.add.at(
            table,
            (years[rows] - first, [columns[elements[k]] for k in rows]),
            np.nan_to_num(np.asarray(amounts, dtype=float)[rows]),
        )
        table[:, -1] = table[:, :-1].sum(axis=1)
        return pd.DataFrame(
            table,
            index=pd.RangeIndex(first, first + len(table), name="year"),
            columns=pd.Index([*ELEMENTS, "total"], name="element"),
        )

    def metrics(self) -> dict[str, float]:
        """
        Gets the cost as metrics of an evaluation (see `Study`): the total
        (`cost`), each element (`cost development`, `cost production`, `cost
        launch`, `cost operations`, and `cost ground`), the present value of the total
        (`cost present`), and the cost of its most expensive year (`cost peak
        annual`).

        Returns:
            dict[str, float]: the metrics
        """
        annual = self.annual()
        return {
            "cost": self.total,
            **{f"cost {element}": getattr(self, element) for element in ELEMENTS},
            "cost present": self.present_value,
            "cost peak annual": (
                float(annual["total"].max()) if len(annual) > 0 else 0.0
            ),
        }


Growth = float | Mapping[str, float | Mapping[Any, float]]
"""Growth factors of costs: one for every element, or by element (see
`ELEMENTS`, others 1), and of development, production, and launches, by
type of satellite (a mapping of each type to its factor)."""


@dataclass(frozen=True)
class CostModel:  # pylint: disable=too-many-instance-attributes
    """
    A model of the life-cycle cost of constellations: the costs of their
    types of satellites, launches, and operations, applied to their
    deployments (see `DeploymentSchedule`), and the discount rate of their
    present value.

    A cost at time `t` (years from the start of development, which begins
    `start` years after the present) has a present value of `cost / (1 +
    discount_rate) ** (start + t)`. Costs are given in amounts of the
    present (constant-year amounts), and grow with prices at an
    `escalation_rate` (such as an inflation rate of 0.02) to their amounts
    when paid: a cost at `t` is `amount * (1 + escalation_rate) ** (start +
    t)` (in the dated costs and totals of an estimate, see `CostEstimate`),
    discounted at the (nominal) discount rate. Without escalation, as by
    default, the discount rate is a real one, of constant-year amounts.

    The growths of the components of satellites (see `Component`) may be
    correlated (when drawn, see `draw`): costs estimated together tend to be
    underestimated together, as are those of the software and management of
    a satellite whose payload costs more than estimated. A correlation of
    0.5 between the components of a satellite is commonly assumed; here, it
    is of every pair of components of the model (such as of the instruments
    of different types of satellites, estimated alike).

    Args:
        satellites (SatelliteCost | Mapping[Any, SatelliteCost]): The cost of
            the satellites, or of each type of satellite (by type). The
            components of the same name of different types must be the same
            (equal costs and growth).
        launch (LaunchCost): The cost of launches.
        operations (OperationsCost): The cost of operations.
        discount_rate (float): The annual discount rate (such as 0.03).
        start (float): The years from the present to the start of
            development.
        correlation (float): The correlation of the scores of the components
            (see `draw`), in [0, 1].
        escalation_rate (float): The annual escalation of costs (such as an
            inflation rate), from the amounts of the present.
        ground (GroundCost): The cost of the ground segment.
    """

    satellites: SatelliteCost | Mapping[Any, SatelliteCost]
    launch: LaunchCost = LaunchCost()
    operations: OperationsCost = OperationsCost()
    discount_rate: float = 0.0
    start: float = 0.0
    correlation: float = 0.0
    escalation_rate: float = 0.0
    ground: GroundCost = GroundCost()

    def __post_init__(self):
        if self.discount_rate <= -1:
            raise ValueError("discount_rate must be greater than -1")
        if self.escalation_rate <= -1:
            raise ValueError("escalation_rate must be greater than -1")
        if not 0 <= self.correlation <= 1:
            raise ValueError("correlation must be in [0, 1]")
        components: dict[str, Component] = {}
        for _, cost in self._types():
            for component in cost.components:
                if component.name == COMMON:
                    raise ValueError(
                        f"{COMMON!r} names the common score of cost risk, not a component"
                    )
                if components.setdefault(component.name, component) != component:
                    raise ValueError(
                        f"the components named {component.name!r} differ: types of "
                        + "satellites that share a component share its costs and growth"
                    )

    def discount(self, time: float) -> float:
        """
        Gets the factor of the present value of a cost at a time.

        Args:
            time (float): The time (years from the start of development).

        Returns:
            float: the factor
        """
        return float((1 + self.discount_rate) ** -(self.start + time))

    def escalation(self, time: float) -> float:
        """
        Gets the factor of the escalation of a cost from its amount of the
        present to that paid at a time (see `escalation_rate`).

        Args:
            time (float): The time (years from the start of development).

        Returns:
            float: the factor
        """
        return float((1 + self.escalation_rate) ** (self.start + time))

    def satellite_cost_of(self, kind: Any = None) -> SatelliteCost:
        """
        Gets the cost of a type of satellite.

        Args:
            kind (Any): The type, or `None` for a model of one type.

        Returns:
            SatelliteCost: the cost
        """
        if isinstance(self.satellites, SatelliteCost):
            return self.satellites
        if kind is None:
            raise ValueError("a model of several types of satellites needs a type")
        return per_type(self.satellites, kind, "cost")

    def _types(self) -> list[tuple[Any, SatelliteCost]]:
        """Gets the types of satellites: each type, and its cost."""
        if isinstance(self.satellites, SatelliteCost):
            return [(None, self.satellites)]
        return list(self.satellites.items())

    def score_names(self) -> list[str]:
        """
        Gets the names of the scores from which the growth of the components
        is drawn (see `draw`): those of the components with distributions of
        growth, after the common score (`"common"`) if they are correlated.

        Returns:
            list[str]: the names, in the order of the types and components
        """
        names = list(
            dict.fromkeys(
                component.name
                for _, cost in self._types()
                for component in cost.components
                if component.uncertain
            )
        )
        if names and self.correlation > 0:
            names.insert(0, COMMON)
        return names

    def draw(self, scores: Mapping[str, float]) -> CostModel:
        """
        Draws the growth of the costs of the components of its types of
        satellites (see `Component`) from their scores: standard normal
        values of the components and a common score (by name, see
        `score_names`), such as uncertain parameters of a design space drawn
        for each replicate (see `risk_space`). The growth of a component is
        the quantile of its distribution at the normal probability of its
        score, mixed with the common score by the correlation (ρ, see
        `correlation`): `sqrt(ρ) * score["common"] + sqrt(1 - ρ) *
        score[component]`. The growths of the components are then
        correlated (by about ρ), and a component that several types of
        satellites carry has the same growth in each.

        With common random numbers (see `Design.realize`), a component (and
        the common score) has the same score in the same replicate of every
        design, so that designs that share it share its growth: the costs of
        designs are correlated by what they share, and comparisons between
        them (such as `exceedance`) see the differences of their costs
        rather than of independent draws.

        Args:
            scores (Mapping[str, float]): The scores, by name (others are
                ignored).

        Returns:
            CostModel: the cost model, whose components have the drawn growths

        Raises:
            ValueError: if a score is missing.
        """
        names = self.score_names()
        missing = [name for name in names if name not in scores]
        if missing:
            raise ValueError(f"no scores of {missing}")
        common = float(scores[COMMON]) if COMMON in names else 0.0
        probabilities = {}
        for name in names:
            if name != COMMON:
                score = math.sqrt(self.correlation) * common + math.sqrt(
                    1 - self.correlation
                ) * float(scores[name])
                probabilities[name] = 0.5 * (1 + math.erf(score / math.sqrt(2)))
        drawn = {}
        for kind, cost in self._types():
            components = tuple(
                (
                    dataclasses.replace(
                        component,
                        growth=float(
                            component.growth.ppf(probabilities[component.name])
                        ),
                    )
                    if component.uncertain
                    else component
                )
                for component in cost.components
            )
            drawn[kind] = dataclasses.replace(cost, components=components)
        if isinstance(self.satellites, SatelliteCost):
            return dataclasses.replace(self, satellites=drawn[None])
        return dataclasses.replace(self, satellites=drawn)

    def estimate(
        self, deployment: Deployment | MissionHistory, growth: Growth = 1.0
    ) -> CostEstimate:
        """
        Estimates the life-cycle cost of a deployment (its history without
        failures, with the stages that their rules deploy and the spares of
        its policy, see `Deployment.planned`) or of a simulated mission (see
        `Deployment.simulate`), with the satellites and launches its failures
        and restorations take,
        dating its costs: the development of each type of satellite, spread
        over its development; the production of its units (including spares,
        replacements, and restorations) along its learning curve, spread over
        their production; each launch (including those that fail), when it
        flies; a fixed cost of operations over the mission; and the
        operations of each satellite while it is in orbit (operating, or a
        spare waiting); and the ground segment (see `GroundCost`): its
        development, with the satellites', its operations over the mission,
        and its leases while each satellite operates. The costs of types of
        satellites include those of their components, grown by their factors
        (drawn, see `draw`, or otherwise the means of their distributions,
        for expected costs). A
        component that several types of the deployment carry is developed
        once, with the type whose development ends first (and by its growth
        factor), and produced with each type (on its learning curve). Each
        block of production after the first (see `SatelliteCost.block_size`)
        develops its type again (a share of its development), dated over the
        type's development just before the production of its first unit.
        Every type of satellite of the deployment is developed, including a
        type whose planes are all staged (see `Stage`) and whose stages are
        never deployed: its development is the cost of the option to deploy
        them. Launches priced by mass (see `LaunchCost.per_kg`) take the
        masses of the satellites of the deployment (see
        `DeploymentSchedule.plan`, and `MissionPlan.masses`), which also
        limit the satellites of a launch.

        The costs of a sustained constellation (see `DeploymentSchedule`),
        such as of an operational program over the period of a study, are
        those incurred by the end of the mission: of each cost spread over a
        duration (the development of each type and block, and the production
        of each batch of satellites), the share before the end, so that the
        units in production at the end count by the share produced (as in M.
        W. Maier, K. L. Yeakel, and E. B. Wendoloski, "Cost Variance Analysis
        in Constellation Architecture Studies," IEEE Systems Journal 17(2),
        2023), and a later block counts the share of its development before
        the end, whether or not its first unit is in production. The units
        (and blocks) of the estimate are those whose production begins
        before the end.

        Growth factors multiply the estimate, such as uncertain parameters of
        cost growth drawn for each replicate (for example,
        `Uncertain.triangular(0.9, 1.0, 1.5)`), whose
        statistics over the replicates give the cost at a confidence level
        (such as the 0.7 `Quantile`). Factors of each type of satellite (such
        as `{"development": {"narrow": "growth_narrow", "wide":
        "growth_wide"}}` in a `MissionPlan`) are independent between types
        but shared by the designs of each type of a replicate (with common
        random numbers, see `Design.realize`), so that the costs of designs
        are correlated by the types of satellites they share. The cost of a
        launch that types share (see `JointResupply`) is split by the slots
        that each fills, to which its factor applies. Do not use
        uncertain growth in constraints of a design space, which see their
        nominal values (`NaN`).

        Args:
            deployment (Deployment | MissionHistory): The deployment (see
                `DeploymentSchedule.plan`), or a simulated mission.
            growth (float | Mapping): A growth factor of the cost, or of each
                element (`"development"`, `"production"`, `"launch"`,
                `"operations"`, or `"ground"`; others 1), and of development, production, and
                launches, of each type of satellite (a mapping of each type of
                the deployment to its factor).

        Returns:
            CostEstimate: the estimate

        Raises:
            ValueError: if growth names an unknown element, is of operations
                or the ground segment by type of satellite, or lacks a type of the deployment, or if
                launches priced by mass lack the mass of a type.
        """
        factors = _get_growth(growth)
        history = (
            deployment.planned() if isinstance(deployment, Deployment) else deployment
        )
        masses = {kind: history.masses.get(kind) for kind in history.development}
        if self.launch.per_kg > 0 and any(mass is None for mass in masses.values()):
            raise ValueError(
                "launches priced by mass require the masses of the deployment "
                + "(see DeploymentSchedule.plan and MissionPlan.masses)"
            )
        # the costs of a sustained constellation are those incurred by the end
        until = history.end if history.schedule.sustained else math.inf
        flows: list[tuple[float, str, float]] = []

        def add(
            element: str, amounts: list[tuple[float, float]], kind: Any = None
        ) -> None:
            factor = _get_factor(factors, element, kind)
            flows.extend(
                (time, element, amount * factor * self.escalation(time))
                for time, amount in amounts
            )

        estimate = CostEstimate()
        self._add_development(history, until, add)
        begun = self._add_production(history, until, add)
        estimate.units = dict(begun)
        estimate.blocks = {
            kind: self.satellite_cost_of(kind).blocks(units)
            for kind, units in begun.items()
        }
        estimate.launches = self._add_launches(history, masses, add)
        self._add_operations(history, add)
        self._add_ground(history, until, add)
        flows = [flow for flow in flows if flow[2] != 0]
        estimate.flows = sorted(flows, key=lambda flow: (flow[0], flow[1]))
        for element in ELEMENTS:
            setattr(
                estimate,
                element,
                float(sum(amount for _, kind, amount in flows if kind == element)),
            )
        times = np.array([time for time, _, _ in flows], dtype=float)
        amounts = np.array([amount for _, _, amount in flows], dtype=float)
        elements = np.array([kind for _, kind, _ in flows], dtype=object)
        present = amounts * (1 + self.discount_rate) ** -(self.start + times)
        estimate.present = {
            element: float(present[elements == element].sum()) for element in ELEMENTS
        }
        return estimate

    def _add_development(
        self, history: MissionHistory, until: float, add: Callable[..., None]
    ) -> None:
        """
        Adds the development of each type of satellite, spread over its
        development: its own, and that of the components that no type
        developed before it (in the order their developments end).
        """
        developed: set[str] = set()
        for kind, ends in sorted(history.development.items(), key=lambda item: item[1]):
            cost = self.satellite_cost_of(kind)
            amount = cost.development + sum(
                c.development * c.factor
                for c in cost.components
                if c.name not in developed
            )
            developed.update(c.name for c in cost.components)
            add("development", _spread(amount, 0.0, ends, until), kind)

    def _add_production(
        self, history: MissionHistory, until: float, add: Callable[..., None]
    ) -> dict[Any, int]:
        """
        Adds the production of each batch of satellites, on its type's
        learning curve, spread over its production, and the development of
        each later block of production, before its first unit, returning the
        units begun before `until` of each type.
        """
        built: dict[Any, tuple[int, float]] = {}  # units, and their cost
        begun: dict[Any, int] = {}
        for batch in history.production:
            cost = self.satellite_cost_of(batch.kind)
            before, spent = built.get(batch.kind, (0, 0.0))
            total = cost.production(before + batch.satellites)
            amount = total - spent
            built[batch.kind] = before + batch.satellites, total
            if batch.begin < until:
                begun[batch.kind] = begun.get(batch.kind, 0) + batch.satellites
            add(
                "production",
                _spread(amount, batch.begin, batch.end, until),
                batch.kind,
            )
            if cost.block_size is None or cost.redevelopment <= 0:
                continue
            # the development of each later block, before its first unit
            duration = history.development.get(batch.kind, 0.0)
            size = int(cost.block_size)
            pace = (batch.end - batch.begin) / batch.satellites
            for unit in range(before, before + batch.satellites):
                if unit > 0 and unit % size == 0:
                    begins = batch.begin + (unit - before) * pace
                    add(
                        "development",
                        _spread(
                            cost.redevelopment * cost.total_development,
                            begins - duration,
                            begins,
                            until,
                        ),
                        batch.kind,
                    )
        return begun

    def _add_launches(
        self,
        history: MissionHistory,
        masses: Mapping[Any, float | None],
        add: Callable[..., None],
    ) -> int:
        """
        Adds the price of each launch when it flies (of a shared launch,
        once, see `Launch.vehicle`), returning the launches. Types that share a
        launch each pay for the share of its slots that they fill.
        """
        resupply = history.deployment.policy.resupply
        joint = resupply if isinstance(resupply, JointResupply) else None
        aboard: dict[int, dict[Any, int]] = {}  # (the slots of each type)
        for launch in history.launches:
            if launch.vehicle is not None:
                slots = aboard.setdefault(launch.vehicle, {})
                size = 1 if joint is None else joint.size_of(launch.kind)
                filled = launch.satellites * size
                slots[launch.kind] = slots.get(launch.kind, 0) + filled
        paid: set[tuple[int, Any]] = set()
        for launch in history.launches:
            mass = masses.get(launch.kind) or 0.0
            share = 1.0
            if launch.vehicle is not None:
                # (with the first record of the type)
                slots = aboard[launch.vehicle]
                share = 0.0
                if (launch.vehicle, launch.kind) not in paid:
                    share = slots[launch.kind] / sum(slots.values())
                    paid.add((launch.vehicle, launch.kind))
            price = self.launch.price(launch.satellites, mass, shared=True)
            price += share * self.launch.per_launch
            add("launch", [(launch.time, price)], launch.kind)
        return count_launches(history.launches)

    def _add_operations(
        self, history: MissionHistory, add: Callable[..., None]
    ) -> None:
        """
        Adds the operations of each satellite while it is in orbit, and the
        fixed operations over the mission.
        """
        if self.operations.per_satellite_year != 0:
            # the satellites in orbit over the same interval together (such as
            # those of a launch), for constellations of many satellites
            counts: dict[tuple[float, float], int] = {}
            for start, stop, count in history.in_orbit():
                counts[start, stop] = counts.get((start, stop), 0) + count
            for (start, stop), count in counts.items():
                amount = self.operations.per_satellite_year * count * (stop - start)
                add("operations", _spread(amount, start, stop))
        begin, end = history.begin, history.end
        add("operations", _spread(self.operations.per_year * (end - begin), begin, end))
        if self.operations.per_move != 0:
            add(
                "operations",
                [
                    (move.time, self.operations.per_move)
                    for move in history.moves
                    if move.to_plane is not None
                ],
            )
        prices = {
            "repair": self.operations.per_repair,
            "refuel": self.operations.per_refuel,
        }
        add("operations", [(v.begun, prices[v.purpose]) for v in history.servicings])
        servicing = history.deployment.policy.servicing
        if servicing is not None and servicing.servicers is not None:
            time = begin + servicing.available_years
            if time < end:
                amount = self.operations.per_servicer * servicing.servicers
                add("operations", [(time, amount)])

    def _add_ground(
        self, history: MissionHistory, until: float, add: Callable[..., None]
    ) -> None:
        """
        Adds the development of the ground segment, with the satellites'
        (to the end of the first type's), its operations over the mission,
        the stations built at the decisions of stages (and their
        operations), and the leases of each satellite while it operates.
        """
        ground = self.ground
        add(
            "ground",
            _spread(
                ground.development + ground.per_station * ground.stations,
                0.0,
                min(history.development.values(), default=0.0),
                until,
            ),
        )
        per_year = ground.per_year + ground.per_station_year * ground.stations
        add(
            "ground",
            _spread(
                per_year * (history.end - history.begin), history.begin, history.end
            ),
        )
        self._add_staged_stations(history, until, add)
        if ground.license_per_satellite != 0:
            add(
                "ground",
                [
                    (launch.time, ground.license_per_satellite * launch.satellites)
                    for launch in history.launches
                ],
            )
        if ground.lease_per_satellite_year != 0:
            # the satellites operating over the same interval together
            counts: dict[tuple[float, float], int] = {}
            for intervals in history.operating.values():
                for interval in intervals:
                    counts[interval] = counts.get(interval, 0) + 1
            for (start, stop), count in counts.items():
                amount = ground.lease_per_satellite_year * count * (stop - start)
                add("ground", _spread(amount, start, stop))

    def _add_staged_stations(
        self, history: MissionHistory, until: float, add: Callable[..., None]
    ) -> None:
        """
        Adds the stations built at the decisions of stages (see
        `GroundCost.staged`): developed over the build years from the
        decision, and operated from then to the end of the mission.
        """
        ground = self.ground
        stages = len(history.deployment.stages)
        for index, count in (ground.staged or {}).items():
            if index >= stages:
                raise ValueError(f"staged stations of stage {index}, of {stages}")
            decided = history.decided[index] if index < len(history.decided) else None
            if decided is None or count == 0:
                continue  # (a stage that is not decided builds none)
            built = decided + ground.build_years
            add(
                "ground",
                _spread(ground.per_station * count, decided, built, until),
            )
            add(
                "ground",
                _spread(
                    ground.per_station_year * count * max(history.end - built, 0.0),
                    built,
                    history.end,
                ),
            )


def _get_growth(growth: Growth) -> dict[str, float | dict[Any, float]]:
    """
    Gets the growth factor of each element of cost (or a mapping of each type
    of satellite to its factor).
    """
    if not isinstance(growth, Mapping):
        return {element: float(growth) for element in ELEMENTS}
    unknown = set(growth) - set(ELEMENTS)
    if unknown:
        raise ValueError(f"growth of unknown elements: {sorted(unknown)}")
    factors: dict[str, float | dict[Any, float]] = {}
    for element in ELEMENTS:
        value = growth.get(element, 1.0)
        if isinstance(value, Mapping):
            if element in ("operations", "ground"):
                raise ValueError(f"the growth of {element} is not by type of satellite")
            factors[element] = {kind: float(factor) for kind, factor in value.items()}
        else:
            factors[element] = float(value)
    return factors


def _get_factor(
    factors: Mapping[str, float | Mapping[Any, float]], element: str, kind: Any
) -> float:
    """
    Gets the growth factor of an element of the cost of a type of satellite
    (`None` for costs of no type).
    """
    factor = factors[element]
    if isinstance(factor, Mapping) and kind is None:
        raise ValueError(f"growth of {element} by type of satellite needs types")
    return per_type(factor, kind, f"growth of {element}")


def risk_space(*models: CostModel) -> DesignSpace:
    """
    Gets a group of a design space of the scores of the cost risk of cost
    models (from which the growth of their components is drawn, see
    `CostModel.draw`): an uncertain standard normal value of each name of
    their scores (see `CostModel.score_names`), drawn for each replicate::

        space = space.extend(cost_risk=risk_space(COST_MODEL))
        PLAN = MissionPlan(SCHEDULE, COST_MODEL, kind="payload", scores="cost_risk")

    With common random numbers (see `Design.realize`), each name has the same
    score in the same replicate of every design, so that the designs that
    share a component share its growth. The variance of costs (or of the
    differences of the costs of designs) may be attributed to each component
    by the paths of its score (such as `"cost_risk.imager"`, see
    `attribute_variance`), and to the risk that components share by that of
    the common score (`"cost_risk.common"`); a scenario may give a score a
    value (such as 1.28, for a growth at the 0.9 quantile of a component
    without correlation).

    Args:
        *models (CostModel): The cost models (such as the models of the
            designs of a study, whose scores are shared by name).

    Returns:
        DesignSpace: the group of scores, by name

    Raises:
        ValueError: if a name has a character of paths (`.`, `[`, or `]`), or
            is reserved (see `DesignSpace`, such as `index` or `count`).
    """
    names = list(
        dict.fromkeys(name for model in models for name in model.score_names())
    )
    invalid = [n for n in names if any(c in n for c in _PATH_CHARACTERS)]
    if invalid:
        raise ValueError(f"names of scores must not have '.', '[', or ']': {invalid}")
    return DesignSpace(**{name: Uncertain.normal(0.0, 1.0) for name in names})
