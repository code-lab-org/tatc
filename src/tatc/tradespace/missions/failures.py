"""
Failures of satellites and launches, and the policies that restore (or do
not restore) the satellites that fail, for simulations of missions (see
`Deployment.simulate`).

The life of a satellite (from its launch) follows a distribution whose
failure rate may vary over its lifecycle: constant (`ExponentialLifetime`),
decreasing in infancy or increasing with wear (`WeibullLifetime`), both (`BathtubLifetime`,
the earliest of competing causes), or given by intervals of age
(`PiecewiseLifetime`). A `FailureModel` gives the life of each type of satellite, the
probability that a launch fails, the lives of the instruments of the satellites, and
how late launches and satellites are (see `Delay`), and a `RestorationPolicy` whether
and
how failed satellites are restored: by spares in orbit, by spares on the
ground, or by satellites built when needed. A policy is a decision of a
design with a fragment of a design space (`policy_space`), whose values
configure it (see `configure`), as the policy of each design of a
`MissionPlan` may be.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field, fields, replace
from typing import Any

import numpy as np

from ..._core.deprecation import deprecate
from .delays import Delay, check_delay
from .events import _per_type, _per_type_values
from .ordering import OrderPolicy
from .resupply import JointResupply, SparesPolicy
from .servicing import ServicingPolicy
from ..nodes import Categorical
from ..references import CONFIGURE, configure
from ..space import DesignSpace
from ..values import ChoiceValues, Scope, Values

_RENAMED = {
    "Exponential": "ExponentialLifetime",
    "Weibull": "WeibullLifetime",
    "Bathtub": "BathtubLifetime",
    "Piecewise": "PiecewiseLifetime",
}
"""The former names of the distributions of lives, which are deprecated."""


_BELOW_ONE = math.nextafter(1.0, 0.0)
"""The largest uniform number (in [0, 1)), at which every life is finite."""


def _renamed(name: str, module: str) -> Any:
    """
    Gets the distribution of lives of a former name (see `_RENAMED`), with a
    `DeprecationWarning`, raising an `AttributeError` for other names (of a
    module that has no attribute of the name).
    """
    if name not in _RENAMED:
        raise AttributeError(f"module {module!r} has no attribute {name!r}")
    deprecate(name, f"use {_RENAMED[name]}")
    return globals()[_RENAMED[name]]


def __getattr__(name: str) -> Any:
    return _renamed(name, __name__)


class Lifetime:
    """
    Base class of distributions of the life (years) of a satellite from its
    launch. A subclass gives its hazard (`cumulative_hazard` and `hazard`)
    and its life of uniform numbers (`from_uniform`, of `dimensions` numbers),
    from which simulations draw every life (see `Deployment.simulate`), with
    stratified or stressed uniform numbers (see `Deployment.simulate_many`).
    """

    def cumulative_hazard(self, age: np.ndarray) -> np.ndarray:
        """
        Gets the cumulative hazard at ages (the negative logarithm of the
        survival).

        Args:
            age (numpy.ndarray): The ages (years).

        Returns:
            numpy.ndarray: the cumulative hazard
        """
        raise NotImplementedError

    def hazard(self, age: np.ndarray) -> np.ndarray:
        """
        Gets the hazard (failure rate, per year) at ages.

        Args:
            age (numpy.ndarray): The ages (years).

        Returns:
            numpy.ndarray: the hazard
        """
        raise NotImplementedError

    def survival(self, age: np.ndarray) -> np.ndarray:
        """
        Gets the probability of surviving to ages.

        Args:
            age (numpy.ndarray): The ages (years).

        Returns:
            numpy.ndarray: the survival
        """
        return np.exp(-self.cumulative_hazard(np.asarray(age, dtype=float)))

    def sample(self, rng: np.random.Generator) -> float:
        """
        Draws a life (years, infinite if the satellite never fails).

        Args:
            rng (numpy.random.Generator): The random number generator.

        Returns:
            float: the life
        """
        return self.from_uniform(rng.random(self.dimensions))

    @property
    def dimensions(self) -> int:
        """int: The uniform numbers that determine a life (see
        `from_uniform`)."""
        return 1

    def from_uniform(self, uniform: Sequence[float]) -> float:
        """
        Gets the life determined by uniform numbers in [0, 1) (as many as
        `dimensions`): the life whose cumulative distribution is the uniform
        number (the inverse of the distribution), so that stratified
        uniform numbers give stratified lives (see `Deployment.simulate_many`).

        Args:
            uniform (Sequence[float]): The uniform numbers.

        Returns:
            float: the life (years, infinite if the satellite never fails)
        """
        raise NotImplementedError

    def stressed(
        self, uniform: Sequence[float], factor: float, horizon: float = math.inf
    ) -> tuple[float, float]:
        """
        Gets a life from a stressed distribution, whose hazard is `factor`
        times this one's (its survival this one's to the power `factor`), for
        importance sampling (see `Deployment.simulate_many`), and the
        logarithm of its likelihood ratio for what a mission observes of it
        up to a `horizon` (such as the end of the mission): the density of a
        failure before the horizon in this distribution over its density in
        the stressed one, `S(life) ** (1 - factor) / factor` for the survival
        `S`, or the ratio of the survivals to the horizon,
        `S(horizon) ** (1 - factor)`, for a life that outlasts it (whose
        length past the horizon does not matter, and whose ratio would
        otherwise be unbounded).

        Args:
            uniform (Sequence[float]): The uniform numbers (see
                `from_uniform`).
            factor (float): The factor of the hazard.
            horizon (float): The age to which the life is observed.

        Returns:
            tuple[float, float]: the life and the logarithm of its ratio
        """
        life = self._stressed_life(uniform, factor)
        # (the logarithm of the survival is the hazard's, without underflow)
        hazard = float(self.cumulative_hazard(np.array([min(life, horizon)]))[0])
        if math.isinf(hazard):
            # beyond a bounded support: a failure of no weight, or a horizon
            # neither distribution outlasts
            return life, 0.0 if life > horizon else -math.inf
        log_ratio = (factor - 1.0) * hazard
        return life, log_ratio if life > horizon else log_ratio - math.log(factor)

    def _stressed_life(self, uniform: Sequence[float], factor: float) -> float:
        """Gets a life from the stressed distribution (see `stressed`)."""
        stressed = -math.expm1(math.log1p(-float(uniform[0])) / factor)
        return self.from_uniform([min(stressed, _BELOW_ONE)])


@dataclass(frozen=True)
class ExponentialLifetime(Lifetime):
    """
    A life of constant failure rate (random failures).

    Args:
        rate (float): The failure rate (per year).
    """

    rate: float

    def __post_init__(self):
        if self.rate < 0:
            raise ValueError("rate must not be negative")

    def cumulative_hazard(self, age):
        return self.rate * np.asarray(age, dtype=float)

    def hazard(self, age):
        return np.full_like(np.asarray(age, dtype=float), self.rate)

    def from_uniform(self, uniform):
        if self.rate == 0:
            return math.inf
        return float(-math.log1p(-float(uniform[0])) / self.rate)


@dataclass(frozen=True)
class WeibullLifetime(Lifetime):
    """
    A life of a Weibull distribution: a failure rate that decreases with age
    (infant mortality) if its shape is less than 1, is constant if 1, and
    increases (wear-out) if greater.

    Args:
        shape (float): The shape.
        scale (float): The scale (years), the age at which 63% have failed.
    """

    shape: float
    scale: float

    def __post_init__(self):
        if self.shape <= 0 or self.scale <= 0:
            raise ValueError("shape and scale must be positive")

    def cumulative_hazard(self, age):
        return (np.asarray(age, dtype=float) / self.scale) ** self.shape

    def hazard(self, age):
        age = np.asarray(age, dtype=float)
        with np.errstate(divide="ignore"):
            return (self.shape / self.scale) * (age / self.scale) ** (self.shape - 1)

    def from_uniform(self, uniform):
        hazard = -math.log1p(-float(uniform[0]))
        return float(self.scale * hazard ** (1 / self.shape))


@dataclass(frozen=True)
class BathtubLifetime(Lifetime):
    """
    A life of competing causes of failure (the earliest of their lives), such
    as the bathtub curve of infant mortality, random failures, and wear-out:
    its hazard is the sum of theirs.

    Args:
        infant (Lifetime | None): Failures early in life.
        random (Lifetime | None): Failures at random.
        wear_out (Lifetime | None): Failures late in life.
    """

    infant: Lifetime | None = None
    random: Lifetime | None = None
    wear_out: Lifetime | None = None

    @property
    def causes(self) -> list[Lifetime]:
        """list[Lifetime]: The causes of failure."""
        return [c for c in (self.infant, self.random, self.wear_out) if c is not None]

    def cumulative_hazard(self, age):
        age = np.asarray(age, dtype=float)
        return sum((c.cumulative_hazard(age) for c in self.causes), np.zeros_like(age))

    def hazard(self, age):
        age = np.asarray(age, dtype=float)
        return sum((c.hazard(age) for c in self.causes), np.zeros_like(age))

    @property
    def dimensions(self) -> int:
        return max(sum(c.dimensions for c in self.causes), 1)

    def from_uniform(self, uniform):
        lives, start = [], 0
        for cause in self.causes:
            lives.append(cause.from_uniform(uniform[start : start + cause.dimensions]))
            start += cause.dimensions
        return min(lives, default=math.inf)

    def _stressed_life(self, uniform, factor):
        # each cause stressed: the sum of their hazards times the factor
        lives, start = [], 0
        for cause in self.causes:
            part = uniform[start : start + cause.dimensions]
            # pylint: disable-next=protected-access
            lives.append(cause._stressed_life(part, factor))
            start += cause.dimensions
        return min(lives, default=math.inf)


@dataclass(frozen=True)
class PiecewiseLifetime(Lifetime):
    """
    A life of failure rates given by intervals of age: `rates[i]` from
    `breaks[i]` to `breaks[i + 1]` (the last beyond the last break), as from
    reliability data.

    Args:
        breaks (Sequence[float]): The ages (years) at which the intervals
            begin, from 0, increasing.
        rates (Sequence[float]): The failure rate (per year) of each.
    """

    breaks: Sequence[float]
    rates: Sequence[float]

    def __post_init__(self):
        breaks, rates = list(self.breaks), list(self.rates)
        if len(breaks) == 0 or breaks[0] != 0:
            raise ValueError("breaks must begin at 0")
        if len(breaks) != len(rates):
            raise ValueError("a rate is required for each interval")
        if any(b <= a for a, b in zip(breaks[:-1], breaks[1:])):
            raise ValueError("breaks must increase")
        if any(rate < 0 for rate in rates):
            raise ValueError("rates must not be negative")
        object.__setattr__(self, "breaks", tuple(float(b) for b in breaks))
        object.__setattr__(self, "rates", tuple(float(r) for r in rates))

    def _ends(self) -> np.ndarray:
        return np.append(np.asarray(self.breaks[1:]), math.inf)

    def cumulative_hazard(self, age):
        age = np.asarray(age, dtype=float)
        starts, ends = np.asarray(self.breaks), self._ends()
        within = np.clip(age[..., None] - starts, 0, ends - starts)
        return np.sum(within * np.asarray(self.rates), axis=-1)

    def hazard(self, age):
        age = np.asarray(age, dtype=float)
        index = np.searchsorted(np.asarray(self.breaks), age, side="right") - 1
        return np.asarray(self.rates)[np.clip(index, 0, len(self.rates) - 1)]

    def from_uniform(self, uniform):
        return self._age_at(-math.log1p(-float(uniform[0])))

    def _age_at(self, target: float) -> float:
        """The age at which the cumulative hazard reaches a target."""
        cumulative = 0.0
        for start, end, rate in zip(self.breaks, self._ends(), self.rates):
            span = end - start
            if rate > 0 and cumulative + rate * span >= target:
                return start + (target - cumulative) / rate
            cumulative += rate * span if math.isfinite(span) else 0.0
        return math.inf


@dataclass(frozen=True)
class FailureModel:
    """
    The failures of a mission: the life of the satellites (of every type, or
    of each, by type; `None` if they do not fail) and the probability that a
    launch fails, losing its satellites. Also how late its supply is, each by a
    number of years or a distribution of them (see `Delay`):

    * `launch_delay_years`: how late each launch flies after the time for which it
      was booked, by its launcher or its satellites (of every type, or of each, by
      type, such as of a late block of satellites).
    * `stand_down_years`: how long no launch of the mission flies after one fails,
      while the failure is investigated. The launches booked meanwhile wait.
    * `production_delay_years`: how late each batch of satellites is produced that
      is ordered during the mission (restorations, spares, and the planes of
      stages), which holds up the work after it on the line (also by type). The lateness of the
      satellites that the plan produces is that of their launches.

    Launches keep the least interval between them (see `DeploymentSchedule`), so that
    those that waited for a stand-down then fly in turn, those that waited the
    longest first, and hold up those booked after them. A launch does not fly after the end of the mission. Planned
    replacements keep their dates, a design life after the launch planned before
    them, and the mission its beginning and end, those of its plan.

    A satellite may also lose its instruments one by one (`instruments`), each after a
    life from the launch of the satellite. It operates with the others, without the
    observations of those that failed, until it fails or has lost them all. A policy may
    replace it before then, once it loses one that is critical (see
    `RestorationPolicy.critical_instruments`).

    Spares that wait in orbit do not age, unless `spare_aging` is how fast they do,
    relative to satellites that operate, from their launch. One may then fail before it is
    needed, or lose all of its instruments, which age as it does. This is known after the
    time to detect a failure, or once its plane needs a spare and has no other.
    Otherwise, it operates for the rest of its life. It keeps its propellant.

    Args:
        life (Lifetime | Mapping[Any, Lifetime] | None): The life of the
            satellites.
        launch (float): The probability that a launch fails.
        launch_delay_years (float | Delay | Mapping[Any, float | Delay]): The delay
            of each launch.
        stand_down_years (float | Delay): The time without launches after one that
            fails.
        production_delay_years (float | Delay | Mapping[Any, float | Delay]): The
            delay of each batch of satellites ordered during the mission.
        instruments (Mapping[str, Lifetime | None] | None): The life of each instrument,
            by its name, of the satellites that carry it (see `Satellite.instruments`).
            Those that are not named do not fail, nor do those of satellites given by
            their names, each of which is taken to carry the instruments named here.
        spare_aging (float | Mapping[Any, float]): How much a spare ages in a year in
            orbit, from 0 (not at all) to 1 (as a satellite that operates), of every
            type or of each. The failure rate of a spare is this share of that of a
            satellite of the same age, if it is constant. Parts that are switched off
            fail at about 0.02 of the rate of those in use on average, and 0.5 at most,
            by generic data (Reistle, 2014). A spare that holds its attitude and orbit
            likely ages faster, as much of its platform is in use.

    Example:
        Satellites that last ten years on average, a radiometer that lasts eight, and
        an imager that does not fail::

            from tatc.tradespace import ExponentialLifetime, FailureModel

            model = FailureModel(
                ExponentialLifetime(rate=1 / 10),
                instruments={"Radiometer": ExponentialLifetime(rate=1 / 8)},
            )
    """

    life: Lifetime | Mapping[Any, Lifetime | None] | None = None
    launch: float = 0.0
    launch_delay_years: float | Delay | Mapping[Any, float | Delay] = 0.0
    stand_down_years: float | Delay = 0.0
    production_delay_years: float | Delay | Mapping[Any, float | Delay] = 0.0
    instruments: Mapping[str, Lifetime | None] | None = None
    spare_aging: float | Mapping[Any, float] = 0.0

    def __post_init__(self):
        if not 0 <= self.launch <= 1:
            raise ValueError("launch must be a probability")
        if not all(0 <= value <= 1 for value in _per_type_values(self.spare_aging)):
            raise ValueError("spare_aging must be from 0 to 1")
        if self.instruments is not None and not isinstance(self.instruments, Mapping):
            raise TypeError("instruments are a mapping of names to lives")
        check_delay(self.stand_down_years, "stand_down_years")
        for name in ("launch_delay_years", "production_delay_years"):
            for value in _per_type_values(getattr(self, name)):
                check_delay(value, name)

    @property
    def holds_launches(self) -> bool:
        """bool: Whether launches may fly later than they are booked."""
        return any(
            value != 0 for value in _per_type_values(self.launch_delay_years)
        ) or (self.launch > 0 and self.stand_down_years != 0)

    @property
    def delays_production(self) -> bool:
        """bool: Whether satellites may be produced later than planned."""
        return any(
            value != 0 for value in _per_type_values(self.production_delay_years)
        )

    @property
    def loses_instruments(self) -> bool:
        """bool: Whether instruments of satellites that operate may fail."""
        return any(life is not None for life in (self.instruments or {}).values())

    @property
    def is_random(self) -> bool:
        """bool: Whether the model changes a mission, which needs a seed."""
        return (
            self.life is not None
            or self.launch > 0
            or self.holds_launches
            or self.delays_production
            or self.loses_instruments
        )

    def life_of(self, kind: Any) -> Lifetime | None:
        """
        Gets the life of a type of satellite.

        Args:
            kind (Any): The type.

        Returns:
            Lifetime | None: the life, or `None` if it does not fail
        """
        return _per_type(self.life, kind, "life")

    @property
    def ages_spares(self) -> bool:
        """bool: Whether spares in orbit age, and may fail."""
        lives = _per_type_values(self.life)
        return any(value > 0 for value in _per_type_values(self.spare_aging)) and (
            any(life is not None for life in lives) or self.loses_instruments
        )

    def spare_aging_of(self, kind: Any) -> float:
        """
        Gets how much a spare of a type of satellite ages in a year in orbit.

        Args:
            kind (Any): The type.

        Returns:
            float: the years of operation by which it ages
        """
        return _per_type(self.spare_aging, kind, "spare aging")

    def launch_delay_of(self, kind: Any) -> float | Delay:
        """
        Gets the delay of the launches of a type of satellite.

        Args:
            kind (Any): The type.

        Returns:
            float | Delay: the delay
        """
        return _per_type(self.launch_delay_years, kind, "launch delay")

    def production_delay_of(self, kind: Any) -> float | Delay:
        """
        Gets the delay of the batches of a type of satellite.

        Args:
            kind (Any): The type.

        Returns:
            float | Delay: the delay
        """
        return _per_type(self.production_delay_years, kind, "production delay")


_OF_TYPE = {
    "order": "orders",
    "reorder": "reorders",
    "parking_level": "parking_levels",
    "flight_years": "flight_years",
    "size": "sizes",
}
"""dict[str, str]: The names in a design of the values of a type of satellite, and the
fields of a `JointSparesPolicy` (or a `JointResupply`) with those of every type."""


def _check_names(given: Mapping[Any, Any], known: set[Any], where: str) -> None:
    """Checks that a group of values for a `JointResupply` has any that it knows, and none
    of a `SparesPolicy` that it does not (others are ignored, see `configure`)."""
    unknown = ({item.name for item in fields(SparesPolicy)} - known) & set(given)
    if known.isdisjoint(given):
        unknown = set(given)
    if unknown:
        raise ValueError(
            f"a JointResupply has no values named {sorted(unknown, key=str)} {where} "
            + f"(there are {sorted(known, key=str)})"
        )


def _unwrap(value: Any) -> Any:
    """Gets the value of a choice, or another as it is."""
    return value.value if isinstance(value, ChoiceValues) else value


def _configure_joint(base: JointResupply, value: Values) -> JointResupply:
    """
    Gets the policy of types of satellite that share launches of a design (see
    `_configure_resupply`), from that of a base: by the fields of a `JointResupply` and of
    its policy, by values of one type that are for every type (such as `order`, see
    `_OF_TYPE`, unless `orders` are given), and by groups of these for each type.
    """
    given = {name: _unwrap(item) for name, item in value.items()}
    names = {item.name for kind in (base, base.policy) for item in fields(kind)}
    every = set(_OF_TYPE) - names
    policy = given.pop("policy", base.policy)
    if isinstance(policy, Values):
        policy = configure(base.policy, policy)
    policy = configure(policy, given)
    # (at once, as both may have another number of types)
    joint = configure(base, given, policy=policy)
    if value:
        _check_names(value, names | every | set(joint.kinds), "for every type")
    alike = {name: given[name] for name in every if name in given}
    alike = {n: item for n, item in alike.items() if _OF_TYPE[n] not in given}
    groups = [(index, alike) for index in range(len(joint.kinds))]
    for index, kind in enumerate(joint.kinds):
        if kind in given and kind not in names:
            group = given[kind]
            if not isinstance(group, Values):
                raise ValueError(
                    f"a JointResupply needs a group of values of type {kind!r}, not "
                    + f"{group!r}"
                )
            if group:
                _check_names(group, set(_OF_TYPE), f"for type {kind!r}")
            groups.append((index, group))
    sizes = list(joint.sizes)
    values = {
        name: list(getattr(policy, name))
        for name in _OF_TYPE.values()
        if name != "sizes"
    }
    for index, group in groups:
        for name, field_name in _OF_TYPE.items():
            if name in group:
                items = sizes if name == "size" else values[field_name]
                items[index] = _unwrap(group[name])
    return replace(joint, sizes=sizes, policy=replace(policy, **values))


def _configure_resupply(base: Any, value: Any) -> Any:
    """
    Gets the policy of the spares by reorder points of a design (see `configure`),
    from that of a base policy (the default if it has none): a group of the values of
    a `SparesPolicy` (see `spares_space`), or of an `OrderPolicy` if the base policy has
    one, configures it (or that of each type of satellite), and a group of others gives
    that of each type of satellite. A group configures a `JointResupply` and its policy
    (see `_configure_joint`).
    """
    if isinstance(value, ChoiceValues):
        value = value.value
    if not isinstance(value, Values):
        return value
    if isinstance(base, JointResupply):
        return _configure_joint(base, value)
    policies = tuple(base.values()) if isinstance(base, Mapping) else (base,)
    if all(policy is None for policy in policies):
        policies = (SparesPolicy,)
    names = {
        item.name
        for policy in policies
        if policy is not None
        for item in fields(policy)
    }
    if value and names.isdisjoint(value):
        bases = base if isinstance(base, Mapping) else dict.fromkeys(value, base)
        return {
            kind: _configure_resupply(bases.get(kind), item)
            for kind, item in value.items()
        }
    if isinstance(base, Mapping):
        return {kind: configure(item, value) for kind, item in base.items()}
    return configure(SparesPolicy() if base is None else base, value)


def _configure_servicing(base: Any, value: Any) -> Any:
    """
    Gets the servicing of a design (see `configure`), from that of a base policy (the
    default if it has none), which a group of the values of its fields configures.
    """
    if isinstance(value, ChoiceValues):
        value = value.value
    if not isinstance(value, Values):
        return value
    return configure(ServicingPolicy() if base is None else base, value)


@dataclass(frozen=True)
class RestorationPolicy:  # pylint: disable=too-many-instance-attributes
    """
    A policy for satellites that fail: to fly the others (`restore=False`,
    degrading the constellation until the satellites are replaced at the end
    of their design life, if they are), or to restore them, from the fastest
    source available when the failure is known (`detection_years` after it):

    * a spare in orbit in the failed satellite's plane (`orbit_spares` in
      each plane of every type, or of each, which a deployment planned with
      the policy produces and launches with the plane: see
      `DeploymentSchedule.plan`, and `MissionPlan`, which plans the
      deployment of each design with its policy), which takes its place
      after `drift_years`, given or computed (and is then replaced as
      planned, as the satellite it replaces would have been);
    * a spare on the ground (`ground_spares` of each type, produced after
      the first satellites and stored), launched at the next launch slot;
    * a satellite produced when needed, `procurement_years` after it is
      ordered (for long-lead items) and on its type's production line (after
      the work before it), then launched at the next launch slot.

    A restoration of a plane joins a launch already booked for the plane if
    the launch has room (see the launch capacity of `DeploymentSchedule`)
    and flies once the restoration is ready, but no later than a launch the
    restoration would book; otherwise it books one at the next launch slot
    after waiting `batch_years` for others. With `replenish`, a spare that
    is used is produced again (and, in orbit, launched to its plane),
    procured and produced as a satellite produced when needed, which shares
    the production line with restorations. As with planned replacements, a
    satellite that could not be launched (or stocked as a spare on the
    ground) before the end of the mission is not produced, but for a
    sustained constellation (see `DeploymentSchedule`).

    Or the spares in orbit follow a policy of reorder points (`resupply`, see
    `SparesPolicy`), in place of the numbers of spares and of `replenish`. Each plane
    is launched with the most spares of the policy (`SparesPolicy.most_spares`), and
    orders more once those it has and those ordered, less the failures that wait for
    them, fall to its reorder point: from the ground (produced and launched together,
    in the times of the other restorations), or from parking orbits that drift under
    the planes, which order theirs from the ground from the first launch on, without
    any before. A failed satellite takes a spare of its plane, or waits for the next:
    it is not restored otherwise. An order lost in a launch is ordered again once that
    is known. The parking orbits of each type of satellite are at the inclination of
    its planes, equally spaced from the first of them, and drift with the orbits of the
    satellites at the date of the mission (see `DeploymentSchedule.plan`). Spares
    launched to them are in the histories of the mission (see `Launch.parking` and
    `MissionHistory.resupplies`), and are to be sized for the delta-v of their
    transfers (see `get_parking_transfers`), which a plan does not add.

    Types of satellite may also share parking orbits and the launches that fill them
    (`resupply`, see `JointResupply`): each launch then carries what a parking orbit lacks
    of all of them, once it fills enough of it.

    Instead of reorder points, a rule may decide how many satellites each plane orders
    from the state of the constellation then, such as the satellites missing, those on
    order, and the time left (`resupply`, see `OrderPolicy`). It may also keep satellites
    on the ground for its plane, bought before they are needed. `ReplenishmentModel`
    finds the rule of least expected cost.

    The satellites left in a plane may also spread evenly along it, to close
    the gap of one that failed: each has the propellant for a number of moves
    (`respacings`), whether or not failed satellites are restored. They start
    when the failure is known and arrive together after `respace_years`, given
    or computed, and are taken to be in their former places until then. A
    satellite launched to the plane goes to its own place, and the others then
    move back to theirs, so that a failure that is restored takes two moves: with
    `restore`, satellites leave their places only if they can also move back. A
    plane stays as it is if a satellite that must move has too few moves left. The
    satellites of a plane must be evenly spaced. Spreading them closes the gaps of
    planes whose satellites overlap along the plane, as in streets of coverage, but
    not of those spaced farther apart, whose phasing with other planes it breaks: a
    trade of both shows whether it helps a design.

    A satellite that still operates may be replaced too, from the same sources, by a
    policy that restores those that fail: once it loses one of the
    `critical_instruments` (see `FailureModel.instruments`), requested when that is
    known, or `anticipation_years` before it runs out of propellant (see
    `PropellantSupply`), unless a planned replacement arrives before. It operates until
    its replacement does, or fails.

    Servicers may refuel satellites in orbit and repair those that fail (`servicing`,
    see `ServicingPolicy`), whether or not the others are restored. A satellite that is
    to be serviced is not replaced from the ground.

    A deployment has one policy (see `DeploymentSchedule.plan`), with which
    it simulates its missions (see `Deployment.simulate`).

    Args:
        restore (bool): `True` to restore failed satellites.
        detection_years (float): The time to know of a failure.
        drift_years (float | None): The time for a spare in orbit to take the
            place of a failed satellite, or `None` to compute it from the orbits
            of the satellites and the delta-v of a transfer (see
            `MissionTransfers.delta_v`, which a policy that restores failed
            satellites then needs, with or without spares in orbit).
        procurement_years (float): The time from ordering a satellite to the
            start of its production.
        orbit_spares (int | Mapping[Any, int]): The spares in orbit in each
            plane of every type of satellite, or of each (by type, every type
            of the deployment), which a deployment planned with the policy
            produces and launches.
        ground_spares (int | Mapping[Any, int]): The spares on the ground of
            every type of satellite, or of each (by type, every type of the
            deployment).
        replenish (bool): `True` to replace the spares that are used.
        batch_years (float): The time that restorations of a plane wait to
            share a launch.
        respacings (int): The times that each satellite can move along its plane
            to keep it evenly spaced after others fail (none by default).
        respace_years (float | None): The time of each of these moves, such as by
            differential drag (see `tatc.sizing.compute_drag_phasing_time`), or
            `None` to compute it from the orbits of the satellites and the
            delta-v of a transfer (see `MissionTransfers.delta_v`), for which
            the satellites are then sized.
        resupply (SparesPolicy | OrderPolicy | JointResupply | Mapping | None): The
            policy of the spares in orbit of every type of satellite, or of each (by
            type, every type of the deployment), by reorder points (`SparesPolicy`) or by
            a rule (`OrderPolicy`), or of types that share launches and parking orbits
            (`JointResupply`), or `None` for the numbers of spares above.
        critical_instruments (Sequence[str]): The names of the instruments without which
            a satellite is replaced, as one that fails.
        anticipation_years (float): How long before a satellite runs out of propellant
            its replacement is requested, such as the time to produce and launch it (0
            to replace it as one that fails). A satellite that lasts no longer is
            replaced as soon as possible, but its replacement not before the former
            would have run out. Or how long before its refueling is requested.
        servicing (ServicingPolicy | None): How servicers refuel and repair satellites
            in orbit, or `None` without any.

    Example:
        Planes that hold up to three spares, resupplied in pairs from four parking
        orbits::

            from tatc.tradespace import RestorationPolicy, SparesPolicy

            policy = RestorationPolicy(
                resupply=SparesPolicy(
                    order=2,
                    reorder=1,
                    parking_orbits=4,
                    parking_altitude=700e3,
                    parking_order=3,
                    parking_reorder=1,
                )
            )
    """

    restore: bool = True
    detection_years: float = 0.1
    drift_years: float | None = 0.25
    procurement_years: float = 0.0
    orbit_spares: int | Mapping[Any, int] = 0
    ground_spares: int | Mapping[Any, int] = 0
    replenish: bool = False
    batch_years: float = 0.0
    respacings: int = 0
    respace_years: float | None = None
    resupply: (
        SparesPolicy
        | OrderPolicy
        | JointResupply
        | Mapping[Any, SparesPolicy | OrderPolicy]
        | None
    ) = field(default=None, metadata={CONFIGURE: _configure_resupply})
    critical_instruments: Sequence[str] = ()
    anticipation_years: float = 0.0
    servicing: ServicingPolicy | None = field(
        default=None, metadata={CONFIGURE: _configure_servicing}
    )

    def __post_init__(self):
        if isinstance(self.critical_instruments, str):
            raise TypeError("critical_instruments are a sequence of names")
        object.__setattr__(
            self, "critical_instruments", tuple(self.critical_instruments)
        )
        for name in (
            "detection_years",
            "drift_years",
            "procurement_years",
            "batch_years",
            "respacings",
            "respace_years",
            "anticipation_years",
        ):
            value = getattr(self, name)
            if value is None and name in ("drift_years", "respace_years"):
                continue  # (computed, see `MissionTransfers`)
            if value < 0:
                raise ValueError(f"{name} must not be negative")
        for name in ("orbit_spares", "ground_spares"):
            if any(value < 0 for value in _per_type_values(getattr(self, name))):
                raise ValueError(f"{name} must not be negative")
        self._check_resupply()
        if not (self.servicing is None or isinstance(self.servicing, ServicingPolicy)):
            raise TypeError(
                f"servicing must be a ServicingPolicy, not {self.servicing!r}"
            )

    def _check_resupply(self) -> None:
        """Checks the policy of the spares by reorder points, if any."""
        if self.resupply is None:
            return
        for value in _per_type_values(self.resupply):
            if isinstance(value, JointResupply) and value is self.resupply:
                continue
            if not isinstance(value, (SparesPolicy, OrderPolicy)):
                raise TypeError(
                    f"resupply must be a SparesPolicy or an OrderPolicy, not {value!r} "
                    + "(or a JointResupply of every type)"
                )
        if not self.restore:
            raise ValueError("resupply needs a policy that restores satellites")
        others = _per_type_values(self.orbit_spares)
        others += _per_type_values(self.ground_spares)
        if any(value != 0 for value in others) or self.replenish:
            raise ValueError(
                "resupply replaces orbit_spares, ground_spares, and replenish"
            )

    def resupply_of(self, kind: Any) -> SparesPolicy | OrderPolicy | None:
        """
        Gets the policy of the spares of a type of satellite by reorder points, or by a
        rule.

        Args:
            kind (Any): The type.

        Returns:
            SparesPolicy | OrderPolicy | None: the policy, or `None` without one
        """
        if isinstance(self.resupply, JointResupply):
            return self.resupply.policy_of(kind)
        return _per_type(self.resupply, kind, "resupply")

    def orbit_spares_of(self, kind: Any) -> int:
        """
        Gets the spares in orbit in each plane of a type of satellite, as it is
        launched.

        Args:
            kind (Any): The type.

        Returns:
            int: the number of spares
        """
        if self.resupply is not None:
            return self.resupply_of(kind).most_spares
        return int(_per_type(self.orbit_spares, kind, "orbit spares"))

    def ground_spares_of(self, kind: Any) -> int:
        """
        Gets the spares on the ground of a type of satellite.

        Args:
            kind (Any): The type.

        Returns:
            int: the number of spares
        """
        return int(_per_type(self.ground_spares, kind, "ground spares"))


def _spares_restore(d: Scope) -> bool:
    """Whether spares are only kept by a policy that restores failures."""
    return bool(d.restore) or (d.orbit_spares == 0 and d.ground_spares == 0)


def _get_numbers(value: Any) -> list:
    """Gets the numbers of a value of a design: of every type, or of each."""
    if isinstance(value, ChoiceValues):
        value = value.value
    if isinstance(value, Mapping):
        return [number for item in value.values() for number in _get_numbers(item)]
    return [value]


def _resupply_restores(d: Scope) -> bool:
    """Whether spares are only resupplied by a policy that restores failures, and
    has no others."""
    resupply = d.resupply
    if isinstance(resupply, ChoiceValues):
        resupply = resupply.value
    if resupply is None:
        return True
    others = [d.orbit_spares, d.ground_spares, d.replenish]
    return bool(d.restore) and not any(n for v in others for n in _get_numbers(v))


def policy_space(
    *,
    restore: Any = None,
    orbit_spares: Any = 0,
    ground_spares: Any = 0,
    replenish: Any = False,
    require_restoration: bool = True,
    constraints: Sequence[Callable[[Scope], Any]] = (),
    **others: Any,
) -> DesignSpace:
    """
    Gets a fragment of a design space of policies for failed satellites (see
    `RestorationPolicy`), for trades of their cost against their
    robustness: whether to `restore` failed satellites (by default a
    variable, `False` or `True`), the spares in orbit in each plane
    (`orbit_spares`, which a deployment planned with the policy produces and
    launches, see `DeploymentSchedule.plan`), the spares on the ground
    (`ground_spares`), whether to `replenish` used spares, and other fields
    of the policy (such as `drift_years`). Each is a node of a design space
    (such as a design variable) or a value.

    A design's policy is configured from the values of the fragment (see
    `configure`), and its deployment planned with the policy::

        policy = configure(BASE_POLICY, d.policy)
        deployment = SCHEDULE.plan(d.layout, policy=policy)
        history = deployment.simulate(FAILURE_MODEL, d.failure_seed)

    as an `ObservationStudy` with a mission plan does for a fragment named
    `policy` (see `MissionPlan.policy`), whose values configure the default
    policy (give the fields of a base policy to the fragment, or give the
    plan a function of the design that configures it)::

        space = space.extend(policy=policy_space(orbit_spares=Integer(0, 1)))

    Spares that follow reorder points are a group of their own (`resupply`, see
    `spares_space`), in place of the numbers of spares::

        policy_space(restore=True, resupply=spares_space(reorder=Integer(0, 3)))

    or a group of such groups (or policies), by type of satellite. Types that share
    launches have the values of a `JointResupply` and its `JointSparesPolicy`, from that
    of the base policy, and groups by type of an `order`, a `reorder`, a `parking_level`,
    a `size`, and `flight_years`::

        policy_space(
            restore=True,
            resupply=DesignSpace(
                launch_slots=Integer(30, 40), radar=DesignSpace(order=Integer(1, 2))
            ),
        )

    A constraint excludes them with other spares, or without restoration. So is the
    servicing of satellites in orbit (see `ServicingPolicy`)::

        policy_space(servicing=DesignSpace(servicers=Integer(1, 4), repairable=0.25))

    Spares without restoration would never be used, so a constraint excludes
    them (unless `require_restoration` is `False`).

    Args:
        restore (Any): Whether to restore failed satellites, by default a
            variable.
        orbit_spares (Any): The spares in orbit in each plane.
        ground_spares (Any): The spares on the ground.
        replenish (Any): Whether to replenish used spares.
        require_restoration (bool): `True` to exclude spares without
            restoration.
        constraints (Sequence[Callable]): Other constraints of the fragment.
        **others (Any): Other fields of `RestorationPolicy`.

    Returns:
        DesignSpace: the fragment
    """
    names = {field.name for field in fields(RestorationPolicy)}
    unknown = set(others) - names
    if unknown:
        raise ValueError(f"no fields of RestorationPolicy named {sorted(unknown)}")
    children = {
        "restore": Categorical([False, True]) if restore is None else restore,
        "orbit_spares": orbit_spares,
        "ground_spares": ground_spares,
        "replenish": replenish,
        **others,
    }
    rules = ([_spares_restore] if require_restoration else []) + list(constraints)
    if others.get("resupply") is not None:
        rules.append(_resupply_restores)
    return DesignSpace(constraints=rules, **children)
