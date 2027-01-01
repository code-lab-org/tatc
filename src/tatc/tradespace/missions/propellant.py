"""
The propellant of the satellites of missions as a limit of their lives (see
`PropellantSupply`): the delta-v that each has, uses to hold its orbit and to move,
and keeps to dispose of itself. A satellite that has used the rest stops operating,
as one that fails.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta
from statistics import NormalDist
from typing import TYPE_CHECKING, Any

import numpy as np

from ..._core.time import shift_time
from ...constants import JULIAN_YEAR_S
from ...schemas import Satellite
from ...sizing import SizedSpacecraft, SpacecraftSizing
from ...sizing.orbits import get_mean_altitude
from ...utils.atmosphere import varies_over_time
from ...utils.decay import compute_drag_delta_v
from .events import _per_type, _per_type_values
from ..nodes import Infeasible

if TYPE_CHECKING:
    from .failures import RestorationPolicy
    from .transfers import MissionTransfers

_STEP_YEARS = 0.1
"""The longest step (years) at which a use of delta-v that varies over a mission is
computed."""

_ROUNDING = 1e-9
"""The delta-v (meters per second) that a satellite may lack for rounding."""


@dataclass(frozen=True)
class DeltaVUse:
    """
    The delta-v that a satellite uses to hold its orbit, as it varies over a mission,
    such as against drag that follows the activity of the Sun (see
    `tatc.utils.compute_drag_delta_v`): the total from the first launch to each of
    several times, between which it is used at a constant rate, and after the last of
    which at the mean rate.

    Args:
        years (Sequence[float]): The times (years after the first launch), from 0,
            increasing.
        delta_v (Sequence[float]): The total delta-v (meters per second) used from
            the first launch to each, from 0, not decreasing.
    """

    years: Sequence[float]
    delta_v: Sequence[float]

    def __post_init__(self):
        years = tuple(float(value) for value in self.years)
        used = tuple(float(value) for value in self.delta_v)
        if len(years) < 2 or len(years) != len(used):
            raise ValueError("a use of delta-v needs its total at two or more times")
        if years[0] != 0 or used[0] != 0:
            raise ValueError("the times and the delta-v used must be from 0")
        if any(b <= a for a, b in zip(years, years[1:])):
            raise ValueError("the times must increase")
        if not math.isfinite(used[-1]) or any(b < a for a, b in zip(used, used[1:])):
            raise ValueError("the delta-v used must be finite, and not decrease")
        object.__setattr__(self, "years", years)
        object.__setattr__(self, "delta_v", used)

    def total(self, time: float) -> float:
        """
        Gets the delta-v used from the first launch to a time.

        Args:
            time (float): The time (years after the first launch).

        Returns:
            float: the delta-v (meters per second)
        """
        if time > self.years[-1]:
            return self.delta_v[-1] * time / self.years[-1]
        return float(np.interp(time, self.years, self.delta_v))

    def until(self, start: float, delta_v: float) -> float:
        """
        Gets the time at which a satellite that operates from a time has used a
        delta-v.

        Args:
            start (float): The time from which it operates (years after the first
                launch).
            delta_v (float): The delta-v (meters per second).

        Returns:
            float: the time (years after the first launch), infinite if it never
                does
        """
        target = self.total(start) + delta_v
        if target >= self.delta_v[-1]:
            if self.delta_v[-1] == 0:
                return math.inf
            return max(target / self.delta_v[-1] * self.years[-1], start)
        return max(float(np.interp(target, self.delta_v, self.years)), start)


@dataclass(frozen=True)
class PropellantSupply:
    """
    The propellant of the satellites of a mission, which limits their lives: each is
    launched with a delta-v, uses it to hold its orbit and to move, and stops
    operating once only the `reserve` for its disposal is left. It is then restored by
    the policy of the mission as one that fails, or before, if the policy foresees it
    (see `RestorationPolicy.anticipation_years`).

    The values are of every type of satellite, or of each, by type. Those not given
    are of the sizing of the satellites (see `MissionPlan.sizing`), with propulsion:

    * `delta_v`: all of its budget but that to reach its place from its launch. The
      margin of the budget, and the moves for which a satellite is sized and that it
      does not make, then lengthen its life.
    * `annual_delta_v`: that against drag, by the solar activity of the sizing at the
      date of the mission, and that of its station-keeping and other maneuvers
      (`SpacecraftSizing.other_delta_v`), as used evenly over its design life.
    * `reserve`: that of its disposal.

    Satellites also use the `delta_v` of the transfers of the plan (see
    `MissionTransfers`) for each move whose time is computed from it: as a spare that
    takes a place, by a stage that reconfigures its plane, and along its plane after
    others fail, for which those without enough left stay in their places. Moves
    whose times are given use none. A mission without failures has the same limits.

    The use of a mission may differ from that planned, by the `spread` of a factor of
    `annual_delta_v` common to all of its satellites, as of drag in a solar cycle
    stronger or weaker than expected: of a lognormal distribution about 1, drawn in
    each history of the failures of the mission.

    Args:
        delta_v (float | Mapping[Any, float] | None): The delta-v (meters per second)
            of a satellite once it is in its place.
        annual_delta_v (float | DeltaVUse | Mapping | None): The delta-v (meters per
            second) that it uses each year to hold its orbit, or its use over the
            mission.
        reserve (float | Mapping[Any, float] | None): The delta-v (meters per second)
            that it keeps for its disposal.
        spread (float): The standard deviation of the logarithm of the factor of the
            use.

    Example:
        Satellites that hold their orbits for up to ten years if they never move::

            from tatc.tradespace import PropellantSupply

            supply = PropellantSupply(delta_v=150, annual_delta_v=12, reserve=30)
    """

    delta_v: float | Mapping[Any, float] | None = None
    annual_delta_v: float | DeltaVUse | Mapping[Any, float | DeltaVUse] | None = None
    reserve: float | Mapping[Any, float] | None = None
    spread: float = 0.0

    def __post_init__(self):
        for name in ("delta_v", "annual_delta_v", "reserve"):
            for value in _per_type_values(getattr(self, name)):
                if value is None or isinstance(value, DeltaVUse):
                    continue
                if not (value >= 0 and math.isfinite(value)):
                    raise ValueError(f"{name} must be finite, and not negative")
        if not (self.spread >= 0 and math.isfinite(self.spread)):
            raise ValueError("the spread must be finite, and not negative")

    @property
    def is_given(self) -> bool:
        """bool: Whether all of its values are given, without a sizing."""
        return all(
            value is not None
            for name in ("delta_v", "annual_delta_v", "reserve")
            for value in _per_type_values(getattr(self, name))
        )

    def factor(self, uniform: float) -> float:
        """
        Gets the factor of the use of a history (see `spread`).

        Args:
            uniform (float): A uniform number in [0, 1).

        Returns:
            float: the factor
        """
        if self.spread == 0:
            return 1.0
        uniform = min(max(uniform, 1e-12), 1 - 1e-12)
        return math.exp(self.spread * NormalDist().inv_cdf(uniform))

    def usable(self, kind: Any) -> float:
        """
        Gets the delta-v that a satellite may use before it stops operating.

        Args:
            kind (Any): The type of the satellite.

        Returns:
            float: the delta-v (meters per second), negative if the supply is less than
                the reserve
        """
        supply = _per_type(self.delta_v, kind, "delta-v")
        reserve = _per_type(self.reserve, kind, "reserve")
        return float(supply) - float(reserve)

    def until(
        self, kind: Any, start: float, moved: float = 0.0, factor: float = 1.0
    ) -> float:
        """
        Gets the time at which a satellite stops operating for lack of propellant.

        Args:
            kind (Any): The type of the satellite.
            start (float): The time of its launch (years after the first).
            moved (float): The delta-v (meters per second) of its moves.
            factor (float): The factor of its use (see `factor`).

        Returns:
            float: the time (years after the first launch), infinite if it never does
        """
        left = self.usable(kind) - moved
        if left < -_ROUNDING:
            return start
        left = max(left, 0.0)
        use = _per_type(self.annual_delta_v, kind, "annual delta-v")
        if isinstance(use, DeltaVUse):
            return use.until(start, left / factor)
        return start + left / (factor * use) if use > 0 else math.inf

    def of_sizing(
        self,
        sized: Mapping[Any, Sequence[tuple[Satellite, SizedSpacecraft]]],
        sizing: SpacecraftSizing,
        *,
        years: float,
        start: datetime | None = None,
        launch_delta_v: float = 0.0,
    ) -> PropellantSupply:
        """
        Gets the supply with the values not given, from the sizing of the satellites.
        Of satellites of a type in different orbits, they are those of the one whose
        propellant lasts the least from the first launch.

        Args:
            sized (Mapping): The satellites of each type, each with its sizing.
            sizing (SpacecraftSizing): The assumptions of the sizing.
            years (float): The duration of the mission (years).
            start (datetime.datetime | None): The date of the first launch, or `None`
                for the epoch of the orbit of each satellite.
            launch_delta_v (float): The delta-v (meters per second) by which each
                reaches its place from its launch, if more than its budget raises it.

        Returns:
            PropellantSupply: the supply

        Raises:
            ValueError: If a satellite has no propulsion.
        """
        supplies: dict[Any, PropellantSupply] = {}
        for kind, items in sized.items():
            found = []
            for satellite, item in items:
                budget = item.budget
                if budget is None:
                    raise ValueError(
                        "the propellant of satellites without propulsion is not sized: "
                        + "give the sizing a specific impulse, or the supply its values"
                    )
                given = [
                    _per_type(getattr(self, name), kind, name)
                    for name in ("delta_v", "annual_delta_v", "reserve")
                ]
                raising = max(budget.raising, launch_delta_v)
                defaults = [
                    lambda b=budget, r=raising: max(b.total - r, 0.0),
                    lambda s=satellite, i=item: _get_use(s, i, sizing, years, start),
                    lambda b=budget: b.disposal,
                ]
                found.append(
                    PropellantSupply(
                        *(
                            default() if value is None else value
                            for value, default in zip(given, defaults)
                        ),
                        spread=self.spread,
                    )
                )
            supplies[kind] = min(found, key=lambda supply, k=kind: supply.until(k, 0.0))
        return PropellantSupply(
            {kind: supply.delta_v for kind, supply in supplies.items()},
            {kind: supply.annual_delta_v for kind, supply in supplies.items()},
            {kind: supply.reserve for kind, supply in supplies.items()},
            self.spread,
        )


def _get_use(
    satellite: Satellite,
    sized: SizedSpacecraft,
    sizing: SpacecraftSizing,
    years: float,
    start: datetime | None,
) -> float | DeltaVUse:
    """
    Gets the delta-v that a sized satellite uses to hold its orbit: each year, or
    over a mission of a number of years, if the solar activity varies.
    """
    orbit, budget, life = satellite.orbit, sized.budget, sized.resources.design_life
    steady = (budget.station_keeping + sizing.other_delta_v) / life if life > 0 else 0.0
    eccentricity = float(orbit.get_eccentricity())
    if not varies_over_time(sizing.activity):
        return steady + (budget.drag / life if life > 0 else 0.0)
    start = orbit.get_epoch() if start is None else start
    count = max(math.ceil(years / _STEP_YEARS), 1)
    step = years / count
    used = [0.0]
    for index in range(count):
        drag = compute_drag_delta_v(
            get_mean_altitude(orbit),
            orbit.get_inclination(),
            sized.ballistic_coefficient,
            step,
            activity=sizing.activity,
            start=shift_time(start, timedelta(seconds=index * step * JULIAN_YEAR_S)),
            eccentricity=eccentricity,
        )
        used.append(used[-1] + float(drag) + steady * step)
    return DeltaVUse(tuple(np.linspace(0, years, count + 1)), tuple(used))


def check_propellant(
    propellant: PropellantSupply,
    kinds: Iterable[Any],
    policy: RestorationPolicy,
    transfers: MissionTransfers | None,
) -> None:
    """
    Checks the propellant of the satellites of a deployment.

    Args:
        propellant (PropellantSupply): The propellant.
        kinds (Iterable[Any]): The types of its satellites.
        policy (RestorationPolicy): The policy of its spares.
        transfers (MissionTransfers | None): The transfers of its satellites, if any.

    Raises:
        ValueError: If a value of the supply is not given, or is not of a type.
        Infeasible: If the supply of a type is used up once a satellite is in its place.
    """
    if not propellant.is_given:
        raise ValueError(
            "the propellant of a deployment needs its delta_v, annual_delta_v, and "
            + "reserve: a MissionPlan with a sizing gives those of its satellites"
        )
    moved = 0.0
    if policy.restore and policy.drift_years is None and transfers is not None:
        moved = transfers.delta_v or 0.0  # (of a spare)
    for kind in kinds:
        if propellant.until(kind, 0.0, moved) <= 0:
            usable = propellant.usable(kind)
            raise Infeasible(
                f"the delta-v of satellites of type {kind!r} beyond their reserve "
                + f"({usable:g} m/s) is used up once they are in place",
                violation=max(moved - usable, _ROUNDING),
            )
