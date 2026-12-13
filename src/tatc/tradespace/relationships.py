"""
Cost-estimating relationships of a study's own: costs that grow as powers
of the parameters of a design (such as the dry mass of a bus, the power of
a payload, or the aperture of an instrument), fit to past missions over
ranges of their parameters, in the amounts of a year (their currency).

TAT-C bundles no relationships (see `tatc.tradespace.missions.cost`), whose common
forms are restricted or need calibration to an organization's experience.
`CostRelationship` evaluates those a study gives, checks that a design lies
within the ranges they were fit over (rejecting designs outside them as
infeasible, see `Infeasible`, unless they extrapolate), and escalates their
amounts to the year of the study's costs (`escalate`), so that their sums
are the costs of a `SatelliteCost` or `Component`::

    BUS = CostRelationship(1.2, 0.8, ranges=(50, 1000), year=2015, index=INDEX)
    PAYLOAD = CostRelationship(0.5, {"mass": 0.6, "power": 0.3}, year=2020, index=INDEX)

    def cost_model(d):
        first_unit = BUS(d.bus_mass, year=2025) + PAYLOAD(mass=d.mass, power=d.power, year=2025)
        return CostModel(SatelliteCost(development=3 * first_unit, first_unit=first_unit))

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

import numpy as np

from .nodes import Infeasible

Escalation = float | Mapping[int, float]
"""The escalation of amounts between years: an annual rate (such as 0.025),
or an index of each year (such as a published inflation index), whose ratio
between two years scales amounts from one to the other."""


def escalate(amount: Any, year: float, to: float, escalation: Escalation = 0.0) -> Any:
    """
    Escalates an amount of the currency of a year to that of another: by an
    annual rate, `amount * (1 + rate) ** (to - year)`, or by an index of
    each year, `amount * index[to] / index[year]`.

    Args:
        amount (float | numpy.ndarray): The amount (or amounts).
        year (float): The year of its currency.
        to (float): The year to escalate it to.
        escalation (float | Mapping[int, float]): The annual rate, or the
            index of each year.

    Returns:
        float | numpy.ndarray: the escalated amount

    Raises:
        ValueError: if the index lacks a year, or the rate is not greater
            than -1.
    """
    if isinstance(escalation, Mapping):
        missing = [y for y in (year, to) if y not in escalation]
        if missing:
            raise ValueError(f"the index of escalation has no years {missing}")
        return amount * (float(escalation[to]) / float(escalation[year]))
    if escalation <= -1:
        raise ValueError("the rate of escalation must be greater than -1")
    return amount * (1 + float(escalation)) ** (to - year)


Range = tuple[float, float]
"""The range of a parameter (inclusive): its least and greatest values."""


@dataclass(frozen=True)
class CostRelationship:  # pylint: disable=too-many-instance-attributes
    """
    A cost-estimating relationship: a cost that grows as a power of one
    parameter of a design, or as a product of powers of several,

        cost = constant + coefficient * x ** exponent
        cost = constant + coefficient * x1 ** e1 * x2 ** e2 * ...

    (with each parameter divided by its reference value, if given, such as
    the parameters of a benchmark mission), in the amounts of a year (its
    currency), fit over the ranges of the parameters of past missions. A
    relationship of one parameter is called with its value (`cer(120.0)`),
    and of several with their values by name (`cer(mass=120.0,
    power=300.0)`), as numbers or arrays (such as of many designs at once).

    A design outside the ranges of a relationship is rejected as infeasible
    (see `Infeasible`, which a `Study` records), as its cost is not
    estimated by the relationship, unless the relationship extrapolates
    (`extrapolate`). Its amounts are escalated to another year by an annual
    rate or an index of each year (`index`, see `escalate`).

    Args:
        coefficient (float): The coefficient.
        exponents (float | Mapping[str, float]): The exponent of the
            parameter, or of each parameter (by name).
        constant (float): The constant (such as a fixed cost).
        ranges (tuple[float, float] | Mapping[str, tuple[float, float]] |
            None): The least and greatest value of the parameter (or of each
            parameter, by name, some of which may be omitted) over which the
            relationship was fit, or `None` for any.
        references (float | Mapping[str, float] | None): The value of the
            parameter (or of each, by name) that divides it, or `None`.
        year (int | None): The year of the currency of its amounts, or
            `None` (amounts of any year, not escalated).
        index (float | Mapping[int, float]): The annual rate of escalation,
            or an index of each year (see `escalate`).
        extrapolate (bool): Whether to estimate costs outside the ranges,
            or else to reject them as infeasible.
    """

    coefficient: float
    exponents: float | Mapping[str, float] = 1.0
    constant: float = 0.0
    ranges: Range | Mapping[str, Range] | None = None
    references: float | Mapping[str, float] | None = None
    year: int | None = None
    index: Escalation = 0.0
    extrapolate: bool = False

    def __post_init__(self):
        names = self.parameters
        for label, value in (("ranges", self.ranges), ("references", self.references)):
            if value is None:
                continue
            if names is None and isinstance(value, Mapping):
                raise ValueError(
                    f"{label} of a relationship of one parameter is not a mapping"
                )
            if names is not None and not isinstance(value, Mapping):
                raise ValueError(
                    f"{label} of a relationship of several parameters is by name"
                )
            if names is not None:
                unknown = set(value) - set(names)
                if unknown:
                    raise ValueError(
                        f"{label} of unknown parameters: {sorted(unknown)}"
                    )
        for low, high in self._ranges().values():
            if low > high:
                raise ValueError("a range is its least and then its greatest value")

    @property
    def parameters(self) -> tuple[str, ...] | None:
        """tuple[str, ...] | None: The names of the parameters, or `None` for
        a relationship of one parameter."""
        if isinstance(self.exponents, Mapping):
            return tuple(self.exponents)
        return None

    def _ranges(self) -> dict[str | None, Range]:
        """Gets the range of each parameter (`None` for the parameter of a
        relationship of one)."""
        if self.ranges is None:
            return {}
        if isinstance(self.ranges, Mapping):
            return {name: (float(r[0]), float(r[1])) for name, r in self.ranges.items()}
        return {None: (float(self.ranges[0]), float(self.ranges[1]))}

    def _reference(self, name: str | None) -> float:
        """Gets the reference value of a parameter (1 if none)."""
        if self.references is None:
            return 1.0
        if isinstance(self.references, Mapping):
            return float(self.references.get(name, 1.0))
        return float(self.references)

    def within(self, *value: Any, **values: Any) -> Any:
        """
        Gets whether parameters are within the ranges of the relationship.

        Args:
            *value (float | numpy.ndarray): The value of the parameter of a
                relationship of one parameter.
            **values (float | numpy.ndarray): The value of each parameter
                of a relationship of several, by name.

        Returns:
            bool | numpy.ndarray: whether they are within the ranges
        """
        given = self._values(value, values)
        inside: Any = True
        for name, (low, high) in self._ranges().items():
            x = np.asarray(given[name], dtype=float)
            inside = inside & (x >= low) & (x <= high)
        return bool(inside) if np.ndim(inside) == 0 else inside

    def _values(
        self, value: tuple[Any, ...], values: Mapping[str, Any]
    ) -> dict[str | None, Any]:
        """Gets the value of each parameter (`None` for the parameter of a
        relationship of one), checking that every parameter is given."""
        names = self.parameters
        if names is None:
            if len(value) != 1 or values:
                raise TypeError("a relationship of one parameter takes one value")
            return {None: value[0]}
        if value:
            raise TypeError(f"give the parameters by name: {list(names)}")
        if set(values) != set(names):
            raise TypeError(
                f"expected the parameters {list(names)}, not {sorted(values)}"
            )
        return dict(values)

    def __call__(self, *value: Any, year: int | None = None, **values: Any) -> Any:
        """
        Estimates a cost.

        Args:
            *value (float | numpy.ndarray): The value of the parameter of a
                relationship of one parameter.
            year (int | None): The year of the currency of the cost, to
                which the relationship's amounts are escalated (see
                `index`), or `None` for the relationship's own.
            **values (float | numpy.ndarray): The value of each parameter
                of a relationship of several, by name.

        Returns:
            float | numpy.ndarray: the cost

        Raises:
            Infeasible: if a parameter is outside its range, and the
                relationship does not extrapolate.
            ValueError: if a year is given to a relationship without one.
        """
        given = self._values(value, values)
        if not self.extrapolate and not np.all(self.within(*value, **values)):
            raise Infeasible(
                "parameters outside the ranges of a cost-estimating relationship: "
                + ", ".join(
                    f"{'value' if name is None else name} in [{low:g}, {high:g}]"
                    for name, (low, high) in self._ranges().items()
                )
            )
        exponents = (
            dict(self.exponents)
            if isinstance(self.exponents, Mapping)
            else {None: self.exponents}
        )
        product: Any = 1.0
        for name, exponent in exponents.items():
            x = np.asarray(given[name], dtype=float) / self._reference(name)
            product = product * x ** float(exponent)
        cost = self.constant + self.coefficient * product
        if year is not None and year != self.year:
            if self.year is None:
                raise ValueError("a relationship without a year is not escalated")
            cost = escalate(cost, self.year, year, self.index)
        return float(cost) if np.ndim(cost) == 0 else cost

    def scaled(self, factor: float) -> CostRelationship:
        """
        Gets the relationship scaled by a factor (its constant and
        coefficient), such as a calibration to an organization's costs, or
        a wrap of its costs (such as of systems engineering and management).

        Args:
            factor (float): The factor.

        Returns:
            CostRelationship: the scaled relationship
        """
        return dataclasses.replace(
            self, coefficient=self.coefficient * factor, constant=self.constant * factor
        )
