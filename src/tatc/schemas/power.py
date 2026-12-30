"""
Object schemas for the electrical power of spacecraft in operation: the loads
of their activities, and the solar arrays and batteries that supply them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, model_validator


class PowerLoads(BaseModel):
    """
    The electrical loads of a spacecraft by its activity (see
    `tatc.analysis.compute_energy_balance`): an `idle` load at all times, to
    which its other activities add theirs while they last.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    idle: float = Field(
        ...,
        ge=0,
        description="The load (watts) at all times, of the spacecraft and its "
        + "instruments on standby.",
        examples=[40],
    )
    imaging: float | None = Field(
        None,
        ge=0,
        description="The load (watts) that an instrument adds while it "
        + "observes, or `None` for the `power` of its resources (see "
        + "`InstrumentResources`).",
        examples=[60],
    )
    slewing: float = Field(
        0.0,
        ge=0,
        description="The load (watts) that attitude control adds while the "
        + "spacecraft slews to a target.",
        examples=[15],
    )
    transmitting: float | None = Field(
        None,
        ge=0,
        description="The load (watts) that each link adds while it transmits: "
        + "the electrical power into the transmitter, which exceeds its radio "
        + "frequency power (see `Transmitter`). It is required to analyze links.",
        examples=[50],
    )


class PowerSupply(BaseModel):
    """
    The solar arrays and battery that power a spacecraft (see
    `tatc.analysis.compute_energy_balance`), such as those sized for a load
    (see `tatc.sizing.PowerSystem.get_supply`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    array_power: float = Field(
        ...,
        ge=0,
        description="The mean power (watts) that the solar arrays give while "
        + "sunlit, as they face the sun and at the age analyzed.",
        examples=[200],
    )
    battery_capacity: float = Field(
        ...,
        gt=0,
        description="The capacity (watt-hours) of the battery.",
        examples=[150],
    )
    depth_of_discharge: float = Field(
        ...,
        gt=0,
        le=1,
        description="The fraction of the battery's capacity that may be "
        + "discharged, which its cycles over the life limit.",
        examples=[0.3],
    )
    daylight_efficiency: float = Field(
        0.85,
        gt=0,
        le=1,
        description="The efficiency of the path of power from the arrays to the "
        + "load.",
    )
    eclipse_efficiency: float = Field(
        0.65,
        gt=0,
        le=1,
        description="The efficiency of the path of power from the arrays, "
        + "through the battery, to the load.",
    )
    discharge_efficiency: float = Field(
        0.9,
        gt=0,
        le=1,
        description="The efficiency of the path of power from the battery to "
        + "the load.",
    )
    initial_charge: float = Field(
        1.0,
        ge=0,
        le=1,
        description="The charge of the battery at the start, as a fraction of "
        + "its capacity.",
    )

    @model_validator(mode="after")
    def _check_efficiencies(self) -> PowerSupply:
        if self.eclipse_efficiency > self.discharge_efficiency:
            raise ValueError(
                "the eclipse_efficiency (through the battery) must not exceed the "
                + "discharge_efficiency (from the battery)"
            )
        return self

    def get_battery_power(
        self, load: npt.ArrayLike, sunlit: npt.ArrayLike
    ) -> npt.NDArray:
        """
        Gets the power drawn from the battery by loads: in eclipse, all of the
        load, and while sunlit, that which the arrays do not power, or
        (negative) the power that charges the battery, which the load leaves of
        the arrays'. A full battery takes no charge, and an empty one gives no
        power, which this does not consider.

        Args:
            load (numpy.typing.ArrayLike): The loads (watts).
            sunlit (numpy.typing.ArrayLike): Whether the spacecraft is sunlit
                at each.

        Returns:
            numpy.typing.NDArray: The power (watts) by which the charge of the
            battery falls, or if negative, rises.
        """
        load = np.asarray(load, dtype=float)
        direct = self.array_power * self.daylight_efficiency
        drawn = np.where(sunlit, np.maximum(load - direct, 0), load)
        surplus = np.maximum(self.array_power - load / self.daylight_efficiency, 0)
        charging = np.where(sunlit, surplus * self.eclipse_efficiency, 0)
        return (drawn - charging) / self.discharge_efficiency
