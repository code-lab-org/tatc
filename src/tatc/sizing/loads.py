"""
The electrical loads of spacecraft: the duty cycles of their activities, and
the budgets of their loads in daylight and in eclipse.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Annotated

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field

from ..schemas.power import PowerLoads

Duty = Annotated[float, Field(ge=0, le=1)]
"""A fraction of time."""


class DutyCycles(BaseModel):
    """
    The fractions of time that a spacecraft spends on each activity whose load
    adds to its idle load (see `tatc.schemas.PowerLoads`), by which to size its
    power system for the mean loads in daylight and in eclipse. Each is a
    fraction of all of the time, or those of the daylight and of the eclipse of
    an orbit: `(0.5, 0)` for an imager that observes for half of the daylight. As
    the system must power every orbit, they are those of the orbits that need the
    most, rather than means over many orbits.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    imaging: Duty | tuple[Duty, Duty] | None = Field(
        None,
        description="The fraction of time that its instruments observe, all at "
        + "once.",
        examples=[(0.5, 0)],
    )
    slewing: Duty | tuple[Duty, Duty] | None = Field(
        None, description="The fraction of time that it slews."
    )
    transmitting: Duty | tuple[Duty, Duty] | None = Field(
        None,
        description="The fraction of time that it transmits, over one link at a "
        + "time.",
        examples=[0.1],
    )


class LoadItem(BaseModel):
    """
    An electrical load of a spacecraft in its `PowerBudget`.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    name: str = Field(..., description="Its name, such as of an activity.")
    load: float = Field(..., ge=0, description="The load (watts) while it is on.")
    daylight_duty: float = Field(
        1.0, ge=0, le=1, description="The fraction of the daylight that it is on."
    )
    eclipse_duty: float = Field(
        1.0, ge=0, le=1, description="The fraction of the eclipse that it is on."
    )


class PowerBudget(BaseModel):
    """
    The electrical loads of a spacecraft and their margin (see
    `size_spacecraft`).
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    items: tuple[LoadItem, ...] = Field(..., description="The loads.")
    margin: float = Field(
        0.0, ge=0, description="The margin of the loads, as a fraction of them."
    )

    @property
    def peak(self) -> float:
        """float: The load (watts) with every load on at once, and margin."""
        return sum(item.load for item in self.items) * (1 + self.margin)

    @property
    def daylight(self) -> float:
        """float: The mean load (watts) in daylight, with margin."""
        return sum(item.load * item.daylight_duty for item in self.items) * (
            1 + self.margin
        )

    @property
    def eclipse(self) -> float:
        """float: The mean load (watts) in eclipse, with margin."""
        return sum(item.load * item.eclipse_duty for item in self.items) * (
            1 + self.margin
        )

    def to_frame(self) -> pd.DataFrame:
        """
        Tabulates the budget: each load (watts) while it is on (`peak`) and its
        means in `daylight` and in `eclipse`, the `margin`, and the `total`.

        Returns:
            pandas.DataFrame: The table, by `item`.
        """
        rows = {
            item.name: (
                item.load,
                item.load * item.daylight_duty,
                item.load * item.eclipse_duty,
            )
            for item in self.items
        }
        total = (self.peak, self.daylight, self.eclipse)
        rows["margin"] = tuple(
            value * self.margin / (1 + self.margin) for value in total
        )
        rows["total"] = total
        return pd.DataFrame.from_dict(
            rows, orient="index", columns=["peak", "daylight", "eclipse"]
        ).rename_axis("item")


def get_load_items(
    loads: PowerLoads,
    duty: DutyCycles,
    payload_power: float | None,
    n_instruments: int,
) -> tuple[LoadItem, ...]:
    """
    Gets the loads of the activities of a spacecraft and their duty cycles,
    raising a `ValueError` for an activity with only one of them. All of its
    instruments observe at once.
    """
    items = [LoadItem(name="idle", load=loads.idle)]
    imaging = payload_power
    if loads.imaging is not None:
        imaging = loads.imaging * max(1, n_instruments)
    for name, load in (
        ("imaging", imaging),
        ("slewing", loads.slewing),
        ("transmitting", loads.transmitting),
    ):
        cycle = getattr(duty, name)
        if cycle is None:
            if load:
                raise ValueError(
                    f"the load of {name} ({load:g} W) needs its duty cycle: give "
                    + "it (in the sizing's `duty`), which may be 0"
                )
            continue
        if load is None:
            raise ValueError(
                f"the duty cycle of {name} needs its load: give it (in the "
                + "sizing's `loads`"
                + (" or the instruments' resources)" if name == "imaging" else ")")
            )
        daylight, eclipse = cycle if isinstance(cycle, tuple) else (cycle, cycle)
        items.append(
            LoadItem(name=name, load=load, daylight_duty=daylight, eclipse_duty=eclipse)
        )
    return tuple(items)
