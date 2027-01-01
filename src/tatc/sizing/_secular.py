"""
The drift of orbits by their secular rates, with which SGP4 propagates them without drag:
the elements of an orbit at a time, and from there on.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime
from functools import lru_cache
from typing import NamedTuple

from .._core.angles import wrap_degrees
from .._core.time import to_utc
from ..schemas.orbit import GeneralPerturbationsOrbit
from ..schemas.orbit.gp_elements import GeneralPerturbationsElements
from ..utils.orbital import semimajor_axis_to_mean_motion
from ._drag_release import fit_without_drag
from .orbits import DEEP_SPACE_PERIOD_S, MAX_ECCENTRICITY, OrbitError


class Rates(NamedTuple):
    """The secular rates of an orbit (degrees per second)."""

    node: float
    perigee: float
    anomaly: float

    @property
    def latitude(self) -> float:
        """float: The rate of the mean argument of latitude."""
        return self.perigee + self.anomaly


@lru_cache(maxsize=65_536)
def get_rates(semimajor_axis: float, inclination: float, eccentricity: float) -> Rates:
    """
    Gets the secular rates of an orbit by which SGP4 propagates it without
    drag, so that the orbit of a transfer arrives where it is planned to.
    """
    satrec = GeneralPerturbationsElements(
        epoch=_REFERENCE_EPOCH,
        inclination=inclination,
        mean_motion=semimajor_axis_to_mean_motion(semimajor_axis),
        eccentricity=eccentricity,
        ra_of_asc_node=0,
        arg_of_pericenter=0,
        mean_anomaly=0,
    ).to_satrec()
    return Rates(
        *(
            math.degrees(rate) / 60
            for rate in (satrec.nodedot, satrec.argpdot, satrec.mdot)
        )
    )


_REFERENCE_EPOCH = to_utc(datetime.fromisoformat("2000-01-01T00:00:00+00:00"))
"""An epoch for the secular rates, which do not depend on it."""


def get_active_elements(
    orbit: GeneralPerturbationsOrbit, start: datetime
) -> tuple[list[GeneralPerturbationsElements], list[datetime]]:
    """
    Gets the elements of an orbit (without drag) used until a time, and the
    times of the switches between them. The last is of an epoch no later than
    the time.

    With drag, or a repeat cycle, the last is that which has the satellite where it is
    by then, and follows it without them (of a near-circular orbit in which satellites
    transfer: others are taken without them from their epochs).
    """
    index = orbit.get_element_index(start)
    elements = [element.without_drag() for element in orbit.elements[: index + 1]]
    switches = orbit.element_switch_times
    if switches is None:
        epochs = [to_utc(epoch) for epoch in orbit.get_element_epochs()]
        switches = [a + (b - a) / 2 for a, b in zip(epochs[:-1], epochs[1:])]
    active = orbit.elements[index]
    is_free = orbit.repeat_cycle is None and (orbit.remove_drag or not active.has_drag)
    if not (
        is_free
        or active.eccentricity > MAX_ECCENTRICITY
        or active.get_orbit_period().total_seconds() >= DEEP_SPACE_PERIOD_S
    ):
        released = fit_without_drag(
            GeneralPerturbationsOrbit(
                elements=[active],
                remove_drag=orbit.remove_drag,
                repeat_cycle=orbit.repeat_cycle,
            ),
            propagate(elements[-1], start),
            start,
        )
        if released is None:
            raise OrbitError(f"the orbit has decayed by {to_utc(start).isoformat()}")
        elements[-1] = released
    elif to_utc(elements[-1].epoch) > to_utc(start):
        elements[-1] = propagate(elements[-1], start)
    return elements, list(switches[:index])


def propagate(
    element: GeneralPerturbationsElements,
    time: datetime,
    semimajor_axis: float | None = None,
    inclination: float | None = None,
) -> GeneralPerturbationsElements:
    """
    Gets the element (without drag) of an orbit at another time, by its
    secular rates, and in an orbit of another semimajor axis and inclination
    from then.
    """
    rates = get_rates(
        element.get_semimajor_axis(), element.inclination, element.eccentricity
    )
    elapsed = (to_utc(time) - to_utc(element.epoch)).total_seconds()
    update = {
        "epoch": time,
        "ra_of_asc_node": wrap_degrees(element.ra_of_asc_node + rates.node * elapsed),
        "arg_of_pericenter": wrap_degrees(
            element.arg_of_pericenter + rates.perigee * elapsed
        ),
        "mean_anomaly": wrap_degrees(element.mean_anomaly + rates.anomaly * elapsed),
    }
    if semimajor_axis is not None:
        update["mean_motion"] = float(semimajor_axis_to_mean_motion(semimajor_axis))
    if inclination is not None:
        update["inclination"] = inclination
    return element.model_copy(update=update)
