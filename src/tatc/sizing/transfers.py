"""
Transfers of satellites between near-circular orbits over time: the maneuvers
that move a satellite to another altitude, orbit plane, or position in its
plane, the delta-v and time they take, and the orbit of the satellite before,
during, and after them, from which analyses collect its observations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import datetime, timedelta
from itertools import accumulate, groupby

import pandas as pd
from pydantic import AwareDatetime, BaseModel, ConfigDict, Field

from .._core.angles import wrap_degrees, wrap_half
from .._core.time import check_aware, get_elapsed_time, shift_time
from ..constants import EARTH_MEAN_RADIUS
from ..schemas.orbit import AllOrbits, GeneralPerturbationsOrbit
from ..schemas.orbit.gp_elements import GeneralPerturbationsElements
from ..utils.orbital import semimajor_axis_to_mean_motion
from ._secular import get_active_elements, get_rates, propagate
from ._transfer_plans import (
    NODE_TOLERANCE,
    TOLERANCE,
    Segment,
    TransferPlan,
    TransferProblem,
    check_arguments,
    find_plan,
)
from .orbits import MAX_ECCENTRICITY, OrbitError

SAME_INCLINATION = 1e-3
"""The difference of inclinations (degrees) of places that one launch reaches."""

_SAME_ALTITUDE = 1e-3
"""The difference of altitudes (meters) below which they are the same, well
above the rounding of a semimajor axis converted from a mean motion."""


class OrbitManeuver(BaseModel):
    """
    A maneuver of a transfer (see `OrbitTransfer`): a Hohmann transfer of two
    burns, at its start and its end (or a burn that only changes the
    plane), or a spiral of continuous thrust from its start to its end.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    start: AwareDatetime = Field(..., description="The start.")
    end: AwareDatetime = Field(..., description="The end.")
    delta_v: float = Field(..., ge=0, description="The delta-v (meters per second).")
    initial_altitude: float = Field(
        ..., description="The mean altitude (meters) before the maneuver."
    )
    final_altitude: float = Field(
        ..., description="The mean altitude (meters) after the maneuver."
    )
    inclination_change: float = Field(
        0.0, description="The change of the inclination (degrees)."
    )
    node_change: float = Field(
        0.0,
        description="The change of the right ascension of the ascending node "
        + "(degrees) by the burn itself (see `plan_plane_change`), not by a drift.",
    )


class OrbitTransfer(BaseModel):
    """
    A transfer of a satellite to another orbit (see `plan_transfer`), whose
    `orbit` follows the satellite before, during, and after it. Give it to a
    satellite to analyze what the satellite observes meanwhile::

        transfer = plan_transfer(satellite.orbit, start, phase_change=60, delta_v=10)
        moved = satellite.model_copy(update={"orbit": transfer.orbit})
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    start: AwareDatetime = Field(..., description="The start of the transfer.")
    end: AwareDatetime = Field(..., description="The arrival in the final orbit.")
    maneuvers: list[OrbitManeuver] = Field(
        ..., description="The maneuvers, in order (none if the orbit does not change)."
    )
    drift_altitude: float = Field(
        ..., description="The mean altitude (meters) at which the satellite drifts."
    )
    drift_time: timedelta = Field(
        ..., description="The time for which the satellite drifts at that altitude."
    )
    node_change: float = Field(
        ...,
        description="The change of the right ascension of the ascending node "
        + "(degrees) at the arrival, relative to the reference satellite (see "
        + "`plan_transfer`).",
    )
    phase_change: float = Field(
        ...,
        description="The change of the argument of latitude (degrees, from -180 to "
        + "180) at the arrival, relative to the reference satellite (see "
        + "`plan_transfer`).",
    )
    orbit: GeneralPerturbationsOrbit = Field(
        ...,
        description="The orbit of the satellite before, during, and after the "
        + "transfer, without drag.",
    )

    @property
    def delta_v(self) -> float:
        """float: The total delta-v (meters per second)."""
        return sum(maneuver.delta_v for maneuver in self.maneuvers)

    @property
    def duration(self) -> timedelta:
        """datetime.timedelta: The time from the start to the arrival."""
        return get_elapsed_time(self.start, self.end)

    def to_frame(self) -> pd.DataFrame:
        """
        Gets the maneuvers as a table.

        Returns:
            pandas.DataFrame: a row per maneuver, with the fields of
                `OrbitManeuver`
        """
        return pd.DataFrame(
            [maneuver.model_dump() for maneuver in self.maneuvers],
            columns=list(OrbitManeuver.model_fields),
        )


def build_transfer(
    problem: TransferProblem,
    plan: TransferPlan,
    elements: list[GeneralPerturbationsElements],
    switches: list[datetime],
    start: datetime,
) -> OrbitTransfer:
    """
    Builds a transfer from its plan, after the elements of the orbit before
    it (and the times of the switches between them), to which it adds.
    """

    def after(seconds: float) -> datetime:
        return shift_time(start, timedelta(seconds=seconds))

    coast = Segment(plan.coast, plan.semimajor_axis, problem.inclination)
    segments = [
        *plan.departure.segments,
        *([coast] if plan.coast > 0 else []),
        *plan.arrival.segments,
        Segment(0.0, problem.final, problem.final_inclination),
    ]
    begins = accumulate((segment.duration for segment in segments), initial=0.0)
    timed = zip(begins, segments)
    # an element for each orbit in turn (but the initial one, whose element is
    # the last of those before)
    current = (problem.initial, problem.inclination)
    for key, group in groupby(timed, key=lambda item: item[1][1:]):
        begin = next(group)[0]
        if key != current:
            time = after(begin)
            elements.append(propagate(elements[-1], time, *key))
            switches.append(time)
            current = key
    arrival = plan.departure.duration + plan.coast
    maneuvers = [
        OrbitManeuver(
            start=after(begin),
            end=after(begin + move.duration),
            delta_v=move.delta_v,
            initial_altitude=origin - EARTH_MEAN_RADIUS,
            final_altitude=target - EARTH_MEAN_RADIUS,
            inclination_change=change,
        )
        for begin, move, origin, target, change in (
            (0.0, plan.departure, problem.initial, plan.semimajor_axis, 0.0),
            (
                arrival,
                plan.arrival,
                plan.semimajor_axis,
                problem.final,
                problem.final_inclination - problem.inclination,
            ),
        )
        if move.delta_v > 0
    ]
    node, phase = problem.gain(segments)
    return OrbitTransfer(
        start=start,
        end=after(plan.duration),
        maneuvers=maneuvers,
        drift_altitude=plan.semimajor_axis - EARTH_MEAN_RADIUS,
        drift_time=timedelta(seconds=plan.coast),
        node_change=node,
        phase_change=wrap_half(phase),
        orbit=GeneralPerturbationsOrbit(
            elements=elements,
            remove_drag=True,
            element_switch_times=switches if switches else None,
        ),
    )


def plan_transfer(
    orbit: AllOrbits,
    start: datetime,
    *,
    altitude: float | None = None,
    node_change: float | None = None,
    phase_change: float | None = None,
    inclination_change: float = 0.0,
    delta_v: float | None = None,
    duration: timedelta | None = None,
    acceleration: float | None = None,
    min_altitude: float = 300e3,
    steps: int = 20,
) -> OrbitTransfer:
    """
    Plans a transfer of a satellite between near-circular orbits: to another
    altitude, orbit plane, or position in its plane, as to deploy the planes
    of a constellation from one launch, to move a spare to the place of a
    failed satellite, or to pass over a place sooner.

    The satellite moves to a drift altitude, drifts there, and moves to its
    final altitude (the three-phase maneuver of McGrath and Macdonald, 2020,
    "General Perturbation Method for Satellite Constellation Deployment Using
    Nodal Precession"). At another altitude, its period differs from the final
    orbit's, which changes its position along the orbit (its phase), and so
    does the precession of its node by the Earth's oblateness, which changes
    its plane, without delta-v but over time. Nodes do not drift apart so
    between polar orbits, of an inclination of 90 degrees.

    The changes of the node and phase are relative to a *reference satellite*,
    which starts at the same node and argument of latitude as the satellite
    but is in the final orbit (its altitude and inclination) from the start,
    as the positions of a constellation are fixed relative to each other. A
    change of the node is as signed: below its final altitude, a satellite
    in a prograde orbit drifts west (a negative change). A phase is reached
    from either side, whichever is sooner. Give neither to go to the final
    orbit at once.

    A drift changes both, by nearly the same ratio at every altitude (hundreds
    of degrees of phase for each of the node). With targets of both, the
    transfer arrives at the phase, and near the node, by at most about half a
    revolution of phase: some tenths of a degree, and never more than 1 degree
    (as a change of inclination could otherwise cause). The changes achieved
    are those of the transfer returned.

    The drift altitude follows from what is limited: the delta-v (`delta_v`),
    for the soonest arrival, or the time (`duration`), for the least delta-v
    (with both, the least delta-v, if within its limit). With neither, the
    satellite drifts in its initial orbit until it leaves for the final one,
    if that reaches the changes, as COSMIC's satellites did.

    By default maneuvers are Hohmann transfers. With an `acceleration`, they
    are spirals of continuous thrust along the velocity, whose arrival later
    than that of impulses counts in the plan.

    The satellite is taken to hold its altitude against drag from the start, whose
    delta-v is not counted (see `tatc.utils.compute_drag_delta_v`, which grows
    fast below 400 km), and its orbit is returned without drag (and without a
    repeat cycle), from where its orbit has it at the start. A transfer of the
    orbit of another transfer, from a later start, continues it.

    Args:
        orbit (AllOrbits): The orbit.
        start (datetime.datetime): The time from which the satellite may
            maneuver.
        altitude (float | None): The mean altitude (meters) of the final
            orbit, or `None` for that of the orbit.
        node_change (float | None): The change of the right ascension of the
            ascending node (degrees) at the arrival, or `None` for any.
        phase_change (float | None): The change of the argument of latitude
            (degrees) at the arrival, or `None` for any.
        inclination_change (float): The change of the inclination (degrees),
            by the last burn at the higher of its altitudes. The nodes
            precess at the rate of the initial inclination until then.
        delta_v (float | None): The most delta-v (meters per second).
        duration (datetime.timedelta | None): The most time to the arrival.
        acceleration (float | None): The acceleration (meters per second
            squared) of continuous thrust, or `None` for impulses.
        min_altitude (float): The least altitude (meters) at which to drift,
            if below those of the initial and final orbits.
        steps (int): The number of steps of the orbit in each spiral.

    Returns:
        OrbitTransfer: The transfer.

    Raises:
        OrbitError: If the orbit is not near-circular, has decayed by the start, or
            has a period of 225 minutes or longer (such as a geosynchronous orbit),
            whose drift the Moon and the Sun also change (a `ValueError`).
        ValueError: If no transfer reaches the changes within the limits, a
            limit is needed, or an argument is invalid.

    Example:
        The deployment of a plane 30 degrees from that of a satellite already
        raised from the same injection orbit::

            from datetime import datetime, timezone

            from tatc.schemas import CircularOrbit
            from tatc.sizing import plan_transfer

            start = datetime(2026, 1, 1, tzinfo=timezone.utc)
            transfer = plan_transfer(
                CircularOrbit(mean_altitude=516e3, inclination=72, epoch=start),
                start,
                altitude=800e3,
                node_change=-30,
            )
            transfer.duration, transfer.delta_v
    """
    check_aware("start", start)
    elements, switches = get_active_elements(orbit.to_gp_orbit(), start)
    active = elements[-1]
    initial = float(active.get_semimajor_axis())
    final = initial if altitude is None else EARTH_MEAN_RADIUS + altitude
    if abs(final - initial) <= _SAME_ALTITUDE:
        final = initial
    seconds = None if duration is None else duration.total_seconds()
    check_arguments(
        active.eccentricity,
        initial,
        final,
        {"delta_v": delta_v, "duration": seconds, "acceleration": acceleration},
        steps,
        min_altitude,
    )
    if not 0 <= active.inclination + inclination_change <= 180:
        raise ValueError("the final inclination must be from 0 to 180 degrees")
    if inclination_change != 0 and acceleration is not None:
        raise ValueError(
            "a change of inclination is modeled for impulses, not an acceleration"
        )
    problem = TransferProblem(
        initial=initial,
        final=final,
        inclination=active.inclination,
        final_inclination=active.inclination + inclination_change,
        eccentricity=active.eccentricity,
        node=node_change,
        phase=phase_change,
        acceleration=acceleration,
        steps=steps,
    )
    plan = find_plan(problem, EARTH_MEAN_RADIUS + min_altitude, delta_v, seconds)
    if plan is None:
        raise ValueError(
            "no transfer reaches the final orbit and the changes of the node and "
            "phase within the limits"
        )
    return build_transfer(problem, plan, elements, switches, start)


_PLACE_TOLERANCE = 0.5
"""The difference of nodes (degrees) within which a satellite is already in the
plane of its place, which it reaches by drifting to its position alone (see
`plan_transfer_to`)."""


def get_mean_elements(orbit: AllOrbits, time: datetime) -> GeneralPerturbationsElements:
    """
    Gets the mean elements of an orbit at a time, without drag from then, whose epoch
    is that time, such as to define places in a constellation relative to a satellite.

    A satellite in a near-circular low orbit is where its orbit has it then, with its
    drag until then, or maintained on its repeat cycle.

    Args:
        orbit (AllOrbits): The orbit.
        time (datetime.datetime): The time.

    Returns:
        GeneralPerturbationsElements: the elements

    Raises:
        OrbitError: If the orbit has decayed by then (a `ValueError`).
        ValueError: If the time has no time zone.
    """
    check_aware("time", time)
    elements, _ = get_active_elements(orbit.to_gp_orbit(), time)
    return propagate(elements[-1], time)


def _get_place(
    orbit: AllOrbits, time: datetime
) -> tuple[GeneralPerturbationsElements, float]:
    """
    Gets the elements of an orbit (without drag) at a time, and its argument of
    latitude (degrees).
    """
    element = get_mean_elements(orbit, time)
    return element, element.arg_of_pericenter + element.mean_anomaly


def get_argument_of_latitude(orbit: AllOrbits, time: datetime) -> float:
    """
    Gets the mean argument of latitude of a satellite at a time: its mean angle
    along its orbit from the ascending node (see `get_mean_elements`), such as to
    compare the positions of the satellites of one plane.

    Args:
        orbit (AllOrbits): The orbit.
        time (datetime.datetime): The time.

    Returns:
        float: the argument of latitude (degrees, from 0 to 360)

    Raises:
        OrbitError: If the orbit has decayed by then (a `ValueError`).
        ValueError: If the time has no time zone.
    """
    return wrap_degrees(_get_place(orbit, time)[1])


def plan_transfer_to(
    orbit: AllOrbits,
    target: AllOrbits,
    start: datetime,
    *,
    delta_v: float | None = None,
    duration: timedelta | None = None,
    acceleration: float | None = None,
    min_altitude: float = 300e3,
) -> OrbitTransfer:
    """
    Plans a transfer of a satellite to the place of another: to its altitude,
    inclination, node, and position along its orbit, such as of a satellite
    launched to an injection orbit to its place in a constellation, or of a spare
    to that of a failed satellite (see `plan_transfer`).

    The node is reached by drifting west or east, whichever is better. The
    satellite arrives at the position of the target, and within a degree of its
    node: from a node within half a degree, it only drifts to the position.

    Args:
        orbit (AllOrbits): The orbit of the satellite.
        target (AllOrbits): The orbit of the place to reach.
        start (datetime.datetime): The time from which the satellite may
            maneuver.
        delta_v (float | None): The most delta-v (meters per second), for the
            soonest arrival.
        duration (datetime.timedelta | None): The most time to the arrival, for
            the least delta-v. With neither, the satellite drifts in its
            initial orbit.
        acceleration (float | None): The acceleration (meters per second
            squared) of continuous thrust, or `None` for impulses. It does not
            change the inclination, which must be within 0.001 degrees of that of
            the place.
        min_altitude (float): The least altitude (meters) at which to drift.

    Returns:
        OrbitTransfer: the transfer

    Raises:
        OrbitError: If an orbit is not near-circular, or has a period of 225
            minutes or longer (a `ValueError`).
        ValueError: If no transfer reaches the place within the limits, or an
            argument is invalid.
    """
    check_aware("start", start)
    initial, latitude = _get_place(orbit, start)
    final, final_latitude = _get_place(target, start)
    node = wrap_degrees(final.ra_of_asc_node - initial.ra_of_asc_node)
    change = final.inclination - initial.inclination
    if final.eccentricity > MAX_ECCENTRICITY:
        raise OrbitError(
            f"transfers are between near-circular orbits, not of an eccentricity "
            f"of {final.eccentricity:.4g} (above {MAX_ECCENTRICITY})"
        )
    # (from the plane of the place, first to the position alone, which takes far
    # less than a drift of its node)
    changes = [node - 360, node]
    # (nor does a satellite by continuous thrust change an inclination that differs as
    # little as drag makes it)
    same = TOLERANCE if acceleration is None else SAME_INCLINATION
    if min(node, 360 - node) <= _PLACE_TOLERANCE:
        changes.insert(0, None)
    plans, errors = [], []
    for node_change in changes:
        try:
            plan = plan_transfer(
                orbit,
                start,
                altitude=float(final.get_semimajor_axis()) - EARTH_MEAN_RADIUS,
                node_change=node_change,
                phase_change=final_latitude - latitude,
                inclination_change=0.0 if abs(change) < same else change,
                delta_v=delta_v,
                duration=duration,
                acceleration=acceleration,
                min_altitude=min_altitude,
            )
        except OrbitError:
            raise
        except ValueError as error:
            errors.append(error)
            continue
        if abs(wrap_half(plan.node_change - node)) <= NODE_TOLERANCE:
            plans.append(plan)
            if node_change is None:
                break
    if not plans:
        raise (
            errors[0]
            if errors
            else ValueError("no transfer reaches the place within the limits")
        )
    if duration is None:
        return min(plans, key=lambda plan: (plan.duration, plan.delta_v))
    return min(plans, key=lambda plan: (round(plan.delta_v, 6), plan.duration))


def _choose_first(nodes: Sequence[float], rate: float) -> int:
    """
    Chooses the satellite of a launch to inject where it needs no drift, by the
    nodes (degrees) of their places: that from which the others are the least
    drift away, in the direction of the rate at which nodes drift (the first of
    those, if several).
    """
    sign = -1.0 if rate < 0 else 1.0

    def span(node: float) -> float:
        # (a place behind by no more than the tolerance is not a turn away)
        drifts = [(sign * (other - node) + _PLACE_TOLERANCE) % 360 for other in nodes]
        return round(max(drifts), 6)

    return min(range(len(nodes)), key=lambda index: span(nodes[index]))


def plan_launch_transfers(
    targets: Sequence[AllOrbits],
    start: datetime,
    altitude: float,
    *,
    delta_v: float | None = None,
    acceleration: float | None = None,
    min_altitude: float = 300e3,
) -> list[OrbitTransfer]:
    """
    Plans the transfers of the satellites of one launch from its injection orbit
    to their places, such as of all the planes of a constellation (see
    `plan_transfer_to`). The launch injects them together in a circular orbit at
    an altitude and their inclination, whose node is that from which one plane is
    reached by the raise alone: the plane from which the others are the least
    drift away. They then drift to the others, each until its own.

    With a `delta_v`, each satellite arrives as soon as it allows, by drifting at
    a lower altitude (or a higher one). Without, each waits in the injection
    orbit until it raises its orbit, as COSMIC's satellites did, which takes the
    least delta-v.

    Args:
        targets (Sequence[AllOrbits]): The orbits of the places of the
            satellites, of one inclination.
        start (datetime.datetime): The time of the injection.
        altitude (float): The mean altitude (meters) of the injection orbit.
        delta_v (float | None): The most delta-v (meters per second) of each
            satellite, or `None` to wait in the injection orbit.
        acceleration (float | None): The acceleration (meters per second
            squared) of continuous thrust, or `None` for impulses.
        min_altitude (float): The least altitude (meters) at which to drift.

    Returns:
        list[OrbitTransfer]: the transfer of each satellite

    Raises:
        OrbitError: If an orbit is not near-circular, or has a period of 225
            minutes or longer (a `ValueError`).
        ValueError: If no transfer reaches a place within the delta-v, the
            inclinations of the places differ, or an argument is invalid.

    Example:
        Six satellites in planes 30 degrees apart, launched together::

            from datetime import datetime, timezone

            from tatc.schemas import CircularOrbit
            from tatc.sizing import plan_launch_transfers

            start = datetime(2026, 1, 1, tzinfo=timezone.utc)
            places = [
                CircularOrbit(
                    mean_altitude=800e3,
                    inclination=72,
                    right_ascension_ascending_node=30 * plane,
                    epoch=start,
                )
                for plane in range(6)
            ]
            transfers = plan_launch_transfers(places, start, 516e3)
            years = [transfer.duration.days / 365.25 for transfer in transfers]
    """
    check_aware("start", start)
    if altitude <= 0:
        raise ValueError("the altitude must be positive")
    if not targets:
        return []
    places = [_get_place(target, start) for target in targets]
    inclinations = [element.inclination for element, _ in places]
    if max(inclinations) - min(inclinations) > SAME_INCLINATION:
        raise ValueError(
            "the satellites of a launch are injected at one inclination, not from "
            f"{min(inclinations):.4g} to {max(inclinations):.4g} degrees"
        )
    axis = EARTH_MEAN_RADIUS + altitude
    element = places[0][0]
    final = float(element.get_semimajor_axis())
    drift = axis if abs(axis - final) > _SAME_ALTITUDE else final - _SAME_ALTITUDE
    rates = [
        get_rates(value, element.inclination, element.eccentricity).node
        for value in (drift, final)
    ]
    first = _choose_first(
        [element.ra_of_asc_node for element, _ in places], rates[0] - rates[1]
    )

    def inject(element: GeneralPerturbationsElements, node: float, latitude: float):
        """The injection orbit of a satellite, at its own inclination."""
        update = {
            "mean_motion": float(semimajor_axis_to_mean_motion(axis)),
            "ra_of_asc_node": wrap_degrees(node),
            "mean_anomaly": wrap_degrees(latitude - element.arg_of_pericenter),
        }
        return GeneralPerturbationsOrbit(
            elements=[element.model_copy(update=update)], remove_drag=True
        )

    # that of the first, whose raise ends at its place, from which follow the
    # node and latitude of the injection
    element, latitude = places[first]
    direct = plan_transfer(
        inject(element, element.ra_of_asc_node, latitude),
        start,
        altitude=float(element.get_semimajor_axis()) - EARTH_MEAN_RADIUS,
        delta_v=delta_v,
        acceleration=acceleration,
    )
    node = element.ra_of_asc_node - direct.node_change
    latitude -= direct.phase_change
    return [
        plan_transfer_to(
            inject(element, node, latitude),
            target,
            start,
            delta_v=delta_v,
            acceleration=acceleration,
            min_altitude=min_altitude,
        )
        for target, (element, _) in zip(targets, places)
    ]
