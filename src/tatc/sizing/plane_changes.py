"""
Changes of the orbit planes of satellites at once, by a burn where the planes cross,
rather than by a drift of their nodes (see `tatc.sizing.plan_transfer`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from datetime import datetime, timedelta

import numpy as np

from .._core.angles import wrap_degrees
from .._core.time import check_aware, shift_time
from ..constants import EARTH_MEAN_RADIUS, EARTH_MU
from ..schemas.orbit import AllOrbits, GeneralPerturbationsOrbit
from .transfers import (
    OrbitManeuver,
    OrbitTransfer,
    _check_arguments,
    _get_active_elements,
    _get_rates,
    _propagate,
    _wrap_half,
)


def _get_crossing(
    inclinations: tuple[float, float], node_change: float
) -> tuple[float, float, float]:
    """
    Gets the angle between the planes of two orbits (degrees), and the arguments of
    latitude in each (degrees) at which one ascends through the other, from their
    inclinations and the difference of their nodes.
    """
    normals, axes = [], []
    for inclination, node in zip(inclinations, (0.0, node_change)):
        i, o = math.radians(inclination), math.radians(node)
        normal = np.array(
            [math.sin(o) * math.sin(i), -math.cos(o) * math.sin(i), math.cos(i)]
        )
        ascending = np.array([math.cos(o), math.sin(o), 0.0])
        normals.append(normal)
        axes.append((ascending, np.cross(normal, ascending)))
    line = np.cross(normals[0], normals[1])
    size = float(np.linalg.norm(line))
    angle = math.degrees(math.atan2(size, float(np.dot(normals[0], normals[1]))))
    if size < 1e-12:
        # (one plane, as of equatorial orbits: at the first node, as anywhere)
        angle, line = float(round(angle)), axes[0][0]
    first, last = (
        math.degrees(math.atan2(float(line @ ahead), float(line @ node)))
        for node, ahead in axes
    )
    return angle, first, last


def _get_mean_anomaly(true_anomaly: float, eccentricity: float) -> float:
    """Gets the mean anomaly (degrees) of a true anomaly (degrees)."""
    half = math.radians(true_anomaly) / 2
    eccentric = 2 * math.atan2(
        math.sqrt(1 - eccentricity) * math.sin(half),
        math.sqrt(1 + eccentricity) * math.cos(half),
    )
    return math.degrees(eccentric - eccentricity * math.sin(eccentric))


def plan_plane_change(
    orbit: AllOrbits,
    start: datetime,
    *,
    node_change: float = 0.0,
    inclination_change: float = 0.0,
) -> OrbitTransfer:
    """
    Plans a change of the orbit plane of a satellite at once, by a single burn
    where the two planes cross, which the satellite passes twice in each orbit: at
    the first of these from a start.

    This needs much delta-v: about 130 meters per second for each degree between
    the planes in a low Earth orbit. Where there are weeks or months, a drift
    changes the node for far less (the `node_change` of `plan_transfer`).

    The changes of the node and phase of the transfer returned are relative to a
    reference satellite that starts at the same node and argument of latitude in an
    orbit of the final inclination (see `plan_transfer`). The phase changes because
    the arguments of latitude of the two planes differ where they cross.

    All nodes of an equatorial orbit are in one plane: a change of its node needs no
    burn, and leaves the satellite where it is, at another phase from the new node.

    Args:
        orbit (AllOrbits): The orbit.
        start (datetime.datetime): The time from which the satellite may maneuver.
        node_change (float): The change of the right ascension of the ascending node
            (degrees) by the burn.
        inclination_change (float): The change of the inclination (degrees).

    Returns:
        OrbitTransfer: The transfer.

    Raises:
        OrbitError: If the orbit is not near-circular, has decayed by the start, or
            has a period of 225 minutes or longer (a `ValueError`).
        ValueError: If the final inclination is not from 0 to 180 degrees, or the
            start has no time zone.

    Example:
        A burn that moves the plane of a satellite 2 degrees east::

            from datetime import datetime, timezone

            from tatc.schemas import CircularOrbit
            from tatc.sizing import plan_plane_change

            start = datetime(2026, 1, 1, tzinfo=timezone.utc)
            transfer = plan_plane_change(
                CircularOrbit(mean_altitude=700e3, inclination=60, epoch=start),
                start,
                node_change=2,
            )
            transfer.delta_v
    """
    check_aware("start", start)
    elements, switches = _get_active_elements(orbit.to_gp_orbit(), start)
    active = elements[-1]
    axis = float(active.get_semimajor_axis())
    _check_arguments(active.eccentricity, axis, axis, {}, 1)
    inclination = active.inclination + inclination_change
    if not 0 <= inclination <= 180:
        raise ValueError("the final inclination must be from 0 to 180 degrees")
    angle, first, last = _get_crossing((active.inclination, inclination), node_change)
    speed = 2 * math.sqrt(EARTH_MU / axis) * math.sin(math.radians(angle) / 2)
    rates = _get_rates(axis, active.inclination, active.eccentricity)
    final = _get_rates(axis, inclination, active.eccentricity)
    wait = 0.0
    if angle > 0:
        before = _propagate(active, start)

        def get_wait(latitude: float) -> float:
            # (again, as the perigee turns until then)
            seconds = 0.0
            for _ in range(3):
                perigee = before.arg_of_pericenter + rates.perigee * seconds
                anomaly = _get_mean_anomaly(latitude - perigee, active.eccentricity)
                seconds = wrap_degrees(anomaly - before.mean_anomaly) / rates.anomaly
            return seconds

        wait = min(get_wait(first), get_wait(first + 180))
        time = shift_time(start, timedelta(seconds=wait))
        moved = _propagate(active, time, inclination=inclination)
        # (the burn keeps the position, and so the angle from the perigee)
        elements.append(
            moved.model_copy(
                update={
                    "ra_of_asc_node": wrap_degrees(moved.ra_of_asc_node + node_change),
                    "arg_of_pericenter": wrap_degrees(
                        moved.arg_of_pericenter + last - first
                    ),
                }
            )
        )
        switches.append(time)
    elif node_change != 0:
        # (the same orbit, from another node)
        elements[-1] = active.model_copy(
            update={
                "ra_of_asc_node": wrap_degrees(active.ra_of_asc_node + node_change),
                "arg_of_pericenter": wrap_degrees(
                    active.arg_of_pericenter + last - first
                ),
            }
        )
    end = shift_time(start, timedelta(seconds=wait))
    altitude = axis - EARTH_MEAN_RADIUS
    return OrbitTransfer(
        start=start,
        end=end,
        maneuvers=(
            [
                OrbitManeuver(
                    start=end,
                    end=end,
                    delta_v=speed,
                    initial_altitude=altitude,
                    final_altitude=altitude,
                    inclination_change=inclination_change,
                    node_change=node_change,
                )
            ]
            if angle > 0
            else []
        ),
        drift_altitude=altitude,
        drift_time=timedelta(seconds=wait),
        node_change=node_change + (rates.node - final.node) * wait,
        phase_change=_wrap_half(
            last - first + (rates.latitude - final.latitude) * wait
        ),
        orbit=GeneralPerturbationsOrbit(
            elements=elements,
            remove_drag=True,
            element_switch_times=switches if switches else None,
        ),
    )
