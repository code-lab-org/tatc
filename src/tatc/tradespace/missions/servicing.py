"""
The servicing of the satellites of a mission in orbit: servicers that refuel
satellites and repair those that fail, by the policy of the mission (see
`RestorationPolicy.servicing`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal, NamedTuple

from .delays import Delay, check_delay

if TYPE_CHECKING:
    from .transfers import TransferPlanner

ServicingPurpose = Literal["repair", "refuel"]
"""The purposes of the servicing of a satellite (see `Servicing`)."""


@dataclass(frozen=True)
class ServicingPolicy:  # pylint: disable=too-many-instance-attributes
    """
    How servicers refuel and repair the satellites of a mission in orbit (see
    `RestorationPolicy.servicing`).

    A satellite is refueled (`refuel`) if its propellant limits its life (see
    `PropellantSupply`): from `RestorationPolicy.anticipation_years` before it runs
    out, for which it operates until then, or else once that it did is known. It then
    has all of its propellant again, and the rest of its life.

    A satellite that fails otherwise, or that loses a critical instrument (see
    `RestorationPolicy.critical_instruments`), can be repaired with a probability
    (`repairable`), drawn at each failure. It is then as good as new: its life, its
    instruments, and its propellant are those of a satellite just launched. Those lost
    in a launch or on the way to their places are not repaired.

    A satellite to be serviced is not replaced, unless by a spare in orbit, in which
    case it becomes a spare of its plane once it is serviced. Otherwise it returns to
    its place. Planned replacements (at the end of the design life of satellites, see
    `DeploymentSchedule`) are launched all the same, and end the servicing of those
    they replace: for satellites that are refueled to last longer, give the schedule a
    longer design life. A satellite that may not be serviced (again) is replaced by the
    policy, if it restores those that fail. One that cannot be repaired after it lost a
    critical instrument is refueled all the same, until its replacement is ordered.

    By default, a servicer is free whenever one is needed, as of a provider with many.
    With a number of `servicers`, each services one satellite at a time, and the others
    wait in the order in which they were requested, for the servicer that reaches them
    the soonest. Servicers do not fail. They are in orbit from the first launch (or from
    `available_years` after it), their planes spread evenly over those of the
    constellation, and each stays where it last was until it is needed again. The time
    for them to travel is given, or computed from the orbits of the satellites (see
    `tatc.sizing.plan_transfer_to`): planes apart are reached by drifting at another
    altitude, which takes months in low orbits.

    Args:
        refuel (bool): Whether satellites are refueled.
        repairable (float): The probability that a satellite that fails can be repaired.
        travel_years (float | Delay | None): The time for a servicer to reach a
            satellite, or `None` to compute it from their orbits, within the
            `servicer_delta_v` (of a number of servicers).
        service_years (float | Delay): The time to service a satellite once it is
            reached.
        turnaround_years (float | Delay): The time after each service before the
            servicer is free, such as to return to a depot.
        servicers (int | None): The number of servicers, or `None` if one is always
            free.
        servicer_delta_v (float | None): The most delta-v (meters per second) that a
            servicer uses to reach each satellite.
        max_services (int | None): The most times that each satellite is serviced, or
            `None` for any number.
        available_years (float): The time after the first launch from which satellites
            are serviced. Those that need it before are not, but for those foreseen to
            run out of propellant, if they then do so after it and are not replaced.

    Example:
        Two servicers that refuel satellites half a year before they run out, and
        repair a quarter of those that fail::

            from tatc.tradespace import RestorationPolicy, ServicingPolicy

            policy = RestorationPolicy(
                servicing=ServicingPolicy(
                    repairable=0.25, servicers=2, travel_years=0.2
                ),
                anticipation_years=0.5,
            )
    """

    refuel: bool = True
    repairable: float = 0.0
    travel_years: float | Delay | None = 0.25
    service_years: float | Delay = 0.0
    turnaround_years: float | Delay = 0.0
    servicers: int | None = None
    servicer_delta_v: float | None = None
    max_services: int | None = None
    available_years: float = 0.0

    def __post_init__(self):  # pylint: disable=too-many-branches
        if not 0 <= self.repairable <= 1:
            raise ValueError("repairable must be a probability")
        if not self.refuel and self.repairable == 0:
            raise ValueError("servicers must refuel satellites or repair them")
        for name in ("travel_years", "service_years", "turnaround_years"):
            if getattr(self, name) is not None:
                check_delay(getattr(self, name), name)
            elif name != "travel_years":
                raise TypeError(f"{name} must be a number of years or a Delay")
        for name, least in (("servicers", 1), ("max_services", 0)):
            value = getattr(self, name)
            if value is None:
                continue
            if value != int(value) or value < least:
                raise ValueError(f"{name} must be an integer of at least {least}")
            object.__setattr__(self, name, int(value))
        if not self.available_years >= 0:
            raise ValueError("available_years must not be negative")
        if self.servicer_delta_v is not None and not self.servicer_delta_v > 0:
            raise ValueError("servicer_delta_v must be positive")
        if self.travel_years is None:
            if self.servicers is None or self.servicer_delta_v is None:
                raise ValueError(
                    "a travel_years of None is computed from a number of servicers and "
                    + "their servicer_delta_v"
                )
        elif self.servicer_delta_v is not None:
            raise ValueError("servicer_delta_v needs a travel_years of None")


class Servicing(NamedTuple):
    """
    A visit of a servicer to a satellite (see `RestorationPolicy.servicing` and
    `MissionHistory.servicings`).
    """

    requested: float
    """float: When it was requested (years from the start of development)."""
    begun: float
    """float: When the servicer started to travel to the satellite."""
    completed: float
    """float: When the satellite is serviced."""
    freed: float
    """float: When the servicer is free again."""
    plane: int
    """int: The plane of the satellite (its index)."""
    position: int
    """int: The position of the satellite when it needed the service."""
    purpose: ServicingPurpose
    """str: `"repair"` or `"refuel"`."""
    servicer: int | None
    """int | None: The servicer (its index), or `None` if one is always free."""
    done: bool
    """bool: Whether the satellite was serviced: not if it was replaced or retired, or
    failed for good, meanwhile, or the mission ended before."""


def get_servicer_places(
    servicers: int, planes: Iterable[tuple[int, int]]
) -> list[tuple[int, int]]:
    """
    Gets where servicers start, spread evenly over the planes of a constellation.

    Args:
        servicers (int): The number of servicers.
        planes (Iterable[tuple[int, int]]): The index and satellites of each plane.

    Returns:
        list[tuple[int, int]]: the plane and position of each
    """
    built = [plane for plane, satellites in planes if satellites > 0]
    return [(built[k * len(built) // servicers], 0) for k in range(servicers)]


def check_servicing(
    policy: ServicingPolicy,
    limits_lives: bool,
    planner: TransferPlanner | None,
) -> None:
    """
    Checks the servicing of the satellites of a deployment.

    Args:
        policy (ServicingPolicy): The policy.
        limits_lives (bool): Whether the propellant of the satellites limits their
            lives.
        planner (TransferPlanner | None): The planner of the transfers of servicers, if
            their travel is computed.

    Raises:
        ValueError: If satellites are to be refueled only, and never need it.
        Infeasible: If a servicer cannot travel between two satellites.
    """
    if policy.repairable == 0 and not limits_lives:
        raise ValueError(
            "satellites whose propellant does not limit their lives are not refueled: "
            + "give the mission its propellant (see PropellantSupply)"
        )
    if planner is not None:
        for source, target in planner.distinct_trips():
            planner.visit(source, target, 0.0, policy.servicer_delta_v)
