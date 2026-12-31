"""
The spacing of the satellites left in a plane of a mission after others fail: the
moves along the plane that spread them evenly again, which close the gap of
those that failed until they are restored, or for good (see
`RestorationPolicy.respacings`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Collection, Sequence
from datetime import datetime
from itertools import accumulate
from typing import TYPE_CHECKING

from ...schemas import Satellite
from ...sizing import get_argument_of_latitude

if TYPE_CHECKING:
    from .events import PlannedPlane
    from .failures import RestorationPolicy
    from .mission import Capability
    from .transfers import TransferPlanner

_EVEN_TOLERANCE = 1.0
"""The difference (degrees) from even spacing within which the satellites of a
plane are evenly spaced."""


def _get_slots(plane: int, orbits: Sequence, time: datetime) -> list[int]:
    """
    Gets the order along the plane of each of its satellites, from the first,
    raising a `ValueError` if they are not evenly spaced.
    """
    spacing = 360 / len(orbits)
    latitudes = [get_argument_of_latitude(orbit, time) for orbit in orbits]
    slots = []
    for latitude in latitudes:
        change = (latitude - latitudes[0]) % 360
        slot = round(change / spacing)
        if abs(change - slot * spacing) > _EVEN_TOLERANCE:
            slot = -1
        slots.append(slot % len(orbits) if slot >= 0 else slot)
    if sorted(slots) != list(range(len(orbits))):
        raise ValueError(
            "respacings need planes of evenly spaced satellites, and those of plane "
            + f"{plane} are not"
        )
    return slots


class PlaneSpacing:
    """
    The places to which the satellites left in the planes of a deployment move
    to be evenly spaced, and the time that they take.

    Args:
        policy (RestorationPolicy): The policy of the deployment.
        planes (Sequence[PlannedPlane]): The planes of the deployment.
        capability (Capability | None): The capability of their satellites.
        planner (TransferPlanner | None): The planner of the transfers of the
            deployment, if any.

    Raises:
        ValueError: If the satellites, or a function to observe them in other
            places, are not given, or if those of a plane are not evenly spaced.
        Infeasible: If the time that they take is computed, and those of a plane
            cannot move along it.
    """

    def __init__(
        self,
        policy: RestorationPolicy,
        planes: Sequence[PlannedPlane],
        capability: Capability | None,
        planner: TransferPlanner | None,
    ):
        if capability is None or not all(
            isinstance(satellite, Satellite) for satellite in capability.satellites
        ):
            raise ValueError(
                "respacings need the satellites of a capability, not their names"
            )
        if capability.windows is None and capability.observe is None:
            raise ValueError(
                "respacings need a capability that observes satellites in other "
                + "places (see Capability)"
            )
        orbits = [satellite.orbit for satellite in capability.satellites]
        if len(orbits) != sum(plane.satellites for plane in planes):
            raise ValueError("the satellites are not those of the planes")
        self.policy = policy
        self.planner = planner
        time = orbits[0].to_gp_orbit().elements[0].epoch
        offsets = [0, *accumulate(plane.satellites for plane in planes)]
        # (one satellite left of two has nowhere better to move)
        self.slots = [
            (
                _get_slots(index, orbits[start:stop], time)
                if stop - start > 2
                else list(range(stop - start))
            )
            for index, (start, stop) in enumerate(zip(offsets[:-1], offsets[1:]))
        ]
        self._memory: dict[tuple[int, frozenset[int]], dict[int, float]] = {}
        # (planned for a first failure, so that whether a design is feasible does
        # not depend on the failures that a simulation draws)
        for plane, slots in enumerate(self.slots):
            if len(slots) > 2:
                self.get_years(plane, max(self.get_shifts(plane, [0]).values()))

    def get_shifts(self, plane: int, missing: Collection[int]) -> dict[int, float]:
        """
        Gets the shifts along the plane that spread its satellites evenly without
        those missing: in their order, so that the largest shift is the least.

        Args:
            plane (int): The plane.
            missing (Collection[int]): The positions without satellites.

        Returns:
            dict[int, float]: the shift (degrees, positive ahead) of each other
                position from its place in the constellation
        """
        key = (plane, frozenset(missing))
        if key not in self._memory:
            slots = self.slots[plane]
            left = sorted(
                (slot, position)
                for position, slot in enumerate(slots)
                if position not in key[1]
            )
            shifts = {position: 0.0 for _, position in left}
            if 1 < len(left) < len(slots):
                behind = [
                    360 * (index / len(left) - slot / len(slots))
                    for index, (slot, _) in enumerate(left)
                ]
                middle = (min(behind) + max(behind)) / 2
                shifts = {
                    # (rounded, so that the same places have the same results)
                    position: round(value - middle, 6) + 0.0
                    for (_, position), value in zip(left, behind)
                }
            self._memory[key] = shifts
        return self._memory[key]

    def get_years(self, plane: int, shift: float) -> float:
        """
        Gets the time (years) in which satellites move along their plane, that of
        the policy or else computed (see `RestorationPolicy.respace_years`).

        Args:
            plane (int): The plane.
            shift (float): The largest shift (degrees).

        Returns:
            float: the time
        """
        if self.policy.respace_years is not None:
            return self.policy.respace_years
        return self.planner.shift(plane, shift)
