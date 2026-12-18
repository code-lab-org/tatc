"""
Object schema for common ground track constellations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from datetime import timedelta
from typing import Any, Literal

from pydantic import Field

from ...utils.formatting import zero_pad
from ..orbit import AllOrbits
from .base_constellation import BaseConstellation
from .satellite import Satellite
from .train import get_trailing_offsets


class CommonGroundTrackConstellation(BaseConstellation):
    """
    A constellation whose member satellites follow a common ground track,
    each trailing a seed orbit by its own delay: at any time, a member
    occupies (in the Earth-fixed frame) the position of the seed orbit its
    delay earlier. Unlike a `TrainConstellation`, whose satellites are
    evenly spaced, the delays may be arbitrary, as for a pattern designed
    for regional coverage (see `tatc.analysis.design_constellation_pattern`).

    On a repeat ground track (for example, a `RepeatGroundTrackOrbit`), a
    member's access to any point repeats that of the seed orbit, shifted by
    its delay (Lee et al., 2020). The seed orbit itself need not hold a
    member: a member trails it by a delay of zero.

    Members are derived from the seed orbit by the secular rates of SGP4.
    For orbits whose periods are 225 minutes or more, SGP4 adds perturbations
    of the Moon and Sun that depend on the time, not only on the elements,
    so that members stray from the seed's ground track (by kilometers over
    delays of hours), and their access only approximates the seed's
    shifted.
    """

    type: Literal["common_ground_track"] = Field(
        default="common_ground_track", description="Space system type discriminator."
    )
    orbit: AllOrbits = Field(
        ..., description="Seed orbit, which the members trail along its ground track."
    )
    delays: list[timedelta] = Field(
        ...,
        description="The delay by which each member trails the seed orbit "
        + "along its ground track.",
        min_length=1,
    )

    @classmethod
    def from_pattern(
        cls,
        orbit: AllOrbits,
        pattern: Sequence[int],
        steps: int,
        **fields: Any,
    ) -> CommonGroundTrackConstellation:
        """
        Creates a constellation from a pattern: the time steps (of `steps`
        equal steps in the repeat cycle of the orbit) at which members trail
        the seed orbit, such as one designed by
        `tatc.analysis.design_constellation_pattern`.

        Args:
            orbit (AllOrbits): The seed orbit, maintained on a repeat ground track.
            pattern (Sequence[int]): The time steps (from 0 to `steps` - 1)
                by which members trail the seed orbit.
            steps (int): The number of time steps in the repeat cycle.
            **fields (Any): Other fields of the constellation (such as its
                `name` and `instruments`).

        Returns:
            CommonGroundTrackConstellation: the constellation
        """
        cycle = orbit.to_gp_orbit().get_repeat_cycle()
        if cycle is None:
            raise ValueError("the orbit has no repeat cycle")
        if any(not 0 <= step < steps for step in pattern):
            raise ValueError(f"pattern time steps must be from 0 to {steps - 1}")
        return cls(
            orbit=orbit,
            delays=[cycle * int(step) / steps for step in pattern],
            **fields,
        )

    def generate_members(self) -> list[Satellite]:
        """
        Generate space system member satellites.

        Returns:
            list[Satellite]: the member satellites
        """
        members = []
        for i, delay in enumerate(self.delays):
            delta_mean_anomaly, delta_raan = get_trailing_offsets(self.orbit, delay)
            members.append(
                Satellite(
                    name=zero_pad(self.name, len(self.delays), i + 1),
                    orbit=self.orbit.get_derived_orbit(delta_mean_anomaly, delta_raan),
                    **self._member_fields(),
                )
            )
        return members
