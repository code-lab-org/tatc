"""
Object schema for train constellations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta
from typing import Literal

import numpy as np
from pydantic import Field

from ... import constants
from ...utils.formatting import zero_pad
from ..orbit import AllOrbits
from .base_constellation import BaseConstellation
from .satellite import Satellite


def get_trailing_offsets(orbit: AllOrbits, delay: timedelta) -> tuple[float, float]:
    """
    Gets the differences in mean anomaly and right ascension of ascending
    node (decimal degrees) of a satellite that trails an orbit by a delay
    along its ground track: it occupies, in the Earth-fixed frame, the
    position of the orbit one delay earlier. It trails along the orbit by the
    delay at the orbit's propagated rate (by SGP4, including the Earth's
    oblateness) of its mean anomaly or, for a near-circular orbit
    (eccentricity below 0.01), whose perigee is not meaningful, of its
    argument of latitude (the mean anomaly plus the argument of perigee);
    and its ascending node is shifted east by the Earth's rotation (relative
    to inertial space, i.e. the sidereal day) during the delay, less the
    precession of the orbit plane during the delay. (For a sun-synchronous
    orbit, a delay of whole days therefore keeps the satellite in the same
    plane.)

    Args:
        orbit (AllOrbits): The orbit trailed.
        delay (datetime.timedelta): The delay.

    Returns:
        tuple[float, float]: the differences in mean anomaly and right
            ascension of ascending node
    """
    satrec = orbit.to_gp_orbit().elements[0].to_satrec()
    along = satrec.mdot + (satrec.argpdot if orbit.get_eccentricity() < 0.01 else 0)
    # sgp4 rates are in radians per minute
    seconds = delay.total_seconds()
    return (
        -np.degrees(along) / 60 * seconds,
        (360 / constants.EARTH_SIDEREAL_DAY_S - np.degrees(satrec.nodedot) / 60)
        * seconds,
    )


class TrainConstellation(BaseConstellation):
    """
    Constellation whose satellites follow one another at an interval of time,
    along the same ground track or in the same orbit plane.

    Example:
        Three satellites that follow the same ground track 10 minutes apart::

            from datetime import timedelta

            from tatc.schemas import CircularOrbit, TrainConstellation

            train = TrainConstellation(
                name="Train",
                orbit=CircularOrbit(mean_altitude=700e3, inclination=98.2),
                number_satellites=3,
                interval=timedelta(minutes=10),
            )
            satellites = train.generate_members()
    """

    type: Literal["train"] = Field(
        default="train", description="Space system type discriminator."
    )
    orbit: AllOrbits = Field(..., description="Lead orbit for this constellation.")
    number_satellites: int = Field(
        1, description="The count of the number of satellites.", ge=1
    )
    interval: timedelta = Field(
        ...,
        description="The local time interval between satellites in a train constellation.",
    )
    repeat_ground_track: bool = Field(
        True,
        description="True, if the train satellites should repeat the same ground track.",
    )

    def get_delta_mean_anomaly(self) -> float:
        """
        Gets the difference in mean anomaly (decimal degrees) for adjacent
        member satellites: each trails the one ahead of it along the orbit
        by the interval, at the lead orbit's propagated rate.

        Returns:
            float: the difference in mean anomaly
        """
        return get_trailing_offsets(self.orbit, self.interval)[0]

    def get_delta_raan(self) -> float:
        """
        Gets the difference in right ascension of ascending node (decimal
        degrees) for adjacent member satellites. When repeating the ground
        track, each satellite occupies, in the Earth-fixed frame, the
        position of the one ahead of it one interval earlier (see
        `get_trailing_offsets`); otherwise, the satellites share a plane.

        Returns:
            float: the difference in right ascension of ascending node
        """
        if self.repeat_ground_track:
            return get_trailing_offsets(self.orbit, self.interval)[1]
        return 0

    def generate_members(self) -> list[Satellite]:
        """
        Generate space system member satellites.

        Returns:
            list[Satellite]: the member satellites
        """
        delta_mean_anomaly, delta_raan = get_trailing_offsets(self.orbit, self.interval)
        if not self.repeat_ground_track:
            delta_raan = 0
        return [
            Satellite(
                name=zero_pad(self.name, self.number_satellites, i + 1),
                orbit=self.orbit.get_derived_orbit(
                    i * delta_mean_anomaly, i * delta_raan
                ),
                **self._member_fields(),
            )
            for i in range(self.number_satellites)
        ]
