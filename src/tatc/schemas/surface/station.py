"""
Object schemas for ground stations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from datetime import timedelta

from pydantic import Field

from ..communication import StationCommunications
from .point import Point


class GroundStation(Point):
    """
    Ground station that satellites contact (such as to downlink their data)
    while they are above its minimum elevation angle.

    Example:
        A station that contacts satellites at least 5 degrees above its
        horizon::

            from tatc.schemas import GroundStation

            station = GroundStation(
                name="Svalbard", latitude=78.23, longitude=15.39, min_elevation_angle=5
            )
    """

    name: str = Field(..., description="Ground station name", examples=["station 1"])
    min_elevation_angle: float = Field(
        default=0,
        description="The minimum elevation angle (decimal degrees) required "
        + "for satellite communication.",
        ge=0,
        le=90,
    )
    min_access_time: timedelta = Field(
        default=timedelta(0),
        description="Minimum access (integration) time required for satellite communication.",
        examples=[timedelta(seconds=10)],
    )
    communications: StationCommunications | None = Field(
        default=None,
        description="The antennas and receivers of the station, or `None` for "
        + "any number of antennas without a link budget (see "
        + "`tatc.analysis.compute_data_flow`).",
    )
