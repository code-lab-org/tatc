"""
Base classes for surface objects.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

from pydantic import BaseModel, Field, NonNegativeInt


class Point(BaseModel):
    """
    Point to observe on (or above) the surface, by its latitude, longitude,
    and elevation in the WGS 84 coordinate system. The analyses also accept
    `shapely` points (longitude, latitude).

    Example:
        Phoenix, Arizona::

            from tatc.schemas import Point

            point = Point(latitude=33.45, longitude=-112.07, elevation=331)
    """

    id: NonNegativeInt = Field(
        default=0,
        description=(
            "Point identifier. Not used by the analysis methods, which identify "
            "points by the hash of their geometry (see `tatc.utils.hash_geometry`)."
        ),
    )
    latitude: float = Field(
        ...,
        description="Latitude (decimal degrees) in the WGS 84 coordinate system.",
        ge=-90,
        le=90,
        examples=[40.74259],
    )
    longitude: float = Field(
        ...,
        description="Longitude (decimal degrees) in the WGS 84 coordinate system.",
        ge=-180,
        le=180,
        examples=[-74.02686],
    )
    elevation: float = Field(
        default=0,
        description="Elevation (meters) above the WGS 84 ellipsoid: a height "
        + "above mean sea level plus the geoid height (see "
        + "`tatc.utils.compute_geoid_height`).",
    )
