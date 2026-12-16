"""
Geometry of the WGS 84 reference ellipsoid: conversions between Earth-fixed
(rectangular) and geodetic coordinates, intersections of rays with the
ellipsoid, tangent points (the points of minimum geodetic altitude) of
lines, and reflection points (the specular points where a signal from a
transmitter reflects toward a receiver). Defined in `tatc._core.ellipsoid`, which TAT-C's subpackages share.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from .._core.ellipsoid import (
    compute_ellipsoid_intersection,
    compute_reflection_point,
    compute_tangent_point,
    geodetic_to_rectangular,
    rectangular_to_geodetic,
)

__all__ = [
    "compute_ellipsoid_intersection",
    "compute_reflection_point",
    "compute_tangent_point",
    "geodetic_to_rectangular",
    "rectangular_to_geodetic",
]
