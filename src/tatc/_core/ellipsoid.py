"""
Geometry of the WGS 84 reference ellipsoid: conversions between Earth-fixed
(rectangular) and geodetic coordinates, intersections of rays with the
ellipsoid and its limb, tangent points (the points of minimum geodetic
altitude) of lines, and reflection points (where a signal from a transmitter
reflects toward a receiver).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
from skyfield.framelib import itrs
from skyfield.timelib import Time

from ..constants import EARTH_ECCENTRICITY, EARTH_EQUATORIAL_RADIUS, EARTH_POLAR_RADIUS
from .warnings import warn


def get_axes(elevation: npt.ArrayLike = 0, ndim: int = 2) -> npt.NDArray:
    """
    Gets the semi-axes (meters) of the WGS 84 ellipsoid extended by an
    elevation, which approximates the surface at that elevation above the
    ellipsoid, with trailing axes of length one to broadcast against vectors
    of `ndim` dimensions: by default, of shape (3, 1) for those of shape (3, N)
    (or of shape (3, N) for an elevation of each vector).
    """
    elevation = np.asarray(elevation, dtype=float)
    equatorial = EARTH_EQUATORIAL_RADIUS + elevation
    axes = np.stack([equatorial, equatorial, EARTH_POLAR_RADIUS + elevation])
    return axes.reshape(axes.shape + (1,) * (ndim - axes.ndim))


def _dot(a: npt.NDArray, b: npt.NDArray) -> npt.NDArray:
    """
    Computes the dot products of vectors along their first axis (shape
    (3, ...)).
    """
    return np.einsum("i...,i...->...", a, b)


def _to_vectors(a: npt.ArrayLike, b: npt.ArrayLike) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Gets two arrays of vectors (shape (3,) or (3, ...)) of the same number of
    dimensions, so that one vector broadcasts against many.
    """
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    ndim = max(a.ndim, b.ndim)
    for vectors in (a, b):
        if vectors.ndim == 0 or vectors.shape[0] != 3:
            raise ValueError(
                f"vectors have the shape (3,) or (3, N), not {vectors.shape}"
            )
    return (
        a.reshape(a.shape + (1,) * (ndim - a.ndim)),
        b.reshape(b.shape + (1,) * (ndim - b.ndim)),
    )


def geodetic_to_rectangular(
    longitude: npt.ArrayLike, latitude: npt.ArrayLike, elevation: npt.ArrayLike = 0
) -> npt.NDArray:
    """
    Converts WGS 84 geodetic coordinates to Earth-fixed (ITRS) rectangular
    coordinates, vectorized across positions.

    Args:
        longitude (numpy.typing.ArrayLike): The geodetic longitudes (degrees).
        latitude (numpy.typing.ArrayLike): The geodetic latitudes (degrees).
        elevation (numpy.typing.ArrayLike): The elevations (meters) above the
            WGS 84 ellipsoid.

    Returns:
        numpy.typing.NDArray: the positions (meters, shape (3, ...))
    """
    lon = np.radians(np.asarray(longitude, dtype=float))
    lat = np.radians(np.asarray(latitude, dtype=float))
    elevation = np.asarray(elevation, dtype=float)
    e2 = EARTH_ECCENTRICITY**2
    n = EARTH_EQUATORIAL_RADIUS / np.sqrt(1 - e2 * np.sin(lat) ** 2)
    return np.array(
        [
            (n + elevation) * np.cos(lat) * np.cos(lon),
            (n + elevation) * np.cos(lat) * np.sin(lon),
            (n * (1 - e2) + elevation) * np.sin(lat),
        ]
    )


def rectangular_to_geodetic(
    position: npt.ArrayLike,
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Converts Earth-fixed (ITRS) rectangular coordinates to WGS 84 geodetic
    coordinates, vectorized across positions, by two iterations of Bowring's
    method on the parametric latitude (stable at the poles, and converged to
    nanometers from 1000 km below the Earth's surface to beyond the Moon).

    Args:
        position (numpy.typing.ArrayLike): The positions (meters, shape (3, ...)).

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
            the geodetic longitudes (degrees), latitudes (degrees), and
            altitudes (meters)
    """
    x, y, z = np.asarray(position, dtype=float)
    p = np.hypot(x, y)
    a, b = EARTH_EQUATORIAL_RADIUS, EARTH_POLAR_RADIUS
    e2 = EARTH_ECCENTRICITY**2
    # vectors at the parametric latitude and then at the geodetic latitude,
    # whose sines and cosines are their components over their length
    # (avoiding trigonometric functions)
    parametric_y, parametric_x = z * a, p * b
    for _ in range(2):
        sine, cosine = _normalize(parametric_y, parametric_x)
        geodetic_y = z + e2 / (1 - e2) * b * sine**3
        geodetic_x = p - e2 * a * cosine**3
        parametric_y, parametric_x = b * geodetic_y, a * geodetic_x
    sine, cosine = _normalize(geodetic_y, geodetic_x)
    altitude = p * cosine + z * sine - a * np.sqrt(1 - e2 * sine**2)
    return (
        np.degrees(np.arctan2(y, x)),
        np.degrees(np.arctan2(geodetic_y, geodetic_x)),
        altitude,
    )


def _normalize(y: npt.NDArray, x: npt.NDArray) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Gets the sines and cosines of the angles of vectors `(x, y)` (zeros for
    the zero vector).
    """
    length = np.hypot(x, y)
    length = np.where(length == 0, 1.0, length)
    return y / length, x / length


def compute_ellipsoid_intersection(
    position: npt.ArrayLike, direction: npt.ArrayLike, elevation: npt.ArrayLike = 0
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Computes the first intersections of rays with the WGS 84 ellipsoid, with
    its semi-axes extended by an elevation (which approximates the surface at
    that elevation above the ellipsoid), vectorized across rays.

    Args:
        position (numpy.typing.ArrayLike): The rays' origins (meters,
            Earth-fixed, shape (3, N), or (3,) for one ray or a common origin).
        direction (numpy.typing.ArrayLike): The rays' directions (Earth-fixed,
            shape (3, N), or (3,) for one ray or a common direction).
        elevation (numpy.typing.ArrayLike): The elevation (meters) above the
            WGS 84 ellipsoid, or one for each ray (shape (N,)).

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the intersection
            points (meters, shape (3, N), or (3,) for one ray; the origins for
            rays that miss) and whether each ray intersects the ellipsoid
    """
    position, direction = _to_vectors(position, direction)
    elevation = np.asarray(elevation, dtype=float)
    if elevation.ndim and position.ndim == 1:
        # one ray (or common origin and direction) for each elevation
        shape = (3,) + elevation.shape
        position = np.broadcast_to(
            position.reshape((3,) + (1,) * elevation.ndim), shape
        )
        direction = np.broadcast_to(
            direction.reshape((3,) + (1,) * elevation.ndim), shape
        )
    axes = get_axes(elevation, position.ndim)
    # in coordinates scaled by the semi-axes, the ellipsoid is the unit sphere
    p, d = position / axes, direction / axes
    a, b, c = _dot(d, d), _dot(p, d), _dot(p, p) - 1
    discriminant = b**2 - a * c
    root = np.sqrt(np.maximum(discriminant, 0))
    with np.errstate(divide="ignore", invalid="ignore"):
        # the nearer root, from outside (c > 0, toward the ellipsoid: b < 0),
        # in the form that avoids cancellation; or the exit, from inside
        t = np.where(c >= 0, c / (root - b), (root - b) / a)
    found = (discriminant >= 0) & ((c < 0) | (b < 0))
    return position + np.where(found, t, 0) * direction, found


def compute_tangent_point(
    position: npt.ArrayLike, direction: npt.ArrayLike, iterations: int = 3
) -> npt.NDArray:
    """
    Computes the tangent point of each line `position + s * direction`: its
    point of minimum WGS 84 geodetic altitude, where the line is tangent to
    the surface of constant geodetic altitude (as for the line of sight of a
    radio occultation or a limb sounder). The tangent point differs from the
    line's closest approach to the Earth's center by up to about 20 km
    horizontally at middle latitudes, but by only meters in altitude.

    Starts from the closest approach to the Earth's center and refines the
    tangent altitude `iterations` times (see `find_tangent_distance`); three
    refinements converge to well below a millimeter in altitude.

    Args:
        position (numpy.typing.ArrayLike): Points on the lines (meters,
            Earth-fixed, shape (3, N), or (3,) for one line or a common point).
        direction (numpy.typing.ArrayLike): The lines' directions (Earth-fixed,
            shape (3, N), or (3,) for one line or a common direction).
        iterations (int): The number of refinements of the tangent altitude.

    Returns:
        numpy.typing.NDArray: the tangent points (meters, Earth-fixed, shape
            (3, N), or (3,) for one line)
    """
    position, direction = _to_vectors(position, direction)
    return position + find_tangent_distance(position, direction, iterations) * direction


_MAX_REFLECTION_STEP = 500e3
"""The longest step (meters) of `compute_reflection_point`."""

_GRAZING_COSINE = np.cos(np.radians(89.95))
"""The cosine of the incidence angle beyond which `compute_reflection_point`
does not warn of points that have not converged (near grazing incidence, where
the steps are ill-conditioned)."""


def compute_reflection_point(
    receiver: npt.ArrayLike,
    transmitter: npt.ArrayLike,
    elevation: npt.ArrayLike = 0,
    tolerance: float = 1e-3,
    max_iterations: int = 20,
) -> npt.NDArray:
    """
    Computes the reflection point (the specular point) of each pair of a
    receiver and a transmitter:
    the point of the surface at an elevation above the WGS 84 ellipsoid (such
    as the sea surface) where a signal from the transmitter reflects toward
    the receiver, whose directions to the receiver and to the transmitter make
    equal angles with the surface normal, in the plane of the normal (as for
    GNSS reflectometry). It is the point of the surface of least total path
    from the transmitter to the receiver. It is undefined (`NaN`) where the
    receiver or the transmitter is below the horizon there, as when the
    Earth blocks the reflection. (For the sun glint seen from a satellite, see
    `tatc.utils.compute_specular_point`.)

    Starts from the surface point below the receiver, nudged toward the
    transmitter, and takes Newton steps on the surface, which converge in a
    few iterations: each step moves the point along and across the plane of
    incidence by the tangential part of the sum of the unit vectors to the
    receiver and the transmitter, over the curvature of the total path in
    each direction (that of the ellipsoid, approximated by a sphere of the
    point's geocentric radius). Each step is at most 500 km, so that the
    steps toward a distant transmitter (such as the Sun) near grazing
    incidence do not overshoot to the far side of the Earth.

    Args:
        receiver (numpy.typing.ArrayLike): The receivers' positions (meters,
            Earth-fixed, shape (3, N), or (3,) for one pair).
        transmitter (numpy.typing.ArrayLike): The transmitters' positions
            (meters, Earth-fixed, of the receivers' shape).
        elevation (numpy.typing.ArrayLike): The elevation (meters) of the
            surface above the WGS 84 ellipsoid, or one of each pair.
        tolerance (float): The largest step (meters) of a converged point.
        max_iterations (int): The most Newton steps.

    Returns:
        numpy.typing.NDArray: the reflection points (meters, Earth-fixed, of
            the receivers' shape), or `NaN` where the receiver or the
            transmitter is below the horizon

    Warns:
        RuntimeWarning: if some points (that the receiver and transmitter see,
            within 0.05 degrees of incidence of grazing) have not converged
            within the tolerance in `max_iterations` steps.
    """
    shape = np.shape(receiver)
    if np.shape(transmitter) != shape or not shape or shape[0] != 3:
        raise ValueError(
            "the receivers and transmitters are positions of the same shape, "
            f"(3,) or (3, N), not {shape} and {np.shape(transmitter)}"
        )
    receiver = np.asarray(receiver, dtype=float).reshape(3, -1)
    transmitter = np.asarray(transmitter, dtype=float).reshape(3, -1)
    elevation = np.broadcast_to(np.asarray(elevation, dtype=float), shape[1:]).reshape(
        -1
    )
    receiver_radius = np.linalg.norm(receiver, axis=0)
    transmitter_radius = np.linalg.norm(transmitter, axis=0)
    # the surface point toward the receiver's direction, weighted toward the
    # transmitter's by the ratio of their radii
    guess = (
        receiver / receiver_radius * transmitter_radius
        + transmitter / transmitter_radius * receiver_radius
    )
    longitude, latitude, _ = rectangular_to_geodetic(guess)
    point = geodetic_to_rectangular(longitude, latitude, elevation)
    moved = np.full(point.shape[1], np.inf)
    for _ in range(max_iterations):
        normal = get_surface_normal(longitude, latitude)
        to_receiver = receiver - point
        to_transmitter = transmitter - point
        receiver_range = np.linalg.norm(to_receiver, axis=0)
        transmitter_range = np.linalg.norm(to_transmitter, axis=0)
        to_receiver /= receiver_range
        to_transmitter /= transmitter_range
        total = to_receiver + to_transmitter
        cosine = 0.5 * (_dot(to_receiver, normal) + _dot(to_transmitter, normal))
        # the tangent directions along (toward the receiver) and across the
        # plane of incidence (any tangent direction below the receiver)
        along = to_receiver - normal * _dot(to_receiver, normal)
        size = np.linalg.norm(along, axis=0)
        fallback = np.cross(normal, [0.0, 0.0, 1.0], axis=0)
        fallback_size = np.linalg.norm(fallback, axis=0)
        fallback = np.where(
            fallback_size > 1e-12,
            fallback / np.where(fallback_size > 1e-12, fallback_size, 1.0),
            np.array([[1.0], [0.0], [0.0]]),
        )
        # near normal incidence (within about 0.2 millidegrees), whose curvature
        # is the same in every direction, the plane of incidence is ill-defined
        # (rounding would tilt it out of the tangent plane), so any tangent
        # direction serves
        along = np.where(
            size > 1e-6, along / np.where(size > 1e-6, size, 1.0), fallback
        )
        across = np.cross(normal, along, axis=0)
        inverse = 1 / receiver_range + 1 / transmitter_range
        curvature = 2 * cosine / np.linalg.norm(point, axis=0)
        step = along * (
            _dot(total, along) / (cosine**2 * inverse + curvature)
        ) + across * (_dot(total, across) / (inverse + curvature))
        length = np.linalg.norm(step, axis=0)
        step *= np.minimum(1, _MAX_REFLECTION_STEP / np.maximum(length, 1e-300))
        longitude, latitude, _ = rectangular_to_geodetic(point + step)
        updated = geodetic_to_rectangular(longitude, latitude, elevation)
        moved = np.linalg.norm(updated - point, axis=0)
        point = updated
        if not np.any(moved > tolerance):
            break
    # without points that the receiver or transmitter does not see (where the
    # steps end on the far side of the Earth)
    normal = get_surface_normal(*rectangular_to_geodetic(point)[:2])
    height = _dot(receiver - point, normal)
    seen = (height > 0) & (_dot(transmitter - point, normal) > 0)
    # (at grazing incidence, the steps are ill-conditioned, and points converge
    # slowly to within centimeters)
    steep = height > _GRAZING_COSINE * np.linalg.norm(receiver - point, axis=0)
    unconverged = np.count_nonzero(seen & steep & (moved > tolerance))
    if unconverged:
        warn(
            f"{unconverged} reflection points have not converged within "
            f"{tolerance} m in {max_iterations} iterations",
            RuntimeWarning,
        )
    return np.where(seen, point, np.nan).reshape(shape)


def get_surface_normal(
    longitude: npt.ArrayLike, latitude: npt.ArrayLike
) -> npt.NDArray:
    """
    Gets the unit normals (Earth-fixed, shape (3, ...) of the longitudes and
    latitudes) of the WGS 84 ellipsoid at geodetic longitudes and latitudes
    (degrees): the local vertical (up) of each position. Of geocentric
    latitudes, they are the unit vectors of positions on a sphere.
    """
    lon, lat = np.broadcast_arrays(
        np.radians(np.asarray(longitude, dtype=float)),
        np.radians(np.asarray(latitude, dtype=float)),
    )
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def get_local_axes(
    longitude: npt.ArrayLike, latitude: npt.ArrayLike
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Gets the unit vectors (Earth-fixed, each with shape (3, ...) of the
    longitudes and latitudes) of the local axes at geodetic longitudes and
    latitudes (degrees): east, north, and up (see `get_surface_normal`).
    """
    lon, lat = np.broadcast_arrays(
        np.radians(np.asarray(longitude, dtype=float)),
        np.radians(np.asarray(latitude, dtype=float)),
    )
    east = np.array([-np.sin(lon), np.cos(lon), np.zeros_like(lon)])
    north = np.array(
        [-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)]
    )
    up = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])
    return east, north, up


def itrs_rotation(t: Time) -> np.ndarray:
    """
    Gets the GCRS -> ITRS rotation matrices at Skyfield time(s), with a
    trailing axis of length one for a scalar time, so that they broadcast
    against position arrays of shape (3, N) via
    `np.einsum("ij...,j...->i...", rotation, position)`.
    """
    rotation = itrs.rotation_at(t)
    if rotation.ndim == 2:
        rotation = rotation[..., np.newaxis]
    return rotation


def ellipsoidal_tangent_distance(
    sat_p_itrs: np.ndarray, d_itrs: np.ndarray, target_elevations: np.ndarray
) -> np.ndarray:
    """
    Computes the distance (in units of `d_itrs`) along each ray
    (`sat_p_itrs + s * d_itrs`, Earth-fixed, shape (3, N)) to its
    ellipsoidal tangent point at a known tangent altitude: the point of
    minimum WGS 84 geodetic altitude, where the ray is tangent to the surface
    of constant geodetic altitude rather than to a sphere.

    Uses the closed-form closest approach to the origin after scaling the
    polar (z) axis by `(a + h) / (b + h)`, which maps the ellipsoid of
    semi-axes `(a + h, b + h)` -- closely approximating the surface of
    constant geodetic altitude `h` -- onto a sphere. For tangent altitudes
    between about -250 km and +100 km, this agrees with the exact
    minimum-altitude point to within a fraction of a millimeter in
    altitude.
    """
    k = (EARTH_EQUATORIAL_RADIUS + target_elevations) / (
        EARTH_POLAR_RADIUS + target_elevations
    )
    scale = np.stack([np.ones_like(k), np.ones_like(k), k])
    p_s = sat_p_itrs * scale
    d_s = d_itrs * scale
    return -_dot(p_s, d_s) / _dot(d_s, d_s)


def find_tangent_distance(
    p_itrs: np.ndarray, d_itrs: np.ndarray, iterations: int = 3
) -> np.ndarray:
    """
    Computes the distance (in units of `d_itrs`) along each line
    (`p_itrs + s * d_itrs`, Earth-fixed, shape (3, N)) to its ellipsoidal
    tangent point when the tangent altitude is not known in advance: starts
    from the line's closest approach to the origin and refines the
    altitude-dependent scale factor of `ellipsoidal_tangent_distance`
    `iterations` times.
    """
    s = -_dot(p_itrs, d_itrs) / _dot(d_itrs, d_itrs)
    for _ in range(iterations):
        _, _, altitude = rectangular_to_geodetic(p_itrs + s * d_itrs)
        s = ellipsoidal_tangent_distance(p_itrs, d_itrs, altitude)
    return s


def compute_inertial_tangent_point(
    p: np.ndarray, d: np.ndarray, t: Time, iterations: int = 3
) -> np.ndarray:
    """
    Computes the tangent point (see `compute_tangent_point`) of each line
    `p + s * d` given in the inertial (GCRS) frame (shape (3, N)) at
    Skyfield time(s) `t` (e.g. for a radio occultation's
    receiver-transmitter line), in the same frame.

    Returns:
        numpy.ndarray: tangent point positions (m, shape (3, N), GCRS).
    """
    rotation = itrs_rotation(t)
    p_itrs = np.einsum("ij...,j...->i...", rotation, p)
    d_itrs = np.einsum("ij...,j...->i...", rotation, d)
    return p + find_tangent_distance(p_itrs, d_itrs, iterations) * d


def _get_limb_circle(
    p: npt.NDArray,
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Gets the limb of the unit sphere (the ellipsoid, in coordinates scaled by
    its semi-axes) seen from (scaled) positions `p` (shape (3, N)): the circle
    of points `x` on it with `x . p = 1`, centered at `p / |p|^2`, with radius
    `sqrt(1 - 1 / |p|^2)`, in the plane normal to `p`.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray]:
            the centers, and two perpendicular vectors from each to its circle
    """
    q = _dot(p, p)
    u = p / np.sqrt(q)
    helper = np.where(np.abs(u[2]) < 0.9, [[0.0], [0.0], [1.0]], [[1.0], [0.0], [0.0]])
    e_1 = np.cross(u, helper, axis=0)
    e_1 *= np.sqrt(1 - 1 / q) / np.linalg.norm(e_1, axis=0)
    return p / q, e_1, np.cross(u, e_1, axis=0)


def get_limb_points(
    position: npt.NDArray, number_points: int, elevation: float = 0
) -> npt.NDArray:
    """
    Gets points around the limb (the outline seen from each position) of the
    ellipsoid of the WGS 84 semi-axes extended by an elevation.

    Args:
        position (numpy.typing.NDArray): The positions (meters, Earth-fixed, shape (3, N)).
        number_points (int): The number of points around each limb.
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.

    Returns:
        numpy.typing.NDArray: the limb points (meters, shape (3, K, N); `NaN`
            of an unknown position)

    Raises:
        ValueError: if a position is not above the elevation, from which no
            limb is visible.
    """
    axes = get_axes(elevation)
    p = position / axes
    # (an unknown position, NaN, has unknown limb points)
    if np.any(_dot(p, p) <= 1):
        raise ValueError(
            f"the limb is not visible from below its elevation, {elevation} m"
        )
    center, e_1, e_2 = (vectors[:, None] for vectors in _get_limb_circle(p))
    theta = 2 * np.pi * np.arange(number_points)[:, None] / number_points
    return (center + np.cos(theta) * e_1 + np.sin(theta) * e_2) * axes[..., None]


def intersect_limb(
    position: npt.NDArray,
    direction: npt.NDArray,
    normal: npt.NDArray,
    elevation: float = 0,
) -> npt.NDArray:
    """
    Computes points of the limb of the ellipsoid of the WGS 84 semi-axes
    extended by an elevation (its points whose lines of sight from a position
    are tangent to it), as for rays that miss it: the intersection of the limb
    with the plane through the position with a normal, choosing of its two
    points the one whose direction from the Earth's center is closer to the
    ray's. Equivalent to SPICE's `edlimb`, `nvp2pl`, and `inelpl`, vectorized
    across rays.

    Args:
        position (numpy.typing.NDArray): The rays' origins (meters, Earth-fixed, shape (3, N)).
        direction (numpy.typing.NDArray): The rays' directions (Earth-fixed, shape (3, N)).
        normal (numpy.typing.NDArray): The planes' normals (Earth-fixed, shape (3, N)).
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.

    Returns:
        numpy.typing.NDArray: the limb points (meters, shape (3, N))
    """
    axes = get_axes(elevation)
    center, e_1, e_2 = _get_limb_circle(position / axes)
    # the plane through the position, in scaled coordinates: n . x = d
    n = normal * axes
    d = _dot(normal, position)
    # points of the circle on the plane, at angles phi +/- delta from e_1
    a_1, a_2 = _dot(n, e_1), _dot(n, e_2)
    phi = np.arctan2(a_2, a_1)
    delta = np.arccos(np.clip((d - _dot(n, center)) / np.hypot(a_1, a_2), -1, 1))
    points = [
        (center + np.cos(theta) * e_1 + np.sin(theta) * e_2) * axes
        for theta in (phi + delta, phi - delta)
    ]
    # the point whose direction from the Earth's center is closer to the ray's
    closeness = [_dot(direction, x) / np.linalg.norm(x, axis=0) for x in points]
    return np.where(closeness[0] >= closeness[1], points[0], points[1])


def get_surface_directions(
    longitude: npt.ArrayLike, latitude: npt.ArrayLike, elevation: float = 0
) -> npt.NDArray[np.float64]:
    """
    Gets the geocentric unit vectors (Earth-fixed, shape (3, N)) toward
    geodetic positions at an elevation above the WGS 84 ellipsoid.

    Args:
        longitude (numpy.typing.ArrayLike): The geodetic longitudes (degrees).
        latitude (numpy.typing.ArrayLike): The geodetic latitudes (degrees).
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.

    Returns:
        numpy.typing.NDArray[numpy.float64]: the unit vectors
    """
    position = geodetic_to_rectangular(longitude, latitude, elevation)
    return position / np.linalg.norm(position, axis=0)


def get_surface_positions(
    directions: npt.NDArray[np.float64], elevation: float = 0
) -> npt.NDArray[np.float64]:
    """
    Gets the Earth-fixed positions (meters, shape (3, N)) in geocentric
    directions (unit vectors, shape (3, N)) on the surface of an ellipsoid
    of the WGS 84 semi-axes extended by an elevation (which approximates
    the surface at that elevation above the WGS 84 ellipsoid).

    Args:
        directions (numpy.typing.NDArray[numpy.float64]): The unit vectors (shape (3, N)).
        elevation (float): The elevation (meters) above the WGS 84 ellipsoid.

    Returns:
        numpy.typing.NDArray[numpy.float64]: the positions (meters)
    """
    axes = get_axes(elevation, np.ndim(directions))
    return directions / np.linalg.norm(directions / axes, axis=0)


def get_geodetic_coordinates(
    directions: npt.NDArray[np.float64],
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Gets the geodetic longitude and latitude (degrees) of the points on the
    WGS 84 ellipsoid in geocentric directions (unit vectors, shape (3, N)).

    Args:
        directions (numpy.typing.NDArray[numpy.float64]): The unit vectors (shape (3, N)).

    Returns:
        tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.float64]]:
            the longitudes and latitudes (degrees)
    """
    longitude = np.degrees(np.arctan2(directions[1], directions[0]))
    latitude = np.degrees(
        np.arctan2(
            directions[2],
            (1 - EARTH_ECCENTRICITY**2) * np.hypot(directions[0], directions[1]),
        )
    )
    return longitude, latitude
