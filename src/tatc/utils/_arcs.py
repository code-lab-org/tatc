"""
Compiled kernel finding the nearest great circle arcs to directions (see
`tatc.utils.geometry._get_nearest_arc_points`), in its own module so that
numba is imported only when it is first needed.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import numpy as np
import numpy.typing as npt
from numba import njit, prange


@njit(cache=True, parallel=True)
def _find_nearest_arc_points(  # pylint: disable=too-many-arguments,too-many-locals,too-many-positional-arguments
    directions: npt.NDArray[np.float64],
    start: npt.NDArray[np.float64],
    end: npt.NDArray[np.float64],
    normal: npt.NDArray[np.float64],
    after_start: npt.NDArray[np.float64],
    before_end: npt.NDArray[np.float64],
) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """
    Finds the nearest of a (non-empty) set of great circle arcs to each
    direction (see `_get_nearest_arc_points`), given the unit normal to each
    arc's great circle (`normal`) and the normals to its ends pointing into
    it (`after_start` and `before_end`). Compares a candidate by the sine
    (to its great circle) or cosine (to its nearer end) of its distance
    against those of the nearest so far, evaluating its distance only if it
    may be nearer.

    Returns:
        tuple[numpy.typing.NDArray[numpy.float64], numpy.typing.NDArray[numpy.float64]]:
            the angular distances (radians, shape (N,)) and the unit vectors
            toward the nearest points (shape (3, N))
    """
    distance = np.empty(directions.shape[1])
    nearest = np.empty_like(directions)
    # in parallel over the directions, each of which writes only its own results
    for j in prange(directions.shape[1]):  # pylint: disable=not-an-iterable
        x, y, z = directions[0, j], directions[1, j], directions[2, j]
        best, sin_best, cos_best = np.inf, 0.0, -2.0
        nearest_x, nearest_y, nearest_z = x, y, z
        for k in range(start.shape[1]):
            # the direction's projection onto a great circle lies within its
            # arc if on the inner side of both of the arc's ends
            if (
                after_start[0, k] * x + after_start[1, k] * y + after_start[2, k] * z
                >= 0
                and before_end[0, k] * x + before_end[1, k] * y + before_end[2, k] * z
                >= 0
            ):
                sine = normal[0, k] * x + normal[1, k] * y + normal[2, k] * z
                # the distance to a great circle (at most a right angle)
                # is nearer than any of at least a right angle
                if best >= np.pi / 2 or abs(sine) < sin_best:
                    angle = np.arcsin(min(abs(sine), 1.0))
                    if angle < best:
                        best, sin_best, cos_best = angle, np.sin(angle), np.cos(angle)
                        nearest_x = x - normal[0, k] * sine
                        nearest_y = y - normal[1, k] * sine
                        nearest_z = z - normal[2, k] * sine
                        norm = np.sqrt(nearest_x**2 + nearest_y**2 + nearest_z**2)
                        nearest_x, nearest_y, nearest_z = (
                            nearest_x / norm,
                            nearest_y / norm,
                            nearest_z / norm,
                        )
            else:
                cos_start = start[0, k] * x + start[1, k] * y + start[2, k] * z
                cos_end = end[0, k] * x + end[1, k] * y + end[2, k] * z
                cosine = min(max(cos_start, cos_end), 1.0)
                if cosine > cos_best:
                    angle = np.arccos(max(cosine, -1.0))
                    if angle < best:
                        best, sin_best, cos_best = angle, np.sin(angle), np.cos(angle)
                        point = start if cos_start >= cos_end else end
                        nearest_x, nearest_y, nearest_z = (
                            point[0, k],
                            point[1, k],
                            point[2, k],
                        )
        distance[j] = best
        nearest[0, j], nearest[1, j], nearest[2, j] = nearest_x, nearest_y, nearest_z
    return distance, nearest
