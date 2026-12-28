"""
Internal helpers tracing the ground swept by the arc of a conically scanning
instrument (see `tatc.schemas.ConicalInstrument.compute_swept_footprints`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
import shapely
from shapely import MultiPolygon, Polygon
from skyfield.positionlib import Geocentric

from ..._core.ellipsoid import compute_ellipsoid_intersection, rectangular_to_geodetic
from ..._core.frames import ViewFrame
from ...utils._polygons import (
    build_split_polygons,
    convert_collection_to_polygon,
    repair_polygon,
)
from ...utils._rays import is_blocked_by_ground

# the number of bisections that find the ends of the visible runs of an arc (to
# well within a millionth of a degree of scan azimuth)
_EDGE_BISECTIONS = 32

# positions of the azimuths added from where an arc leaves the ground (0) toward
# its nearest scan azimuth (1): its distance on the ground from the limb grows as
# the square root of the azimuth
_EDGE_POSITIONS = np.linspace(0, 1, 6)[:-1] ** 2

# the widest piece (degrees) of an arc that is swept at once, so as not to
# surround a hole: more than the half turn between the cuts of a full rotation
_MAX_PIECE = 270

# the most times at which an arc is cut at once, to limit the memory used
_MAX_TIMES = 4096


def _unite_polygons(polygons: npt.NDArray) -> Polygon | MultiPolygon:
    """
    Gets the (valid) union of polygons, keeping only its polygons (empty if none).
    """
    if len(polygons) == 0:
        return Polygon()
    union = polygons[0] if len(polygons) == 1 else shapely.union_all(polygons)
    if not isinstance(union, (Polygon, MultiPolygon)):
        union = convert_collection_to_polygon(union)
    # (the union of pieces that nearly touch may cross itself by rounding)
    return repair_polygon(union)


class _ArcSweep:
    """
    The sweep of a scanned arc over the ground at the times of an orbit track.

    The area that the arc sweeps between two times is bounded by the arc at both
    and the paths of its ends, unless the arc crosses its own path: ahead of the
    satellite it sweeps over new ground as it moves, and behind over ground
    that it already crossed. It is thus cut into pieces where it turns from one
    to the other, moving along itself: perpendicular to the direction of motion
    for a cone about the nadir, and elsewhere for a cone tilted by the attitude
    of the body, or while the body turns. It is also cut where its rays leave
    the Earth, beyond which it sweeps nothing.

    The arc at a time is always traced at the same scan azimuths, with those at
    which it is cut then, so that the areas swept before and after the time
    share it, without gaps between them.
    """

    def __init__(
        self,
        orbit_track: Geocentric,
        counts: npt.NDArray,
        frame: ViewFrame,
        cone_angle: float,
        azimuths: npt.NDArray,
        elevation: float,
    ):
        """
        Args:
            orbit_track (skyfield.positionlib.Geocentric): The satellite
                position/velocity at the times of spans, one after another.
            counts (numpy.typing.NDArray): The number of times of each span.
            frame (ViewFrame): The frame about whose nadir axis the arc is scanned.
            cone_angle (float): The angle (degrees) of the cone from that axis.
            azimuths (numpy.typing.NDArray): The scan azimuths (degrees) at
                which to trace the arc, in increasing order.
            elevation (float): The elevation (meters) at which to project it.
        """
        self.azimuths = azimuths
        self.elevation = elevation
        self.cone = np.radians(cone_angle)
        # Earth-fixed coordinates, with shape (3, times)
        self.position, self.axis, self.along, self.cross = frame.compute_axes(
            orbit_track
        )
        # the changes of the position and axis about each time, within its span
        # (over the same duration, on which the signs of motion do not depend)
        first = np.repeat(np.cumsum(counts) - counts, counts)
        last = first + np.repeat(counts, counts) - 1
        index = np.arange(len(first))
        before, after = np.maximum(index - 1, first), np.minimum(index + 1, last)
        self.shift = self.position[:, after] - self.position[:, before]
        self.turn = self.axis[:, after] - self.axis[:, before]

    def _project(
        self, time: npt.NDArray, azimuth: npt.NDArray
    ) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray[np.bool_]]:
        """
        Projects rays of the arc, given the index of the time and the scan
        azimuth (degrees) of each.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray, numpy.typing.NDArray[numpy.bool_]]:
                the directions of the rays and the points where they meet the
                surface (meters, Earth-fixed, shape (3, M)), and whether each
                does so, without being blocked by the ground
        """
        # (whole turns apart, azimuths give exactly the same ray)
        angle = np.radians(np.mod(azimuth, 360))
        direction = np.cos(self.cone) * self.axis[:, time] + np.sin(self.cone) * (
            np.cos(angle) * self.along[:, time] + np.sin(angle) * self.cross[:, time]
        )
        position = self.position[:, time]
        points, found = compute_ellipsoid_intersection(
            position, direction, self.elevation
        )
        blocked = is_blocked_by_ground(position, direction, self.elevation, 0)
        return direction, points, found & ~blocked

    def _trace(self, time: npt.NDArray, azimuth: npt.NDArray) -> npt.NDArray:
        """
        Gets the longitudes and latitudes (degrees, shape (2, M)) of visible
        rays of the arc (see `_project`).
        """
        return np.array(rectangular_to_geodetic(self._project(time, azimuth)[1])[:2])

    def _find_cuts(self, times: npt.NDArray) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Finds where the arc is cut at times: the direction in which it moves
        over the ground at each scan azimuth, and the azimuths between which it
        turns or leaves the ground.

        Args:
            times (numpy.typing.NDArray): The indices of the times.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: with shape
                (azimuths, times), 1 or -1 as the angle from the cone's axis of
                the point on the ground that the arc crosses decreases or
                increases (such as ahead of and behind the satellite), or 0
                where the arc does not see the ground; and, with shape
                (azimuths - 1, times), the azimuth (degrees) of the cut between
                each and the next, on the side that sees the ground, if any
        """
        shape = (len(self.azimuths), len(times))
        time = np.broadcast_to(times, shape).ravel()
        azimuth = np.broadcast_to(self.azimuths[:, None], shape).ravel()
        direction, points, visible = self._project(time, azimuth)
        distance = np.linalg.norm(points - self.position[:, time], axis=0)
        # the change of the cosine of the angle from the axis of the direction
        # to a fixed point, as the position shifts and the axis turns
        change = np.reshape(
            np.sum(
                (np.cos(self.cone) * direction - self.axis[:, time])
                * self.shift[:, time],
                axis=0,
            )
            + np.sum(direction * self.turn[:, time], axis=0) * distance,
            shape,
        )
        visible = np.reshape(visible, shape)
        motion = np.where(visible, np.where(change >= 0, 1, -1), 0)
        cuts = np.full((shape[0] - 1, shape[1]), np.nan)
        # where the change is zero, as it varies slowly along the arc
        lower, column = np.nonzero(motion[1:] * motion[:-1] < 0)
        before, after = change[lower, column], change[lower + 1, column]
        cuts[lower, column] = self.azimuths[lower] + before / (before - after) * (
            self.azimuths[lower + 1] - self.azimuths[lower]
        )
        # where the rays leave the ground, by bisection
        lower, column = np.nonzero(visible[1:] != visible[:-1])
        rises = visible[lower + 1, column].astype(int)
        inside, outside = self.azimuths[lower + rises], self.azimuths[lower + 1 - rises]
        for _ in range(_EDGE_BISECTIONS if len(lower) else 0):
            middle = (inside + outside) / 2
            _, _, sees = self._project(times[column], middle)
            inside = np.where(sees, middle, inside)
            outside = np.where(sees, outside, middle)
        cuts[lower, column] = inside
        return motion, cuts

    def _get_pieces(
        self, motion: npt.NDArray, cuts: npt.NDArray
    ) -> list[tuple[int, npt.NDArray]]:
        """
        Gets the pieces of the arc at a time, in order, given its directions and
        cuts then (see `_find_cuts`).

        Returns:
            list[tuple[int, numpy.typing.NDArray]]: the direction of each piece
                and the scan azimuths (degrees) at which to trace it
        """
        bounds = np.flatnonzero(motion[1:] != motion[:-1])
        pieces = []
        for first, last in zip([0, *(bounds + 1)], [*bounds, len(motion) - 1]):
            if motion[first] == 0:
                continue
            azimuths = self.azimuths[first : last + 1]
            ends = []
            for end, cut, beyond in (
                (first, first - 1, first - 1),
                (last, last, last + 1),
            ):
                if not 0 <= beyond < len(motion):
                    ends.append(np.empty(0))
                    continue
                # (closer together toward where the arc leaves the ground)
                positions = _EDGE_POSITIONS if motion[beyond] == 0 else np.zeros(1)
                ends.append(cuts[cut] + (self.azimuths[end] - cuts[cut]) * positions)
            azimuths = np.concatenate([ends[0], azimuths, ends[1][::-1]])
            if azimuths[-1] - azimuths[0] > _MAX_PIECE:
                middle = len(azimuths) // 2
                pieces.append((motion[first], azimuths[: middle + 1]))
                azimuths = azimuths[middle:]
            pieces.append((motion[first], azimuths))
        return pieces

    def build_polygons(
        self, start: npt.NDArray, end: npt.NDArray, owner: npt.NDArray
    ) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Builds the polygons that the arc sweeps over parts of the spans.

        Args:
            start (numpy.typing.NDArray): The index of the time at the start of
                each part.
            end (numpy.typing.NDArray): The index of the time at its end.
            owner (numpy.typing.NDArray): The index of its span.

        Returns:
            tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the polygons, and
                the index of the span of each
        """
        # the pieces of the arc at each time, and whether all of it sees the ground
        pieces, whole = [], []
        size = self.position.shape[1]
        for first in range(0, size, _MAX_TIMES):
            motion, cuts = self._find_cuts(
                np.arange(first, min(first + _MAX_TIMES, size))
            )
            pieces.extend(self._get_pieces(m, c) for m, c in zip(motion.T, cuts.T))
            whole.extend(np.all(motion != 0, axis=0))
        rings, owners = [], []
        for i, j, k in zip(start, end, owner):
            if all(whole[i : j + 1]) and self._is_steady(pieces[i : j + 1]):
                steps = [(i, j)]
            else:
                # sweep between each pair of the part's times instead
                steps = [(m, m + 1) for m in range(i, j)]
            for m, n in steps:
                for first, last in _pair_pieces(pieces[m], pieces[n]):
                    rings.append(_get_ring(m, n, first, last))
                    owners.append(k)
        return self._build_rings(rings), np.array(owners, dtype=int)

    def _is_steady(self, pieces: list[list[tuple[int, npt.NDArray]]]) -> bool:
        """
        Determines whether the pieces of the arc are the same at all of the times
        of a part, given those at each, with cuts that move by less than the
        spacing of the scan azimuths (not as fast as while the body turns). Those
        at its start and end alone may agree although the body turns away and
        back between them.
        """
        spacing = self.azimuths[1] - self.azimuths[0]
        first = pieces[0]
        return all(
            len(other) == len(first)
            and all(
                direction == other_direction
                and abs(a[0] - b[0]) < spacing
                and abs(a[-1] - b[-1]) < spacing
                for (direction, a), (other_direction, b) in zip(first, other)
            )
            for other in pieces[1:]
        )

    def _build_rings(self, rings: list[tuple[npt.NDArray, npt.NDArray]]) -> npt.NDArray:
        """
        Builds polygons from the time indices and scan azimuths (degrees) of
        their points.
        """
        polygons = np.empty(len(rings), dtype=object)
        if len(rings) == 0:
            return polygons
        points = self._trace(*(np.concatenate(values) for values in zip(*rings)))
        lengths = np.array([len(time) for time, _ in rings])
        offsets = np.cumsum(lengths) - lengths
        # those with the same number of points are built together
        for length in np.unique(lengths):
            index = np.flatnonzero(lengths == length)
            polygons[index] = build_split_polygons(
                *points[:, offsets[index, None] + np.arange(length)]
            )
        return polygons


def _pair_pieces(
    first: list[tuple[int, npt.NDArray]], last: list[tuple[int, npt.NDArray]]
) -> list[tuple[npt.NDArray, npt.NDArray]]:
    """
    Pairs the pieces of an arc (see `_ArcSweep._get_pieces`) at two times: in
    order, if their directions are the same, or, if a piece appears, disappears,
    or divides between the times, by the azimuths that they have in common.

    Returns:
        list[tuple[numpy.typing.NDArray, numpy.typing.NDArray]]: the scan
            azimuths (degrees) of each pair at the first and last time
    """
    if [direction for direction, _ in first] == [direction for direction, _ in last]:
        return [(a, b) for (_, a), (_, b) in zip(first, last)]
    pairs = []
    for direction, a in first:
        for other, b in last:
            lower, upper = max(a[0], b[0]), min(a[-1], b[-1])
            if direction == other and lower < upper:
                pairs.append(
                    tuple(
                        np.concatenate([[lower], x[(x > lower) & (x < upper)], [upper]])
                        for x in (a, b)
                    )
                )
    return pairs


def _get_ring(
    start: int, end: int, first: npt.NDArray, last: npt.NDArray
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Gets the ring around the area that a piece of an arc sweeps over a part: the
    piece at the end, its upper end backward in time, the piece at the start
    (reversed), and its lower end forward in time.

    Args:
        start (int): The index of the time at the start of the part.
        end (int): The index of the time at its end.
        first (numpy.typing.NDArray): The scan azimuths (degrees) of the piece
            at the start.
        last (numpy.typing.NDArray): Its scan azimuths at the end.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the time indices and
            scan azimuths (degrees) of the ring's points
    """
    inner = np.arange(start + 1, end)
    # (the ends move little over a part of more than two times)
    lower, upper = (
        first[k] + (last[k] - first[k]) * (inner - start) / (end - start)
        for k in (0, -1)
    )
    return (
        np.concatenate(
            [
                np.full(len(last), end),
                inner[::-1],
                np.full(len(first), start),
                inner,
            ]
        ),
        np.concatenate([last, upper[::-1], first[::-1], lower]),
    )
