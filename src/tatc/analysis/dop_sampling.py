"""
Methods to analyze dilution of precision.

@author: Michael P. Jones <mpj@mit.edu>
@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime
from enum import Enum

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import Point as ShapelyPoint
from skyfield.api import wgs84

from .._core.warnings import warn
from ..schemas import Point, Satellite
from .._core.geometry import get_point_coordinates
from ._inputs import check_satellites
from .._core.time import (
    check_times,
    to_time,
)


class DopMethod(str, Enum):
    """
    The dilution of precision (DOP) to compute, which may be geometric,
    position (3D), horizontal, vertical, or time.
    """

    GDOP = "gdop"  # Geometric Dilution of Precision
    PDOP = "pdop"  # Position (3D) Dilution of Precision
    HDOP = "hdop"  # Horizontal Dilution of Precision
    VDOP = "vdop"  # Vertical Dilution of Precision
    TDOP = "tdop"  # Time Dilution of Precision


def compute_dop(
    times: list[datetime],
    point: Point | ShapelyPoint,
    satellites: list[Satellite],
    min_elevation: float,
    dop_method: DopMethod | None = None,
    min_count_visible: int = 4,
    systems: list[str] | None = None,
) -> gpd.GeoDataFrame:
    """
    Computes the dilution of precision (DOP) of a receiver at a point over
    time: how the geometry of the navigation satellites in view scales the
    errors of its position and time.

    By default, the receiver estimates a single clock bias common to all
    satellites. If `systems` labels each satellite with its navigation
    system (for example, "GPS" or "Galileo"), the receiver instead
    estimates a clock bias for each system with visible satellites, as
    for a receiver combining systems with different time scales. The
    system of the first satellite is the reference: TDOP is that system's
    clock dilution of precision and GDOP combines it with PDOP
    (GDOP^2 = PDOP^2 + TDOP^2); both are undefined (NaN) at times when no
    satellite of the reference system is visible.

    Args:
        times: a vector of datetimes at which to measure dilution of precision
        point: a ground point intended to view satellites: a TAT-C point or a
                shapely point (longitude, latitude, and optional elevation in meters)
        satellites: the list of satellites to be viewed by the ground point
        min_elevation: the minimum elevation angle (deg) to consider a satellite visible
        dop_method: dilution of precision calculation method, or None
                (default) for every method at once
        min_count_visible: minimum number of visible satellites, inclusive,
                required for a valid measurement (must be at least 4, since
                the calculation solves a 4-unknown system: 3D position plus
                clock bias); times with fewer visible satellites, or with
                fewer than 3 plus the number of systems with visible
                satellites, return NaN
        systems: the navigation system of each satellite (in the same order
                as `satellites`) to estimate a clock bias per system, or None
                (default) to estimate a single clock bias

    Returns:
        geopandas.GeoDataFrame: the dop for the given user location and
        satellites: with a `dop_method`, its value at each time (`dop`, indexed
        by time in UTC); without one, a row for each time with its `time`, the
        value of every method (`gdop`, `pdop`, `hdop`, `vdop`, and `tdop`), and
        the number of visible satellites (`visible`), computed together. Both have the
        `geometry` of the point.

    Example:
        The dilution of precision of 24 navigation satellites over an hour::

            from datetime import datetime, timedelta, timezone

            from shapely.geometry import Point
            from tatc.analysis import compute_dop
            from tatc.schemas import CircularOrbit, WalkerConstellation

            start = datetime(2026, 7, 1, tzinfo=timezone.utc)
            constellation = WalkerConstellation(
                name="Navigation",
                orbit=CircularOrbit(
                    mean_altitude=20180e3, inclination=55, epoch=start
                ),
                number_satellites=24,
                number_planes=6,
                relative_spacing=2,
            )
            times = [start + timedelta(minutes=10 * i) for i in range(7)]
            dop = compute_dop(
                times,
                Point(-112.07, 33.45),
                constellation.generate_members(),
                min_elevation=5,
            )
            print(dop[["time", "pdop", "visible"]])
    """
    check_satellites(satellites, allow_single=False)
    check_times(times)
    # index each satellite's clock bias (0 for the reference system)
    if systems is None:
        system_index = np.zeros(len(satellites), dtype=int)
    else:
        if len(systems) != len(satellites):
            raise ValueError(
                f"systems has {len(systems)} labels for {len(satellites)} satellites"
            )
        system_order = list(dict.fromkeys(systems))
        system_index = np.array([system_order.index(s) for s in systems], dtype=int)

    # construct skyfield times for each datetime
    sk_times = to_time(times)

    # construct skyfield geodetic position for user
    longitude, latitude, elevation = get_point_coordinates(point)
    sk_position = wgs84.latlon(latitude, longitude, elevation)

    # propagate each satellite's orbit at every requested time, using
    # per-time nearest-element selection for multi-element orbits (matching
    # get_orbit_track_at_time's handling used throughout the rest of the
    # codebase), rather than a single element (closest to times[0]) whose
    # own propagation is reused for the whole time span regardless of how
    # far later times drift from that element's epoch
    orbit_tracks = [satellite.get_track(sk_times) for satellite in satellites]

    # compute elevation/azimuth angles and range
    altazs = [
        (orbit_track - sk_position.at(sk_times)).altaz() for orbit_track in orbit_tracks
    ]
    el = np.array([i[0].radians for i in altazs])
    az = np.array([i[1].radians for i in altazs])
    r = np.array([i[2].m for i in altazs])

    # compute number of visible satellites
    n = np.sum(el >= np.deg2rad(min_elevation), axis=0)

    # compute position of visible satellites (in local frame)
    x = r * np.cos(el) * np.cos(az)
    y = r * np.cos(el) * np.sin(az)
    z = r * np.sin(el)

    def _dops(i):
        """
        Compute the dilution of precision values of every method for time
        index i (NaN if too few satellites are visible).
        """
        mask = el[:, i] >= np.deg2rad(min_elevation)
        # systems with visible satellites (sorted, so the reference is first)
        visible_systems = np.unique(system_index[mask])
        if n[i] < max(min_count_visible, 3 + len(visible_systems)):
            return dict.fromkeys(DopMethod, np.nan)
        # H is a nx(3+k) matrix where n is the number of visible satellites
        # and k is the number of systems with visible satellites (named as in
        # the literature)
        # pylint: disable-next=invalid-name
        H = np.column_stack(
            (
                x[mask, i] / r[mask, i],
                y[mask, i] / r[mask, i],
                z[mask, i] / r[mask, i],
                (system_index[mask, None] == visible_systems[None, :]).astype(float),
            )
        )
        # calculate the pseudoinverse of H
        try:
            # pylint: disable-next=invalid-name
            H_inv = np.linalg.solve(H.T @ H, np.eye(H.shape[1]))
        except np.linalg.LinAlgError:
            # If the H matrix nearly singular, linalg will not be able to solve, return NaN and a warning
            warn("H matrix could not be inverted, NaN DOP value returned.")
            return dict.fromkeys(DopMethod, np.nan)
        # the reference clock is undefined if no reference satellite is visible
        reference_variance = H_inv[3, 3] if visible_systems[0] == 0 else np.nan
        return {
            DopMethod.GDOP: np.sqrt(
                H_inv[0, 0] + H_inv[1, 1] + H_inv[2, 2] + reference_variance
            ),
            DopMethod.PDOP: np.sqrt(H_inv[0, 0] + H_inv[1, 1] + H_inv[2, 2]),
            DopMethod.HDOP: np.sqrt(H_inv[0, 0] + H_inv[1, 1]),
            DopMethod.VDOP: np.sqrt(H_inv[2, 2]),
            DopMethod.TDOP: np.sqrt(reference_variance),
        }

    if dop_method is not None:
        dop_method = DopMethod(dop_method)
    dops = [_dops(i) for i in range(len(times))]
    geometry = gpd.points_from_xy([longitude] * len(dops), [latitude] * len(dops))
    index = pd.to_datetime(list(times), utc=True)
    if dop_method is None:
        return gpd.GeoDataFrame(
            {
                "time": index,
                **{
                    method.value: np.array([dop[method] for dop in dops], dtype=float)
                    for method in DopMethod
                },
                "visible": n.astype(int),
            },
            geometry=geometry,
            crs="EPSG:4326",
        )
    dop = np.array([dop[dop_method] for dop in dops], dtype=float)

    columns = {
        "dop": pd.Series(dop, dtype="float", index=index),
        "geometry": pd.Series(geometry, dtype="object", index=index),
    }
    dop_df = gpd.GeoDataFrame(columns, crs="EPSG:4326")

    return dop_df
