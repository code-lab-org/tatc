"""
Methods to match up two sets of observations: the pairs of observations of
the same or of nearby places at nearly the same time, with what each records.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import timedelta

import geopandas as gpd
import numpy as np
import pandas as pd

from .._core.ellipsoid import geodetic_to_rectangular, get_local_axes
from .._core.geometry import WGS84_GEOD, hash_geometries
from .._core.results import get_observation_times
from ._inputs import check_max_time_difference, to_geographic
from ._targets import count_before, get_targets

_ANGLES = ("platform_alt", "platform_az")
"""Columns of the direction of the platform of an observation of a point."""


def _check_limit(name: str, value: float | None, most: float) -> None:
    """Checks a limit on the pairs: from 0 to the most, or `None` for none."""
    if value is not None and not 0 <= value <= most:
        reach = "non-negative" if np.isinf(most) else f"from 0 to {most:g}"
        raise ValueError(f"{name} must be {reach}, not {value}")


def _prepare(
    observations: gpd.GeoDataFrame, name: str, points: bool
) -> tuple[gpd.GeoDataFrame, np.ndarray]:
    """
    Prepares one of the two sets of observations: with a `target_hash` (of
    its geometry, for each not given) and a unique index, in
    longitude/latitude coordinates.

    Args:
        observations (geopandas.GeoDataFrame): The observations.
        name (str): The name of the argument, for errors.
        points (bool): `True` to require points.

    Returns:
        tuple[geopandas.GeoDataFrame, numpy.ndarray]: the observations, and
            the time of each (nanoseconds since 1970, UTC, or that of `NaT`,
            also for one with neither a `target_hash` nor a place)
    """
    if not isinstance(observations, gpd.GeoDataFrame):
        raise TypeError(
            f"{name} must be a GeoDataFrame of observations, "
            f"not a {type(observations).__name__}"
        )
    gdf = to_geographic(observations.reset_index(drop=True))
    try:
        times = get_observation_times(gdf)
    except ValueError as error:
        raise ValueError(f"{name}: {error}") from error
    if points and not (gdf.geom_type == "Point").all():
        raise ValueError(
            f"{name} must be of points to find those within max_distance (set the "
            "geometry of others to a point of each, such as the `position` of an "
            "occultation)"
        )
    nanoseconds = pd.DatetimeIndex(times).as_unit("ns").asi8
    if "target_hash" not in gdf.columns:
        gdf["target_hash"] = None
    missing = gdf["target_hash"].isna().to_numpy()
    if missing.any():
        # (those without a place would otherwise be of one target)
        placed = ~(gdf.geometry.isna() | gdf.geometry.is_empty).to_numpy()
        hashes = gdf["target_hash"].to_numpy(dtype=object, copy=True)
        hashes[missing & placed] = hash_geometries(gdf.geometry[missing & placed])
        gdf["target_hash"] = hashes
        nanoseconds = np.where(missing & ~placed, pd.NaT.value, nanoseconds)
    return gdf, nanoseconds


def _pair_targets(
    keys: tuple[np.ndarray, np.ndarray],
    times: tuple[np.ndarray, np.ndarray],
    limit: int,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Finds the pairs of observations of the same target whose times differ by
    at most a limit.

    Args:
        keys (tuple[numpy.ndarray, numpy.ndarray]): The target of each of the
            first and of the second observations.
        times (tuple[numpy.ndarray, numpy.ndarray]): Their times (nanoseconds).
        limit (int): The maximum time difference (nanoseconds).

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the row of the first and of the
            second observation of each pair
    """
    codes, _ = pd.factorize(np.concatenate([keys[0], keys[1]]))
    code_1, code_2 = codes[: len(keys[0])], codes[len(keys[0]) :]
    # the second observations of a target in order of time: those within the
    # limit of a first observation are consecutive
    order = np.lexsort((times[1], code_2))
    ordered = (code_2[order], times[1][order])
    start = count_before(ordered, (code_1, times[0] - limit), "left")
    stop = count_before(ordered, (code_1, times[0] + limit), "right")
    counts = stop - start
    first = np.repeat(np.arange(len(code_1)), counts)
    offset = np.arange(len(first)) - np.repeat(np.cumsum(counts) - counts, counts)
    return first, order[start[first] + offset]


def _pair_places(
    points: tuple[np.ndarray, np.ndarray],
    times: tuple[np.ndarray, np.ndarray],
    limit: int,
    max_distance: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Finds the pairs of observations of points within a distance of each other
    whose times differ by at most a limit.

    Args:
        points (tuple[numpy.ndarray, numpy.ndarray]): The points (longitude
            and latitude) of the first and of the second observations.
        times (tuple[numpy.ndarray, numpy.ndarray]): Their times (nanoseconds).
        limit (int): The maximum time difference (nanoseconds).
        max_distance (float): The maximum distance (meters).

    Returns:
        tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]: the row of the
            first and of the second observation of each pair, and their
            distance (meters)
    """
    # imported here, as it takes time to import
    from scipy.spatial import cKDTree  # pylint: disable=import-outside-toplevel

    if len(times[0]) == 0 or len(times[1]) == 0:
        return np.array([], dtype=int), np.array([], dtype=int), np.array([])
    # candidates: neighbors in space and time together, each coordinate in
    # units of its limit (a straight line is no longer than the distance on
    # the ellipsoid), with some margin for rounding
    reach, origin = max(max_distance, 1e-2), times[0].min()
    period = max(limit, 1_000_000)
    trees = [
        cKDTree(
            np.column_stack(
                [
                    geodetic_to_rectangular(xy[:, 0], xy[:, 1]).T / reach,
                    (time - origin) / period,
                ]
            )
        )
        for xy, time in zip(points, times)
    ]
    pairs = trees[0].sparse_distance_matrix(
        trees[1], 1 + 1e-3, p=np.inf, output_type="ndarray"
    )
    first, second = pairs["i"].astype(int), pairs["j"].astype(int)
    within = np.abs(times[1][second] - times[0][first]) <= limit
    first, second = first[within], second[within]
    _, _, distance = WGS84_GEOD.inv(*points[0][first].T, *points[1][second].T)
    distance = np.asarray(distance, dtype=float)
    within = distance <= max_distance
    return first[within], second[within], distance[within]


def _get_directions(gdf: gpd.GeoDataFrame, points: np.ndarray) -> np.ndarray:
    """
    Gets the direction from each observed point to its platform as an
    Earth-fixed unit vector, by which to compare those of different points
    (whose verticals and norths differ, the latter much near a pole).

    Args:
        gdf (geopandas.GeoDataFrame): The observations.
        points (numpy.ndarray): The longitude and latitude of each.

    Returns:
        numpy.ndarray: the directions (shape (3, n), `NaN` without angles)
    """
    elevation, azimuth = (
        np.radians(gdf[column].to_numpy(dtype=float)) for column in _ANGLES
    )
    east, north, up = get_local_axes(points[:, 0], points[:, 1])
    return (
        np.cos(elevation) * (np.sin(azimuth) * east + np.cos(azimuth) * north)
        + np.sin(elevation) * up
    )


def _get_angle_differences(
    frames: tuple[gpd.GeoDataFrame, gpd.GeoDataFrame],
    points: tuple[np.ndarray, np.ndarray],
) -> np.ndarray:
    """
    Gets the angle between the directions from the observed points of each
    pair to their platforms.

    Args:
        frames (tuple[geopandas.GeoDataFrame, geopandas.GeoDataFrame]): The
            first and the second observation of each pair.
        points (tuple[numpy.ndarray, numpy.ndarray]): Their longitudes and
            latitudes.

    Returns:
        numpy.ndarray: the angles (degrees)
    """
    one, two = (_get_directions(gdf, xy) for gdf, xy in zip(frames, points))
    # (accurate for small angles, as an arccosine is not)
    return np.degrees(
        2
        * np.arctan2(
            np.linalg.norm(one - two, axis=0), np.linalg.norm(one + two, axis=0)
        )
    )


def _keep_nearest(
    first: np.ndarray, second: np.ndarray, keys: list[np.ndarray]
) -> np.ndarray:
    """
    Selects one pair of each first observation: that of the least of each of
    several keys in turn, and then of the earliest row of the second.

    Args:
        first (numpy.ndarray): The row of the first observation of each pair.
        second (numpy.ndarray): The row of the second.
        keys (list[numpy.ndarray]): The keys, in order of preference.

    Returns:
        numpy.ndarray: the pairs to keep
    """
    order = np.lexsort((second, *keys[::-1], first))
    ordered = first[order]
    return order[np.r_[True, ordered[1:] != ordered[:-1]][: len(order)]]


def _get_attributes(targets: gpd.GeoDataFrame, hashes: np.ndarray) -> pd.DataFrame:
    """
    Gets the columns of targets (besides their geometry) for the target of
    each pair, missing for one that is not among them. A target is that of
    its own `target_hash`, if it has one that a pair does, or else that of
    the hash of its geometry.

    Args:
        targets (geopandas.GeoDataFrame): The targets.
        hashes (numpy.ndarray): The `target_hash` of each pair.

    Returns:
        pandas.DataFrame: the columns of the target of each pair
    """
    if not isinstance(targets, gpd.GeoDataFrame):
        raise TypeError(
            f"targets must be a GeoDataFrame, not a {type(targets).__name__}"
        )
    known = pd.DataFrame(get_targets(targets, targets)).drop(columns="geometry")
    if "target_hash" in targets.columns:
        given = targets["target_hash"].to_numpy(dtype=object)
        known["target_hash"] = np.where(
            pd.Series(given).isin(hashes), given, known["target_hash"]
        )
    repeated = known["target_hash"].duplicated(keep=False)
    if (repeated & known["target_hash"].isin(hashes)).any():
        raise ValueError(
            "several targets are at the same place (or have the same target_hash), "
            "so which of them a pair observes is not known: give one for each"
        )
    known = known[~repeated].set_index("target_hash")
    return known.reindex(hashes).reset_index(drop=True)


def _build_pairs(
    first: gpd.GeoDataFrame,
    second: gpd.GeoDataFrame,
    columns: dict[str, np.ndarray],
    nearby: bool,
    targets: gpd.GeoDataFrame | None,
) -> gpd.GeoDataFrame:
    """
    Builds the data frame of pairs (see `pair_observations`).

    Args:
        first (geopandas.GeoDataFrame): The first observation of each pair.
        second (geopandas.GeoDataFrame): The second.
        columns (dict[str, numpy.ndarray]): The columns of the pairs.
        nearby (bool): `True` if the two may be of different targets.
        targets (geopandas.GeoDataFrame | None): The targets, or `None`.

    Returns:
        geopandas.GeoDataFrame: the pairs
    """
    hashes = first["target_hash"]
    attributes = (
        pd.DataFrame(index=first.index)
        if targets is None
        else _get_attributes(targets, hashes.to_numpy())
    )
    one = first.drop(columns=["target_hash", first.geometry.name])
    two = (
        second if nearby else second.drop(columns=["target_hash", second.geometry.name])
    )
    parts = [
        pd.DataFrame({"target_hash": hashes, "geometry": first.geometry}),
        attributes,
        pd.DataFrame(columns),
        pd.DataFrame(one).add_suffix("_1"),
        pd.DataFrame(two).add_suffix("_2"),
    ]
    names = pd.Index([name for part in parts for name in part.columns])
    if names.has_duplicates:
        raise ValueError(
            "targets have columns named as those of the pairs: "
            + ", ".join(names[names.duplicated()].unique())
        )
    return gpd.GeoDataFrame(
        pd.concat(parts, axis=1), geometry="geometry", crs=first.crs or "EPSG:4326"
    )


def pair_observations(
    first: gpd.GeoDataFrame,
    second: gpd.GeoDataFrame,
    max_time_difference: timedelta,
    max_distance: float | None = None,
    max_angle_difference: float | None = None,
    nearest: str | None = None,
    targets: gpd.GeoDataFrame | None = None,
) -> gpd.GeoDataFrame:
    """
    Pairs two sets of observations of the same or of nearby places at nearly
    the same time (matchups), such as those of a satellite with those of a
    reference satellite, or with the measurements of radiosondes or buoys.
    Each pair keeps what both record, such as their times, platforms, and
    angles, unlike `find_coincident_observations`, which finds when any
    number of platforms observe a place together.

    Without `max_distance`, an observation pairs with those of the same
    target (the same `target_hash`), as of the same points given to
    `collect_observations` for two satellites. With it, observations of
    points pair if within that distance on the ellipsoid, whatever their
    elevations, as of a satellite's points with the places of other
    measurements. Either may be of any source: a data frame with a geometry
    and a time (and, for its `target_hash`, that given or, if missing, the
    hash of its geometry).

    The time of an observation is its `epoch`, `time`, or `closest_time`, or
    else the midpoint of its `start` and `end` (in UTC, if without a time
    zone). For a scanning instrument, the epoch is when its scan crosses the
    point, while its period may last minutes. An observation without a time
    has no pairs, nor does one without a place (a missing or empty geometry),
    unless by a given `target_hash`.

    Every observation of `first` pairs with every one of `second` within the
    limits, so several pairs may share an observation, such as those of an
    overpass with the hourly measurements of a station. With `nearest`, each
    observation of `first` keeps one pair, while one of `second` may still
    be in several. Observations pair whether or not they are valid (their
    `valid_obs`, if given, as of a ground track), but the pair kept is with a
    valid one of `second`, if any is within the limits. Platforms are not
    compared: the observations of two instruments of one satellite pair as
    those of two satellites do.

    Args:
        first (geopandas.GeoDataFrame): The first observations.
        second (geopandas.GeoDataFrame): The second observations, such as the
            reference.
        max_time_difference (datetime.timedelta): The maximum difference
            between the times of a pair.
        max_distance (float | None): The maximum distance (meters) between
            the points of a pair, or `None` to pair the same targets.
        max_angle_difference (float | None): The maximum angle (degrees)
            between the directions from the places of a pair to their
            platforms (from `platform_alt` and `platform_az`, which both must
            have), or `None` for any.
        nearest (str | None): `"time"` or `"distance"`, to keep only the pair
            of each observation of `first` that is nearest in time or in
            distance (and, of several as near, in the other), of those with
            a valid observation of `second` if there are any, or `None` for
            every pair.
        targets (geopandas.GeoDataFrame | None): The targets of `first`, whose
            other columns (such as a station's name) are given for each pair,
            or `None`. They are matched by their `target_hash`, if they have
            that of the pair, or else by the hash of their geometry.

    Returns:
        geopandas.GeoDataFrame: A row for each pair, sorted by the times of
        the first and second observations, with columns:

        - `target_hash` and `geometry`: the target of the first observation
        - the other columns of `targets`
        - `time_difference`: the time of the second less that of the first
          (negative if the second is earlier)
        - `separation` (with `max_distance`): their distance (meters)
        - `angle_difference` (if both have `platform_alt` and `platform_az`):
          the angle (degrees) between the directions to their platforms
        - the other columns of the first observation, suffixed `_1` (such as
          `satellite_1`, `epoch_1`, and `platform_alt_1`)
        - those of the second, suffixed `_2`, including its `target_hash` and
          geometry with `max_distance`

    Example:
        The observations of the same points by two satellites within an hour
        of each other, and those at incidence angles within 30 degrees (see
        the example of `collect_observations` for the other inputs)::

            from tatc.analysis import collect_observations, pair_observations
            from tatc.schemas import TrainConstellation

            train = TrainConstellation(
                name="Train",
                orbit=satellite.orbit,
                instruments=satellite.instruments,
                number_satellites=2,
                interval=timedelta(minutes=30),
            )
            first, second = train.generate_members()
            pairs = pair_observations(
                collect_observations(points, first, start, end),
                collect_observations(points, second, start, end),
                max_time_difference=timedelta(hours=1),
            )
            incidence_difference = (pairs.platform_alt_2 - pairs.platform_alt_1).abs()
            similar = pairs[incidence_difference <= 30]
    """
    limit = check_max_time_difference(max_time_difference).as_unit("ns").value
    # (no more than a century, so that a time and the limit do not overflow)
    limit = min(limit, 36525 * 86400 * 10**9)
    _check_limit("max_distance", max_distance, np.inf)
    _check_limit("max_angle_difference", max_angle_difference, 180)
    if nearest not in (None, "time", "distance"):
        raise ValueError(
            f"nearest must be 'time', 'distance', or None, not {nearest!r}"
        )
    nearby = max_distance is not None
    frames, times, points = [], [], []
    for observations, name in ((first, "first"), (second, "second")):
        gdf, time = _prepare(observations, name, nearby)
        # (the axes of the same target are the same wherever it is)
        xy = (
            np.column_stack([gdf.geometry.x, gdf.geometry.y])
            if nearby
            else np.zeros((len(gdf), 2))
        )
        # those without a time (or a place, see `_prepare`) have no pairs
        kept = (time != pd.NaT.value) & np.isfinite(xy).all(axis=1)
        frames.append(gdf[kept].reset_index(drop=True))
        times.append(time[kept])
        points.append(xy[kept])
    angled = all(set(_ANGLES) <= set(gdf.columns) for gdf in frames)
    if max_angle_difference is not None and not angled:
        raise ValueError(
            "max_angle_difference needs the platform_alt and platform_az of both "
            "the first and the second observations"
        )
    if nearby:
        row_1, row_2, distance = _pair_places(points, times, limit, max_distance)
    else:
        row_1, row_2 = _pair_targets(
            tuple(gdf["target_hash"].to_numpy() for gdf in frames), times, limit
        )
        distance = np.zeros(len(row_1))
    columns = {"time_difference": times[1][row_2] - times[0][row_1]}
    if nearby:
        columns["separation"] = distance
    if angled:
        columns["angle_difference"] = _get_angle_differences(
            (frames[0].iloc[row_1], frames[1].iloc[row_2]),
            (points[0][row_1], points[1][row_2]),
        )
    kept = np.arange(len(row_1))
    if max_angle_difference is not None:
        kept = np.flatnonzero(columns["angle_difference"] <= max_angle_difference)
    if nearest is not None:
        keys = [np.abs(columns["time_difference"])[kept], distance[kept]]
        if nearest == "distance":
            keys = keys[::-1]
        if "valid_obs" in frames[1].columns:
            valid = frames[1]["valid_obs"].eq(True).to_numpy(dtype=bool, na_value=False)
            keys = [~valid[row_2[kept]], *keys]
        kept = kept[_keep_nearest(row_1[kept], row_2[kept], keys)]
    # in order of time (and of the rows, at the same times)
    kept = kept[
        np.lexsort(
            (row_2[kept], row_1[kept], times[1][row_2[kept]], times[0][row_1[kept]])
        )
    ]
    columns = {column: values[kept] for column, values in columns.items()}
    columns["time_difference"] = columns["time_difference"].astype("timedelta64[ns]")
    return _build_pairs(
        frames[0].iloc[row_1[kept]].reset_index(drop=True),
        frames[1].iloc[row_2[kept]].reset_index(drop=True),
        columns,
        nearby,
        targets,
    )
