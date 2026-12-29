"""
The data frames of the results of analyses: their columns (by the kinds of
platforms that observe), empty frames with the columns and types of each kind
of result, and the combination of the results of several platforms.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
from collections.abc import Callable, Iterable, Mapping
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from ._inputs import group_platforms
from ._platforms import PLATFORM_COLUMNS

# the types of the columns of results
STRING = "str"
FLOAT = "float"
BOOL = "bool"
INTEGER = "int"
OBJECT = "object"
TIME = "datetime64[ns, utc]"
DURATION = "timedelta64[ns]"

# the columns of a target: its hash and geometry
TARGET = {"target_hash": STRING, "geometry": OBJECT}
# the columns of the window of an observation
WINDOW = {"start": TIME, "epoch": TIME, "end": TIME}
# the columns of the direction of a platform as seen from a target
PLATFORM_ANGLES = {"platform_alt": FLOAT, "platform_az": FLOAT}
# the columns of the solar conditions of an observation
SOLAR = {
    "sat_sunlit": BOOL,
    "solar_alt": FLOAT,
    "solar_az": FLOAT,
    "solar_time": FLOAT,
    "glint_angle": FLOAT,
}


def build_empty_frame(columns: Mapping[str, str]) -> gpd.GeoDataFrame:
    """
    Builds an empty data frame of results.

    Args:
        columns (Mapping[str, str]): The type of each column, in order.

    Returns:
        geopandas.GeoDataFrame: Empty data frame (in WGS 84 coordinates).
    """
    return _build_empty_frame(tuple(columns.items())).copy()


@functools.lru_cache
def _build_empty_frame(columns: tuple[tuple[str, str], ...]) -> gpd.GeoDataFrame:
    """
    Builds the empty data frame of some columns (the name and type of each)
    once, as a copy of it takes much less time.
    """
    return gpd.GeoDataFrame(
        {column: pd.Series([], dtype=dtype) for column, dtype in columns},
        crs="EPSG:4326",
    )


def combine_results(
    results: list[gpd.GeoDataFrame],
    single: bool,
    sort_by: str,
    empty: Callable[[], gpd.GeoDataFrame],
    stable: bool = True,
) -> gpd.GeoDataFrame:
    """
    Combines the results of an analysis of one or more targets, satellites,
    and instruments: the result of a single one (see `_is_single`), or
    otherwise all of them, concatenated, sorted, and re-indexed (or an
    empty result if there are none).

    Args:
        results (list[geopandas.GeoDataFrame]): The results.
        single (bool): True, if the analysis is of a single one of each.
        sort_by (str): The column by which to sort combined results.
        empty (Callable[[], geopandas.GeoDataFrame]): Gets an empty result.
        stable (bool): True, to keep the order of results that sort equally.

    Returns:
        geopandas.GeoDataFrame: the combined results
    """
    if single:
        return results[0]
    if len(results) == 0:
        return empty()
    return (
        pd.concat(results)
        .sort_values(sort_by, kind="stable" if stable else "quicksort")
        .reset_index(drop=True)
    )


def get_platform_columns(frame: pd.DataFrame) -> list[str]:
    """
    Gets the columns of a result that name its observing platforms (see
    `PLATFORM_COLUMNS`), in their standard order.

    Args:
        frame (pandas.DataFrame): The result.

    Returns:
        list[str]: the platform columns
    """
    return [column for column in PLATFORM_COLUMNS if column in frame.columns]


def get_platform_kinds(frame: pd.DataFrame) -> np.ndarray:
    """
    Gets the kind of the observing platform of each row of a result: the
    first of its `satellite`, `aircraft`, `surface_platform`, or
    `radar_station` columns (see `PLATFORM_COLUMNS`) that names it.

    Args:
        frame (pandas.DataFrame): The result.

    Returns:
        numpy.ndarray: the platform column of each row
    """
    kinds = pd.Series(None, index=frame.index, dtype=object)
    for column in get_platform_columns(frame):
        kinds[kinds.isna() & frame[column].notna()] = column
    if kinds.isna().any():
        raise ValueError(
            "each row must name its platform in a "
            + ", ".join(PLATFORM_COLUMNS[:-1])
            + f", or {PLATFORM_COLUMNS[-1]} column"
        )
    return kinds.to_numpy()


def get_platforms(frame: pd.DataFrame) -> np.ndarray:
    """
    Gets the observing platform of each row of a result, named by its
    `satellite`, `aircraft`, `surface_platform`, or `radar_station` column
    (see `get_platform_kinds`), as its kind and name (so that a satellite
    and an aircraft of the same name are different platforms).

    Args:
        frame (pandas.DataFrame): The result.

    Returns:
        numpy.ndarray: the platform (kind and name) of each row
    """
    kinds = get_platform_kinds(frame)
    names = np.empty(len(frame), dtype=object)
    for column in pd.unique(kinds):
        rows = kinds == column
        names[rows] = _get_platform_key(
            column, frame.loc[rows, column].astype(str)
        ).to_numpy()
    return names


def _get_platform_key(column: str, name: str | pd.Series) -> str | pd.Series:
    """
    Gets the key that identifies a platform (or each of a series of
    platforms) of a kind across kinds: its kind's column and its name (see
    `get_platforms`).

    Args:
        column (str): The column of the platform's kind (see
            `PLATFORM_COLUMNS`).
        name (str | pandas.Series): The platform's name, or a series of names.

    Returns:
        str | pandas.Series: the key(s)
    """
    return column + ": " + name


def get_platform_lookup(platforms: object) -> dict[str, Any]:
    """
    Gets each observing platform of any kind by its key in results (see
    `get_platforms`), checking the platforms (see `group_platforms`).

    Args:
        platforms (object): A platform or a list of them.

    Returns:
        dict[str, Any]: the platform of each key
    """
    return {
        _get_platform_key(kind.column, platform.name): platform
        for kind, members in group_platforms(platforms).items()
        for platform in members
    }


def check_platform_lookup(lookup: dict[str, Any], keys: Iterable[str]) -> None:
    """
    Checks that platforms (see `get_platform_lookup`) include the platform
    of each row of a result (by its key, see `get_platforms`), raising a
    `ValueError` otherwise.

    Args:
        lookup (dict[str, Any]): The platform of each key.
        keys (Iterable[str]): The key of the platform of each row.
    """
    missing = sorted(set(keys) - set(lookup))
    if missing:
        column, name = missing[0].split(": ", 1)
        raise ValueError(
            "platforms must include the platform of each row, such as the "
            f"{column.replace('_', ' ')} named {name!r}"
        )


def get_instruments(frame: pd.DataFrame) -> np.ndarray:
    """
    Gets the instrument of each row of a result: its `instrument` column, or
    `None` for every row if it has none (as for the footprints of radar
    stations alone).

    Args:
        frame (pandas.DataFrame): The result.

    Returns:
        numpy.ndarray: the instrument of each row
    """
    if "instrument" in frame.columns:
        return frame["instrument"].to_numpy()
    return np.full(len(frame), None, dtype=object)


def aggregate_names(
    grouped: pd.core.groupby.DataFrameGroupBy, column: str
) -> pd.Series:
    """
    Joins the names in a column of each group of a result (such as the
    platforms of each coincident observation), comma-separated, omitting
    missing names (as of the platforms of another kind), or `None` if all are
    missing. Sorts the names by group once rather than slicing each group.

    Args:
        grouped (pandas.core.groupby.DataFrameGroupBy): The grouped result.
        column (str): The column of names.

    Returns:
        pandas.Series: the joined names of each group
    """
    names = grouped[column]
    group = names.ngroup().to_numpy()
    present = names.obj.notna().to_numpy() & (group >= 0)
    # the present names in order of their group, then of their rows
    order = np.argsort(group[present], kind="stable")
    values = names.obj.to_numpy(dtype=object)[present][order]
    counts = np.bincount(group[present], minlength=names.ngroups)
    last = np.cumsum(counts)
    joined = np.full(names.ngroups, None, dtype=object)
    # most groups are of one name
    alone = counts == 1
    joined[alone] = values[last[alone] - 1]
    for g in np.flatnonzero(counts > 1):
        joined[g] = ", ".join(values[last[g] - counts[g] : last[g]])
    return pd.Series(
        joined.tolist(),
        index=names.size().index,
        name=column,
        # as the column's, if there are no groups
        dtype=names.obj.dtype if names.ngroups == 0 else None,
    )


def dissolve_frame(
    track: gpd.GeoDataFrame, by: str | list[str] | None = None
) -> gpd.GeoDataFrame:
    """
    Dissolves the footprints of valid observations (`valid_obs`, if given)
    of a track into one geometry, or one for each group of `by` (see
    `tatc.analysis.footprints.dissolve_footprints`).

    Args:
        track (geopandas.GeoDataFrame): The track.
        by (str | list[str] | None): The column(s) by which to group the
            footprints, or `None` for one geometry.

    Returns:
        geopandas.GeoDataFrame: the dissolved footprints
    """
    columns = [] if by is None else [by] if isinstance(by, str) else list(by)
    crs = track.crs if track.crs is not None else "EPSG:4326"
    if "valid_obs" in track.columns:
        track = track[track["valid_obs"].eq(True).to_numpy()]
    if track.empty:
        return gpd.GeoDataFrame(
            {
                column: pd.Series(
                    [], dtype=track[column].dtype if column in track else "object"
                )
                for column in columns
            },
            geometry=gpd.GeoSeries([], crs=crs),
            crs=crs,
        )
    geometry = track.geometry.name
    if not columns:
        return track[[geometry]].dissolve().reset_index(drop=True)
    dissolved = track[[*columns, geometry]].dissolve(by=columns, dropna=False)
    return dissolved.reset_index()[[*columns, geometry]]


def get_empty_observation_frame(
    platform_columns: list[str] | None = None,
    extra: Mapping[str, str] | None = None,
) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame of observations of targets (such as aggregated
    or coincident observations), with the columns that name their platforms.

    Args:
        platform_columns (list[str] | None): The columns that name the
            platforms (see `PLATFORM_COLUMNS`), by default `satellite`.
        extra (Mapping[str, str] | None): The types of any columns after the
            window of the observations (such as `PLATFORM_ANGLES`).

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            **TARGET,
            **dict.fromkeys(platform_columns or ["satellite"], STRING),
            "instrument": STRING,
            **WINDOW,
            **(extra or {}),
        }
    )


def get_empty_coverage_frame(omit_solar: bool) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for coverage analysis results.

    Args:
        omit_solar (bool): `True`, to omit solar angles to improve performance.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return get_empty_observation_frame(
        None, PLATFORM_ANGLES if omit_solar else {**PLATFORM_ANGLES, **SOLAR}
    )


def get_empty_footprint_observations(
    platform_columns: list[str], angles: bool
) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame of the observations of targets by footprints
    (see `collect_footprint_observations`).

    Args:
        platform_columns (list[str]): The columns that name the platforms.
        angles (bool): `True` to include the platform's angles.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return get_empty_observation_frame(
        platform_columns, PLATFORM_ANGLES if angles else None
    )


def get_empty_relay_contacts_frame() -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for relay contacts (see `collect_relay_contacts`).

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            **dict.fromkeys(["ground_station", "relay", "relay_satellite"], STRING),
            "geometry": OBJECT,
            "satellite": STRING,
            **WINDOW,
        }
    )


def get_empty_crosslinks_frame() -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for crosslinks (see `collect_crosslinks`).

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            "satellite": STRING,
            "crosslink_satellite": STRING,
            "geometry": OBJECT,
            **WINDOW,
        }
    )


def get_empty_latency_frame(
    platform_columns: list[str] | None = None, angles: bool = True
) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for latency results.

    Args:
        platform_columns (list[str] | None): The columns that name the
            observing platforms (see `PLATFORM_COLUMNS`), by default
            `satellite`.
        angles (bool): `True` to include the platform's angles
            (`platform_alt` and `platform_az`), as of observations that
            have them.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            **TARGET,
            **dict.fromkeys(platform_columns or ["satellite"], STRING),
            "instrument": STRING,
            **(PLATFORM_ANGLES if angles else {}),
            "ground_station": STRING,
            "downlinked": TIME,
            "latency": DURATION,
            "observed": TIME,
        }
    )


def get_empty_radar_track(timed: bool = False) -> gpd.GeoDataFrame:
    """
    Gets an empty data frame for radar track results.

    Args:
        timed (bool): `True` to include a `time` column.

    Returns:
        geopandas.GeoDataFrame: Empty data frame.
    """
    return build_empty_frame(
        {
            **({"time": TIME} if timed else {}),
            "radar_station": STRING,
            "band": STRING,
            "inner_ground_range": FLOAT,
            "outer_ground_range": FLOAT,
            "valid_obs": BOOL,
            "geometry": OBJECT,
        }
    )
