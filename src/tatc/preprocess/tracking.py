"""
Methods to track the features of a nature run over time (such as the storms
that `tatc.preprocess.find_features` finds at each time): to link the
features of consecutive frames that overlap (`link_features`), each link of a
type of transition by the links of its parent and child (a feature
continues, splits, merges, or both), with the changes of the features' values
(such as their areas), and to group linked features into lineages, with each
feature's branch of its lineage and its age (`assign_lineages`). Features and
their links form a graph (`FeatureGraph`), whose lineages the features'
observations (see `tatc.analysis.collect_feature_observations`) sample (see
`tatc.analysis.summarize_lineage_observations`). Requires xarray
(`pip install tatc[osse]`); `FeatureGraph.to_networkx` requires networkx and
`FeatureGraph.to_parquet` requires pyarrow.

The rules are those of the Graph Feature Tracking framework (GFT) of
Esmaeili and Grogan, which tracks storm clusters of a nature run as a
property graph.

@author: Negin Esmaeili <nesmaei2@asu.edu>
@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import os
from collections import defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import timedelta
from enum import Enum
from typing import Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from pydantic import BaseModel, ConfigDict, Field
from pyproj import Geod

from .. import constants
from .._warnings import warn
from ..utils._grids import FieldGrid
from .features import _get_time_dimension


class TransitionType(str, Enum):
    """
    The type of transition of a link from a feature (the parent) to a feature
    of the next frame (the child), by the links of each: whether the parent
    has several children, the child several parents, both, or neither. How
    the features change (in area, intensity, or any other value) is not a
    type, but the changes of the link (see `link_features`).
    """

    CONTINUED = "continued"
    """The child continues the parent, its only parent, of which it is the
    only child."""
    SPLIT = "split"
    """The parent splits into several children, this one among them."""
    MERGED = "merged"
    """Several parents, this one among them, merge into the child."""
    SPLIT_MERGED = "split_merged"
    """The parent splits, and the child also merges with another parent."""


_SPLITS = (TransitionType.SPLIT.value, TransitionType.SPLIT_MERGED.value)
"""The types of the links of a parent that splits."""

_SHORT_BRANCH_KEEP = 30
"""The characters kept at the start of a shortened branch name."""

_DISTANCE_TOLERANCE = 1e-3
"""Distances (meters) this close are tied: features at the same distance (as
of children mirrored about their parent) are ordered by longitude and
latitude, however the last bit of their distances rounds."""


class TrackingCriteria(BaseModel):
    """
    The criteria of the links between the features of consecutive frames, by
    the overlap of their cells (weighted by area): a child persists its
    parent of the greatest intersection over union (IoU) if that exceeds
    `persistence_iou`; a parent splits if it covers more than `overlap` of
    the area of each of several children, and several parents merge if each
    covers more than `overlap` of the child's area (see `TransitionType`). A
    value must exceed a criterion by more than `tolerance`, so that values
    tied with a criterion (as of one cell against two cells of the same
    area, an IoU of exactly one half) are not above it, however the last bit
    of their arithmetic rounds.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    persistence_iou: float = Field(
        0.5,
        gt=0,
        le=1,
        description="The intersection over union (IoU) of a child with its "
        + "parent above which the child persists the parent.",
    )
    overlap: float = Field(
        0.07,
        gt=0,
        le=1,
        description="The fraction of a child's area covered by a parent above "
        + "which the parent splits into it (one of several children) or merges "
        + "into it (one of several parents).",
    )
    tolerance: float = Field(
        1e-9,
        ge=0,
        description="The amount by which a value must exceed a criterion.",
    )


def _get_frame_pairs(
    times: pd.DatetimeIndex, max_gap: pd.Timedelta
) -> list[tuple[int, int]]:
    """
    Gets the pairs of consecutive frames (positions, in the order of their
    times) to link: those at most `max_gap` apart. Warns of the gaps.
    """
    order = np.argsort(times.as_unit("ns").asi8, kind="stable")
    pairs, gaps = [], []
    for first, second in zip(order[:-1], order[1:]):
        if times[second] - times[first] <= max_gap:
            pairs.append((int(first), int(second)))
        else:
            gaps.append((times[first], times[second]))
    if gaps:
        warn(
            f"{len(gaps)} gaps longer than {max_gap} between frames are not "
            + f"linked, e.g. from {gaps[0][0]} to {gaps[0][1]}"
        )
    return pairs


def _overlaps(parent: np.ndarray, child: np.ndarray, areas: np.ndarray) -> pd.DataFrame:
    """
    Gets the overlaps of the labels of two frames (flattened): the area of
    each pair of a parent and a child label that intersect, with the area of
    each, sorted by parent and child.
    """
    count = max(int(child.max(initial=0)), 0) + 1
    parent_area = np.bincount(parent, weights=areas, minlength=1)
    child_area = np.bincount(child, weights=areas, minlength=1)
    both = (parent > 0) & (child > 0)
    key = parent[both].astype(np.int64) * count + child[both]
    pair, inverse = np.unique(key, return_inverse=True)
    # the sums of each pair, in the order of its cells
    intersection = np.bincount(inverse, weights=areas[both], minlength=len(pair))
    parent_label, child_label = np.divmod(pair, count)
    return pd.DataFrame(
        {
            "parent_label": parent_label,
            "child_label": child_label,
            "intersection": intersection,
            "parent_area": parent_area[parent_label],
            "child_area": child_area[child_label],
        }
    )


def _classify(pairs: pd.DataFrame, criteria: TrackingCriteria) -> pd.DataFrame:
    """
    Gets the links of the overlapping pairs of a parent and a child frame,
    with their type of transition, IoU, and overlap (of the child's area). A
    pair is linked if the child persists its parent (the parent of the
    greatest IoU, the first of ties, if it is above the persistence
    criterion), or if the parent covers the child (its overlap is above the
    overlap criterion) and it covers other children or other parents cover
    the child. Each link's type is by the links of its parent and child (see
    `_get_types`).
    """
    tolerance = criteria.tolerance
    union = pairs["parent_area"] + pairs["child_area"] - pairs["intersection"]
    pairs = pairs.assign(
        iou=np.where(union > 0, pairs["intersection"] / union.where(union > 0, 1), 0),
        overlap=np.where(
            pairs["child_area"] > 0,
            pairs["intersection"]
            / pairs["child_area"].where(pairs["child_area"] > 0, 1),
            0,
        ),
    )
    covers = pairs["overlap"].to_numpy() > criteria.overlap + tolerance
    covering = pairs[covers]
    several = (
        covering.groupby("parent_label")["child_label"].transform("size") > 1
    ) | (covering.groupby("child_label")["parent_label"].transform("size") > 1)
    linked = np.zeros(len(pairs), dtype=bool)
    linked[np.flatnonzero(covers)[several.to_numpy()]] = True
    # each child's parent of the greatest IoU (the first of ties)
    best = (
        pairs.sort_values(
            ["child_label", "iou", "parent_label"], ascending=[True, False, True]
        )
        .groupby("child_label", sort=False)
        .head(1)
        .index
    )
    linked[pairs.index.get_indexer(best)] |= (
        pairs.loc[best, "iou"].to_numpy() > criteria.persistence_iou + tolerance
    )
    links = pairs[linked]
    return links.assign(type=_get_types(links["parent_label"], links["child_label"]))


def _get_types(parent: pd.Series, child: pd.Series) -> np.ndarray:
    """
    Gets the type of transition of each link (by its parent and child) from
    the links of its parent and child: split if its parent has several
    children, merged if its child has several parents, split-merged if both,
    and continued if neither.
    """
    split = (child.groupby(parent).transform("size") > 1).to_numpy()
    merged = (parent.groupby(child).transform("size") > 1).to_numpy()
    return np.select(
        [split & merged, split, merged],
        [
            TransitionType.SPLIT_MERGED.value,
            TransitionType.SPLIT.value,
            TransitionType.MERGED.value,
        ],
        default=TransitionType.CONTINUED.value,
    )


_ChangeKind = Literal["relative", "difference"]
"""How a link's change of a value is computed: `"relative"`, the child's
value less the parent's over the magnitude of the parent's, or
`"difference"`, the child's value less the parent's."""


def _get_changes(
    changes: Sequence[str] | Mapping[str, _ChangeKind] | None,
) -> dict[str, _ChangeKind]:
    """Gets the kind of each change of the links, by the column changed."""
    if changes is None:
        return {}
    if isinstance(changes, str):
        changes = [changes]
    if not isinstance(changes, Mapping):
        changes = {column: "relative" for column in changes}
    kinds = {}
    for column, kind in changes.items():
        if kind not in ("relative", "difference"):
            raise ValueError(
                f"the change of {column!r} must be 'relative' or 'difference', "
                + f"not {kind!r}"
            )
        kinds[str(column)] = kind
    return kinds


def _compute_change(parent: np.ndarray, child: np.ndarray, kind: _ChangeKind) -> Any:
    """Computes the changes of values from parents to children (relative
    changes are not a number where the parent's value is zero)."""
    difference = child - parent
    if kind == "difference":
        return difference
    magnitude = np.abs(parent.astype(float))
    return np.divide(
        difference.astype(float),
        magnitude,
        out=np.full(len(difference), np.nan),
        where=magnitude > 0,
    )


def _get_empty_links(changes: Mapping[str, _ChangeKind]) -> pd.DataFrame:
    """Gets a data frame of no links, with the columns of links."""
    return pd.DataFrame(
        {
            "parent": pd.Series(dtype=int),
            "child": pd.Series(dtype=int),
            "parent_time": pd.Series(dtype="datetime64[ns, UTC]"),
            "child_time": pd.Series(dtype="datetime64[ns, UTC]"),
            "type": pd.Series(dtype=str),
            "iou": pd.Series(dtype=float),
            "overlap": pd.Series(dtype=float),
            "speed_m_s": pd.Series(dtype=float),
            **{f"{column}_change": pd.Series(dtype=float) for column in changes},
        }
    )


def link_features(
    features: gpd.GeoDataFrame,
    labels: Any,
    criteria: TrackingCriteria | None = None,
    max_gap: timedelta | None = None,
    dimensions: Mapping[str, str] | None = None,
    changes: Sequence[str] | Mapping[str, Literal["relative", "difference"]] | None = (
        "area_m2",
    ),
) -> pd.DataFrame:
    """
    Links the features of consecutive frames (such as of
    `tatc.preprocess.find_features`) that overlap, by the areas of the cells
    they share (see `TrackingCriteria`), each link of a type of transition
    by the links of its parent and child (see `TransitionType`): a child
    continues its only parent (`"continued"`), a parent splits into several
    children (`"split"`), several parents merge into a child (`"merged"`),
    or a split child also merges (`"split_merged"`).

    How features change from parent to child is not a type, but the
    `changes` of each link: of their areas, by default, or of any other
    values of the features (such as `max_precip` or `integral_precip` of
    `find_features`). A relative change is the child's value less the
    parent's over the magnitude of the parent's (signed: positive as a
    feature grows; not a number where the parent's value is zero), and a
    difference is the child's value less the parent's (as for values that
    may be zero or change sign, such as anomalies). For example, the links
    that GFT calls varied in size are continued links whose absolute
    `area_m2_change` is above 0.2.

    Cells are weighted by their areas (as `find_features` weighs them, with
    the labels' coordinates, such as a `cell_area` coordinate). Frames more
    than `max_gap` apart are not linked (with a warning).

    Gives each link's `parent` and `child` (the index of the features),
    `parent_time` and `child_time`, `type` of transition, intersection over
    union (`iou`), `overlap` (the fraction of the child's area that the
    parent covers), `speed_m_s` (the WGS 84 geodesic distance between their
    centroids, over the time between them, a motion only of continued
    links), and the change of each value (`{column}_change`, such as
    `area_m2_change`), sorted by the parents' and children's times and
    labels.

    Args:
        features (geopandas.GeoDataFrame): The features, with the `frame`,
            `label`, `time`, `start`, `end`, `lon`, and `lat` of each (as
            `find_features` gives them).
        labels (xarray.DataArray): The label of each cell at each time (zero
            outside features), as `find_features` returns with
            `return_labels=True`.
        criteria (TrackingCriteria | None): The criteria of the links, or
            `None` for the defaults.
        max_gap (datetime.timedelta | None): The longest time between
            consecutive frames to link, or `None` for the features'
            durations (from `start` to `end`).
        dimensions (Mapping[str, str] | None): The names of the labels'
            `time` dimension and of its latitudes (`lat`) and longitudes
            (`lon`), if not the defaults.
        changes (Sequence[str] | Mapping[str, str] | None): The columns of
            the features whose relative changes to give, or a mapping of
            each column to its kind of change (`"relative"` or
            `"difference"`), or `None` for none.

    Returns:
        pandas.DataFrame: the links
    """
    # pylint: disable=too-many-locals,too-many-arguments,too-many-positional-arguments
    criteria = criteria or TrackingCriteria()
    kinds = _get_changes(changes)
    missing = [column for column in kinds if column not in features]
    if missing:
        raise ValueError(f"the features have no columns {missing} to change")
    relative = [
        column
        for column, kind in kinds.items()
        if kind == "relative" and not pd.api.types.is_numeric_dtype(features[column])
    ]
    if relative:
        raise ValueError(f"relative changes need numeric columns, not {relative}")
    if len(features) == 0:
        return _get_empty_links(kinds)
    dimensions = dict(dimensions or {})
    time_dim = _get_time_dimension(labels, dimensions.get("time"))
    grid = FieldGrid.from_field(
        labels, dimensions.get("lat"), dimensions.get("lon"), time_dim
    )
    if grid.kind == "unstructured":
        raise ValueError("labels need a regular or curvilinear grid, not unstructured")
    ordered = labels.transpose(time_dim, *grid.dims)
    areas = grid.cell_areas(labels)
    times = pd.DatetimeIndex(pd.to_datetime(ordered[time_dim].to_numpy(), utc=True))
    if max_gap is None:
        max_gap = pd.Timedelta(
            np.median((features["end"] - features["start"]).dt.total_seconds()),
            unit="s",
        )
    links = []
    for first, second in _get_frame_pairs(times, pd.Timedelta(max_gap)):
        parent = np.asarray(ordered.isel({time_dim: first}).to_numpy()).ravel()
        child = np.asarray(ordered.isel({time_dim: second}).to_numpy()).ravel()
        pairs = _overlaps(parent.astype(np.int64), child.astype(np.int64), areas)
        if len(pairs):
            links.append(
                _classify(pairs, criteria).assign(
                    parent_frame=first, child_frame=second
                )
            )
    if not links:
        return _get_empty_links(kinds)
    links = pd.concat(links, ignore_index=True)
    # the features of each link, by their frames and labels
    index = pd.Series(
        features.index,
        index=pd.MultiIndex.from_arrays([features["frame"], features["label"]]),
    )
    parent = index.reindex(
        pd.MultiIndex.from_arrays([links["parent_frame"], links["parent_label"]])
    )
    child = index.reindex(
        pd.MultiIndex.from_arrays([links["child_frame"], links["child_label"]])
    )
    known = parent.notna().to_numpy() & child.notna().to_numpy()
    if not known.all():
        raise ValueError(
            f"{int((~known).sum())} links are between labels that are not features "
            + "(the labels and features must come from the same find_features)"
        )
    parents = features.loc[parent.to_numpy()]
    children = features.loc[child.to_numpy()]
    # as lists: pyproj converts arrays of one value to scalars (deprecated in numpy)
    _, _, distance = Geod(ellps="WGS84").inv(
        parents["lon"].astype(float).tolist(),
        parents["lat"].astype(float).tolist(),
        children["lon"].astype(float).tolist(),
        children["lat"].astype(float).tolist(),
    )
    distance = np.asarray(distance, dtype=float)
    parent_time = pd.DatetimeIndex(pd.to_datetime(parents["time"], utc=True))
    child_time = pd.DatetimeIndex(pd.to_datetime(children["time"], utc=True))
    seconds = (child_time - parent_time).total_seconds().to_numpy()
    result = pd.DataFrame(
        {
            "parent": parent.to_numpy(),
            "child": child.to_numpy(),
            "parent_time": parent_time,
            "child_time": child_time,
            "type": links["type"].to_numpy(),
            "iou": links["iou"].to_numpy(),
            "overlap": links["overlap"].to_numpy(),
            "speed_m_s": np.divide(
                distance, seconds, out=np.zeros(len(links)), where=seconds > 0
            ),
            **{
                f"{column}_change": _compute_change(
                    parents[column].to_numpy(), children[column].to_numpy(), kind
                )
                for column, kind in kinds.items()
            },
            "_parent_label": links["parent_label"].to_numpy(),
            "_child_label": links["child_label"].to_numpy(),
        }
    )
    result = result.sort_values(
        ["parent_time", "_parent_label", "child_time", "_child_label"], kind="stable"
    )
    return result.drop(columns=["_parent_label", "_child_label"]).reset_index(drop=True)


def _utc(time: Any) -> pd.Timestamp:
    """Gets a time in UTC (a time without a zone is in UTC)."""
    time = pd.Timestamp(time)
    return time.tz_localize("UTC") if time.tzinfo is None else time.tz_convert("UTC")


def _great_circle(lon0, lat0, lon1, lat1) -> float:
    """Gets the great-circle distance (meters, on the mean sphere) of two points."""
    lon0, lat0, lon1, lat1 = (np.radians(v) for v in (lon0, lat0, lon1, lat1))
    half = (
        np.sin((lat1 - lat0) / 2) ** 2
        + np.cos(lat0) * np.cos(lat1) * np.sin((lon1 - lon0) / 2) ** 2
    )
    return float(
        2 * constants.EARTH_MEAN_RADIUS * np.arctan2(np.sqrt(half), np.sqrt(1 - half))
    )


def _leading_number(name: Any) -> float:
    """Gets the leading number of a lineage's name, for tie-breaks."""
    digits = ""
    for character in str(name).strip():
        if not character.isdigit():
            break
        digits += character
    return float(digits) if digits else float("inf")


# pylint: disable-next=too-many-arguments,too-many-positional-arguments,too-many-locals,too-many-statements
def _assign(
    order: list,
    time: dict,
    lon: dict,
    lat: dict,
    parents: dict,
    children: dict,
    max_branch_length: int | None,
) -> tuple[dict, dict]:
    """
    Assigns the lineage and branch of each feature, in the order given (by
    time). See `assign_lineages`.
    """
    branch: dict = {}
    lineage: dict = {}
    lineage_start: dict = {}
    shortened: dict = {}
    suffixes: dict = {}
    counter = 0

    def fit(name: str) -> str:
        if max_branch_length is None or len(name) <= max_branch_length:
            return name
        if name not in shortened:
            shortened[name] = f"{name[:_SHORT_BRANCH_KEEP]}...[{len(shortened) + 1}]"
        return shortened[name]

    def distance(a, b) -> float:
        if any(np.isnan(v) for v in (lon[a], lat[a], lon[b], lat[b])):
            return float("inf")
        return _great_circle(lon[a], lat[a], lon[b], lat[b])

    def nearest_first(origin, others: list) -> list:
        # by distance from the origin (ties within the tolerance by longitude,
        # then latitude)
        by_distance = sorted(others, key=lambda k: distance(origin, k))
        tie, first, keys = 0, None, {}
        for k in by_distance:
            d = distance(origin, k)
            if first is None or d - first > _DISTANCE_TOLERANCE:
                tie, first = tie + 1, d
            keys[k] = (tie, lon[k], lat[k])
        return sorted(by_distance, key=lambda k: keys[k])

    def suffix(parent, child) -> str:
        # children by distance from the parent
        if parent not in suffixes:
            kids = nearest_first(parent, children.get(parent, []))
            position: dict = {}
            for i, kid in enumerate(kids):
                position.setdefault(kid, i)
            suffixes[parent] = position
        i = suffixes[parent].get(child)
        if i is None:
            return "A"
        return chr(65 + i) if i < 26 else f"_{i + 1}"

    def oldest(info: list) -> Any:
        # the lineage of the parents that started first (then the lowest number)
        start: dict = {}
        for p in info:
            s = lineage_start.get(p["lineage"], time[p["id"]])
            if p["lineage"] not in start or s < start[p["lineage"]]:
                start[p["lineage"]] = s
        return min(start, key=lambda r: (start[r], _leading_number(r)))

    for node in order:
        info = [
            {"id": p, "branch": branch[p], "lineage": lineage[p], "type": t}
            for p, t in sorted(parents.get(node, []), key=lambda x: str(x[0]))
            if p in branch
        ]
        if not info:
            counter += 1
            branch[node] = lineage[node] = str(counter)
            lineage_start[str(counter)] = time[node]
            continue
        split = [p for p in info if p["type"] in _SPLITS]
        if (
            len(info) == 1
            and not split
            and info[0]["type"] != TransitionType.MERGED.value
        ):
            branch[node], lineage[node] = info[0]["branch"], info[0]["lineage"]
        elif len(info) == 1 and split:
            branch[node] = fit(info[0]["branch"] + suffix(info[0]["id"], node))
            lineage[node] = info[0]["lineage"]
        elif not split:
            branch[node] = fit("-".join(sorted({p["branch"] for p in info})))
            lineage[node] = oldest(info)
        else:
            chosen = oldest(info)
            candidates = [p for p in split if p["lineage"] == chosen] or split
            nearest = nearest_first(node, [p["id"] for p in candidates])[0]
            best = next(p for p in candidates if p["id"] == nearest)
            name = best["branch"] + suffix(best["id"], node)
            others = sorted({p["branch"] for p in info if p["id"] != best["id"]})
            branch[node] = fit("-".join([name] + others) if others else name)
            lineage[node] = chosen
    return lineage, branch


def assign_lineages(
    features: gpd.GeoDataFrame,
    links: pd.DataFrame,
    max_branch_length: int | None = 1000,
) -> gpd.GeoDataFrame:
    """
    Assigns the features linked by `link_features` to lineages: each
    feature's `lineage` (a number, from 1, in the order the lineages
    start), `branch` of its lineage, `age` (from the first time of its
    lineage), and `relative_age` (its age over its lineage's duration, or
    zero for a lineage of one time).

    Features are assigned in the order of their times (and labels): one
    without a parent starts a new lineage, whose branch is its number; one
    that persists its parent continues the parent's lineage and branch; one
    split from its parent continues the parent's lineage, with the parent's
    branch plus a letter (`A`, `B`, ... by the great-circle distance of the
    parent's children from it, nearest first, and of distances within a
    millimeter, westernmost, then southernmost, first); one merged from several
    parents joins their branches (in text order, with hyphens) and continues
    the lineage that started first (of ties, the lowest number); and one
    split from a parent and merged with others continues the lineage that
    started first, with the branch of the nearest split parent of that
    lineage (as near, the westernmost) plus its letter, joined with the
    branches of the other parents.

    A branch longer than `max_branch_length` characters (whose length
    doubles each time branches that split merge again) is named by its first
    30 characters and a number, `...[n]` (in the order of the long names),
    from which the names of its children are built.

    Args:
        features (geopandas.GeoDataFrame): The features, with the `time`,
            `lon`, and `lat` of each (and `label`, if any, to order features
            of the same time).
        links (pandas.DataFrame): The links between them (`parent`, `child`,
            and `type`), as `link_features` gives them.
        max_branch_length (int | None): The longest name of a branch (at
            least 50), or `None` for any.

    Returns:
        geopandas.GeoDataFrame: the features, with their lineages, branches,
            and ages
    """
    # pylint: disable=too-many-locals
    if max_branch_length is not None and max_branch_length < 50:
        raise ValueError(
            f"max_branch_length must be at least 50, not {max_branch_length}"
        )
    times = pd.to_datetime(features["time"], utc=True)
    if times.isna().any():
        raise ValueError("every feature needs a time")
    unknown = ~(
        links["parent"].isin(features.index) & links["child"].isin(features.index)
    )
    if unknown.any():
        raise ValueError(f"{int(unknown.sum())} links are between unknown features")
    label = (
        features["label"] if "label" in features else pd.Series(0, index=features.index)
    )
    order = (
        pd.DataFrame(
            {"time": times, "label": label, "position": np.arange(len(features))}
        )
        .sort_values(["time", "label", "position"], kind="stable")
        .index.tolist()
    )
    parents: dict = defaultdict(list)
    children: dict = defaultdict(list)
    for parent, child, kind in zip(links["parent"], links["child"], links["type"]):
        parents[child].append((parent, TransitionType(kind).value))
        children[parent].append(child)
    lineage, branch = _assign(
        order,
        dict(zip(features.index, times)),
        dict(zip(features.index, features["lon"].astype(float))),
        dict(zip(features.index, features["lat"].astype(float))),
        parents,
        children,
        max_branch_length,
    )
    result = features.copy()
    result["lineage"] = pd.Series(lineage).reindex(features.index).astype(int)
    result["branch"] = pd.Series(branch).reindex(features.index)
    start = times.groupby(result["lineage"]).transform("min")
    end = times.groupby(result["lineage"]).transform("max")
    result["age"] = times - start
    duration = (end - start).dt.total_seconds()
    result["relative_age"] = np.divide(
        result["age"].dt.total_seconds().to_numpy(),
        duration.to_numpy(),
        out=np.zeros(len(result)),
        where=duration.to_numpy() > 0,
    )
    return result


@dataclass(frozen=True)
class FeatureGraph:
    """
    The features of a nature run (nodes) and the links between them (edges),
    as of `link_features` and `assign_lineages`.
    """

    features: gpd.GeoDataFrame
    """The features, by index, with their lineages, branches, and ages."""
    links: pd.DataFrame
    """The links between features (`parent` and `child`, by index)."""

    @classmethod
    # pylint: disable-next=too-many-arguments,too-many-positional-arguments
    def track(
        cls,
        features: gpd.GeoDataFrame,
        labels: Any,
        criteria: TrackingCriteria | None = None,
        max_gap: timedelta | None = None,
        dimensions: Mapping[str, str] | None = None,
        max_branch_length: int | None = 1000,
        changes: (
            Sequence[str] | Mapping[str, Literal["relative", "difference"]] | None
        ) = ("area_m2",),
    ) -> "FeatureGraph":
        """
        Tracks features: links them (`link_features`) and assigns them to
        lineages (`assign_lineages`).

        Args:
            features (geopandas.GeoDataFrame): The features (see
                `link_features`).
            labels (xarray.DataArray): The labels of the cells.
            criteria (TrackingCriteria | None): The criteria of the links.
            max_gap (datetime.timedelta | None): The longest time between
                frames to link.
            dimensions (Mapping[str, str] | None): The names of the labels'
                dimensions.
            max_branch_length (int | None): The longest name of a branch.
            changes (Sequence[str] | Mapping[str, str] | None): The changes
                of the features' values of each link (see `link_features`).

        Returns:
            FeatureGraph: the graph
        """
        links = link_features(features, labels, criteria, max_gap, dimensions, changes)
        return cls(assign_lineages(features, links, max_branch_length), links)

    def lineage(self, lineage: int) -> "FeatureGraph":
        """
        Gets a lineage: its features and the links into them, with the
        parents of other lineages that merge into it.

        Args:
            lineage (int): The lineage.

        Returns:
            FeatureGraph: the lineage
        """
        members = self.features.index[self.features["lineage"] == lineage]
        links = self.links[self.links["child"].isin(members)]
        nodes = members.union(pd.Index(links["parent"]))
        return FeatureGraph(self.features.loc[self.features.index.isin(nodes)], links)

    def select(
        self,
        start: Any = None,
        end: Any = None,
        region: Any = None,
    ) -> "FeatureGraph":
        """
        Selects the features from a start to an end time (inclusive) whose
        centroids are in a region, and the links between them.

        Args:
            start (datetime.datetime | None): The first time, or `None`.
            end (datetime.datetime | None): The last time, or `None`.
            region (shapely.Geometry | tuple[float, float, float, float] | None):
                The region (longitudes and latitudes), as a geometry or bounds
                (west, south, east, north), or `None`.

        Returns:
            FeatureGraph: the selection
        """
        times = pd.to_datetime(self.features["time"], utc=True)
        keep = np.ones(len(self.features), dtype=bool)
        if start is not None:
            keep &= (times >= _utc(start)).to_numpy()
        if end is not None:
            keep &= (times <= _utc(end)).to_numpy()
        if region is not None:
            if isinstance(region, tuple):
                region = shapely.box(*region)
            keep &= shapely.covers(
                region,
                shapely.points(
                    self.features["lon"].to_numpy(), self.features["lat"].to_numpy()
                ),
            )
        features = self.features[keep]
        links = self.links[
            self.links["parent"].isin(features.index)
            & self.links["child"].isin(features.index)
        ]
        return FeatureGraph(features, links.reset_index(drop=True))

    def to_networkx(self) -> Any:
        """
        Gets the graph as a networkx directed graph: a node of each feature
        (by index, with its values, except its geometry) and an edge of each
        link (with its values). Requires networkx.

        Returns:
            networkx.DiGraph: the graph
        """
        # pylint: disable=import-outside-toplevel
        import networkx as nx

        graph = nx.DiGraph()
        values = pd.DataFrame(self.features.drop(columns="geometry", errors="ignore"))
        graph.add_nodes_from(zip(values.index, values.to_dict("records")))
        others = self.links.drop(columns=["parent", "child"]).to_dict("records")
        graph.add_edges_from(
            (p, c, d)
            for p, c, d in zip(self.links["parent"], self.links["child"], others)
        )
        return graph

    def to_parquet(self, path: str | os.PathLike) -> None:
        """
        Saves the graph in a folder: its features (GeoParquet,
        `features.parquet`) and links (`links.parquet`). Requires pyarrow.

        Args:
            path (str | os.PathLike): The folder.
        """
        os.makedirs(path, exist_ok=True)
        self.features.to_parquet(os.path.join(path, "features.parquet"))
        self.links.to_parquet(os.path.join(path, "links.parquet"))

    @classmethod
    def from_parquet(cls, path: str | os.PathLike) -> "FeatureGraph":
        """
        Reads a graph saved by `to_parquet`. Requires pyarrow.

        Args:
            path (str | os.PathLike): The folder.

        Returns:
            FeatureGraph: the graph
        """
        return cls(
            gpd.read_parquet(os.path.join(path, "features.parquet")),
            pd.read_parquet(os.path.join(path, "links.parquet")),
        )
