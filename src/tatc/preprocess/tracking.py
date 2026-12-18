"""
Methods to track the features of a nature run over time (such as the storms
that `tatc.preprocess.find_features` finds at each time): to link the
features of consecutive frames that overlap (`link_features`), or that are
near (`link_features_by_distance`), each link of a type of transition by the
links of its parent and child (a feature continues, splits, merges, or both;
`classify_links`, of links found any way), with the changes of the features'
values (such as their areas), and to flag features that may continue beyond
the record in time or space (`add_censoring`). Linked features form lineages
(see `tatc.preprocess.assign_lineages` and `tatc.preprocess.FeatureGraph`).
Requires xarray and scipy (`pip install tatc[osse]`).

The rules are those of the Graph Feature Tracking framework (GFT) of
Esmaeili and Grogan, which tracks storm clusters of a nature run as a
property graph.

@author: Negin Esmaeili <nesmaei2@asu.edu>
@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from datetime import datetime, timedelta
from enum import Enum
from typing import Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
from pydantic import BaseModel, ConfigDict, Field
from pyproj import Geod

from .. import constants
from .._core.geometry import unwrap_longitudes
from .._core.warnings import warn
from ..utils._grids import FieldGrid, unit_vectors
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


ChangeKind = Literal["relative", "difference"]
"""How a link's change of a feature's value is computed: `"relative"`, the
child's value less the parent's over the magnitude of the parent's (signed:
positive as the value grows; not a number where the parent's value is zero),
or `"difference"`, the child's value less the parent's (as for values that
may be zero or change sign, such as anomalies)."""


class TrackingCriteria(BaseModel):
    """
    The criteria of the links between the features of consecutive frames, by
    the overlap of their cells (weighted by area). A parent covers a child if
    the area they share is more than `overlap` of the area of one of them
    (`overlap_of`: the child's, by default). A parent that covers several
    children splits into each, and several parents that cover a child merge
    into it. A parent and child that cover only each other are linked
    (continued) if the child continues the parent, its parent of the
    greatest intersection over union (IoU), above `continuation_iou`
    (`continuation="iou"`, as GFT links them), or if they cover each other
    (`continuation="overlap"`, as splits and merges are linked, so that
    features that move more than a fraction of their size each frame
    continue). See `TransitionType`.

    The default overlap (of the child's area) is not symmetric in time: a
    small feature shed by a large one is split from it, but a small feature
    absorbed by a large one is not merged into it, as its share of the
    child's area is small. Overlaps of the smaller area link both, and of the
    larger area link neither.

    A value must exceed a criterion by more than `tolerance`, so that values
    tied with a criterion (as of one cell against two cells of the same area,
    an IoU of exactly one half) are not above it, however the last bit of
    their arithmetic rounds.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    continuation_iou: float = Field(
        0.5,
        gt=0,
        le=1,
        description="The intersection over union (IoU) of a child with its "
        + "parent above which the child continues the parent (GFT's "
        + "persistence).",
    )
    overlap: float = Field(
        0.07,
        gt=0,
        le=1,
        description="The fraction of an area (see `overlap_of`) that a parent "
        + "and child share above which the parent covers the child.",
    )
    overlap_of: Literal["child", "parent", "smaller", "larger"] = Field(
        "child",
        description="The area of which the shared area is a fraction: the "
        + "child's (as GFT), the parent's, or the smaller or larger of the two.",
    )
    continuation: Literal["iou", "overlap"] = Field(
        "iou",
        description="How a parent and child that cover only each other are "
        + "linked: if the child continues the parent (`continuation_iou`, as "
        + "GFT), or if the parent covers the child (`overlap`).",
    )
    tolerance: float = Field(
        1e-9,
        ge=0,
        description="The amount by which a value must exceed a criterion.",
    )


def _get_feature_times(features: pd.DataFrame) -> pd.Series:
    """Gets the time of each feature, in UTC (raising if any is missing)."""
    times = pd.to_datetime(features["time"], utc=True)
    if times.isna().any():
        raise ValueError("every feature needs a time")
    return times


def _get_order(features: pd.DataFrame) -> np.ndarray:
    """Gets the order of features of the same time (by position): by label,
    if any, or else by position."""
    if "label" in features:
        return features["label"].to_numpy()
    return np.arange(len(features))


def _prepare_labels(
    labels: Any, dimensions: Mapping[str, str] | None
) -> tuple[Any, FieldGrid, pd.DatetimeIndex]:
    """
    Gets the labels of cells with their time dimension first and then their
    grid's (a regular or curvilinear grid), the grid, and the times of their
    frames (in UTC).
    """
    dimensions = dict(dimensions or {})
    time_dim = _get_time_dimension(labels, dimensions.get("time"))
    grid = FieldGrid.from_field(
        labels, dimensions.get("lat"), dimensions.get("lon"), time_dim
    )
    if grid.kind == "unstructured":
        raise ValueError("labels need a regular or curvilinear grid, not unstructured")
    ordered = labels.transpose(time_dim, *grid.dims)
    times = pd.DatetimeIndex(pd.to_datetime(ordered[time_dim].to_numpy(), utc=True))
    return ordered, grid, times


def _get_frame_pairs(
    times: pd.DatetimeIndex,
    features: pd.DataFrame,
    max_gap: timedelta | None,
    warn_gaps: bool = True,
) -> list[tuple[int, int]]:
    """
    Gets the pairs of consecutive frames (positions, in the order of their
    times) to link: those at most `max_gap` apart, or without it, the
    features' median duration (from `start` to `end`), or else the median
    step between the frames' times. Warns of the gaps.
    """
    nanoseconds = times.as_unit("ns").asi8
    order = np.argsort(nanoseconds, kind="stable")
    steps = np.diff(nanoseconds[order])
    if max_gap is not None:
        limit = pd.Timedelta(max_gap)
    elif "start" in features and "end" in features and len(features):
        duration = (features["end"] - features["start"]).dt.total_seconds()
        limit = pd.Timedelta(np.median(duration), unit="s")
    else:
        distinct = steps[steps > 0]
        limit = pd.Timedelta(int(np.median(distinct)) if len(distinct) else 0)
    near = steps <= limit.value
    if warn_gaps and not near.all():
        gap = np.flatnonzero(~near)[0]
        warn(
            f"{int((~near).sum())} gaps longer than {limit} between frames are "
            + f"not linked, e.g. from {times[order[gap]]} to {times[order[gap + 1]]}"
        )
    return [(int(f), int(s)) for f, s in zip(order[:-1][near], order[1:][near])]


def _get_overlaps(
    parent: np.ndarray, child: np.ndarray, areas: np.ndarray
) -> pd.DataFrame:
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


def _fraction(part: pd.Series, whole: pd.Series) -> np.ndarray:
    """Gets fractions of wholes (zero of an empty whole)."""
    return np.where(whole > 0, part / whole.where(whole > 0, 1), 0)


def _select_links(pairs: pd.DataFrame, criteria: TrackingCriteria) -> pd.DataFrame:
    """
    Selects the links among the overlapping pairs of a parent and a child
    frame, with their IoU and overlaps (of the child's and of the parent's
    area). A pair is linked if the parent covers the child and it covers
    other children or other parents cover the child, or if they cover only
    each other and continue (see `TrackingCriteria`).
    """
    tolerance = criteria.tolerance
    union = pairs["parent_area"] + pairs["child_area"] - pairs["intersection"]
    pairs = pairs.assign(
        iou=_fraction(pairs["intersection"], union),
        child_overlap=_fraction(pairs["intersection"], pairs["child_area"]),
        parent_overlap=_fraction(pairs["intersection"], pairs["parent_area"]),
    )
    fraction = {
        "child": pairs["child_overlap"],
        "parent": pairs["parent_overlap"],
        "smaller": np.maximum(pairs["child_overlap"], pairs["parent_overlap"]),
        "larger": np.minimum(pairs["child_overlap"], pairs["parent_overlap"]),
    }[criteria.overlap_of]
    covers = np.asarray(fraction) > criteria.overlap + tolerance
    if criteria.continuation == "overlap":
        return pairs[covers]
    covering = pairs[covers]
    several = _get_types(covering["parent_label"], covering["child_label"]) != (
        TransitionType.CONTINUED.value
    )
    linked = np.zeros(len(pairs), dtype=bool)
    linked[np.flatnonzero(covers)[several]] = True
    # each child's parent of the greatest IoU (the first of ties)
    best = (
        pairs.sort_values(
            ["child_label", "iou", "parent_label"], ascending=[True, False, True]
        )
        .groupby("child_label", sort=False)
        .head(1)
        .index
    )
    # continues it if the parent covers it (as it does with an IoU above one
    # half, of an overlap criterion of at most one half)
    rows = best.to_numpy()
    linked[rows] |= covers[rows] & (
        pairs.loc[best, "iou"].to_numpy() > criteria.continuation_iou + tolerance
    )
    return pairs[linked]


def _get_types(parent: Any, child: Any) -> np.ndarray:
    """
    Gets the type of transition of each link (by its parent and child, in
    sequences of the same length) from the links of its parent and child:
    split if its parent has several children, merged if its child has
    several parents, split-merged if both, and continued if neither.
    """
    parent, child = pd.Series(np.asarray(parent)), pd.Series(np.asarray(child))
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


def classify_links(links: pd.DataFrame) -> pd.DataFrame:
    """
    Gives links between features, however they were found (such as by
    `link_features`, `link_features_by_distance`, or another tracker), the
    `type` of each by the links of its parent and child (see
    `TransitionType`): split if its parent has several children, merged if
    its child has several parents, split-merged if both, and continued if
    neither. The links are of consecutive frames, so that a parent's links
    are all to the features of one frame.

    Args:
        links (pandas.DataFrame): The links, with the `parent` and `child`
            of each.

    Returns:
        pandas.DataFrame: the links, with their types

    Raises:
        ValueError: if a parent and child are linked more than once.
    """
    _check_duplicates(links)
    return links.assign(type=_get_types(links["parent"], links["child"]))


def _check_duplicates(links: pd.DataFrame) -> None:
    """Raises a `ValueError` if a parent and child are linked more than once
    (which would count as several links of each)."""
    duplicated = links.duplicated(["parent", "child"])
    if duplicated.any():
        raise ValueError(
            f"{int(duplicated.sum())} links repeat a link of the same parent and child"
        )


def _get_changes(
    features: pd.DataFrame,
    changes: Sequence[str] | Mapping[str, ChangeKind] | None,
) -> dict[str, ChangeKind]:
    """Gets the kind of each change of the links, by the column changed."""
    if changes is None:
        return {}
    if isinstance(changes, str):
        changes = [changes]
    if not isinstance(changes, Mapping):
        changes = {column: "relative" for column in changes}
    kinds: dict[str, ChangeKind] = {}
    for column, kind in changes.items():
        if kind not in ("relative", "difference"):
            raise ValueError(
                f"the change of {column!r} must be 'relative' or 'difference', "
                + f"not {kind!r}"
            )
        kinds[str(column)] = kind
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
    return kinds


def _compute_change(parent: np.ndarray, child: np.ndarray, kind: ChangeKind) -> Any:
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


def _finish_links(
    features: pd.DataFrame,
    parent: np.ndarray,
    child: np.ndarray,
    values: Mapping[str, np.ndarray],
    changes: Mapping[str, ChangeKind],
) -> pd.DataFrame:
    """
    Gets the links of features (by position, none or more) with their
    indices, times, types, values, speeds, and changes, sorted by the
    parents' and children's times and order.
    """
    parent, child = np.asarray(parent, dtype=int), np.asarray(child, dtype=int)
    parents, children = features.iloc[parent], features.iloc[child]
    # as lists: pyproj converts arrays of one value to scalars (deprecated in numpy)
    _, _, distance = Geod(ellps="WGS84").inv(
        parents["lon"].astype(float).tolist(),
        parents["lat"].astype(float).tolist(),
        children["lon"].astype(float).tolist(),
        children["lat"].astype(float).tolist(),
    )
    distance = np.asarray(distance, dtype=float)
    parent_time = pd.DatetimeIndex(_get_feature_times(parents))
    child_time = pd.DatetimeIndex(_get_feature_times(children))
    seconds = (child_time - parent_time).total_seconds().to_numpy()
    order = _get_order(features)
    result = pd.DataFrame(
        {
            "parent": features.index[parent],
            "child": features.index[child],
            "parent_time": parent_time,
            "child_time": child_time,
            "type": _get_types(parent, child),
            **{name: np.asarray(value, dtype=float) for name, value in values.items()},
            "speed_m_s": np.divide(
                distance, seconds, out=np.zeros(len(parent)), where=seconds > 0
            ),
            **{
                f"{column}_change": _compute_change(
                    parents[column].to_numpy(), children[column].to_numpy(), kind
                )
                for column, kind in changes.items()
            },
            "_parent_order": order[parent],
            "_child_order": order[child],
        }
    )
    result = result.sort_values(
        ["parent_time", "_parent_order", "child_time", "_child_order"], kind="stable"
    )
    return result.drop(columns=["_parent_order", "_child_order"]).reset_index(drop=True)


_OVERLAP_VALUES = ("iou", "child_overlap", "parent_overlap")
"""The values of the links of overlapping features."""


def link_features(
    features: gpd.GeoDataFrame,
    labels: Any,
    criteria: TrackingCriteria | None = None,
    *,
    max_gap: timedelta | None = None,
    dimensions: Mapping[str, str] | None = None,
    changes: Sequence[str] | Mapping[str, ChangeKind] | None = ("area_m2",),
) -> pd.DataFrame:
    """
    Links the features of consecutive frames (such as of
    `tatc.preprocess.find_features`) that overlap, by the areas of the cells
    they share (see `TrackingCriteria`), each link of a type of transition
    by the links of its parent and child (see `TransitionType`): a child
    continues its only parent (`"continued"`), a parent splits into several
    children (`"split"`), several parents merge into a child (`"merged"`),
    or a split child also merges (`"split_merged"`). Features that do not
    overlap, such as points, or that move more than their size each frame,
    may be linked by `link_features_by_distance` instead.

    How features change from parent to child is not a type, but the
    `changes` of each link: of their areas, by default, or of any other
    values of the features (such as `max_precip` or `integral_precip` of
    `find_features`), each relative or a difference (see `ChangeKind`). For
    example, the links that GFT calls varied in size are continued links
    whose absolute `area_m2_change` is above 0.2.

    Cells are weighted by their areas (as `find_features` weighs them, with
    the labels' coordinates, such as a `cell_area` coordinate). Frames more
    than `max_gap` apart are not linked (with a warning).

    Gives each link's `parent` and `child` (the index of the features),
    `parent_time` and `child_time`, `type` of transition, intersection over
    union (`iou`), `child_overlap` (the fraction of the child's area that
    the parent covers, GFT's overlap), `parent_overlap` (the fraction of the
    parent's area that the child covers), `speed_m_s` (the WGS 84 geodesic
    distance between their centroids, over the time between them, a motion
    only of continued links), and the change of each value
    (`{column}_change`, such as `area_m2_change`), sorted by the parents'
    and children's times and labels.

    Args:
        features (geopandas.GeoDataFrame): The features, with the `label`,
            `time`, `start`, `end`, `lon`, and `lat` of each (as
            `find_features` gives them), matched to the labels by their times
            and labels.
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
        changes (Sequence[str] | Mapping[str, ChangeKind] | None): The
            columns of the features whose relative changes to give, or a
            mapping of each column to its kind of change (`"relative"` or
            `"difference"`), or `None` for none.

    Returns:
        pandas.DataFrame: the links
    """
    # pylint: disable=too-many-arguments,too-many-locals
    criteria = criteria or TrackingCriteria()
    kinds = _get_changes(features, changes)
    ordered, grid, times = _prepare_labels(labels, dimensions)
    areas = grid.cell_areas(labels)
    selected = []
    for first, second in _get_frame_pairs(times, features, max_gap):
        pairs = _get_overlaps(
            np.asarray(ordered[first].to_numpy(), dtype=np.int64).ravel(),
            np.asarray(ordered[second].to_numpy(), dtype=np.int64).ravel(),
            areas,
        )
        if len(pairs):
            selected.append(
                _select_links(pairs, criteria).assign(
                    parent_frame=first, child_frame=second
                )
            )
    links = pd.concat(selected, ignore_index=True) if selected else pd.DataFrame()
    if links.empty:
        empty = np.array([], dtype=int)
        return _finish_links(
            features, empty, empty, dict.fromkeys(_OVERLAP_VALUES, empty), kinds
        )
    # the features of each link (by position), by their times and labels (not
    # their frames, which are positions in the labels they were found with)
    nanoseconds = times.as_unit("ns").asi8
    feature_times = pd.DatetimeIndex(_get_feature_times(features)).as_unit("ns")
    position = pd.Series(
        np.arange(len(features)),
        index=pd.MultiIndex.from_arrays(
            [feature_times.asi8, features["label"].to_numpy()]
        ),
    )
    parent = position.reindex(
        pd.MultiIndex.from_arrays(
            [nanoseconds[links["parent_frame"].to_numpy()], links["parent_label"]]
        )
    )
    child = position.reindex(
        pd.MultiIndex.from_arrays(
            [nanoseconds[links["child_frame"].to_numpy()], links["child_label"]]
        )
    )
    known = parent.notna().to_numpy() & child.notna().to_numpy()
    if not known.all():
        raise ValueError(
            f"{int((~known).sum())} links are between labels that are not features "
            + "(the labels and features must come from the same find_features)"
        )
    return _finish_links(
        features,
        parent.to_numpy(dtype=int),
        child.to_numpy(dtype=int),
        {value: links[value].to_numpy() for value in _OVERLAP_VALUES},
        kinds,
    )


def _match_greedy(candidates: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """Matches parents and children one to one, the nearest pairs first."""
    used_parents, used_children, parent, child = set(), set(), [], []
    for p, c in zip(candidates["parent"], candidates["child"]):
        if p not in used_parents and c not in used_children:
            used_parents.add(p)
            used_children.add(c)
            parent.append(p)
            child.append(c)
    return np.asarray(parent, dtype=int), np.asarray(child, dtype=int)


def _assign_group(
    row: np.ndarray, column: np.ndarray, distance: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """
    Assigns rows to columns among the pairs given (with their distances), as
    many as can be, of the least total distance: pairs that are not given
    cost more than all pairs given together.
    """
    # pylint: disable=import-outside-toplevel
    from scipy.optimize import linear_sum_assignment

    rows, group_row = np.unique(row, return_inverse=True)
    columns, group_column = np.unique(column, return_inverse=True)
    cost = np.full((len(rows), len(columns)), distance.sum() + 1.0)
    allowed = np.zeros(cost.shape, dtype=bool)
    cost[group_row, group_column] = distance
    allowed[group_row, group_column] = True
    assigned_row, assigned_column = linear_sum_assignment(cost)
    keep = allowed[assigned_row, assigned_column]
    return rows[assigned_row[keep]], columns[assigned_column[keep]]


def _match_optimal(candidates: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """
    Matches parents and children one to one, as many as can be, and of those
    matchings, the one of the least total distance: an assignment (Hungarian
    method) of each connected group of candidate pairs, in which pairs that
    are not candidates cost more than all candidates together.
    """
    # pylint: disable=import-outside-toplevel
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    parents, row = np.unique(candidates["parent"].to_numpy(), return_inverse=True)
    children, column = np.unique(candidates["child"].to_numpy(), return_inverse=True)
    size = len(parents) + len(children)
    _, component = connected_components(
        coo_matrix(
            (np.ones(len(row)), (row, len(parents) + column)), shape=(size, size)
        ),
        directed=False,
    )
    distance = candidates["distance"].to_numpy()
    groups = pd.Series(np.arange(len(row))).groupby(component[row]).indices
    matched = [_assign_group(row[g], column[g], distance[g]) for g in groups.values()]
    return (
        np.concatenate([parents[rows] for rows, _ in matched]),
        np.concatenate([children[columns] for _, columns in matched]),
    )


def _match(candidates: pd.DataFrame, matching: str) -> tuple[np.ndarray, np.ndarray]:
    """
    Matches parents and children (positions) among candidate pairs, by their
    distances (nearest first, then by the order of the parents and
    children): one to one (`"greedy"` or `"optimal"`), or each child to its
    nearest parent and each parent to its nearest child (`"nearest"`).
    """
    ranked = candidates.sort_values(
        ["distance", "parent_order", "child_order"], kind="stable"
    )
    if matching == "nearest":
        nearest = pd.concat(
            [ranked.drop_duplicates("child"), ranked.drop_duplicates("parent")]
        ).drop_duplicates(["parent", "child"])
        return nearest["parent"].to_numpy(), nearest["child"].to_numpy()
    if matching == "optimal":
        return _match_optimal(ranked)
    return _match_greedy(ranked)


def _rotate(vectors: np.ndarray, axes: np.ndarray, angles: np.ndarray) -> np.ndarray:
    """Rotates unit vectors about unit axes by angles (radians, Rodrigues)."""
    cos, sin = np.cos(angles)[:, None], np.sin(angles)[:, None]
    along = np.sum(axes * vectors, axis=1, keepdims=True)
    return vectors * cos + np.cross(axes, vectors) * sin + axes * along * (1 - cos)


def _get_motions(
    vectors: np.ndarray, parent: np.ndarray, child: np.ndarray, seconds: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the motions of the children (by position) that continue their
    parents: the children, the axes of their rotations about the center of
    the Earth from their parents, and their angular speeds (radians per
    second).
    """
    continued = _get_types(parent, child) == TransitionType.CONTINUED.value
    parent, child = parent[continued], child[continued]
    cross = np.cross(vectors[parent], vectors[child])
    norm = np.linalg.norm(cross, axis=1)
    angle = np.arctan2(norm, np.sum(vectors[parent] * vectors[child], axis=1))
    axes = np.divide(
        cross, norm[:, None], out=np.zeros_like(cross), where=norm[:, None] > 0
    )
    return child, axes, angle / seconds if seconds > 0 else np.zeros(len(child))


def link_features_by_distance(
    features: pd.DataFrame,
    max_speed: float,
    *,
    max_gap: timedelta | None = None,
    matching: Literal["greedy", "optimal", "nearest"] = "greedy",
    predict: bool = False,
    changes: Sequence[str] | Mapping[str, ChangeKind] | None = None,
) -> pd.DataFrame:
    """
    Links the features of consecutive frames by the distances between their
    centroids, for features that do not overlap from frame to frame (such as
    the centers of cyclones or eddies, or features that move more than their
    size each frame): a parent and child are linked if the child is within
    `max_speed` of the parent (the great-circle distance on the mean sphere
    over the time between them). Each link is of a type of transition by the
    links of its parent and child (see `TransitionType`), with the changes of
    the features' values (see `link_features`).

    Features are matched one to one (so that they only continue) greedily
    (`matching="greedy"`: the nearest pairs first, as long as neither
    feature is matched) or optimally (`"optimal"`: as many pairs as can be,
    and of those matchings, the one of the least total distance, by the
    Hungarian method), or else each child to its nearest parent and each
    parent to its nearest child (`"nearest"`, so that features also split
    and merge). Greedy and optimal matchings differ where features are
    dense: a near pair matched greedily may leave its features' other
    neighbors unmatched, ending one track and starting another, which the
    optimal matching continues (with a feature's second nearest neighbor,
    perhaps).

    With `predict=True`, a parent that continued its own parent is searched
    from where it would be if it kept moving as it did (along a great
    circle, at the same angular speed), and others from where they are: so
    that `max_speed` bounds the change of a feature's motion from frame to
    frame, rather than its motion, and features moving steadily faster than
    `max_speed`, or past each other, are followed.

    Frames (the features' distinct times) more than `max_gap` apart are not
    linked (with a warning). Gives each link's `parent` and `child` (the
    index of the features), `parent_time` and `child_time`, `type` of
    transition, `speed_m_s` (the WGS 84 geodesic distance between their
    centroids, over the time between them, which may exceed `max_speed` of
    the mean sphere by up to about half a percent), and the change of each
    value (`{column}_change`), sorted by the parents' and children's times
    and labels. Features without centroids are not linked.

    Args:
        features (pandas.DataFrame): The features, with the `time`, `lon`,
            and `lat` of each (and `label`, if any, to order features of the
            same time).
        max_speed (float): The greatest speed (meters per second) from a
            parent (or its predicted place) to a child.
        max_gap (datetime.timedelta | None): The longest time between
            consecutive frames to link, or `None` for the features'
            durations (from `start` to `end`), or without them, the median
            step between their times.
        matching (str): How features are matched: `"greedy"` or `"optimal"`
            (one to one), or `"nearest"`.
        predict (bool): `True` to search for the children of parents that
            continued from where their motion predicts.
        changes (Sequence[str] | Mapping[str, ChangeKind] | None): The
            changes of the features' values of each link (see
            `link_features`), or `None` for none.

    Returns:
        pandas.DataFrame: the links
    """
    # pylint: disable=import-outside-toplevel,too-many-arguments,too-many-locals
    from scipy.spatial import cKDTree

    if not max_speed > 0:
        raise ValueError(f"max_speed must be positive, not {max_speed}")
    if matching not in ("greedy", "optimal", "nearest"):
        raise ValueError(
            f"matching must be 'greedy', 'optimal', or 'nearest', not {matching!r}"
        )
    kinds = _get_changes(features, changes)
    times = _get_feature_times(features).reset_index(drop=True)
    frame_times = pd.DatetimeIndex(times.unique()).sort_values()
    lon = features["lon"].to_numpy(dtype=float)
    lat = features["lat"].to_numpy(dtype=float)
    placed = np.isfinite(lon) & np.isfinite(lat)
    vectors = unit_vectors(np.where(placed, lon, 0), np.where(placed, lat, 0))
    order = _get_order(features)
    frames = times[placed].groupby(times[placed]).indices
    frames = {key: np.flatnonzero(placed)[value] for key, value in frames.items()}
    # the motion of each feature (by position) that continued: none, by default
    axes, rates = np.zeros((len(features), 3)), np.zeros(len(features))
    parents, children = [np.array([], dtype=int)], [np.array([], dtype=int)]
    for first, second in _get_frame_pairs(frame_times, features, max_gap):
        p = frames.get(frame_times[first], np.array([], dtype=int))
        c = frames.get(frame_times[second], np.array([], dtype=int))
        if len(p) == 0 or len(c) == 0:
            continue
        seconds = (frame_times[second] - frame_times[first]).total_seconds()
        origins = _rotate(vectors[p], axes[p], rates[p] * seconds)
        angle = max_speed * seconds / constants.EARTH_MEAN_RADIUS
        chord = 2 * np.sin(min(angle, np.pi) / 2) * (1 + 1e-12)
        pairs = cKDTree(origins).sparse_distance_matrix(
            cKDTree(vectors[c]), chord, output_type="ndarray"
        )
        distance = 2 * np.arcsin(np.clip(pairs["v"] / 2, 0, 1))
        within = distance <= angle
        if not within.any():
            continue
        candidates = pd.DataFrame(
            {
                "parent": p[pairs["i"][within]],
                "child": c[pairs["j"][within]],
                "distance": distance[within],
            }
        )
        candidates["parent_order"] = order[candidates["parent"]]
        candidates["child_order"] = order[candidates["child"]]
        parent, child = _match(candidates, matching)
        parents.append(parent)
        children.append(child)
        if predict:
            moved, axis, rate = _get_motions(vectors, parent, child, seconds)
            axes[moved], rates[moved] = axis, rate
    return _finish_links(
        features, np.concatenate(parents), np.concatenate(children), {}, kinds
    )


def _get_boundary_lines(grid: FieldGrid) -> tuple[list[int], list[int]]:
    """
    Gets the rows and columns of a grid at the boundary of its domain: its
    outer rows and columns, except the columns of a regular grid that goes
    around the globe in longitude (or else its westernmost and easternmost
    columns, across the antimeridian) and the rows at the poles.
    """
    rows, columns = grid.shape
    if grid.kind != "regular":
        return sorted({0, rows - 1}), sorted({0, columns - 1})
    latitude = np.asarray(grid.latitude, dtype=float)
    lat_step = np.median(np.abs(np.diff(np.sort(latitude)))) if rows > 1 else 0
    edge_rows = [
        row
        for row in sorted({int(np.argmin(latitude)), int(np.argmax(latitude))})
        if abs(latitude[row]) + lat_step / 2 < 90 - 1e-6
    ]
    if grid.goes_around:
        return edge_rows, []
    longitude = unwrap_longitudes(grid.longitude)
    return edge_rows, sorted({int(np.argmin(longitude)), int(np.argmax(longitude))})


_CENSORING = ("no_previous_frame", "no_next_frame", "on_boundary")
"""The columns of the censoring of features (see `add_censoring`)."""


def add_censoring(
    features: gpd.GeoDataFrame,
    labels: Any = None,
    *,
    max_gap: timedelta | None = None,
    dimensions: Mapping[str, str] | None = None,
    frame_times: Sequence[datetime] | None = None,
) -> gpd.GeoDataFrame:
    """
    Adds to features whether they may continue beyond what the record shows,
    so that lineages that start or end with them are censored (see
    `assign_lineages`): `no_previous_frame` (the record has no frame within
    `max_gap` before the feature's time, as at its start or after a gap),
    `no_next_frame` (no frame within `max_gap` after it), and, with the
    labels of its cells, `on_boundary` (it has cells at the boundary of a
    regional domain: the outer rows and columns of its grid, except the
    columns of a regular grid that goes around the globe in longitude, and
    rows at the poles).

    The frames of the record are the times of the labels, or of
    `frame_times`, or else of the features, so that without the labels or
    frame times, a frame without features is a gap.

    Args:
        features (geopandas.GeoDataFrame): The features, with the `time` of
            each (and the `label` of each, with labels).
        labels (xarray.DataArray | None): The label of each cell at each time
            (as `find_features` returns with `return_labels=True`), whose
            times are the frames of the record, or `None` (without
            `on_boundary`).
        max_gap (datetime.timedelta | None): The longest time between
            consecutive frames that are linked, or `None` for the features'
            durations (as `link_features`), or without them, the median step
            between the frames' times.
        dimensions (Mapping[str, str] | None): The names of the labels'
            `time` dimension and of its latitudes (`lat`) and longitudes
            (`lon`), if not the defaults.
        frame_times (Sequence[datetime.datetime] | None): The times of the
            frames of the record, with or without features (without labels),
            or `None` for the features' times.

    Returns:
        geopandas.GeoDataFrame: the features, with their censoring
    """
    times = pd.DatetimeIndex(_get_feature_times(features))
    touching = None
    if labels is not None and frame_times is not None:
        raise ValueError("give the labels or the frame times, not both")
    if labels is None:
        frames = times
        if frame_times is not None:
            frames = frames.union(
                pd.DatetimeIndex(pd.to_datetime(list(frame_times), utc=True))
            )
        frames = frames.unique().sort_values()
    else:
        ordered, grid, frames = _prepare_labels(labels, dimensions)
        # the labels of each frame (by time) with cells on the boundary, read
        # from its rows and columns alone
        strips = [
            np.asarray(ordered.isel({dim: lines}).to_numpy()).reshape(len(frames), -1)
            for dim, lines in zip(grid.dims, _get_boundary_lines(grid))
            if lines
        ]
        edge = np.concatenate([np.zeros((len(frames), 0), dtype=int), *strips], axis=1)
        frame, cell = np.nonzero(edge > 0)
        touching = pd.MultiIndex.from_arrays(
            [frames[frame], edge[frame, cell].astype(int)]
        ).unique()
    pairs = _get_frame_pairs(frames, features, max_gap, warn_gaps=False)
    result = features.copy()
    result["no_previous_frame"] = ~times.isin(frames[[s for _, s in pairs]])
    result["no_next_frame"] = ~times.isin(frames[[f for f, _ in pairs]])
    if touching is not None:
        result["on_boundary"] = pd.MultiIndex.from_arrays(
            [times, features["label"].astype(int)]
        ).isin(touching)
    return result
