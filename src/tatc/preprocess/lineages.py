"""
Methods to group linked features (see `tatc.preprocess.link_features`) into
lineages, with each feature's branch of its lineage, its age, and whether its
lineage is censored (`assign_lineages`). Features and their links form a
graph (`FeatureGraph`), whose lineages the features' observations (see
`tatc.analysis.collect_feature_observations`) sample (see
`tatc.analysis.summarize_lineage_observations`). Requires xarray and scipy,
`FeatureGraph.to_networkx` requires networkx, and `FeatureGraph.to_parquet` and
`FeatureGraph.from_parquet` require pyarrow (`pip install "tatc[osse]"`).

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
from datetime import datetime, timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from ..utils._grids import great_circle_distances
from .._core.time import check_aware, to_utc_timestamp
from .tracking import (
    _CENSORING,
    ChangeKind,
    TrackingCriteria,
    TransitionType,
    _check_duplicates,
    _get_feature_times,
    _get_order,
    add_censoring,
    classify_links,
    link_features,
)

_SPLITS = (TransitionType.SPLIT, TransitionType.SPLIT_MERGED)
"""The types of the links of a parent that splits."""

_SHORT_BRANCH_KEEP = 30
"""The characters kept at the start of a shortened branch name."""

_DISTANCE_TOLERANCE = 1e-3
"""Distances (meters) this close are tied: features at the same distance (as
of children mirrored about their parent) are ordered by longitude and
latitude, however the last bit of their distances rounds."""


# pylint: disable-next=too-many-locals
def _name_lineages(
    order: list,
    places: dict,
    parents: dict,
    children: dict,
    max_branch_length: int | None,
) -> tuple[dict, dict]:
    """
    Assigns the lineage (a number) and branch of each feature, in the order
    given (by time), from its parents (each with whether it splits) and
    their children. Lineages are numbered in the order they start, so that
    of several, the one that started first (of ties, the lowest number) is
    the lowest. See `assign_lineages`.
    """
    lineage: dict = {}
    branch: dict = {}
    shortened: dict = {}
    letters: dict = {}

    def fit(name: str) -> str:
        if max_branch_length is None or len(name) <= max_branch_length:
            return name
        if name not in shortened:
            shortened[name] = f"{name[:_SHORT_BRANCH_KEEP]}...[{len(shortened) + 1}]"
        return shortened[name]

    def nearest_first(origin, others: list) -> list:
        # by distance from the origin (ties within the tolerance by longitude,
        # then latitude; unknown distances last)
        lon, lat = np.array([places[k] for k in others], dtype=float).reshape(-1, 2).T
        distance = great_circle_distances(*places[origin], lon, lat)
        distance = np.where(np.isnan(distance), np.inf, distance)
        tie, first, keys = 0, None, {}
        for i in np.argsort(distance, kind="stable"):
            if first is None or distance[i] - first > _DISTANCE_TOLERANCE:
                tie, first = tie + 1, distance[i]
            keys[i] = (tie, lon[i], lat[i])
        return [others[i] for i in sorted(keys, key=keys.get)]

    def letter(parent, child) -> str:
        # the child's letter, by its distance from the parent
        if parent not in letters:
            kids = nearest_first(parent, children[parent])
            letters[parent] = {kid: i for i, kid in reversed(list(enumerate(kids)))}
        i = letters[parent][child]
        return chr(65 + i) if i < 26 else f"_{i + 1}"

    count = 0
    for node in order:
        known = sorted(
            ((p, splits) for p, splits in parents.get(node, []) if p in branch),
            key=lambda pair: str(pair[0]),
        )
        if not known:
            count += 1
            lineage[node], branch[node] = count, str(count)
            continue
        lineage[node] = min(lineage[p] for p, _ in known)
        split = [p for p, splits in known if splits]
        if not split:
            branch[node] = fit("-".join(sorted({branch[p] for p, _ in known})))
            continue
        # the nearest split parent of the lineage (or of any), with its letter
        candidates = [p for p in split if lineage[p] == lineage[node]] or split
        best = nearest_first(node, candidates)[0]
        others = sorted({branch[p] for p, _ in known if p != best})
        branch[node] = fit("-".join([branch[best] + letter(best, node)] + others))
    return lineage, branch


def _get_flag(features: pd.DataFrame, column: str) -> pd.Series:
    """Gets a flag of features: their column, or `False` without it."""
    if column in features:
        return features[column].astype(bool)
    return pd.Series(False, index=features.index)


def assign_lineages(
    features: gpd.GeoDataFrame,
    links: pd.DataFrame,
    *,
    max_branch_length: int | None = 1000,
) -> gpd.GeoDataFrame:
    """
    Assigns linked features (such as by `link_features`) to lineages: each
    feature's `lineage` (a number, from 1, in the order the lineages
    start), `branch` of its lineage, `age` (from the first time of its
    lineage), and `relative_age` (its age over its lineage's duration, or
    zero for a lineage of one time). Links without types are classified by
    `classify_links`.

    With the censoring of features (`no_previous_frame`, `no_next_frame`,
    or `on_boundary`, as `add_censoring` gives them), each feature also has
    whether its lineage's start (`censored_start`: its first feature has no
    previous frame or is on the boundary, so that it may have started
    before, or outside, the record) or end (`censored_end`: a feature of its
    last time has no next frame or is on the boundary) is censored, and so
    its ages and duration.

    Features are assigned in the order of their times (and labels): one
    without a parent starts a new lineage, whose branch is its number; one
    that continues its parent keeps the parent's lineage and branch; one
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
            and `type`, if any), as `link_features` gives them.
        max_branch_length (int | None): The longest name of a branch (at
            least 50), or `None` for any.

    Returns:
        geopandas.GeoDataFrame: the features, with their lineages, branches,
            and ages (and their censoring)

    Raises:
        ValueError: if a link is of an unknown feature, repeats another, or
            is not from a feature to a later one.
    """
    # pylint: disable=too-many-locals
    if max_branch_length is not None and max_branch_length < 50:
        raise ValueError(
            f"max_branch_length must be at least 50, not {max_branch_length}"
        )
    times = _get_feature_times(features)
    unknown = ~(
        links["parent"].isin(features.index) & links["child"].isin(features.index)
    )
    if unknown.any():
        raise ValueError(f"{int(unknown.sum())} links are between unknown features")
    _check_duplicates(links)
    backward = (
        times.loc[links["parent"]].to_numpy() >= times.loc[links["child"]].to_numpy()
    )
    if backward.any():
        raise ValueError(
            f"{int(backward.sum())} links are not from a feature to a later one "
            + "(each parent must be earlier than its child)"
        )
    if "type" not in links:
        links = classify_links(links)
    # by time, then label (or position)
    order = features.index[
        pd.DataFrame({"time": times.array, "order": _get_order(features)})
        .sort_values(["time", "order"], kind="stable")
        .index
    ].tolist()
    parents: dict = defaultdict(list)
    children: dict = defaultdict(list)
    for parent, child, kind in zip(links["parent"], links["child"], links["type"]):
        parents[child].append((parent, TransitionType(kind) in _SPLITS))
        children[parent].append(child)
    places = zip(features["lon"].astype(float), features["lat"].astype(float))
    lineage, branch = _name_lineages(
        order, dict(zip(features.index, places)), parents, children, max_branch_length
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
    if any(column in features for column in _CENSORING):
        on_boundary = _get_flag(features, "on_boundary")
        for column, flag, at in (
            ("censored_start", "no_previous_frame", times == start),
            ("censored_end", "no_next_frame", times == end),
        ):
            censored = (on_boundary | _get_flag(features, flag)) & at
            result[column] = (
                censored.groupby(result["lineage"]).transform("any").astype(bool)
            )
    return result


def _to_aware_timestamp(name: str, time: Any) -> pd.Timestamp:
    """Gets a time as a timestamp in UTC, raising a `ValueError` for a time
    without a time zone (`name` names it)."""
    stamp = pd.Timestamp(time)
    check_aware(name, stamp)
    return to_utc_timestamp(stamp)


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
    # pylint: disable-next=too-many-arguments
    def track(
        cls,
        features: gpd.GeoDataFrame,
        labels: Any,
        criteria: TrackingCriteria | None = None,
        *,
        max_gap: timedelta | None = None,
        dimensions: Mapping[str, str] | None = None,
        max_branch_length: int | None = 1000,
        changes: Sequence[str] | Mapping[str, ChangeKind] | None = ("area_m2",),
    ) -> "FeatureGraph":
        """
        Tracks features by their overlaps: links them (`link_features`) and
        gets their graph (`from_links`).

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
            changes (Sequence[str] | Mapping[str, ChangeKind] | None): The
                changes of the features' values of each link (see
                `link_features`).

        Returns:
            FeatureGraph: the graph
        """
        links = link_features(
            features,
            labels,
            criteria,
            max_gap=max_gap,
            dimensions=dimensions,
            changes=changes,
        )
        return cls.from_links(
            features,
            links,
            labels,
            max_gap=max_gap,
            dimensions=dimensions,
            max_branch_length=max_branch_length,
        )

    @classmethod
    # pylint: disable-next=too-many-arguments
    def from_links(
        cls,
        features: gpd.GeoDataFrame,
        links: pd.DataFrame,
        labels: Any = None,
        *,
        max_gap: timedelta | None = None,
        dimensions: Mapping[str, str] | None = None,
        max_branch_length: int | None = 1000,
        frame_times: Sequence[datetime] | None = None,
    ) -> "FeatureGraph":
        """
        Gets the graph of features and their links, however they were found
        (such as by `link_features`, `link_features_by_distance`, or another
        tracker): classifies links without types (`classify_links`), adds
        the features' censoring (`add_censoring`, on the boundary only with
        the labels of their cells), and assigns them to lineages
        (`assign_lineages`). Without the labels, give the times of the
        frames of the record (`frame_times`), or else a frame without
        features is a gap at which lineages are censored.

        Args:
            features (geopandas.GeoDataFrame): The features (see
                `assign_lineages`).
            links (pandas.DataFrame): The links between them.
            labels (xarray.DataArray | None): The labels of the cells, or
                `None`.
            max_gap (datetime.timedelta | None): The longest time between
                frames that are linked (see `add_censoring`).
            dimensions (Mapping[str, str] | None): The names of the labels'
                dimensions.
            max_branch_length (int | None): The longest name of a branch.
            frame_times (Sequence[datetime.datetime] | None): The times of
                the frames of the record, without labels (see
                `add_censoring`).

        Returns:
            FeatureGraph: the graph
        """
        if "type" not in links:
            links = classify_links(links)
        features = add_censoring(
            features,
            labels,
            max_gap=max_gap,
            dimensions=dimensions,
            frame_times=frame_times,
        )
        return cls(
            assign_lineages(features, links, max_branch_length=max_branch_length),
            links,
        )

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
            start (datetime.datetime | str | None): The first time
                (timezone-aware), or `None`.
            end (datetime.datetime | str | None): The last time
                (timezone-aware), or `None`.
            region (shapely.Geometry | tuple[float, float, float, float] | None):
                The region (longitudes and latitudes), as a geometry or bounds
                (west, south, east, north, from the west eastward, across the
                antimeridian if west is greater than east), or `None`.

        Returns:
            FeatureGraph: the selection

        Raises:
            ValueError: if the start or end has no time zone.
        """
        times = pd.to_datetime(self.features["time"], utc=True)
        keep = np.ones(len(self.features), dtype=bool)
        if start is not None:
            keep &= (times >= _to_aware_timestamp("start", start)).to_numpy()
        if end is not None:
            keep &= (times <= _to_aware_timestamp("end", end)).to_numpy()
        longitude = self.features["lon"].to_numpy(dtype=float)
        latitude = self.features["lat"].to_numpy(dtype=float)
        if isinstance(region, tuple):
            west, south, east, north = (float(value) for value in region)
            # the longitudes east of the west bound, up to the east bound
            span = east - west if east >= west else east - west + 360
            keep &= (
                (np.mod(longitude - west, 360) <= span)
                & (latitude >= south)
                & (latitude <= north)
            )
        elif region is not None:
            keep &= shapely.covers(region, shapely.points(longitude, latitude))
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
        link (with its values). Requires networkx (`pip install "tatc[osse]"`).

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
        Saves the graph in a folder: its features (`features.parquet`,
        GeoParquet if they have geometries, as of `link_features`, or else
        Parquet, as points of `link_features_by_distance`) and links
        (`links.parquet`). Requires pyarrow (`pip install "tatc[osse]"`).

        Args:
            path (str | os.PathLike): The folder.
        """
        os.makedirs(path, exist_ok=True)
        self.features.to_parquet(os.path.join(path, "features.parquet"))
        self.links.to_parquet(os.path.join(path, "links.parquet"))

    @classmethod
    def from_parquet(cls, path: str | os.PathLike) -> "FeatureGraph":
        """
        Reads a graph saved by `to_parquet`. Requires pyarrow (`pip install
        "tatc[osse]"`).

        Args:
            path (str | os.PathLike): The folder.

        Returns:
            FeatureGraph: the graph
        """
        # pylint: disable-next=import-outside-toplevel
        import pyarrow.parquet as pq

        features = os.path.join(path, "features.parquet")
        geographic = b"geo" in (pq.read_schema(features).metadata or {})
        return cls(
            (gpd.read_parquet if geographic else pd.read_parquet)(features),
            pd.read_parquet(os.path.join(path, "links.parquet")),
        )
