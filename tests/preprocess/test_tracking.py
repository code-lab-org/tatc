"""
Unit tests for tracking the features of a nature run's fields.
"""

import os
import tempfile
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd
import pytest
import shapely
from pyproj import Geod

from tatc.preprocess import (
    FeatureGraph,
    TrackingCriteria,
    TransitionType,
    add_censoring,
    assign_lineages,
    classify_links,
    find_features,
    link_features,
    link_features_by_distance,
)
from tatc.utils import compute_cell_areas

xr = pytest.importorskip("xarray")
pytest.importorskip("scipy")

LAT = np.arange(0.0, 8.0, 1.0)
LON = np.arange(0.0, 12.0, 1.0)


def _mask(frames, hours=None, lat=LAT, lon=LON):
    """A mask (time, lat, lon) of the cells given for each frame, as (row,
    column) pairs, hourly unless `hours` are given."""
    data = np.zeros((len(frames), len(lat), len(lon)), dtype=bool)
    for frame, cells in enumerate(frames):
        for row, column in cells:
            data[frame, row, column] = True
    times = pd.Timestamp("2005-07-18 20:30", tz="UTC") + pd.to_timedelta(
        hours if hours is not None else range(len(frames)), unit="h"
    )
    return xr.DataArray(
        data,
        dims=("time", "lat", "lon"),
        coords={"time": times.tz_localize(None), "lat": lat, "lon": lon},
    )


def _block(rows, columns):
    """The cells of a block of rows and columns."""
    return [(r, c) for r in rows for c in columns]


def _links(frames, criteria=None, hours=None):
    """The features and links of a mask of the cells of each frame."""
    features, labels = find_features(
        _mask(frames, hours), connectivity=2, return_labels=True
    )
    return features, link_features(features, labels, criteria)


def _types(features, links):
    """The type of each link, by (parent frame, label, child frame, label)."""
    frame = features["frame"].to_dict()
    label = features["label"].to_dict()
    return {
        (frame[p], label[p], frame[c], label[c]): t
        for p, c, t in zip(links["parent"], links["child"], links["type"])
    }


def _oracle(parent, child, areas, criteria):
    """The types of links of two frames of labels, by the loops of the Graph
    Feature Tracking framework (dense matrices, phase by phase), with its
    unchanged and varied in size links continued."""
    n0, n1 = int(parent.max()), int(child.max())
    if n0 == 0 or n1 == 0:
        return {}
    inter = np.zeros((n0, n1))
    for p, c, a in zip(parent, child, areas):
        if p > 0 and c > 0:
            inter[p - 1, c - 1] += a
    p_area = np.bincount(parent, weights=areas, minlength=n0 + 1)[1:]
    c_area = np.bincount(child, weights=areas, minlength=n1 + 1)[1:]
    iou = inter / (p_area[:, None] + c_area[None, :] - inter)
    ov = inter / c_area[None, :]
    tol = criteria.tolerance
    edges = {}
    best = np.argmax(iou, axis=0)
    for j in range(n1):
        i = best[j]
        if iou[i, j] > criteria.continuation_iou + tol:
            edges[(i, j)] = "continued"
    for i in range(n0):
        kids = np.flatnonzero(ov[i] > criteria.overlap + tol)
        if len(kids) > 1:
            for j in kids:
                edges[(i, j)] = "split"
    for j in range(n1):
        parents = np.flatnonzero(ov[:, j] > criteria.overlap + tol)
        if len(parents) > 1:
            for i in parents:
                if edges.get((i, j)) != "split":
                    edges[(i, j)] = "merged"
    for (i, j), kind in list(edges.items()):
        others = [
            k for k in np.flatnonzero(ov[:, j] > criteria.overlap + tol) if k != i
        ]
        if kind == "split" and others:
            edges[(i, j)] = "split_merged"
    return {(i + 1, j + 1): kind for (i, j), kind in edges.items()}


class TestLinkFeatures(unittest.TestCase):
    """
    Unit tests for `link_features`.
    """

    def test_continued_whatever_its_change_of_area(self):
        """A feature that keeps its cells, grows by a quarter (IoU 0.8), or
        shrinks back continues; its signed change of area is a column."""
        block = _block(range(1, 3), range(1, 3))
        features, links = _links([block, block, block + [(1, 3)], block])
        self.assertEqual(list(links["type"]), [TransitionType.CONTINUED.value] * 3)
        self.assertEqual(links["iou"].iloc[0], 1.0)
        self.assertEqual(list(links["parent"]), [0, 1, 2])
        self.assertEqual(list(links["child"]), [1, 2, 3])
        area = features["area_m2"].to_numpy()
        np.testing.assert_allclose(
            links["area_m2_change"], (area[1:] - area[:-1]) / area[:-1]
        )
        self.assertEqual(links["area_m2_change"].iloc[0], 0.0)
        self.assertGreater(links["area_m2_change"].iloc[1], 0.2)
        self.assertLess(links["area_m2_change"].iloc[2], -0.2)

    def test_changes_of_other_values(self):
        """Changes of any column: relative (not a number from zero) or
        differences; none, or of columns the features lack, raise."""
        block = _block(range(1, 3), range(1, 3))
        features, labels = find_features(
            _mask([block, block, block]), connectivity=2, return_labels=True
        )
        features["intensity"] = [0.0, 2.0, 1.0]
        links = link_features(
            features, labels, changes={"intensity": "difference", "area_m2": "relative"}
        )
        self.assertEqual(list(links["intensity_change"]), [2.0, -1.0])
        self.assertEqual(list(links["area_m2_change"]), [0.0, 0.0])
        links = link_features(features, labels, changes=["intensity"])
        self.assertTrue(np.isnan(links["intensity_change"].iloc[0]))
        self.assertEqual(links["intensity_change"].iloc[1], -0.5)
        links = link_features(features, labels, changes=None)
        self.assertFalse(any(c.endswith("_change") for c in links.columns))
        with self.assertRaises(ValueError):
            link_features(features, labels, changes=["depth"])
        with self.assertRaises(ValueError):
            link_features(features, labels, changes=["time"])
        with self.assertRaises(ValueError):
            link_features(features, labels, changes={"intensity": "ratio"})

    def test_iou_of_one_half_does_not_continue(self):
        """One cell against two of the same area: an IoU of exactly one half
        is not above the criterion, however it rounds."""
        _, links = _links([[(2, 2)], [(2, 2), (2, 3)]])
        self.assertTrue(links.empty)
        _, links = _links(
            [[(2, 2)], [(2, 2), (2, 3)]], TrackingCriteria(continuation_iou=0.49)
        )
        self.assertEqual(list(links["type"]), [TransitionType.CONTINUED.value])

    def test_overlap_tied_with_its_criterion_does_not_merge(self):
        """Two parents each covering a quarter of a child merge only if the
        criterion is below a quarter."""
        parents = [(2, 2), (2, 5)]
        child = _block(range(2, 3), range(2, 6))
        _, links = _links([parents, child], TrackingCriteria(overlap=0.25))
        self.assertTrue(links.empty)
        _, links = _links([parents, child], TrackingCriteria(overlap=0.2))
        self.assertEqual(list(links["type"]), ["merged", "merged"])

    def test_split_merge_and_split_merged(self):
        """A feature splits in two, and one part merges with another feature."""
        frames = [
            _block(range(1, 3), range(1, 5)) + _block(range(5, 7), range(4, 6)),
            _block(range(1, 3), range(1, 3)) + _block(range(1, 7), range(4, 6)),
        ]
        features, links = _links(frames)
        self.assertEqual(
            _types(features, links),
            {
                (0, 1, 1, 1): "split",
                (0, 1, 1, 2): "split_merged",
                (0, 2, 1, 2): "merged",
            },
        )

    def test_links_match_the_rules_of_gft(self):
        """Random fields link as the loops of the Graph Feature Tracking
        framework link them."""
        rng = np.random.default_rng(1)
        criteria = TrackingCriteria()
        for _ in range(100):
            data = rng.random((2, len(LAT), len(LON))) < rng.uniform(0.2, 0.6)
            mask = _mask([[]] * 2).copy(data=data)
            features, labels = find_features(mask, connectivity=2, return_labels=True)
            links = link_features(features, labels)
            areas = compute_cell_areas(LAT, LON).ravel()
            expected = _oracle(
                labels.isel(time=0).to_numpy().ravel(),
                labels.isel(time=1).to_numpy().ravel(),
                areas,
                criteria,
            )
            label = features["label"].to_dict()
            found = {
                (label[p], label[c]): t
                for p, c, t in zip(links["parent"], links["child"], links["type"])
            }
            self.assertEqual(found, expected)

    def test_overlap_of_each_area(self):
        """A small feature absorbed by a large one merges into it, and one
        shed by it splits from it, by the overlap of the area given: of the
        child (shed only), the parent (absorbed only), the smaller (both), or
        the larger (neither)."""
        big = _block(range(1, 5), range(1, 5))
        whole = big + [(1, 5), (1, 6)]
        absorbed, shed = [big + [(1, 6)], whole], [whole, big + [(1, 6)]]
        expected = {
            "child": (["continued"], ["split", "split"]),
            "parent": (["merged", "merged"], ["continued"]),
            "smaller": (["merged", "merged"], ["split", "split"]),
            "larger": (["continued"], ["continued"]),
        }
        for overlap_of, (absorbing, shedding) in expected.items():
            criteria = TrackingCriteria(overlap_of=overlap_of)
            _, links = _links(absorbed, criteria)
            self.assertEqual(list(links["type"]), absorbing, overlap_of)
            _, links = _links(shed, criteria)
            self.assertEqual(list(links["type"]), shedding, overlap_of)

    def test_continuation_needs_the_parent_to_cover_the_child(self):
        """A child of IoU 2/3 (overlap 0.8) with its parent continues it only
        if the parent covers it."""
        frames = [_block(range(1, 3), range(1, 6)), _block(range(1, 3), range(2, 7))]
        _, links = _links(frames)
        self.assertEqual(list(links["type"]), ["continued"])
        _, links = _links(frames, TrackingCriteria(overlap=0.9))
        self.assertTrue(links.empty)

    def test_continuation_by_overlap(self):
        """A feature that moves more than half its size (IoU 0.25, overlaps
        0.4) continues by its overlap, not by its IoU."""
        frames = [_block(range(1, 3), range(1, 6)), _block(range(1, 3), range(4, 9))]
        _, links = _links(frames)
        self.assertTrue(links.empty)
        _, links = _links(frames, TrackingCriteria(continuation="overlap"))
        self.assertEqual(list(links["type"]), ["continued"])
        self.assertAlmostEqual(links["iou"].iloc[0], 0.25, places=3)
        self.assertAlmostEqual(links["child_overlap"].iloc[0], 0.4, places=3)
        self.assertAlmostEqual(links["parent_overlap"].iloc[0], 0.4, places=3)

    def test_frames_apart_are_not_linked(self):
        """Frames further apart than the features' durations are not linked."""
        block = _block(range(1, 3), range(1, 3))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            features, links = _links([block, block, block], hours=[0, 1, 3])
        self.assertEqual(len(links), 1)
        self.assertEqual(features.loc[links["child"].iloc[0], "frame"], 1)
        self.assertTrue(any("gaps" in str(w.message) for w in caught))

    def test_speed_is_the_geodesic_distance_over_time(self):
        """The speed of a link is the WGS 84 distance between the centroids
        over the time between them."""
        block = _block(range(1, 3), range(1, 5))
        features, links = _links([block, _block(range(1, 3), range(2, 6))])
        parent, child = (
            features.loc[links["parent"].iloc[0]],
            features.loc[links["child"].iloc[0]],
        )
        _, _, distance = Geod(ellps="WGS84").inv(
            parent["lon"], parent["lat"], child["lon"], child["lat"]
        )
        self.assertAlmostEqual(links["speed_m_s"].iloc[0], distance / 3600)

    def test_no_features_no_links(self):
        """Without features, there are no links (with the columns of links)."""
        features, links = _links([[], []])
        self.assertTrue(features.empty)
        self.assertTrue(links.empty)
        _, some = _links([[(1, 1)], [(1, 1)]])
        self.assertEqual(list(links.columns), list(some.columns))
        self.assertIn("area_m2_change", links.columns)

    def test_labels_of_other_features_raise(self):
        """Labels that are not among the features raise."""
        block = _block(range(1, 3), range(1, 3))
        features, labels = find_features(
            _mask([block, block]), connectivity=2, return_labels=True
        )
        with self.assertRaises(ValueError):
            link_features(features.iloc[:1], labels)

    def test_labels_of_part_of_the_record(self):
        """Labels of some of the features' times link the features of those
        times (matched by time, not by position)."""
        frames = [_block(range(1, 3), range(c, c + 4)) for c in range(1, 6)]
        features, labels = find_features(
            _mask(frames), connectivity=2, return_labels=True
        )
        links = link_features(features, labels.isel(time=slice(2, 5)))
        self.assertEqual(list(links["parent"]), [2, 3])
        self.assertEqual(list(links["child"]), [3, 4])
        np.testing.assert_array_equal(
            links["parent_time"], features["time"].iloc[[2, 3]]
        )


class TestLinkFeaturesByDistance(unittest.TestCase):
    """
    Unit tests for `link_features_by_distance`.
    """

    @staticmethod
    def _points(rows):
        """Points (hour, label, lon, lat) as features."""
        points = pd.DataFrame(rows, columns=["hour", "label", "lon", "lat"])
        points["time"] = pd.Timestamp("2005-07-18", tz="UTC") + pd.to_timedelta(
            points["hour"], unit="h"
        )
        points["value"] = np.arange(len(points), dtype=float) + 1
        return points

    def test_one_to_one_within_reach(self):
        """Each child continues its nearest parent one to one, the nearest
        pairs first, within the greatest speed."""
        points = self._points(
            [
                (0, 1, 0.0, 0.0),
                (0, 2, 1.0, 0.0),
                (1, 1, 0.9, 0.0),
                (1, 2, 0.1, 0.0),
                (1, 3, 5.0, 0.0),
            ]
        )
        links = link_features_by_distance(points, max_speed=50.0, changes=["value"])
        self.assertEqual(sorted(zip(links["parent"], links["child"])), [(0, 3), (1, 2)])
        self.assertEqual(list(links["type"]), ["continued", "continued"])
        self.assertEqual(list(links["value_change"]), [3.0, 0.5])
        _, _, distance = Geod(ellps="WGS84").inv(0.0, 0.0, 0.1, 0.0)
        self.assertAlmostEqual(links["speed_m_s"].iloc[0], distance / 3600)
        self.assertTrue(link_features_by_distance(points, max_speed=1.0).empty)

    def test_splits_and_merges(self):
        """Not one to one, each child links to its nearest parent and each
        parent to its nearest child, so that features split and merge."""
        points = self._points(
            [
                (0, 1, 0.0, 0.0),
                (1, 1, -0.2, 0.0),
                (1, 2, 0.3, 0.0),
                (2, 1, 0.0, 0.0),
                (2, 2, 3.0, 0.0),
            ]
        )
        links = link_features_by_distance(points, max_speed=20.0, matching="nearest")
        self.assertEqual(
            list(zip(links["parent"], links["child"], links["type"])),
            [(0, 1, "split"), (0, 2, "split"), (1, 3, "merged"), (2, 3, "merged")],
        )

    def test_optimal_matching(self):
        """Where a near pair would leave its features' other neighbors
        unmatched, the optimal matching continues both tracks."""
        points = self._points(
            [(0, 1, 0.0, 0.0), (0, 2, 1.0, 0.0), (1, 1, 0.6, 0.0), (1, 2, 1.5, 0.0)]
        )
        greedy = link_features_by_distance(points, max_speed=22.0)
        self.assertEqual(list(zip(greedy["parent"], greedy["child"])), [(1, 2)])
        optimal = link_features_by_distance(points, max_speed=22.0, matching="optimal")
        self.assertEqual(
            list(zip(optimal["parent"], optimal["child"])), [(0, 2), (1, 3)]
        )
        with self.assertRaises(ValueError):
            link_features_by_distance(points, max_speed=22.0, matching="one_to_one")

    def test_predicted_motion(self):
        """Predicted from their motion, features that pass each other keep
        their identities, and one that speeds up past the greatest speed is
        followed."""
        crossing = self._points(
            [(h, 1, -0.05 + 0.3 * h, 0.0) for h in range(4)]
            + [(h, 2, 1.05 - 0.3 * h, 0.0) for h in range(4)]
        )
        crossing["name"] = ["x"] * 4 + ["y"] * 4
        name = crossing["name"]
        for predict, kept in ((False, False), (True, True)):
            links = link_features_by_distance(crossing, max_speed=10.0, predict=predict)
            self.assertEqual(len(links), 6)
            same = (
                name.loc[links["parent"]].to_numpy()
                == name.loc[links["child"]].to_numpy()
            )
            self.assertEqual(bool(same.all()), kept)
        faster = self._points(
            [(0, 1, 0.0, 0.0), (1, 1, 0.3, 0.0), (2, 1, 0.75, 0.0), (3, 1, 1.3, 0.0)]
        )
        self.assertEqual(len(link_features_by_distance(faster, max_speed=10.0)), 1)
        self.assertEqual(
            len(link_features_by_distance(faster, max_speed=10.0, predict=True)), 3
        )

    def test_features_without_centroids_or_any(self):
        """Features without centroids are not linked; without features,
        there are no links."""
        points = self._points([(0, 1, 0.0, 0.0), (1, 1, np.nan, 0.0)])
        self.assertTrue(link_features_by_distance(points, max_speed=50.0).empty)
        links = link_features_by_distance(points.iloc[:0], max_speed=50.0)
        self.assertIn("speed_m_s", links.columns)
        with self.assertRaises(ValueError):
            link_features_by_distance(points, max_speed=0.0)


class TestClassifyLinks(unittest.TestCase):
    """
    Unit tests for `classify_links`.
    """

    def test_types_by_the_links_of_parents_and_children(self):
        """Types follow the links of each parent and child, and lineages of
        links without types are assigned by them."""
        links = pd.DataFrame(
            [("a", "b"), ("b", "c"), ("b", "d"), ("x", "d"), ("x", "y")],
            columns=["parent", "child"],
            index=[5, 6, 7, 8, 9],
        )
        typed = classify_links(links)
        self.assertEqual(
            list(typed["type"]),
            ["continued", "split", "split_merged", "split_merged", "split"],
        )
        self.assertEqual(list(typed.index), [5, 6, 7, 8, 9])
        features, _ = _graph(
            [
                ("a", 0, 1, 0.0, 0.0),
                ("x", 1, 2, 2.0, 0.0),
                ("b", 1, 1, 0.0, 0.0),
                ("c", 2, 1, -1.0, 0.0),
                ("d", 2, 2, 1.0, 0.0),
                ("y", 2, 3, 3.0, 0.0),
            ],
            [],
        )
        pd.testing.assert_frame_equal(
            assign_lineages(features, links), assign_lineages(features, typed)
        )

    def test_repeated_links_raise(self):
        """A parent and child linked twice raise, rather than counting as a
        split and a merge."""
        links = pd.DataFrame([("a", "b"), ("a", "b")], columns=["parent", "child"])
        with self.assertRaises(ValueError):
            classify_links(links)


class TestAddCensoring(unittest.TestCase):
    """
    Unit tests for `add_censoring`.
    """

    def test_frames_and_boundary(self):
        """Features of the first and last frames, and next to gaps, have no
        previous or next frame; those at the edge of a regional grid are on
        its boundary."""
        frames = [[(3, 5)], [(3, 0)], [(3, 5)], [(3, 5)]]
        features, labels = find_features(
            _mask(frames, hours=[0, 1, 3, 4]), connectivity=2, return_labels=True
        )
        censored = add_censoring(features, labels)
        self.assertEqual(
            list(censored["no_previous_frame"]), [True, False, True, False]
        )
        self.assertEqual(list(censored["no_next_frame"]), [False, True, False, True])
        self.assertEqual(list(censored["on_boundary"]), [False, True, False, False])
        without = add_censoring(features)
        self.assertNotIn("on_boundary", without.columns)
        self.assertEqual(list(without["no_next_frame"]), [False, True, False, True])

    def test_boundary_across_the_antimeridian(self):
        """A regional grid across the antimeridian has its boundary at its
        western and eastern columns, not at longitudes -180 and 179."""
        lon = np.concatenate([np.arange(170.0, 180.0), np.arange(-180.0, -170.0)])
        frames = [[(2, 0), (4, 10), (6, 9), (5, 19)], [(3, 3)]]
        features, labels = find_features(
            _mask(frames, lon=lon), connectivity=1, return_labels=True
        )
        censored = add_censoring(features, labels)
        on_boundary = dict(zip(censored["lon"].round(), censored["on_boundary"]))
        self.assertEqual(
            on_boundary,
            {170.0: True, -180.0: False, 179.0: False, -171.0: True, 173.0: False},
        )

    def test_frames_without_features(self):
        """Given the frames' times, a frame without features is not a gap;
        both raise with labels."""
        points = TestLinkFeaturesByDistance._points(
            [(h, 1, 0.1 * h, 0.0) for h in (0, 1, 2)]
            + [(h, 1, 5.0 + 0.1 * h, 0.0) for h in (4, 5)]
        )
        gap = add_censoring(points)
        self.assertEqual(list(gap["no_next_frame"]), [False, False, True, False, True])
        self.assertEqual(
            list(gap["no_previous_frame"]), [True, False, False, True, False]
        )
        frames = list(points["time"].iloc[0] + pd.to_timedelta(range(6), unit="h"))
        hourly = add_censoring(points, frame_times=frames)
        self.assertEqual(list(hourly["no_next_frame"]), [False] * 4 + [True])
        self.assertEqual(list(hourly["no_previous_frame"]), [True] + [False] * 4)
        links = link_features_by_distance(
            points, max_speed=50.0, max_gap=pd.Timedelta(hours=2)
        )
        graph = FeatureGraph.from_links(points, links, frame_times=frames)
        self.assertEqual(list(graph.features["censored_end"]), [False] * 3 + [True] * 2)
        _, labels = find_features(_mask([[(1, 1)], []]), return_labels=True)
        with self.assertRaises(ValueError):
            add_censoring(points, labels, frame_times=frames)

    def test_global_grid_has_no_boundary(self):
        """A grid around the globe, to its polar cells, has no boundary."""
        lat, lon = np.arange(-75.0, 76.0, 30.0), np.arange(0.0, 360.0, 30.0)
        frames = [[(0, 0), (5, 11)], [(0, 0)]]
        features, labels = find_features(
            _mask(frames, lat=lat, lon=lon), connectivity=1, return_labels=True
        )
        self.assertFalse(add_censoring(features, labels)["on_boundary"].any())

    def test_censored_lineages(self):
        """A lineage from the first to the last frame is censored at both
        ends, one that grows to the boundary at its end, and one within the
        record and domain at neither."""
        frames = [
            [(3, 5)],
            [(3, 5)] + _block(range(5, 7), range(8, 11)),
            [(3, 5), (1, 1)] + _block(range(5, 7), range(8, 12)),
            [(3, 5), (1, 1)],
            [(3, 5)],
        ]
        graph = FeatureGraph.track(
            *find_features(_mask(frames), connectivity=2, return_labels=True)
        )
        lineages = graph.features.groupby("lineage")[
            ["censored_start", "censored_end"]
        ].first()
        self.assertEqual(lineages.loc[1].tolist(), [True, True])
        self.assertEqual(lineages.loc[2].tolist(), [False, True])
        self.assertEqual(lineages.loc[3].tolist(), [False, False])


def _graph(rows, links):
    """Features (index, hour, label, lon, lat) and links (parent, child,
    type) as data frames."""
    features = pd.DataFrame(
        rows, columns=["id", "hour", "label", "lon", "lat"]
    ).set_index("id")
    features["time"] = pd.Timestamp("2005-07-18 20:30", tz="UTC") + pd.to_timedelta(
        features["hour"], unit="h"
    )
    return features, pd.DataFrame(links, columns=["parent", "child", "type"])


class TestAssignLineages(unittest.TestCase):
    """
    Unit tests for `assign_lineages`.
    """

    def test_split_merge_pattern(self):
        """Figure 2 of the GFT paper: a lineage persists, splits in three
        (named by distance), and one part merges with another lineage."""
        features, links = _graph(
            [
                ("a", 0, 1, 0.0, 0.0),
                ("x", 0, 2, 5.0, 5.0),
                ("b", 1, 1, 0.0, 0.0),
                ("x2", 1, 2, 5.0, 5.0),
                ("near", 2, 1, 0.5, 0.0),
                ("far", 2, 2, 0.0, 3.0),
                ("both", 2, 3, 2.0, 2.0),
            ],
            [
                ("a", "b", "continued"),
                ("x", "x2", "continued"),
                ("b", "near", "split"),
                ("b", "far", "split"),
                ("b", "both", "split_merged"),
                ("x2", "both", "merged"),
            ],
        )
        result = assign_lineages(features, links)
        self.assertEqual(
            result["branch"].to_dict(),
            {
                "a": "1",
                "x": "2",
                "b": "1",
                "x2": "2",
                "near": "1A",
                "far": "1C",
                "both": "1B-2",
            },
        )
        self.assertEqual(result["lineage"].to_dict()["both"], 1)
        self.assertEqual(result.loc["both", "age"], pd.Timedelta(hours=2))
        self.assertEqual(result.loc["b", "relative_age"], 0.5)

    def test_merge_continues_the_oldest_lineage(self):
        """A merge continues the lineage that started first, and of lineages
        that started together, the lowest number."""
        features, links = _graph(
            [
                ("old", 0, 1, 0.0, 0.0),
                ("young", 1, 1, 1.0, 0.0),
                ("old2", 1, 2, 0.0, 0.0),
                ("m", 2, 1, 0.5, 0.0),
                ("p", 2, 2, 5.0, 0.0),
                ("q", 2, 3, 6.0, 0.0),
                ("m2", 3, 1, 5.5, 0.0),
            ],
            [
                ("old", "old2", "continued"),
                ("young", "m", "merged"),
                ("old2", "m", "merged"),
                ("p", "m2", "merged"),
                ("q", "m2", "merged"),
            ],
        )
        result = assign_lineages(features, links)
        self.assertEqual(result.loc["m", "lineage"], 1)
        self.assertEqual(result.loc["m", "branch"], "1-2")
        self.assertEqual(result.loc["m2", "lineage"], 3)
        self.assertEqual(result.loc["m2", "branch"], "3-4")

    def test_children_at_the_same_distance_by_longitude(self):
        """Children at the same distance from their parent are named from
        west to east, however their distances round."""
        features, links = _graph(
            [
                ("p", 0, 1, 10.0, 0.0),
                ("east", 1, 1, 10.3, 0.0),
                ("west", 1, 2, 9.7, 0.0),
            ],
            [("p", "east", "split"), ("p", "west", "split")],
        )
        result = assign_lineages(features, links)
        self.assertEqual(result.loc["west", "branch"], "1A")
        self.assertEqual(result.loc["east", "branch"], "1B")

    def test_long_branches_are_shortened(self):
        """Branches that split and merge again are shortened past the
        longest name, and their children's names start from the short form."""
        rows, links, last, hour = [("s0", 0, 1, 0.0, 0.0)], [], "s0", 0
        for cycle in range(6):
            a, b, m = f"a{cycle}", f"b{cycle}", f"m{cycle}"
            rows += [
                (a, hour + 1, 1, -0.5, 0.0),
                (b, hour + 1, 2, 0.5, 0.0),
                (m, hour + 2, 1, 0.0, 0.0),
            ]
            links += [
                (last, a, "split"),
                (last, b, "split"),
                (a, m, "merged"),
                (b, m, "merged"),
            ]
            last, hour = m, hour + 2
        features, links = _graph(rows, links)
        full = assign_lineages(features, links, max_branch_length=None)
        short = assign_lineages(features, links, max_branch_length=50)
        self.assertGreater(full["branch"].str.len().max(), 50)
        self.assertLessEqual(short["branch"].str.len().max(), 50)
        self.assertTrue(short["branch"].str.contains(r"\.\.\.\[1\]", regex=True).any())
        unchanged = full["branch"].str.len() <= 50
        self.assertTrue(
            (
                short.loc[
                    unchanged & ~short["branch"].str.contains("...", regex=False),
                    "branch",
                ]
                == full.loc[
                    unchanged & ~short["branch"].str.contains("...", regex=False),
                    "branch",
                ]
            ).all()
        )
        with self.assertRaises(ValueError):
            assign_lineages(features, links, max_branch_length=10)

    def test_links_of_unknown_features_raise(self):
        """Links between features that are not given raise."""
        features, links = _graph([("a", 0, 1, 0.0, 0.0)], [("a", "b", "continued")])
        with self.assertRaises(ValueError):
            assign_lineages(features, links)

    def test_links_backward_in_time_or_repeated_raise(self):
        """Links from a feature to an earlier one or one of the same time, or
        repeated (even with types), raise rather than being skipped."""
        features, _ = _graph(
            [("a", 0, 1, 0.0, 0.0), ("b", 1, 1, 0.1, 0.0), ("c", 1, 2, 0.2, 0.0)],
            [],
        )
        for pairs in ([("b", "a")], [("b", "c")], [("a", "b"), ("a", "b")]):
            links = pd.DataFrame(pairs, columns=["parent", "child"])
            with self.subTest(pairs=pairs), self.assertRaises(ValueError):
                assign_lineages(features, links.assign(type="continued"))
        with self.assertRaises(ValueError):
            FeatureGraph.from_links(
                features, pd.DataFrame([("b", "a")], columns=["parent", "child"])
            )


class TestFeatureGraph(unittest.TestCase):
    """
    Unit tests for `FeatureGraph`.
    """

    def setUp(self):
        frames = [
            _block(range(1, 3), range(1, 5)) + _block(range(5, 7), range(8, 10)),
            _block(range(1, 3), range(1, 3)) + _block(range(1, 3), range(4, 6)),
        ]
        features, labels = find_features(
            _mask(frames), connectivity=2, return_labels=True
        )
        self.graph = FeatureGraph.track(features, labels)

    def test_track(self):
        """Tracking links the features and assigns their lineages."""
        self.assertEqual(len(self.graph.links), 2)
        self.assertEqual(sorted(self.graph.features["branch"]), ["1", "1A", "1B", "2"])

    def test_lineage_and_select(self):
        """A lineage has its features and links; a selection keeps the
        features in a region and time and the links between them."""
        lineage = self.graph.lineage(1)
        self.assertEqual(len(lineage.features), 3)
        self.assertEqual(len(lineage.links), 2)
        selected = self.graph.select(region=(0.0, 0.0, 3.5, 3.0))
        self.assertEqual(len(selected.features), 2)
        self.assertEqual(len(selected.links), 1)
        self.assertEqual(
            len(self.graph.select(region=shapely.box(0.0, 0.0, 3.5, 3.0)).features), 2
        )
        later = self.graph.select(start="2005-07-18 21:30Z")
        self.assertEqual(len(later.features), 2)
        self.assertTrue(later.links.empty)
        # in UTC, from any time zone, up to the end inclusive (20:30 UTC)
        earlier = self.graph.select(
            end=datetime(2005, 7, 18, 22, 30, tzinfo=timezone(timedelta(hours=2)))
        )
        self.assertEqual(len(earlier.features), 2)
        self.assertTrue(earlier.links.empty)

    def test_select_rejects_naive_times(self):
        """A start or end without a time zone raises."""
        for kwargs in (
            {"start": datetime(2005, 7, 18, 21, 30)},
            {"end": "2005-07-18 21:30"},
            {"start": np.datetime64("2005-07-18T21:30")},
        ):
            name = next(iter(kwargs))
            with self.assertRaisesRegex(ValueError, f"{name} must be a timezone-aware"):
                self.graph.select(**kwargs)

    def test_select_across_the_antimeridian(self):
        """Bounds with the west greater than the east select across the
        antimeridian."""
        features, _ = _graph(
            [
                ("east", 0, 1, 175.0, 0.0),
                ("west", 0, 2, -175.0, 5.0),
                ("zero", 0, 3, 0.0, 0.0),
                ("north", 0, 4, 179.0, 20.0),
            ],
            [],
        )
        graph = FeatureGraph(features, pd.DataFrame(columns=["parent", "child"]))
        selected = graph.select(region=(170.0, -10.0, -170.0, 10.0))
        self.assertEqual(list(selected.features.index), ["east", "west"])
        self.assertEqual(
            len(graph.select(region=(-180.0, -90.0, 180.0, 90.0)).features), 4
        )

    def test_from_links_of_any_tracker(self):
        """Links found by distance, without types, are classified, and their
        features censored and assigned to lineages."""
        points = TestLinkFeaturesByDistance._points(
            [(0, 1, 0.0, 0.0), (1, 1, 0.1, 0.0), (1, 2, 3.0, 0.0)]
        )
        links = link_features_by_distance(points, max_speed=50.0)
        graph = FeatureGraph.from_links(points, links[["parent", "child"]])
        self.assertEqual(list(graph.links["type"]), ["continued"])
        self.assertEqual(list(graph.features["lineage"]), [1, 1, 2])
        self.assertEqual(list(graph.features["censored_start"]), [True, True, False])
        self.assertTrue(graph.features["censored_end"].all())
        pytest.importorskip("pyarrow")
        with tempfile.TemporaryDirectory() as folder:
            graph.to_parquet(folder)
            read = FeatureGraph.from_parquet(folder)
        pd.testing.assert_frame_equal(read.features, graph.features)
        pd.testing.assert_frame_equal(read.links, graph.links)

    def test_to_networkx(self):
        """The networkx graph has a node of each feature and an edge of each
        link."""
        pytest.importorskip("networkx")
        graph = self.graph.to_networkx()
        self.assertEqual(graph.number_of_nodes(), 4)
        self.assertEqual(graph.number_of_edges(), 2)
        self.assertNotIn("geometry", graph.nodes[0])

    def test_parquet(self):
        """A graph saved in Parquet files reads back the same."""
        pytest.importorskip("pyarrow")
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "graph")
            self.graph.to_parquet(path)
            read = FeatureGraph.from_parquet(path)
        pd.testing.assert_frame_equal(read.links, self.graph.links)
        pd.testing.assert_frame_equal(
            read.features.drop(columns="geometry"),
            self.graph.features.drop(columns="geometry"),
        )
        self.assertTrue(
            read.features.geometry.geom_equals(self.graph.features.geometry).all()
        )


if __name__ == "__main__":
    unittest.main()
