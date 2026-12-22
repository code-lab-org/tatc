"""
Unit tests for the design of constellation patterns.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import itertools
import unittest
from unittest import mock
from datetime import datetime, timezone

import numpy as np
from shapely.geometry import Point

from tatc.analysis import constellation_patterns
from tatc.analysis import (
    ConstellationPattern,
    compute_access_profiles,
    compute_coverage_timeline,
    design_constellation_pattern,
)
from tatc.schemas import CircularOrbit, RepeatGroundTrackOrbit
from tatc.schemas.orbit import AscendingNode


def _brute_force(profiles, requirement):
    """The fewest satellites of any pattern (of every sub-constellation)."""
    profiles = [np.atleast_2d(p) for p in profiles]
    steps = profiles[0].shape[1]
    slots = [(z, n) for z in range(len(profiles)) for n in range(steps)]
    for count in range(len(slots) + 1):
        for chosen in itertools.combinations(slots, count):
            patterns = [
                [n for z2, n in chosen if z2 == z] for z in range(len(profiles))
            ]
            if np.all(compute_coverage_timeline(profiles, patterns) >= requirement):
                return count
    return None


class TestComputeAccessProfiles(unittest.TestCase):
    """
    Unit tests for `compute_access_profiles`.
    """

    def setUp(self):
        self.orbit = RepeatGroundTrackOrbit(
            revolutions=14,
            days=1,
            ascending_node=AscendingNode(
                time=datetime(2025, 1, 1, tzinfo=timezone.utc), longitude=30.0
            ),
        )

    def test_shape_and_node(self):
        """The orbit is overhead the point beneath its ascending node at the
        first step, and not at the antipode."""
        profiles = compute_access_profiles(
            self.orbit, [Point(30, 0), Point(-150, 0)], 144, 80
        )
        self.assertEqual(profiles.shape, (2, 144))
        self.assertEqual(profiles.dtype, bool)
        self.assertTrue(profiles[0, 0])
        self.assertFalse(profiles[1, 0])

    def test_min_elevation_angle_of_each_point(self):
        """A lower minimum elevation angle sees a point at more steps, and
        the angle of each point applies to it."""
        points = [Point(10, 40), Point(10, 40)]
        profiles = compute_access_profiles(self.orbit, points, 288, [10, 40])
        self.assertTrue(np.all(profiles[1] <= profiles[0]))
        self.assertGreater(profiles[0].sum(), profiles[1].sum())

    def test_repeat(self):
        """The profiles from a time one repeat cycle later are the same."""
        cycle = self.orbit.to_gp_orbit().get_repeat_cycle()
        point = [Point(10, 40)]
        first = compute_access_profiles(self.orbit, point, 288, 10)
        later = compute_access_profiles(
            self.orbit, point, 288, 10, start=self.orbit.get_epoch() + 3 * cycle
        )
        np.testing.assert_array_equal(first, later)

    def test_no_repeat_cycle(self):
        """An orbit without a repeat cycle has no access profiles."""
        orbit = CircularOrbit(altitude=500000, inclination=50)
        with self.assertRaises(ValueError):
            compute_access_profiles(orbit, [Point(0, 0)], 10)

    def test_naive_start(self):
        """A start without a time zone raises, rather than being taken as local."""
        with self.assertRaisesRegex(ValueError, "start must be a timezone-aware"):
            compute_access_profiles(
                self.orbit, [Point(0, 0)], 10, start=datetime(2025, 1, 1)
            )

    def test_steps_positive(self):
        """The steps must be positive."""
        with self.assertRaises(ValueError):
            compute_access_profiles(self.orbit, [Point(0, 0)], 0)


class TestComputeCoverageTimeline(unittest.TestCase):
    """
    Unit tests for `compute_coverage_timeline`.
    """

    def test_circular_convolution(self):
        """The timeline is the circular convolution of the profile with the
        pattern."""
        rng = np.random.default_rng(1)
        profile = rng.random((3, 20)) < 0.3
        pattern = [0, 4, 4, 13]
        expected = np.array(
            [
                [sum(profile[j, (n - m) % 20] for m in pattern) for n in range(20)]
                for j in range(3)
            ]
        )
        np.testing.assert_array_equal(
            compute_coverage_timeline(profile, pattern), expected
        )

    def test_one_point(self):
        """The profile of one point may be given as steps."""
        timeline = compute_coverage_timeline([True, False, False, False], [1, 2])
        np.testing.assert_array_equal(timeline, [[0, 1, 1, 0]])

    def test_sub_constellations(self):
        """The timelines of sub-constellations add."""
        first = np.array([[1, 0, 0, 0]], dtype=bool)
        second = np.array([[1, 1, 0, 0]], dtype=bool)
        timeline = compute_coverage_timeline([first, second], [[0], [2]])
        np.testing.assert_array_equal(timeline, [[1, 0, 1, 1]])
        pattern = ConstellationPattern(((0,), (2,)), True, 2)
        np.testing.assert_array_equal(
            compute_coverage_timeline([first, second], pattern), timeline
        )

    def test_mismatched_patterns(self):
        """A pattern is needed for each sub-constellation."""
        profile = np.ones((1, 4), dtype=bool)
        with self.assertRaises(ValueError):
            compute_coverage_timeline([profile, profile], [0, 1])

    def test_nested_lists(self):
        """Nested lists of points by steps are one sub-constellation's
        profiles."""
        timeline = compute_coverage_timeline(
            [[True, False, False], [False, True, False]], [0, 1]
        )
        np.testing.assert_array_equal(timeline, [[1, 1, 0], [0, 1, 1]])

    def test_three_dimensional_array(self):
        """A 3-D array holds the profiles of each sub-constellation."""
        profiles = np.zeros((2, 1, 4), dtype=bool)
        profiles[:, 0, 0] = True
        timeline = compute_coverage_timeline(profiles, [[0], [2]])
        np.testing.assert_array_equal(timeline, [[1, 0, 1, 0]])

    def test_mismatched_profiles(self):
        """The profiles of sub-constellations must have the same shape."""
        with self.assertRaises(ValueError):
            compute_coverage_timeline(
                [np.ones((1, 4), dtype=bool), np.ones((1, 5), dtype=bool)],
                [[0], [0]],
            )


class TestDesignConstellationPattern(unittest.TestCase):
    """
    Unit tests for `design_constellation_pattern`.
    """

    def setUp(self):
        rng = np.random.default_rng(7)
        self.profile = rng.random((2, 10)) < 0.25
        self.profile[:, [0, 5]] = True

    def test_minimum(self):
        """The minimum pattern meets the requirement with the fewest
        satellites."""
        design = design_constellation_pattern(self.profile)
        self.assertTrue(design.optimal)
        self.assertEqual(design.lower_bound, design.number_satellites)
        self.assertTrue(np.all(compute_coverage_timeline(self.profile, design) >= 1))
        self.assertEqual(design.number_satellites, _brute_force([self.profile], 1))

    def test_constraint_generation(self):
        """Constraint generation from a few requirements at a time gives the
        same fewest satellites."""
        requirement = np.array([2, 2, 1, 1, 0, 0, 1, 1, 1, 1])
        with mock.patch.object(constellation_patterns, "_ROWS", 2):
            design = design_constellation_pattern(self.profile, requirement)
        self.assertTrue(design.optimal)
        self.assertTrue(
            np.all(compute_coverage_timeline(self.profile, design) >= requirement)
        )
        self.assertEqual(
            design.number_satellites, _brute_force([self.profile], requirement)
        )

    def test_time_limit_repairs(self):
        """A pattern stopped by the time limit is completed to meet the
        requirement, and is not proven optimal."""
        design = design_constellation_pattern(self.profile, 2, time_limit=0)
        self.assertFalse(design.optimal)
        # the largest requirement bounds the fewest satellites
        self.assertEqual(design.lower_bound, 2)
        self.assertTrue(np.all(compute_coverage_timeline(self.profile, design) >= 2))
        steps = design.patterns[0]
        self.assertEqual(len(steps), len(set(steps)))

    def test_time_varying_requirement(self):
        """A requirement of each step applies to every point."""
        requirement = np.array([2, 2, 1, 1, 0, 0, 1, 1, 1, 1])
        design = design_constellation_pattern(self.profile, requirement)
        self.assertTrue(
            np.all(compute_coverage_timeline(self.profile, design) >= requirement)
        )
        self.assertEqual(
            design.number_satellites, _brute_force([self.profile], requirement)
        )

    def test_requirement_of_each_point(self):
        """A requirement of each point and step applies to it alone."""
        requirement = np.zeros((2, 10), dtype=int)
        requirement[0, 3] = 1
        design = design_constellation_pattern(self.profile, requirement)
        self.assertEqual(design.number_satellites, 1)

    def test_sub_constellations(self):
        """Sub-constellations together may need fewer satellites than
        either alone."""
        first = np.zeros((2, 6), dtype=bool)
        second = np.zeros((2, 6), dtype=bool)
        first[0, :3] = True  # sees the first point half the time
        second[1, :3] = True  # sees the second point half the time
        first[1, 0] = second[0, 0] = True
        design = design_constellation_pattern([first, second])
        self.assertEqual(len(design.patterns), 2)
        self.assertEqual(design.number_satellites, _brute_force([first, second], 1))
        self.assertTrue(np.all(compute_coverage_timeline([first, second], design) >= 1))

    def test_symmetric(self):
        """The symmetric pattern is evenly spaced and needs no fewer
        satellites than the minimum."""
        profile = np.zeros((1, 12), dtype=bool)
        profile[0, :3] = True
        design = design_constellation_pattern(profile, method="symmetric")
        self.assertEqual(design.patterns, ((0, 3, 6, 9),))
        self.assertFalse(design.optimal)
        self.assertIsNone(design.lower_bound)
        minimum = design_constellation_pattern(self.profile)
        symmetric = design_constellation_pattern(self.profile, method="symmetric")
        self.assertGreaterEqual(symmetric.number_satellites, minimum.number_satellites)

    def test_symmetric_nearest_steps(self):
        """A symmetric pattern spaces satellites to the nearest step."""
        profile = np.zeros((1, 10), dtype=bool)
        profile[0, :3] = True
        design = design_constellation_pattern(profile, method="symmetric")
        self.assertEqual(design.patterns, ((0, 3, 5, 8),))

    def test_symmetric_one_sub_constellation(self):
        """A symmetric pattern has one sub-constellation."""
        with self.assertRaises(ValueError):
            design_constellation_pattern(
                [self.profile, self.profile], method="symmetric"
            )

    def test_symmetric_time_limit(self):
        """A time limit is only for the fewest satellites of any pattern."""
        with self.assertRaisesRegex(ValueError, "time limit"):
            design_constellation_pattern(self.profile, method="symmetric", time_limit=5)

    def test_infeasible(self):
        """A requirement that no pattern meets raises an error."""
        profile = np.zeros((1, 5), dtype=bool)
        profile[0, 0] = True
        with self.assertRaises(ValueError):
            design_constellation_pattern(profile, 2)

    def test_no_requirement(self):
        """No requirement needs no satellites."""
        design = design_constellation_pattern(self.profile, 0)
        self.assertEqual(design.number_satellites, 0)
        self.assertTrue(design.optimal)

    def test_invalid_requirement(self):
        """The requirement must be non-negative integers of a broadcastable
        shape."""
        for requirement in (-1, 0.5, np.ones(3)):
            with self.assertRaises(ValueError):
                design_constellation_pattern(self.profile, requirement)

    def test_unknown_method(self):
        """An unknown method raises an error, whatever the requirement."""
        for requirement in (0, 1):
            with self.assertRaises(ValueError):
                design_constellation_pattern(
                    self.profile, requirement, method="genetic"
                )

    def test_symmetric_one_sub_constellation_no_requirement(self):
        """A symmetric pattern of sub-constellations raises an error even
        without a requirement."""
        with self.assertRaises(ValueError):
            design_constellation_pattern(
                [self.profile, self.profile], 0, method="symmetric"
            )

    def test_symmetric_fewest(self):
        """
        Test that the search from the least count that could satisfy the
        requirement gives the first pattern that satisfies it from one.
        """
        rng = np.random.default_rng(2)
        for requirement in (1, 2, 3):
            profile = rng.random((3, 60)) < 0.3
            pattern = design_constellation_pattern(
                profile, requirement, method="symmetric"
            ).patterns[0]
            for count in range(1, len(pattern)):
                steps = np.floor(60 / count * np.arange(count) + 0.5).astype(int) % 60
                # (without offsets of the satellites from even spacing)
                views = sum(
                    np.roll(profile, step, axis=1).astype(int) for step in steps
                )
                self.assertLess(views.min(), requirement)

    def test_solver_stopped_early(self):
        """A pattern found before the solver stopped is completed, and the bound
        of the solver (rounded up to whole satellites) is kept."""
        best = design_constellation_pattern(self.profile, 2)
        found = np.zeros(self.profile.shape[1])
        found[list(best.patterns[0][:1])] = 1.0
        result = mock.Mock(status=1, x=found, mip_dual_bound=2.2)
        with mock.patch("scipy.optimize.milp", return_value=result):
            design = design_constellation_pattern(self.profile, 2, time_limit=60)
        self.assertFalse(design.optimal)
        self.assertEqual(design.lower_bound, 3)
        self.assertIn(best.patterns[0][0], design.patterns[0])
        self.assertTrue(np.all(compute_coverage_timeline(self.profile, design) >= 2))

    def test_solver_stopped_without_pattern(self):
        """Without a pattern of the solver, one is still found."""
        result = mock.Mock(status=1, x=None, mip_dual_bound=None)
        with mock.patch("scipy.optimize.milp", return_value=result):
            design = design_constellation_pattern(self.profile, 1, time_limit=60)
        self.assertFalse(design.optimal)
        self.assertEqual(design.lower_bound, 1)
        self.assertTrue(np.all(compute_coverage_timeline(self.profile, design) >= 1))
