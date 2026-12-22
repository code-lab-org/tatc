"""
Unit tests for the tatc.utils.radar module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest

import numpy as np
import shapely
from pyproj import Geod

from tatc.utils import (
    compute_radar_footprint,
    compute_radar_footprint_profile,
    compute_radar_beam_height,
    compute_radar_ground_range,
    compute_radar_ground_range_bounds,
    compute_radar_slant_range,
    compute_terrain_elevation_angle,
)


class TestRadar(unittest.TestCase):
    """
    Unit tests for the tatc.utils.radar module.
    """

    def test_compute_radar_beam_height_zero_range(self):
        """
        Test that the beam height at zero slant range equals the station height.
        """
        for elevation_angle in (0, 0.5, 10, 45, 90):
            self.assertAlmostEqual(
                compute_radar_beam_height(0, elevation_angle, 370), 370, delta=1e-6
            )

    def test_compute_radar_ground_range_zero_range(self):
        """
        Test that the ground range at zero slant range is zero.
        """
        self.assertEqual(compute_radar_ground_range(0, 0.5), 0)

    def test_compute_radar_ground_range_increases_with_range(self):
        """
        Test that ground range increases monotonically with slant range.
        """
        ground_ranges = [
            compute_radar_ground_range(r, 0.5)
            for r in (0, 10000, 50000, 100000, 230000)
        ]
        self.assertEqual(ground_ranges, sorted(ground_ranges))

    def test_compute_radar_slant_range_inverts_beam_height(self):
        """
        Test that compute_radar_slant_range is the inverse of
        compute_radar_beam_height across a range of elevation angles, slant
        ranges, and station heights.
        """
        for elevation_angle in (0, 0.5, 5, 19.5, 45):
            for slant_range in (1000, 50000, 100000, 230000):
                for station_height in (0, 370):
                    height = compute_radar_beam_height(
                        slant_range, elevation_angle, station_height
                    )
                    self.assertAlmostEqual(
                        compute_radar_slant_range(
                            elevation_angle, height, station_height
                        ),
                        slant_range,
                        delta=1e-3,
                    )

    def test_compute_radar_slant_range_nan_below_station_height(self):
        """
        Test that no real (non-negative) slant range exists for a target
        strictly below the station height, for any elevation angle.
        """
        for elevation_angle in (0, 0.5, 19.5, 45, 90):
            self.assertTrue(
                math.isnan(compute_radar_slant_range(elevation_angle, 0, 370))
            )

    def test_compute_radar_slant_range_negative_elevation_angle(self):
        """
        Test that a beam below local horizontal returns the farther
        (climbing) crossing of a height, which inverts the beam height and
        lies beyond the crossing of a horizontal beam.
        """
        for target_height in (2280, 2290, 3048):
            slant_range = compute_radar_slant_range(-0.2, target_height, 2290)
            self.assertAlmostEqual(
                compute_radar_beam_height(slant_range, -0.2, 2290),
                target_height,
                delta=1e-3,
            )
        for target_height in (2290, 3048):
            self.assertGreater(
                compute_radar_slant_range(-0.2, target_height, 2290),
                compute_radar_slant_range(0, target_height, 2290),
            )

    def test_compute_radar_slant_range_zero_at_station_height(self):
        """
        Test that a target exactly at the station height is trivially
        reached at a slant range of zero, for any elevation angle (the
        beam's own starting point).
        """
        for elevation_angle in (0, 0.5, 19.5, 45, 90):
            self.assertAlmostEqual(
                compute_radar_slant_range(elevation_angle, 370, 370), 0, delta=1e-6
            )

    def test_compute_radar_ground_range_bounds_below_station_not_observable(self):
        """
        Test that a target at or below the station elevation is not
        observable when the lowest beam departs at or above local horizontal.
        """
        for min_elevation_angle in (0, 0.5):
            self.assertIsNone(
                compute_radar_ground_range_bounds(
                    min_elevation_angle, 19.5, 230000, 0, 0
                )
            )
            self.assertIsNone(
                compute_radar_ground_range_bounds(
                    min_elevation_angle, 19.5, 230000, 0, 370
                )
            )

    def test_compute_radar_ground_range_bounds_below_station_negative_tilt(self):
        """
        Test that a beam below local horizontal observes a target below the
        station between the beam's descending and climbing crossings of the
        target height, from zero range for a target at the station height.
        """
        inner, outer = compute_radar_ground_range_bounds(
            -0.675, 19.5, 230000, 2000, 2290
        )
        far = compute_radar_slant_range(-0.675, 2000, 2290)
        self.assertAlmostEqual(
            outer, compute_radar_ground_range(far, -0.675, 2290), delta=1e-6
        )
        self.assertGreater(inner, 0)
        self.assertLess(inner, outer)
        at_station = compute_radar_ground_range_bounds(-0.675, 19.5, 230000, 2290, 2290)
        self.assertEqual(at_station[0], 0.0)
        self.assertGreater(at_station[1], outer)

    def test_compute_radar_ground_range_bounds_below_lowest_beam(self):
        """
        Test that a target below the lowest point of a beam departing below
        local horizontal is not observable.
        """
        self.assertIsNone(
            compute_radar_ground_range_bounds(-0.675, 19.5, 230000, 1500, 2290)
        )

    def test_compute_radar_ground_range_bounds_annulus(self):
        """
        Test that a target well above the station elevation yields a
        nontrivial annulus (positive inner bound, inner < outer).
        """
        bounds = compute_radar_ground_range_bounds(0.5, 19.5, 230000, 3048, 0)
        self.assertIsNotNone(bounds)
        inner, outer = bounds
        self.assertGreater(inner, 0)
        self.assertLess(inner, outer)

    def test_compute_radar_ground_range_bounds_cone_shrinks_with_max_elevation(self):
        """
        Test that increasing max_elevation_angle (holding everything else
        fixed) shrinks (or holds equal) the inner "cone of silence" ground
        range, since a steeper top tilt reaches a given height sooner.
        """
        inner_ranges = [
            compute_radar_ground_range_bounds(
                0.5, max_elevation_angle, 230000, 3048, 0
            )[0]
            for max_elevation_angle in (5, 10, 19.5, 45)
        ]
        self.assertEqual(inner_ranges, sorted(inner_ranges, reverse=True))

    def test_compute_radar_ground_range_bounds_unreachable_height(self):
        """
        Test that a target too high to be reached by the highest elevation
        angle within max_range yields no coverage (None).
        """
        self.assertIsNone(compute_radar_ground_range_bounds(0.5, 19.5, 1000, 100000, 0))

    def test_compute_radar_ground_range_bounds_degenerate_single_tilt(self):
        """
        Test that a degenerate single scanned elevation angle (min equals
        max) yields no coverage (a zero-width ring) for an elevated target.
        """
        self.assertIsNone(compute_radar_ground_range_bounds(0.5, 0.5, 230000, 3048, 0))

    def test_compute_radar_beam_height_sanity_bound_at_max_range(self):
        """
        Sanity check (self-derived from the stated beam-height equation,
        not sourced from an external published chart) that NEXRAD's lowest
        (0.5 degree) tilt is several kilometers above ground by the time it
        reaches the conventional 230 km maximum range -- consistent with
        the well-known qualitative behavior (commonly cited as ~15,000-
        18,000 ft AGL) that NEXRAD's lowest tilt significantly overshoots
        low-level targets at long range.
        """
        height = compute_radar_beam_height(230000, 0.5)
        self.assertGreater(height, 3500)
        self.assertLess(height, 6500)

    def test_compute_terrain_elevation_angle_zero_at_station_height(self):
        """
        Test that a terrain point at exactly the station's own elevation
        and nonzero distance reads slightly below zero, due to the
        curvature-drop correction (a flat horizon appears to dip below
        local level at any positive distance).
        """
        angle = compute_terrain_elevation_angle(10000, 0, 0)
        self.assertLess(angle, 0)
        self.assertGreater(angle, -1)

    def test_compute_terrain_elevation_angle_zero_distance(self):
        """
        Test that a terrain point at zero distance but above the station
        elevation reads a 90 degree (straight up) elevation angle.
        """
        self.assertAlmostEqual(
            compute_terrain_elevation_angle(0, 100, 0), 90.0, delta=1e-6
        )

    def test_compute_terrain_elevation_angle_refraction(self):
        """
        Test that, without refraction (an effective Earth radius factor of
        1), the curvature drop is the geometric one, larger than with the
        default (4/3) refraction.
        """
        straight = compute_terrain_elevation_angle(50000, 0, 0, 1)
        self.assertAlmostEqual(
            straight,
            math.degrees(math.atan2(-(50000**2) / (2 * 6371008.8), 50000)),
            delta=1e-3,
        )
        self.assertLess(straight, compute_terrain_elevation_angle(50000, 0, 0))

    def test_compute_terrain_elevation_angle_consistent_with_beam_height(self):
        """
        Test that compute_terrain_elevation_angle agrees (to within the
        small-angle approximation it uses) with the exact beam-height
        model: for a beam at a shallow elevation angle, the height it
        reaches at a given range should be recovered as approximately the
        same elevation angle when fed back through the terrain-angle
        formula.
        """
        for elevation_angle in (0.1, 0.5, 1.0, 2.0):
            slant_range = 50000
            height = compute_radar_beam_height(slant_range, elevation_angle, 0)
            recovered = compute_terrain_elevation_angle(slant_range, height, 0)
            self.assertAlmostEqual(recovered, elevation_angle, delta=0.01)

    def test_compute_radar_ground_range_bounds_below_station_out_of_reach(self):
        """
        Test that a target below the station yields no coverage (None) if the
        lowest beam never descends to it, or only beyond max_range.
        """
        # a beam at -0.1 degrees descends about 13 m below the antenna
        self.assertIsNone(
            compute_radar_ground_range_bounds(-0.1, 19.5, 230000, 0, 1000)
        )
        self.assertIsNone(compute_radar_ground_range_bounds(-0.5, 19.5, 1000, 0, 100))
        self.assertIsNotNone(
            compute_radar_ground_range_bounds(-0.5, 19.5, 230000, 0, 100)
        )


class TestRadarFootprint(unittest.TestCase):
    """
    Unit tests for `compute_radar_footprint` and
    `compute_radar_footprint_profile`.
    """

    geod = Geod(ellps="WGS84")

    def get_area(self, footprint):
        """
        Gets the geodesic area (square meters) of a footprint.
        """
        return sum(
            abs(self.geod.geometry_area_perimeter(shapely.force_2d(part))[0])
            for part in shapely.get_parts(shapely.segmentize(footprint, 0.1))
        )

    def test_ranges_of_boundary(self):
        """
        Test that the boundary is at the ground range from the station.
        """
        for latitude in (0, 45, 60, 85):
            with self.subTest(latitude=latitude):
                footprint = compute_radar_footprint(20, latitude, 0, 230e3)
                points = shapely.get_coordinates(footprint)
                distance = self.geod.inv(
                    np.full(len(points), 20.0),
                    np.full(len(points), float(latitude)),
                    points[:, 0],
                    points[:, 1],
                )[2]
                np.testing.assert_allclose(distance, 230e3, atol=1e-2)

    def test_areas_at_any_latitude(self):
        """
        Test that disks and annuli have their areas near and at the poles, and
        across the antimeridian.
        """
        for longitude in (20, 179.9, -180):
            for latitude in (0, 60, 88.5, 89.5, 90, -89.5, -90):
                for inner in (0, 20e3, np.int64(20000)):
                    with self.subTest(
                        longitude=longitude, latitude=latitude, inner=inner
                    ):
                        footprint = compute_radar_footprint(
                            longitude, latitude, inner, 230e3
                        )
                        self.assertTrue(footprint.is_valid)
                        area = np.pi * (230e3**2 - float(inner) ** 2)
                        self.assertAlmostEqual(
                            self.get_area(footprint) / area, 1, delta=0.02
                        )

    def test_blocked_profile(self):
        """
        Test that a profile with fully blocked azimuths has a valid polygon of
        the others, without area if every one is blocked.
        """
        azimuths = np.arange(0, 360, 10)
        ranges = np.where(azimuths < 180, 100e3, 0)
        footprint = compute_radar_footprint_profile(0, 40, azimuths, ranges, 0)
        self.assertTrue(footprint.is_valid)
        self.assertAlmostEqual(
            self.get_area(footprint) / (np.pi * 100e3**2 / 2), 1, delta=0.1
        )
        blocked = compute_radar_footprint_profile(-97, 35, azimuths, 0 * ranges, 0)
        self.assertAlmostEqual(blocked.area, 0)

    def test_profile_inner_range_kinds(self):
        """
        Test that a uniform inner range may be a number or a numpy scalar or
        zero-dimensional array, and a profile of inner ranges an iterator.
        """
        azimuths = np.arange(0, 360, 10)
        outer = np.full(len(azimuths), 100e3)
        uniform = compute_radar_footprint_profile(0, 40, azimuths, outer, 20e3)
        for inner in (np.float64(20e3), np.asarray(20e3)):
            with self.subTest(inner=type(inner)):
                footprint = compute_radar_footprint_profile(
                    0, 40, azimuths, outer, inner
                )
                self.assertAlmostEqual(footprint.area, uniform.area)
        profile = compute_radar_footprint_profile(
            0, 40, azimuths, outer, np.full(len(azimuths), 20e3)
        )
        iterated = compute_radar_footprint_profile(
            0, 40, azimuths, outer, (20e3 for _ in azimuths)
        )
        self.assertAlmostEqual(iterated.area, profile.area)
