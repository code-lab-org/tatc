"""
Unit tests for the SOCConstellation schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
from datetime import datetime, timezone

import numpy as np
from pydantic import ValidationError

from tatc.constants import EARTH_EQUATORIAL_RADIUS, EARTH_MEAN_RADIUS
from tatc.schemas import CircularOrbit, SOCConstellation
from tatc.utils import field_of_regard_to_swath_width


def iridium_swath_width(altitude=780000, min_elevation_angle=8.2):
    """
    Footprint diameter (m) above a minimum elevation angle from an altitude.
    """
    eta = math.degrees(
        math.asin(
            EARTH_MEAN_RADIUS
            / (EARTH_MEAN_RADIUS + altitude)
            * math.cos(math.radians(min_elevation_angle))
        )
    )
    return 2 * math.radians(90 - min_elevation_angle - eta) * EARTH_MEAN_RADIUS


def plane_angle(inclination, right_ascension):
    """
    Angle (degrees) between circular orbit planes of an inclination whose
    right ascensions differ by `right_ascension` (degrees).
    """
    return 2 * math.degrees(
        math.asin(
            math.sin(math.radians(inclination))
            * math.sin(math.radians(right_ascension / 2))
        )
    )


def street_half_width(gamma, satellites_per_plane):
    """
    Half width (degrees) of the street of a plane of footprints of Earth
    central angle `gamma` (degrees).
    """
    return math.degrees(
        math.acos(
            math.cos(math.radians(gamma)) / math.cos(math.pi / satellites_per_plane)
        )
    )


def coverage_shortfall(constellation, offset=None, points=20000, steps=12):
    """
    The largest Earth central angle (degrees) by which a point of a sphere is
    farther from the nearest satellite of a polar design than its footprint,
    at instants spanning the in-plane spacing (by which the pattern repeats):
    positive if the design does not cover continuously.
    """
    s, p, spacing, _ = constellation.get_polar_design()
    offset = constellation.get_polar_phase_offset() if offset is None else offset
    inclination = math.radians(constellation.orbit.get_inclination())
    k = np.arange(points) + 0.5
    z = 1 - 2 * k / points
    theta = np.pi * (1 + 5**0.5) * k
    grid = np.c_[
        np.sqrt(1 - z**2) * np.cos(theta), np.sqrt(1 - z**2) * np.sin(theta), z
    ]
    node = np.radians(np.repeat(np.arange(p) * spacing, s))
    phase = np.tile(np.arange(s) * 360 / s, p) + np.repeat(np.arange(p) * offset, s)
    shortfall = -math.inf
    for t in np.linspace(0, 360 / s, steps, endpoint=False):
        u = np.radians(phase + t)
        satellites = np.c_[
            np.cos(node) * np.cos(u) - np.sin(node) * np.cos(inclination) * np.sin(u),
            np.sin(node) * np.cos(u) + np.cos(node) * np.cos(inclination) * np.sin(u),
            np.sin(inclination) * np.sin(u),
        ]
        # the nearest satellite has the largest cosine of its angle to a point
        nearest = (grid @ satellites.T).max(axis=1)
        farthest = math.degrees(math.acos(np.clip(nearest.min(), -1, 1)))
        shortfall = max(
            shortfall, farthest - constellation.get_equatorial_footprint_angle()
        )
    return shortfall


class TestSOCConstellation(unittest.TestCase):
    """
    Unit tests for the SOCConstellation schema.
    """

    def setUp(self):
        self.d420_data = {
            "name": "Test Constellation",
            "orbit": {
                "type": "circular",
                "mean_altitude": 780000,
                "inclination": 86.4,
                "epoch": "2000-01-01T00:00:00Z",
            },
            "instruments": [{"name": "Test Instrument", "field_of_regard": 150.0}],
            "swath_width": field_of_regard_to_swath_width(
                altitude=780000, field_of_regard=150
            ),
            "packing_distance": 1,
        }
        self.d420_con = SOCConstellation(**self.d420_data)
        # the same constellation with the Walker delta pattern
        self.d420_delta = SOCConstellation(**self.d420_data, polar=False)
        self.iridium = SOCConstellation(
            name="Iridium",
            orbit=CircularOrbit(mean_altitude=780000, inclination=86.4),
            swath_width=iridium_swath_width(),
            packing_distance=1,
        )
        # Iridium's footprints in polar and sun-synchronous orbits
        self.iridium_polar = self.iridium.model_copy(
            update={"orbit": CircularOrbit(mean_altitude=780000, inclination=90)}
        )
        self.iridium_sso = self.iridium.model_copy(
            update={"orbit": CircularOrbit(mean_altitude=780000, inclination=98.6)}
        )

    def test_get_num_satellites(self):
        """
        Test that the SOCConstellation schema correctly calculates the number of satellites.
        """
        for con in (self.d420_con, self.d420_delta):
            self.assertEqual(
                len(con.generate_members()),
                con.get_satellites_per_plane() * con.get_number_planes(),
            )

    def test_swath_width_must_be_positive(self):
        """
        Test that swath_width must be positive.
        """
        with self.assertRaises(ValidationError):
            SOCConstellation(**{**self.d420_data, "swath_width": 0})

    def test_packing_distance_bounds(self):
        """
        Test that packing_distance must be in (0, 1]: values above 1 would
        space footprint centers farther apart than the hexagonal covering lattice,
        leaving gaps and violating the continuous "streets of coverage"
        design goal.
        """
        SOCConstellation(**{**self.d420_data, "packing_distance": 1.0})
        with self.assertRaises(ValidationError):
            SOCConstellation(**{**self.d420_data, "packing_distance": 0})
        with self.assertRaises(ValidationError):
            SOCConstellation(**{**self.d420_data, "packing_distance": 1.1})

    def test_generate_walker_covering_lattice(self):
        """
        Test that, with a packing distance of 1, the Walker delta pattern
        places footprints on the hexagonal covering lattice: adjacent
        footprints along each plane are sqrt(3) footprint radii apart (so they
        overlap) and adjacent planes 1.5 footprint radii apart.
        """
        walker = self.d420_delta.generate_walker()
        r_foot = EARTH_MEAN_RADIUS * math.sin(
            math.radians(self.d420_delta.get_footprint_angle())
        )
        gamma_f = 2 * math.asin(math.sqrt(3) / 2 * r_foot / EARTH_MEAN_RADIUS)
        gamma_p = 2 * math.asin(0.75 * r_foot / EARTH_MEAN_RADIUS)
        self.assertEqual(
            self.d420_delta.get_satellites_per_plane(),
            math.ceil(2 * math.pi / gamma_f),
        )
        self.assertEqual(walker.number_planes, math.ceil(2 * math.pi / gamma_p))
        # the in-plane spacing is narrower than the footprint diameter
        self.assertLess(
            walker.get_delta_mean_anomaly_within_planes(),
            2 * self.d420_delta.get_footprint_angle(),
        )

    def test_generate_members_inclined_continuous_coverage(self):
        """
        Test that, with a packing distance of 1, the Walker delta pattern
        covers every point between the latitudes reached by the edges of the
        footprints. This is a regression test for footprints that only touched
        along each plane (the hexagonal lattice of touching circles), which
        left about 0.05% of this band uncovered.
        """
        con = SOCConstellation(
            name="SOC",
            orbit=CircularOrbit(
                altitude=800000,
                inclination=70,
                epoch=datetime(2000, 1, 1, tzinfo=timezone.utc),
            ),
            swath_width=2500000,
            packing_distance=1,
        )
        footprint = math.radians(con.get_footprint_angle())
        positions = np.array(
            [
                member.orbit.to_gp_orbit().get_orbit_track(con.orbit.epoch).position.m
                for member in con.generate_members()
            ]
        )
        positions /= np.linalg.norm(positions, axis=1, keepdims=True)
        band = math.radians(70) - footprint
        lat, lon = np.meshgrid(
            np.linspace(-band, band, 121), np.radians(np.arange(0, 360, 0.5))
        )
        points = np.stack(
            [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)],
            axis=-1,
        ).reshape(-1, 3)
        self.assertTrue(
            np.all((points @ positions.T).max(axis=1) >= math.cos(footprint))
        )

    def test_generate_walker_planes_are_hex_offset(self):
        """
        Test that adjacent planes are offset by half a within-plane
        satellite spacing, realizing the staggered hexagonal packing
        implied by the hexagonal lattice row spacing (cf. Eq. 24 in Anderson
        et al. 2022) rather than a plain rectangular grid of planes. This is a
        regression test for a bug where the generated WalkerConstellation
        left relative_spacing at its default of 0 (no offset).
        """
        walker = self.d420_delta.generate_walker()
        self.assertEqual(
            walker.get_delta_mean_anomaly_between_planes(),
            walker.get_delta_mean_anomaly_within_planes() / 2,
        )

    def test_is_polar(self):
        """
        Test that the polar pattern is used by default for near-polar
        orbits (inclination within 10 degrees of 90 degrees), and can be
        forced on or off.
        """
        self.assertTrue(self.d420_con.is_polar())
        self.assertFalse(self.d420_delta.is_polar())
        for inclination, polar in [
            (53, False),
            (79.9, False),
            (80, True),
            (98.6, True),
            (100.1, False),
        ]:
            orbit = {**self.d420_data["orbit"], "inclination": inclination}
            con = SOCConstellation(**{**self.d420_data, "orbit": orbit})
            self.assertEqual(con.is_polar(), polar, inclination)
        orbit = {**self.d420_data["orbit"], "inclination": 53}
        self.assertTrue(
            SOCConstellation(
                **{**self.d420_data, "orbit": orbit, "polar": True}
            ).is_polar()
        )

    def test_equatorial_footprint_angle(self):
        """
        Test that the footprint over the equator is that of the field of regard
        (of the minimum elevation angle at the mean altitude) seen from the
        orbit's radius over a sphere of the equatorial radius: about 0.43
        degrees of Earth central angle smaller than at the mean radius.
        """
        altitude, elevation = 780000, math.radians(8.2)
        radius = EARTH_MEAN_RADIUS + altitude
        nadir = math.asin(EARTH_MEAN_RADIUS / radius * math.cos(elevation))

        def off_nadir(central):
            # off-nadir angle of a point at an Earth central angle (radians)
            return math.atan2(
                EARTH_EQUATORIAL_RADIUS * math.sin(central),
                radius - EARTH_EQUATORIAL_RADIUS * math.cos(central),
            )

        low, high = 0.0, math.radians(30)
        for _ in range(60):
            middle = (low + high) / 2
            low, high = (middle, high) if off_nadir(middle) < nadir else (low, middle)
        self.assertAlmostEqual(
            self.iridium.get_equatorial_footprint_angle(), math.degrees(low), places=6
        )
        self.assertAlmostEqual(
            self.iridium.get_footprint_angle()
            - self.iridium.get_equatorial_footprint_angle(),
            0.43,
            delta=0.01,
        )

    def test_polar_design_iridium(self):
        """
        Test that the polar design for Iridium's altitude (780 km) and
        minimum elevation angle (8.2 degrees) has 6 planes of 12 satellites in
        polar orbits and at Iridium's inclination (86.4 degrees), spanning 180
        degrees in polar orbits: Iridium's 6 planes of 11, which Adams and
        Rider's theory gives for footprints at the mean radius, leave the
        streets of the smaller footprints over the equator too far apart.
        """
        satellites_per_plane, number_planes, spacing, seam = (
            self.iridium_polar.get_polar_design()
        )
        self.assertEqual((satellites_per_plane, number_planes), (12, 6))
        self.assertAlmostEqual((number_planes - 1) * spacing + seam, 180)
        self.assertEqual(self.iridium_polar.get_satellites_per_plane(), 12)
        self.assertEqual(self.iridium_polar.get_number_planes(), 6)
        self.assertEqual(self.iridium.get_polar_design()[:2], (12, 6))
        for gamma, planes in [
            (self.iridium_polar.get_footprint_angle(), 6),
            (self.iridium_polar.get_equatorial_footprint_angle(), 7),
        ]:
            c = street_half_width(gamma, 11)
            self.assertEqual(1 + math.ceil((180 - 2 * c) / (gamma + c)), planes)

    def test_polar_design_satisfies_coverage_conditions(self):
        """
        Test that the polar design's planes are no farther apart than the
        maxima for continuous coverage (gamma + c for co-rotating planes and
        2c across the seam), measured by the angles between the planes, and
        (for polar orbits) that no design with fewer satellites satisfies them.
        """
        for con in (self.iridium_polar, self.iridium, self.iridium_sso):
            inclination = con.orbit.get_inclination()
            gamma = con.get_equatorial_footprint_angle()
            s, p, spacing, seam = con.get_polar_design()
            c = street_half_width(gamma, s)
            self.assertLessEqual(plane_angle(inclination, spacing), gamma + c + 1e-9)
            self.assertLessEqual(seam, 2 * c)
            self.assertAlmostEqual(
                180 - plane_angle(inclination, (p - 1) * spacing), seam
            )
        gamma = self.iridium_polar.get_equatorial_footprint_angle()
        s, p, _, _ = self.iridium_polar.get_polar_design()
        for s_other in range(math.floor(180 / gamma) + 1, 40):
            c_other = street_half_width(gamma, s_other)
            p_other = 1 + math.ceil((180 - 2 * c_other) / (gamma + c_other) - 1e-9)
            self.assertGreaterEqual(s_other * p_other, s * p)

    def test_polar_design_covers_continuously(self):
        """
        Test that polar designs cover a sphere of the equatorial radius at all
        times (to the accuracy of the scaled design), and that, at a
        sun-synchronous inclination (98.6 degrees at 780 km),
        offsetting adjacent planes by only half the in-plane spacing leaves
        gaps between co-rotating planes.
        """
        for con in (self.iridium_polar, self.iridium, self.iridium_sso):
            self.assertLess(coverage_shortfall(con), 1e-6)
        s = self.iridium_sso.get_satellites_per_plane()
        naive = coverage_shortfall(self.iridium_sso, 180 / s, points=60000, steps=24)
        self.assertGreater(naive, 0.01)

    def test_polar_design_seam_too_wide(self):
        """
        Test that footprints too small to cover the seam at a near-polar
        inclination (2 |i - 90| degrees wide at least) raise an error for the
        polar pattern and choose the Walker delta pattern by default (as for
        the traditional shell of Anderson et al. (2022): 520 km, 50 degrees
        minimum elevation angle, 97.6 degrees inclination).
        """
        shell = SOCConstellation(
            name="Shell",
            orbit=CircularOrbit(mean_altitude=520000, inclination=97.6),
            swath_width=iridium_swath_width(520000, 50),
            packing_distance=1,
        )
        self.assertFalse(shell.is_polar())
        with self.assertRaises(ValueError):
            shell.get_polar_design()
        with self.assertRaises(ValueError):
            shell.model_copy(update={"polar": True}).generate_members()
        polar = shell.model_copy(
            update={"orbit": CircularOrbit(mean_altitude=520000, inclination=90)}
        )
        self.assertTrue(polar.is_polar())

    def test_polar_packing_distance_adds_margin(self):
        """
        Test that a packing distance below 1 reduces the effective footprint
        of the polar design, requiring more satellites.
        """
        margin = self.iridium.model_copy(update={"packing_distance": 0.9})
        self.assertGreater(
            margin.get_satellites_per_plane() * margin.get_number_planes(), 72
        )

    def test_polar_generate_members(self):
        """
        Test that polar members occupy planes spaced by the co-rotating
        spacing, with adjacent planes offset by half the in-plane spacing.
        """
        members = self.iridium_polar.generate_members()
        self.assertEqual(len(members), 72)
        _, _, spacing, _ = self.iridium_polar.get_polar_design()
        raan = [m.orbit.right_ascension_ascending_node for m in members]
        anomaly = [m.orbit.true_anomaly for m in members]
        for plane in range(6):
            self.assertAlmostEqual(raan[12 * plane], plane * spacing, places=6)
            self.assertAlmostEqual(
                (anomaly[12 * plane] - plane * 180 / 12 + 180) % 360 - 180, 0, places=6
            )
        self.assertAlmostEqual(anomaly[1] - anomaly[0], 360 / 12, places=6)

    def test_polar_phase_offset(self):
        """
        Test that adjacent co-rotating planes are offset by half the in-plane
        spacing, plus, for near-polar inclinations, the difference of the
        arguments of latitude of the points at which they are farthest apart.
        """
        self.assertAlmostEqual(self.iridium_polar.get_polar_phase_offset(), 180 / 12)
        for con in (self.iridium, self.iridium_sso):
            s, _, spacing, _ = con.get_polar_design()
            inclination = math.radians(con.orbit.get_inclination())
            # argument of latitude of the line of intersection of the planes
            node = math.degrees(
                math.atan2(
                    1 / math.tan(math.radians(spacing / 2)), -math.cos(inclination)
                )
            )
            # the planes are farthest apart 90 degrees from their intersection,
            # at arguments of latitude node - 90 (first) and 90 - node (second)
            self.assertAlmostEqual(
                con.get_polar_phase_offset(), 180 / s + (90 - node) - (node - 90)
            )
            members = con.generate_members()
            self.assertAlmostEqual(
                (
                    members[s].orbit.true_anomaly
                    - members[0].orbit.true_anomaly
                    - con.get_polar_phase_offset()
                    + 180
                )
                % 360
                - 180,
                0,
                places=6,
            )

    def test_polar_generate_walker_raises(self):
        """
        Test that a polar design, whose planes are unequally spaced, cannot
        be generated as a Walker constellation.
        """
        with self.assertRaises(ValueError):
            self.iridium.generate_walker()


class TestMinElevationAngle(unittest.TestCase):
    """
    Unit tests for streets of coverage given a minimum elevation angle.
    """

    def test_swath_of_elevation(self):
        """The swath width follows from the minimum elevation angle at the mean
        altitude, survives writing and reading, and conflicts are rejected."""
        orbit = CircularOrbit(altitude=780000, inclination=86.4)
        given = SOCConstellation(
            name="iridium", orbit=orbit, min_elevation_angle=8.2, packing_distance=1
        )
        self.assertAlmostEqual(given.swath_width, iridium_swath_width(), delta=1)
        read = SOCConstellation.model_validate_json(given.model_dump_json())
        self.assertEqual(read.swath_width, given.swath_width)
        with self.assertRaises(ValidationError):
            SOCConstellation(
                name="x",
                orbit=orbit,
                min_elevation_angle=8.2,
                swath_width=1e6,
                packing_distance=1,
            )
        with self.assertRaises(ValidationError):
            SOCConstellation(name="x", orbit=orbit, packing_distance=1)
