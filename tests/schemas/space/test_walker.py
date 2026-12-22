"""
Unit tests for the WalkerConstellation schema.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np
from pydantic import ValidationError

from tatc.schemas import CircularOrbit, WalkerConstellation, WalkerDistribution


class TestWalkerConstellation(unittest.TestCase):
    """
    Unit tests for the WalkerConstellation schema.
    """

    def setUp(self):
        self.d420_data = {
            "name": "Test Constellation",
            "configuration": "delta",
            "orbit": {
                "mean_altitude": "400000",
                "inclination": 51.6,
                "right_ascension_ascending_node": 180,
                "true_anomaly": 180,
            },
            "instruments": [{"name": "Test Instrument", "field_of_regard": 25.0}],
            "number_satellites": 4,
            "number_planes": 2,
            "relative_spacing": 0,
        }
        self.d420_con = WalkerConstellation(**self.d420_data)
        self.s420_data = {
            "name": "Test Constellation",
            "configuration": "star",
            "orbit": {
                "mean_altitude": "400000",
                "inclination": 51.6,
                "right_ascension_ascending_node": 180,
                "true_anomaly": 180,
            },
            "instruments": [{"name": "Test Instrument", "field_of_regard": 25.0}],
            "number_satellites": 4,
            "number_planes": 2,
            "relative_spacing": 0,
        }
        self.s420_con = WalkerConstellation(**self.s420_data)
        # 24/3/1 Walker delta and star constellations
        self.d2431_con = WalkerConstellation(
            **{
                **self.d420_data,
                "number_satellites": 24,
                "number_planes": 3,
                "relative_spacing": 1,
            }
        )
        self.s2431_con = WalkerConstellation(
            **{
                **self.s420_data,
                "number_satellites": 24,
                "number_planes": 3,
                "relative_spacing": 1,
            }
        )

    def normalize_angle(self, angle):
        """
        Normalize an angle to the range [0, 360) degrees.
        """
        return np.mod(360 + angle, 360)

    def test_invalid_planes(self):
        """
        Test that the WalkerConstellation schema raises a ValidationError when the number of planes is invalid.
        """
        bad_data = {
            "name": "Test Constellation",
            "configuration": "delta",
            "orbit": {
                "mean_altitude": "400000",
                "inclination": 51.6,
                "right_ascension_ascending_node": 180,
                "true_anomaly": 180,
            },
            "instruments": [{"name": "Test Instrument", "field_of_regard": 25.0}],
            "number_satellites": 5,
            "number_planes": 6,
            "relative_spacing": 1,
        }
        with self.assertRaises(ValidationError):
            WalkerConstellation(**bad_data)

    def test_invalid_relative_spacing(self):
        """
        Test that the WalkerConstellation schema raises a ValidationError when the relative spacing is invalid.
        """
        bad_data = {
            "name": "Test Constellation",
            "configuration": "delta",
            "orbit": {
                "mean_altitude": "400000",
                "inclination": 51.6,
                "right_ascension_ascending_node": 180,
                "true_anomaly": 180,
            },
            "instruments": [{"name": "Test Instrument", "field_of_regard": 25.0}],
            "number_satellites": 5,
            "number_planes": 2,
            "relative_spacing": 5,
        }
        with self.assertRaises(ValidationError):
            WalkerConstellation(**bad_data)

    def test_number_planes_equal_to_number_satellites_is_valid(self):
        """
        Test that number_planes equal to number_satellites (the boundary
        of number_planes_le_number_satellites) is valid, not rejected.
        """
        con = WalkerConstellation(**{**self.d420_data, "number_planes": 4})
        self.assertEqual(con.number_planes, 4)

    def test_relative_spacing_equal_to_number_planes_minus_one_is_valid(self):
        """
        Test that relative_spacing equal to number_planes - 1 (the
        boundary of relative_spacing_lt_number_planes) is valid, not
        rejected.
        """
        con = WalkerConstellation(**{**self.d420_data, "relative_spacing": 1})
        self.assertEqual(con.relative_spacing, 1)

    def test_get_delta_mean_anomaly_within_planes(self):
        """
        Test that the delta mean anomaly within planes spreads a plane's
        satellites evenly around it: 360 / (t / p) degrees in Walker t/p/f
        notation.
        """
        # 4/2/0: 4 / 2 = 2 satellites per plane, 360 / 2 = 180 deg apart
        self.assertAlmostEqual(
            self.d420_con.get_delta_mean_anomaly_within_planes(), 180
        )
        self.assertAlmostEqual(
            self.s420_con.get_delta_mean_anomaly_within_planes(), 180
        )
        # 24/3/1: 24 / 3 = 8 satellites per plane, 360 / 8 = 45 deg apart
        self.assertAlmostEqual(
            self.d2431_con.get_delta_mean_anomaly_within_planes(), 45
        )
        self.assertAlmostEqual(
            self.s2431_con.get_delta_mean_anomaly_within_planes(), 45
        )

    def test_get_delta_mean_anomaly_between_planes(self):
        """
        Test that the delta mean anomaly between planes is the Walker phase
        offset: f * 360 / t degrees in Walker t/p/f notation.
        """
        # 4/2/0: no phase offset
        self.assertAlmostEqual(self.d420_con.get_delta_mean_anomaly_between_planes(), 0)
        # 4/2/1: 1 * 360 / 4 = 90 deg
        self.assertAlmostEqual(
            WalkerConstellation(
                **{**self.d420_data, "relative_spacing": 1}
            ).get_delta_mean_anomaly_between_planes(),
            90,
        )
        # 24/3/1: 1 * 360 / 24 = 15 deg
        self.assertAlmostEqual(
            self.d2431_con.get_delta_mean_anomaly_between_planes(), 15
        )
        self.assertAlmostEqual(
            self.s2431_con.get_delta_mean_anomaly_between_planes(), 15
        )

    def test_get_delta_raan_between_planes(self):
        """
        Test that the planes of a delta configuration span 360 degrees of
        right ascension (360 / p apart) and those of a star configuration
        180 degrees (180 / p apart).
        """
        self.assertAlmostEqual(self.d2431_con.get_delta_raan_between_planes(), 120)
        self.assertAlmostEqual(self.s2431_con.get_delta_raan_between_planes(), 60)

    def test_seam_spacing_defaults_to_equal_spacing(self):
        """
        Test that, by default, star planes are spaced equally, including
        across the seam, and a delta configuration reports its plane spacing.
        """
        self.assertIsNone(self.s420_con.seam_spacing)
        self.assertAlmostEqual(self.s420_con.get_seam_spacing(), 90)
        self.assertAlmostEqual(self.d420_con.get_seam_spacing(), 180)

    def test_seam_spacing_iridium(self):
        """
        Test that a seam spacing narrows the seam and widens the spacing
        between co-rotating planes so that the planes span 180 degrees, as
        for Iridium (six planes 31.6 degrees apart with a 22 degree seam).
        """
        con = WalkerConstellation(
            name="Iridium",
            configuration="star",
            orbit=CircularOrbit(altitude=780000, inclination=86.4),
            number_satellites=66,
            number_planes=6,
            relative_spacing=3,
            seam_spacing=22,
        )
        self.assertAlmostEqual(con.get_delta_raan_between_planes(), 31.6)
        self.assertAlmostEqual(con.get_seam_spacing(), 22)
        members = con.generate_members()
        raan = sorted(
            {round(m.orbit.right_ascension_ascending_node, 6) for m in members}
        )
        np.testing.assert_allclose(np.diff(raan), 31.6)
        # the seam is between the last plane's ascending node and the
        # first plane's descending node (180 degrees from its ascending node)
        self.assertAlmostEqual(raan[0] + 180 - raan[-1], 22)

    def test_seam_spacing_single_plane(self):
        """
        Test that a seam spacing has no effect for a single plane.
        """
        con = WalkerConstellation(**{**self.s420_data, "number_planes": 1})
        con_seam = WalkerConstellation(
            **{**self.s420_data, "number_planes": 1, "seam_spacing": 20}
        )
        self.assertEqual(
            [m.orbit for m in con.generate_members()],
            [m.orbit for m in con_seam.generate_members()],
        )

    def test_seam_spacing_requires_star(self):
        """
        Test that a seam spacing is rejected for a delta configuration.
        """
        with self.assertRaises(ValidationError):
            WalkerConstellation(**self.d420_data, seam_spacing=20)

    def test_seam_spacing_bounds(self):
        """
        Test that a seam spacing must be between 0 and 180 degrees.
        """
        for value in (0, 180, -10):
            with self.assertRaises(ValidationError):
                WalkerConstellation(**self.s420_data, seam_spacing=value)

    def helper_test_generate_members(self, constellation, expected):
        """
        Helper function to test that the WalkerConstellation schema correctly
        generates constellation members with the specified parameters: each
        member's (mean anomaly, right ascension of ascending node), in
        degrees, as expected.
        """
        members = constellation.generate_members()
        self.assertEqual(len(members), len(expected))
        for member, (mean_anomaly, raan) in zip(members, expected):
            self.assertAlmostEqual(
                (member.orbit.get_mean_anomaly() - mean_anomaly + 180) % 360 - 180,
                0,
                delta=0.001,
            )
            self.assertAlmostEqual(
                (member.orbit.right_ascension_ascending_node - raan + 180) % 360 - 180,
                0,
                delta=0.001,
            )

    @staticmethod
    def expected_2431(plane_spacing):
        """
        Expected (mean anomaly, RAAN) of the members of a 24/3/1 Walker
        constellation led by a circular orbit at 180 deg true (= mean)
        anomaly and 180 deg RAAN: satellite s (0-7) of plane j (0-2) at mean
        anomaly 180 + 45 s + 15 j (8 per plane 360 / 8 = 45 deg apart, and
        a phase offset of f * 360 / t = 1 * 360 / 24 = 15 deg per plane) and
        RAAN 180 + j times the plane spacing.
        """
        return [
            (180 + 45 * s + 15 * j, 180 + plane_spacing * j)
            for j in range(3)
            for s in range(8)
        ]

    def test_generate_members_delta(self):
        """
        Test that the WalkerConstellation schema correctly generates
        constellation members for delta configuration with circular orbit:
        planes 360 / 3 = 120 deg apart.
        """
        self.helper_test_generate_members(self.d2431_con, self.expected_2431(120))

    def test_generate_members_star(self):
        """
        Test that the WalkerConstellation schema correctly generates
        constellation members for star configuration with circular orbit:
        planes 180 / 3 = 60 deg apart.
        """
        self.helper_test_generate_members(self.s2431_con, self.expected_2431(60))

    def test_generate_members_first_satellite_matches_lead_orbit(self):
        """
        Test that the first generated member (index 0, zero mean anomaly
        and RAAN offset) matches the constellation's own lead orbit.
        """
        members = self.d420_con.generate_members()
        self.assertEqual(members[0].orbit, CircularOrbit(**self.d420_data["orbit"]))

    def test_generate_members_instruments_independent_per_satellite(self):
        """
        Test that each generated member gets its own deep-copied
        instruments list, not one shared (aliased) across members or with
        the constellation itself: mutating one member's instrument must
        not affect another member's or the constellation's.
        """
        members = self.d420_con.generate_members()
        self.assertIsNot(members[0].instruments, members[1].instruments)
        self.assertIsNot(members[0].instruments, self.d420_con.instruments)
        members[0].instruments[0].name = "Renamed"
        self.assertEqual(members[1].instruments[0].name, "Test Instrument")
        self.assertEqual(self.d420_con.instruments[0].name, "Test Instrument")

    def test_generate_members_uneven_plane_distribution(self):
        """
        Test the documented "(max) number of satellites per plane"
        generalization beyond the strict Walker definition: when
        number_satellites does not divide evenly by number_planes,
        get_satellites_per_plane() ceils, so some planes get fewer
        satellites than others (5 satellites / 2 planes -> 3 + 2, not a
        ValidationError), and every plane shares the same mean-anomaly
        slot spacing (360 / 3 degrees here) rather than each plane
        re-spreading its own satellites evenly across the full 360
        degrees. The under-full plane's satellites are therefore
        clustered within a portion of the plane, not evenly spaced
        around it.
        """
        con = WalkerConstellation(**{**self.d420_data, "number_satellites": 5})
        self.assertEqual(con.get_satellites_per_plane(), 3)
        members = con.generate_members()
        self.assertEqual(len(members), 5)
        plane_0 = [m.orbit.right_ascension_ascending_node for m in members[0:3]]
        plane_1 = [m.orbit.right_ascension_ascending_node for m in members[3:5]]
        self.assertEqual(len(set(plane_0)), 1)
        self.assertEqual(len(set(plane_1)), 1)
        self.assertNotEqual(plane_0[0], plane_1[0])
        # plane 1's 2 satellites are spaced by a full plane's slot spacing
        # (120 degrees, the same as within plane 0), not by 180 degrees
        # (360 / 2, which would evenly spread only 2 satellites)
        self.assertAlmostEqual(
            self.normalize_angle(
                members[4].orbit.get_mean_anomaly()
                - members[3].orbit.get_mean_anomaly()
            ),
            con.get_delta_mean_anomaly_within_planes(),
            delta=0.001,
        )
        self.assertNotAlmostEqual(
            self.normalize_angle(
                members[4].orbit.get_mean_anomaly()
                - members[3].orbit.get_mean_anomaly()
            ),
            180.0,
            delta=0.001,
        )

    def test_invalid_distribution(self):
        """
        Test that an unknown distribution raises a ValidationError.
        """
        with self.assertRaises(ValidationError):
            WalkerConstellation(**{**self.d420_data, "distribution": "even"})

    def test_distribution_round_trip(self):
        """
        Test that satellites fill planes by default, and that the distribution
        is kept in serialized constellations.
        """
        self.assertEqual(self.d420_con.distribution, WalkerDistribution.FILL)
        con = WalkerConstellation(**{**self.d420_data, "distribution": "spread"})
        self.assertEqual(
            WalkerConstellation.model_validate_json(con.model_dump_json()), con
        )

    def test_generate_members_distribution(self):
        """
        Test that satellites that do not divide evenly among the planes are
        in every plane, with one more in the first planes, if spread, and fill
        each plane before the next if not, for both configurations.
        """
        for configuration in ("delta", "star"):
            for satellites, planes, distribution, expected in (
                (5, 4, "spread", [2, 1, 1, 1]),
                (5, 4, "fill", [2, 2, 1, 0]),
                (10, 4, "spread", [3, 3, 2, 2]),
                (10, 4, "fill", [3, 3, 3, 1]),
                (9, 7, "spread", [2, 2, 1, 1, 1, 1, 1]),
                (9, 7, "fill", [2, 2, 2, 2, 1, 0, 0]),
                (5, 5, "spread", [1, 1, 1, 1, 1]),
                (5, 5, "fill", [1, 1, 1, 1, 1]),
                (8, 4, "spread", [2, 2, 2, 2]),
                (8, 4, "fill", [2, 2, 2, 2]),
            ):
                with self.subTest(
                    configuration,
                    satellites=satellites,
                    planes=planes,
                    distribution=distribution,
                ):
                    con = WalkerConstellation(
                        **{
                            **self.d420_data,
                            "configuration": configuration,
                            "number_satellites": satellites,
                            "number_planes": planes,
                            "relative_spacing": 1,
                            "distribution": distribution,
                        }
                    )
                    self.assertEqual(con.get_plane_sizes(), expected)
                    members = con.generate_members()
                    self.assertEqual(len({m.name for m in members}), satellites)
                    lead = con.orbit
                    slots = [
                        (plane, index)
                        for plane, count in enumerate(expected)
                        for index in range(count)
                    ]
                    self.assertEqual(len(members), len(slots))
                    for member, (plane, index) in zip(members, slots):
                        node = member.orbit.right_ascension_ascending_node
                        self.assertAlmostEqual(
                            self.normalize_angle(
                                node - lead.right_ascension_ascending_node
                            ),
                            plane * con.get_delta_raan_between_planes(),
                            places=6,
                        )
                        shift = (
                            member.orbit.get_mean_anomaly()
                            - lead.get_mean_anomaly()
                            - index * con.get_delta_mean_anomaly_within_planes()
                            - plane * con.get_delta_mean_anomaly_between_planes()
                        )
                        self.assertAlmostEqual((shift + 180) % 360 - 180, 0, places=6)
