"""
Unit tests for tatc.tradespace.missions._event_views.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np

from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import (
    Attitude,
    CircularOrbit,
    ConicalInstrument,
    GeneralPerturbationsOrbit,
    Instrument,
    MolniyaOrbit,
    PointedInstrument,
    Satellite,
)
from tatc.tradespace.missions._event_views import get_views, release_orbit
from tatc.utils import compute_earth_central_angle

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
ORBIT = CircularOrbit(mean_altitude=600e3, inclination=70, epoch=START)


def _find_edges(instrument, latitude=35.0, attitude=None, min_elevation_angle=0.0):
    """The edges (kilometers) of the swaths of an instrument."""
    satellite = Satellite(
        name="Imager", orbit=ORBIT, instruments=[instrument], attitude=attitude
    )
    views = get_views(satellite, 0, latitude, START, min_elevation_angle)
    return [(view.low / 1e3, view.high / 1e3) for view in views]


def _point(**options):
    return PointedInstrument(
        **{
            "name": "Camera",
            "cross_track_field_of_view": 8,
            "along_track_field_of_view": 2,
            **options,
        }
    )


class TestGetViews(unittest.TestCase):
    def test_edges(self):
        # those of the places that `collect_observations` observes, of places spaced by
        # 0.1 degrees of longitude along the parallel of 35 degrees
        for instrument, attitude, low, high in (
            (_point(), None, -38, 38),
            (_point(roll_angle=30), None, 294, 406),
            (_point(roll_angle=-25, is_rectangular=True), None, -332, -232),
            (
                _point(cross_track_field_of_view=110, view_geometry="scan"),
                None,
                -960,
                955,
            ),
            (_point(roll_angle=30), Attitude(yaw_angle=180), -407, -298),
            (_point(), Attitude(roll_angle=-15), -207, -123),
            # only the part within the field of regard
            (
                _point(cross_track_field_of_view=40, roll_angle=20, field_of_regard=50),
                None,
                4,
                277,
            ),
            # by the roll angle of the latitude
            (
                _point(roll_angle_profile=[(0, 20), (90, 30), (180, 20), (270, 10)]),
                None,
                226,
                320,
            ),
            (
                ConicalInstrument(
                    name="Radiometer",
                    cone_angle=45,
                    along_track_field_of_view=2,
                    scan_center_azimuth=90,
                    scan_half_width=50,
                ),
                None,
                381,
                626,
            ),
            (Instrument(name="Camera", field_of_regard=40), None, -215, 217),
        ):
            with self.subTest(instrument=instrument, attitude=attitude):
                edges = _find_edges(instrument, attitude=attitude)
                self.assertEqual(len(edges), 1)
                np.testing.assert_allclose(edges[0], (low, high), atol=10)

    def test_directions(self):
        # a pitched view is offset differently northward and southward, by the turning
        # of the Earth
        edges = _find_edges(_point(roll_angle=20, pitch_angle=20))
        np.testing.assert_allclose(edges, [(186, 281), (162, 256)], atol=10)

    def test_out_of_view(self):
        self.assertEqual(_find_edges(_point(roll_angle=40, field_of_regard=30)), [])

    def test_min_elevation_angle(self):
        for instrument in (_point(cross_track_field_of_view=150), Instrument()):
            wide, narrow = (
                _find_edges(instrument, min_elevation_angle=angle)[0]
                for angle in (10, 60)
            )
            for edges, angle in ((wide, 10), (narrow, 60)):
                expected = math.radians(compute_earth_central_angle(600e3, angle))
                np.testing.assert_allclose(
                    edges,
                    np.array([-1, 1]) * expected * EARTH_MEAN_RADIUS / 1e3,
                    atol=8,
                )


class TestReleaseOrbit(unittest.TestCase):
    def _compare(self, element, days, **options):
        """The distances (kilometers) between an orbit and its release."""
        orbit = GeneralPerturbationsOrbit(elements=[element], **options)
        start = START + timedelta(days=days)
        times = [start + timedelta(hours=hours) for hours in (0, 24, 144)]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            released = release_orbit(orbit, start)
            self.assertTrue(released.remove_drag)
            self.assertIsNone(released.repeat_cycle)
            tracks = [
                item.get_orbit_track(times).position.km for item in (orbit, released)
            ]
        return np.linalg.norm(tracks[0] - tracks[1], axis=0)

    def test_drag(self):
        element = ORBIT.to_gp_orbit().elements[0]
        for update, days in (
            ({"bstar": 3e-4}, 90),
            ({"bstar": 3e-4}, 700),
            ({"bstar": 3e-4, "eccentricity": 0.009, "arg_of_pericenter": 70.0}, 90),
        ):
            distances = self._compare(element.model_copy(update=update), days)
            self.assertLess(distances[0], 2)
            self.assertLess(distances[1], 5)
            self.assertLess(distances[2], 100)

    def test_repeat_cycle(self):
        element = ORBIT.to_gp_orbit().elements[0]
        distances = self._compare(
            element, 200, remove_drag=True, repeat_cycle=timedelta(days=10)
        )
        self.assertLess(distances.max(), 60)

    def test_later_elements(self):
        # those of the time are followed, not those recorded later
        element = ORBIT.to_gp_orbit().elements[0]
        later = element.model_copy(update={"epoch": START + timedelta(days=9)})
        orbit = GeneralPerturbationsOrbit(elements=[element, later], remove_drag=True)
        released = release_orbit(orbit, START + timedelta(days=2))
        self.assertEqual(released.elements, [element])

    def test_unchanged(self):
        # an orbit without drag, and one from which no maneuver can be planned
        molniya = MolniyaOrbit(epoch=START, perigee_altitude=600e3)
        for orbit in (ORBIT, molniya):
            self.assertIs(release_orbit(orbit, START), orbit)
