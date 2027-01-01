"""
Unit tests for tatc.tradespace.missions.responses._views.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np
from shapely.geometry import Point as ShapelyPoint

from tatc.analysis import collect_observations
from tatc.constants import EARTH_MEAN_RADIUS
from tatc.schemas import (
    Attitude,
    CircularOrbit,
    ConicalInstrument,
    GeneralPerturbationsOrbit,
    Instrument,
    MolniyaOrbit,
    Point,
    PointedInstrument,
    Satellite,
)
from tatc.sizing import get_mean_elements
from tatc.sizing._ground_passes import Ground
from tatc.tradespace.missions.responses._views import get_views, release_orbit
from tatc.utils import compute_earth_central_angle

START = datetime(2026, 1, 1, tzinfo=timezone.utc)
ORBIT = CircularOrbit(mean_altitude=600e3, inclination=70, epoch=START)


def _find_edges(instrument, latitude=35.0, attitude=None, min_elevation_angle=0.0):
    """The edges (kilometers) of the swaths of an instrument."""
    satellite = Satellite(
        name="Imager", orbit=ORBIT, instruments=[instrument], attitude=attitude
    )
    views = get_views(
        satellite, 0, latitude, (START, START + timedelta(days=3)), min_elevation_angle
    )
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


def _observe_edges(instrument, latitude=35.0, attitude=None):
    """
    The edges (kilometers) of the swaths that `collect_observations` observes as a
    satellite passes a latitude northward and southward, of places 0.1 degrees of
    longitude apart, each measured when the satellite is abreast of the place.
    """
    satellite = Satellite(
        name="Imager", orbit=ORBIT, instruments=[instrument], attitude=attitude
    )
    element = get_mean_elements(ORBIT, START)
    period, day = element.get_nodal_period_and_day()
    sine = np.sin(np.radians(latitude)) / np.sin(np.radians(70))
    north = np.degrees(np.arcsin(sine))
    edges = []
    for angle in (north, 180 - north):
        time = START + timedelta(seconds=angle % 360 / 360 * period)
        point = ORBIT.to_gp_orbit().get_orbit_track(time).subpoint()
        longitudes = (point.longitude.degrees + np.arange(-25, 25, 0.1) + 180) % 360
        looks = collect_observations(
            [ShapelyPoint(x - 180, latitude) for x in longitudes],
            satellite,
            time - timedelta(minutes=12),
            time + timedelta(minutes=12),
        )
        offsets = []
        for place, epoch in zip(looks.geometry, looks.epoch):
            ground = Ground.at(Point(latitude=place.y, longitude=place.x), 600e3, 1.0)
            # the times about that of the observation, and how far the satellite is
            # behind the place in each
            seconds = (epoch - START).total_seconds() + np.arange(-400, 400, 0.5)
            angles = (
                ground.get_right_ascension(START)
                - element.ra_of_asc_node
                + 360 * seconds / day
            )
            behind = (
                ground.get_argument_of_latitude(70, angles) - 360 * seconds / period
            )
            k = np.argmin(np.abs((behind + 180) % 360 - 180))
            offsets.append(np.radians(ground.get_offset(70, angles[k])) * 6371)
        edges.append((min(offsets), max(offsets)))
    return edges


class TestGetViews(unittest.TestCase):
    def test_edges(self):
        # those within which `collect_observations` observes places
        for instrument, attitude in (
            (_point(), None),
            (_point(roll_angle=30), None),
            (_point(roll_angle=-25, is_rectangular=True), None),
            (_point(cross_track_field_of_view=110, view_geometry="scan"), None),
            (_point(roll_angle=30), Attitude(yaw_angle=180)),
            (_point(), Attitude(roll_angle=-15)),
            # only the part within the field of regard
            (
                _point(cross_track_field_of_view=40, roll_angle=20, field_of_regard=50),
                None,
            ),
            # ahead and behind, where a place moves by kilometers until it is abreast
            (_point(roll_angle=20, pitch_angle=20), None),
            (_point(cross_track_field_of_view=20, pitch_angle=40), None),
            (_point(cross_track_field_of_view=20, pitch_angle=-40), None),
            # by the roll angle of the latitude
            (
                _point(roll_angle_profile=[(0, 20), (90, 30), (180, 20), (270, 10)]),
                None,
            ),
            (
                ConicalInstrument(
                    name="Radiometer",
                    cone_angle=45,
                    along_track_field_of_view=2,
                    scan_half_width=60,
                ),
                None,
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
            ),
            (Instrument(name="Camera", field_of_regard=40), None),
            # aside of the track, a pass is too short
            (
                Instrument(
                    name="Camera",
                    field_of_regard=40,
                    min_access_time=timedelta(seconds=40),
                ),
                None,
            ),
            (
                _point(
                    cross_track_field_of_view=60,
                    field_of_regard=60,
                    min_access_time=timedelta(seconds=70),
                ),
                None,
            ),
        ):
            for latitude in (5.0, -50.0):
                with self.subTest(
                    instrument=instrument, attitude=attitude, latitude=latitude
                ):
                    edges = _find_edges(instrument, latitude, attitude)
                    # (two if passes northward and southward differ by a little)
                    self.assertIn(len(edges), (1, 2))
                    for observed in _observe_edges(instrument, latitude, attitude):
                        for item in edges:
                            # (places are up to 11 kilometers apart)
                            np.testing.assert_allclose(item, observed, atol=14)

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
