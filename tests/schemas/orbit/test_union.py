"""
Unit tests for the orbits and space objects of any type.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, timedelta, timezone

from pydantic import TypeAdapter, ValidationError

from tatc.schemas import (
    CircularOrbit,
    CommonGroundTrackConstellation,
    GeosynchronousOrbit,
    KeplerianOrbit,
    MOGConstellation,
    MolniyaOrbit,
    PrecessingOrbit,
    RepeatGroundTrackOrbit,
    Satellite,
    SOCConstellation,
    SunSynchronousOrbit,
    TrainConstellation,
    TundraOrbit,
    TwoLineElements,
    WalkerConstellation,
)
from tatc.schemas.orbit import AllOrbits, AscendingNode
from tatc.schemas.space import AllSpaceObjects

ORBIT = CircularOrbit(altitude=500e3)
ORBITS = [
    ORBIT,
    SunSynchronousOrbit(altitude=700e3, equator_crossing_time="10:30"),
    PrecessingOrbit(
        altitude=500e3,
        equator_crossing_time="10:30",
        local_time_period=timedelta(days=60),
    ),
    KeplerianOrbit(semimajor_axis=8e6, eccentricity=0.1),
    MolniyaOrbit(perigee_altitude=600e3),
    TundraOrbit(perigee_altitude=24e6),
    GeosynchronousOrbit(longitude=-75),
    ORBIT.to_gp_orbit(),
    TwoLineElements(tle=ORBIT.to_gp_orbit().elements[0].to_tle()),
    RepeatGroundTrackOrbit(
        revolutions=227,
        days=16,
        ascending_node=AscendingNode(
            time=datetime(2024, 1, 1, tzinfo=timezone.utc), longitude=10
        ),
    ),
]
SPACE_OBJECTS = [
    Satellite(name="s", orbit=ORBIT),
    WalkerConstellation(name="s", orbit=ORBIT, number_satellites=4),
    TrainConstellation(name="s", orbit=ORBIT, interval=timedelta(minutes=5)),
    CommonGroundTrackConstellation(name="s", orbit=ORBIT, delays=[timedelta(0)]),
    MOGConstellation(name="s", orbit=ORBIT, parallel_axis=1e4, transverse_axis=1e4),
    SOCConstellation(name="s", orbit=ORBIT, swath_width=1e6, packing_distance=1),
]


class TestUnions(unittest.TestCase):
    """
    Unit tests for the orbits and space objects of any type.
    """

    def test_load(self):
        """
        Test that each kind loads as itself, also from data without its type.
        """
        for union, values in ((AllOrbits, ORBITS), (AllSpaceObjects, SPACE_OBJECTS)):
            adapter = TypeAdapter(union)
            for value in values:
                with self.subTest(value.type):
                    self.assertEqual(adapter.validate_python(value), value)
                    self.assertEqual(
                        adapter.validate_json(adapter.dump_json(value)), value
                    )
                    data = value.model_dump(exclude={"type"})
                    loaded = adapter.validate_python(data)
                    self.assertIs(type(loaded), type(value))

    def test_errors(self):
        """
        Test that errors are of the type given alone.
        """
        with self.assertRaises(ValidationError) as caught:
            Satellite(name="s", orbit={"type": "sso", "altitude": 700e3})
        self.assertEqual(
            [error["loc"] for error in caught.exception.errors()],
            [("orbit", "sso", "equator_crossing_time")],
        )
        for orbit in ({"type": "unknown", "altitude": 700e3}, "circular", None):
            with self.subTest(orbit):
                with self.assertRaises(ValidationError) as caught:
                    Satellite(name="s", orbit=orbit)
                self.assertEqual(len(caught.exception.errors()), 1)

    def test_derived_orbits(self):
        """
        Test that a derived orbit has the mean anomaly and right ascension of
        ascending node of its orbit advanced by the changes given (within a
        turn), and the other fields of its orbit. (A repeat ground track is
        placed by the time of a node instead: see its own tests.)
        """
        places = {
            "true_anomaly",
            "right_ascension_ascending_node",
            "longitude",
            "equator_crossing_time",
            "elements",
            "tle",
        }
        for orbit in ORBITS:
            if isinstance(orbit, RepeatGroundTrackOrbit):
                continue
            for anomaly, node in ((20, 10), (350, 355), (-30, -45)):
                with self.subTest(orbit.type, anomaly=anomaly, node=node):
                    derived = orbit.get_derived_orbit(anomaly, node)
                    for getter, change in (
                        ("get_mean_anomaly", anomaly),
                        ("get_right_ascension_ascending_node", node),
                    ):
                        moved = getattr(derived, getter)() - getattr(orbit, getter)()
                        error = (moved - change + 180) % 360 - 180
                        self.assertAlmostEqual(error, 0, delta=0.01, msg=getter)
                    self.assertEqual(
                        derived.model_dump(exclude=places),
                        orbit.model_dump(exclude=places),
                    )

    def test_derived_orbits_wrap(self):
        """
        Test that the angles of derived orbits stay below 360 degrees, where a
        tiny negative angle would round to it, so that they can be loaded.
        """
        for orbit in ORBITS:
            for delta in (-1e-15, -360, 720):
                with self.subTest(orbit.type, delta=delta):
                    derived = orbit.get_derived_orbit(delta, delta)
                    self.assertIs(type(derived), type(orbit))
                    self.assertLess(derived.get_mean_anomaly(), 360)
                    self.assertLess(derived.get_right_ascension_ascending_node(), 360)
                    loaded = type(orbit).model_validate_json(derived.model_dump_json())
                    self.assertEqual(loaded, derived)
