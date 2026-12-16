"""
Unit tests for the tatc.preprocess.swath module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

from tatc.preprocess import with_swath_width
from tatc.schemas import (
    CircularOrbit,
    Instrument,
    PointedInstrument,
    Satellite,
    WalkerConstellation,
)
from tatc.utils import field_of_regard_to_swath_width


def _satellite(name, altitude, instruments=None):
    return Satellite(
        name=name,
        orbit=CircularOrbit(altitude=altitude, inclination=97.4),
        instruments=[Instrument(name="camera")] if instruments is None else instruments,
    )


class TestWithSwathWidth(unittest.TestCase):
    """
    Unit tests for instruments sized for a swath.
    """

    def test_satellites(self):
        """
        Tests that satellites at different altitudes observe the same swath,
        and that the satellites given are not changed.
        """
        satellites = [_satellite("low", 450e3), _satellite("high", 550e3)]
        sized = with_swath_width(satellites, 25e3)
        self.assertIsInstance(sized, list)
        for satellite, original in zip(sized, satellites):
            self.assertEqual(satellite.name, original.name)
            self.assertAlmostEqual(
                field_of_regard_to_swath_width(
                    satellite.orbit.get_mean_altitude(),
                    satellite.instruments[0].field_of_regard,
                ),
                25e3,
                delta=1e-3,
            )
            self.assertEqual(original.instruments[0].field_of_regard, 180)
        self.assertGreater(
            sized[0].instruments[0].field_of_regard,
            sized[1].instruments[0].field_of_regard,
        )

    def test_constellation_and_template(self):
        """
        Tests one constellation, sized with an instrument in place of that
        at an index.
        """
        walker = WalkerConstellation(
            name="walker",
            orbit=CircularOrbit(altitude=500e3, inclination=60),
            number_satellites=4,
            number_planes=2,
            instruments=[Instrument(name="radio"), Instrument(name="old")],
        )
        sized = with_swath_width(
            walker, 100e3, instrument_index=1, instrument=Instrument(name="camera")
        )
        self.assertIsInstance(sized, WalkerConstellation)
        self.assertEqual([i.name for i in sized.instruments], ["radio", "camera"])
        self.assertEqual(sized.instruments[0].field_of_regard, 180)
        for member in sized.generate_members():
            self.assertAlmostEqual(
                field_of_regard_to_swath_width(
                    500e3, member.instruments[1].field_of_regard
                ),
                100e3,
                delta=1e-3,
            )

    def test_invalid(self):
        """
        Tests that a missing instrument, an instrument whose swath is not
        its field of regard, and a swath beyond the horizon raise errors.
        """
        with self.assertRaises(ValueError):
            with_swath_width(_satellite("none", 500e3, []), 25e3)
        with self.assertRaises(ValueError):
            with_swath_width(_satellite("one", 500e3), 25e3, instrument_index=1)
        with self.assertRaises(ValueError):
            with_swath_width(_satellite("one", 500e3), 2e7)
        pointed = PointedInstrument(
            name="imager",
            cross_track_field_of_view=2,
            along_track_field_of_view=2,
        )
        with self.assertRaises(TypeError):
            with_swath_width(_satellite("pointed", 500e3, [pointed]), 25e3)
