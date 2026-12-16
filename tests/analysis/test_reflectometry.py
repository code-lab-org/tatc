"""
Unit tests for the GNSS reflectometry analysis functions in tatc.analysis.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
import warnings
from datetime import datetime, timedelta, timezone

import numpy as np

from tatc.analysis import collect_reflections
from tatc.analysis._inputs import get_instrument_indices
from tatc.analysis.reflectometry import _get_body_angles
from tatc.catalog import get_transmitters
from tatc.schemas import (
    CircularOrbit,
    Instrument,
    ReceiverAntenna,
    ReflectometryReceiver,
    Satellite,
)
from tatc.utils import compute_reflection_point, rectangular_to_geodetic

START = datetime(2026, 12, 1, tzinfo=timezone.utc)
END = START + timedelta(minutes=30)
STEP = timedelta(seconds=30)
with warnings.catch_warnings():
    # the catalog's GPS orbits are nominal
    warnings.simplefilter("ignore")
    GPS = get_transmitters("gps", START)
ANTENNAS = [
    ReceiverAntenna(
        name="starboard",
        peak_gain=15,
        beamwidth=50,
        boresight_off_nadir=28,
        boresight_azimuth=90,
    ),
    ReceiverAntenna(
        name="port",
        peak_gain=15,
        beamwidth=50,
        boresight_off_nadir=28,
        boresight_azimuth=270,
    ),
]


def _receiver(**kwargs) -> Satellite:
    """
    A satellite at 520 km and 35 degrees with a reflectometry receiver.
    """
    fields = {"name": "DDMI", "constellations": ["gps"], "antennas": ANTENNAS}
    return Satellite(
        name="R",
        orbit=CircularOrbit(altitude=520e3, inclination=35),
        instruments=[ReflectometryReceiver(**{**fields, **kwargs})],
    )


class TestBodyAngles(unittest.TestCase):
    """
    Unit tests for the directions of the body.
    """

    def test_axes_and_roll(self):
        """
        Test the forward, starboard, and nadir axes, and that a positive roll
        (starboard side down) moves the nadir toward the starboard side.
        """
        position = np.array([[7000e3], [0.0], [0.0]])
        velocity = np.array([[0.0], [7500.0], [0.0]])
        for direction, expected in (
            ([-1, 0, 0], (0, None)),
            ([0, 1, 0], (90, 0)),
            ([0, 0, -1], (90, 90)),
        ):
            off_nadir, azimuth = _get_body_angles(
                position, velocity, np.array(direction, dtype=float)[:, None], 0
            )
            self.assertAlmostEqual(off_nadir[0], expected[0])
            if expected[1] is not None:
                self.assertAlmostEqual(azimuth[0], expected[1])
        off_nadir, azimuth = _get_body_angles(
            position, velocity, np.array([[-1.0], [0], [0]]), 16
        )
        self.assertAlmostEqual(off_nadir[0], 16)
        self.assertAlmostEqual(azimuth[0], 90)


class TestCollectReflections(unittest.TestCase):
    """
    Unit tests for `collect_reflections`.
    """

    @classmethod
    def setUpClass(cls):
        cls.all = collect_reflections(
            _receiver(max_reflections=32), GPS, START, END, time_step=STEP
        )
        cls.tracked = collect_reflections(_receiver(), GPS, START, END, time_step=STEP)

    def test_tracks_the_greatest_range_corrected_gain(self):
        """
        Test that the receiver tracks at most its reflections at each time,
        of the greatest range-corrected gain among those visible.
        """
        self.assertEqual(set(self.all.time), set(self.tracked.time))
        self.assertGreater(self.all.groupby("time").size().min(), 4)
        self.assertTrue((self.tracked.groupby("time").size() == 4).all())
        for time, group in self.all.groupby("time"):
            expected = set(group.nlargest(4, "range_corrected_gain").transmitter)
            self.assertEqual(
                set(self.tracked[self.tracked.time == time].transmitter), expected
            )

    def test_specular_points(self):
        """
        Test the specular points, incidence angles, ranges, gains, and
        range-corrected gains of the reflections.
        """
        frame = self.all
        self.assertTrue(frame.incidence_angle.between(0, 90).all())
        self.assertTrue(frame.receiver_range.between(500e3, 3500e3).all())
        self.assertTrue(frame.transmitter_range.between(19e6, 26e6).all())
        self.assertTrue(set(frame.antenna) == {"starboard", "port"})
        np.testing.assert_allclose(
            frame.range_corrected_gain,
            10 ** (frame.gain / 10)
            / (frame.receiver_range**2 * frame.transmitter_range**2)
            * 1e27,
        )
        # the incidence angle grows with the angle off nadir
        self.assertGreater(
            np.corrcoef(frame.off_nadir_angle, frame.incidence_angle)[0, 1], 0.98
        )
        self.assertTrue((frame.time >= START).all() and (frame.time < END).all())
        self.assertEqual(str(frame.crs), "EPSG:4326")

    def test_thresholds(self):
        """
        Test the largest incidence angle and least range-corrected gain.
        """
        frame = collect_reflections(
            _receiver(
                max_reflections=32, max_incidence_angle=30, min_range_corrected_gain=20
            ),
            GPS,
            START,
            END,
            time_step=STEP,
        )
        self.assertTrue((frame.incidence_angle <= 30).all())
        self.assertTrue((frame.range_corrected_gain >= 20).all())
        expected = self.all[
            (self.all.incidence_angle <= 30) & (self.all.range_corrected_gain >= 20)
        ]
        self.assertEqual(len(frame), len(expected))

    def test_roll(self):
        """
        Test that a roll toward the starboard side (its side down) tilts the
        body's nadir, moving the starboard antenna's specular points nearer
        to the receiver's nadir.
        """
        rolled = collect_reflections(
            _receiver(max_reflections=32, roll_angle=20),
            GPS,
            START,
            END,
            time_step=STEP,
        )
        self.assertEqual(len(rolled), len(self.all))
        for antenna, sign in (("starboard", -1), ("port", 1)):
            before = self.all[self.all.antenna == antenna].incidence_angle.mean()
            after = rolled[rolled.antenna == antenna].incidence_angle.mean()
            self.assertGreater(sign * (after - before), 0)

    def test_specular_point_geometry(self):
        """
        Test a reflection's specular point against `compute_reflection_point`
        of its receiver's and transmitter's positions.
        """
        row = self.tracked.iloc[0]
        satellite = _receiver()
        transmitter = next(t for t in GPS if t.name == row.transmitter)
        from skyfield.framelib import itrs  # pylint: disable=import-outside-toplevel

        from tatc.constants import timescale  # pylint: disable=import-outside-toplevel

        t = timescale.from_datetime(row.time.to_pydatetime())
        receiver = satellite.orbit.to_gp_orbit().get_orbit_track_at_time(t)
        source = transmitter.orbit.to_gp_orbit().get_orbit_track_at_time(t)
        point = compute_reflection_point(
            np.reshape(receiver.frame_xyz(itrs).m, (3, 1)),
            np.reshape(source.frame_xyz(itrs).m, (3, 1)),
        )
        longitude, latitude, _ = rectangular_to_geodetic(point)
        self.assertAlmostEqual(row.geometry.x, longitude[0], places=9)
        self.assertAlmostEqual(row.geometry.y, latitude[0], places=9)

    def test_empty_and_invalid(self):
        """
        Test an analysis without reflections, of satellites without
        receivers, and invalid arguments.
        """
        empty = collect_reflections(
            _receiver(min_range_corrected_gain=1e9), GPS, START, END, time_step=STEP
        )
        self.assertTrue(empty.empty)
        self.assertEqual(list(empty.columns), list(self.tracked.columns))
        plain = Satellite(
            name="P",
            orbit=CircularOrbit(altitude=520e3, inclination=35),
            instruments=[Instrument(name="I")],
        )
        self.assertTrue(collect_reflections(plain, GPS, START, END).empty)
        with self.assertRaisesRegex(ValueError, "not a ReflectometryReceiver"):
            collect_reflections(plain, GPS, START, END, instrument_index=0)
        with self.assertRaisesRegex(ValueError, "time step is positive"):
            collect_reflections(_receiver(), GPS, START, END, time_step=timedelta(0))
        with self.assertRaisesRegex(ValueError, "collect_reflections"):
            get_instrument_indices(_receiver(), 0)

    def test_receivers_of_one_name(self):
        """
        Test that receivers of one name each take their own orbits.
        """
        other = _receiver().model_copy(
            update={
                "orbit": CircularOrbit(altitude=520e3, inclination=35, true_anomaly=90)
            }
        )
        both = collect_reflections(
            [_receiver(), other], GPS, START, END, time_step=STEP
        )
        alone = collect_reflections(other, GPS, START, END, time_step=STEP)
        self.assertEqual(len(both), len(self.tracked) + len(alone))
        np.testing.assert_allclose(
            np.sort(both.receiver_range),
            np.sort(
                np.concatenate([self.tracked.receiver_range, alone.receiver_range])
            ),
        )

    def test_transmitters_of_receiver(self):
        """
        Test the catalog's transmitters of a receiver's constellations.
        """
        receiver = _receiver().instruments[0]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            names = {satellite.name for satellite in get_transmitters(receiver, START)}
        self.assertEqual(names, {satellite.name for satellite in GPS})


if __name__ == "__main__":
    unittest.main()
