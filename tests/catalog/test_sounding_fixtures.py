"""
Regression tests that recompute the results of the sounder entries from reduced
fixtures: the limb sounders MLS and SABER (scans and reference tangent points, written
by `validation/catalog/validate_catalog_mls.py` and
`validation/catalog/validate_catalog_saber.py`, see `validation/catalog/sounding.py`),
the radio occultation receivers TGRS of COSMIC-2 and GRAS of Metop (occultations
and the tangent points of the straight lines between recorded positions, written by
`validation/catalog/validate_catalog_tgrs.py` and
`validation/catalog/validate_catalog_gras.py`, see `validation/catalog/occultation.py`),
and the reflectometry receivers DDMI of CYGNSS (recorded specular points, written by
`validation/catalog/validate_catalog_ddmi.py`).

These detect changes in TAT-C's results without network access. They do not themselves
establish agreement with the reference data, which the scripts do.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import pathlib
import unittest
from datetime import datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.analysis import collect_limb_observations
from tatc.analysis.limb_sampling import ScanDirection
from tatc.catalog import get_entry
from tatc.schemas import GeneralPerturbationsOrbit, Satellite
from tatc.utils import geodesic_distance

from .common import use_fixture_earth_orientation

FIXTURES = pathlib.Path(__file__).parent / "fixtures"
# the window either side of an occultation in which it is predicted, as the script
# predicts the fixture's occultations
OCCULTATION_WINDOW = timedelta(minutes=10)


class _LimbFixture:
    """
    Tests shared by the limb sounders: the representative points of scans started
    at the reference's times, the period of the cycle, and the extent of latitudes
    of a day of scans.
    """

    entry_id: str
    configuration: str

    @classmethod
    def setUpClass(cls):
        cls.fixture = FIXTURES / f"{cls.entry_id}.npz"
        with np.load(cls.fixture, allow_pickle=False) as data:
            use_fixture_earth_orientation(cls, data)
            cls.data = {key: data[key] for key in data.files}
        cls.entry = get_entry(cls.entry_id)
        key = cls.configuration
        cls.sounding = cls.entry.configurations[key].sounding
        cls.orbit = GeneralPerturbationsOrbit.from_tle(cls.data[f"tle_{key}"].tolist())
        cls.satellite = cls.entry.to_satellite(cls.orbit, configuration=key)
        cls.day = datetime.fromisoformat(str(cls.data[f"day_{key}"]))
        cls.recorded = cls.entry.record.configurations[key].fixture_metrics

    def _get(self, name):
        return self.data[f"{self.configuration}_{name}"]

    def test_matched_scans(self):
        """
        Test that scans started at the reference's times reach the sample elevation
        at the recorded distances and times from the reference's tangent points.
        """
        starts, upward = self._get("start"), self._get("upward")
        elapsed = np.full(len(starts), np.nan)
        latitude = np.full(len(starts), np.nan)
        longitude = np.full(len(starts), np.nan)
        for direction in ScanDirection:
            index = np.flatnonzero(upward == (direction == ScanDirection.UPWARD))
            if len(index) == 0:
                continue
            times = [self.day + timedelta(seconds=float(starts[i])) for i in index]
            found = collect_limb_observations(
                self.satellite,
                times,
                self.sounding.scan_azimuth,
                list(self.sounding.scan_elevations),
                timedelta(seconds=self.sounding.scan_duration),
                scan_direction=direction,
                sample_elevation=self.sounding.sample_elevation,
            )
            self.assertEqual(len(found), len(index))
            seconds = np.array([(t - self.day).total_seconds() for t in times])
            for row in found.itertuples():
                start = (row.start.to_pydatetime() - self.day).total_seconds()
                i = index[int(np.argmin(np.abs(seconds - start)))]
                elapsed[i] = (row.time.to_pydatetime() - self.day).total_seconds() - (
                    starts[i]
                )
                latitude[i] = row.position.y
                longitude[i] = row.position.x
        distance = (
            geodesic_distance(
                longitude, latitude, self._get("longitude"), self._get("latitude")
            )
            / 1e3
        )
        error = elapsed - self._get("elapsed")
        self.assertAlmostEqual(
            float(np.median(distance)),
            self.recorded["tangent_position_median"],
            places=4,
        )
        self.assertAlmostEqual(
            float(np.percentile(np.abs(error), 95)),
            self.recorded["epoch_p95"],
            places=4,
        )

    def test_latitude_extent(self):
        """
        Test that a day of scans repeating from midnight spans the reference's
        latitudes with the recorded error.
        """
        found = self.sounding.collect_observations(
            self.satellite, self.day, self.day + timedelta(days=1)
        )
        latitude = np.array([p.y for p in found.position])
        least, greatest = self._get("latitude_extent")
        error = max(abs(latitude.min() - least), abs(latitude.max() - greatest))
        self.assertAlmostEqual(error, self.recorded["latitude_extent_error"], places=6)


class TestMLSFixture(_LimbFixture, unittest.TestCase):
    """
    Regression tests of MLS's scans on Aura.
    """

    entry_id = "mls"
    configuration = "scans"


class TestSABERFixture(_LimbFixture, unittest.TestCase):
    """
    Regression tests of SABER's south-viewing scans on TIMED.
    """

    entry_id = "saber"
    configuration = "south_viewing"


class TestSABERNorthFixture(_LimbFixture, unittest.TestCase):
    """
    Regression tests of SABER's north-viewing scans on TIMED.
    """

    entry_id = "saber"
    configuration = "north_viewing"


class _OccultationFixture:
    """
    Tests shared by the radio occultation receivers: each sampled occultation is
    predicted near its time, at the recorded distances and times from the tangent
    points of the straight lines between the recorded positions.
    """

    entry_id: str

    @classmethod
    def setUpClass(cls):
        cls.fixture = FIXTURES / f"{cls.entry_id}.npz"
        with np.load(cls.fixture, allow_pickle=False) as data:
            use_fixture_earth_orientation(cls, data)
            cls.data = {key: data[key] for key in data.files}
        cls.entry = get_entry(cls.entry_id)
        cls.sounding = cls.entry.configurations["occultations"].sounding
        cls.day = datetime.fromisoformat(str(cls.data["day"]))
        cls.satellites = {
            name: Satellite(
                name=name,
                orbit=GeneralPerturbationsOrbit.from_tle(lines.split("\n")),
            )
            for name, lines in zip(cls.data["satellites"], cls.data["element_sets"])
        }
        cls.recorded = cls.entry.record.configurations["occultations"].fixture_metrics

    def test_occultations(self):
        """
        Test that every sampled occultation is predicted, at the recorded distances
        and times from the true tangent points.
        """
        distances, errors = [], []
        for receiver, transmitter, is_rising, seconds, longitude, latitude in zip(
            self.data["receiver"],
            self.data["transmitter"],
            self.data["is_rising"],
            self.data["true_seconds"],
            self.data["true_longitude"],
            self.data["true_latitude"],
        ):
            time = self.day + timedelta(seconds=float(seconds))
            found = self.sounding.collect_observations(
                self.satellites[str(receiver)],
                self.satellites[str(transmitter)],
                time - OCCULTATION_WINDOW,
                time + OCCULTATION_WINDOW,
                time_step=timedelta(seconds=1),
                recorded=False,
            )
            found = found[found.is_rising == bool(is_rising)]
            self.assertFalse(found.empty)
            k = int(
                np.argmin(np.abs((found.time - pd.Timestamp(time)).dt.total_seconds()))
            )
            errors.append((found.time.iloc[k].to_pydatetime() - time).total_seconds())
            position = found.position.iloc[k]
            distances.append(
                geodesic_distance(position.x, position.y, longitude, latitude) / 1e3
            )
        self.assertAlmostEqual(
            float(np.median(distances)),
            self.recorded["tangent_position_median"],
            places=4,
        )
        self.assertAlmostEqual(
            float(np.percentile(np.abs(errors), 95)),
            self.recorded["epoch_p95"],
            places=4,
        )


class TestTGRSFixture(_OccultationFixture, unittest.TestCase):
    """
    Regression tests of COSMIC-2's occultations.
    """

    entry_id = "tgrs"


class TestGRASFixture(_OccultationFixture, unittest.TestCase):
    """
    Regression tests of Metop-B's and Metop-C's occultations.
    """

    entry_id = "gras"


class TestDDMIFixture(unittest.TestCase):
    """
    Regression tests of CYGNSS's reflections: each sampled reflection is seen at its
    time, at the recorded distances from the recorded specular points, and the
    recorded reflections at sampled times are tracked (of every GPS transmitter) in
    the recorded share.
    """

    @classmethod
    def setUpClass(cls):
        with np.load(FIXTURES / "ddmi.npz", allow_pickle=False) as data:
            use_fixture_earth_orientation(cls, data)
            cls.data = {key: data[key] for key in data.files}
        cls.entry = get_entry("ddmi")
        cls.sounding = cls.entry.configurations["reflections"].sounding
        cls.satellites = {
            name: Satellite(
                name=name,
                orbit=GeneralPerturbationsOrbit.from_tle(lines.split("\n")),
            )
            for name, lines in zip(cls.data["satellites"], cls.data["element_sets"])
        }
        cls.recorded = cls.entry.record.configurations["reflections"].fixture_metrics

    def test_reflections(self):
        """
        Test that every sampled reflection is seen, at the recorded distances from
        the recorded specular points.
        """
        distances = []
        for receiver, transmitter, day, seconds, longitude, latitude in zip(
            self.data["receiver"],
            self.data["transmitter"],
            self.data["row_day"],
            self.data["true_seconds"],
            self.data["true_longitude"],
            self.data["true_latitude"],
        ):
            time = datetime.fromisoformat(str(day)).replace(
                tzinfo=timezone.utc
            ) + timedelta(seconds=float(seconds))
            found = self.sounding.collect_observations(
                self.satellites[str(receiver)],
                self.satellites[str(transmitter)],
                time,
                time + timedelta(seconds=1),
                time_step=timedelta(seconds=1),
                tracked=False,
            )
            self.assertEqual(len(found), 1)
            point = found.geometry.iloc[0]
            distances.append(
                geodesic_distance(point.x, point.y, longitude, latitude) / 1e3
            )
        self.assertAlmostEqual(
            float(np.median(distances)),
            self.recorded["specular_position_median"],
            places=4,
        )

    def test_tracked(self):
        """
        Test the share of the recorded reflections at the sampled times that the
        receiver's channels track, of the reflections of every GPS transmitter.
        """
        gps = [
            satellite
            for name, satellite in self.satellites.items()
            if name.startswith("PRN ")
        ]
        keys = zip(
            self.data["tracked_receiver"],
            self.data["tracked_day"],
            self.data["tracked_seconds"],
        )
        tracked = []
        found = {}
        for key, transmitter in zip(keys, self.data["tracked_transmitter"]):
            if key not in found:
                receiver, day, seconds = key
                time = datetime.fromisoformat(str(day)).replace(
                    tzinfo=timezone.utc
                ) + timedelta(seconds=float(seconds))
                found[key] = set(
                    self.sounding.collect_observations(
                        self.satellites[str(receiver)],
                        gps,
                        time,
                        time + timedelta(seconds=1),
                        time_step=timedelta(seconds=1),
                    ).transmitter
                )
            tracked.append(str(transmitter) in found[key])
        self.assertAlmostEqual(
            100 * float(np.mean(tracked)),
            self.recorded["reflection_tracked"],
            places=4,
        )


if __name__ == "__main__":
    unittest.main()
