"""
Regression tests that recompute the results of the entries of cross-track scanners
from reduced fixtures, written by `validation/catalog/validate_catalog_atms.py`,
`validation/catalog/validate_catalog_viirs.py`,
`validation/catalog/validate_catalog_modis.py`,
`validation/catalog/validate_catalog_iasi.py`,
`validation/catalog/validate_catalog_cris.py`,
`validation/catalog/validate_catalog_dpr.py`,
`validation/catalog/validate_catalog_mhs.py`,
`validation/catalog/validate_catalog_airs.py`,
`validation/catalog/validate_catalog_amsua.py`,
`validation/catalog/validate_catalog_avhrr.py`,
`validation/catalog/validate_catalog_trmm_pr.py`, and
`validation/catalog/validate_catalog_virs.py`, and of other swaths and narrow views
written by their validation scripts.

These detect changes in TAT-C's results without network access. They do not themselves
establish agreement with the reference data, which the scripts do.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import pathlib
import unittest
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from pyproj import Transformer

from tatc.analysis import compute_sample_sizes
from tatc.catalog import get_entry
from tatc.catalog.standard import get_gates
from tatc.catalog.metrics import summarize
from tatc.schemas import CircularOrbit, GeneralPerturbationsOrbit
from tatc.utils import VelocityFrame, compute_projected_ray_position

from .common import find_pass_differences, use_fixture_earth_orientation

FIXTURES = pathlib.Path(__file__).parent / "fixtures"
TO_ECEF = Transformer.from_crs("EPSG:4979", "EPSG:4978", always_xy=True)
PUBLISHED_EPOCH = datetime(2026, 10, 1, tzinfo=timezone.utc)
SIZE_TOLERANCE = 0.03


def _ecef(lon, lat) -> np.ndarray:
    return np.stack(TO_ECEF.transform(lon, lat, 0.0), axis=-1)


def _observations(satellite, names, epochs, lon, lat) -> gpd.GeoDataFrame:
    return gpd.GeoDataFrame(
        {
            "satellite": satellite.name,
            "instrument": names,
            "epoch": pd.DatetimeIndex(epochs),
        },
        geometry=gpd.points_from_xy(lon, lat),
        crs="EPSG:4326",
    )


class _SwathFixture:
    """
    Tests shared by the swath configurations of cross-track scanners.
    """

    entry_id: str
    fixture_name: str | None = None
    swath_key = "swath"
    platform = "noaa-20"
    instrument_index = 0

    @classmethod
    def setUpClass(cls):
        name = cls.fixture_name or cls.entry_id
        with np.load(FIXTURES / f"{name}.npz", allow_pickle=False) as data:
            use_fixture_earth_orientation(cls, data)
            cls.data = {key: data[key] for key in data.files}
        cls.entry = get_entry(cls.entry_id)
        cls.orbit = GeneralPerturbationsOrbit.from_tle(cls.data["tle"].tolist())
        cls.day = datetime.fromisoformat(str(cls.data["day"]))

    def time_step(self) -> float:
        """
        Gets the analysis time step of the fixture's passes.
        """
        raise NotImplementedError

    def test_passes(self):
        """
        Test that the recorded passes are predicted, and that this does not move.
        """
        # the day is the period of the analysis, for a schedule of the attitude; a
        # union of views is analyzed together (instrument_index=None)
        satellite = self.entry.build(
            configuration=self.swath_key,
            orbit=self.orbit,
            time_step=self.time_step(),
            platform=self.platform,
            start=self.day,
            end=self.day + timedelta(days=1),
        ).to_satellite(self.orbit, name=self.entry.name)
        differences = find_pass_differences(
            satellite, self.instrument_index, self.day, self.data["passes"]
        )
        recorded = self.entry.record.configurations[self.swath_key].fixture_metrics
        self.assertEqual(
            100 * float(np.isfinite(differences).mean()), recorded["passes_found"]
        )
        self.assertAlmostEqual(
            float(summarize(differences)["p95"]), recorded["epoch_p95"], places=4
        )


class _ScannerFixture(_SwathFixture):
    """
    Tests shared by the entries of cross-track scanners, with a sample size
    configuration.
    """

    sizes_key: str
    footprints: tuple
    meets_published_gate = True
    meets_pixel_gate = True
    # whether the published footprints are gated, or too few (as only at nadir)
    gates_published = True

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        cls.satellite = cls.entry.build(
            configuration=cls.sizes_key,
            orbit=cls.orbit,
            platform=cls.platform,
            start=cls.day,
            end=cls.day + timedelta(days=1),
        ).to_satellite(cls.orbit, name=cls.entry.name)
        cls.names = np.array([i.name for i in cls.satellite.instruments])
        cls.recorded = cls.entry.record.configurations[cls.sizes_key].fixture_metrics

    def spacing_names(self, rows: np.ndarray) -> np.ndarray:
        """
        Gets the names of the instruments of rows of measured spacing.
        """
        raise NotImplementedError

    def recompute_pixel_differences(self) -> np.ndarray:
        """
        Gets the differences (km) between recomputed pixels and the fixture's samples.
        """
        raise NotImplementedError

    def test_published_dimensions(self):
        """
        Test that published footprint dimensions meet the gate (if they are gated)
        and do not move.
        """
        errors = []
        for name, altitude, inclination, angle, along, cross, *rest in self.footprints:
            pitch = rest[0] if rest else 0
            orbit = CircularOrbit(
                altitude=altitude * 1e3, inclination=inclination, epoch=PUBLISHED_EPOCH
            )
            satellite = self.entry.build(
                configuration=self.sizes_key,
                orbit=orbit,
                start=PUBLISHED_EPOCH,
                end=PUBLISHED_EPOCH + timedelta(days=1),
            ).to_satellite(orbit, name=self.entry.name)
            time = PUBLISHED_EPOCH + timedelta(minutes=10)
            target = compute_projected_ray_position(
                orbit.to_gp_orbit().get_orbit_track(time),
                0,
                0,
                angle,
                pitch,
                velocity_frame=VelocityFrame.INERTIAL,
            )
            sizes = compute_sample_sizes(
                _observations(
                    satellite,
                    [name],
                    [time],
                    [target.longitude.degrees],
                    [target.latitude.degrees],
                ),
                satellite,
            )
            errors += [
                abs(sizes.sample_along.iloc[0] / 1e3 / along - 1),
                abs(sizes.sample_cross.iloc[0] / 1e3 / cross - 1),
            ]
        if not self.gates_published:
            self.assertNotIn("sample_size_within_3pct", self.recorded)
            self.assertAlmostEqual(
                100 * max(errors), self.recorded["sample_size_largest_error"], places=6
            )
            return
        within = 100 * float(np.mean(np.array(errors) <= SIZE_TOLERANCE))
        configuration = self.entry.configurations[self.sizes_key]
        gates = get_gates(self.entry.instrument_class, configuration.grade)
        limit = next(g.limit for g in gates if g.metric == "sample_size_within_3pct")
        self.assertEqual(within >= limit, self.meets_published_gate)
        self.assertEqual(within, self.recorded["sample_size_within_3pct"])

    def test_pixels(self):
        """
        Test that pixels are positioned as recorded, and meet the gate if the entry
        does.
        """
        differences = self.recompute_pixel_differences()
        median = float(np.median(differences))
        configuration = self.entry.configurations[self.sizes_key]
        gates = get_gates(self.entry.instrument_class, configuration.grade)
        limit = next(g.limit for g in gates if g.metric == "pixel_position_median")
        self.assertEqual(median <= limit, self.meets_pixel_gate)
        self.assertAlmostEqual(
            median, self.recorded["pixel_position_median"], delta=0.01
        )

    def test_spacing(self):
        """
        Test that the reported spacing of samples does not move.
        """
        rows = self.data["spacing"]
        sizes = compute_sample_sizes(
            _observations(
                self.satellite,
                self.spacing_names(rows),
                [
                    self.day + timedelta(seconds=float(s))
                    for s in self.data["spacing_seconds"]
                ],
                rows[:, 1],
                rows[:, 0],
            ),
            self.satellite,
        )
        self.assertAlmostEqual(
            float(np.nanmedian(sizes.spacing_along.to_numpy() / 1e3 / rows[:, 2])),
            self.recorded["spacing_along_ratio_median"],
            places=4,
        )
        self.assertAlmostEqual(
            float(np.nanmedian(sizes.spacing_cross.to_numpy() / 1e3 / rows[:, 3])),
            self.recorded["spacing_cross_ratio_median"],
            places=4,
        )


class TestAtmsFixture(_ScannerFixture, unittest.TestCase):
    """
    Regression tests of the ATMS entry's configurations of NOAA-20.
    """

    entry_id = "atms"
    fixture_name = "atms_noaa_20"
    swath_key = "swath_noaa_20"
    sizes_key = "beams_noaa_20"
    footprints = (
        ("ATMS channels 1-2", 824, 98.7, 0, 74.8, 74.8),
        ("ATMS channels 1-2", 824, 98.7, 52.725, 141.8, 323.1),
        ("ATMS channels 3-16", 824, 98.7, 0, 31.6, 31.6),
        ("ATMS channels 3-16", 824, 98.7, 52.725, 60.0, 136.7),
        ("ATMS channels 17-22", 824, 98.7, 0, 15.8, 15.8),
        ("ATMS channels 17-22", 824, 98.7, 52.725, 30.0, 68.4),
    )

    def time_step(self) -> float:
        return 8 / 3

    def spacing_names(self, rows: np.ndarray) -> np.ndarray:
        return np.full(len(rows), "ATMS channels 3-16")

    def recompute_pixel_differences(self) -> np.ndarray:
        instrument = self.satellite.get_instrument(1)
        orbit = self.satellite.orbit.to_gp_orbit()
        differences = []
        for seconds, pixel, _, lat, lon in self.data["pixels"]:
            # at the beam's time, offset from the scan's middle time
            offset = instrument.get_pixel_time_offset(int(pixel))
            position = instrument.compute_projected_pixel_position(
                orbit.get_orbit_track(
                    self.day + timedelta(seconds=float(seconds) + offset)
                ),
                int(pixel),
                0,
            )
            predicted = _ecef(position.longitude.degrees, position.latitude.degrees)
            differences.append(np.linalg.norm(predicted - _ecef(lon, lat)) / 1e3)
        return np.array(differences)


class TestAtmsNoaa21Fixture(TestAtmsFixture):
    """
    Regression tests of the ATMS entry's configurations of NOAA-21.
    """

    fixture_name = "atms_noaa_21"
    swath_key = "swath_noaa_21"
    sizes_key = "beams_noaa_21"
    platform = "noaa-21"


class TestAtmsSuomiNppFixture(TestAtmsFixture):
    """
    Regression tests of the ATMS entry's configurations of Suomi NPP.
    """

    fixture_name = "atms_suomi_npp"
    swath_key = "swath_suomi_npp"
    sizes_key = "beams_suomi_npp"
    platform = "suomi-npp"


class TestViirsFixture(_ScannerFixture, unittest.TestCase):
    """
    Regression tests of the VIIRS entry's configurations of NOAA-20.
    """

    entry_id = "viirs"
    fixture_name = "viirs_noaa_20"
    swath_key = "swath_noaa_20"
    sizes_key = "zones_noaa_20"
    footprints = (
        ("VIIRS zone 2", 824, 98.7, 0, 0.742, 0.776),
        ("VIIRS zone 4", 824, 98.7, 56.0, 1.60, 1.58),
    )

    def time_step(self) -> float:
        return float(self.data["scan_period"])

    def spacing_names(self, rows: np.ndarray) -> np.ndarray:
        return self.names[rows[:, 4].astype(int)]

    def recompute_pixel_differences(self) -> np.ndarray:
        orbit = self.satellite.orbit.to_gp_orbit()
        differences = []
        for seconds, zone, pixel, _, lat, lon in self.data["pixels"]:
            instrument = self.satellite.get_instrument(int(zone))
            # at the time of its sample, offset from the scan's middle time
            offset = instrument.get_pixel_time_offset(int(pixel))
            track = orbit.get_orbit_track(
                self.day + timedelta(seconds=float(seconds) + offset)
            )
            fore, aft = (
                instrument.compute_projected_pixel_position(track, int(pixel), detector)
                for detector in (7, 8)
            )
            predicted = (
                _ecef(fore.longitude.degrees, fore.latitude.degrees)
                + _ecef(aft.longitude.degrees, aft.latitude.degrees)
            ) / 2
            differences.append(np.linalg.norm(predicted - _ecef(lon, lat)) / 1e3)
        return np.array(differences)


class TestViirsNoaa21Fixture(TestViirsFixture):
    """
    Regression tests of the VIIRS entry's configurations of NOAA-21.
    """

    fixture_name = "viirs_noaa_21"
    swath_key = "swath_noaa_21"
    sizes_key = "zones_noaa_21"
    platform = "noaa-21"


class TestViirsSuomiNppFixture(TestViirsFixture):
    """
    Regression tests of the VIIRS entry's configurations of Suomi NPP.
    """

    fixture_name = "viirs_suomi_npp"
    swath_key = "swath_suomi_npp"
    sizes_key = "zones_suomi_npp"
    platform = "suomi-npp"


class TestModisFixture(_ScannerFixture, unittest.TestCase):
    """
    Regression tests of the MODIS entry.
    """

    entry_id = "modis"
    sizes_key = "pixels"
    platform = "terra"
    footprints = (
        ("MODIS", 705, 98.2, 0, 1.0, 1.0),
        ("MODIS", 705, 98.2, 55.0, 2.0, 4.8),
    )

    def time_step(self) -> float:
        return 1.477

    def spacing_names(self, rows: np.ndarray) -> np.ndarray:
        return np.full(len(rows), "MODIS")

    def recompute_pixel_differences(self) -> np.ndarray:
        instrument = self.satellite.get_instrument(0)
        orbit = self.satellite.orbit.to_gp_orbit()
        differences = []
        for seconds, frame, pixel, height, _, lat, lon in self.data["pixels"]:
            # at the time of its frame, offset from the scan's center time
            offset = instrument.get_pixel_time_offset(int(frame))
            position = instrument.compute_projected_pixel_position(
                orbit.get_orbit_track(
                    self.day + timedelta(seconds=float(seconds) + offset)
                ),
                int(frame),
                int(pixel),
                elevation=float(height),
            )
            predicted = _ecef(position.longitude.degrees, position.latitude.degrees)
            differences.append(np.linalg.norm(predicted - _ecef(lon, lat)) / 1e3)
        return np.array(differences)


class _GroupPixelFixture(_ScannerFixture):
    """
    Tests shared by entries whose fixtures give the pixels of pixel groups (see
    `scanner.measure_group_pixels`), each with its indices across and along track.
    """

    size_instrument: str

    def recompute_pixel_differences(self) -> np.ndarray:
        instrument = self.satellite.get_instrument(0)
        orbit = self.satellite.orbit.to_gp_orbit()
        differences = []
        for seconds, cross, _, lat, lon, along in self.data["pixels"]:
            # at the time of its field of regard, offset from the scan's middle time
            offset = instrument.get_pixel_time_offset(int(cross))
            position = instrument.compute_projected_pixel_position(
                orbit.get_orbit_track(
                    self.day + timedelta(seconds=float(seconds) + offset)
                ),
                int(cross),
                int(along),
            )
            predicted = _ecef(position.longitude.degrees, position.latitude.degrees)
            differences.append(np.linalg.norm(predicted - _ecef(lon, lat)) / 1e3)
        return np.array(differences)

    def spacing_names(self, rows: np.ndarray) -> np.ndarray:
        return np.full(len(rows), self.size_instrument)


class TestIasiFixture(_GroupPixelFixture, unittest.TestCase):
    """
    Regression tests of the IASI entry, whose published footprint at the swath edge
    does not meet the gate, so that the entry is partial.
    """

    entry_id = "iasi"
    sizes_key = "pixels"
    size_instrument = "IASI"
    platform = "metop-b"
    meets_published_gate = False
    footprints = (
        ("IASI", 817, 98.7, 0, 12.0, 12.0),
        ("IASI", 817, 98.7, 48.3, 20.0, 39.0),
    )

    def time_step(self) -> float:
        return 8


class _BeamScannerFixture(_ScannerFixture):
    """
    Tests shared by entries whose fixtures give a pixel of one instrument per row.
    """

    size_instrument: str

    def spacing_names(self, rows: np.ndarray) -> np.ndarray:
        return np.full(len(rows), self.size_instrument)

    def recompute_pixel_differences(self) -> np.ndarray:
        instrument = self.satellite.get_instrument(
            int(np.flatnonzero(self.names == self.size_instrument)[0])
        )
        orbit = self.satellite.orbit.to_gp_orbit()
        # the line along track of the pixels, of a scan of several lines
        line = int(self.data.get("line", 0))
        differences = []
        for seconds, pixel, _, lat, lon in self.data["pixels"]:
            # at the time of its sample, offset from the middle of its scan's (if
            # its instrument samples its pixel groups at their own times)
            offset = instrument.get_pixel_time_offset(int(pixel))
            position = instrument.compute_projected_pixel_position(
                orbit.get_orbit_track(
                    self.day + timedelta(seconds=float(seconds) + offset)
                ),
                int(pixel),
                line,
            )
            predicted = _ecef(position.longitude.degrees, position.latitude.degrees)
            differences.append(np.linalg.norm(predicted - _ecef(lon, lat)) / 1e3)
        return np.array(differences)


class _StepBeamScannerFixture(_BeamScannerFixture):
    """
    Tests of entries with a sample size configuration whose fixture passes were
    recomputed at a fixed time step.
    """

    step: float = 10

    def time_step(self) -> float:
        return self.step


class TestDprFixture(_BeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the DPR entry.
    """

    entry_id = "dpr"
    sizes_key = "beams"
    size_instrument = "DPR"
    platform = "gpm"
    footprints = (
        ("DPR", 400, 65, 0, 5.04, 5.04),
        ("DPR", 400, 65, 17.0, 5.04, 5.57),
        ("DPR", 435, 65, 0, 5.48, 5.48),
        ("DPR", 435, 65, 17.0, 5.48, 6.05),
    )

    def time_step(self) -> float:
        return 10


class TestMhsFixture(_BeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the MHS entry.
    """

    entry_id = "mhs"
    sizes_key = "beams"
    size_instrument = "MHS"
    platform = "metop-c"
    footprints = (
        ("MHS", 817, 98.7, 0, 15.9, 15.9),
        ("MHS", 817, 98.7, 49.444, 27.1, 52.8),
    )

    def time_step(self) -> float:
        return 8 / 3


class TestAirsFixture(_BeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the AIRS entry, whose published footprint at the scan's edge
    does not meet the gate.
    """

    entry_id = "airs"
    sizes_key = "footprints"
    size_instrument = "AIRS"
    platform = "aqua"
    meets_published_gate = False
    footprints = (
        ("AIRS", 705, 98.2, 0, 13.5, 13.5),
        ("AIRS", 705, 98.2, 48.95, 21.4, 41.0),
    )

    def time_step(self) -> float:
        return 8 / 3


class TestAmsuaFixture(_BeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the AMSU-A entry, whose published footprint does not meet the
    gate.
    """

    entry_id = "amsua"
    swath_key = "swath_aqua"
    sizes_key = "footprints_aqua"
    size_instrument = "AMSU-A"
    platform = "aqua"
    meets_published_gate = False
    footprints = (("AMSU-A", 705, 98.2, 0, 45.0, 45.0),)

    def time_step(self) -> float:
        return 8.0


class TestAmsuaMetopBFixture(TestAmsuaFixture):
    """
    Regression tests of the AMSU-A entry's configurations of Metop-B, whose
    footprints are published in the ATOVS Level 1b Product Guide.
    """

    fixture_name = "amsua_metop_b"
    swath_key = "swath_metop_b"
    sizes_key = "footprints_metop_b"
    platform = "metop-b"
    meets_published_gate = True
    footprints = (
        ("AMSU-A", 833, 98.7, 0, 47.63, 47.63),
        ("AMSU-A", 833, 98.7, 48.33, 78.79, 146.89),
    )


class TestAmsuaMetopCFixture(TestAmsuaMetopBFixture):
    """
    Regression tests of the AMSU-A entry's configurations of Metop-C.
    """

    fixture_name = "amsua_metop_c"
    swath_key = "swath_metop_c"
    sizes_key = "footprints_metop_c"
    platform = "metop-c"


class TestAvhrrFixture(_BeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the AVHRR entry, whose published footprint does not meet the
    gate.
    """

    entry_id = "avhrr"
    sizes_key = "pixels"
    size_instrument = "AVHRR"
    platform = "metop-c"
    meets_published_gate = False
    footprints = (("AVHRR", 817, 98.7, 0, 1.1, 1.1),)

    def time_step(self) -> float:
        return 10


class TestTrmmPrFixture(_BeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the TRMM PR entry, whose published footprint at the scan's edge
    does not meet the gate.
    """

    entry_id = "trmm_pr"
    sizes_key = "beams"
    size_instrument = "PR"
    platform = "trmm"
    meets_published_gate = False
    footprints = (
        ("PR", 403, 35, 0, 5.0, 5.0),
        ("PR", 403, 35, 17.0, 5.0, 5.0),
    )

    def time_step(self) -> float:
        return 10


class TestVirsFixture(_BeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the TRMM VIRS entry.
    """

    entry_id = "virs"
    sizes_key = "pixels"
    size_instrument = "VIRS"
    platform = "trmm"
    footprints = (("VIRS", 403, 35, 0, 2.4, 2.4),)

    def time_step(self) -> float:
        return 10


class TestCrisFixture(_ScannerFixture, unittest.TestCase):
    """
    Regression tests of the CrIS entry, whose pixels meet the gate of their
    positions but not that of the published dimensions of their footprints, so that
    the entry is partial.
    """

    entry_id = "cris"
    swath_key = "swath_noaa_20"
    sizes_key = "pixels_noaa_20"
    meets_published_gate = False
    meets_pixel_gate = True
    footprints = (
        ("CrIS", 824, 98.7, 0, 14.0, 14.0),
        ("CrIS", 824, 98.7, 49.43, 24.0, 48.0),
    )

    def time_step(self) -> float:
        return 8

    def recompute_pixel_differences(self) -> np.ndarray:
        instrument = self.satellite.get_instrument(0)
        orbit = self.satellite.orbit.to_gp_orbit()
        differences = []
        for seconds, cross, along, _, lat, lon in self.data["pixels"]:
            # at the time of its field of regard, offset from the scan's middle time
            offset = instrument.get_pixel_time_offset(int(cross))
            position = instrument.compute_projected_pixel_position(
                orbit.get_orbit_track(
                    self.day + timedelta(seconds=float(seconds) + offset)
                ),
                int(cross),
                int(along),
            )
            predicted = _ecef(position.longitude.degrees, position.latitude.degrees)
            differences.append(np.linalg.norm(predicted - _ecef(lon, lat)) / 1e3)
        return np.array(differences)

    def spacing_names(self, rows: np.ndarray) -> np.ndarray:
        return np.full(len(rows), "CrIS")


class TestCrisNoaa21Fixture(TestCrisFixture):
    """
    Regression tests of the CrIS entry's configurations of NOAA-21.
    """

    fixture_name = "cris_noaa_21"
    swath_key = "swath_noaa_21"
    sizes_key = "pixels_noaa_21"
    platform = "noaa-21"


class TestCrisSuomiNppFixture(TestCrisFixture):
    """
    Regression tests of the CrIS entry's configurations of Suomi NPP.
    """

    fixture_name = "cris_suomi_npp"
    swath_key = "swath_suomi_npp"
    sizes_key = "pixels_suomi_npp"
    platform = "suomi-npp"


class _StepSwathFixture(_SwathFixture):
    """
    Tests of swath configurations whose fixture passes were recomputed at a fixed
    time step.
    """

    step: float = 10

    def time_step(self) -> float:
        return self.step


class TestOmpsNmFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the OMPS Nadir Mapper entry's configuration of NOAA-21.
    """

    entry_id = "omps_nm"
    fixture_name = "omps_nm_noaa_21"
    swath_key = "swath_noaa_21"
    platform = "noaa-21"


class TestOmpsNmNoaa20Fixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the OMPS Nadir Mapper entry's configuration of NOAA-20.
    """

    entry_id = "omps_nm"
    fixture_name = "omps_nm_noaa_20"
    swath_key = "swath_noaa_20"
    platform = "noaa-20"


class TestOmpsNmSuomiNppFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the OMPS Nadir Mapper entry's configuration of Suomi NPP.
    """

    entry_id = "omps_nm"
    fixture_name = "omps_nm_suomi_npp"
    swath_key = "swath_suomi_npp"
    platform = "suomi-npp"


class TestCeresFixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the CERES entry, at the period of its records (6.6 s), whose
    published footprints (only at nadir) are not gated.
    """

    entry_id = "ceres"
    swath_key = "swath_noaa_20"
    sizes_key = "beams_noaa_20"
    size_instrument = "CERES"
    gates_published = False
    footprints = (
        ("CERES", 350, 35, 0, 16, 8),
        ("CERES", 705, 98.2, 0, 32, 16),
    )
    step = 6.6


class TestCeresSuomiNppFixture(TestCeresFixture):
    """
    Regression tests of the CERES entry's configurations of Suomi NPP (FM5).
    """

    fixture_name = "ceres_suomi_npp"
    swath_key = "swath_suomi_npp"
    sizes_key = "beams_suomi_npp"
    platform = "suomi-npp"


class TestHarp2Fixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the HARP2 entry's near-nadir view.
    """

    entry_id = "harp2"
    platform = "pace"


class TestSpexoneFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the SPEXone entry's nadir view.
    """

    entry_id = "spexone"
    platform = "pace"


class TestOco2NadirFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the OCO-2 entry in nadir mode.
    """

    entry_id = "oco2"
    fixture_name = "oco2_nadir"
    swath_key = "nadir"
    platform = "oco-2"


class TestOco2GlintFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the OCO-2 entry in glint mode, whose body points short of
    the sun glint.
    """

    entry_id = "oco2"
    fixture_name = "oco2_glint"
    swath_key = "glint"
    platform = "oco-2"


class TestEcostressFixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the ECOSTRESS entry, on the International Space Station,
    whose published pixel (only at nadir) is not gated.
    """

    entry_id = "ecostress"
    platform = "iss"
    sizes_key = "beams"
    size_instrument = "ECOSTRESS"
    gates_published = False
    footprints = (("ECOSTRESS", 400, 51.6, 0, 0.0753, 0.06851, -7.2427),)


class TestOciFixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the OCI entry, a cross-track scanner whose tilt follows a
    pitch profile scheduled by day, and whose published pixel (only at nadir) is not
    gated.
    """

    entry_id = "oci"
    platform = "pace"
    sizes_key = "beams"
    size_instrument = "OCI"
    gates_published = False
    footprints = (("OCI", 675, 98.0, 0, 1.05, 1.05),)


class TestEmitFixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the EMIT entry, on the International Space Station, whose
    published pixel (only at nadir) is not gated.
    """

    entry_id = "emit"
    platform = "iss"
    sizes_key = "pixels"
    size_instrument = "EMIT"
    gates_published = False
    footprints = (("EMIT", 400, 51.6, 0, 0.068, 0.062, -7.5608),)


class TestTropomiFixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the TROPOMI entry, whose views are analyzed as a union, and
    whose pixels, of parts of a curved line, miss the gate; its published pixel (only
    at nadir) is not gated.
    """

    entry_id = "tropomi"
    platform = "sentinel-5p"
    instrument_index = None
    sizes_key = "pixels"
    size_instrument = "TROPOMI pixels 128 to 304"
    gates_published = False
    meets_pixel_gate = False
    footprints = (("TROPOMI pixels 128 to 304", 824, 98.74, 0, 5.5, 3.5),)

    def recompute_pixel_differences(self) -> np.ndarray:
        # each row is the boundary at the start of a row of the product (or the end
        # of its last), in the part of the line that holds it, half a pixel to the
        # left of its pixel in TAT-C's numbering from the right
        parts = [
            tuple(int(n) for n in name.split("pixels ")[1].split(" to "))
            for name in self.names
        ]
        orbit = self.satellite.orbit.to_gp_orbit()
        differences = []
        for seconds, row, _, lat, lon in self.data["pixels"]:
            index = next(
                i
                for i, (first, last) in enumerate(parts)
                if first <= row < last or row == last == parts[-1][1]
            )
            first, last = parts[index]
            position = self.satellite.get_instrument(
                index
            ).compute_projected_pixel_position(
                orbit.get_orbit_track(self.day + timedelta(seconds=float(seconds))),
                (last - first) - 0.5 - (row - first),
                0,
            )
            predicted = _ecef(position.longitude.degrees, position.latitude.degrees)
            differences.append(np.linalg.norm(predicted - _ecef(lon, lat)) / 1e3)
        return np.array(differences)


class TestPoseidon4Fixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the Poseidon-4 entry's nadir view.
    """

    entry_id = "poseidon4"
    swath_key = "nadir"
    platform = "sentinel-6a"


class TestEarthcareMsiFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the EarthCARE MSI entry's swath, rolled away from the sun.
    """

    entry_id = "earthcare_msi"
    platform = "earthcare"


class TestAtlidFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the ATLID entry's view, pointed behind nadir.
    """

    entry_id = "atlid"
    swath_key = "profile"
    platform = "earthcare"


class TestCprFixture(_StepSwathFixture, unittest.TestCase):
    """
    Regression tests of the CPR entry's nadir view.
    """

    entry_id = "cpr"
    swath_key = "nadir"
    platform = "earthcare"


class TestBbrFixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the BBR entry's nadir view (instrument index 1), whose
    published footprints of the slanted views miss the gate.
    """

    entry_id = "bbr"
    swath_key = "views"
    platform = "earthcare"
    instrument_index = 1
    sizes_key = "pixels"
    size_instrument = "BBR nadir"
    meets_published_gate = False
    footprints = (
        ("BBR nadir", 393, 97.05, 0, 0.64, 0.64),
        ("BBR aft", 393, 97.05, 0, 1.876, 1.069, -50.3554),
        ("BBR fore", 393, 97.05, 0, 1.876, 1.069, 50.1645),
    )


class TestTropics03Fixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the TROPICS entry's configurations of TROPICS-03, at the
    period of its scans.
    """

    entry_id = "tropics"
    fixture_name = "tropics_03"
    swath_key = "swath_tropics_03"
    sizes_key = "beams_tropics_03"
    size_instrument = "TROPICS 118 GHz"
    platform = "tropics-03"
    footprints = tuple(
        ("TROPICS 118 GHz", 550, 33, angle, along, cross)
        for angle, along, cross in (
            (0, 23.0, 25.2),
            (6, 23.2, 25.5),
            (31.5, 27.5, 36.5),
            (45, 34.1, 58.3),
            (60, 54.5, 177.1),
        )
    )
    step = 2.0


class TestTropics05Fixture(TestTropics03Fixture):
    """
    Regression tests of the TROPICS entry's configurations of TROPICS-05.
    """

    fixture_name = "tropics_05"
    swath_key = "swath_tropics_05"
    sizes_key = "beams_tropics_05"
    platform = "tropics-05"


class TestTropics06Fixture(TestTropics03Fixture):
    """
    Regression tests of the TROPICS entry's configurations of TROPICS-06, whose
    pixels miss the gate on the day tested.
    """

    fixture_name = "tropics_06"
    swath_key = "swath_tropics_06"
    sizes_key = "beams_tropics_06"
    platform = "tropics-06"
    meets_pixel_gate = False


class TestIasiNgFixture(_GroupPixelFixture, unittest.TestCase):
    """
    Regression tests of the IASI-NG entry's configurations, at the period of its
    scans, whose published pixel (only at nadir) is not gated.
    """

    entry_id = "iasi_ng"
    platform = "metop-sga1"
    sizes_key = "fields_of_regard"
    size_instrument = "IASI-NG"
    gates_published = False
    footprints = (("IASI-NG", 835, 98.7, 0, 12, 12),)

    def time_step(self) -> float:
        return 15.561


class TestMwsFixture(_StepBeamScannerFixture, unittest.TestCase):
    """
    Regression tests of the MWS entry's configurations, at the period of its scans,
    whose pixels, projected at the time the product gives a scan, miss the gate.
    """

    entry_id = "mws"
    platform = "metop-sga1"
    sizes_key = "beams"
    size_instrument = "MWS 50.3-57.3 GHz"
    meets_pixel_gate = False
    footprints = (
        ("MWS 23.8-31.4 GHz", 827, 98.7, 0, 39.6, 39.6),
        ("MWS 23.8-31.4 GHz", 827, 98.7, 49.312, 67.6, 132.6),
        ("MWS 50.3-57.3 GHz", 827, 98.7, 0, 20.0, 20.0),
        ("MWS 50.3-57.3 GHz", 827, 98.7, 49.312, 34.2, 66.9),
        ("MWS 89-229 GHz", 827, 98.7, 0, 17.0, 17.0),
        ("MWS 89-229 GHz", 827, 98.7, 49.312, 29.0, 56.7),
    )
    step = 2.254


if __name__ == "__main__":
    unittest.main()
