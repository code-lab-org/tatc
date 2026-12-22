"""
Unit tests that the docstrings of the analysis functions name the columns of
their results.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import inspect
import re
import unittest
from datetime import datetime, time, timedelta, timezone

import geopandas as gpd
from shapely.geometry import Point, box

from tatc import analysis
from tatc.generation import generate_cells_uniform_spacing
from tatc.schemas import (
    CircularOrbit,
    GeosynchronousOrbit,
    GroundStation,
    Instrument,
    LimbSounder,
    OccultationReceiver,
    PointedInstrument,
    RadarStation,
    ReflectometryReceiver,
    Relay,
    Satellite,
    SunSynchronousOrbit,
    SurfacePlatform,
)

START = datetime(2026, 7, 1, tzinfo=timezone.utc)
END = START + timedelta(days=1)
HOURS = START + timedelta(hours=4)
TIMES = [START + timedelta(minutes=i) for i in range(6)]


def _get_satellite(name, instrument, true_anomaly=0):
    return Satellite(
        name=name,
        orbit=SunSynchronousOrbit(
            mean_altitude=705e3,
            equator_crossing_time=time(10, 30),
            epoch=START,
            true_anomaly=true_anomaly,
        ),
        instruments=[instrument],
    )


class TestResultColumns(unittest.TestCase):
    """
    Unit tests of the columns that docstrings name.
    """

    def check(self, name, *args, new_columns_of=None, **kwargs):
        """
        Checks that the docstring of an analysis function names every column
        of its results (but those of the data frame it adds columns to), and
        gets its results.
        """
        function = getattr(analysis, name)
        results = function(*args, **kwargs)
        self.assertGreater(len(results), 0, name)
        text = " ".join(inspect.getdoc(function).split())
        named = set(re.findall(r"`+([^`]+)`+", text))
        given = set() if new_columns_of is None else set(new_columns_of.columns)
        missing = [c for c in results.columns if c not in named | given]
        with self.subTest(function=name):
            self.assertEqual(missing, [], f"{name} does not name its columns")
        return results

    @classmethod
    def setUpClass(cls):
        camera = Instrument(name="Camera", field_of_regard=100)
        cls.first = _get_satellite("First", camera)
        cls.second = _get_satellite("Second", camera, 20)
        cls.imager = _get_satellite(
            "Imager",
            PointedInstrument(
                name="Imager",
                field_of_regard=60,
                cross_track_field_of_view=60,
                along_track_field_of_view=2,
                is_rectangular=True,
                cross_track_pixels=4,
                along_track_pixels=2,
            ),
        )
        cls.points = gpd.GeoDataFrame(
            geometry=[Point(-112, 33), Point(10, 60)], crs="EPSG:4326"
        )
        cls.observations = analysis.collect_observations(
            cls.points, [cls.first, cls.second], START, END
        )
        cls.transmitters = [
            Satellite(
                name=f"Transmitter {i}",
                orbit=CircularOrbit(
                    mean_altitude=20200e3,
                    inclination=55,
                    true_anomaly=45 * i,
                    right_ascension_ascending_node=60 * i,
                    epoch=START,
                ),
            )
            for i in range(6)
        ]

    def test_observations(self):
        """Observations of points and regions, and their statistics."""
        observations = self.check(
            "collect_observations", self.points, self.first, START, END
        )
        self.check(
            "collect_observations",
            self.points,
            self.first,
            START,
            END,
            omit_solar=False,
        )
        self.check(
            "collect_region_observations",
            box(-115, 31, -109, 37),
            self.first,
            START,
            END,
        )
        self.check("collect_platform_observations", self.points, self.first, START, END)
        periods = self.check("aggregate_observations", observations)
        reduced = self.check("reduce_observations", periods)
        cells = generate_cells_uniform_spacing(5000e3)
        self.check("grid_observations", reduced, cells, new_columns_of=cells)
        self.check(
            "count_observations", self.observations, START, END, timedelta(hours=6)
        )
        self.check(
            "find_coincident_observations",
            self.observations,
            max_time_difference=timedelta(hours=1),
        )

    def test_statistics(self):
        """Statistics of revisits, local times, and sampling errors."""
        # (columns of quantiles, and of bins, are named by an example)
        self.check("compute_revisit_statistics", self.observations, START, END)
        self.check("compute_local_time_coverage", self.observations, bins=1)
        self.check(
            "compute_local_time_trajectories",
            analysis.collect_orbit_track(self.first, TIMES),
        )
        self.check(
            "estimate_sampling_error",
            self.observations,
            START,
            END,
            timedelta(hours=3),
        )

    def test_samples(self):
        """Sizes and quality of samples."""
        observations = analysis.collect_observations(
            self.points, self.imager, START, START + timedelta(days=5)
        )
        for name in ("compute_sample_sizes", "compute_observation_quality"):
            self.check(name, observations, self.imager, new_columns_of=observations)

    def test_tracks(self):
        """Tracks, footprints, and pixels."""
        angles = {"platform_altaz": True, "solar_altaz": True}
        self.check(
            "collect_orbit_track",
            self.first,
            TIMES,
            orbit_output="velocity",
            sat_sunlit=True,
            solar_altaz=True,
            solar_beta=True,
        )
        self.check("collect_ground_track", self.imager, TIMES, **angles)
        self.check("collect_ground_pixels", self.imager, TIMES, **angles)
        self.check("collect_footprints", self.first, TIMES)
        self.check("compute_ground_track", self.first, TIMES)
        self.check("compute_ground_track", self.first, TIMES, dissolve_orbits=False)
        footprints = analysis.collect_ground_track([self.first, self.second], TIMES)
        self.check("dissolve_footprints", footprints)
        self.check(
            "find_coincident_ground_track",
            footprints,
            max_time_difference=timedelta(hours=1),
        )

    def test_fixed_platforms(self):
        """Tracks of radar stations and surface platforms."""
        radar = RadarStation(name="Radar", latitude=33, longitude=-112)
        self.check("collect_radar_track", radar, 2000)
        self.check("compute_radar_track", radar, 2000)
        tower = SurfacePlatform(
            name="Tower",
            latitude=33,
            longitude=-112,
            elevation=0,
            height=100,
            instruments=[Instrument(name="Camera", field_of_regard=60)],
        )
        self.check("collect_surface_track", tower)
        self.check("compute_surface_track", tower)

    def test_contacts(self):
        """Contacts, latencies, and lines of sight."""
        station = GroundStation(name="Station", latitude=78, longitude=15)
        downlinks = self.check("collect_downlinks", station, self.first, START, END)
        latencies = self.check(
            "compute_latencies",
            analysis.collect_observations(self.points, self.first, START, END),
            downlinks,
        )
        reduced = self.check("reduce_latencies", latencies)
        cells = generate_cells_uniform_spacing(5000e3)
        self.check("grid_latencies", reduced, cells, new_columns_of=cells)
        self.check("summarize_contacts", downlinks, START, END)
        self.check("collect_contact_gaps", downlinks, START, END)
        relay_satellite = Satellite(
            name="Geostationary",
            orbit=GeosynchronousOrbit(longitude=-100, epoch=START),
        )
        relay = Relay(name="Relay", satellites=[relay_satellite])
        self.check("collect_relay_contacts", relay, self.first, START, END)
        self.check("collect_crosslinks", [self.first, self.second], START, END)
        self.check(
            "collect_space_observations", self.first, START, END, relay_satellite
        )
        self.check("collect_imaging_opportunities", self.first, self.points, START, END)

    def test_soundings(self):
        """Occultations, limb soundings, reflections, and positioning."""
        receiver = _get_satellite("Receiver", OccultationReceiver(name="RO"))
        self.check("collect_occultations", receiver, self.transmitters, START, HOURS)
        self.check(
            "collect_ro_observations", self.first, self.transmitters, START, HOURS
        )
        scan = {
            "scan_azimuth": 90,
            "scan_elevations": [10e3, 20e3, 30e3],
            "scan_duration": timedelta(seconds=15),
        }
        self.check("collect_limb_observations", self.first, TIMES, **scan)
        sounder = _get_satellite("Sounder", LimbSounder(name="Limb", **scan))
        end = START + timedelta(minutes=2)
        self.check("collect_limb_soundings", sounder, START, end)
        self.check(
            "collect_sounding_observations",
            self.points,
            receiver,
            START,
            END,
            radius=2000e3,
            transmitters=self.transmitters,
        )
        reflectometer = _get_satellite("CYGNSS", ReflectometryReceiver(name="R"))
        self.check(
            "collect_reflections",
            reflectometer,
            self.transmitters,
            START,
            end,
            time_step=timedelta(minutes=1),
        )
        self.check("compute_dop", TIMES, Point(0, 0), self.transmitters, 0)


if __name__ == "__main__":
    unittest.main()
