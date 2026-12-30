"""
Unit tests for building blocks of constellations.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from datetime import datetime, time, timedelta, timezone
from zoneinfo import ZoneInfo

import numpy as np

import tatc.tradespace

from tatc.analysis import collect_orbit_track, find_repeat_ground_tracks

from tatc.catalog import build_payload
from tatc.schemas import (
    AttitudeSchedule,
    CircularOrbit,
    CommonGroundTrackConstellation,
    Instrument,
    MOGConstellation,
    RepeatGroundTrackOrbit,
    Satellite,
    SOCConstellation,
)
from tatc.tradespace import (
    Categorical,
    Choice,
    Derived,
    DeploymentSchedule,
    DesignSpace,
    Integer,
    Real,
    Repeat,
    Uncertain,
    build_constellation,
    count_planes,
    count_satellites,
    mog_space,
    planes_space,
    repeat_track_space,
    soc_space,
    sso_planes_space,
    walker_space,
)
from tatc.tradespace.missions.constellations import (
    Layout,
    Plane,
    hours_to_time,
    layout_of,
    plane_sizes,
    remove_failures,
)
from tatc.tradespace.missions.constellations import (
    WALKER,
    Layouts,
    MOGLayout,
    SOCLayout,
    SSOPlanesLayout,
    WalkerLayout,
)

EPOCH = datetime(2026, 1, 1, tzinfo=timezone.utc)
IMAGER = Instrument(name="imager", field_of_regard=60)


def _space():
    return DesignSpace(
        altitude=Real(600e3, 700e3, step=100e3),
        layout=Choice(
            walker=walker_space(
                inclination=Real(45, 60, step=15),
                planes=Integer(1, 3),
                per_plane=Integer(1, 2),
            ),
            sso=sso_planes_space(
                crossing=Real(9, 15, step=3),
                planes=Integer(1, 2),
                per_plane=Integer(1, 2),
            ),
        ),
        constraints=[lambda d: count_satellites(d.layout) - 4],
    )


class TestFragments(unittest.TestCase):
    """
    Unit tests for fragments of design spaces.
    """

    def test_enumeration(self):
        """Fragments enumerate their layouts, with constraints."""
        designs = _space().enumerate()
        walker = [d for d in designs if d.layout.choice == "walker"]
        sso = [d for d in designs if d.layout.choice == "sso"]
        # 2 altitudes x 2 inclinations x (planes, per plane, spacing) with at most
        # 4 satellites: 1x1, 1x2 (1 each), 2x1, 2x2 (2 each), 3x1 (3)
        self.assertEqual(len(walker), 2 * 2 * (1 + 1 + 2 + 2 + 3))
        # 6 plane designs: one plane (6), or two with different crossings
        # (6 x 6 - same-crossing pairs) / 2 unordered = 12
        self.assertEqual(len(sso), 2 * (6 + 12))
        for design in sso:
            crossings = [plane.crossing for plane in design.layout.planes]
            self.assertEqual(len(set(crossings)), len(crossings))
        self.assertTrue(all(count_satellites(d.layout) <= 4 for d in designs))

    def test_counts(self):
        """Satellites and planes are counted for each pattern of layout."""
        designs = _space().enumerate()
        walker = [d for d in designs if d.layout.choice == "walker"][-1]
        self.assertEqual(count_planes(walker.layout), walker.layout.planes)
        self.assertEqual(
            count_satellites(walker.layout),
            walker.layout.planes * walker.layout.per_plane,
        )
        sso = [d for d in designs if d.layout.choice == "sso"][-1]
        self.assertEqual(count_planes(sso.layout), sso.layout.planes.count)
        with self.assertRaises(ValueError):
            count_planes(sso)

    def test_defaults(self):
        """Fragments have default variables."""
        for fragment in (walker_space, sso_planes_space):
            with self.subTest(fragment.__name__):
                designs = DesignSpace(layout=fragment(altitude=500e3)).sample(20)
                self.assertGreater(len({design.key for design in designs}), 15)
                for design in designs:
                    satellites = build_constellation(
                        design.layout, IMAGER, epoch=EPOCH, altitude=500e3
                    )
                    self.assertEqual(len(satellites), count_satellites(design.layout))

    def test_single_constraint(self):
        """Fragments take a constraint, or a sequence of them."""

        def at_most_two(d):
            return count_satellites(d) <= 2

        fragments = {
            "walker": lambda c: walker_space(
                inclination=60,
                planes=Integer(1, 2),
                per_plane=Integer(1, 2),
                constraints=c,
            ),
            "sso": lambda c: sso_planes_space(
                crossing=Real(6, 9, step=3),
                planes=Integer(1, 2),
                per_plane=Integer(1, 2),
                constraints=c,
            ),
            "planes": lambda c: planes_space(
                inclination=60,
                planes=Integer(1, 2),
                per_plane=Integer(1, 2),
                constraints=c,
            ),
        }
        for name, fragment in fragments.items():
            single = DesignSpace(layout=fragment(at_most_two)).enumerate()
            listed = DesignSpace(layout=fragment([at_most_two])).enumerate()
            self.assertEqual([d.key for d in single], [d.key for d in listed], name)
            self.assertTrue(all(count_satellites(d.layout) <= 2 for d in single))
            self.assertLess(len(single), DesignSpace(layout=fragment(())).size())
        # the crossings of planes of sun-synchronous orbits are still distinct
        planes = DesignSpace(layout=fragments["sso"](at_most_two)).enumerate()
        for design in planes:
            crossings = [plane.crossing for plane in design.layout.planes]
            self.assertEqual(len(set(crossings)), len(crossings))


class TestBuild(unittest.TestCase):
    """
    Unit tests for building constellations.
    """

    def test_walker(self):
        """Walker layouts build the members of a Walker constellation."""
        space = DesignSpace(
            altitude=650e3,
            layout=walker_space(
                inclination=55, planes=3, per_plane=2, relative_spacing=1
            ),
        )
        design = space.enumerate()[0]
        satellites = build_constellation(
            design.layout, IMAGER, epoch=EPOCH, altitude=design.altitude, name="w"
        )
        self.assertEqual(len(satellites), 6)
        self.assertEqual(satellites[0].name, "w 1")
        self.assertEqual(satellites[0].instruments, [IMAGER])
        raans = {round(s.orbit.right_ascension_ascending_node, 6) for s in satellites}
        self.assertEqual(len(raans), 3)
        self.assertTrue(all(s.orbit.inclination == 55 for s in satellites))

    def test_sso(self):
        """Sun-synchronous layouts build evenly spaced satellites in their planes."""
        space = DesignSpace(
            layout=sso_planes_space(
                crossing=13.5,
                per_plane=4,
                planes=1,
                phase_fraction=Uncertain.uniform(0, 1),
                altitude=700e3,
            ),
        )
        design = space.enumerate()[0].realize(0)
        satellites = build_constellation(design.layout, [IMAGER], epoch=EPOCH)
        self.assertEqual(
            [s.name for s in satellites][:2], ["satellite 1-1", "satellite 1-2"]
        )
        anomalies = [s.orbit.true_anomaly for s in satellites]
        gaps = np.diff(np.unwrap(np.radians(anomalies)))
        np.testing.assert_allclose(np.degrees(gaps) % 360, 90)
        self.assertEqual(satellites[0].orbit.equator_crossing_time, time(13, 30))
        plane = design.layout.planes[0]
        self.assertAlmostEqual(anomalies[0], plane.true_anomaly)
        # a fraction of the 90 degrees between 4 evenly spaced satellites
        self.assertAlmostEqual(plane.true_anomaly, plane.phase_fraction * 90)

    def test_derived_planes(self):
        """Plane values may be derived from their index and enclosing values."""
        space = DesignSpace(
            size=Integer(1, 2),
            layout=sso_planes_space(
                crossing=Derived(lambda d: (13.5 + 12 * d.index / d.planes.count) % 24),
                planes=Integer(1, 3),
                per_plane=Derived(lambda d: d.size),
                ordered=True,
            ),
        )
        design = [d for d in space.enumerate() if len(d.layout.planes) == 3][-1]
        satellites = build_constellation(
            design.layout, IMAGER, epoch=EPOCH, altitude=830e3
        )
        self.assertEqual(len(satellites), 3 * design.size)
        times = sorted({s.orbit.equator_crossing_time for s in satellites})
        self.assertEqual(times, [time(13, 30), time(17, 30), time(21, 30)])

    def test_catalog_payloads(self):
        """Catalog entries are built with their validated attitude."""
        space = DesignSpace(
            sounder=Categorical(["atms", "cris"]),
            layout=sso_planes_space(crossing=13.5, per_plane=1, planes=1),
        )
        design = space.enumerate()[0]
        satellite = build_constellation(
            design.layout, design.sounder, epoch=EPOCH, altitude=830e3, time_step=30
        )[0]
        self.assertIsInstance(satellite, Satellite)
        self.assertIsNotNone(satellite.attitude)
        both = build_constellation(
            design.layout,
            ["atms:swath_noaa_20", "cris:swath_noaa_20"],
            epoch=EPOCH,
            altitude=830e3,
            time_step=30,
        )[0]
        self.assertEqual(len(both.instruments), 2)
        with self.assertRaisesRegex(ValueError, "different attitudes"):
            build_constellation(
                design.layout,
                ["atms", "oco2:glint"],
                epoch=EPOCH,
                altitude=830e3,
                time_step=30,
            )
        tilted = build_constellation(
            design.layout,
            "oci",
            epoch=EPOCH,
            altitude=830e3,
            time_step=30,
            start=EPOCH,
            end=EPOCH + timedelta(days=2),
        )[0]
        self.assertIsInstance(tilted.attitude, AttitudeSchedule)
        # the grade and platform select the catalog configuration
        selected = build_constellation(
            design.layout,
            "atms",
            epoch=EPOCH,
            altitude=830e3,
            time_step=30,
            grade="sample_size",
            platform="noaa-21",
        )[0]
        expected = build_payload(
            "atms",
            orbit=selected.orbit,
            grade="sample_size",
            platform="noaa-21",
            time_step=30,
        )
        self.assertEqual(selected.instruments, expected.instruments)
        self.assertNotEqual(selected.instruments, satellite.instruments)
        with self.assertWarnsRegex(UserWarning, "was tested on"):
            build_constellation(
                design.layout,
                "atms",
                epoch=EPOCH,
                altitude=830e3,
                time_step=30,
                platform="metop-b",
            )
        custom = build_constellation(
            design.layout,
            lambda name, orbit: Satellite(name=name, orbit=orbit, instruments=[IMAGER]),
            epoch=EPOCH,
            altitude=830e3,
        )[0]
        self.assertEqual(custom.instruments, [IMAGER])
        with self.assertRaises(ValueError):
            build_constellation(design.layout, IMAGER, epoch=EPOCH)

    def test_hours_to_time(self):
        """Hours convert to times of day, wrapping and rounding to seconds."""
        self.assertEqual(hours_to_time(13.5), time(13, 30))
        self.assertEqual(hours_to_time(15.9), time(15, 54))
        self.assertEqual(hours_to_time(24.25), time(0, 15))
        self.assertEqual(hours_to_time(10.9999999), time(11, 0))


class TestFailures(unittest.TestCase):
    """
    Unit tests for failures of satellites.
    """

    def test_remove_failures(self):
        """Failures depend on the seed and position, common to every design."""
        satellites = [
            Satellite(name=f"s{k}", orbit=_orbit(), instruments=[IMAGER])
            for k in range(200)
        ]
        survivors = remove_failures(satellites, 0.25, seed=7)
        self.assertAlmostEqual(len(survivors) / 200, 0.75, delta=0.08)
        # the first 10 satellites fail alike in a design of 10
        first = {s.name for s in remove_failures(satellites[:10], 0.25, seed=7)}
        self.assertEqual(first, {s.name for s in survivors if int(s.name[1:]) < 10})
        self.assertEqual(len(remove_failures(satellites, 0.25, seed=None)), 200)
        self.assertEqual(remove_failures(satellites, 1.0, seed=3), [])
        with self.assertRaises(ValueError):
            remove_failures(satellites, 1.5, seed=3)


def _orbit():
    from tatc.schemas import (
        SunSynchronousOrbit,
    )  # pylint: disable=import-outside-toplevel

    return SunSynchronousOrbit(
        altitude=700e3, equator_crossing_time="10:30", epoch=EPOCH
    )


def _walker(**kwargs):
    """The satellites of a Walker layout (on its own) of given values."""
    values = {
        "inclination": 55.0,
        "planes": 3,
        "per_plane": 4,
        "relative_spacing": 1,
        "configuration": "delta",
        **kwargs,
    }
    space = DesignSpace(layout=walker_space(**values))
    (design,) = space.enumerate()
    return design, build_constellation(
        design.layout, IMAGER, epoch=EPOCH, altitude=700e3
    )


def _orbits(satellites):
    """The (node, anomaly) of each satellite, as a set, ignoring names."""
    return {
        (
            round(s.orbit.right_ascension_ascending_node % 360, 6) % 360,
            round(s.orbit.true_anomaly % 360, 6) % 360,
        )
        for s in satellites
    }


class TestWalkerPhase(unittest.TestCase):
    """
    Unit tests for the phase and node of the lead satellite of Walker layouts.
    """

    def test_fractions(self):
        """Fractions give angles of the intervals of distinct constellations."""
        design, satellites = _walker(phase_fraction=0.5, node_fraction=0.25)
        self.assertAlmostEqual(design.layout.true_anomaly, 0.5 * 360 / 4)
        self.assertAlmostEqual(design.layout.node, 0.25 * 360 / 3)
        self.assertAlmostEqual(satellites[0].orbit.true_anomaly, 45)
        self.assertAlmostEqual(satellites[0].orbit.right_ascension_ascending_node, 30)
        star, _ = _walker(configuration="star", node_fraction=0.25)
        self.assertAlmostEqual(star.layout.node, 90)

    def test_symmetries(self):
        """A whole interval of phase or node gives the same constellation."""
        _, base = _walker()
        _, phased = _walker(phase_fraction=1.0)
        self.assertEqual(_orbits(phased), _orbits(base))
        # a shift of node by 360 / planes is a shift of phase by
        # -360 * relative_spacing / satellites (a fraction of -1 / planes)
        _, noded = _walker(node_fraction=1.0)
        _, shifted = _walker(phase_fraction=-1 / 3)
        self.assertEqual(_orbits(noded), _orbits(shifted))
        self.assertNotEqual(_orbits(noded), _orbits(base))
        # fractions within the intervals give other constellations
        _, half = _walker(phase_fraction=0.5)
        self.assertNotEqual(_orbits(half), _orbits(base))

    def test_uncertain_and_designed(self):
        """Fractions are design variables or uncertain parameters."""
        space = DesignSpace(
            layout=walker_space(
                inclination=55.0,
                planes=Integer(1, 2),
                per_plane=2,
                relative_spacing=0,
                phase_fraction=Uncertain.uniform(0, 1),
                node_fraction=Real(0, 0.5, step=0.5),
            )
        )
        designs = space.enumerate()
        self.assertEqual(len(designs), 4)
        realized = designs[-1].realize(0)
        fraction = realized.layout.phase_fraction
        self.assertTrue(0 <= fraction < 1)
        self.assertAlmostEqual(realized.layout.true_anomaly, fraction * 180)
        self.assertAlmostEqual(realized.layout.node, 0.5 * 180)
        # the same draw in every design (common random numbers)
        self.assertEqual(designs[0].realize(0).layout.phase_fraction, fraction)


def _minutes(value):
    """Minutes of a time of day."""
    return value.hour * 60 + value.minute + value.second / 60


def _single(space):
    """The only design of a design space."""
    (design,) = space.enumerate()
    return design


class TestTrains(unittest.TestCase):
    """
    Unit tests for trains of satellites in planes.
    """

    def _build(self, **kwargs):
        space = DesignSpace(
            layout=sso_planes_space(crossing=13.5, per_plane=3, planes=1, **kwargs)
        )
        return build_constellation(
            _single(space).layout, IMAGER, epoch=EPOCH, altitude=700e3
        )

    def test_same_ground_track(self):
        """A train on the same ground track crosses at later local times."""
        satellites = self._build(interval=10)
        crossings = [_minutes(s.orbit.equator_crossing_time) for s in satellites]
        np.testing.assert_allclose(np.diff(crossings), [10, 10], atol=0.05)
        # each trails the one ahead by 10 minutes of a ~99 minute orbit
        anomalies = [s.orbit.true_anomaly for s in satellites]
        lags = np.mod(-np.diff(anomalies), 360)
        np.testing.assert_allclose(lags, 360 * 10 / 98.8, rtol=0.01)
        self.assertEqual(
            [s.name for s in satellites], [f"satellite 1-{k}" for k in (1, 2, 3)]
        )

    def test_same_plane(self):
        """A train in the same plane crosses at the same local time."""
        satellites = self._build(interval=10, repeat_ground_track=False)
        crossings = {_minutes(s.orbit.equator_crossing_time) for s in satellites}
        self.assertEqual(len(crossings), 1)

    def test_phase_fraction(self):
        """Phases are fractions of the interval of distinct planes."""
        even = self._build(phase_fraction=0.25)
        self.assertAlmostEqual(even[0].orbit.true_anomaly, 0.25 * 120)
        # a whole interval moves each satellite onto the next
        shifted = self._build(phase_fraction=1.0)
        self.assertEqual(
            sorted(round(s.orbit.true_anomaly % 360, 6) for s in shifted),
            sorted(round(s.orbit.true_anomaly % 360, 6) for s in self._build()),
        )
        # a train has no such symmetry: its interval is 360 degrees
        train = self._build(phase_fraction=0.25, interval=10)
        self.assertAlmostEqual(train[0].orbit.true_anomaly, 90)

    def test_interval_variable(self):
        """The interval is a design variable that may be evenly spaced."""
        space = DesignSpace(
            layout=sso_planes_space(
                crossing=13.5, per_plane=2, planes=1, interval=Categorical([None, 5])
            )
        )
        designs = space.enumerate()
        self.assertEqual(len(designs), 2)
        built = [
            build_constellation(d.layout, IMAGER, epoch=EPOCH, altitude=700e3)
            for d in designs
        ]
        self.assertAlmostEqual(built[0][1].orbit.true_anomaly, 180)
        self.assertLess(np.mod(-built[1][1].orbit.true_anomaly, 360), 30)
        with self.assertRaises(ValueError):
            self._build(interval=0)


class TestPlanes(unittest.TestCase):
    """
    Unit tests for planes of inclined orbits.
    """

    def test_uncertain_nodes(self):
        """Nodes are uncertain by default, drawn for each replicate."""
        space = DesignSpace(
            layout=planes_space(inclination=30.0, per_plane=2, planes=Integer(1, 3)),
            constraints=[lambda d: count_satellites(d.layout) <= 4],
        )
        designs = space.enumerate()
        self.assertEqual(len(designs), 2)
        realized = designs[1].realize(3)
        nodes = [plane.node for plane in realized.layout.planes]
        self.assertTrue(all(0 <= node < 360 for node in nodes))
        self.assertNotEqual(nodes[0], nodes[1])
        satellites = build_constellation(
            realized.layout, IMAGER, epoch=EPOCH, altitude=550e3
        )
        self.assertEqual(len(satellites), 4)
        self.assertEqual(count_planes(realized.layout), 2)
        self.assertAlmostEqual(
            satellites[2].orbit.right_ascension_ascending_node, nodes[1]
        )
        self.assertEqual(satellites[0].orbit.inclination, 30)

    def test_designed_nodes_and_trains(self):
        """Nodes may be designed, and planes may be trains."""
        space = DesignSpace(
            layout=planes_space(
                inclination=Real(30, 60, step=30),
                node=Real(0, 90, step=90),
                per_plane=2,
                planes=1,
                interval=5,
                repeat_ground_track=False,
            )
        )
        designs = space.enumerate()
        self.assertEqual(len(designs), 4)
        satellites = build_constellation(
            designs[-1].layout, IMAGER, epoch=EPOCH, altitude=550e3
        )
        self.assertEqual(
            {s.orbit.right_ascension_ascending_node for s in satellites}, {90}
        )
        self.assertEqual({s.orbit.inclination for s in satellites}, {60})


class TestStreetsOfCoverage(unittest.TestCase):
    """
    Unit tests for streets-of-coverage layouts.
    """

    def test_derived_planes(self):
        """The planes and satellites in each are those of the constellation."""
        space = DesignSpace(
            layout=soc_space(swath_width=4000e3, inclination=60.0, altitude=700e3)
        )
        (design,) = space.enumerate()
        soc = SOCConstellation(
            name="soc",
            orbit=CircularOrbit(altitude=700e3, inclination=60, epoch=EPOCH),
            swath_width=4000e3,
            packing_distance=1,
        )
        self.assertEqual(design.layout.planes, soc.get_number_planes())
        self.assertEqual(design.layout.per_plane, soc.get_satellites_per_plane())
        self.assertIsInstance(layout_of(design.layout), SOCLayout)
        satellites = build_constellation(design.layout, IMAGER, epoch=EPOCH)
        self.assertEqual(_orbits(satellites), _orbits(soc.generate_members()))
        self.assertEqual(satellites[0].name, "satellite 1")
        self.assertEqual(count_planes(design.layout), design.layout.planes)
        self.assertEqual(
            plane_sizes(design.layout), [design.layout.per_plane] * design.layout.planes
        )

    def test_altitude_outside(self):
        """The altitude may be decided outside the fragment, before it."""
        space = DesignSpace(
            altitude=Real(500e3, 1000e3, step=500e3),
            layout=soc_space(swath_width=6000e3, inclination=90.0),
        )
        low, high = space.enumerate()
        self.assertGreater(count_satellites(low.layout), count_satellites(high.layout))
        satellites = build_constellation(
            high.layout, IMAGER, epoch=EPOCH, altitude=high.altitude
        )
        self.assertEqual(len(satellites), count_satellites(high.layout))
        # the fragment keeps the altitude its planes were derived at, which
        # builds its satellites whatever altitude is given
        self.assertEqual(high.layout.altitude, high.altitude)
        for given in (None, 500e3):
            built = build_constellation(
                high.layout, IMAGER, epoch=EPOCH, altitude=given
            )
            self.assertEqual(len(built), count_satellites(high.layout))
            self.assertAlmostEqual(built[0].orbit.mean_altitude, 1000e3)

    def test_constraints(self):
        """Constraints of the fragment limit the satellites it derives."""
        space = DesignSpace(
            layout=soc_space(
                swath_width=Categorical([4000e3, 6000e3]),
                inclination=90.0,
                altitude=1000e3,
                constraints=[lambda d: d.planes * d.per_plane <= 50],
            )
        )
        (design,) = space.enumerate()
        self.assertEqual(design.layout.swath_width, 6000e3)

    def test_fractions(self):
        """The node of the lead satellite of polar planes is of 360 degrees."""
        for inclination, polar in [(60.0, False), (90.0, True)]:
            space = DesignSpace(
                layout=soc_space(
                    swath_width=6000e3,
                    inclination=inclination,
                    altitude=1000e3,
                    phase_fraction=0.5,
                    node_fraction=0.5,
                )
            )
            (design,) = space.enumerate()
            layout = design.layout
            self.assertAlmostEqual(layout.true_anomaly, 180 / layout.per_plane)
            self.assertAlmostEqual(layout.node, 180 if polar else 180 / layout.planes)
            satellites = build_constellation(layout, IMAGER, epoch=EPOCH)
            self.assertAlmostEqual(
                satellites[0].orbit.right_ascension_ascending_node,
                layout.node,
            )


class TestMutualOrbitingGroup(unittest.TestCase):
    """
    Unit tests for mutual orbiting groups.
    """

    def test_build(self):
        """A group is a single plane of the satellites of the constellation."""
        space = DesignSpace(
            layout=mog_space(
                parallel_axis=100e3,
                transverse_axis=50e3,
                inclination=60.0,
                node=30.0,
                satellites=3,
                phase_fraction=0.25,
                altitude=500e3,
            )
        )
        (design,) = space.enumerate()
        self.assertEqual(design.layout.true_anomaly, 90)
        self.assertIsInstance(layout_of(design.layout), MOGLayout)
        satellites = build_constellation(design.layout, IMAGER, epoch=EPOCH)
        mog = MOGConstellation(
            name="mog",
            orbit=CircularOrbit(
                altitude=500e3,
                inclination=60,
                right_ascension_ascending_node=30,
                true_anomaly=90,
                epoch=EPOCH,
            ),
            parallel_axis=100e3,
            transverse_axis=50e3,
            number_satellites=3,
        )
        self.assertEqual(
            [s.orbit for s in satellites], [m.orbit for m in mog.generate_members()]
        )
        self.assertEqual(
            [s.name for s in satellites], ["satellite 1", "satellite 2", "satellite 3"]
        )
        self.assertEqual(count_satellites(design.layout), 3)
        self.assertEqual(count_planes(design.layout), 1)

    def test_defaults(self):
        """By default, the inclination and number of satellites are designed."""
        space = DesignSpace(
            layout=mog_space(parallel_axis=100e3, transverse_axis=50e3, altitude=500e3)
        )
        self.assertEqual(space.size(), 5 * 5)


def _get_track(orbit, times):
    """The longitudes and latitudes (degrees) of an orbit at times."""
    track = collect_orbit_track(Satellite(name="s", orbit=orbit), times).geometry
    return np.array([track.x, track.y]).T


class TestRepeatTracks(unittest.TestCase):
    """
    Unit tests for satellites on a repeat ground track.
    """

    def _get_layout(self, *args, **options):
        (design,) = DesignSpace(layout=repeat_track_space(*args, **options)).enumerate()
        return design.layout

    def test_enumeration(self):
        """The tracks are those found, with their altitudes and inclinations."""
        tracks = find_repeat_ground_tracks((700e3, 800e3), 5)
        space = DesignSpace(layout=repeat_track_space(tracks, crossing=10.5))
        designs = [d.layout for d in space.enumerate()]
        # (up to 4 satellites in a plane, and no more than the days)
        self.assertEqual(len(designs), sum(min(4, days) for days in tracks.days))
        for row in tracks.itertuples():
            for layout in designs:
                if (layout.revolutions, layout.days) == (row.revolutions, row.days):
                    self.assertEqual(layout.track, f"{row.revolutions}/{row.days}")
                    self.assertAlmostEqual(layout.altitude, row.altitude, places=6)
                    self.assertAlmostEqual(
                        layout.inclination, row.inclination, places=9
                    )
        self.assertEqual(count_satellites(designs[-1]), 4)
        self.assertEqual(count_planes(designs[-1]), 1)

    def test_common_track(self):
        """
        The satellites follow the ground track of the first, each by its delay,
        whole days within a plane, and the first is where its phase and node, or
        crossing time, place it.
        """
        times = [EPOCH + timedelta(minutes=97 * k) for k in range(12)]
        for tracks, options, delays in (
            (
                [(143, 10)],
                {"crossing": 22.5, "per_plane": 2, "phase_fraction": 0.3},
                [[0, 5]],
            ),
            (
                (233, 16),
                {"crossing": 10.5, "planes": 2, "per_plane": 3, "ascending": False},
                [[0, 5, 11], [2.5, 8.5, 13.5]],
            ),
            (
                "127/10",
                {
                    "inclination": 66.0,
                    "planes": 3,
                    "per_plane": 1,
                    "phase_fraction": 0.2,
                    "node_fraction": 0.5,
                },
                [[0], [10 / 3], [20 / 3]],
            ),
            ([(15, 1)], {"inclination": 50, "planes": 2, "per_plane": 1}, [[0], [0.5]]),
        ):
            with self.subTest(tracks=tracks):
                layout = self._get_layout(tracks, **options)
                found = layout_of(layout)
                for plane, expected in zip(found.delays(), delays):
                    np.testing.assert_allclose(plane, expected)
                orbits = found.orbits(EPOCH)
                first = orbits[0][0]
                day = (
                    first.to_gp_orbit().get_repeat_cycle().total_seconds() / layout.days
                )
                members = CommonGroundTrackConstellation(
                    name="c",
                    orbit=first,
                    delays=[
                        timedelta(seconds=day * delay)
                        for plane in found.delays()
                        for delay in plane
                    ],
                ).generate_members()
                orbits = [orbit for plane in orbits for orbit in plane]
                self.assertEqual(len(orbits), len(members))
                for orbit, member in zip(orbits, members):
                    self.assertIsInstance(orbit, RepeatGroundTrackOrbit)
                    # (the last ascending node before the epoch)
                    self.assertLessEqual(orbit.get_epoch(), EPOCH)
                    self.assertLess(EPOCH - orbit.get_epoch(), timedelta(hours=2))
                    difference = _get_track(orbit, times) - _get_track(
                        member.orbit, times
                    )
                    difference = (difference + 180) % 360 - 180
                    np.testing.assert_allclose(difference, 0, atol=2e-3)
                if "crossing" in options:
                    crossing = options["crossing"]
                    crossing += 0 if options.get("ascending", True) else 12
                    self.assertAlmostEqual(
                        first.get_local_time_ascending_node(), crossing % 24, places=3
                    )
                circular = CircularOrbit(
                    altitude=layout.altitude,
                    inclination=layout.inclination,
                    true_anomaly=360 * options.get("phase_fraction", 0),
                    right_ascension_ascending_node=(
                        first.to_gp_orbit().elements[0].ra_of_asc_node
                        if "crossing" in options
                        else 360 * options.get("node_fraction", 0) / options["planes"]
                    ),
                    epoch=EPOCH,
                )
                difference = _get_track(first, [EPOCH]) - _get_track(circular, [EPOCH])
                np.testing.assert_allclose(difference, 0, atol=0.3)

    def test_planes(self):
        """The planes are evenly spaced in node, and names are by plane."""
        layout = self._get_layout(
            [(29, 2)], inclination=60, planes=3, per_plane=2, node_fraction=0.25
        )
        self.assertEqual(plane_sizes(layout), [2, 2, 2])
        self.assertAlmostEqual(layout.node, 30)
        satellites = build_constellation(layout, IMAGER, epoch=EPOCH, name="r")
        self.assertEqual(satellites[2].name, "r 2-1")
        nodes = [s.orbit.to_gp_orbit().elements[0].ra_of_asc_node for s in satellites]
        # (the nodes of the last passes, up to an orbit before the epoch)
        offsets = (np.array(nodes) - np.repeat([30, 150, 270], 2) + 180) % 360 - 180
        np.testing.assert_allclose(offsets, 0, atol=0.6)

    def test_describe(self):
        """The description names the track, orbit, and satellites."""
        for options, expected in (
            ({"crossing": 10.5}, "Repeat 143/10 SSO 10:30 at 796.1 km: 1 x 2"),
            (
                {"crossing": 10.5, "ascending": False},
                "Repeat 143/10 SSO 10:30 descending at 796.1 km: 1 x 2",
            ),
            ({"inclination": 60}, "Repeat 143/10 60 deg at 742.0 km: 1 x 2"),
        ):
            layout = self._get_layout([(143, 10)], per_plane=2, **options)
            self.assertEqual(layout_of(layout).describe(), expected)
        space = DesignSpace(
            layout=repeat_track_space(
                [(143, 10)], crossing=Uncertain.uniform(9, 11), per_plane=2
            )
        )
        (design,) = space.enumerate()
        self.assertEqual(
            layout_of(design.layout).describe(), "Repeat 143/10 SSO at 796.1 km: 1 x 2"
        )
        with self.assertRaisesRegex(ValueError, "realized"):
            build_constellation(design.layout, IMAGER, epoch=EPOCH)
        realized = design.realize(0)
        self.assertEqual(
            len(build_constellation(realized.layout, IMAGER, epoch=EPOCH)), 2
        )

    def test_enclosing_crossing(self):
        """The altitude is of the layout's inclination, whatever encloses it."""
        layout = repeat_track_space([(127, 10)], inclination=66.0, per_plane=1)
        for children in (
            {"crossing": 10.5, "layout": layout},
            {"layout": layout, "crossing": 10.5},
        ):
            with self.subTest(order=list(children)):
                (design,) = DesignSpace(**children).enumerate()
                ((orbit,),) = layout_of(design.layout).orbits(EPOCH)
                self.assertAlmostEqual(
                    design.layout.altitude, orbit.get_mean_altitude(), places=6
                )

    def test_uncertain_inclination(self):
        """The altitude is that of an uncertain inclination, once realized."""
        space = DesignSpace(
            layout=repeat_track_space(
                [(143, 10)], inclination=Uncertain.uniform(50, 60), per_plane=2
            )
        )
        (design,) = space.enumerate()
        self.assertTrue(np.isnan(design.layout.altitude))
        with self.assertRaisesRegex(ValueError, "realized"):
            build_constellation(design.layout, IMAGER, epoch=EPOCH)
        layouts = [design.realize(k).layout for k in range(2)]
        self.assertNotEqual(layouts[0].inclination, layouts[1].inclination)
        for layout in layouts:
            for orbit in layout_of(layout).orbits(EPOCH)[0]:
                self.assertAlmostEqual(orbit.inclination, layout.inclination)
                self.assertAlmostEqual(
                    layout.altitude, orbit.get_mean_altitude(), places=6
                )

    def test_clock_change(self):
        """Satellites are in the same places for an epoch in any time zone."""
        layout = self._get_layout(
            [(143, 10)], crossing=10.5, per_plane=1, phase_fraction=0.5
        )
        # (clocks change between the last ascending node and the epoch)
        epoch = datetime(2026, 3, 8, 3, 30, tzinfo=ZoneInfo("America/New_York"))
        ((orbit,),) = layout_of(layout).orbits(epoch)
        ((expected,),) = layout_of(layout).orbits(epoch.astimezone(timezone.utc))
        self.assertEqual(
            orbit.get_epoch().astimezone(timezone.utc), expected.get_epoch()
        )
        self.assertAlmostEqual(orbit.get_local_time_ascending_node(), 10.5, places=3)

    def test_track_of_table(self):
        """A track may be a pair of the values of the table of those found."""
        tracks = find_repeat_ground_tracks((700e3, 800e3), 3)
        layout = self._get_layout(
            (tracks.revolutions[0], tracks.days[0]), crossing=10.5, per_plane=1
        )
        self.assertEqual(layout.track, f"{tracks.revolutions[0]}/{tracks.days[0]}")

    def test_constraints(self):
        """A plane has no more satellites than the days of the cycle."""
        space = DesignSpace(
            layout=repeat_track_space(
                [(15, 1), (29, 2), (44, 3)],
                crossing=10.5,
                per_plane=Integer(1, 3),
                constraints=lambda d: d.per_plane != 2,
            )
        )
        found = {(d.layout.track, d.layout.per_plane) for d in space.enumerate()}
        self.assertEqual(found, {("15/1", 1), ("29/2", 1), ("44/3", 1), ("44/3", 3)})

    def test_invalid(self):
        """Tracks and orbits that do not fit together are errors."""
        inclined = find_repeat_ground_tracks((700e3, 800e3), 3, 60)
        for tracks, options, message in (
            ([(28, 2)], {}, "common factor"),
            ([15], {}, "revolutions and days"),
            (["15"], {}, "revolutions and days"),
            ([(0, 1)], {}, "positive"),
            ([], {}, "at least one"),
            (inclined, {}, "inclination of the layout"),
            (inclined, {"inclination": 61}, "inclination of the layout"),
            ([(15, 1)], {"inclination": 60, "crossing": 10}, "either"),
            ([(15, 1)], {"node_fraction": 0.5}, "crossing time"),
        ):
            with self.subTest(message=message, tracks=str(tracks)[:20]):
                with self.assertRaisesRegex(ValueError, message):
                    repeat_track_space(tracks, **options)
        self.assertIsInstance(repeat_track_space(inclined, inclination=60), DesignSpace)
        # (an inclination that is designed has other altitudes than those found)
        self.assertIsInstance(
            repeat_track_space(inclined, inclination=Categorical([50, 60])), DesignSpace
        )


class TestMixedLayouts(unittest.TestCase):
    """
    Unit tests for constellations of several layouts.
    """

    def test_list_of_layouts(self):
        """Several layouts are built and counted together."""
        space = DesignSpace(
            inclined=walker_space(
                inclination=65.0, planes=1, per_plane=2, relative_spacing=0
            ),
            polar=sso_planes_space(
                crossing=13.5, per_plane=1, planes=2, distinct=False
            ),
        )
        design = _single(space)
        layouts = [design.inclined, design.polar]
        satellites = build_constellation(layouts, IMAGER, epoch=EPOCH, altitude=700e3)
        self.assertEqual(
            [s.name for s in satellites],
            ["satellite A 1", "satellite A 2", "satellite B 1-1", "satellite B 2-1"],
        )
        self.assertEqual(count_satellites(layouts), 4)
        self.assertEqual(count_planes(layouts), 3)

    def test_repeat_of_choice(self):
        """A repetition of a choice of layouts is a variable mix of shells."""
        space = DesignSpace(
            shells=Repeat(
                Choice(
                    walker=walker_space(
                        inclination=65.0, planes=1, per_plane=2, relative_spacing=0
                    ),
                    sso=sso_planes_space(crossing=13.5, per_plane=1, planes=1),
                ),
                count=Integer(1, 2),
            )
        )
        designs = space.enumerate()
        self.assertEqual(len(designs), 2 + 4)
        mixed = [
            d for d in designs if [s.choice for s in d.shells] == ["walker", "sso"]
        ]
        (design,) = mixed
        satellites = build_constellation(
            design.shells, IMAGER, epoch=EPOCH, altitude=700e3
        )
        self.assertEqual(len(satellites), 3)
        self.assertEqual(count_satellites(design.shells), 3)
        self.assertEqual(count_planes(design.shells), 2)

    def test_choice_of_repeat(self):
        """A choice between a layout and a repetition of layouts."""
        shell = walker_space(
            inclination=65.0, planes=1, per_plane=2, relative_spacing=0
        )
        space = DesignSpace(layout=Choice(one=shell, two=Repeat(shell, count=2)))
        designs = space.enumerate()
        self.assertEqual([count_planes(d.layout) for d in designs], [1, 2])
        self.assertEqual([count_satellites(d.layout) for d in designs], [2, 4])

    def test_describe_uncertain_crossing(self):
        """A layout of an uncertain crossing time describes itself before it is
        realized."""
        (design,) = DesignSpace(
            layout=sso_planes_space(
                crossing=Uncertain.uniform(6, 18), planes=1, per_plane=2
            )
        ).enumerate()
        self.assertEqual(
            layout_of(design.layout).describe(), "SSO: 2 at an uncertain time"
        )


class _Pair(Layout):
    """Two satellites in each of two planes of given nodes, for the tests."""

    def __init__(self, nodes, altitude=None):
        self.nodes, self.altitude = nodes, altitude

    def planes(self):
        return [Plane(2, node) for node in self.nodes]

    def orbits(self, epoch, altitude=None):
        altitude = self.altitude if altitude is None else altitude
        return [
            [
                CircularOrbit(
                    altitude=altitude,
                    inclination=50,
                    right_ascension_ascending_node=node,
                    true_anomaly=anomaly,
                    epoch=epoch,
                )
                for anomaly in (0, 180)
            ]
            for node in self.nodes
        ]


class TestLayout(unittest.TestCase):
    """
    Unit tests for layouts.
    """

    def test_layout_of(self):
        """The values of each fragment are those of a layout."""
        designs = _space().enumerate()
        walker = next(d for d in designs if d.layout.choice == "walker")
        sso = next(d for d in designs if d.layout.choice == "sso")
        self.assertIsInstance(layout_of(walker.layout), WalkerLayout)
        self.assertIsInstance(layout_of(sso.layout), SSOPlanesLayout)
        both = layout_of([walker.layout, sso.layout])
        self.assertIsInstance(both, Layouts)
        self.assertEqual(both.satellites, count_satellites(walker.layout) + 1)
        self.assertIs(layout_of(both), both)
        planes = layout_of(sso.layout).planes()
        self.assertEqual(planes[0].values.crossing, sso.layout.planes[0].crossing)
        self.assertIsNone(layout_of(walker.layout).planes()[0].values)
        with self.assertRaises(ValueError):
            layout_of({"pattern": "flower"})
        # the values of a fragment name its pattern (not a type of satellite)
        self.assertEqual(walker.layout.value.pattern, WALKER)
        self.assertIs(tatc.tradespace.layout_of, layout_of)

    def test_walker_planes(self):
        """The satellites of a Walker layout follow each other plane by plane."""
        space = DesignSpace(
            layout=walker_space(
                inclination=60.0, planes=3, per_plane=2, relative_spacing=1
            )
        )
        layout = layout_of(_single(space).layout)
        self.assertEqual([p.satellites for p in layout.planes()], [2, 2, 2])
        orbits = layout.orbits(EPOCH, 700e3)
        nodes = [{o.right_ascension_ascending_node for o in plane} for plane in orbits]
        self.assertEqual(nodes, [{0.0}, {120.0}, {240.0}])
        self.assertEqual(
            [s.name for s in layout.build(IMAGER, epoch=EPOCH, altitude=700e3)],
            [f"satellite {k}" for k in range(1, 7)],
        )
        with self.assertRaises(ValueError):
            layout.orbits(EPOCH)  # no altitude

    def test_custom_layout(self):
        """Other layouts are built, counted, and deployed as the others."""
        layout = _Pair([0, 90], altitude=600e3)
        satellites = build_constellation(layout, IMAGER, epoch=EPOCH)
        self.assertEqual(
            [s.name for s in satellites],
            ["satellite 1-1", "satellite 1-2", "satellite 2-1", "satellite 2-2"],
        )
        self.assertEqual(satellites[2].orbit.right_ascension_ascending_node, 90)
        self.assertEqual(count_satellites(layout), 4)
        self.assertEqual(count_planes(layout), 2)
        self.assertEqual(plane_sizes(layout), [2, 2])
        # the nodes of the planes order their deployment (90, 45, then 0)
        schedule = DeploymentSchedule(
            years=3, production_rate=2, order=lambda index, node: -node
        )
        layouts = [layout, _Pair([45], altitude=600e3)]
        deployment = schedule.plan(layouts)
        self.assertEqual([launch.plane for launch in deployment.launches], [1, 2, 0])
        phases = deployment.phases(build_constellation(layouts, IMAGER, epoch=EPOCH))
        self.assertEqual([len(phase.satellites) for phase in phases], [2, 4, 6])

    def test_mismatched_orbits(self):
        """A layout whose orbits do not match its planes is not built."""

        class Short(_Pair):
            """A layout with an orbit missing."""

            def orbits(self, epoch, altitude=None):
                orbits = super().orbits(epoch, altitude)
                return [orbits[0][:1], *orbits[1:]]

        with self.assertRaises(ValueError):
            Short([0, 90], altitude=600e3).build(IMAGER, epoch=EPOCH)


class TestDescriptions(unittest.TestCase):
    """
    Unit tests for the descriptions of layouts, and their altitudes.
    """

    def test_describe(self):
        """Layouts describe themselves briefly."""
        from tatc.tradespace.missions.constellations import (
            layout_of,
        )  # pylint: disable=import-outside-toplevel

        walker = _single(
            DesignSpace(
                layout=walker_space(
                    inclination=60, planes=3, per_plane=4, relative_spacing=1
                )
            )
        ).layout
        self.assertEqual(
            layout_of(walker).describe(), "Walker 60 deg: 3 x 4 (spacing 1)"
        )
        self.assertIn("Walker 60 deg", repr(layout_of(walker)))
        sso = _single(
            DesignSpace(
                layout=sso_planes_space(
                    crossing=Derived(lambda d: [6, 13.5][d.index]),
                    planes=2,
                    per_plane=Integer(1, 1),
                    ordered=True,
                )
            )
        ).layout
        self.assertEqual(str(layout_of(sso)), "SSO: 1 at 06:00, 1 at 13:30")
        mixed = layout_of([walker, sso])
        self.assertEqual(
            mixed.describe(),
            "Walker 60 deg: 3 x 4 (spacing 1); SSO: 1 at 06:00, 1 at 13:30",
        )
        mog = _single(
            DesignSpace(
                layout=mog_space(
                    parallel_axis=10e3,
                    transverse_axis=5e3,
                    inclination=45,
                    satellites=3,
                    altitude=500e3,
                )
            )
        ).layout
        self.assertEqual(
            layout_of(mog).describe(), "MOG 45 deg at 500 km: 3 satellites (10 x 5 km)"
        )

    def test_unrealized(self):
        """A layout of unrealized values (NaN) is not built."""
        space = DesignSpace(
            layout=walker_space(
                inclination=60,
                planes=1,
                per_plane=2,
                phase_fraction=Uncertain.uniform(0, 1),
            )
        )
        design = space.enumerate()[0]
        with self.assertRaisesRegex(ValueError, "realize"):
            build_constellation(design.layout, IMAGER, epoch=EPOCH, altitude=500e3)
        built = build_constellation(
            design.realize(0).layout, IMAGER, epoch=EPOCH, altitude=500e3
        )
        self.assertEqual(len(built), 2)

    def test_describe_planes(self):
        """Planes and streets of coverage describe themselves briefly, and other
        layouts by their numbers of planes and satellites."""
        for fragment, expected in (
            (
                planes_space(
                    inclination=60, node=370, per_plane=2, planes=1, interval=5
                ),
                "Planes: 2 at 60 deg (node 10 deg) (train, 5 min)",
            ),
            (
                soc_space(swath_width=4000e3, inclination=60.0, altitude=700e3),
                "SOC 60 deg at 700 km: {planes} x {per_plane}",
            ),
            (
                soc_space(swath_width=4000e3, inclination=90.0, altitude=700e3),
                "SOC polar 90 deg at 700 km: {planes} x {per_plane}",
            ),
        ):
            with self.subTest(expected=expected):
                layout = layout_of(_single(DesignSpace(layout=fragment)).layout)
                planes = layout.planes()
                self.assertEqual(
                    layout.describe(),
                    expected.format(planes=len(planes), per_plane=planes[0].satellites),
                )
        self.assertEqual(_Pair([0, 90]).describe(), "2 planes, 4 satellites")


class TestSOCElevation(unittest.TestCase):
    """
    Unit tests for streets-of-coverage fragments of a minimum elevation angle.
    """

    def test_min_elevation_angle(self):
        """A fragment of a minimum elevation angle derives the planes of the swath
        of that angle (the 4,012 satellites of the paper's 520 km, 50 deg shell)."""
        from tatc.tradespace import (  # pylint: disable=import-outside-toplevel
            Categorical,
            DesignSpace,
            count_satellites,
            soc_space,
        )
        from tatc.utils import (  # pylint: disable=import-outside-toplevel
            compute_field_of_regard,
            field_of_regard_to_swath_width,
        )

        swath = field_of_regard_to_swath_width(
            520e3, compute_field_of_regard(520e3, 50)
        )
        by_angle = DesignSpace(
            altitude=Categorical([520e3]),
            layout=soc_space(min_elevation_angle=50, inclination=50, polar=False),
        ).enumerate()[0]
        by_swath = DesignSpace(
            altitude=Categorical([520e3]),
            layout=soc_space(swath_width=swath, inclination=50, polar=False),
        ).enumerate()[0]
        self.assertEqual(count_satellites(by_angle.layout), 4012)
        self.assertEqual(
            (by_angle.layout.planes, by_angle.layout.per_plane),
            (by_swath.layout.planes, by_swath.layout.per_plane),
        )
        with self.assertRaises(ValueError):
            soc_space(swath_width=swath, min_elevation_angle=50)
        with self.assertRaises(ValueError):
            soc_space()
