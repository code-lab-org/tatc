"""
Unit tests for the transfers between orbits of the tatc.sizing module.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import math
import unittest
import warnings
from datetime import datetime, timedelta, timezone
from zoneinfo import ZoneInfo

import numpy as np

from tatc.analysis import collect_downlinks, collect_observations
from tatc.constants import EARTH_MEAN_RADIUS, EARTH_MU
from tatc.schemas import (
    CircularOrbit,
    GeneralPerturbationsOrbit,
    GeosynchronousOrbit,
    GroundStation,
    Instrument,
    KeplerianOrbit,
    Point,
    Satellite,
)
from tatc.sizing import (
    OrbitError,
    OrbitTransfer,
    compute_transfer_delta_v,
    find_flyovers,
    get_argument_of_latitude,
    get_mean_elements,
    plan_launch_transfers,
    plan_plane_change,
    plan_transfer,
    plan_transfer_to,
)
from tatc.sizing._transfer_plans import split_hohmann
from tatc.utils import compute_hohmann_delta_v

START = datetime(2027, 1, 1, tzinfo=timezone.utc)
DAY = timedelta(days=1)
THRUST = 1.1667e-4  # the electrospray CubeSat of McGrath and Macdonald (2020)


def circular(altitude, inclination, **fields):
    """Gets a circular orbit of an epoch at the start."""
    return CircularOrbit(
        mean_altitude=altitude, inclination=inclination, epoch=START, **fields
    )


def wrap(angle):
    """Wraps an angle to [-180, 180) degrees."""
    return (angle + 180) % 360 - 180


def mean_state(element, time):
    """Gets the mean node and argument of latitude SGP4 propagates (degrees)."""
    satrec = element.to_satrec()
    days = (time - element.epoch) / DAY
    error, _, _ = satrec.sgp4(satrec.jdsatepoch, satrec.jdsatepochF + days)
    assert error == 0
    return math.degrees(satrec.Om), math.degrees(satrec.om + satrec.mm)


class TestPlanTransfer(unittest.TestCase):
    """
    Tests the transfers that `plan_transfer` plans.
    """

    def assert_arrives(self, orbit, transfer):
        """
        Asserts that SGP4 propagates the orbit of a transfer to the changes it
        reports, relative to a satellite in the final orbit from the start.
        """
        final = transfer.orbit.elements[-1]
        node, latitude = mean_state(orbit.to_gp_orbit().elements[0], transfer.start)
        reference = final.model_copy(
            update={
                "epoch": transfer.start,
                "ra_of_asc_node": node % 360,
                "arg_of_pericenter": 0.0,
                "mean_anomaly": latitude % 360,
            }
        )
        later = transfer.end + 10 * DAY
        moved, still = mean_state(final, later), mean_state(reference, later)
        self.assertAlmostEqual(wrap(moved[0] - still[0] - transfer.node_change), 0, 4)
        self.assertAlmostEqual(wrap(moved[1] - still[1] - transfer.phase_change), 0, 3)

    def test_cosmic(self):
        """
        Tests the transfer of COSMIC's satellites: a wait in the injection orbit
        for 30 degrees of the node, then the raise of McGrath and Macdonald
        (2020), of 151.7 m/s by their spherical radius.
        """
        orbit = circular(516e3, 72)
        transfer = plan_transfer(orbit, START, altitude=800e3, node_change=-30)
        self.assertAlmostEqual(transfer.delta_v, 151.7, delta=0.6)
        self.assertAlmostEqual(transfer.duration / DAY, 96.8, delta=0.2)
        self.assertAlmostEqual(transfer.node_change, -30)
        self.assertAlmostEqual(transfer.drift_altitude, 516e3, 3)
        self.assertEqual(len(transfer.maneuvers), 1)
        self.assertEqual(transfer.maneuvers[0].end, transfer.end)
        self.assert_arrives(orbit, transfer)

    def test_published_deployment(self):
        """
        Tests the least-delta-v deployment of four planes from one launch of
        McGrath and Macdonald (2020, Table 3): 940, 1,878, and 2,816 days, and
        3 for the plane raised at once.
        """
        orbit = circular(500e3, 60)
        for node, days in ((-90, 940), (-180, 1878), (-270, 2816)):
            with self.subTest(node=node):
                transfer = plan_transfer(
                    orbit,
                    START,
                    altitude=550e3,
                    node_change=node,
                    acceleration=THRUST,
                )
                self.assertAlmostEqual(transfer.duration / DAY / days, 1, delta=0.005)
                self.assertAlmostEqual(transfer.delta_v, 27.5, delta=0.1)
        direct = plan_transfer(orbit, START, altitude=550e3, acceleration=THRUST)
        self.assertAlmostEqual(direct.duration / DAY, 3, delta=0.5)
        self.assertAlmostEqual(direct.duration.total_seconds() * THRUST, direct.delta_v)

    def test_delta_v_limit(self):
        """
        Tests that more delta-v arrives sooner, spending the limit.
        """
        orbit = circular(516e3, 72)
        durations = []
        for limit in (160, 200, 238, 300):
            transfer = plan_transfer(
                orbit, START, altitude=800e3, node_change=-30, delta_v=limit
            )
            self.assertLessEqual(transfer.delta_v, limit + 1e-6)
            self.assertAlmostEqual(transfer.delta_v, limit, delta=1e-4)
            self.assertAlmostEqual(transfer.node_change, -30)
            self.assertLess(transfer.drift_altitude, 516e3)
            self.assert_arrives(orbit, transfer)
            durations.append(transfer.duration)
        self.assertEqual(durations, sorted(durations, reverse=True))

    def test_duration_limit(self):
        """
        Tests that a limit of time gives the least delta-v, which a limit of
        that delta-v turns back into the time.
        """
        orbit = circular(516e3, 72)
        wanted = {"altitude": 800e3, "node_change": -30}
        slow = plan_transfer(orbit, START, duration=200 * DAY, **wanted)
        self.assertAlmostEqual(slow.drift_altitude, 516e3, 3)
        fast = plan_transfer(orbit, START, duration=60 * DAY, **wanted)
        self.assertLessEqual(fast.duration, 60 * DAY + timedelta(milliseconds=1))
        self.assertAlmostEqual(fast.duration / DAY, 60, 2)
        self.assertGreater(fast.delta_v, slow.delta_v)
        back = plan_transfer(orbit, START, delta_v=fast.delta_v, **wanted)
        self.assertAlmostEqual(back.duration / DAY, 60, 1)
        with self.assertRaises(ValueError):
            plan_transfer(
                orbit, START, duration=60 * DAY, delta_v=fast.delta_v - 1, **wanted
            )

    def test_phase(self):
        """
        Tests the changes of position in a plane, from the nearer side.
        """
        orbit = circular(
            510e3, 97.4, true_anomaly=350, right_ascension_ascending_node=5
        )
        for phase, below in ((60, True), (-60, False), (300, False)):
            with self.subTest(phase=phase):
                transfer = plan_transfer(orbit, START, phase_change=phase, delta_v=10)
                self.assertAlmostEqual(wrap(transfer.phase_change - phase), 0)
                self.assertEqual(transfer.drift_altitude < 510e3, below)
                self.assertAlmostEqual(transfer.delta_v, 10, delta=0.01)
                self.assertLess(abs(transfer.node_change), 0.05)
                self.assertEqual(len(transfer.maneuvers), 2)
                self.assert_arrives(orbit, transfer)

    def test_node_and_phase(self):
        """
        Tests that targets of both reach the phase, and the node within half a
        revolution of phase.
        """
        orbit = circular(516e3, 72)
        for phase in range(-180, 180, 45):
            with self.subTest(phase=phase):
                transfer = plan_transfer(
                    orbit,
                    START,
                    altitude=800e3,
                    node_change=-30,
                    phase_change=phase,
                    delta_v=200,
                )
                self.assertAlmostEqual(wrap(transfer.phase_change - phase), 0, 6)
                self.assertAlmostEqual(transfer.node_change, -30, delta=0.25)
                self.assert_arrives(orbit, transfer)

    def test_node_and_phase_with_inclination(self):
        """
        Tests that targets of both are reached with a change of inclination,
        by which the phase may recur so slowly that the node would drift tens
        of degrees until it does.
        """
        orbit = circular(800e3, 72)
        for change, limits in (
            (-1, {"duration": 200 * DAY}),
            (-2, {"duration": 200 * DAY}),
            (1, {"delta_v": 300}),
        ):
            with self.subTest(change=change):
                transfer = plan_transfer(
                    orbit,
                    START,
                    node_change=-30,
                    phase_change=60,
                    inclination_change=change,
                    **limits,
                )
                self.assertAlmostEqual(transfer.phase_change, 60, 6)
                self.assertAlmostEqual(transfer.node_change, -30, delta=1)
                self.assert_arrives(orbit, transfer)

    def test_inclination(self):
        """
        Tests that a change of inclination costs as `compute_transfer_delta_v`
        and is reached.
        """
        orbit = circular(500e3, 60)
        transfer = plan_transfer(orbit, START, altitude=600e3, inclination_change=-1)
        self.assertAlmostEqual(
            transfer.delta_v, compute_transfer_delta_v(500e3, 600e3, -1)
        )
        self.assertAlmostEqual(transfer.orbit.elements[-1].inclination, 59)
        plane = plan_transfer(orbit, START, inclination_change=1)
        self.assertEqual(plane.duration, timedelta(0))
        self.assertAlmostEqual(plane.orbit.elements[-1].inclination, 61)
        self.assert_arrives(orbit, transfer)

    def test_hohmann_phase(self):
        """
        Tests that the step of a Hohmann transfer gains the phase of its
        ellipse, half a revolution, between any altitudes, in either direction.
        """
        for altitudes in ((510e3, 560e3), (516e3, 2752e3), (5900e3, 500e3)):
            with self.subTest(altitudes=altitudes):
                radii = [EARTH_MEAN_RADIUS + altitude for altitude in altitudes]
                times = split_hohmann(*radii)
                self.assertAlmostEqual(
                    sum(times), math.pi * math.sqrt((sum(radii) / 2) ** 3 / EARTH_MU), 6
                )
                stepped = sum(
                    t * math.sqrt(EARTH_MU / r**3) for t, r in zip(times, radii)
                )
                self.assertAlmostEqual(math.degrees(stepped), 180, 6)
        low, high = EARTH_MEAN_RADIUS + 510e3, EARTH_MEAN_RADIUS + 560e3
        half = math.pi * math.sqrt(((low + high) / 2) ** 3 / EARTH_MU)
        transfer = plan_transfer(circular(510e3, 60), START, altitude=560e3)
        self.assertAlmostEqual(transfer.duration.total_seconds(), half, 3)
        self.assertAlmostEqual(transfer.delta_v, compute_hohmann_delta_v(low, high))

    def test_spiral(self):
        """
        Tests that spirals of strong thrust approach impulses, and that their
        phase converges with their steps.
        """
        orbit = circular(500e3, 60)
        wanted = {"altitude": 550e3, "node_change": -5}
        impulse = plan_transfer(orbit, START, **wanted)
        strong = plan_transfer(orbit, START, acceleration=1.0, **wanted)
        self.assertAlmostEqual(strong.duration / impulse.duration, 1, 3)
        self.assertAlmostEqual(strong.delta_v, impulse.delta_v, 2)
        phases = [
            plan_transfer(
                orbit, START, altitude=550e3, acceleration=THRUST, steps=steps
            ).phase_change
            for steps in (20, 400)
        ]
        self.assertAlmostEqual(phases[0], phases[1], delta=0.01)
        transfer = plan_transfer(orbit, START, acceleration=THRUST, **wanted)
        self.assertEqual(len(transfer.orbit.elements), 22)
        self.assert_arrives(orbit, transfer)

    def test_unchanged(self):
        """
        Tests a transfer to the orbit itself.
        """
        orbit = circular(500e3, 60)
        transfer = plan_transfer(orbit, START)
        self.assertEqual(transfer.maneuvers, [])
        self.assertEqual(transfer.delta_v, 0)
        self.assertEqual(transfer.duration, timedelta(0))
        self.assertEqual(transfer.orbit.elements, orbit.to_gp_orbit().elements)
        self.assertEqual(len(transfer.to_frame()), 0)
        self.assertIn("delta_v", transfer.to_frame())

    def test_same_altitude(self):
        """
        Tests that the altitude of the orbit itself, given explicitly, is no
        change, whatever the rounding of its mean motion.
        """
        for altitude in (500e3, 516e3, 550e3, 600e3, 700e3, 800e3):
            with self.subTest(altitude=altitude):
                transfer = plan_transfer(
                    circular(altitude, 60), START, altitude=altitude
                )
                self.assertEqual(transfer.maneuvers, [])
                self.assertEqual(transfer.duration, timedelta(0))

    def test_time_zone(self):
        """
        Tests that a transfer from a time in another time zone, whose clocks
        change before its arrival, is the same as from that time in UTC.
        """
        orbit = circular(516e3, 72)
        wanted = {"altitude": 800e3, "node_change": -30}
        zone = ZoneInfo("America/New_York")
        utc = plan_transfer(orbit, START, **wanted)
        local = plan_transfer(orbit, START.astimezone(zone), **wanted)
        self.assertNotEqual(local.start.utcoffset(), local.end.utcoffset())
        self.assertEqual(local.end.astimezone(timezone.utc), utc.end)
        self.assertEqual(local.duration, utc.duration)
        for a, b in zip(local.maneuvers, utc.maneuvers):
            self.assertEqual(a.start.astimezone(timezone.utc), b.start)
            self.assertEqual(a.end.astimezone(timezone.utc), b.end)
        a, b = local.orbit.elements[-1], utc.orbit.elements[-1]
        self.assertEqual(a.epoch.astimezone(timezone.utc), b.epoch)
        self.assertAlmostEqual(a.mean_anomaly, b.mean_anomaly, 6)

    def test_round_trip(self):
        """
        Tests that a transfer is read back from what it writes.
        """
        transfer = plan_transfer(circular(500e3, 60), START, altitude=550e3)
        for copy in (
            OrbitTransfer.model_validate_json(transfer.model_dump_json()),
            OrbitTransfer.model_validate(transfer.model_dump()),
        ):
            self.assertEqual(copy, transfer)
            self.assertEqual(copy.delta_v, transfer.delta_v)

    def test_continues(self):
        """
        Tests a transfer of the orbit of another transfer, and one that starts
        before the epoch of its orbit.
        """
        orbit = circular(500e3, 60)
        first = plan_transfer(orbit, START, altitude=550e3)
        second = plan_transfer(first.orbit, START + 5 * DAY, altitude=600e3)
        self.assertEqual(len(second.orbit.elements), 3)
        self.assertEqual(second.orbit.elements[:2], first.orbit.elements)
        self.assertAlmostEqual(second.maneuvers[0].initial_altitude, 550e3, 3)
        # interrupted before its raise, the satellite is in its first orbit
        waiting = plan_transfer(orbit, START, altitude=550e3, node_change=-1)
        early = plan_transfer(waiting.orbit, START + DAY, altitude=600e3)
        self.assertAlmostEqual(early.maneuvers[0].initial_altitude, 500e3, 3)
        self.assertEqual(len(early.orbit.elements), 2)
        # elements switched midway between their epochs, by default
        sets = [circular(500e3, 60), circular(520e3, 60)]
        sets[1] = sets[1].model_copy(update={"epoch": START + 10 * DAY})
        pair = GeneralPerturbationsOrbit(
            elements=[s.to_gp_orbit().elements[0] for s in sets]
        )
        for days, altitude, count in ((4, 500e3, 2), (6, 520e3, 3)):
            moved = plan_transfer(pair, START + days * DAY, altitude=600e3)
            self.assertAlmostEqual(moved.maneuvers[0].initial_altitude, altitude, 3)
            self.assertEqual(len(moved.orbit.elements), count)
        before = plan_transfer(orbit, START - 3 * DAY, altitude=550e3)
        self.assertEqual(before.orbit.elements[0].epoch, START - 3 * DAY)
        np.testing.assert_allclose(
            before.orbit.get_orbit_track(START - 3 * DAY).position.km,
            orbit.to_gp_orbit().get_orbit_track(START - 3 * DAY).position.km,
            atol=0.01,
        )

    def test_observations(self):
        """
        Tests that observations over a transfer are those of the orbits before
        and after its maneuver.
        """
        orbit = circular(500e3, 60)
        transfer = plan_transfer(orbit, START + DAY, altitude=560e3)
        switch = transfer.orbit.element_switch_times[0]
        self.assertAlmostEqual(
            (switch - transfer.start) / (transfer.end - transfer.start), 0.5, 2
        )
        instruments = [Instrument(name="Camera", field_of_regard=90)]
        point = Point(id=0, latitude=40, longitude=-100)

        def collect(orbit, start, end):
            satellite = Satellite(name="A", orbit=orbit, instruments=instruments)
            return list(collect_observations(point, satellite, start, end).epoch)

        after = GeneralPerturbationsOrbit(elements=transfer.orbit.elements[-1:])
        expected = collect(orbit, START, switch) + collect(
            after, switch, START + 3 * DAY
        )
        self.assertGreater(len(expected), 4)
        epochs = collect(transfer.orbit, START, START + 3 * DAY)
        self.assertEqual(len(epochs), len(expected))
        for epoch, other in zip(epochs, expected):
            self.assertLess(abs((epoch - other).total_seconds()), 0.01)

    def test_observations_after_raise(self):
        """
        Tests that observations and downlinks after a transfer to a much
        higher orbit are those of that orbit, which sees farther than the
        first.
        """
        transfer = plan_transfer(circular(500e3, 72), START, altitude=1200e3)
        after = GeneralPerturbationsOrbit(elements=transfer.orbit.elements[-1:])
        instruments = [Instrument(name="Camera", field_of_regard=170)]
        points = [
            Point(id=k, latitude=-75 + 30 * k, longitude=-170 + 60 * k)
            for k in range(6)
        ]
        station = GroundStation(
            name="G", latitude=64, longitude=-147, min_elevation_angle=5
        )
        window = transfer.end, transfer.end + 2 * DAY
        observed, contacts = (
            [
                collect(target, satellite, *window)
                for satellite in (
                    Satellite(name="A", orbit=orbit, instruments=instruments)
                    for orbit in (transfer.orbit, after)
                )
            ]
            for collect, target in (
                (collect_observations, points),
                (collect_downlinks, station),
            )
        )
        for moved, expected in (observed, contacts):
            self.assertGreater(len(expected), 10)
            self.assertEqual(len(moved), len(expected))
            for column in ("start", "end"):
                errors = (
                    moved[column].reset_index(drop=True)
                    - expected[column].reset_index(drop=True)
                ).dt.total_seconds()
                self.assertLess(errors.abs().max(), 0.01)

    def test_close_limits(self):
        """Limits within which few drifts are do not hide the transfers that are."""
        orbit = circular(500e3, 51.6)
        duration = timedelta(days=5, hours=13, minutes=50)
        least = plan_transfer(orbit, START, phase_change=60, duration=duration)
        for delta_v in (10.2, 12, least.delta_v):
            found = plan_transfer(
                orbit, START, phase_change=60, duration=duration, delta_v=delta_v
            )
            self.assertAlmostEqual(found.delta_v, least.delta_v)
        with self.assertRaises(ValueError):
            plan_transfer(orbit, START, phase_change=60, duration=duration, delta_v=9.9)
        # the least time, or just above it
        soonest = plan_transfer(orbit, START, phase_change=60, delta_v=1e4).duration
        for margin in (timedelta(0), timedelta(seconds=1)):
            found = plan_transfer(
                orbit, START, phase_change=60, duration=soonest + margin
            )
            self.assertLessEqual(found.duration, soonest + margin + DAY / 1e6)

    def test_own_limits(self):
        """A transfer is within its own delta-v and time, whatever their rounding."""
        orbit = circular(500e3, 51.6)
        for options in ({"altitude": 600e3}, {"altitude": 720e3, "node_change": -20}):
            first = plan_transfer(orbit, START, **options)
            for limits in (
                {"duration": first.duration},
                {"delta_v": first.delta_v},
                {"duration": first.duration, "delta_v": first.delta_v},
            ):
                with self.subTest(options=options, limits=limits):
                    found = plan_transfer(orbit, START, **options, **limits)
                    self.assertLess(found.delta_v, first.delta_v + 1e-5)

    def test_unreachable(self):
        """
        Tests the errors of changes that no transfer reaches.
        """
        orbit = circular(516e3, 72)
        cases = {
            "the wrong way without a limit": {"altitude": 800e3, "node_change": 30},
            "no drift without a limit": {"phase_change": 60},
            "too little delta-v": {"altitude": 800e3, "delta_v": 100},
            "too little time": {"node_change": -30, "duration": DAY},
        }
        for name, arguments in cases.items():
            with self.subTest(name), self.assertRaises(ValueError):
                plan_transfer(orbit, START, **arguments)
        with self.assertRaises(ValueError):  # polar orbits do not precess
            plan_transfer(circular(516e3, 90), START, node_change=5, delta_v=300)

    def test_invalid(self):
        """
        Tests the errors of orbits that are not modeled and invalid arguments.
        """
        eccentric = KeplerianOrbit(
            semimajor_axis=8000e3, eccentricity=0.1, inclination=60, epoch=START
        )
        with self.assertRaises(OrbitError):
            plan_transfer(eccentric, START, altitude=800e3)
        with self.assertRaises(OrbitError):
            plan_transfer(GeosynchronousOrbit(epoch=START, longitude=0), START)
        orbit = circular(500e3, 60)
        with self.assertRaises(OrbitError):
            plan_transfer(orbit, START, altitude=20000e3)
        for arguments in (
            {"altitude": -7000e3},
            {"delta_v": 0},
            {"duration": timedelta(0)},
            {"acceleration": -1.0},
            {"steps": 0},
            {"inclination_change": 130},
            {"inclination_change": 1, "acceleration": 1e-3},
        ):
            with self.subTest(arguments), self.assertRaises(ValueError):
                plan_transfer(orbit, START, **arguments)
        with self.assertRaises(ValueError):
            plan_transfer(orbit, datetime(2027, 1, 1), altitude=600e3)


def placed(altitude, inclination, node=0, latitude=0):
    """Gets a circular orbit of a node and argument of latitude (degrees)."""
    return circular(
        altitude,
        inclination,
        right_ascension_ascending_node=node % 360,
        true_anomaly=latitude % 360,
    )


def get_misses(transfer, target, after=timedelta(days=20)):
    """
    Gets the node and argument of latitude (degrees) of a satellite relative to
    its target after a transfer, by SGP4.
    """
    time = transfer.end + after
    places = []
    for orbit in (transfer.orbit, target.to_gp_orbit()):
        satrec = orbit.elements[-1].to_satrec()
        minutes = (time - orbit.elements[-1].epoch).total_seconds() / 60
        satrec.sgp4_tsince(minutes)
        places.append(np.degrees([satrec.Om, satrec.om + satrec.mm]))
    return tuple((places[0] - places[1] + 180) % 360 - 180)


class TestOldElements(unittest.TestCase):
    """
    Test cases for satellites whose orbits have drag, or a repeat cycle, until they
    start to maneuver, long after their epochs.
    """

    def setUp(self):
        self.start = START + 20 * DAY
        element = circular(500e3, 50, true_anomaly=70).to_gp_orbit().elements[0]
        self.orbits = [
            GeneralPerturbationsOrbit(
                elements=[element.model_copy(update={"bstar": 3e-4})]
            ),
            GeneralPerturbationsOrbit(
                elements=[element], remove_drag=True, repeat_cycle=5 * DAY
            ),
        ]

    def assert_close(self, orbit, other, time, limit):
        """Asserts that satellites are within a distance (kilometers) at a time."""
        positions = [
            item.get_orbit_track([time]).position.km for item in (orbit, other)
        ]
        self.assertLess(np.linalg.norm(positions[0] - positions[1]), limit)

    def test_mean_elements(self):
        for orbit in self.orbits:
            element = get_mean_elements(orbit, self.start)
            self.assertFalse(element.has_drag)
            followed = GeneralPerturbationsOrbit(elements=[element])
            self.assert_close(orbit, followed, self.start, 0.5)
            self.assert_close(orbit, followed, self.start + DAY, 1)
            # (far from where it would be without drag, or a repeat cycle, until then)
            free = GeneralPerturbationsOrbit(elements=orbit.elements, remove_drag=True)
            with self.assertRaises(AssertionError):
                self.assert_close(orbit, free, self.start, 500)

    def test_maneuvers(self):
        for orbit in self.orbits:
            for transfer in (
                plan_transfer(orbit, self.start, phase_change=20, duration=3 * DAY),
                plan_plane_change(orbit, self.start, node_change=1),
                plan_transfer_to(
                    orbit,
                    GeneralPerturbationsOrbit(
                        elements=[
                            get_mean_elements(orbit, self.start).model_copy(
                                update={"mean_anomaly": 10.0}
                            )
                        ]
                    ),
                    self.start,
                    duration=3 * DAY,
                ),
            ):
                self.assertIsNone(transfer.orbit.repeat_cycle)
                self.assert_close(orbit, transfer.orbit, self.start, 0.5)

    def test_flyovers(self):
        # a flyover that needs no maneuver is of the satellite as it is
        place = Point(latitude=34, longitude=-118)
        for orbit in self.orbits:
            flyovers = find_flyovers(
                orbit,
                place,
                self.start,
                self.start + 3 * DAY,
                swath_width=1000e3,
                delta_v=0,
            )
            self.assertGreater(len(flyovers), 0)
            satellite = Satellite(
                name="Imager",
                orbit=orbit,
                instruments=[Instrument(name="Camera").with_swath_width(500e3, 1100e3)],
            )
            looks = collect_observations(
                place, satellite, self.start, self.start + 3 * DAY
            )
            for flyover in flyovers:
                self.assertLess(
                    (looks.epoch - flyover.time).abs().min(), timedelta(seconds=30)
                )

    def test_decayed(self):
        element = circular(300e3, 50).to_gp_orbit().elements[0]
        orbit = GeneralPerturbationsOrbit(
            elements=[element.model_copy(update={"bstar": 1e-3})]
        )
        for plan in (
            get_mean_elements,
            lambda *args: plan_transfer(*args, phase_change=5, duration=DAY),
        ):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with self.assertRaisesRegex(OrbitError, "decayed"):
                    plan(orbit, START + 90 * DAY)


class TestTransferTo(unittest.TestCase):
    """
    Unit tests for transfers to the places of other satellites.
    """

    def test_place(self):
        """
        Tests that a satellite holds the position and nearly the node of its place,
        from planes on either side.
        """
        for node, latitude in ((20, 100), (340, 250), (0, 0)):
            target = placed(550e3, 53, node=node, latitude=latitude)
            with self.subTest(node):
                transfer = plan_transfer_to(
                    placed(400e3, 53), target, START, delta_v=150
                )
                self.assertLessEqual(transfer.delta_v, 150 + 1e-3)
                misses = get_misses(transfer, target)
                self.assertLess(abs(misses[0]), 0.75)
                self.assertLess(abs(misses[1]), 0.05)

    def test_thrust_with_drag(self):
        """Satellites whose inclinations drag changed apart move by continuous thrust,
        but not to another inclination."""

        def decaying(latitude, inclination=51.6):
            orbit = circular(500e3, inclination, true_anomaly=latitude).to_gp_orbit()
            element = orbit.elements[0].model_copy(update={"bstar": 1e-4})
            return orbit.model_copy(update={"elements": [element]})

        start, options = START + 3 * DAY, {"delta_v": 15, "acceleration": THRUST}
        transfer = plan_transfer_to(decaying(0), decaying(40), start, **options)
        self.assertLessEqual(transfer.delta_v, 15)
        self.assertLess(transfer.duration, 5 * DAY)
        with self.assertRaisesRegex(ValueError, "inclination"):
            plan_transfer_to(decaying(0), decaying(40, 51.7), start, **options)

    def test_same_orbit(self):
        """
        Tests a satellite that moves along its orbit, either way, or not at all.
        """
        orbit = placed(550e3, 53)
        ahead, behind = (
            plan_transfer_to(
                orbit, placed(550e3, 53, latitude=latitude), START, delta_v=10
            )
            for latitude in (60, 300)
        )
        self.assertAlmostEqual(ahead.duration / behind.duration, 1, delta=0.05)
        self.assertLess(ahead.drift_altitude, 550e3)
        self.assertGreater(behind.drift_altitude, 550e3)
        self.assertEqual(plan_transfer_to(orbit, orbit, START, delta_v=10).delta_v, 0)

    def test_epochs(self):
        """
        Tests that the target is that of the start, whatever the epoch of its orbit.
        """
        later = START + timedelta(days=300)
        target = placed(700e3, 53, node=30)
        transfer = plan_transfer_to(placed(550e3, 53), target, later, delta_v=150)
        self.assertLess(abs(get_misses(transfer, target)[0]), 0.75)

    def test_duration(self):
        """
        Tests that more time takes less delta-v.
        """
        target = placed(550e3, 53, node=10)
        months = [
            plan_transfer_to(
                placed(550e3, 53), target, START, duration=timedelta(days=days)
            ).delta_v
            for days in (60, 120)
        ]
        self.assertLess(months[1], 0.6 * months[0])

    def test_errors(self):
        """
        Tests places out of reach and arguments that are invalid.
        """
        orbit = placed(550e3, 53)
        with self.assertRaises(ValueError):
            plan_transfer_to(orbit, placed(800e3, 53), START, delta_v=10)
        with self.assertRaises(ValueError):
            plan_transfer_to(orbit, orbit, datetime(2027, 1, 1), delta_v=10)
        eccentric = KeplerianOrbit(
            semimajor_axis=8000e3, eccentricity=0.1, inclination=53, epoch=START
        )
        with self.assertRaises(OrbitError):
            plan_transfer_to(orbit, eccentric, START, delta_v=1000)


class TestPlaneChange(unittest.TestCase):
    """
    Test cases for changes of the orbit plane by one burn.
    """

    ORBIT = CircularOrbit(
        mean_altitude=1000e3, inclination=45, true_anomaly=70, epoch=START
    )

    def test_velocity(self):
        """The delta-v is that of Lee et al. (2025, arXiv 2401.11567, Table 8)."""
        for node, inclination, expected in (
            (5, 0, 453),
            (-5, 0, 453),
            (0, 5, 641),
            (0, -5, 641),
            (5, 5, 796),
            (-5, -5, 773),
        ):
            with self.subTest(node=node, inclination=inclination):
                transfer = plan_plane_change(
                    self.ORBIT, START, node_change=node, inclination_change=inclination
                )
                self.assertAlmostEqual(transfer.delta_v, expected, delta=1)
                self.assertEqual(len(transfer.maneuvers), 1)
                self.assertLessEqual(transfer.duration, timedelta(minutes=53))

    def test_continuous(self):
        """The burn changes the velocity by its own, and not the position."""
        instant = timedelta(milliseconds=1)
        for eccentricity in (0, 0.01):
            orbit = KeplerianOrbit(
                semimajor_axis=EARTH_MEAN_RADIUS + 1000e3,
                inclination=60,
                eccentricity=eccentricity,
                perigee_argument=50,
                true_anomaly=200,
                epoch=START,
            )
            transfer = plan_plane_change(
                orbit, START + DAY, node_change=-2, inclination_change=1
            )
            track = transfer.orbit.get_orbit_track(
                [transfer.end - instant, transfer.end + instant]
            )
            # (but for the periodic terms of SGP4, of each plane)
            jump = np.linalg.norm(np.diff(track.position.m, axis=1))
            self.assertLess(jump, 2000)
            change = np.linalg.norm(np.diff(track.velocity.m_per_s, axis=1))
            self.assertAlmostEqual(
                change / transfer.delta_v, 1, delta=0.01 + 2 * eccentricity
            )

    def test_changes(self):
        """The changes are those relative to a satellite in the final plane."""
        transfer = plan_plane_change(
            self.ORBIT, START, node_change=3, inclination_change=2
        )
        reference = self.ORBIT.model_copy(update={"inclination": 47})
        moved = get_mean_elements(transfer.orbit, transfer.end)
        still = get_mean_elements(reference, transfer.end)
        self.assertAlmostEqual(moved.inclination, 47)
        self.assertAlmostEqual(
            (moved.ra_of_asc_node - still.ra_of_asc_node) % 360,
            transfer.node_change,
            places=6,
        )
        ahead = get_argument_of_latitude(
            transfer.orbit, transfer.end
        ) - get_argument_of_latitude(reference, transfer.end)
        self.assertAlmostEqual(
            (ahead - transfer.phase_change + 180) % 360 - 180, 0, places=6
        )

    def test_none(self):
        """No change takes no burn."""
        transfer = plan_plane_change(self.ORBIT, START)
        self.assertEqual((transfer.delta_v, transfer.maneuvers), (0, []))
        self.assertEqual(transfer.end, START)

    def test_equatorial(self):
        """The node of an equatorial orbit changes without a burn or a move."""
        later = START + DAY
        orbit = self.ORBIT.model_copy(update={"inclination": 0})
        transfer = plan_plane_change(orbit, START, node_change=10)
        self.assertEqual((transfer.delta_v, transfer.maneuvers), (0, []))
        self.assertEqual((transfer.end, transfer.node_change), (START, 10))
        self.assertAlmostEqual(transfer.phase_change, -10)
        moved = get_mean_elements(transfer.orbit, START)
        still = get_mean_elements(orbit, START)
        self.assertAlmostEqual((moved.ra_of_asc_node - still.ra_of_asc_node) % 360, 10)
        tracks = [
            each.get_orbit_track([later]).position.m
            for each in (transfer.orbit, orbit.to_gp_orbit())
        ]
        self.assertLess(np.linalg.norm(tracks[0] - tracks[1]), 1000)

    def test_continues(self):
        """A change after another transfer keeps the orbit until then."""
        first = plan_transfer(self.ORBIT, START, phase_change=30, duration=DAY)
        second = plan_plane_change(first.orbit, first.end, node_change=1)
        self.assertEqual(len(second.orbit.elements), len(first.orbit.elements) + 1)
        self.assertEqual(second.orbit.element_switch_times[-1], second.end)

    def test_errors(self):
        """Invalid changes and orbits are reported."""
        with self.assertRaisesRegex(ValueError, "0 to 180"):
            plan_plane_change(self.ORBIT, START, inclination_change=-50)
        with self.assertRaises(ValueError):
            plan_plane_change(self.ORBIT, START.replace(tzinfo=None))
        with self.assertRaises(OrbitError):
            plan_plane_change(
                CircularOrbit(mean_altitude=20000e3, epoch=START), START, node_change=1
            )


class TestLaunchTransfers(unittest.TestCase):
    """
    Unit tests for the transfers of the satellites of one launch.
    """

    def test_cosmic(self):
        """
        Tests COSMIC's design: planes 30 degrees apart, reached every 97 days
        by satellites that wait at 516 km, for the delta-v of the raise.
        """
        targets = [
            placed(800e3, 72, node=30 * plane, latitude=52.5 * plane)
            for plane in range(6)
        ]
        transfers = plan_launch_transfers(targets, START, 516e3)
        days = [transfer.duration / timedelta(days=1) for transfer in transfers]
        self.assertLess(days[5], 0.1)
        np.testing.assert_allclose(-np.diff(days), 96.8, atol=1)
        raising = compute_transfer_delta_v(516e3, 800e3)
        for target, transfer in zip(targets, transfers):
            self.assertAlmostEqual(transfer.delta_v, raising, places=3)
            misses = get_misses(transfer, target)
            self.assertLess(abs(misses[0]), 0.5)
            self.assertLess(abs(misses[1]), 0.05)
        # they are injected together
        first = [t.orbit.elements[0] for t in transfers]
        self.assertLess(np.ptp([e.ra_of_asc_node for e in first]), 1e-6)
        self.assertLess(
            np.ptp([(e.arg_of_pericenter + e.mean_anomaly) % 360 for e in first]), 1e-6
        )

    def test_across_the_node(self):
        """
        Tests that the first plane is the one that leaves the others the least
        drift, across the zero of the node and for retrograde orbits.
        """
        for inclination, first in ((53, 2), (97.6, 0)):
            targets = [placed(550e3, inclination, node=n) for n in (350, 0, 10)]
            transfers = plan_launch_transfers(targets, START, 400e3)
            durations = [transfer.duration for transfer in transfers]
            with self.subTest(inclination):
                self.assertEqual(durations.index(min(durations)), first)
                self.assertLess(max(durations), timedelta(days=300))

    def test_one_plane(self):
        """
        Tests that the satellites of one plane spread along it within days.
        """
        targets = [placed(550e3, 53, latitude=360 / 22 * k) for k in range(22)]
        for delta_v in (None, 150):
            transfers = plan_launch_transfers(targets, START, 350e3, delta_v=delta_v)
            for target, transfer in zip(targets, transfers):
                self.assertLess(transfer.duration, timedelta(days=3))
                self.assertLess(abs(get_misses(transfer, target)[1]), 0.05)

    def test_near_altitude(self):
        """
        Tests that the first satellite arrives after its raise alone from close to
        its altitude, where a drift takes months to change its position.
        """
        for altitude in (549e3, 548e3, 546e3):
            for k in range(40):
                target = placed(550e3, 53, node=9.7 * k, latitude=8.3 * k)
                (transfer,) = plan_launch_transfers([target], START, altitude)
                self.assertLess(transfer.duration, timedelta(hours=1))

    def test_same_altitude(self):
        """
        Tests an injection in the final orbit, from which a satellite drifts away
        only with a delta-v.
        """
        targets = [placed(550e3, 53, latitude=latitude) for latitude in (0, 90)]
        transfers = plan_launch_transfers(targets, START, 550e3, delta_v=10)
        self.assertEqual(transfers[0].duration, timedelta(0))
        self.assertGreater(transfers[1].duration, timedelta(days=1))
        with self.assertRaises(ValueError):
            plan_launch_transfers(targets, START, 550e3)

    def test_errors(self):
        """
        Tests invalid arguments, and a launch of no satellites.
        """
        self.assertEqual(plan_launch_transfers([], START, 500e3), [])
        targets = [placed(550e3, inclination) for inclination in (53, 54)]
        with self.assertRaisesRegex(ValueError, "inclination"):
            plan_launch_transfers(targets, START, 400e3)
        with self.assertRaises(ValueError):
            plan_launch_transfers(targets[:1], START, -1.0)
        with self.assertRaises(ValueError):
            plan_launch_transfers(targets[:1], START, 400e3, delta_v=10)


if __name__ == "__main__":
    unittest.main()
