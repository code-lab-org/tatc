"""
Unit tests for the choice of the maneuvers of satellites for events.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import itertools
import unittest
import warnings
from datetime import datetime, timedelta, timezone

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.sparse import csr_array
from shapely import Point, box

from tatc.analysis import collect_observations, compute_event_responses
from tatc.schemas import (
    CircularOrbit,
    GeneralPerturbationsOrbit,
    Instrument,
    KeplerianOrbit,
    Satellite,
)
from tatc.sizing import (
    OrbitError,
    get_argument_of_latitude,
    get_mean_elements,
    plan_transfer,
)
from tatc.tradespace import ManeuverPlanner
from tatc.tradespace.missions.responses._maneuver_search import (
    find_path,
    keep_efficient,
    Layer,
    Search,
)

START = datetime(2027, 8, 1, tzinfo=timezone.utc)
HOUR = timedelta(hours=1)
DAY = timedelta(days=1)
DECISIONS = [START, START + DAY, START + 2 * DAY]
END = START + 3 * DAY


def _satellites(count=2, **changes):
    return [
        Satellite(
            name=f"S{k}",
            orbit=CircularOrbit(
                **{
                    "mean_altitude": 600e3,
                    "inclination": 50,
                    "right_ascension_ascending_node": 100 * k,
                    "true_anomaly": 40 * k,
                    "epoch": START,
                    **changes,
                }
            ),
            instruments=[Instrument(name="Imager", field_of_regard=90)],
        )
        for k in range(count)
    ]


def _storm(**columns):
    """A storm that moves every 12 hours, from half a day after the start."""
    count = 5
    onsets = [START + (0.5 + 0.5 * k) * DAY for k in range(count)]
    return gpd.GeoDataFrame(
        {
            "onset": onsets,
            "expires": [onset + 0.5 * DAY for onset in onsets],
            "value": [1.0, 2.0, 4.0, 2.0, 1.0],
            **columns,
        },
        geometry=[Point(-70 - 2 * k, 20 + 2 * k) for k in range(count)],
        crs="EPSG:4326",
    )


def _planner(satellites=None, events=None, **options):
    return ManeuverPlanner(
        _satellites() if satellites is None else satellites,
        _storm() if events is None else events,
        DECISIONS,
        END,
        **{"phases": 6, **options},
    )


def _seconds_in_view(observations, events):
    """The seconds in which any satellite views each event, on a fine grid."""
    totals = []
    for event in events.itertuples():
        steps = np.arange(5, (event.expires - event.onset).total_seconds(), 10)
        here = observations[observations.geometry.x == event.geometry.x]
        times = event.onset + steps * np.timedelta64(1, "s")
        seen = np.zeros(len(steps), dtype=bool)
        for row in here.itertuples():
            seen |= (times >= row.start) & (times < row.end)
        totals.append(10 * seen.sum())
    return np.array(totals)


class TestManeuverPlanner(unittest.TestCase):
    """
    Test cases for the plans of maneuvers.
    """

    @classmethod
    def setUpClass(cls):
        cls.planner = _planner()
        cls.plan = cls.planner.plan(200)

    def test_improves(self):
        """Maneuvers observe the storm for longer, within their delta-v budget."""
        plan = self.plan
        self.assertGreater(plan.value, 1.2 * plan.baseline)
        self.assertGreater(plan.baseline, 0)
        self.assertTrue((plan.delta_v <= 200 + 1e-3).all())
        self.assertGreater(plan.delta_v.max(), 0)
        self.assertAlmostEqual(plan.events["observed"].sum(), plan.value)
        self.assertAlmostEqual(plan.events["baseline"].sum(), plan.baseline)

    def test_maneuvers(self):
        """Each move starts at a decision and ends by the next."""
        table = self.plan.maneuvers
        for move in table.itertuples():
            self.assertIn(move.start.to_pydatetime(), DECISIONS)
            self.assertLessEqual(move.end - move.start, DAY + timedelta(seconds=1))
            self.assertAlmostEqual(abs(move.phase_change) % 60, 0, delta=1e-3)
            self.assertEqual((move.node_change, move.inclination_change), (0, 0))

    def test_orbits(self):
        """The satellites of a plan follow its moves, and observe its value."""
        for satellite, before in zip(self.plan.satellites, _satellites()):
            moves = self.plan.maneuvers
            moves = moves[moves["satellite"] == satellite.name]
            ahead = get_argument_of_latitude(
                satellite.orbit, END
            ) - get_argument_of_latitude(before.orbit, END)
            self.assertAlmostEqual(
                (ahead - moves["phase_change"].sum() + 180) % 360 - 180, 0, delta=1e-2
            )
        events = _storm()
        observations = collect_observations(
            events.geometry, self.plan.satellites, START, END
        )
        seconds = _seconds_in_view(observations, events)
        np.testing.assert_allclose(
            self.plan.events["observed"], seconds * events["value"], atol=41
        )

    def test_observations(self):
        """The observations of a plan are those of its events while they last."""
        responses = compute_event_responses(
            self.plan.observations, _storm(), as_intervals=True
        )
        seen = self.plan.events["observed"].to_numpy() > 0
        np.testing.assert_array_equal(responses["looks"].to_numpy() > 0, seen)
        self.assertGreaterEqual(len(self.plan.observations), seen.sum())

    def test_exhaustive(self):
        """The search finds the best of all moves of two satellites."""
        planner = _planner(phases=3)
        budget = 150
        layers = planner._get_moves([budget] * 2)
        matrix = planner._coverage.matrix.toarray() > 0
        weights = planner._coverage.weights
        ways = []
        for own in layers:
            found = []
            for path in itertools.product(range(3), repeat=3):
                pairs = list(zip(own, zip((0, *path), path)))
                if sum(layer.costs[pair] for layer, pair in pairs) <= budget:
                    rows = [layer.rows[pair] for layer, pair in pairs]
                    found.append(matrix[rows].any(axis=0))
            ways.append(np.array(found))
        best = max(((first | ways[1]) @ weights).max() for first in ways[0])
        paths = Search(planner._coverage, layers, [budget] * 2).run(20, 0)
        rows = [
            layer.rows[pair]
            for own, path in zip(layers, paths)
            for layer, pair in zip(own, zip([0, *path], path))
        ]
        value = matrix[rows].any(axis=0) @ weights
        self.assertGreaterEqual(value, (1 - 1e-9) * best)
        # (the plan's orbits, one move after another, give what the moves do)
        self.assertAlmostEqual(planner.plan(budget).value / value, 1, delta=0.02)

    def test_delta_v(self):
        """More delta-v does no worse, and none leaves the satellites in place."""
        values = [self.planner.plan(budget).value for budget in (0, 30, 80, 200)]
        self.assertEqual(sorted(values), values)
        still = self.planner.plan(0)
        self.assertEqual(still.value, still.baseline)
        self.assertTrue(still.maneuvers.empty)
        self.assertEqual(len(still.satellites), 2)
        self.assertTrue((still.delta_v == 0).all())

    def test_delta_v_by_name(self):
        """Only satellites with a delta-v budget move."""
        plan = self.planner.plan({"S1": 200})
        self.assertEqual(set(plan.maneuvers["satellite"]), {"S1"})
        self.assertEqual(plan.delta_v["S0"], 0)
        self.assertLessEqual(plan.value, 1.02 * self.plan.value)

    def test_events_objective(self):
        """Events count once each, however long or often they are observed."""
        plan = _planner(objective="events").plan(200)
        self.assertLessEqual(plan.value, 10)
        self.assertGreaterEqual(plan.value, plan.baseline)
        self.assertTrue(
            (np.isin(plan.events["observed"] / _storm()["value"], [0, 1])).all()
        )

    def test_greater_budget(self):
        """Moves are chosen by what the satellites observe from where they drift to, so
        that a greater budget does not give a worse plan."""
        rng = np.random.default_rng(2)
        angles = rng.uniform(0, 360, 2)
        (satellite,) = _satellites(
            1, right_ascension_ascending_node=angles[0], true_anomaly=angles[1]
        )
        satellite.instruments[0].field_of_regard = 45
        decisions = [START + 3 * k * DAY for k in range(5)]
        onsets = [START + 15 * x * DAY for x in np.sort(rng.uniform(0, 0.9, 25))]
        events = gpd.GeoDataFrame(
            {"onset": onsets, "expires": [onset + 1.5 * DAY for onset in onsets]},
            geometry=[
                Point(rng.uniform(-180, 180), rng.uniform(-45, 45)) for _ in onsets
            ],
            crs="EPSG:4326",
        )
        planner = ManeuverPlanner(
            satellite,
            events,
            decisions,
            START + 15 * DAY,
            phases=6,
            objective="events",
        )
        less, more = planner.plan(50), planner.plan(100)
        self.assertGreater(less.value, less.baseline)
        self.assertGreaterEqual(more.value, less.value)

    def test_looks_objective(self):
        """Every observation of an event counts."""
        plan = _planner(objective="looks").plan(200)
        looks = compute_event_responses(plan.observations, _storm(), as_intervals=True)
        self.assertAlmostEqual(plan.value, (looks["looks"] * looks["value"]).sum())
        self.assertGreater(plan.value, plan.baseline)

    def test_long_event(self):
        """An event across decisions counts once if it counts as an event."""
        events = _storm().iloc[:1].assign(expires=END)
        plan = _planner(events=events, objective="events").plan(100)
        self.assertEqual(plan.value, 1)
        # (which the satellites observe where they are)
        self.assertTrue(plan.maneuvers.empty)

    def test_plane_changes(self):
        """Satellites also change planes, if that is worth the delta-v."""
        satellite = _satellites(1, inclination=20)
        events = _storm()
        events = events.set_geometry([Point(-70, 28)] * 5, crs="EPSG:4326")
        alone = _planner(satellite, events, phases=4, move_time=6 * HOUR)
        planes = _planner(
            satellite, events, phases=4, plane_changes=[(5, 0)], move_time=6 * HOUR
        )
        self.assertGreater(planes.plan(900).value, alone.plan(900).value)
        plan = planes.plan(900)
        moves = plan.maneuvers
        self.assertAlmostEqual(moves["inclination_change"].sum(), 5)
        self.assertGreater(moves["delta_v"].max(), 600)
        self.assertTrue((moves["end"] - moves["start"] <= 6.01 * HOUR).all())
        self.assertAlmostEqual(
            plan.satellites[0].orbit.elements[-1].inclination, 25, delta=1e-6
        )
        by_name = _planner(satellite, events, phases=4, plane_changes={"S0": [(5, 0)]})
        self.assertEqual(len(by_name._places[0]), 8)

    def test_instant(self):
        """Satellites that jump are at their places from each decision."""
        planner = _planner(instant=True, move_time=8 * HOUR, plane_changes=[(1, 0)])
        plan = planner.plan(400)
        self.assertGreater(plan.value, plan.baseline)
        self.assertTrue((plan.maneuvers["start"] == plan.maneuvers["end"]).all())
        self.assertTrue((plan.delta_v <= 400 + 1e-3).all())
        for satellite in plan.satellites:
            switches = satellite.orbit.element_switch_times or []
            self.assertTrue(set(switches) <= set(DECISIONS))
            for element, switch in zip(satellite.orbit.elements[1:], switches):
                self.assertEqual(element.epoch, switch)

    def test_instant_short(self):
        """The time of a burn is not part of that of a jump to another plane."""
        planner = _planner(
            instant=True,
            phases=4,
            move_time=HOUR,
            plane_changes=[(1, 0), (0, 2)],
        )
        table = planner.plan(400).maneuvers
        turns = table[(table["inclination_change"] != 0) | (table["node_change"] != 0)]
        self.assertGreater(len(turns), 0)
        self.assertTrue((turns["delta_v"] > 100).all())
        self.assertTrue((table["drift_altitude"].round() == 600e3).all())

    def test_infinite_budget(self):
        """Without a limit of delta-v, no satellite makes an impossible move."""
        decisions = [START + k * 2.5 * HOUR for k in range(6)]
        for phases in (4, 8):
            with self.subTest(phases=phases):
                planner = ManeuverPlanner(
                    _satellites(),
                    _storm(),
                    decisions,
                    START + 15 * HOUR,
                    phases=phases,
                )
                plan = planner.plan(float("inf"))
                self.assertTrue(np.isfinite(plan.maneuvers["delta_v"]).all())
                self.assertEqual(plan.value, planner.plan(1e6).value)

    def test_equatorial(self):
        """Places of other nodes of an equatorial orbit are reached by a drift."""
        satellite = _satellites(1, inclination=0)
        for instant in (False, True):
            with self.subTest(instant=instant):
                planner = _planner(
                    satellite, phases=4, plane_changes=[(0, 90)], instant=instant
                )
                layers = (
                    planner._get_jumps(0)
                    if instant
                    else planner._get_moves([np.inf])[0]
                )
                # (the place ahead by a quarter, and the same by its node)
                costs = layers[0].costs[0]
                self.assertGreater(costs[4], 5)
                self.assertAlmostEqual(costs[4], costs[1], places=2)
                self.assertAlmostEqual(costs[7], 0, places=6)

    def test_workers(self):
        """Worker processes observe the same."""
        plans = [_planner(phases=3, n_jobs=n_jobs).plan(400) for n_jobs in (1, 2)]
        self.assertGreater(plans[0].value, plans[0].baseline)
        self.assertEqual(plans[0].value, plans[1].value)
        pd.testing.assert_frame_equal(plans[0].maneuvers, plans[1].maneuvers)
        pd.testing.assert_frame_equal(plans[0].observations, plans[1].observations)
        with self.assertRaisesRegex(ValueError, "n_jobs"):
            _planner(n_jobs=0)

    def test_still_maneuvering(self):
        """Satellites that maneuver after the first decision are reported."""
        satellite = _satellites(1)[0]
        transfer = plan_transfer(
            satellite.orbit, START - DAY, phase_change=120, duration=2 * DAY
        )
        moving = satellite.model_copy(update={"orbit": transfer.orbit})
        with self.assertRaisesRegex(ValueError, "'S0' changes after the first"):
            _planner([moving])
        # (but not once at their places, or with the orbit of that time alone)
        ManeuverPlanner(moving, _storm(), [transfer.end], END, phases=2)
        still = GeneralPerturbationsOrbit(
            elements=[get_mean_elements(transfer.orbit, START)]
        )
        _planner([satellite.model_copy(update={"orbit": still})])

    def test_replan(self):
        """A plan starts from the satellites of another, once these have moved."""
        plan = self.plan
        self.assertFalse(plan.maneuvers.empty)
        later = ManeuverPlanner(plan.satellites, _storm(), [END], END + DAY, phases=2)
        self.assertEqual(later.plan(0).delta_v.sum(), 0)

    def test_burn_by_deadline(self):
        """A change of plane is made by the next decision, or not at all."""
        half = timedelta(minutes=30)
        decisions = [START + k * half for k in range(4)]
        satellite = _satellites(1, inclination=89, true_anomaly=0)
        late = 0
        for longitude in range(-180, 180, 60):
            events = gpd.GeoDataFrame(
                {"onset": [START]}, geometry=[Point(longitude, 20)], crs="EPSG:4326"
            )
            planner = ManeuverPlanner(
                satellite,
                events,
                decisions,
                START + 4 * half,
                phases=1,
                plane_changes=[(2, 0)],
            )
            table = planner.plan(1000).maneuvers
            self.assertTrue((table["end"] - table["start"] <= half).all())
            late += np.isinf(planner._costs[0]).sum()
        self.assertGreater(late, 0)

    def test_pass_at_decision(self):
        """A pass in progress at a decision counts once, and in full."""
        satellite = _satellites(1)
        events = _storm().iloc[:1].assign(onset=START, expires=END)
        passes = collect_observations(events.geometry, satellite, START, END)
        longest = passes.loc[(passes["end"] - passes["start"]).idxmax()]
        length = longest["end"] - longest["start"]
        decisions = [START, (longest["start"] + length / 2).floor("s").to_pydatetime()]
        # (each half of the pass is shorter than the least access)
        instrument = (
            satellite[0]
            .instruments[0]
            .model_copy(update={"min_access_time": (0.8 * length).to_pytimedelta()})
        )
        picky = [satellite[0].model_copy(update={"instruments": [instrument]})]
        for objective in ("looks", "events", "time"):
            for satellites in (satellite, picky):
                for instant in (False, True):
                    with self.subTest(
                        objective, picky=satellites is picky, instant=instant
                    ):
                        planner = ManeuverPlanner(
                            satellites,
                            events,
                            decisions,
                            END,
                            phases=1,
                            objective=objective,
                            instant=instant,
                        )
                        layers = (
                            planner._get_jumps(0)
                            if instant
                            else planner._get_moves([0])[0]
                        )
                        counts = planner._coverage.count(
                            np.array([layer.rows[0, 0] for layer in layers])
                        )
                        value = planner._coverage.get_values(counts).sum()
                        self.assertGreater(value, 0)
                        self.assertAlmostEqual(value, planner.plan(0).value, delta=10.1)
                        if objective != "time":
                            self.assertEqual(value, planner.plan(0).value)

    def test_arrival_in_view(self):
        """A satellite that jumps to where it has an event in view looks at it."""
        planner = _planner(
            _satellites(1),
            _storm().iloc[:1].assign(onset=START, expires=END),
            objective="looks",
            instant=True,
        )
        observations = planner._coverage.observe(planner.satellites, 0, 3 * 86400)
        begins = planner._coverage._get_seconds(observations["start"])
        middle = begins[0] + 1
        count = len(observations)
        for arrives, expected in ((False, count - 1), (True, count)):
            atoms = planner._coverage.get_atoms(
                observations, middle, 3 * 86400, arrives
            )
            self.assertEqual(len(atoms), expected)

    def test_events_outside(self):
        """Events before the first decision or after the end have no value."""
        events = _storm(
            onset=[START - DAY, START - DAY, START - DAY, END + DAY, END + DAY],
            expires=[START - HOUR, START, START + DAY, END + 2 * DAY, None],
        )
        plan = _planner(events=events).plan(50)
        self.assertEqual(
            (plan.events["observed"] > 0).tolist(), [False] * 2 + [True] + [False] * 2
        )
        none = _planner(events=events.iloc[[0, 3]]).plan(50)
        self.assertEqual((none.value, none.baseline), (0, 0))
        self.assertEqual(len(none.observations), 0)
        self.assertTrue(none.maneuvers.empty)

    def test_one_place_twice(self):
        """Two events at one place, one after the other, count apart."""
        events = _storm().iloc[[0, 2]]
        events = events.set_geometry([Point(-70, 20)] * 2, crs="EPSG:4326")
        plan = _planner(events=events).plan(200)
        observations = plan.observations
        self.assertFalse(observations.duplicated(["satellite", "start"]).any())
        seconds = _seconds_in_view(observations, events)
        np.testing.assert_allclose(
            plan.events["observed"], seconds * events["value"], atol=41
        )

    def test_old_elements(self):
        """Satellites start from where their drag, or repeat cycle, has them."""
        for drag, options in (
            (3e-4, {}),
            (0, {"remove_drag": True, "repeat_cycle": 5 * DAY}),
        ):
            satellites = []
            for satellite in _satellites(
                mean_altitude=500e3, epoch=START - timedelta(days=20)
            ):
                element = satellite.orbit.to_gp_orbit().elements[0]
                orbit = GeneralPerturbationsOrbit(
                    elements=[element.model_copy(update={"bstar": drag})], **options
                )
                satellites.append(satellite.model_copy(update={"orbit": orbit}))
            storm = _storm()
            plan = _planner(satellites, storm).plan(0)
            given = collect_observations(list(storm.geometry), satellites, START, END)
            self.assertEqual(len(plan.maneuvers), 0)
            # (the starts of observations, of the orbits as they are given)
            expected = _seconds_in_view(given, storm)
            self.assertGreater(expected.sum(), 0)
            np.testing.assert_allclose(
                plan.events["observed"] / storm["value"], expected, atol=40
            )

    def test_decayed(self):
        """A satellite that has decayed by the first decision is reported."""
        satellite = _satellites(
            1, mean_altitude=300e3, epoch=START - timedelta(days=90)
        )[0]
        element = satellite.orbit.to_gp_orbit().elements[0]
        orbit = GeneralPerturbationsOrbit(
            elements=[element.model_copy(update={"bstar": 1e-3})]
        )
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with self.assertRaisesRegex(OrbitError, "decayed"):
                _planner([satellite.model_copy(update={"orbit": orbit})])

    def test_invalid(self):
        """Invalid arguments are reported."""
        storm = _storm()
        for options, message in (
            ({"satellites": []}, "at least one satellite"),
            ({"satellites": _satellites(1) * 2}, "distinct"),
            ({"events": storm.drop(columns="onset")}, "onset column"),
            ({"events": _storm(onset=[None] * 5)}, "requires an onset"),
            ({"events": _storm(value=-1.0)}, "zero or positive"),
            ({"events": _storm(value=np.inf)}, "finite"),
            ({"events": _storm(expires=START)}, "before its onset"),
            (
                {"events": storm.set_geometry([box(0, 0, 1, 1)] * 5, crs=4326)},
                "at points",
            ),
            ({"objective": "coverage"}, "objective"),
            ({"phases": 0}, "phases"),
            ({"time_step": timedelta(0)}, "time_step"),
            ({"move_time": 2 * DAY}, "move_time"),
            ({"plane_changes": [(-60, 0)]}, "from 0 to 180"),
            ({"plane_changes": {"S9": [(1, 0)]}}, "S9"),
        ):
            with self.subTest(message), self.assertRaisesRegex(ValueError, message):
                _planner(**options)
        for decisions in ([], [START, START], [END], [START.replace(tzinfo=None)]):
            with self.subTest(decisions), self.assertRaises(ValueError):
                ManeuverPlanner(_satellites(), storm, decisions, END)
        with self.assertRaisesRegex(ValueError, "zero or positive"):
            self.planner.plan(-1)
        with self.assertRaisesRegex(ValueError, "S9"):
            self.planner.plan({"S9": 1})
        with self.assertRaisesRegex(ValueError, "restarts"):
            self.planner.plan(1, restarts=-1)

    def test_eccentric(self):
        """Satellites in eccentric orbits do not move by these transfers."""
        orbit = KeplerianOrbit(
            semimajor_axis=8400e3, inclination=50, eccentricity=0.1, epoch=START
        )
        satellites = [_satellites(1)[0].model_copy(update={"orbit": orbit})]
        with self.assertRaises(OrbitError):
            _planner(satellites).plan(100)


class _Table:  # pylint: disable=too-few-public-methods
    """What random rows of observations cover of events, in place of `Coverage`."""

    objective = "events"

    def __init__(self, matrix, weights):
        self.matrix, self.weights = csr_array(matrix), weights

    def count(self, rows):
        """Counts how often rows cover each event."""
        return np.asarray(self.matrix[rows].sum(axis=0)).ravel()

    def get_values(self, counts):
        """Gets the value of each event."""
        return self.weights * (counts > 0)


class TestSearch(unittest.TestCase):
    """
    Test cases for the search of the paths of satellites together.
    """

    def test_restarts(self):
        """Restarts find the best of few events, which are left out one by one."""
        rng = np.random.default_rng(3)
        count = 8
        costs = np.where(np.eye(count), 0.0, 1.0)
        layers = [
            [Layer(costs, np.tile(np.arange(count) + k * count, (count, 1)))]
            for k in range(3)
        ]
        for _ in range(40):
            matrix = rng.uniform(size=(3 * count, 30)) < 0.15
            weights = rng.uniform(size=30)
            search = Search(_Table(matrix.astype(float), weights), layers, [1.0] * 3)
            rows = [k * count + path[0] for k, path in enumerate(search.run(20, 0))]
            one, two, three = matrix.reshape(3, count, 30)
            pairs = (one[:, None] | two).reshape(-1, 30)
            best = ((pairs[:, None] | three) @ weights).max()
            self.assertAlmostEqual(matrix[rows].any(axis=0) @ weights, best)


class TestFindPath(unittest.TestCase):
    """
    Test cases for the search of the path of a satellite.
    """

    def test_random(self):
        """The best path within a delta-v budget is that of an exhaustive search."""
        rng = np.random.default_rng(1)
        for once in (False, True):
            for _ in range(20):
                count = 4
                layers = []
                for k in range(3):
                    costs = rng.uniform(1, 10, (count, count))
                    np.fill_diagonal(costs, 0)
                    costs[rng.uniform(size=costs.shape) < 0.1] = np.inf
                    np.fill_diagonal(costs, 0)
                    rows = np.arange(count**2).reshape(count, count) + k * count**2
                    layers.append(Layer(costs, rows))
                seen = rng.uniform(size=(3 * count**2, 30)) < 0.1
                weights = rng.uniform(size=30)
                worth = seen @ weights
                if not once:
                    seen = np.eye(len(worth), dtype=bool)
                    weights = worth
                best = 0.0
                for path in itertools.product(range(count), repeat=3):
                    pairs = list(zip(layers, zip((0, *path), path)))
                    if sum(layer.costs[pair] for layer, pair in pairs) <= 12:
                        rows = [layer.rows[pair] for layer, pair in pairs]
                        best = max(best, seen[rows].any(axis=0) @ weights)
                path = find_path(layers, worth, 12, (seen, weights) if once else None)
                pairs = list(zip(layers, zip((0, *path), path)))
                self.assertLessEqual(sum(l.costs[pair] for l, pair in pairs), 12)
                value = seen[[l.rows[pair] for l, pair in pairs]].any(axis=0) @ weights
                # (nearly the best, if an event counts once)
                self.assertGreaterEqual(value, (0.9 if once else 1 - 1e-9) * best)

    def test_least_delta_v(self):
        """Of paths of one value, that of the least delta-v is found."""
        costs = np.array([[0.0, 5.0], [5.0, 0.0]])
        layer = Layer(costs, np.array([[0, 1], [1, 1]]))
        self.assertEqual(find_path([layer], np.array([1.0, 1.0]), 9, None), [0])
        self.assertEqual(find_path([layer], np.array([1.0, 2.0]), 9, None), [1])
        self.assertEqual(find_path([layer], np.array([1.0, 2.0]), 4, None), [0])

    def test_keep_efficient(self):
        """Ways of more delta-v are kept for more value, to a most number."""
        kept = keep_efficient(np.array([3.0, 1, 2, 2]), np.array([5.0, 2, 2, 4]))
        self.assertEqual(kept.tolist(), [1, 3, 0])
        kept = keep_efficient(np.arange(500.0), np.arange(500.0))
        self.assertEqual((len(kept), kept[0], kept[-1]), (64, 0, 499))
