"""
Unit tests for the launches of restorations and spares that are booked in missions.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest
from unittest import mock

import numpy as np

from tatc.tradespace import (
    ExponentialLifetime,
    FailureModel,
    MissionTransfers,
    OrderPolicy,
    PropellantSupply,
    SparesPolicy,
    Stage,
)
from tatc.tradespace.missions.simulation import Simulation
from tatc.tradespace.missions.simulation._draws import Draws
from tests.tradespace.missions.test_storage import _plan, _simulate

MODEL = FailureModel(ExponentialLifetime(0.2))


class TestRetiredPlanes(unittest.TestCase):
    """
    Unit tests for launches booked for planes that are retired before they fly.
    """

    STAGE = Stage([1], 2.0, reconfigure=[0], transfer_years=0.1)

    def _simulate(self, lives, stage=STAGE, planes=2, per_plane=1, **policy):
        """A mission of 8 years whose launches are booked 1.5 years ahead."""
        policy = {"procurement_years": 1.5, "stages": [stage]} | policy
        return _simulate(
            _plan(planes, per_plane, years=8.0, **policy), lives, model=MODEL
        )

    def test_restoration(self):
        """A restoration goes to where its satellite would have moved, and no other
        is ordered."""
        history = self._simulate({(0, 0, 0, 0): 1.0})
        self.assertEqual(
            [(l.time, l.plane, l.purpose) for l in history.launches],
            [(0.0, 0, "deployment"), (2.5, 0, "restoration")],
        )
        self.assertEqual(history.operating[1, 0], [(2.5, 8.0)])
        (restoration,) = history.restorations
        self.assertEqual((restoration.plane, restoration.restored), (1, 2.5))
        self.assertEqual(len(history.production), 2)

    def test_failed_launch(self):
        """A restoration lost in its launch is ordered again, once, for the place to
        which it would have gone."""
        with mock.patch.object(
            Draws, "launch_fails", lambda _, __, key: key == (1, 1, 0, 0)
        ):
            history = self._simulate({(0, 0, 0, 0): 1.0})
        self.assertEqual([l.failed for l in history.launches], [False, True, False])
        self.assertEqual(history.launches[-1].plane, 1)
        self.assertEqual(
            [(f.plane, f.cause) for f in history.failures], [(0, "life"), (1, "launch")]
        )
        ((start, end),) = history.operating[1, 0]
        self.assertAlmostEqual(start, 4.0, places=5)
        self.assertEqual(end, 8.0)

    def test_replacement_of_worn(self):
        """The replacement ordered for a satellite that runs out of propellant takes
        its place where it moved meanwhile."""
        history = self._simulate(
            {},
            propellant=PropellantSupply(delta_v=3.5, annual_delta_v=1, reserve=0),
            anticipation_years=1.6,
        )
        launches = [l for l in history.launches if l.purpose == "restoration"]
        np.testing.assert_allclose([l.time for l in launches], [3.4, 6.8])
        self.assertEqual([l.plane for l in launches], [0, 1])
        np.testing.assert_allclose(
            history.operating[1, 0], [(2.1, 3.4), (3.4, 6.8), (6.8, 8.0)]
        )
        self.assertEqual(history.failures, [])

    def test_nowhere(self):
        """A launch whose satellites have no place to go to does not fly: of a
        position that no other takes, or of spares."""
        stage = Stage([1], 2.0, reconfigure=[0, 2], transfer_years=0.1)
        history = self._simulate({(0, 2, 0, 0): 1.0}, stage, planes=3)
        self.assertEqual({l.purpose for l in history.launches}, {"deployment"})
        history = self._simulate({(0, 2, 0, 0): 1.0}, stage, planes=3, orbit_spares=1)
        spares = [l.plane for l in history.launches if l.purpose == "spare"]
        self.assertNotIn(2, spares)

    def test_ground_spare(self):
        """The satellite of a launch that does not fly stays on the ground, for
        another plane."""
        stage = Stage([1], 2.0, reconfigure=[0, 2], transfer_years=0.1)
        history = self._simulate(
            {(0, 2, 0, 0): 1.0, (0, 0, 0, 0): 3.0}, stage, planes=3
        )
        (restoration,) = history.restorations
        self.assertEqual((restoration.plane, restoration.source), (1, "ground"))
        self.assertEqual(restoration.restored, 3.0)


class TestRequests(unittest.TestCase):
    """
    Unit tests for restorations that are requested, and when they are ordered.
    """

    def test_refused(self):
        """A satellite whose early replacement would arrive after the mission is
        restored if it fails once a spare is there."""
        lives = {(0, 0, 0, 0): 1.0, (0, 0, 0, 1): 2.5}
        policy = {"procurement_years": 2.0, "ground_spares": 1}
        policy |= {"replenish": True, "years": 4.0}
        supply = PropellantSupply(delta_v=2.5, annual_delta_v=1, reserve=0)
        model = FailureModel(
            ExponentialLifetime(0.2), instruments={"A": ExponentialLifetime(0.2)}
        )
        for options, instrument in (
            ({"anticipation_years": 1.3, "propellant": supply}, {}),
            (
                {"critical_instruments": ("A",), "instruments": ("A", "B")},
                {(6, 0, 0, 1, 0): 1.2},
            ),
        ):
            with self.subTest(options=options):
                history = _simulate(
                    _plan(**policy, **options), lives | instrument, model=model
                )
                self.assertEqual(
                    [r.source for r in history.restorations], ["ground"] * 2
                )
                self.assertAlmostEqual(history.restorations[1].restored, 3.5)
                self.assertAlmostEqual(history.metrics()["availability"], 1.0)

    def test_after_the_end(self):
        """A spare on the ground stays there if its launch would be after the end."""
        deployment = _plan(years=4.0, ground_spares=1, replenish=True, batch_years=0.5)
        history = _simulate(deployment, {(0, 0, 0, 0): 3.7}, model=MODEL)
        batches = [(b.satellites, b.purpose) for b in history.production]
        self.assertEqual(batches, [(1, "deployment"), (1, "spare")])
        self.assertEqual(len(history.launches), 1)

    def test_spare_found_failed(self):
        """A spare that is found to have failed as another arrives is ordered again."""
        lives = {(0, 0, 0, 0): 1.0, (0, 0, 1, 0): 1.05}
        # (which age at half the rate: those of the plane, and one of the first order, which fails on its way)
        spares = {(11, 0, 1): 0.48, (11, 0, 2): 0.485, (11, 0, 3): 0.49}
        deployment = _plan(
            per_plane=2,
            resupply=SparesPolicy(order=2, reorder=1),
            transfers=MissionTransfers(injection_altitude=400e3),
            detection_years=0.1,
            procurement_years=0.5,
        )
        history = _simulate(deployment, lives | spares | {(11, 0, 5): 1e-5})
        bought = sum(b.satellites for b in history.production if b.purpose == "spare")
        self.assertEqual(len(history.spare_failures), 4)
        self.assertEqual(bought, 6)
        self.assertEqual(len(history.restorations), 2)

    def test_ages(self):
        """The age of a satellite is not negative by the rounding of its launch."""
        policy = OrderPolicy(lambda state: 0, spares=0, review_years=1)
        simulation = Simulation(_plan(resupply=policy), FailureModel(), None)
        simulation.run()
        simulation.slots[0, 0].up = 0.0  # (as before the end)
        self.assertEqual(simulation.get_ages(-1e-12, 0), (0.0,))

    def test_next_due(self):
        """The last event before reviews is that of all events, in any order."""
        simulation = Simulation(_plan(), FailureModel(), None)
        rng = np.random.default_rng(0)
        for _ in range(50):
            simulation.events.clear()
            times, ranks = rng.integers(0, 9, 20).tolist(), rng.integers(0, 2, 20)
            for time, rank in zip(times, ranks.tolist()):
                simulation.schedule(time, None, rank=rank)
            due = [at for at, rank in zip(times, ranks) if rank == 0 and at <= 4]
            self.assertEqual(simulation.next_due(4), max(due, default=None))


if __name__ == "__main__":
    unittest.main()
