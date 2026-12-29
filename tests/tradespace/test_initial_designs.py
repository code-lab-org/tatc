"""
Unit tests for searches that start from given designs.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib.util
import unittest

import numpy as np

from tatc.tradespace import (
    Categorical,
    Choice,
    Criteria,
    DesignSpace,
    Integer,
    Real,
    Repeat,
    Requirement,
    Study,
    Subset,
    optimize_optuna,
    optimize_pymoo,
    summarize,
)
from tatc.tradespace.nodes import _Domain

HAS_OPTUNA = importlib.util.find_spec("optuna") is not None
HAS_PYMOO = importlib.util.find_spec("pymoo") is not None

OBJECTIVES = {"cost": "min", "value": "max"}


def _space():
    """A design space of every kind of decision."""
    return DesignSpace(
        layout=Choice(
            planes=DesignSpace(
                planes=Repeat(
                    DesignSpace(n=Integer(1, 4), mass=Real(0.1, 0.7, step=0.1)),
                    count=Integer(1, 3),
                    ordered=False,
                )
            ),
            single=None,
        ),
        limit=Integer(2, 5),
        thrusters=Integer(1, lambda d: d.limit),
        kind=Categorical(lambda d: ["a", "b", None][: d.limit]),
        height=Real(400.0, 900.0),
        flux=Real(1e-3, 1e2, log=True),
        stations=Subset(["x", "y", "z", "w"], size=Integer(0, 3)),
        constraints=[lambda d: d.limit + d.thrusters <= 9],
    )


def _study():
    def evaluate(d):
        size = 1
        if d.layout.choice == "planes":
            size = sum(p.n * p.mass for p in d.layout.planes)
        return {
            "cost": size + d.thrusters + len(d.stations),
            "value": size * np.log(d.height) * (1 + 0.1 * len(d.stations)),
        }

    return Study(_space(), lambda d: d, evaluate)


def _keys(designs):
    return list(dict.fromkeys(design.key for design in designs))


class TestEncoding(unittest.TestCase):
    """
    Unit tests for the encoding of designs in the unit hypercube.
    """

    def test_round_trip(self):
        """Tests that an encoded design decodes to itself."""
        space, rng = _space(), np.random.default_rng(0)
        decode = space._decoder()
        for design in space.sample(200, seed=1):
            point = space._encode(design, rng)
            self.assertTrue(((point >= 0) & (point <= 1)).all())
            self.assertEqual(
                {p for p, v in design.flat().items() if v is not None},
                {p for p, v in decode(point).flat().items() if v is not None},
            )
            decoded = decode(point)
            self.assertEqual(decoded.stations, design.stations)
            self.assertEqual(decoded.kind, design.kind)
            self.assertEqual(decoded.thrusters, design.thrusters)
            self.assertAlmostEqual(decoded.height, design.height)
            self.assertAlmostEqual(decoded.flux, design.flux)

    def test_domains(self):
        """Tests that values map to points of domains that map to them."""
        for domain, value in (
            (_Domain(levels=["a", "b", "c"]), "b"),
            (_Domain(levels=[4]), 4),
            (_Domain(low=2.0, high=6.0), 3.0),
            (_Domain(low=1e-2, high=1e2, log=True), 1.0),
            (_Domain(low=3.0, high=3.0), 3.0),
        ):
            found = domain.from_unit(domain.to_unit(value))
            if isinstance(value, float):
                self.assertAlmostEqual(found, value)
            else:
                self.assertEqual(found, value)
        self.assertAlmostEqual(_Domain(low=1e-2, high=1e2, log=True).to_unit(1.0), 0.5)


@unittest.skipUnless(HAS_PYMOO, "requires pymoo")
class TestPymoo(unittest.TestCase):
    """
    Unit tests for searches with pymoo from given designs.
    """

    def test_initial(self):
        """
        Tests that a search evaluates its initial designs first, few or many,
        given as designs or the rows of a summary, then those it samples.
        """
        study = _study().replace(space=_discrete())
        for count in (5, 30):
            given = study.space.sample(count, seed=3)
            keys = _keys(given)
            summary = summarize(study.run(given), OBJECTIVES)
            for initial in (given, summary):
                search = optimize_pymoo(
                    study, OBJECTIVES, initial=initial, termination=("n_gen", 1)
                )
                self.assertEqual(_keys(search.evaluated)[: len(keys)], keys)
                self.assertLessEqual(len(search.evaluated), max(20, len(keys)))
                if count < 20:
                    self.assertGreater(len(search.evaluated), len(keys))

    def test_on_constraint(self):
        """
        Tests that initial designs that just meet a constraint are evaluated
        as given, though rounding could decode them beyond it.
        """
        for limit in np.random.default_rng(0).uniform(1, 699, 40):
            space = DesignSpace(
                x=Real(0.0, 700.0), constraints=[lambda d, limit=limit: d.x <= limit]
            )
            study = Study(space, lambda d: d, lambda d: {"value": d.x})
            search = optimize_pymoo(
                study,
                {"value": "max"},
                initial=[space.design(x=float(limit))],
                population=4,
                termination=("n_gen", 2),
            )
            self.assertEqual(search.evaluated[0].x, limit)
            self.assertEqual([design.x for design in search.designs], [limit])

    def test_random_numbers(self):
        """
        Tests that the designs sampled after the initial ones do not repeat the
        random numbers of the decisions that these do not make.
        """
        space = DesignSpace(
            c=Choice(x=DesignSpace(u=Real(0.0, 1.0)), y=DesignSpace(v=Real(0.0, 1.0)))
        )
        study = Study(space, lambda d: d, lambda d: {"value": 0.0})
        given = [space.design(c=("x", {"u": u})) for u in (0.1, 0.2, 0.3)]
        for seed in (0, 1, None):
            search = optimize_pymoo(
                study,
                {"value": "max"},
                initial=given,
                population=6,
                termination=("n_gen", 1),
                seed=seed,
            )
            points = search.state.pop.get("X")
            self.assertEqual(len(points), 6)
            values = points[:, space._unit_paths().index("c.y.v")]
            self.assertEqual(len(np.unique(values)), 6)

    def test_algorithm(self):
        """
        Tests that the algorithm given keeps its own sampling, and that one
        that starts from points of its own keeps them after the designs.
        """
        # pylint: disable-next=import-outside-toplevel
        from pymoo.algorithms.moo.nsga2 import NSGA2

        study = _study().replace(space=_discrete())
        given = study.space.sample(4, seed=3)
        points = np.random.default_rng(0).random((6, len(study.space._unit_paths())))
        algorithm = NSGA2(pop_size=6, sampling=points)
        own = [study.space._decode(point) for point in points]
        for distinct in (True, False):
            search = optimize_pymoo(
                study,
                OBJECTIVES,
                algorithm=algorithm,
                initial=given,
                termination=("n_gen", 1),
                distinct=distinct,
            )
            self.assertEqual(_keys(search.evaluated), _keys([*given, *own]))
            self.assertIs(algorithm.initialization.sampling, points)

    def test_population(self):
        """Tests the population of the default algorithm, and its limits."""
        study = _study()
        for population, count in ((None, 20), (7, 7)):
            search = optimize_pymoo(
                study, OBJECTIVES, population=population, termination=("n_gen", 1)
            )
            self.assertLessEqual(len(search.evaluated), count)
            self.assertGreater(len(search.evaluated), count // 2)
        with self.assertRaisesRegex(ValueError, "at least 1"):
            optimize_pymoo(study, OBJECTIVES, population=0)
        with self.assertRaisesRegex(ValueError, "its own population"):
            optimize_pymoo(study, OBJECTIVES, population=5, algorithm=object())

    def test_without_designs(self):
        """Tests that a search from no designs is one without them."""
        study = _study()
        options = {"termination": ("n_gen", 2), "seed": 4}
        plain = optimize_pymoo(study, OBJECTIVES, **options)
        empty = optimize_pymoo(study, OBJECTIVES, initial=[], **options)
        self.assertEqual(_keys(plain.evaluated), _keys(empty.evaluated))


@unittest.skipUnless(HAS_OPTUNA, "requires optuna")
class TestOptuna(unittest.TestCase):
    """
    Unit tests for searches with Optuna from given designs.
    """

    def test_initial(self):
        """
        Tests that the initial designs are those of the first trials, in
        batches or not, and count as trials.
        """
        import optuna  # pylint: disable=import-outside-toplevel

        optuna.logging.set_verbosity(optuna.logging.WARNING)
        study = _study()
        given = study.space.sample(12, seed=3)
        for batch in (1, 5):
            search = optimize_optuna(
                study, OBJECTIVES, n_trials=16, initial=given, batch_size=batch
            )
            self.assertEqual(_keys(search.evaluated)[:12], _keys(given))
            self.assertEqual(len(search.state.trials), 16)

    def test_rejected(self):
        """Tests that a search that is rejected leaves the Optuna study as is."""
        import optuna  # pylint: disable=import-outside-toplevel

        study = _study()
        criteria = Criteria(OBJECTIVES, requirements=[Requirement("value", ">=", 1)])
        optuna_study = optuna.create_study(directions=["minimize", "maximize"])
        with self.assertRaisesRegex(ValueError, "requirements need constraints"):
            optimize_optuna(
                study,
                criteria,
                optuna_study=optuna_study,
                constraints=False,
                initial=study.space.sample(2, seed=3),
            )
        self.assertEqual(optuna_study.trials, [])

    def test_other_space(self):
        """Tests that designs that are not of the design space are rejected."""
        other = DesignSpace(z=Integer(0, 3)).sample(2)
        with self.assertRaisesRegex(ValueError, "another design space"):
            optimize_optuna(_study(), OBJECTIVES, initial=other)


def _discrete():
    """The design space without continuous variables, whose designs are exact."""
    children = dict(_space().children)
    children["height"], children["flux"] = 500.0, 1.0
    return DesignSpace(**children, constraints=_space().constraints)
