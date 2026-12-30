"""
Unit tests for fingerprints of the definitions of trade studies.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import ast
import functools
import importlib
import importlib.util
import itertools
import textwrap
import os
import tempfile
import subprocess
import sys
import time
import unittest
import warnings
from types import SimpleNamespace
from unittest import mock
from datetime import datetime, timedelta, timezone
from functools import partial
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

from shapely.geometry import Point, box

from tatc.analysis import collect_observations
from tatc.generation import generate_points_fibonacci_lattice
from tatc.schemas import Instrument
from tatc.tradespace import fingerprint, sources
from tatc.tradespace import (
    CostModel,
    DesignSpace,
    Integer,
    Real,
    SatelliteCache,
    SatelliteCost,
    Study,
    Uncertain,
)
from tatc.tradespace.fingerprint import (
    _define,
    compare_definitions,
    describe,
    get_definition,
    get_fingerprint,
    warn_stale,
)

THRESHOLD = 4


def _helper(x):
    return x * THRESHOLD


def _uses_helper(d):
    return {"value": _helper(d.a)}


MODEL = None
TABLE = pd.DataFrame({"a": [1.0]})


class _Own:
    """An object of a class of the study's own, described by its attributes."""

    def __init__(self, value):
        self.value = value


def _uses_table(d):
    return {"value": TABLE.a.sum() * d.a}


def _uses_attribute(d):
    # an attribute named as the global `values`, which the function does not use
    return {"value": d.values}


values = pd.DataFrame({"a": [1.0]})  # pylint: disable=invalid-name


class _Cache:
    """State of the study's own, kept in an attribute (not described)."""

    def __init__(self):
        self.results = {}


CACHE = _Cache()


def _uses_cache(d):
    if d not in CACHE.results:
        CACHE.results[d] = object()
    return CACHE.results[d]


PAYLOAD = Instrument(name="imager", field_of_regard=30)
INSTRUMENTS = {30: Instrument(name="a", field_of_regard=30)}
SCORER = _Own(3)
METRIC = partial(max, 3)


def _uses_payload(d):
    return PAYLOAD.field_of_regard * d


def _uses_instruments(d):
    return INSTRUMENTS[d]


def _uses_scorer(d):
    return SCORER.value * d


def _uses_metric(d):
    return METRIC(d)


@functools.lru_cache(maxsize=None)
def _cached(x):
    return x * THRESHOLD


def _uses_cached(d):
    return _cached(d)


def _uses_model(d):
    return {"cost": MODEL.estimate(d.layout).total}


def _offset_cache(offset):
    """A cache of an analysis of satellites that gives an offset."""
    return SatelliteCache(lambda satellite: offset)


SATELLITES = _offset_cache(0.0)
BASE = DesignSpace(n=Integer(1, 2)).design({"n": 1})


def _uses_satellites(satellites):
    return {"m": SATELLITES(satellites)}


def _uses_base(d):
    return {"m": BASE.n * d}


START = datetime(2026, 1, 1, tzinfo=timezone.utc)


def _observe(satellite):
    return collect_observations([], satellite, START, START + timedelta(days=1))


def _space(high=4, fixed=1.0, spread=1.0):
    return DesignSpace(
        a=Integer(1, high),
        b=Real(0, lambda d: d.a * 2, step=0.5),
        fixed=fixed,
        noise=Uncertain.normal(0, spread),
    )


_SCRIPT = """
import dataclasses
import os
# (other addresses in each session, which order the sets of classes)
fillers = [type("Filler", (), {}) for _ in range(37 * int(os.environ["PYTHONHASHSEED"]))]
from typing import Annotated
from pydantic import BaseModel
from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.tradespace import DesignSpace, Integer, Study, Uncertain
@dataclasses.dataclass(frozen=True)
class OneOf:
    options: frozenset
class Model(BaseModel):
    x: float = 1.0
    parent: "Model | None" = None
    kind: Annotated[str, OneOf(frozenset({"a", "b", "c", "d"}))] = "a"
    kinds: list[Annotated[str, OneOf(frozenset({"a", "b", "c", "d"}))]] = []
class Holder(BaseModel):
    options: set[str] = set()
class Linked(BaseModel):
    k: int = 0
    links: set = set()
    __hash__ = object.__hash__
class Named(BaseModel):
    x: dict = {}
class Own(Instrument):
    x: dict = {}
def make(k):
    class Same:
        value = k
    return Same
def make_users():
    class First:
        value = make(6)
    class Second:
        value = make(7)
    return First, Second
def make_nested(k, j):
    class Inner:
        value = k
    class Made:
        inner = Inner
        other = j % 2
    return Made
class Uses:
    holder = Holder(options={"a", "b", "c", "d"})
    models = frozenset({Model, Holder, OneOf})
    same = frozenset(make(k) for k in range(5))
    others = frozenset(make_users())
    linked = Linked(links={Linked(k=k, links={Linked(k=k + 10)}) for k in range(5)})
    named = Named(x={k: Linked(k=ord(k)) for k in {"p", "q", "r", "s"}})
    keyed = Named(x={(k,): Linked(k=ord(k)) for k in {"p", "q", "r", "s"}})
    within = Satellite(
        name="a",
        orbit=CircularOrbit(altitude=5e5),
        instruments=[
            Own(name="i", x={k: Linked(k=ord(k)) for k in {"p", "q", "r", "s"}})
        ],
    )
    made = frozenset(make_nested(i % 4, i) for i in range(8))
space = DesignSpace(a=Integer(1, 4), names={"x", "y", "z"}, noise=Uncertain.uniform(0, 1))
study = Study(space, lambda d: d, lambda d: {"v": d.a in {"p", "q"}, "x": Model().x, "y": Uses.holder})
print(study.fingerprint)
"""


class TestFingerprint(unittest.TestCase):
    """
    Unit tests for fingerprints.
    """

    def test_space_definitions(self):
        """Bounds, fixed values, and distributions change the fingerprint."""
        base = get_fingerprint(_space())
        self.assertNotEqual(base, get_fingerprint(_space(high=5)))
        self.assertNotEqual(base, get_fingerprint(_space(fixed=2.0)))
        self.assertNotEqual(base, get_fingerprint(_space(spread=2.0)))

    def test_functions(self):
        """Code, closures, defaults, and plain globals change the fingerprint."""
        self.assertNotEqual(
            get_fingerprint(lambda d: d.a + 1), get_fingerprint(lambda d: d.a + 2)
        )
        fingerprints = set()
        for scale in (1, 2):
            fingerprints.add(get_fingerprint(lambda d, s=scale: d.a * s))
            fingerprints.add(get_fingerprint(partial(max, scale)))
        self.assertEqual(len(fingerprints), 4)
        global THRESHOLD  # pylint: disable=global-statement
        before = get_fingerprint(_uses_helper)
        THRESHOLD = 5
        try:
            # a plain global of a function of the same module that it calls
            self.assertNotEqual(before, get_fingerprint(_uses_helper))
        finally:
            THRESHOLD = 4

    def test_values(self):
        """Plain values, models, and arrays are described by content."""
        start = datetime(2026, 1, 1, tzinfo=timezone.utc)
        self.assertNotEqual(
            get_fingerprint(start), get_fingerprint(start + timedelta(seconds=1))
        )
        self.assertNotEqual(
            get_fingerprint(Instrument(name="a", field_of_regard=30)),
            get_fingerprint(Instrument(name="a", field_of_regard=40)),
        )
        self.assertNotEqual(
            get_fingerprint(np.arange(3)), get_fingerprint(np.arange(3) + 1)
        )
        self.assertEqual(get_fingerprint({1, 2, 3}), get_fingerprint({3, 2, 1}))
        # data frames and series by their content (and geometries by theirs)
        self.assertEqual(
            get_fingerprint(pd.DataFrame({"a": [1]})),
            get_fingerprint(pd.DataFrame({"a": [1]})),
        )
        self.assertNotEqual(
            get_fingerprint(pd.DataFrame({"a": [1]})),
            get_fingerprint(pd.DataFrame({"a": [2]})),
        )
        self.assertNotEqual(
            get_fingerprint(pd.Series([1.0], name="a")),
            get_fingerprint(pd.Series([1.0], name="b")),
        )
        points = generate_points_fibonacci_lattice(count=5, rotate=True, seed=1)
        moved = points.copy()
        moved.loc[0, "geometry"] = Point(0, 1e-9)
        self.assertEqual(
            get_fingerprint(points),
            get_fingerprint(
                generate_points_fibonacci_lattice(count=5, rotate=True, seed=1)
            ),
        )
        self.assertNotEqual(get_fingerprint(points), get_fingerprint(moved))
        # other objects are described by their type only
        # objects of installed classes by their type, and of the study's own
        # classes by their attributes (other than mutable containers)
        self.assertEqual(
            get_fingerprint(SimpleNamespace(value=1)),
            get_fingerprint(SimpleNamespace(value=2)),
        )
        self.assertNotEqual(get_fingerprint(_Own(1)), get_fingerprint(_Own(2)))

    def test_attributes_are_not_globals(self):
        """Attributes named as globals do not refer to the globals."""
        global values  # pylint: disable=global-statement,invalid-name
        before = get_fingerprint(_uses_attribute)
        values = pd.DataFrame({"a": [2.0]})
        try:
            self.assertEqual(before, get_fingerprint(_uses_attribute))
        finally:
            values = pd.DataFrame({"a": [1.0]})

    def test_data_globals(self):
        """Data that functions refer to as globals is described by content."""
        global TABLE  # pylint: disable=global-statement
        before = get_fingerprint(_uses_table)
        TABLE = pd.DataFrame({"a": [2.0]})
        try:
            self.assertNotEqual(before, get_fingerprint(_uses_table))
        finally:
            TABLE = pd.DataFrame({"a": [1.0]})

    def test_global_state(self):
        """State in the attributes of objects (such as caches) does not change
        the fingerprint, but global containers (such as of instruments) do."""
        before = get_fingerprint(_uses_cache)
        _uses_cache(1)
        self.assertEqual(before, get_fingerprint(_uses_cache))
        global INSTRUMENTS  # pylint: disable=global-statement
        before = get_fingerprint(_uses_instruments)
        INSTRUMENTS = {30: Instrument(name="a", field_of_regard=45)}
        try:
            self.assertNotEqual(before, get_fingerprint(_uses_instruments))
        finally:
            INSTRUMENTS = {30: Instrument(name="a", field_of_regard=30)}

    def test_globals_by_content(self):
        """Globals are described as the values they are: models, objects of the
        study's own classes, partial functions, and decorated functions."""
        global THRESHOLD  # pylint: disable=global-statement
        cases = [
            ("PAYLOAD", _uses_payload, Instrument(name="imager", field_of_regard=60)),
            ("SCORER", _uses_scorer, _Own(5)),
            ("METRIC", _uses_metric, partial(max, 5)),
        ]
        for name, function, changed in cases:
            with self.subTest(name=name):
                original = globals()[name]
                before = get_fingerprint(function)
                globals()[name] = changed
                try:
                    self.assertNotEqual(before, get_fingerprint(function))
                finally:
                    globals()[name] = original
        # a function that a decorator wraps, by the wrapped function's code
        before = get_fingerprint(_uses_cached)
        THRESHOLD = 5
        try:
            self.assertNotEqual(before, get_fingerprint(_uses_cached))
        finally:
            THRESHOLD = 4

    def test_one_rule(self):
        """A global is described as the same value given directly is."""
        for name, function in (
            ("PAYLOAD", _uses_payload),
            ("INSTRUMENTS", _uses_instruments),
            ("SCORER", _uses_scorer),
            ("METRIC", _uses_metric),
            ("TABLE", _uses_table),
        ):
            with self.subTest(name=name):
                described = get_definition(f=function)["values"]["f"]["globals"]
                given = get_definition(globals()[name])["values"]["0"]
                self.assertEqual(described[name], given)

    def test_versions(self):
        """The same study with other code is found across versions of Python,
        whose code orders, groups, and repeats constants differently, and a
        study of other literals is not."""
        # pylint: disable=protected-access
        # the constants of the same function in Python 3.10 and 3.14
        older = {
            "code": "aa",
            "constants": [
                "target_hash",
                0,
                "sufficient",
                "0.0",
                100,
                {"code": "bb", "constants": [1], "names": []},
                "evaluate.<locals>.<listcomp>",
                ["sufficient", "n"],
                None,
            ],
            "names": ["groupby"],
        }
        newer = {
            "code": "cc",
            "constants": ["target_hash", "sufficient", "0.0", "n", 0, 100, 100, 1],
            "names": ["groupby", "size"],
        }
        self.assertEqual(
            fingerprint._without_code({"f": older}),
            fingerprint._without_code({"f": newer}),
        )
        other = {**newer, "constants": [*newer["constants"], 4]}
        self.assertNotEqual(
            fingerprint._without_code({"f": older}),
            fingerprint._without_code({"f": other}),
        )
        # of definitions
        definition = {"values": {"f": newer}}
        self.assertEqual(
            fingerprint._find_stale(
                definition,
                {"a": {"values": {"f": older}}, "b": None, "c": {"values": {}}},
                lambda key: 1,
            ),
            {"a": 1},
        )

    def test_dataclasses(self):
        """Dataclasses, such as cost models, are described by their fields."""
        cheap = CostModel(SatelliteCost(first_unit=10))
        dear = CostModel(SatelliteCost(first_unit=12))
        self.assertNotEqual(get_fingerprint(cheap), get_fingerprint(dear))
        global MODEL  # pylint: disable=global-statement
        MODEL = cheap
        before = get_fingerprint(_uses_model)
        MODEL = dear
        # a dataclass that a function refers to as a global
        self.assertNotEqual(before, get_fingerprint(_uses_model))

    def test_study(self):
        """A study's fingerprint changes with its seed and random numbers."""

        def study(**kwargs):
            return Study(_space(), lambda d: d, lambda d: {"value": d.a}, **kwargs)

        fingerprints = {
            study().fingerprint,
            study(seed=1).fingerprint,
            study(common_random_numbers=False).fingerprint,
        }
        self.assertEqual(len(fingerprints), 3)
        # but not with the settings of its execution
        self.assertEqual(study().fingerprint, study(n_jobs=2).fingerprint)

    def test_modules(self):
        """A definition has the modules of TAT-C (and resources) values depend on."""
        modules = get_definition(_observe)["modules"]
        # the module that defines a function imported from a package, not
        # the package, and the modules that it imports
        self.assertIn("tatc.analysis.point_sampling", modules)
        self.assertIn("tatc.schemas.space.satellite", modules)
        self.assertNotIn("tatc.analysis", modules)
        self.assertNotIn("tatc.analysis.ro_sampling", modules)
        self.assertFalse(any(m.startswith("tatc.tradespace") for m in modules))
        self.assertIn("resources/defaults.yml", get_definition(_observe)["resources"])
        # studies depend on the modules of studies and their design spaces
        study = Study(_space(), lambda d: d, lambda d: {"value": d.a}).definition
        self.assertIn("tatc.tradespace.study", study["modules"])
        self.assertIn("tatc.tradespace.nodes", study["modules"])
        self.assertNotIn("tatc.tradespace.pareto", study["modules"])
        # plain values depend on no modules
        self.assertEqual(get_definition(1, a="x")["modules"], {})

    def test_source(self):
        """The source of the modules values depend on changes the fingerprint."""
        original = fingerprint._hash  # pylint: disable=protected-access

        def edited(name):
            return lambda path: "edited" if path.name == name else original(path)

        before = get_fingerprint(_observe)
        with mock.patch.object(fingerprint, "_hash", edited("point_sampling.py")):
            self.assertNotEqual(before, get_fingerprint(_observe))
        with mock.patch.object(fingerprint, "_hash", edited("pareto.py")):
            self.assertEqual(before, get_fingerprint(_observe))
        self.assertEqual(before, get_fingerprint(_observe))

    def test_imports_resolve(self):
        """Every import of a module of TAT-C resolves to modules of TAT-C."""
        # pylint: disable=protected-access
        files = sources._module_files()
        self.assertIn("tatc.tradespace.fingerprint", files)
        for module in files:
            for _, other in sources._imports(module):
                self.assertIn(other, files, f"{other} (imported by {module})")
        modules, resources = sources._get_dependencies(files)
        self.assertEqual(set(modules), set(files))
        self.assertTrue(resources)
        # a constant of a package depends on its source only
        self.assertEqual(
            sources._resolve_import("tatc", "__version__"), {("file", "tatc")}
        )

    def test_static_imports(self):
        """Modules of TAT-C import modules by statements only (not by name)."""
        # pylint: disable=protected-access
        for module, path in sources._module_files().items():
            if module == "tatc._core.moved":
                # imports moved modules by their former paths, whose objects
                # have the names (and so the files) of their current modules
                continue
            if module == "tatc.tradespace.sources":
                continue  # imports what the functions of studies import
            tree = ast.parse(path.read_bytes())
            for node in ast.walk(tree):
                if isinstance(node, ast.Call):
                    name = getattr(node.func, "id", getattr(node.func, "attr", None))
                    self.assertNotIn(name, ("import_module", "__import__"), module)

    @staticmethod
    def _run_with_package(evaluate, helpers, init=""):
        """Gets the fingerprints of a study before and after it runs, and its
        values, in a session of its own with a package of a submodule."""
        with tempfile.TemporaryDirectory() as folder:
            package = Path(folder) / "fingerprint_package"
            package.mkdir()
            (package / "__init__.py").write_text(init, encoding="utf-8")
            (package / "helpers.py").write_text(helpers, encoding="utf-8")
            with (
                mock.patch.object(sys, "path", [folder, *sys.path]),
                mock.patch.dict(sys.modules),
                mock.patch.dict(os.environ),
            ):
                importlib.invalidate_caches()
                study = Study(DesignSpace(a=Integer(1, 2)), lambda d: d, evaluate)
                before = study.fingerprint
                values = list(study.run()["value"])
                return before, study.fingerprint, values

    def test_submodules_that_functions_import(self):
        """Submodules that functions import are described before they load."""

        def evaluate(d):
            # pylint: disable-next=import-outside-toplevel, import-error
            from fingerprint_package import helpers

            return {"value": helpers.scaled(d.a)}

        code = "def scaled(a):\n    return {} * a\n"
        before, after, values = self._run_with_package(evaluate, code.format(2))
        self.assertEqual(before, after)
        self.assertEqual(values, [2, 4])
        # (a store does not reuse the results of other code)
        other, _, values = self._run_with_package(evaluate, code.format(3))
        self.assertNotEqual(other, before)
        self.assertEqual(values, [3, 6])

    def test_submodules_load_when_functions_import_them(self):
        """Fingerprints do not load submodules before what functions do first."""

        def evaluate(d):
            os.environ["FINGERPRINT_FACTOR"] = "10"
            # pylint: disable-next=import-outside-toplevel, import-error
            from fingerprint_package import helpers

            return {"value": helpers.FACTOR * d.a}

        before, after, values = self._run_with_package(
            evaluate,
            "import os\nFACTOR = int(os.environ.get('FINGERPRINT_FACTOR', 1))\n",
        )
        self.assertEqual(before, after)
        self.assertEqual(values, [10, 20])

    def test_submodules_that_functions_do_not_reach(self):
        """Fingerprints do not run submodules that functions do not load."""

        def evaluate(d):
            if d.a > 2:
                # pylint: disable-next=import-outside-toplevel, import-error
                from fingerprint_package import helpers

                return {"value": helpers.scaled(d.a)}
            return {"value": d.a}

        before, after, values = self._run_with_package(
            evaluate, "raise SystemExit('loaded')\n"
        )
        self.assertEqual(before, after)
        self.assertEqual(values, [1, 2])

    def test_submodules_that_change_what_is_described(self):
        """Submodules that add to a dictionary that a function refers to, such
        as a registry, do not do so while it is described."""

        def evaluate(d):
            # pylint: disable-next=import-outside-toplevel, import-error
            from fingerprint_package import REGISTRY

            return {"value": REGISTRY["low"](d.a)}

        _, _, values = self._run_with_package(
            evaluate,
            "from fingerprint_package import REGISTRY\nREGISTRY['high'] = abs\n",
            "REGISTRY = {}\n"
            "def low(a):\n"
            "    from fingerprint_package import helpers\n"
            "    return 2 * a\n"
            "REGISTRY['low'] = low\n",
        )
        self.assertEqual(values, [2, 4])

    def test_compare(self):
        """Comparisons of definitions name what differs."""

        def study(high=4, offset=0.0, seed=0):
            return Study(
                _space(high=high),
                lambda d: d,
                lambda d, offset=offset: {"value": d.a + offset},
                seed=seed,
            ).definition

        base = study()
        self.assertEqual(compare_definitions(base, study()), [])
        self.assertEqual(
            compare_definitions(base, study(high=5)),
            ["space.children.a.high: 4 -> 5"],
        )
        self.assertEqual(
            compare_definitions(base, study(offset=1.0)),
            ["evaluate.defaults[0]: 0.0 -> 1.0"],
        )
        self.assertEqual(
            compare_definitions(base, study(high=5, seed=1), limit=1),
            ["seed: 0 -> 1", "1 more"],
        )
        other = {
            **base,
            "python": "cpython 0.0",
            "modules": {**base["modules"], "tatc.tradespace.nodes": "edited"},
        }
        self.assertEqual(
            compare_definitions(base, other),
            [
                f"python: {base['python']} -> cpython 0.0",
                "module tatc.tradespace.nodes",
            ],
        )
        self.assertTrue(base["python"].endswith(f"{sys.version_info[1]}"))

    def test_stable_between_sessions(self):
        """Fingerprints do not change between sessions (with other hash seeds)."""
        # the sessions run at once, as each spends seconds importing tatc
        sessions = [
            subprocess.Popen(
                [sys.executable, "-c", _SCRIPT],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env={**os.environ, "PYTHONHASHSEED": seed},
            )
            for seed in ("1", "2", "3")
        ]
        prints = set()
        for session in sessions:
            output, errors = session.communicate()
            self.assertEqual(session.returncode, 0, errors)
            prints.add(output.strip())
        self.assertEqual(len(prints), 1)


_BOX = box(0, 0, 1, 1)


def _uses_box(d):
    return {"area": _BOX.area * d.a}


def _function(source, **names):
    """A function `f` of source code, with globals."""
    namespace = dict(names)
    exec(source, namespace)  # pylint: disable=exec-used
    return namespace["f"]


class TestDescriptions(unittest.TestCase):
    """
    Unit tests for the descriptions of values that fingerprints hash.
    """

    def test_geometries(self):
        """Geometries are described by their content, also as globals."""

        def closing(geometry):
            return lambda d: geometry.area * d.a

        self.assertNotEqual(
            get_fingerprint(f=closing(box(0, 0, 1, 1))),
            get_fingerprint(f=closing(box(0, 0, 2, 2))),
        )
        self.assertEqual(
            get_fingerprint(f=closing(box(0, 0, 1, 1))),
            get_fingerprint(f=closing(box(0, 0, 1, 1))),
        )
        described = get_definition(f=_uses_box)["values"]["f"]["globals"]["_BOX"]
        self.assertIn("data", described)

    def test_docstrings(self):
        """The docstrings of functions do not change fingerprints."""
        one = _function('def f(x):\n    """One."""\n    return x\n')
        other = _function('def f(x):\n    """Another."""\n    return x\n')
        changed = _function('def f(x):\n    """One."""\n    return x + 1\n')
        self.assertEqual(get_fingerprint(f=one), get_fingerprint(f=other))
        self.assertNotEqual(get_fingerprint(f=one), get_fingerprint(f=changed))

    def test_own_modules(self):
        """Functions of modules that are not installed are described by code."""
        with tempfile.TemporaryDirectory() as directory:
            Path(directory, "tatc_own_helpers.py").write_text(
                "def helper(x):\n    return x + 1\n", encoding="utf-8"
            )
            sys.path.insert(0, directory)
            try:
                module = importlib.import_module("tatc_own_helpers")
                calling = _function(
                    "def f(x):\n    return helper(x)\n", helper=module.helper
                )
                described = get_definition(f=calling)["values"]["f"]["globals"]
                self.assertIn("code", described["helper"])
                # functions of installed modules by their names
                installed = _function("def f(x):\n    return isna(x)\n", isna=pd.isna)
                described = get_definition(f=installed)["values"]["f"]["globals"]
                self.assertEqual(set(described["isna"]), {"name"})
            finally:
                sys.path.remove(directory)
                sys.modules.pop("tatc_own_helpers", None)

    def test_own_module_attributes(self):
        """Functions and values of a module of the study's own that a function
        reaches through the module are described as globals."""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory, "tatc_own_attributes.py")
            path.write_text(
                "LIMIT = 2\n\ndef score(x):\n    return x * 1\n", encoding="utf-8"
            )
            sys.path.insert(0, directory)
            try:
                module = importlib.import_module("tatc_own_attributes")
                calling = _function(
                    "def f(x):\n    return helpers.score(x) + helpers.LIMIT\n",
                    helpers=module,
                )
                before = get_fingerprint(f=calling)
                described = get_definition(f=calling)["values"]["f"]["globals"]
                self.assertEqual(
                    set(described["helpers"]["attributes"]), {"score", "LIMIT"}
                )
                # (of another size, so that its compiled code is not reused)
                path.write_text(
                    "LIMIT = 2\n\ndef score(x):\n    return x * 20\n", encoding="utf-8"
                )
                importlib.reload(module)
                self.assertNotEqual(before, get_fingerprint(f=calling))
            finally:
                sys.path.remove(directory)
                sys.modules.pop("tatc_own_attributes", None)


_USE = "def f(n):\n    return A(x=n).x\n"
"""The source of a function that uses a class `A` of the study's own."""


class TestOwnClasses(unittest.TestCase):
    """
    Unit tests for the descriptions of the classes and objects of a study's
    own code.
    """

    def test_objects(self):
        """Callable objects of the study's own classes are described by their
        attributes and the code of their classes' methods."""

        def classes(body):
            namespace = {"__name__": "__main__"}
            exec(  # pylint: disable=exec-used
                "class Score:\n"
                "    def __init__(self, k):\n"
                "        self.k = k\n"
                "        self.calls = []\n"
                "    def __call__(self, d):\n"
                f"        return {body}\n",
                namespace,
            )
            return namespace["Score"]

        score = classes("{'v': d.a * self.k}")
        self.assertNotEqual(get_fingerprint(f=score(1)), get_fingerprint(f=score(3)))
        self.assertEqual(get_fingerprint(f=score(1)), get_fingerprint(f=score(1)))
        # mutable attributes (such as records of calls) are state, not described
        counted = score(1)
        counted.calls.append(1)
        self.assertEqual(get_fingerprint(f=counted), get_fingerprint(f=score(1)))
        # the code of the methods of the class
        edited = classes("{'v': d.a + self.k}")
        self.assertNotEqual(get_fingerprint(f=score(1)), get_fingerprint(f=edited(1)))

    @staticmethod
    def _define(source, shift=0):
        """Gets a function `f` of the study's own by the source of its module,
        after some empty lines."""
        namespace = {"__name__": "__main__"}
        source = (
            "import dataclasses\n"
            "import enum\n"
            "from typing import Annotated, Any, ClassVar, NamedTuple, Optional, Union\n"
            "from typing import Literal\n"
            "import pydantic\n"
            "from pydantic import AfterValidator, BaseModel, ConfigDict, Discriminator\n"
            "from pydantic import Field, PrivateAttr, Tag, field_validator\n"
            "from pydantic import AnyUrl, TypeAdapter, model_validator\n"
            "from typing import Dict, Generic, TypeVar as PlainTypeVar\n"
            "import decimal, pathlib, re, uuid\n"
            "from typing_extensions import TypeAliasType, TypedDict, TypeVar\n"
            "from uuid import SafeUUID\n"
            "from tatc.schemas import CircularOrbit, Instrument, Satellite\n"
            "from tatc.sizing import SpacecraftSizing\n" + "\n" * shift + source
        )
        exec(source, namespace)  # pylint: disable=exec-used
        return namespace["f"]

    def test_lines(self):
        """Neither the lines of classes nor what Python and pydantic keep of
        them change fingerprints, but their values do."""
        use = "def f(n):\n    return A().x\n"
        for source in (
            "class A:\n    x: float = 1.0\n" + use,
            "class A(NamedTuple):\n    x: float = 1.0\n" + use,
            "@dataclasses.dataclass\nclass A:\n    x: float = 1.0\n" + use,
            "class A(BaseModel):\n    x: float = 1.0\n" + use,
            "class A(SpacecraftSizing):\n    x: float = 1.0\n" + use,
            "def f(n):\n    class A:\n        x: float = 1.0\n    return A().x\n",
        ):
            with self.subTest(source=source):
                before = get_fingerprint(self._define(source))
                # (lines beyond 255 have other instructions)
                for shift in (0, 1, 300):
                    moved = self._define(source, shift)
                    self.assertEqual(before, get_fingerprint(moved))
                edited = self._define(source.replace("1.0", "2.0"))
                self.assertNotEqual(before, get_fingerprint(edited))

    def test_fields_of_models(self):
        """What changes the values that the fields of the study's own pydantic
        models take changes fingerprints."""
        check = "def check(v):\n    return v + 1\n"
        use = "def f(n):\n    return A(x=n).x\n"
        for source, old, new in (
            ("class A(BaseModel):\n    x: float\n", "float", "int"),
            ("class A(BaseModel):\n    x: float = Field(1, gt=0)\n", "gt=0", "gt=1"),
            (
                "class A(BaseModel):\n    x: tuple = Field(default_factory=lambda: (1,))\n",
                "(1,)",
                "(2,)",
            ),
            (
                "class A(BaseModel):\n    x: float\n    _y: int = PrivateAttr(1)\n",
                "PrivateAttr(1)",
                "PrivateAttr(2)",
            ),
            (
                check
                + "class A(BaseModel):\n    x: Annotated[float, AfterValidator(check)]\n",
                "v + 1",
                "v + 2",
            ),
            (
                check + "class A(BaseModel):\n"
                "    x: list[Annotated[float, AfterValidator(check)]]\n",
                "v + 1",
                "v + 2",
            ),
            (
                "class B(BaseModel):\n    y: float = 1\n"
                "class A(BaseModel):\n    x: list[B]\n",
                "y: float = 1",
                "y: float = 2",
            ),
        ):
            with self.subTest(source=source):
                before = get_fingerprint(self._define(source + use))
                self.assertEqual(before, get_fingerprint(self._define(source + use)))
                edited = self._define(source.replace(old, new) + use)
                self.assertNotEqual(before, get_fingerprint(edited))

    def _check_edits(self, *cases, use=""):
        """Checks that sources give the same fingerprints when they are defined
        again on other lines, and others when they are edited (each case is a
        source, a part of it, and what replaces it), each followed by the
        source of its `use`."""
        for source, old, new in cases:
            with self.subTest(source=source, new=new):
                self.assertIn(old, source)
                before = get_fingerprint(self._define(source + use))
                moved = self._define(source + use, 3)
                self.assertEqual(before, get_fingerprint(moved))
                edited = self._define(source.replace(old, new) + use)
                self.assertNotEqual(before, get_fingerprint(edited))

    def test_enumerations(self):
        """The values of enumerations of the study's own, their order, and
        their methods change fingerprints, as do members in use."""
        kind = "class A(enum.Enum):\n    X = 1\n    Y = 2\n"
        method = "    def g(self):\n        return self.value * 3\n"
        self._check_edits(
            (kind + "def f(n):\n    return A.X.value\n", "X = 1", "X = 4"),
            (
                kind + "def f(n):\n    return list(A)[0]\n",
                "X = 1\n    Y = 2",
                "Y = 2\n    X = 1",
            ),
            (kind + method + "def f(n):\n    return A.X.g()\n", "* 3", "* 4"),
            (kind + "M = A.X\ndef f(n):\n    return M\n", "M = A.X", "M = A.Y"),
            (kind + "M = A.X\ndef f(n):\n    return M.value\n", "X = 1", "X = 4"),
            # one that is also a number, and one of a class
            (
                kind.replace("Enum", "IntEnum")
                + method
                + "M = A.X\ndef f(n):\n    return M.g()\n",
                "* 3",
                "* 4",
            ),
            (
                kind + "class B:\n    m = A.X\ndef f(n):\n    return B.m\n",
                "m = A.X",
                "m = A.Y",
            ),
            # one of the type of a field
            (
                kind + "class B(BaseModel):\n    x: list[Literal[A.X]]\n"
                "def f(n):\n    return B(x=n).x\n",
                "X = 1",
                "X = 4",
            ),
            # one of an installed module
            (
                "M = SafeUUID.safe\ndef f(n):\n    return M\n",
                "SafeUUID.safe",
                "SafeUUID.unsafe",
            ),
        )

    def test_objects_of_models(self):
        """The classes of objects of the study's own pydantic models change
        fingerprints, as does all of their data."""
        model = (
            "class A(BaseModel):\n    x: object = 1.0\n    _y: int = PrivateAttr(1)\n"
            "    def g(self):\n        return self.x * 2\n"
        )
        use = "def f(n):\n    return M.g()\n"
        satellite = (
            "class I(Instrument):\n    k: float = 1.0\n"
            "    def g(self):\n        return self.k * 2\n"
            "M = Satellite(name='a', orbit=CircularOrbit(altitude=5e5),"
            " instruments=[I(name='i', k=3)])\n"
            "def f(n):\n    return M.instruments[0].g()\n"
        )
        self._check_edits(
            (model + "M = A()\n" + use, "* 2", "* 3"),
            (model + "M = [A()]\ndef f(n):\n    return M[0].g()\n", "* 2", "* 3"),
            (model + "M = A(x=3)\n" + use, "x=3", "x=4"),
            # a function, of which there is no JSON
            (
                model + "M = A(x=lambda v: v + 1)\ndef f(n):\n    return M.x(n)\n",
                "v + 1",
                "v + 2",
            ),
            # an object that its own method refers to
            (model.replace("self.x", "M.x") + "M = A()\n" + use, "* 2", "* 3"),
            # within a model of TAT-C, which declares neither its field nor method
            (satellite, "* 2", "* 3"),
            (satellite, "k=3", "k=4"),
        )

    def test_models_without_all_fields(self):
        """Models that were made without some of their fields are described by
        those that they have."""
        self._check_edits(
            (
                "M = Satellite.model_construct(name='a')\ndef f(n):\n    return M\n",
                "'a'",
                "'b'",
            ),
            (
                "class A(BaseModel):\n    x: int\n    y: int\n"
                "M = A.model_construct(x=1)\ndef f(n):\n    return M.x\n",
                "x=1",
                "x=2",
            ),
        )

    def test_computed_attributes(self):
        """What objects keep once it is computed does not change fingerprints,
        and is noted as unseen if the study's own class declares it as a
        private attribute."""
        # pylint: disable=protected-access
        cached = "    @functools.cached_property\n    def g(self):\n        return 2\n"
        use = "M = A()\ndef f(n):\n    return M.g\n"
        for source, unseen in (
            (
                "class A(BaseModel):\n    _y: Any = PrivateAttr(None)\n"
                "    @property\n    def g(self):\n        self._y = (1,)\n" + use,
                ["A._y (a private attribute)"],
            ),
            *(
                (
                    f"class A(BaseModel):\n    _y: {declared}\n"
                    f"    @property\n    def g(self):\n        self._y {step}\n" + use,
                    ["A._y (a private attribute)"],
                )
                for declared, step in (
                    ("bool = False", "= True"),
                    ("int = 0", "+= 1"),
                    ("tuple", "= (1,)"),
                )
            ),
            (
                "from tatc.utils.atmosphere import SolarActivityHistory\n"
                "class A(SolarActivityHistory):\n    pass\n"
                "M = A.model_construct()\n"
                "def f(n):\n    M._hash = (1,)\n",
                [],
            ),
            (
                "import functools\nclass A:\n" + cached + use,
                ["A.g (a cached property)"],
            ),
            (
                "import functools\nclass A(enum.Enum):\n    X = 1\n"
                + cached
                + "def f(n):\n    return A.X.g\n",
                ["A.g (a cached property)"],
            ),
        ):
            with self.subTest(source=source):
                function = self._define(source)
                before, noted = fingerprint._define(f=function)
                self.assertEqual(noted, [])
                function(1)
                after, noted = fingerprint._define(f=function)
                self.assertEqual(before, after)
                self.assertEqual(noted, unseen)
        # the attitude that an instrument is given is not computed
        function = self._define(
            "class A(Instrument):\n    pass\n"
            "M = A(name='a')\ndef f(n):\n    return M\n"
        )
        before = get_fingerprint(function)
        function.__globals__["M"]._attitude = (1,)
        self.assertNotEqual(before, get_fingerprint(function))

    def test_nested_models(self):
        """Models are described however deep they are nested."""
        # pylint: disable=protected-access
        source = (
            "class A(BaseModel):\n    x: list = []\n    y: int = 1\n"
            "M = A(y=5)\nfor _ in range(400):\n    M = A(x=[M])\n"
            "def f(n):\n    return M\n"
        )
        self._check_edits((source, "y=5", "y=6"))
        self.assertEqual(fingerprint._define(f=self._define(source))[1], [])

    def test_linked_models(self):
        """Models that refer to one another are described once each, whatever
        the number of paths to them."""
        source = (
            "class A(BaseModel):\n    x: list = []\n    y: int = 1\n"
            "M = [A(y=i) for i in range(20)]\nfor a in M:\n    a.x = M\n"
            "M[19].y = 50\ndef f(n):\n    return M[0].x[n].y\n"
        )
        self._check_edits((source, "y = 50", "y = 60"))
        function = self._define(source + "M = M[0]\n")
        definition = get_definition(f=function)
        self.assertEqual(
            [
                model["attributes"]["y"]
                for model in definition["values"]["f"]["globals"]["M"]["models"]
            ],
            [*range(1, 19), 50],
        )

    def test_order_of_dictionaries(self):
        """The order of dictionaries of models does not change fingerprints, nor
        that of attributes, but which model has which key does."""
        models = "class P(BaseModel):\n    y: int = 0\n"
        model = models + "class A(BaseModel):\n    x: dict\n"
        plain = models + "class A:\n    def __init__(self, x):\n"
        plain += "        self.__dict__.update(x)\n"
        use = "def f(n):\n    return M\n"
        for source, first, second in (
            (model, "'p'", "'q'"),
            (model, "1", "2"),
            (model, "('p', 1)", "('p', 2)"),
            (plain, "'p'", "'q'"),
        ):
            with self.subTest(source=source, first=first):
                prints = [
                    get_fingerprint(
                        self._define(f"{source}M = A(x={{{items}}})\n{use}")
                    )
                    for items in (
                        f"{first}: P(y=1), {second}: P(y=2)",
                        f"{second}: P(y=2), {first}: P(y=1)",
                        f"{first}: P(y=2), {second}: P(y=1)",
                    )
                ]
                self.assertEqual(prints[0], prints[1])
                self.assertNotEqual(prints[0], prints[2])
        # keys of the same description
        prints = {
            get_fingerprint(
                self._define(
                    "class P(BaseModel):\n    y: int = 0\n"
                    "    __hash__ = object.__hash__\n"
                    "class A(BaseModel):\n    x: dict\n"
                    f"M = A(x={{P(): P(y={y}), P(): P(y={3 - y})}})\n{use}"
                )
            )
            for y in (1, 2)
        }
        self.assertEqual(len(prints), 1)

    def test_models_nested_in_sets(self):
        """Models nested in sets, however deep, are described to a depth, and
        those within others are noted as unseen."""
        source = (
            "class A(BaseModel):\n    y: int = 0\n    links: set = set()\n"
            "    __hash__ = object.__hash__\nM = A(y=5)\n"
            "for _ in range(DEEP):\n    M = A(links={M})\n"
            "def f(n):\n    return M\n"
        )
        self._check_edits((source.replace("DEEP", "3"), "y=5", "y=6"))
        _, unseen = _define(f=self._define(source.replace("DEEP", "400")))
        self.assertEqual(len(unseen), 1)

    def test_attributes_of_members(self):
        """The attributes of the members of enumerations change fingerprints."""
        kind = (
            "class A(enum.Enum):\n    X = (1, 2.5)\n"
            "    def __new__(cls, value, k):\n        member = object.__new__(cls)\n"
            "        member._value_ = value\n        member.k = k\n"
            "        return member\n"
        )
        self._check_edits(
            (kind + "M = A.X\ndef f(n):\n    return M.k\n", "2.5", "9.5"),
            (kind + "def f(n):\n    return A.X.k\n", "2.5", "9.5"),
        )

    def test_members_that_describe_themselves(self):
        """Members of enumerations with a method `__fingerprint__` are described
        by it, also those that are strings."""
        for base in ("enum.Enum", "str, enum.Enum"):
            with self.subTest(base=base):
                function = self._define(
                    f"class A({base}):\n    X = '1'\n"
                    "    def __fingerprint__(self):\n        return next(VERSIONS)\n"
                    "VERSIONS = iter('ab')\nM = A.X\ndef f(n):\n    return M\n"
                )
                described = [get_definition(f=function)["values"]["f"] for _ in "ab"]
                self.assertEqual(
                    [d["globals"]["M"]["fingerprint"] for d in described], ["a", "b"]
                )

    def test_classes_of_many_objects(self):
        """The class of many objects is described once, not for each."""
        # pylint: disable=protected-access
        for source in (
            "class A(enum.IntEnum):\n    X = 1\n    Y = 2\nM = list(A) * 50\n",
            "class A(BaseModel):\n    x: Any = 1\nM = [A(x=A(x=i)) for i in range(50)]\n",
            "class A:\n    x = 1\nM = [A() for _ in range(50)]\n",
        ):
            with self.subTest(source=source):
                function = self._define(source + "def f(n):\n    return M[n]\n")
                with mock.patch.object(
                    fingerprint._Describer,
                    "class_of",
                    autospec=True,
                    side_effect=fingerprint._Describer.class_of,
                ) as described:
                    get_fingerprint(function)
                self.assertEqual(described.call_count, 1)

    def test_models_without_own_classes(self):
        """Models without objects of the study's own classes are described by
        their data only."""
        described = get_definition(f=PAYLOAD)["values"]["f"]
        self.assertEqual(
            described,
            {
                "type": "tatc.schemas.instrument.simple.Instrument",
                **PAYLOAD.model_dump(mode="json"),
            },
        )

    def test_validators_of_models(self):
        """The modes, fields, and order of the validators of models change
        fingerprints, as does the function that runs after a model is made."""
        validator = (
            "class A(BaseModel):\n    x: float\n    y: float = 1\n"
            "    @field_validator('x', mode='after')\n    @classmethod\n"
            "    def g(cls, v):\n        return v\n"
        )
        first = "    @model_validator(mode='after')\n    def g(self):\n        return self\n"
        second = first.replace("def g", "def h")
        model = "class A(BaseModel):\n    x: float\n"
        self._check_edits(
            (validator, "'after'", "'before'"),
            (validator, "'x', mode", "'y', mode"),
            (validator, "return v", "return v + 1"),
            (model + first + second, first + second, second + first),
            (
                model + "    _y: int = PrivateAttr(1)\n"
                "    def model_post_init(self, context):\n        self.x + 1\n",
                "self.x + 1",
                "self.x + 2",
            ),
            use=_USE,
        )

    def test_settings_of_models(self):
        """The configuration of models and the settings of their fields change
        fingerprints, but not their documentation."""
        config = (
            "class A(BaseModel):\n    model_config = ConfigDict(extra='allow')\n"
            "    x: float\n"
        )
        field = (
            "class A(BaseModel):\n    x: float = Field('1', validate_default=True)\n"
        )
        alias = "class A(BaseModel):\n    x: float = Field(1, alias='p')\n"
        pattern = f"class A(BaseModel):\n    x: str = Field(pattern='{'a' * 300}b')\n"
        self._check_edits(
            (config, "allow", "forbid"),
            (field, "=True", "=False"),
            (alias, "'p'", "'q'"),
            (alias, "alias", "validation_alias"),
            (pattern, "ab'", "ac'"),
            use=_USE,
        )
        use = "def f(n):\n    return A(p=n).x\n"
        documented = alias.replace("alias", "title='X', description='Y', alias")
        self.assertEqual(
            get_fingerprint(self._define(alias + use)),
            get_fingerprint(self._define(documented + use)),
        )

    def test_types_of_fields(self):
        """The annotations of the classes that are the types of the fields of
        models change fingerprints, as do type aliases, discriminators, and
        constraints of the study's own."""
        use = "class A(BaseModel):\n    x: B\n"
        named = "y: float"
        check = "def check(v):\n    return v + 1\n"
        checked = "y: Annotated[float, AfterValidator(check)]"
        offset = (
            "class Offset:\n    def __init__(self, k):\n        self.k = k\n"
            "    def __get_pydantic_core_schema__(self, source, handler):\n"
            "        return handler(source)\n    def g(self, v):\n        return v + 1\n"
            "class A(BaseModel):\n    x: Annotated[float, Offset(1)]\n"
        )
        union = (
            "def kind(v):\n    return 'i' if v > 1 else 'f'\n"
            "class A(BaseModel):\n    x: Annotated[Union[Annotated[int, Tag('i')], "
            "Annotated[float, Tag('f')]], Discriminator(kind)]\n"
        )
        alias = (
            "P = TypeAliasType('P', Annotated[float, Field(gt=0)])\n"
            "class A(BaseModel):\n    x: P\n"
        )
        cases = []
        for kind in (
            "@dataclasses.dataclass\nclass B:\n    ",
            "@pydantic.dataclasses.dataclass\nclass B:\n    ",
            "class B(TypedDict):\n    ",
            "class B(NamedTuple):\n    ",
        ):
            cases.append((kind + named + "\n" + use, "y: float", "y: int"))
            cases.append((check + kind + checked + "\n" + use, "v + 1", "v + 2"))
        # an attribute of the name of that of a validator
        named_func = (
            "@dataclasses.dataclass\nclass B:\n    y: float = 1\n"
            "    def func(self):\n        return 1\n"
            "class A(BaseModel):\n    x: Optional[B] = None\n"
        )
        self._check_edits(
            *cases,
            (
                "class B(TypedDict, total=True):\n    y: float\n" + use,
                "total=True",
                "total=False",
            ),
            (named_func, "= 1\n", "= 2\n"),
            (offset, "Offset(1)", "Offset(2)"),
            (offset, "v + 1", "v - 1"),
            (union, "v > 1", "v > 2"),
            (alias, "gt=0", "gt=1"),
            (alias.replace("x: P", "x: list[P]"), "gt=0", "gt=1"),
            use=_USE,
        )

    def test_pydantic_dataclasses(self):
        """The fields of the study's own pydantic dataclasses change
        fingerprints, as those of its models do."""
        kind = "@pydantic.dataclasses.dataclass\nclass A:\n    "
        check = "def check(v):\n    return v + 1\n"
        self._check_edits(
            (kind + "x: float = Field(1, gt=0)\n", "gt=0", "gt=1"),
            (kind + "x: float = Field(1, gt=0)\n", "float", "int"),
            (kind + "x: float = Field(1, gt=0)\n", "(1,", "(2,"),
            (kind + "x: tuple = Field(default_factory=lambda: (1,))\n", "1,", "2,"),
            (
                check + kind + "x: Annotated[float, AfterValidator(check)]\n",
                "v + 1",
                "v + 2",
            ),
            (
                kind.replace("dataclass\n", "dataclass(config={'strict': True})\n")
                + "x: float\n",
                "True",
                "False",
            ),
            use=_USE,
        )

    def test_classes_defined_later(self):
        """The fingerprint of a model that refers to a class defined after it is
        the same before and after its first use."""
        name = "tatc_own_later"
        for kind in ("class A(BaseModel):", "@dataclass\nclass A:"):
            source = (
                "from __future__ import annotations\n"
                "from typing import Optional\n"
                "from pydantic import BaseModel\n"
                "from pydantic.dataclasses import dataclass\n"
                + kind
                + "\n    b: Optional[B] = None\n"
                "class B(BaseModel):\n    y: float = 1\n"
                "def f(n):\n    return A(b={}).b.y\n"
            )
            prints = []
            # (pydantic finds the classes in the module, by its name)
            for edited in (source, source.replace("y: float = 1", "y: float = 2")):
                with (
                    self.subTest(kind=kind),
                    tempfile.TemporaryDirectory() as directory,
                ):
                    path = Path(directory, f"{name}.py")
                    path.write_text(edited, encoding="utf-8")
                    spec = importlib.util.spec_from_file_location(name, path)
                    module = importlib.util.module_from_spec(spec)
                    with mock.patch.dict(sys.modules, {name: module}):
                        spec.loader.exec_module(module)
                        before = get_fingerprint(module.f)
                        module.f(1)
                        self.assertEqual(before, get_fingerprint(module.f))
                    prints.append(before)
            self.assertEqual(len(set(prints)), 2)

    def test_local_classes_defined_later(self):
        """So is that of a model that a function defines before such a class,
        by which its own functions complete it."""
        kinds = ("class A(BaseModel):", "@pydantic.dataclasses.dataclass\nclass A:")
        uses = (
            # the function itself, and the method of a class described after A
            "def g(n):\n    REBUILD\n    return A(b={}), B\n",
            "class C:\n    def h(self):\n        REBUILD\n        return A(b={}), B\n"
            "def g(n):\n    A\n    return C().h()\n",
        )
        for kind, use in itertools.product(kinds, uses):
            rebuild = (
                "A.model_rebuild()"
                if "BaseModel" in kind
                else "pydantic.dataclasses.rebuild_dataclass(A)"
            )
            body = (
                f"{kind}\n    b: 'B | None' = None\n"
                "class B(BaseModel):\n    y: float = 1\n"
                + use.replace("REBUILD", rebuild)
                + "return g\n"
            )
            source = f"def make():\n{textwrap.indent(body, '    ')}f = make()\n"
            with self.subTest(source=source):
                function = self._define(source)
                before = get_definition(function)
                function(0)
                self.assertEqual(before, get_definition(function))
                (field,) = (
                    described["fields"]["b"]
                    for described in before["classes"].values()
                    if "b" in described.get("fields", {})
                )
                if "BaseModel)" in kind:
                    # (pydantic 2.6 does not keep that such a dataclass is complete)
                    self.assertIn("arguments", field["annotation"])

    def test_values_of_classes(self):
        """The constants of classes change fingerprints, also those that are
        objects, and their mutable containers are noted as unseen."""
        # pylint: disable=protected-access
        use = "    x: Any = None\n    def __init__(self, x):\n        self.x = x\n"
        self._check_edits(
            (
                "import numpy as np\nclass A:\n    w: Any = np.ones(2)\n" + use,
                "(2",
                "(3",
            ),
            (
                "class B:\n    def g(self):\n        return 1\nclass A:\n    b = B()\n"
                + use,
                "return 1",
                "return 2",
            ),
            use=_USE,
        )
        for source, unseen in (
            ("class A:\n    rates: dict = {'a': 1}\n", ["A.rates (a dict)"]),
            ("class A:\n    rates: dict = {}\n", []),
            (
                "class A(BaseModel):\n    rates: ClassVar[dict] = {'a': 1}\n",
                ["A.rates (a dict)"],
            ),
            ("class A(NamedTuple):\n    x: float = 1\n", []),
            ("import abc\nclass A(abc.ABC):\n    __slots__ = ('x',)\n", []),
            ("import enum\nclass A(enum.Enum):\n    X = 1\n", []),
            ("@dataclasses.dataclass\nclass A:\n    x: float = Field(1, gt=0)\n", []),
        ):
            with self.subTest(source=source):
                function = self._define(source + "def f(n):\n    return A\n")
                self.assertEqual(fingerprint._define(f=function)[1], unseen)

    def test_classes_are_described_once(self):
        """Classes that refer to one another by many paths are described once
        each, and those of the same name apart."""
        count = 12
        source = "".join(
            f"class N{i}(BaseModel):\n    kind: str = '{i}'\n    k: int = 7{i}\n"
            "    child: 'Optional[Node]' = None\n"
            for i in range(count)
        )
        names = ", ".join(f"N{i}" for i in range(count))
        source += (
            f"Node = Union[{names}]\n"
            f"for kind in ({names}):\n"
            "    kind.model_rebuild(_types_namespace=globals())\n"
            "def f(n):\n    return N0\n"
        )
        function = self._define(source)
        start = time.perf_counter()
        definition = get_definition(f=function)
        self.assertLess(time.perf_counter() - start, 10)
        self.assertEqual(set(definition["classes"]), {f"N{i}" for i in range(count)})
        edited = get_definition(f=self._define(source.replace("= 711", "= 0")))
        self.assertEqual(
            compare_definitions(definition, edited),
            ["class.N11.fields.k.default: 711 -> 0"],
        )
        same = (
            "def make(k):\n    class B:\n        value = k\n    return B\n"
            "class A:\n    one = make(1)\n    other = make(2)\n"
            "    x: Any = None\n    def __init__(self, x):\n        self.x = x\n"
        )
        self._check_edits(
            (same, "make(1)", "make(3)"), (same, "make(2)", "make(3)"), use=_USE
        )

    def test_order_of_classes(self):
        """The order of the fields of classes, and of the validators of those
        that are not pydantic's, change fingerprints."""
        fields = "    y: float = 1\n", "    x: float = 1\n"
        validators = [
            f"    @field_validator('y')\n    @classmethod\n    def {name}(cls, v):\n"
            f"        return {value}\n"
            for name, value in (("g", "v + 1"), ("h", "v * 2"))
        ]
        self._check_edits(
            *(
                (kind + "".join(fields), "".join(fields), "".join(fields[::-1]))
                for kind in (
                    "class A(BaseModel):\n",
                    "@pydantic.dataclasses.dataclass(repr=False, eq=False)\nclass A:\n",
                )
            ),
            (
                "@dataclasses.dataclass\nclass B:\n    y: float\n"
                + "".join(validators)
                + "class A(BaseModel):\n    x: B\n",
                "".join(validators),
                "".join(validators[::-1]),
            ),
            use=_USE,
        )

    def test_annotations_of_classes(self):
        """The annotations of classes that pydantic may validate change
        fingerprints, also of those that are not the types of fields, as do the
        defaults of type variables and the keys of typed dictionaries."""
        for kind in (
            "class B(TypedDict):\n",
            "class B(NamedTuple):\n",
            "@dataclasses.dataclass\nclass B:\n",
        ):
            source = (
                kind + "    y: Annotated[float, Field(gt=0)]\n"
                "def A(x):\n    return TypeAdapter(B).validate_python({'y': x})\n"
            )
            self._check_edits(
                (source, "gt=0", "gt=1"), (source, "float", "int"), use=_USE
            )
        variable = (
            "T = TypeVar('T', default=float)\n"
            "class A(BaseModel, Generic[T]):\n    x: T\n"
        )
        closed = (
            "class B(TypedDict, closed=True):\n    y: float\n"
            "class A(BaseModel):\n    x: B\n"
        )
        self._check_edits(
            (variable, "=float", "=int"),
            *(
                (
                    variable.replace("float", default),
                    f"= TypeVar('T', default={default})",
                    "= PlainTypeVar('T')",
                )
                for default in ("float", "None")
            ),
            (closed, "=True", "=False"),
            (closed.replace("closed=True", "extra_items=int"), "=int", "=str"),
            use=_USE,
        )

    def test_names_of_members(self):
        """Constants of the names that pydantic and Python keep of their classes
        change fingerprints, if they are of other classes."""
        for name in ("model_config", "model_fields", "_field_defaults", "_abc_impl"):
            source = (
                f"class A:\n    {name} = (1, 2)\n"
                f"    def __init__(self, x):\n        self.x = self.{name}\n"
            )
            self._check_edits((source, "(1, 2)", "(3, 2)"), use=_USE)

    def test_named_tuples_of_constraints(self):
        """The code of a constraint that is a named tuple of the study's own
        changes fingerprints."""
        source = (
            # (Python 3.10 keeps annotations by the equality of their parts)
            "class C(NamedTuple):\n    a: int\n    __eq__ = object.__eq__\n"
            "    __hash__ = object.__hash__\n"
            "    def __get_pydantic_core_schema__(self, source, handler):\n"
            "        return handler(source)\n    def g(self, v):\n        return v + 1\n"
            "class A(BaseModel):\n    x: Annotated[float, C(1)]\n"
        )
        self._check_edits(
            (source, "v + 1", "v + 2"), (source, "C(1)", "C(2)"), use=_USE
        )

    def test_objects_of_fields_are_unseen(self):
        """The state of objects of installed classes within fields is noted as
        unseen."""
        # pylint: disable=protected-access
        function = self._define(
            "import numpy as np\n"
            "class A(BaseModel):\n"
            "    x: Any = Field(default_factory=np.vectorize(lambda: 1))\n" + _USE
        )
        self.assertEqual(fingerprint._define(f=function)[1], ["numpy.vectorize"])

    def test_objects_of_classes(self):
        """Objects that are attributes of classes give the same fingerprints
        after they compute cached properties, which are noted as unseen, and if
        they are models that were made without some of their fields."""
        # pylint: disable=protected-access
        cached = (
            "import functools\nclass B:\n    @functools.cached_property\n"
            "    def t(self):\n        return (1,)\n"
            "class A:\n    b = B()\ndef f(n):\n    return A.b.t\n"
        )
        function = self._define(cached)
        before = get_fingerprint(function)
        function(1)
        after, unseen = fingerprint._define(function)
        self.assertEqual(before, fingerprint._fingerprint_of(after))
        # (which may also have been given another value)
        self.assertEqual(unseen, ["B.t (a cached property)"])
        self.assertNotEqual(
            before, get_fingerprint(self._define(cached.replace("(1,)", "(2,)")))
        )
        partial_model = (
            "class B(BaseModel):\n    o: Any\n    k: float\n    j: float\n"
            "class A:\n    b = B.model_construct(o=object(), j=1)\n"
            "    def __init__(self, x):\n        self.x = self.b.j\n"
        )
        self._check_edits((partial_model, "j=1", "j=2"), use=_USE)

    def test_classes_of_the_same_name(self):
        """Classes of the same name are told apart by what they refer to, in
        whatever order they are met."""
        source = (
            "def make(k):\n    class C:\n        value = k\n"
            "    class B:\n        c = C\n    return B\n"
            "class A:\n    one, other = make(1), make(2)\n"
            "    def __init__(self, x):\n        self.x = x\n"
        )
        definition = get_definition(f=self._define(source + _USE))
        self.assertEqual(
            set(definition["classes"]),
            {"A", *(f"make.<locals>.{n}" for n in ("B", "B (2)", "C", "C (2)"))},
        )
        swapped = source.replace("make(1), make(2)", "make(2), make(1)")
        self.assertEqual(
            definition["classes"].keys(),
            get_definition(f=self._define(swapped + _USE))["classes"].keys(),
        )
        self._check_edits(
            (source, "make(1), make(2)", "make(2), make(1)"),
            (source, "make(2)", "make(3)"),
            use=_USE,
        )
        # (the same class made twice is one)
        same = get_definition(
            f=self._define(source.replace("make(2)", "make(1)") + _USE)
        )
        self.assertEqual(len(same["classes"]), 3)

    def test_type_variables(self):
        """The type variables of the fields of generic classes, and their order,
        change fingerprints, as do those of type aliases."""
        variables = "T = PlainTypeVar('T')\nV = PlainTypeVar('V')\n"
        generic = "class B(BaseModel, Generic[T, V]):\n    a: T\n    b: V\n"
        use = "def A(x):\n    return B[int, float](a=x, b=x)\n"
        alias = (
            "P = TypeAliasType('P', dict[T, V], type_params=(T, V))\n"
            "class A(BaseModel):\n    x: P[int, str]\n"
        )
        self._check_edits(
            (variables + generic + use, "a: T\n    b: V", "a: V\n    b: T"),
            (variables + generic + use, "[T, V]", "[V, T]"),
            (variables + alias, "=(T, V)", "=(V, T)"),
            use=_USE,
        )

    def test_types_with_arguments(self):
        """Types with arguments that functions refer to change fingerprints, also
        those of the study's own classes."""
        own = "class Series(list):\n    k = 1\nB = Series[float]\n"
        use = "def A(x):\n    return TypeAdapter(B)\n"
        self._check_edits(
            (own + use, "[float]", "[int]"),
            (own + use, "k = 1", "k = 2"),
            ("B = list[Annotated[float, Field(gt=0)]]\n" + use, "gt=0", "gt=1"),
            ("B = TypeAliasType('B', list[float])\n" + use, "float", "int"),
            use=_USE,
        )

    def test_extra_fields_and_metadata(self):
        """The type of the fields that a model does not declare, and the metadata
        of the fields of dataclasses, change fingerprints."""
        self._check_edits(
            (
                "class A(BaseModel):\n    model_config = ConfigDict(extra='allow')\n"
                "    __pydantic_extra__: Dict[str, int]\n",
                "int",
                "float",
            ),
            (
                "@dataclasses.dataclass\nclass B:\n    y: float = dataclasses.field("
                "default=1, metadata={'alias': 'p'})\n"
                "class A(BaseModel):\n    x: B\n",
                "'p'",
                "'q'",
            ),
            use=_USE,
        )

    def test_values_by_text(self):
        """Paths, decimals, URLs, and other values that their text gives change
        fingerprints, and are not noted as unseen."""
        # pylint: disable=protected-access
        for value, other in (
            ("decimal.Decimal('1')", "decimal.Decimal('2')"),
            ("pathlib.Path('a')", "pathlib.Path('b')"),
            ("AnyUrl('http://a.b')", "AnyUrl('http://a.c')"),
            ("uuid.UUID(int=1)", "uuid.UUID(int=2)"),
            (f"re.compile('{'a' * 300}b')", f"re.compile('{'a' * 300}c')"),
        ):
            field = f"class A(BaseModel):\n    x: Any = {value}\n"
            constant = (
                f"class A:\n    y = {value}\n"
                "    def __init__(self, x):\n        self.x = self.y\n"
            )
            self._check_edits((field, value, other), (constant, value, other), use=_USE)
            function = self._define(field + _USE)
            self.assertEqual(fingerprint._define(f=function)[1], [])

    def test_modules_of_fields(self):
        """The modules of TAT-C that define the types of fields are noted."""
        function = self._define(
            "class A(BaseModel):\n    i: Optional[Instrument] = None\n"
            "def f(n):\n    return A().i\n"
        )
        modules = get_definition(f=function)["modules"]
        self.assertIn("tatc.schemas.instrument.simple", modules)

    def test_models_without_json(self):
        """A default that is a model of which there is no JSON is described by
        its fields."""
        source = (
            "class B(BaseModel):\n    o: Any = 1\n    k: float = 1\n"
            "class A(BaseModel):\n    x: float = 1\n    b: B = B(o=object(), k=3)\n"
        )
        self._check_edits(
            (source, "k=3", "k=4"),
            (source.replace("object()", "lambda v: v + 1"), "v + 1", "v + 2"),
            use=_USE,
        )

    def test_models_are_seen(self):
        """The fields of models do not warn of a state that is not described."""
        # pylint: disable=protected-access
        function = self._define(
            "class A(SpacecraftSizing):\n    x: float = Field(1.0, gt=0)\n"
            "def f(n):\n    return A().x\n"
        )
        self.assertEqual(fingerprint._define(f=function)[1], [])
        # the lists that are fields of a model are described, not state
        function = self._define(
            "class A(BaseModel):\n    x: list = [1]\n    _y: list = PrivateAttr([])\n"
            "M = A()\ndef f(n):\n    return M.x\n"
        )
        self.assertEqual(fingerprint._define(f=function)[1], [])
        function.__globals__["M"]._y.append(1)
        self.assertEqual(fingerprint._define(f=function)[1], ["A._y (a list)"])


class _Described:
    """An object that describes itself by what changes results."""

    def __init__(self, value, calls=0):
        self.value, self.calls = value, calls

    def __fingerprint__(self):
        return {"value": self.value}


class TestSelfDescribed(unittest.TestCase):
    """
    Unit tests for objects that describe themselves (by `__fingerprint__`),
    such as designs and caches of satellites.
    """

    def test_hook(self):
        """An object is described by what its `__fingerprint__` gives, not by
        its other attributes."""
        self.assertEqual(
            get_fingerprint(_Described(1)), get_fingerprint(_Described(1, calls=5))
        )
        self.assertNotEqual(
            get_fingerprint(_Described(1)), get_fingerprint(_Described(2))
        )
        # the class is not described by the hook (it is not an object of it)
        self.assertNotIn("fingerprint", get_definition(_Described)["values"]["0"])

    def test_satellite_cache(self):
        """A study whose function refers to a cache of satellites changes its
        fingerprint with the cache's function, not with its use."""
        global SATELLITES  # pylint: disable=global-statement
        space = DesignSpace(n=Integer(1, 2))

        def fingerprint_of():
            return Study(space, lambda d: [], _uses_satellites).fingerprint

        before = fingerprint_of()
        SATELLITES([])
        SATELLITES.hits += 3
        self.assertEqual(fingerprint_of(), before)
        try:
            SATELLITES = _offset_cache(1.0)
            self.assertNotEqual(fingerprint_of(), before)
        finally:
            SATELLITES = _offset_cache(0.0)
        self.assertEqual(fingerprint_of(), before)

    def test_design(self):
        """A design is described by its design space, decisions, replicate,
        and scenario."""
        global BASE  # pylint: disable=global-statement
        space = DesignSpace(n=Integer(1, 2), u=Uncertain.uniform(0, 1))
        before = get_fingerprint(_uses_base)
        try:
            BASE = BASE.space.design({"n": 2})
            self.assertNotEqual(get_fingerprint(_uses_base), before)
        finally:
            BASE = BASE.space.design({"n": 1})
        self.assertEqual(get_fingerprint(_uses_base), before)
        design = space.design({"n": 1})
        prints = {
            get_fingerprint(design),
            get_fingerprint(space.design({"n": 2})),
            get_fingerprint(design.realize(0)),
            get_fingerprint(design.realize(1)),
            get_fingerprint(design.realize(0, overrides={"u": 0.5}, scenario="half")),
            get_fingerprint(DesignSpace(n=Integer(1, 3)).design({"n": 1})),
        }
        self.assertEqual(len(prints), 6)
        self.assertEqual(
            get_fingerprint(design), get_fingerprint(space.design({"n": 1}))
        )

    def test_describe(self):
        """A value is described as a definition describes it."""
        values = {"limit": 2.0, "names": ("a", "b")}
        self.assertEqual(describe(values), get_definition(v=values)["values"]["v"])
        self.assertEqual(describe(values), {"limit": "2.0", "names": ["a", "b"]})


class TestStale(unittest.TestCase):
    """
    Unit tests for the results of the same study with other code.
    """

    def setUp(self):
        self.older = {"values": {"f": {"code": "aa", "constants": [1], "names": []}}}
        self.newer = {"values": {"f": {"code": "bb", "constants": [1], "names": []}}}
        self.other = {"values": {"f": {"code": "bb", "constants": [2], "names": []}}}

    def test_stale(self):
        """Definitions of the same values but other code are stale, in order,
        with their numbers of results."""
        others = {"b": self.older, "c": self.other, "d": None, "a": self.older}
        counts = {"a": 0, "b": 3, "c": 5, "d": 1}
        # pylint: disable-next=protected-access
        found = fingerprint._find_stale(self.newer, others, counts.__getitem__)
        self.assertEqual(list(found.items()), [("b", 3), ("a", 0)])

    def test_warn_stale(self):
        """A warning names the stale results and the differences of the latest
        of them, once if asked."""
        definitions = {"b": self.older}
        with self.assertWarnsRegex(
            UserWarning, r"^7 things with other code.*\(remove them\).*f\.code"
        ):
            warned = warn_stale(
                {"a": 0, "b": 7},
                self.newer,
                definitions.get,
                lambda count: f"{count} things",
                "remove them",
            )
        self.assertTrue(warned)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.assertFalse(
                warn_stale({"a": 0}, self.newer, definitions.get, str, "remove them")
            )
            self.assertFalse(
                warn_stale(
                    {"b": 7},
                    self.newer,
                    definitions.get,
                    str,
                    "remove them",
                    once=lambda: False,
                )
            )

    def test_differences(self):
        """Differences name what was added and removed from values and modules."""
        before = {"values": {"f": {"a": 1, "b": 2}}, "modules": {"m": "1", "n": "1"}}
        after = {"values": {"f": {"b": 2, "c": 3}}, "modules": {"n": "2", "o": "1"}}
        self.assertEqual(
            compare_definitions(before, after),
            [
                "f.a (removed)",
                "f.c (added)",
                "module m (removed)",
                "module n",
                "module o (added)",
            ],
        )
        self.assertEqual(compare_definitions(before, before), [])


class _Slots:
    """An object with slots, rather than a dictionary of attributes."""

    __slots__ = ("value", "other")

    def __init__(self, value):
        self.value = value


class TestContents(unittest.TestCase):
    """
    Unit tests for the fingerprints of the contents of values.
    """

    def _assert_distinct(self, *values):
        prints = [get_fingerprint(value) for value in values]
        self.assertEqual(len(set(prints)), len(prints))

    def test_long_containers(self):
        """Long containers are told apart by any of their items."""
        for kind in (list, tuple, set):
            self._assert_distinct(kind(range(1500)), kind(range(1, 1501)))
        self._assert_distinct(
            {str(i): i for i in range(1500)}, {str(i): i % 1499 for i in range(1500)}
        )
        self._assert_distinct(
            {i: i for i in range(1500)}, {i: i % 1499 for i in range(1500)}
        )
        self.assertLess(len(str(describe(list(range(5000))))), 200)

    def test_arrays_of_objects(self):
        """Arrays of objects are told apart by their items."""
        self._assert_distinct(
            np.array(["a", "b"], dtype=object), np.array(["a", "c"], dtype=object)
        )

    def test_numpy_scalars(self):
        """Numpy's scalars are described as Python's, where there are such."""
        self.assertEqual(describe(np.float64(1.5)), describe(1.5))
        self.assertEqual(describe(np.int64(2)), describe(2))
        self._assert_distinct(np.longdouble(1.5), np.longdouble(2.5))
        self._assert_distinct(
            np.datetime64("2026-01-01", "ns"), np.datetime64("2026-01-02", "ns")
        )

    def test_geometries(self):
        """Data frames of geometries are told apart by their geometries and
        coordinate reference system."""
        near = gpd.GeoDataFrame(geometry=[Point(0, 0), None], crs="EPSG:4326")
        far = gpd.GeoDataFrame(geometry=[Point(1, 0), None], crs="EPSG:4326")
        other = near.set_crs("EPSG:3857", allow_override=True)
        self._assert_distinct(near, far, other)
        self._assert_distinct(*(pd.DataFrame(frame) for frame in (near, far, other)))

    def test_unhashable_columns(self):
        """Columns of unhashable objects are told apart by their items."""
        self._assert_distinct(
            pd.DataFrame({"a": [[1], [2]]}), pd.DataFrame({"a": [[1], [3]]})
        )

    def test_references_to_itself(self):
        """An object that refers to itself has a fingerprint, by its contents."""

        def make(value):
            item = _Slots(value)
            item.other = item
            return item

        self.assertEqual(get_fingerprint(make(1)), get_fingerprint(make(1)))
        self._assert_distinct(make(1), make(2))


class TestImportsWithinFunctions(unittest.TestCase):
    """
    Unit tests for the fingerprints of functions that import what they use.
    """

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "imported_helpers.py"
        sys.path.insert(0, folder.name)
        self.addCleanup(sys.path.remove, folder.name)
        self.addCleanup(sys.modules.pop, "imported_helpers", None)

    def _fingerprint(self, function, scale):
        self.path.write_text(
            f"SCALE = {scale}\n\ndef score(n):\n    return SCALE * n\n",
            encoding="utf-8",
        )
        sys.modules.pop("imported_helpers", None)
        sources._hash_file.cache_clear()  # pylint: disable=protected-access
        importlib.invalidate_caches()
        with mock.patch.object(sys, "dont_write_bytecode", True):
            first = get_fingerprint(function)
            self.assertEqual(get_fingerprint(function), first)  # once loaded
        return first

    def test_line_endings(self):
        """Files are hashed alike with the line endings of any computer."""
        hashes = []
        for text in (b"a = 1\nb = 2\n", b"a = 1\r\nb = 2\r\n", b"a = 1\nb = 3\n"):
            self.path.write_bytes(text)
            sources._hash_file.cache_clear()  # pylint: disable=protected-access
            hashes.append(sources._hash(self.path))  # pylint: disable=protected-access
        self.assertEqual(hashes[0], hashes[1])
        self.assertNotEqual(hashes[0], hashes[2])

    def test_own_modules(self):
        """Functions are told apart by what they import from modules of the
        study's own."""

        # pylint: disable=import-outside-toplevel,import-error
        def named(n):
            from imported_helpers import score

            return score(n)

        def whole(n):
            import imported_helpers as helpers

            return helpers.score(n)

        for function in (named, whole):
            self.assertNotEqual(
                self._fingerprint(function, 1), self._fingerprint(function, 25)
            )

    def test_modules_of_tatc(self):
        """Functions depend on the modules of TAT-C that they import, but not
        on others."""

        # pylint: disable=import-outside-toplevel
        def evaluate(satellites):
            from tatc.analysis import collect_observations

            return collect_observations(satellites)

        def whole(n):
            import math
            import a_module_not_installed

            return math.sqrt(a_module_not_installed.score(n))

        modules = get_definition(evaluate)["modules"]
        self.assertIn("tatc.analysis.point_sampling", modules)
        self.assertEqual(modules, get_definition(collect_observations)["modules"])
        self.assertFalse(get_definition(whole)["modules"])
