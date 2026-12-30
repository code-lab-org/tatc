"""
Unit tests for fingerprints of the definitions of trade studies (see also
`test_fingerprint_edits`, the table of edits that change them).

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import ast
import functools
import importlib
import importlib.util
import json
import os
import pickle
import subprocess
import sys
import tempfile
import threading
import time
import unittest
import warnings
from datetime import datetime, timedelta, timezone
from pathlib import Path
from unittest import mock

import geopandas as gpd
import numpy as np
import pandas as pd
from pydantic import TypeAdapter
from shapely.geometry import Point, box

from tatc.analysis import collect_observations
from tatc.schemas import Instrument
from tatc.tradespace import (
    DesignSpace,
    Integer,
    Real,
    SatelliteCache,
    Study,
    Uncertain,
)
from tatc.tradespace.fingerprint import (
    Definition,
    _modules,
    compare_definitions,
    describe,
    get_definition,
    get_fingerprint,
)
from tatc.tradespace.fingerprint._definition import find_stale, warn_others
from tatc.utils.atmosphere import SolarActivityHistory

from .test_fingerprint_edits import define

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
import json
from tests.tradespace.test_fingerprint_edits import get_prints
print(json.dumps({"study": study.fingerprint, **get_prints()}))
"""


class TestFingerprint(unittest.TestCase):
    """
    Unit tests for the definitions and fingerprints of studies.
    """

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
        """The source of the modules values depend on changes the fingerprint,
        but not that of the modules that describe them."""
        # pylint: disable=protected-access
        original = _modules._hash_content

        def fingerprint_with(name):
            def edited(path, *args):
                return "edited" if path.name == name else original(path, *args)

            with mock.patch.object(_modules, "_hash_content", edited):
                return get_fingerprint(_observe), get_fingerprint(Definition)

        before = get_fingerprint(_observe), get_fingerprint(Definition)
        self.assertNotEqual(before[0], fingerprint_with("point_sampling.py")[0])
        for name in ("pareto.py", "_values.py", "sources.py"):
            self.assertEqual(before, fingerprint_with(name))

    def test_imports_resolve(self):
        """Every import of a module of TAT-C resolves to modules of TAT-C."""
        # pylint: disable=protected-access
        files = _modules.get_module_files()
        self.assertIn("tatc.tradespace.fingerprint", files)
        for module in files:
            for _, other in _modules._imports(module):
                self.assertIn(other, files, f"{other} (imported by {module})")
        modules, resources = _modules.get_dependencies(files)
        self.assertEqual(set(modules), set(files))
        self.assertTrue(resources)
        # a constant of a package depends on its source only
        self.assertEqual(
            _modules._resolve_import("tatc", "__version__"), {("file", "tatc")}
        )

    def test_static_imports(self):
        """Modules of TAT-C import modules by statements only (not by name)."""
        # pylint: disable=protected-access
        for module, path in _modules.get_module_files().items():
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
                cwd=Path(__file__).parents[2],
            )
            for seed in ("1", "2", "3")
        ]
        prints = []
        for session in sessions:
            output, errors = session.communicate()
            self.assertEqual(session.returncode, 0, errors)
            prints.append(json.loads(output))
        self.assertEqual(prints[0], prints[1])
        self.assertEqual(prints[0], prints[2])


class TestValues(unittest.TestCase):
    """
    Unit tests for the descriptions of values.
    """

    def _assert_distinct(self, *values):
        prints = [get_fingerprint(value) for value in values]
        self.assertEqual(len(set(prints)), len(prints))

    def test_values(self):
        """Values are described by their content, alike wherever they are."""
        for value, other in (
            (START, START + timedelta(seconds=1)),
            (np.arange(3), np.arange(3) + 1),
            (box(0, 0, 1, 1), box(0, 0, 2, 2)),
            (pd.Series([1.0], name="a"), pd.Series([1.0], name="b")),
            (_space(), _space(high=5)),
            (_space(), _space(fixed=2.0)),
            (_space(), _space(spread=2.0)),
        ):
            self._assert_distinct(value, other, [value])
            found = get_definition(f=lambda d, value=value: value)["values"]["f"]
            if not isinstance(value, DesignSpace):  # (which has a function)
                self.assertEqual(found["defaults"], [describe(value)])
        self.assertEqual(
            describe({"limit": 2.0, "names": ("a", "b")}),
            {"limit": "2.0", "names": ["a", "b"]},
        )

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

    def test_references(self):
        """Objects that refer to themselves, or to one another by many paths, are
        described once each."""
        source = (
            "class A:\n    pass\nM = A()\nM.k, M.own = 1, M\ndef f(n):\n    return M\n"
        )
        described = get_definition(f=define(source))["values"]["f"]["globals"]["M"]
        self.assertEqual(described["own"], {"same as": "f.globals.M"})
        source = (
            "class A(BaseModel):\n    x: list = []\n    y: int = 1\n"
            "M = [A(y=i) for i in range(20)]\nfor a in M:\n    a.x = M\n"
            "def f(n):\n    return M\n"
        )
        before, after = (
            get_definition(f=define(text))
            for text in (source, source + "M[19].y = 50\n")
        )
        (change,) = compare_definitions(before, after)
        self.assertRegex(change, r"\.y: 19 -> 50$")

    def test_copies(self):
        """Values are described alike whether they refer to one object or to
        equal copies of it, such as those sent to a parallel worker."""
        source = (
            "class A:\n    def __init__(self, k, other=None):\n"
            "        self.k, self.other = k, other\n"
            "def make(k):\n    a = A(k)\n    a.other = [A({k}, a), {(k,): a}]\n"
            "    return a\ndef g(k):\n    return lambda d: k\n"
            "P = pathlib.Path('a')\nM = SHARED\ndef f(n):\n    return M, P\n"
        )
        path = "pathlib.Path('{}')"
        for shared, copies, edited in (
            (
                f"(lambda p: [p, p])({path.format('b')})",
                f"[{path.format('b')}, {path.format('b')}]",
                f"[{path.format('b')}, {path.format('c')}]",
            ),
            ("[P]", f"[{path.format('a')}]", f"[{path.format('b')}]"),
            ("(lambda a: [a, a])(make(1))", "[make(1), make(1)]", "[make(1), make(2)]"),
            ("(lambda a: [a, a])(g(1))", "[g(1), g(1)]", "[g(1), g(2)]"),
            (
                "(lambda a: {1: a, 2: a})(A({3}))",
                "{1: A({3}), 2: A({3})}",
                "{1: A({3}), 2: A({4})}",
            ),
        ):
            with self.subTest(shared=shared):
                one, same, other = (
                    get_definition(f=define(source.replace("SHARED", text)))
                    for text in (shared, copies, edited)
                )
                self.assertEqual(one, same)
                self.assertNotEqual(one, other)
        space = DesignSpace(a=Integer(1, 2), path=Path("a"), same=Path("a"))
        self.assertEqual(
            get_definition(space), get_definition(pickle.loads(pickle.dumps(space)))
        )

    def test_unseen(self):
        """What cannot be described, or is too large or nested too deep, is
        described by its type, and noted."""
        deep = []
        for _ in range(100):
            deep = [deep]
        lock = threading.Lock()
        # (an object of an installed class that leads to many others)
        large = threading.Thread(args=[Point(i, 0) for i in range(3)])
        large.many = [[i] for i in range(10_001)]
        definition = Definition({"a": {"lock": lock}, "b": deep, "c": large, "d": 1})
        self.assertEqual(definition.data["values"]["a"]["lock"], describe(lock))
        paths = [name.partition(" ")[0] for name in definition.unseen]
        self.assertEqual(paths[0], "a.lock")
        self.assertRegex(paths[1], r"^b(\[0\])+$")
        self.assertEqual(paths[2:], ["c"])
        # (and nothing that is only within it)
        self.assertNotIn("same as", str(definition.data["values"]))

    def test_errors(self):
        """What raises an error as it is described is described by its type, and
        noted, and nothing else is left out."""

        class _Failing:
            def __fingerprint__(self):
                raise RuntimeError("fails")

        definition = Definition({"a": [_Failing(), 1], "b": _Failing(), "c": 2})
        self.assertEqual(definition.data["values"]["a"][1], 1)
        self.assertEqual(definition.data["values"]["c"], 2)
        paths = [name.partition(" ")[0] for name in definition.unseen]
        self.assertEqual(paths, ["a[0]", "b"])

    def test_large_default(self):
        """An installed function whose default leads to too many others is
        described without it, and as before."""

        def function(x=None):
            return x

        large = threading.Event()
        large.many = [[i] for i in range(10_001)]
        function.__defaults__, function.__module__ = (large,), "logging"
        definition = Definition({"f": lambda: function, "g": lambda: function})
        self.assertEqual(len(definition.unseen), 1)

    def test_many_items_of_a_set(self):
        """The class of the items of a set is described for the first of them
        only, whether or not it refers to itself."""
        source = "@dataclasses.dataclass(frozen=True)\nclass A:\n    x: int\n"
        for method in ("", "    def g(self):\n        return A(self.x)\n"):
            use = "M = {A(i) for i in range(200)}\ndef f(n):\n    return M\n"
            function = define(source + method + use)
            name = "tatc.tradespace.fingerprint._code.TypeAdapter"
            with mock.patch(name, side_effect=TypeAdapter) as adapter:
                get_definition(f=function)
            self.assertEqual(adapter.call_count, 1)

    def test_datasets(self):
        """A dataset is described by its content, whatever its names."""
        if importlib.util.find_spec("xarray") is None:
            self.skipTest("needs xarray")
        xarray = importlib.import_module("xarray")
        for options in ({"coords": {"variable": [1]}}, {"attrs": {"variable": 1}}):
            data = [
                xarray.Dataset({"a": ("x", [1.0, value])}, **options)
                for value in (2.0, 3.0)
            ]
            self._assert_distinct(*data)
            self.assertEqual(Definition({"data": data}).unseen, ())

    def test_nested_columns(self):
        """A column of lists of Arrow is described by its values."""
        if importlib.util.find_spec("pyarrow") is None:
            self.skipTest("needs pyarrow")
        pyarrow = importlib.import_module("pyarrow")
        kind = pd.ArrowDtype(pyarrow.list_(pyarrow.int64()))
        self._assert_distinct(
            *(pd.DataFrame({"a": pd.Series([[1], [v]], dtype=kind)}) for v in (2, 3))
        )

    def test_self_described(self):
        """An object is described by what its method `__fingerprint__` gives, not
        by its attributes, also a member of an enumeration, but not a class."""
        for source in (
            "class A:\n    HOOK\nM = A()\nM.k = 1\n",
            "class A(str, enum.Enum):\n    X = '1'\n    HOOK\nM = A.X\n",
        ):
            source = source.replace(
                "HOOK", "def __fingerprint__(self):\n        return {'v': VALUE}"
            )
            function = define(source + "VALUE = 1\ndef f(n):\n    return M\n")
            before = get_definition(f=function)
            function.__globals__["M"].k = 2
            self.assertEqual(before, get_definition(f=function))
            function.__globals__["VALUE"] = 2
            self.assertEqual(
                compare_definitions(before, get_definition(f=function)),
                ["f.globals.M.fingerprint.v: 1 -> 2"],
            )
            described = describe(function.__globals__["A"])
            self.assertNotIn("fingerprint", described)

    def test_satellite_cache(self):
        """A cache of satellites is described by its function, not by its use."""

        def make(offset):
            return SatelliteCache(lambda satellite: offset)

        cache = make(0.0)
        before = get_fingerprint(cache)
        cache.hits += 3
        self.assertEqual(before, get_fingerprint(cache))
        self.assertNotEqual(before, get_fingerprint(make(1.0)))

    def test_designs(self):
        """A design is described by its design space, decisions, replicate,
        and scenario."""
        space = DesignSpace(n=Integer(1, 2), u=Uncertain.uniform(0, 1))
        design = space.design({"n": 1})
        self._assert_distinct(
            design,
            space.design({"n": 2}),
            design.realize(0),
            design.realize(1),
            design.realize(0, overrides={"u": 0.5}, scenario="half"),
            DesignSpace(n=Integer(1, 3)).design({"n": 1}),
        )
        self.assertEqual(
            get_fingerprint(design), get_fingerprint(space.design({"n": 1}))
        )

    def test_models_of_tatc(self):
        """What a model of TAT-C keeps once it computes it is left out, but not
        the attitude that an instrument is given."""
        history = SolarActivityHistory.model_construct()
        before = describe(history)
        history._hash = (1,)  # pylint: disable=protected-access
        self.assertEqual(before, describe(history))
        instrument = Instrument(name="a")
        self.assertIsNone(describe(instrument)["_attitude"])


class TestFunctionsAndClasses(unittest.TestCase):
    """
    Unit tests for the descriptions of the functions and classes of a study.
    """

    @staticmethod
    def _function(source, **names):
        """Gets a function `f` of source code (without a module), with globals."""
        exec(source, names)  # pylint: disable=exec-used
        return names["f"]

    def test_own_modules(self):
        """Functions of modules that are not installed are described by code (and
        alike in any of them), and those of installed modules by name."""
        source = "def f(x):\n    return isna(x) + 1\n"
        definitions = [
            get_definition(f=self._function(source, isna=pd.isna, **names))
            for names in ({}, {"__name__": "__main__"}, {"__name__": "not_loaded"})
        ]
        self.assertEqual(definitions[0], definitions[1])
        self.assertEqual(definitions[0], definitions[2])
        self.assertIn("f", definitions[0]["code"])
        described = definitions[0]["values"]["f"]
        self.assertEqual(set(described["globals"]["isna"]), {"name"})
        self.assertEqual(described["literals"], ["1"])
        # (within an object of an installed class too)
        inner = functools.partial(pd.isna, functools.partial(max, key=define))
        self.assertTrue(Definition({"inner": inner}).data["code"])

    def test_installed_functions(self):
        """Functions that those of TAT-C or installed modules make are described
        by their defaults, also of keywords."""

        def make(k, j):
            def function(d, i=j, *, s=k):
                return d, i, s

            function.__module__ = "tatc.analysis"
            return function

        prints = {get_fingerprint(make(*v)) for v in ((1, 1), (1, 2), (2, 1), (1, 1))}
        self.assertEqual(len(prints), 3)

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
                calling = self._function(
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

    def test_cached_properties(self):
        """Cached properties do not change fingerprints once they are computed,
        and are noted, as they may also be given a value."""
        cached = "    @functools.cached_property\n    def g(self):\n        return 2\n"
        for source in (
            "class A:\n" + cached + "M = A()\n",
            "class A(BaseModel):\n    x: int = 1\n" + cached + "M = A()\n",
            "@dataclasses.dataclass\nclass A:\n    x: int = 1\n" + cached + "M = A()\n",
            "class A(enum.Enum):\n    X = 1\n" + cached + "M = A.X\n",
        ):
            with self.subTest(source=source):
                function = define(source + "def f(n):\n    return M.g\n")
                before = Definition({"f": function})
                function(1)
                after = Definition({"f": function})
                self.assertEqual(before.data, after.data)
                self.assertEqual(before.unseen, ())
                self.assertRegex(" ".join(after.unseen), r"\.g \(a cached property\)")

    def test_order_of_dictionaries(self):
        """The order of dictionaries does not change fingerprints, but which
        value has which key does."""
        source = "class P(BaseModel):\n    y: int = 0\n    __hash__ = object.__hash__\n"
        for first, second in (("'p'", "'q'"), ("1", "2"), ("('p', 1)", "('p', 2)")):
            prints = [
                get_fingerprint(
                    define(source + f"M = {{{items}}}\ndef f(n):\n    return M\n")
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
                define(
                    source + f"M = {{P(): P(y={y}), P(): P(y={3 - y})}}\n"
                    "def f(n):\n    return M\n"
                )
            )
            for y in (1, 2)
        }
        self.assertEqual(len(prints), 1)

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
        for kind, rebuild in (
            ("class A(BaseModel):", "A.model_rebuild()"),
            (
                "@pydantic.dataclasses.dataclass\n    class A:",
                "pydantic.dataclasses.rebuild_dataclass(A)",
            ),
        ):
            for use in (
                # the function itself, and the method of a class described after A
                f"    def g(n):\n        {rebuild}\n        return A(b={{}}), B\n",
                "    class C:\n        def h(self):\n"
                f"            {rebuild}\n            return A(b={{}}), B\n"
                "    def g(n):\n        A\n        return C().h()\n",
            ):
                source = (
                    f"def make():\n    {kind}\n        b: 'B | None' = None\n"
                    "    class B(BaseModel):\n        y: float = 1\n"
                    + use
                    + "    return g\nf = make()\n"
                )
                with self.subTest(source=source):
                    function = define(source)
                    before = get_definition(function)
                    function(0)
                    self.assertEqual(before, get_definition(function))

    def test_linked_classes(self):
        """Classes that refer to one another by many paths are described once
        each."""
        count = 12
        source = "".join(
            f"class N{i}(BaseModel):\n    kind: str = '{i}'\n    k: int = 7{i}\n"
            "    child: 'Optional[Node]' = None\n"
            for i in range(count)
        )
        names = ", ".join(f"N{i}" for i in range(count))
        source += (
            f"Node = Union[{names}]\nfor kind in ({names}):\n"
            "    kind.model_rebuild(_types_namespace=globals())\n"
            "def f(n):\n    return N0\n"
        )
        start = time.perf_counter()
        definition = get_definition(f=define(source))
        self.assertLess(time.perf_counter() - start, 10)
        edited = get_definition(f=define(source.replace("= 711", "= 0")))
        changes = compare_definitions(definition, edited)
        self.assertTrue(changes[0].endswith("711 -> 0"), changes)

    def test_modules_of_fields(self):
        """The modules of TAT-C that define the types of fields are noted."""
        function = define(
            "class A(BaseModel):\n    i: Optional[Instrument] = None\n"
            "def f(n):\n    return A().i\n"
        )
        modules = get_definition(f=function)["modules"]
        self.assertIn("tatc.schemas.instrument.simple", modules)


class TestStale(unittest.TestCase):
    """
    Unit tests for the results of the same study with other code.
    """

    def setUp(self):
        self.older = {"values": {"f": {"literals": ["1"]}}, "code": {"f": "aa"}}
        self.newer = {"values": {"f": {"literals": ["1"]}}, "code": {"f": "bb"}}
        self.other = {"values": {"f": {"literals": ["2"]}}, "code": {"f": "bb"}}

    def test_stale(self):
        """Definitions of the same values but other code are stale, in order,
        with their numbers of results, and not those of a former format."""
        former = {"values": self.newer["values"]}
        others = {
            "b": self.older,
            "c": self.other,
            "d": None,
            "e": former,
            "a": self.older,
        }
        counts = {"a": 0, "b": 3, "c": 5, "d": 1, "e": 2}
        found = find_stale(self.newer, others, counts.__getitem__)
        self.assertEqual(list(found.items()), [("b", 3), ("a", 0)])

    def test_warnings(self):
        """A warning names the stale results and the differences of the latest
        of them, if any, or else those of a former format, once if asked."""
        former = {"values": {}}

        def warn(others, once=lambda: True):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                warn_others(
                    self.newer,
                    others,
                    {"a": 0, "b": 7, "c": 2}.__getitem__,
                    keeper="the box",
                    results="things",
                    by="it",
                    prune="prune them",
                    clear="clear them",
                    once=once,
                )
            return [str(w.message) for w in caught]

        (message,) = warn({"a": self.older, "b": self.older, "c": former})
        self.assertRegex(
            message,
            r"^the box has 7 things by it with other code.*\(prune them\).*f\.code",
        )
        (message,) = warn({"a": self.older, "c": former})
        self.assertRegex(
            message, r"^the box has 2 things of an earlier.*\(clear them\)"
        )
        self.assertEqual(warn({"a": self.older, "b": self.other}), [])
        self.assertEqual(warn({"b": self.older}, once=lambda: False), [])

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
        (change,) = compare_definitions(before, {**before, "code": {}})
        self.assertIn("format", change)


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
            _modules._hash_content.cache_clear()  # pylint: disable=protected-access
            hashes.append(_modules.hash_file(self.path))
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


class TestPackages(unittest.TestCase):
    """
    Unit tests for the fingerprints of functions that import submodules, which
    their descriptions do not load.
    """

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


if __name__ == "__main__":
    unittest.main()
