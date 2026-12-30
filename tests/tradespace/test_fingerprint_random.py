"""
Unit tests of the fingerprints of studies whose functions refer to objects of many
kinds, nested at random. To cover another kind, add a row to `HASHABLE` or `KINDS`.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import os
import pickle
import random
import re
import subprocess
import sys
import unittest
import warnings
from pathlib import Path

from tatc.tradespace.fingerprint import Definition, compare_definitions

HEADER = """
import abc, array, collections, dataclasses, datetime as dt, decimal, enum, fractions
import functools, itertools, logging, operator, pathlib, random, re, threading, types
import uuid, zoneinfo
from typing import (
    Annotated, Any, Dict, Generic, Literal, NamedTuple, Optional, TypeVar, Union
)
import numpy as np
import pandas as pd
import geopandas as gpd
import pydantic
import scipy.interpolate, scipy.sparse, scipy.stats
import shapely
from pydantic import BaseModel, Field, PrivateAttr
from tatc.schemas import CircularOrbit, Instrument, Satellite, SunSynchronousOrbit
from tatc.tradespace import (
    Categorical, DesignSpace, Integer, Observations, Study, Targets, Uncertain
)
T = TypeVar("T")
"""

# In a source, `<r>` is the name of the object, `<v>` a literal (given with another
# in its place), `<a>` and `<b>` other objects, and `<h>` and `<i>` hashable ones.
# A third part is a source that makes the same object in another order.

HASHABLE = {
    "integer": ("<r> = <v>", "3", "4"),
    "float": ("<r> = <v>", "1.5", "1.5000000000000002"),
    "infinity": ("<r> = float('<v>')", "inf", "-inf"),
    "none": ("<r> = <v>", "None", "False"),
    "string": ("<r> = <v>", "'red'", "'blue'"),
    "bytes": ("<r> = <v>", "b'a'", "b'b'"),
    "complex": ("<r> = <v>", "1j", "2j"),
    "date": ("<r> = dt.date(2026, 1, <v>)", "1", "2"),
    "datetime": (
        "<r> = dt.datetime(2026, 1, <v>, tzinfo=dt.timezone.utc)",
        "1",
        "2",
    ),
    "zone": (
        "<r> = dt.datetime(2026, 1, 1, tzinfo=dt.timezone(dt.timedelta(hours=<v>)))",
        "1",
        "2",
    ),
    "time": ("<r> = dt.time(<v>)", "1", "2"),
    "timedelta": ("<r> = dt.timedelta(seconds=<v>)", "1", "1.000001"),
    "timestamp": ("<r> = pd.Timestamp(<v>, unit='s')", "1", "2"),
    "pandas timedelta": ("<r> = pd.Timedelta(<v>, unit='s')", "1", "2"),
    "period": ("<r> = pd.Period('2026-0<v>')", "1", "2"),
    "interval": ("<r> = pd.Interval(0, <v>)", "1", "2"),
    "numpy float": ("<r> = np.float32(<v>)", "1", "2"),
    "numpy time": ("<r> = np.datetime64('2026-01-0<v>')", "1", "2"),
    "decimal": ("<r> = decimal.Decimal('<v>')", "1.25", "2.50"),
    "fraction": ("<r> = fractions.Fraction(<v>, 7)", "1", "2"),
    "identifier": ("<r> = uuid.UUID(int=<v>)", "1", "2"),
    "path": ("<r> = pathlib.PurePosixPath('<v>')", "a", "b"),
    "pattern": ("<r> = re.compile('<v>')", "a", "b"),
    "range": ("<r> = range(<v>)", "3", "4"),
    "geometry": ("<r> = shapely.Point(0, <v>)", "1", "2"),
    "tuple": ("<r> = (<h>, <v>, <i>)", "1", "2"),
    "frozen set": (
        "<r> = frozenset([<h>, <v>, 'p', 'q', <i>])",
        "'c'",
        "'d'",
        "<r> = frozenset([<i>, 'q', 'p', <v>, <h>])",
    ),
    "member": (
        "class <r>K(enum.Enum):\n    X = <v>\n    Y = 9\n<r> = <r>K.X",
        "1",
        "2",
    ),
    "text member": (
        "class <r>K(str, enum.Enum):\n    X = '<v>'\n    Y = 'y'\n<r> = <r>K.X",
        "a",
        "b",
    ),
    "flag": (
        "class <r>K(enum.IntFlag):\n    X = <v>\n    Y = 8\n<r> = <r>K.X | <r>K.Y",
        "1",
        "2",
    ),
    "method of a member": (
        "class <r>K(enum.IntEnum):\n    X = 1\n    def f(self):\n        return <v>\n"
        "<r> = <r>K.X",
        "1",
        "2",
    ),
    "frozen dataclass": (
        "@dataclasses.dataclass(frozen=True)\nclass <r>K:\n    x: Any\n"
        "    y: int = <v>\n<r> = <r>K(<h>)",
        "1",
        "2",
    ),
    "named tuple": (
        "class <r>K(NamedTuple):\n    x: Any\n    y: int = <v>\n<r> = <r>K(<h>)",
        "1",
        "2",
    ),
    "former named tuple": (
        "<r>K = collections.namedtuple('<r>K', ['x', 'y'])\n<r> = <r>K(<h>, <v>)",
        "1",
        "2",
    ),
    "subclass of integers": (
        "class <r>K(int):\n    def f(self):\n        return <v>\n<r> = <r>K(1)",
        "1",
        "2",
    ),
    "subclass of strings": ("class <r>K(str):\n    pass\n<r> = <r>K(<v>)", "1", "2"),
    "subclass of tuples": (
        "class <r>K(tuple):\n    pass\n<r> = <r>K([<h>, <v>])",
        "1",
        "2",
    ),
    "subclass of dates": (
        "class <r>K(dt.date):\n    k = <v>\n<r> = <r>K(2026, 1, 1)",
        "1",
        "2",
    ),
    "class": ("class <r>:\n    k = <v>\n    other = <h>", "1", "2"),
    "function": ("def <r>(x):\n    return x * <v>, <h>", "2", "3"),
    "installed class": ("<r> = <v>", "np.ndarray", "np.generic"),
    "installed function": ("<r> = <v>", "np.sin", "np.cos"),
    "built-in function": ("<r> = <v>", "min", "max"),
    "type": ("<r> = <v>", "Optional[int]", "Optional[float]"),
    "generic type": ("<r> = <v>", "list[int]", "list[float]"),
}

KINDS = {
    **HASHABLE,
    "list": ("<r> = [<a>, <v>, <b>]", "1", "2"),
    "dictionary": (
        "<r> = {'x': <a>, 'k<v>': <b>}",
        "1",
        "2",
        "<r> = {'k<v>': <b>, 'x': <a>}",
    ),
    "dictionary by keys": (
        "<r> = {<h>: <a>, (<i>, 0): <v>}",
        "1",
        "2",
        "<r> = {(<i>, 0): <v>, <h>: <a>}",
    ),
    "set": (
        "<r> = {<h>, <v>, 'p', 'q', <i>}",
        "'c'",
        "'d'",
        "<r> = {<i>, 'q', 'p', <v>, <h>}",
    ),
    "default dictionary": (
        "<r> = collections.defaultdict(list, {<h>: <v>})",
        "1",
        "2",
    ),
    "counter": ("<r> = collections.Counter({<h>: <v>})", "1", "2"),
    "deque": ("<r> = collections.deque([<a>, <v>], maxlen=3)", "1", "2"),
    "read-only dictionary": (
        "<r> = types.MappingProxyType({'x': <a>, 'y': <v>})",
        "1",
        "2",
    ),
    "namespace": ("<r> = types.SimpleNamespace(x=<a>, y=<v>)", "1", "2"),
    "bytearray": ("<r> = bytearray(<v>)", "1", "2"),
    "array of a type": ("<r> = array.array('d', [<v>])", "1", "2"),
    "array": ("<r> = np.arange(6.0).reshape(2, 3).T * <v>", "1", "2"),
    "array of objects": (
        "<r> = np.empty(2, object)\n<r>[:] = [[<a>], [<v>]]",
        "1",
        "2",
    ),
    "structured array": ("<r> = np.zeros(2, [('<v>', 'f8')])", "a", "b"),
    "masked array": ("<r> = np.ma.masked_equal([1, 2, 3], <v>)", "1", "2"),
    "sparse array": ("<r> = scipy.sparse.csr_array(np.eye(3) * <v>)", "1", "2"),
    "generator": ("<r> = np.random.default_rng(<v>)", "1", "2"),
    "random state": ("<r> = np.random.RandomState(<v>)", "1", "2"),
    "plain generator": ("<r> = random.Random(<v>)", "1", "2"),
    "frame": ("<r> = pd.DataFrame({'x': [1, <v>], 'y': ['a', 'b']})", "1", "2"),
    "frame by times": (
        "<r> = pd.DataFrame({'x': [1.0]}, index=[pd.Timestamp('2026-01-0<v>')])",
        "1",
        "2",
    ),
    "frame of categories": (
        "<r> = pd.DataFrame({'x': pd.Categorical(['a'], categories=['a', '<v>'])})",
        "b",
        "c",
    ),
    "frame of objects": ("<r> = pd.DataFrame({'x': [[<v>], {'a': 1}]})", "1", "2"),
    "frame of sets": ("<r> = pd.DataFrame({'x': [{'a', 'b', <v>}]})", "'c'", "'d'"),
    "frame of nullable values": (
        "<r> = pd.DataFrame({'x': pd.array([1, None, <v>], dtype='Int64')})",
        "1",
        "2",
    ),
    "frame of intervals": (
        "<r> = pd.DataFrame({'x': pd.arrays.IntervalArray.from_breaks([0, 1, <v>])})",
        "2",
        "3",
    ),
    "frame by levels": (
        "<r> = pd.DataFrame({'x': [1]}, index=pd.MultiIndex.from_tuples([(1, <v>)]))",
        "1",
        "2",
    ),
    "frame with attributes": (
        "<r> = pd.DataFrame({'x': [1]})\n<r>.attrs['units'] = '<v>'",
        "m",
        "km",
    ),
    "series": ("<r> = pd.Series([1.0], name='<v>')", "a", "b"),
    "index": ("<r> = pd.Index([1, 2], name='<v>')", "a", "b"),
    "names of an index": (
        "<r> = pd.DataFrame({'x': [1]}, index=pd.Index([1], name='<v>'))",
        "a",
        "b",
    ),
    "geometries": (
        "<r> = gpd.GeoDataFrame({'x': [1]}, geometry=[shapely.Point(0, <v>)], "
        "crs='EPSG:4326')",
        "1",
        "2",
    ),
    "subclass of lists": (
        "class <r>K(list):\n    pass\n<r> = <r>K([<a>])\n<r>.k = <v>",
        "1",
        "2",
    ),
    "subclass of dictionaries": (
        "class <r>K(dict):\n    pass\n<r> = <r>K(x=<a>)\n<r>.k = <v>",
        "1",
        "2",
    ),
    "subclass of sets": (
        "class <r>K(set):\n    pass\n<r> = <r>K([<h>, 'p', 'q', <v>])",
        "'c'",
        "'d'",
        "class <r>K(set):\n    pass\n<r> = <r>K([<v>, 'q', 'p', <h>])",
    ),
    "subclass of arrays": (
        "class <r>K(np.ndarray):\n    def f(self):\n        return <v>\n"
        "<r> = np.arange(3).view(<r>K)",
        "1",
        "2",
    ),
    "subclass of arrays with attributes": (
        "class <r>K(np.ndarray):\n    pass\n<r> = np.arange(3).view(<r>K)\n<r>.k = <v>",
        "1",
        "2",
    ),
    "subclass of frames": (
        "class <r>K(pd.DataFrame):\n    def f(self):\n        return <v>\n"
        "<r> = <r>K({'x': [1]})",
        "1",
        "2",
    ),
    "dataclass": (
        "@dataclasses.dataclass\nclass <r>K:\n    x: Any\n    y: list = "
        "dataclasses.field(default_factory=lambda: [<v>])\n<r> = <r>K(<a>)",
        "1",
        "2",
    ),
    "dataclass with slots": (
        "@dataclasses.dataclass(slots=True)\nclass <r>K:\n    x: Any\n    y: Any\n"
        "<r> = <r>K(<a>, <v>)",
        "1",
        "2",
    ),
    "object": (
        "class <r>K:\n    def __init__(self):\n        self.x, self._y = <a>, <v>\n"
        "<r> = <r>K()",
        "1",
        "2",
        "class <r>K:\n    def __init__(self):\n        self.x, self._y = <a>, <v>\n"
        "<r> = <r>K()\ndel <r>.x\n<r>.x = <a>",
    ),
    "object with slots": (
        "class <r>K:\n    __slots__ = ('x', 'y')\n<r> = <r>K()\n<r>.x = <a>\n"
        "<r>.y = <v>",
        "1",
        "2",
    ),
    "object that gives its state": (
        "class <r>K:\n    def __getstate__(self):\n        return (<v>, self.x)\n"
        "<r> = <r>K()\n<r>.x = <a>",
        "1",
        "2",
    ),
    "object that refers to itself": (
        "class <r>K:\n    pass\n<r> = <r>K()\n<r>.x = [<r>, <a>, <v>]",
        "1",
        "2",
    ),
    "objects that refer to one another": (
        "class <r>K:\n    pass\n<r>, <r>b = <r>K(), <r>K()\n"
        "<r>.x, <r>b.x, <r>b.y = {<r>b}, <r>, <v>",
        "1",
        "2",
    ),
    "object with a lock": (
        "class <r>K:\n    pass\n<r> = <r>K()\n<r>.x = threading.Lock()\n<r>.y = <v>",
        "1",
        "2",
    ),
    "callable object": (
        "class <r>K:\n    def __call__(self, x):\n        return x * <v>\n<r> = <r>K()",
        "1",
        "2",
    ),
    "object with a property": (
        "class <r>K:\n    @property\n    def f(self):\n        return <v>\n<r> = <r>K()",
        "1",
        "2",
    ),
    "object with a cached property": (
        "class <r>K:\n    @functools.cached_property\n    def f(self):\n"
        "        return <v>\n<r> = <r>K()",
        "1",
        "2",
    ),
    "object of an abstract class": (
        "class <r>B(abc.ABC):\n    @abc.abstractmethod\n    def f(self): ...\n"
        "class <r>K(<r>B):\n    @classmethod\n    def f(cls):\n        return <v>\n"
        "<r> = <r>K()",
        "1",
        "2",
    ),
    "model": (
        "class <r>K(BaseModel):\n    x: Any\n    y: int = <v>\n<r> = <r>K(x=<a>)",
        "1",
        "2",
    ),
    "model with private attributes": (
        "class <r>K(BaseModel):\n    x: Any\n    _y: Any = PrivateAttr(0)\n"
        "<r> = <r>K(x=<a>)\n<r>._y = <v>",
        "1",
        "2",
    ),
    "model with other fields": (
        "class <r>K(BaseModel, extra='allow'):\n    x: Any\n<r> = <r>K(x=<a>, y=<v>)",
        "1",
        "2",
    ),
    "model with constraints": (
        "class <r>K(BaseModel):\n    x: float = Field(1, gt=<v>)\n<r> = <r>K",
        "0",
        "-1",
    ),
    "model with types": (
        "class <r>K(BaseModel):\n    x: Optional[<v>] = None\n<r> = <r>K",
        "int",
        "float",
    ),
    "model of undefined types": (
        "class <r>K(BaseModel):\n    x: float = <v>\n    y: 'Optional[<r>M]' = None\n"
        "<r> = <r>K",
        "1",
        "2",
    ),
    "generic model": (
        "class <r>K(BaseModel, Generic[T]):\n    x: T\n    y: int = <v>\n"
        "<r> = <r>K[int](x=1)",
        "1",
        "2",
    ),
    "pydantic dataclass": (
        "@pydantic.dataclasses.dataclass\nclass <r>K:\n    x: Any\n    y: int = <v>\n"
        "<r> = <r>K(<a>)",
        "1",
        "2",
    ),
    "closure": (
        "def <r>M(x, y):\n    return lambda z: (x, y, z)\n<r> = <r>M(<a>, <v>)",
        "1",
        "2",
    ),
    "defaults": ("def <r>(x=<a>, *, y=<v>):\n    return x, y", "1", "2"),
    "attributes of a function": (
        "def <r>(x):\n    return <a>\n<r>.k = <v>",
        "1",
        "2",
    ),
    "recursive function": (
        "def <r>(x):\n    return <r>(x - 1) if x else <a>, <v>",
        "1",
        "2",
    ),
    "partial": ("<r> = functools.partial(max, <a>, key=<v>)", "len", "abs"),
    "cached function": (
        "@functools.lru_cache\ndef <r>(x):\n    return <a>, <v>",
        "1",
        "2",
    ),
    "dispatched function": (
        "@functools.singledispatch\ndef <r>(x):\n    return <a>\n"
        "@<r>.register\ndef _(x: int):\n    return <v>",
        "1",
        "2",
    ),
    "method": (
        "class <r>K:\n    def f(self):\n        return self.x\n<r>o = <r>K()\n"
        "<r>o.x = <v>\n<r> = <r>o.f",
        "1",
        "2",
    ),
    "method of a built-in object": ("<r> = [<a>, <v>].index", "1", "2"),
    "getter": ("<r> = operator.itemgetter(<v>)", "1", "2"),
    "vectorized function": (
        "<r> = np.vectorize(lambda x: x * <v>, otypes=[float])",
        "1",
        "2",
    ),
    "universal function": (
        "<r> = np.frompyfunc(lambda x: x * <v>, 1, 1)",
        "1",
        "2",
    ),
    "iterator": ("<r> = iter([<a>, <v>])", "1", "2"),
    "count": ("<r> = itertools.count(<v>)", "1", "2"),
    "lock": ("<r> = threading.Lock()\n<r>b = <v>", "1", "1"),
    "logger": ("<r> = logging.getLogger('<v>')", "a", "b"),
    "distribution": ("<r> = scipy.stats.norm(<v>, 1)", "1", "2"),
    "density": (
        "<r> = scipy.stats.gaussian_kde([1.0, 2.0, <v>])",
        "1",
        "2",
    ),
    "interpolation": (
        "<r> = scipy.interpolate.CubicSpline([0, 1, 2], [0, 1, <v>])",
        "1",
        "2",
    ),
    "satellite": (
        "<r> = Satellite(name='a', orbit=CircularOrbit(altitude=5e5 + <v>), "
        "instruments=[Instrument(name='i')])",
        "1",
        "2",
    ),
    "subclass of instruments": (
        "class <r>K(Instrument):\n    k: float = 1.0\n    def f(self):\n"
        "        return self.k * <v>\n<r> = <r>K(name='i')",
        "1",
        "2",
    ),
    "design space": (
        "<r> = DesignSpace(a=Integer(1, <v>), b=Categorical(['x', 'y']), "
        "c=Uncertain(scipy.stats.norm(0, 1)))",
        "3",
        "4",
    ),
    "study": (
        "<r> = Study(DesignSpace(a=Integer(1, 2)), len, lambda x: {'y': <v>})",
        "1",
        "2",
    ),
    "subclass of studies": (
        "class <r>K(Study):\n    def f(self):\n        return self.k\n"
        "<r> = <r>K(DesignSpace(a=Integer(1, 2)), len, len)\n<r>.k = <v>",
        "1",
        "2",
    ),
    "targets": (
        "<r> = Targets(pd.DataFrame({'x': [<v>]}))",
        "1",
        "2",
    ),
    "subclass of observations": (
        "class <r>K(Observations):\n    def f(self):\n        return <v>\n"
        "<r> = <r>K(pd.DataFrame({'x': [1]}), dt.datetime(2026, 1, 1, "
        "tzinfo=dt.timezone.utc), dt.timedelta(days=1))",
        "1",
        "2",
    ),
}


NOT_COPIED = {
    "design space": "a copy of a distribution has a random generator of its own",
    "distribution": "a copy of a distribution has a random generator of its own",
    "lock": "a lock cannot be copied",
    "subclass of arrays with attributes": "a copy has no attributes",
}
"""The kinds whose copies differ from the objects, and why."""

SEEDS = range(80)
"""The seeds of the programs of the tests."""


class Program:
    """
    A program (the source of a notebook) of a function `f` that refers to objects
    of kinds chosen at random.

    Args:
        seed (int | str): The seed of the choices, or the name of a kind, of
            which the function refers to an object that holds plain ones.
        size (int): The most objects that it nests.
    """

    def __init__(self, seed, size=12):
        self._rng = random.Random(seed)
        self._left = size
        self.parts = []
        """The kinds of the objects, their names, and those that each holds."""
        if isinstance(seed, str):
            self._left = 0
            self._add(KINDS, seed)
        else:
            # (one that holds others)
            self._add({k: v for k, v in KINDS.items() if re.search("<[abhi]>", v[0])})

    def _add(self, kinds, kind=None):
        names = list(kinds)
        if kind is None:
            # (at last, the first kinds, which hold no others)
            kind = self._rng.choice(names if self._left > 0 else names[:25])
        self._left -= 1
        source = KINDS[kind][0]
        held = {
            slot: self._add(HASHABLE if slot in "hi" else KINDS)
            for slot in dict.fromkeys(re.findall("<([abhi])>", source))
        }
        name = f"v{len(self.parts)}"
        self.parts.append((kind, name, held))
        return name

    def write(self, edited=None, reordered=False):
        """Writes the source, with the literal of one of its parts edited (by its
        position), or with parts whose order does not matter in another."""
        lines = []
        for i, (kind, name, held) in enumerate(self.parts):
            source, old, new, *other = KINDS[kind]
            source = other[0] if reordered and other else source
            source = source.replace("<v>", new if i == edited else old)
            for slot, inner in held.items():
                source = source.replace(f"<{slot}>", inner)
            lines.append(source.replace("<r>", name))
        return "\n".join([*lines, f"def f(d):\n    return {self.parts[-1][1]}, d"])


def define(source):
    """Gets the function that the source of a notebook defines."""
    namespace = {"__name__": "__main__"}
    exec(HEADER + source, namespace)  # pylint: disable=exec-used
    return namespace["f"]


def get_definition(source):
    """Gets the definition of the function that a source defines."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Definition({"f": define(source)})


def get_prints():
    """Gets the fingerprint of each program."""
    return {
        str(seed): get_definition(Program(seed).write()).fingerprint
        for seed in [*KINDS, *SEEDS]
    }


class TestRandom(unittest.TestCase):
    """
    Unit tests of the fingerprints of programs chosen at random, and of one for each
    kind of object.
    """

    def _check(self, seed):
        program = Program(seed)
        source = program.write()
        before = get_definition(source)

        def compare(other):
            return compare_definitions(before.data, other.data)

        self.assertEqual(compare(get_definition(source)), [])
        self.assertEqual(compare(get_definition(program.write(reordered=True))), [])
        for i, (kind, _, _) in enumerate(program.parts):
            after = get_definition(program.write(edited=i))
            if KINDS[kind][1] != KINDS[kind][2] and not before.unseen:
                self.assertNotEqual(before.fingerprint, after.fingerprint, kind)
                self.assertNotEqual(compare(after), [], kind)

    def test_programs(self):
        """A program has a fingerprint, whatever its function refers to: the same
        each time, and whatever the order of what has none, and another if a part
        of it is edited, unless the definition notes that it does not see it."""
        for seed in [*KINDS, *SEEDS]:
            with self.subTest(seed=seed, source=Program(seed).write()):
                self._check(seed)

    def test_unseen(self):
        """Few kinds of objects are not seen, and these are noted."""
        unseen = {
            kind for kind in KINDS if get_definition(Program(kind).write()).unseen
        }
        self.assertLessEqual(
            unseen,
            {"count", "lock", "object with a lock", "universal function"},
        )

    def test_copies(self):
        """The copy of a function that a worker has is described alike."""
        try:
            from joblib.externals.cloudpickle import dumps
        except ImportError:
            try:
                from cloudpickle import dumps
            except ImportError:
                self.skipTest("needs cloudpickle")
        for seed in [*KINDS, *SEEDS]:
            program = Program(seed)
            source = program.write()
            if any(kind in NOT_COPIED for kind, _, _ in program.parts):
                continue
            with self.subTest(seed=seed, source=source), warnings.catch_warnings():
                warnings.simplefilter("ignore")
                function = define(source)
                try:
                    copy = pickle.loads(dumps(function))
                except Exception:  # pylint: disable=broad-exception-caught
                    # (that no worker could be sent, such as an iterator)
                    continue
                before, after = Definition({"f": function}), Definition({"f": copy})
                self.assertEqual(compare_definitions(before.data, after.data), [])

    def test_sessions(self):
        """The fingerprints are the same in a session of another order of sets."""
        name = "tests.tradespace.test_fingerprint_random"
        result = subprocess.run(
            [
                sys.executable,
                "-c",
                f"import json; from {name} import *; print(json.dumps(get_prints()))",
            ],
            capture_output=True,
            text=True,
            check=False,
            env={**os.environ, "PYTHONHASHSEED": "77"},
            cwd=Path(__file__).parents[2],
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout), get_prints())
