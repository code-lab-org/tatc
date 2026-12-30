"""
Unit tests of the edits that change the fingerprints of studies: a table of
sources, each with a part that is edited. To cover another case, add a row.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib.util
import unittest

import pydantic

from tatc.tradespace.fingerprint import get_fingerprint

_HEADER = """
import abc, dataclasses, decimal, enum, functools, itertools, pathlib, re, uuid
import collections
import numpy as np
import pandas as pd
import pydantic
import scipy.stats
from types import SimpleNamespace
from typing import (
    Annotated, Any, ClassVar, Dict, Generic, Literal, NamedTuple, Optional, Union
)
from typing import TypeVar as PlainTypeVar
from pydantic import (
    AfterValidator, AnyUrl, BaseModel, ConfigDict, Discriminator, Field,
    PlainSerializer, PrivateAttr, RootModel, Tag, TypeAdapter, field_validator,
    model_validator
)
from typing_extensions import TypeAliasType, TypedDict, TypeVar
from tatc.schemas import CircularOrbit, Instrument, Satellite
from tatc.sizing import SpacecraftSizing
from tatc.tradespace import DesignSpace, Integer, Study, Uncertain
from tatc.tradespace.missions.mission import PhaseCache
"""

_USE = "def f(n):\n    return A(x=n).x\n"
_SELF = "def f(n):\n    return M\n"
_CHECK = "def check(v):\n    return v + 1\n"
_MODEL = "class A(BaseModel):\n    x: float\n"
_PYDANTIC = "@pydantic.dataclasses.dataclass\nclass A:\n    "
_OWN = (
    "class A:\n    def __init__(self, k):\n        self.k = k\n        self.calls = []\n"
    "    def __call__(self, d):\n        return d * self.k\n"
)
_KIND = "class A(enum.Enum):\n    X = 1\n    Y = 2\n"
_METHOD = "    def g(self):\n        return self.value * 3\n"
_OBJECT = (
    "class A(BaseModel):\n    x: object = 1.0\n    _y: int = PrivateAttr(1)\n"
    "    def g(self):\n        return self.x * 2\n"
)
_CARRIED = (
    "class I(Instrument):\n    k: float = 1.0\n"
    "    def g(self):\n        return self.k * 2\n"
    "M = Satellite(name='a', orbit=CircularOrbit(altitude=5e5),"
    " instruments=[I(name='i', k=3)])\n"
)
_VALIDATOR = (
    "class A(BaseModel):\n    x: float\n    y: float = 1\n"
    "    @field_validator('x', mode='after')\n    @classmethod\n"
    "    def g(cls, v):\n        return v\n"
)
_FIRST = "    @model_validator(mode='after')\n    def g(self):\n        return self\n"
_SECOND = _FIRST.replace("def g", "def h")
_FIELD_FIRST = (
    "    @field_validator('y')\n    @classmethod\n    def g(cls, v):\n"
    "        return v + 1\n"
)
_FIELD_SECOND = _FIELD_FIRST.replace("def g", "def h").replace("v + 1", "v * 2")
_VARIABLES = "T = PlainTypeVar('T')\nV = PlainTypeVar('V')\n"
_GENERIC = (
    _VARIABLES + "class B(BaseModel, Generic[T, V]):\n    a: T\n    b: V\n"
    "def f(n):\n    return B[int, float](a=n, b=n)\n"
)
_FACTORY = (
    "def make(k):\n    class C:\n        value = k\n    class B:\n        c = C\n"
    "    return B\nclass A:\n    one, other = make(1), make(2)\n"
    "    def __init__(self, x):\n        self.x = x\n"
)
_LINKED = (
    "class A(BaseModel):\n    x: list = []\n    y: int = 1\n"
    "M = [A(y=i) for i in range(20)]\nfor a in M:\n    a.x = M\nM[19].y = 50\n"
)

EDITS = {
    # functions
    "body": ("def f(d):\n    return d + 1\n", "+", "-"),
    "literal": ("def f(d):\n    return d + 1\n", "1", "2"),
    "large literal": ("def f(d):\n    return d + 1000\n", "1000", "2000"),
    "type of a literal": ("def f(d):\n    return d + 1\n", "1", "1.0"),
    "complex literal": ("def f(d):\n    return d * 1j\n", "1j", "2j"),
    "constant set": ("def f(d):\n    return d in {'a', 'b'}\n", "'b'", "'c'"),
    "constant slice": ("def f(d):\n    return d[1:2]\n", ":2", ":3"),
    "nested literal": ("def f(d):\n    return [x + 1 for x in d]\n", "1", "2"),
    "nested function": (
        "def f(d):\n    def g(x):\n        return x + d\n    return g(1)\n",
        "x + d",
        "x - d",
    ),
    "parameters": ("def f(a, b):\n    return a - b\n", "(a, b)", "(b, a)"),
    "kinds of parameters": ("def f(a, b):\n    return a - b\n", "a, b)", "a, *, b)"),
    "guarded lines": (
        "def f(d):\n    d()\n    try:\n        d()\n    except ValueError:\n"
        "        pass\n",
        "    d()\n    try:\n        d()\n",
        "    try:\n        d()\n        d()\n",
    ),
    "default of a parameter": ("def f(d, k=4):\n    return d + k\n", "4", "5"),
    "keyword default": ("def f(d, *, k=4):\n    return d + k\n", "4", "5"),
    "closure": ("def m(k):\n    return lambda d: d + k\nf = m(4)\n", "4", "5"),
    "attribute of a function": (
        "def f(d):\n    return d * f.k\nf.k = 4\n",
        "= 4",
        "= 5",
    ),
    "partial": ("f = functools.partial(max, 3)\n", "3", "4"),
    "partial keyword": ("f = functools.partial(max, key=abs)\n", "abs", "len"),
    "partial that wraps a function": (
        "def h(k, d):\n    return d * k\n"
        "f = functools.update_wrapper(functools.partial(h, 3), h)\n",
        "(h, 3)",
        "(h, 4)",
    ),
    "function of single dispatch": (
        "@functools.singledispatch\ndef f(d):\n    return 1\n"
        "@f.register\ndef g(d: int):\n    return 2\n",
        "return 2",
        "return 3",
    ),
    "type of single dispatch": (
        "@functools.singledispatch\ndef f(d):\n    return 1\n"
        "@f.register\ndef g(d: int):\n    return 2\n",
        "d: int",
        "d: str",
    ),
    "helper": (
        "def h(x):\n    return x + 1\ndef f(d):\n    return h(d)\n",
        "+",
        "-",
    ),
    "wrapped helper": (
        "@functools.lru_cache\ndef h(x):\n    return x + 1\n"
        "def f(d):\n    return h(d)\n",
        "+",
        "-",
    ),
    "decorated helper": (
        "def deco(h):\n    @functools.wraps(h)\n    def g(x):\n        return h(x)\n"
        "    return g\n@deco\ndef h(x):\n    return x + 1\n"
        "def f(d):\n    return h(d)\n",
        "+",
        "-",
    ),
    # globals
    "number": ("M = 4\n" + _SELF, "4", "5"),
    "list": ("M = [1, 2]\n" + _SELF, "2", "3"),
    "tuple in a list": ("M = [(1, 2)]\n" + _SELF, "2", "3"),
    "dictionary": ("M = {'a': 1}\n" + _SELF, "1", "2"),
    "keys that are numbers": ("M = {1: 'a'}\n" + _SELF, "1:", "2:"),
    "ordered dictionary": (
        "M = collections.OrderedDict(a=1, b=2)\n" + _SELF,
        "b=2",
        "b=3",
    ),
    "default dictionary": (
        "M = collections.defaultdict(list, a=1)\n" + _SELF,
        "list",
        "dict",
    ),
    "set": ("M = {'a', 'b'}\n" + _SELF, "'b'", "'c'"),
    "array": ("M = np.arange(3)\n" + _SELF, "3", "4"),
    "table": ("M = pd.DataFrame({'a': [1.0]})\n" + _SELF, "1.0", "2.0"),
    "table of objects": (
        "class A:\n    def __init__(self, k):\n        self.k = k\n"
        "M = pd.DataFrame({'a': [A(1)]})\n" + _SELF,
        "A(1)",
        "A(2)",
    ),
    "path": ("M = pathlib.Path('a')\n" + _SELF, "'a'", "'b'"),
    "decimal": ("M = decimal.Decimal('1')\n" + _SELF, "'1'", "'2'"),
    "identifier": ("M = uuid.UUID(int=1)\n" + _SELF, "=1", "=2"),
    "address": ("M = AnyUrl('http://a.b')\n" + _SELF, "a.b", "a.c"),
    "pattern": (f"M = re.compile('{'a' * 300}b')\n" + _SELF, "ab'", "ac'"),
    "namespace": ("M = SimpleNamespace(k=1)\n" + _SELF, "=1", "=2"),
    "frozen distribution": ("M = scipy.stats.norm(0, 1)\n" + _SELF, "1)", "2)"),
    "generator": ("M = np.random.default_rng(1)\n" + _SELF, "(1)", "(2)"),
    "numpy function": ("M = np.sin\n" + _SELF, "sin", "cos"),
    "vectorized function": (
        "M = np.vectorize(lambda v: v + 1)\n" + _SELF,
        "+",
        "-",
    ),
    "type with an argument": ("M = list[float]\n" + _SELF, "float", "int"),
    "annotated type": (
        "M = list[Annotated[float, Field(gt=0)]]\n" + _SELF,
        "gt=0",
        "gt=1",
    ),
    "alias of a type": (
        "M = TypeAliasType('M', list[float])\n" + _SELF,
        "float",
        "int",
    ),
    "distribution of TAT-C": (
        "M = Uncertain.normal(0, 1)\n" + _SELF,
        "1)",
        "2)",
    ),
    "design space": ("M = DesignSpace(a=Integer(1, 4))\n" + _SELF, "4", "5"),
    "function of a design space": (
        "M = DesignSpace(a=Integer(1, 4), constraints=[lambda d: d.a - 3])\n" + _SELF,
        "d.a -",
        "d.a +",
    ),
    "model of TAT-C": ("M = Instrument(name='a')\n" + _SELF, "'a'", "'b'"),
    "model without all fields": (
        "M = Satellite.model_construct(name='a')\n" + _SELF,
        "'a'",
        "'b'",
    ),
    "given attitude": (
        "M = Instrument(name='a')\nM._attitude = (1,)\n" + _SELF,
        "(1,)",
        "(2,)",
    ),
    # objects of the study's own classes
    "attribute": (_OWN + "M = A(1)\n" + _SELF, "A(1)", "A(2)"),
    "attribute that is a list": (
        _OWN + "M = A(1)\nM.calls.append(1)\n" + _SELF,
        "append(1)",
        "append(2)",
    ),
    "method": (_OWN + "M = A(1)\n" + _SELF, "d * self.k", "d + self.k"),
    "bound method": (_OWN + "f = A(1).__call__\n", "A(1)", "A(2)"),
    "attribute left out of copies": (
        "class A:\n    def __init__(self, k):\n        self.k = k\n"
        "    def __getstate__(self):\n        return {}\nM = A(1)\n" + _SELF,
        "A(1)",
        "A(2)",
    ),
    "attribute of an object that cannot be copied": (
        "class A:\n    def __init__(self, k):\n        self.k = k\n"
        "    def __reduce__(self):\n        raise TypeError\nM = A(1)\n" + _SELF,
        "A(1)",
        "A(2)",
    ),
    "method of a list": ("f = [1, 2].index\n", "2", "3"),
    "partial method": (
        "class A:\n    def g(self, k):\n        return k\n"
        "    h = functools.partialmethod(g, 1)\ndef f(n):\n    return A().h()\n",
        "(g, 1)",
        "(g, 2)",
    ),
    "method of single dispatch": (
        "class A:\n    @functools.singledispatchmethod\n    def g(self, k):\n"
        "        return 1\ndef f(n):\n    return A().g(n)\n",
        "return 1",
        "return 2",
    ),
    "slots": (
        "class A:\n    __slots__ = ('k',)\nM = A()\nM.k = 1\n" + _SELF,
        "= 1",
        "= 2",
    ),
    "dictionary of its own": (
        "class A(dict):\n    pass\nM = A(a=1)\n" + _SELF,
        "a=1",
        "a=2",
    ),
    "number of its own": (
        "class A(float):\n    def g(self):\n        return 1\nM = A(2)\n" + _SELF,
        "return 1",
        "return 3",
    ),
    "class constant": (
        "class A:\n    c = 1\ndef f(n):\n    return A.c\n",
        "c = 1",
        "c = 2",
    ),
    "class constant that is a list": (
        "class A:\n    c = [1]\ndef f(n):\n    return A.c\n",
        "[1]",
        "[2]",
    ),
    "class constant that is an array": (
        "class A:\n    c = np.ones(2)\ndef f(n):\n    return A.c\n",
        "(2",
        "(3",
    ),
    "class constant that is an object": (
        "class B:\n    def g(self):\n        return 1\nclass A:\n    b = B()\n"
        "def f(n):\n    return A.b.g()\n",
        "return 1",
        "return 2",
    ),
    "class constant that is a model": (
        "class B(BaseModel):\n    o: Any\n    k: float\n    j: float\n"
        "class A:\n    b = B.model_construct(o=object(), j=1)\n"
        "def f(n):\n    return A.b.j\n",
        "j=1",
        "j=2",
    ),
    "class constant that is a member": (
        _KIND + "class B:\n    m = A.X\ndef f(n):\n    return B.m\n",
        "m = A.X",
        "m = A.Y",
    ),
    "names that pydantic keeps": (
        "class A:\n    model_config = (1, 2)\n    _abc_impl = 3\n"
        "def f(n):\n    return A\n",
        "(1, 2)",
        "(2, 2)",
    ),
    "names that Python keeps": (
        "class A:\n    model_config = (1, 2)\n    _abc_impl = 3\n"
        "def f(n):\n    return A\n",
        "= 3",
        "= 4",
    ),
    "base of a class": (
        "class B:\n    c = 1\nclass A(B):\n    pass\ndef f(n):\n    return A.c\n",
        "c = 1",
        "c = 2",
    ),
    "property": (
        "class A:\n    @property\n    def p(self):\n        return 1\n"
        "def f(n):\n    return A().p\n",
        "return 1",
        "return 2",
    ),
    "cached property": (
        "class A:\n    @functools.cached_property\n    def p(self):\n"
        "        return 1\ndef f(n):\n    return A().p\n",
        "return 1",
        "return 2",
    ),
    "static method": (
        "class A:\n    @staticmethod\n    def p():\n        return 1\n"
        "def f(n):\n    return A.p()\n",
        "return 1",
        "return 2",
    ),
    "classes of a function": (_FACTORY + _USE, "make(2)", "make(3)"),
    "order of classes of a function": (
        _FACTORY + _USE,
        "make(1), make(2)",
        "make(2), make(1)",
    ),
    "class within a function": (
        "def f(n):\n    class A:\n        x = 1\n    return A.x\n",
        "x = 1",
        "x = 2",
    ),
    "argument of a generic class": (
        "class S(list):\n    k = 1\nM = S[float]\n" + _SELF,
        "[float]",
        "[int]",
    ),
    "origin of a generic class": (
        "class S(list):\n    k = 1\nM = S[float]\n" + _SELF,
        "k = 1",
        "k = 2",
    ),
    # enumerations
    "value of a member": (_KIND + "def f(n):\n    return A.X\n", "X = 1", "X = 4"),
    "order of members": (
        _KIND + "def f(n):\n    return list(A)[0]\n",
        "X = 1\n    Y = 2",
        "Y = 2\n    X = 1",
    ),
    "method of members": (
        _KIND + _METHOD + "def f(n):\n    return A.X.g()\n",
        "* 3",
        "* 4",
    ),
    "member": (_KIND + "M = A.X\n" + _SELF, "M = A.X", "M = A.Y"),
    "method of a member that is a number": (
        _KIND.replace("Enum", "IntEnum") + _METHOD + "M = A.X\n" + _SELF,
        "* 3",
        "* 4",
    ),
    "member of an installed module": (
        "M = uuid.SafeUUID.safe\n" + _SELF,
        "SafeUUID.safe",
        "SafeUUID.unsafe",
    ),
    "attribute of a member": (
        "class A(enum.Enum):\n    X = (1, 2.5)\n"
        "    def __new__(cls, value, k):\n        member = object.__new__(cls)\n"
        "        member._value_ = value\n        member.k = k\n"
        "        return member\ndef f(n):\n    return A.X.k\n",
        "2.5",
        "9.5",
    ),
    # dataclasses and named tuples
    "default of a dataclass": (
        "@dataclasses.dataclass\nclass A:\n    x: float = 1.0\n"
        "def f(n):\n    return A().x\n",
        "1.0",
        "2.0",
    ),
    "factory of a dataclass": (
        "@dataclasses.dataclass\nclass A:\n"
        "    x: list = dataclasses.field(default_factory=lambda: [1])\n"
        "def f(n):\n    return A().x\n",
        "[1]",
        "[2]",
    ),
    "comparison of a field": (
        "@dataclasses.dataclass\nclass A:\n"
        "    x: float = dataclasses.field(compare=True)\n" + _USE,
        "True",
        "False",
    ),
    "order of a dataclass": (
        "@dataclasses.dataclass(order=True)\nclass A:\n    x: float\n" + _USE,
        "True",
        "False",
    ),
    "metadata of a dataclass": (
        "@dataclasses.dataclass\nclass A:\n"
        "    x: float = dataclasses.field(metadata={'k': 1})\n" + _USE,
        "1",
        "2",
    ),
    "attribute that is not a field": (
        "@dataclasses.dataclass\nclass A:\n    x: float = 1\nM = A()\nM.k = 3\n"
        + _SELF,
        "= 3",
        "= 4",
    ),
    "order of validators of a dataclass": (
        "@dataclasses.dataclass\nclass B:\n    y: float\n"
        + _FIELD_FIRST
        + _FIELD_SECOND
        + "class A(BaseModel):\n    x: B\n"
        + _USE,
        _FIELD_FIRST + _FIELD_SECOND,
        _FIELD_SECOND + _FIELD_FIRST,
    ),
    "value of a dataclass": (
        "@dataclasses.dataclass\nclass A:\n    x: Any\nM = A([1])\n" + _SELF,
        "[1]",
        "[2]",
    ),
    "default of a named tuple": (
        "class A(NamedTuple):\n    x: float = 1.0\ndef f(n):\n    return A().x\n",
        "1.0",
        "2.0",
    ),
    "value of a named tuple": (
        "class A(NamedTuple):\n    x: float\nM = A(1)\n" + _SELF,
        "A(1)",
        "A(2)",
    ),
    # pydantic models
    "default": ("class A(BaseModel):\n    x: float = 1\n" + _USE, "= 1", "= 2"),
    "default of a model of TAT-C": (
        "class A(SpacecraftSizing):\n    x: float = 1.0\n" + _USE,
        "1.0",
        "2.0",
    ),
    "type": (_MODEL + _USE, "float", "int"),
    "constraint": (
        "class A(BaseModel):\n    x: float = Field(1, gt=0)\n" + _USE,
        "gt=0",
        "gt=1",
    ),
    "pattern of a field": (
        f"class A(BaseModel):\n    x: str = Field(pattern='{'a' * 300}b')\n" + _USE,
        "ab'",
        "ac'",
    ),
    "factory": (
        "class A(BaseModel):\n    x: tuple = Field(default_factory=lambda: (1,))\n"
        + _USE,
        "(1,)",
        "(2,)",
    ),
    "default of a private attribute": (
        _MODEL + "    _y: int = PrivateAttr(1)\n" + _USE,
        "(1)",
        "(2)",
    ),
    "private attribute": (_OBJECT + "M = A()\nM._y = 3\n" + _SELF, "= 3", "= 4"),
    "validator in a type": (
        _CHECK
        + "class A(BaseModel):\n    x: list[Annotated[float, AfterValidator(check)]]\n"
        + _USE,
        "v + 1",
        "v + 2",
    ),
    "serializer": (
        "class A(BaseModel):\n"
        "    x: Annotated[float, PlainSerializer(lambda v: v * 2)]\n" + _USE,
        "* 2",
        "* 3",
    ),
    "mode of a validator": (_VALIDATOR + _USE, "'after'", "'before'"),
    "field of a validator": (_VALIDATOR + _USE, "'x', mode", "'y', mode"),
    "validator": (_VALIDATOR + _USE, "return v", "return v + 1"),
    "order of validators": (
        _MODEL + _FIRST + _SECOND + _USE,
        _FIRST + _SECOND,
        _SECOND + _FIRST,
    ),
    "function after a model is made": (
        _MODEL + "    _y: int = PrivateAttr(1)\n"
        "    def model_post_init(self, context):\n        self.x + 1\n" + _USE,
        "+ 1",
        "+ 2",
    ),
    "configuration": (
        "class A(BaseModel):\n    model_config = ConfigDict(extra='allow')\n"
        "    x: float\n" + _USE,
        "allow",
        "forbid",
    ),
    "alias": (
        "class A(BaseModel):\n    x: float = Field(1, alias='p')\n" + _USE,
        "'p'",
        "'q'",
    ),
    "kind of an alias": (
        "class A(BaseModel):\n    x: float = Field(1, alias='p')\n" + _USE,
        "alias",
        "validation_alias",
    ),
    "validated default": (
        "class A(BaseModel):\n    x: float = Field('1', validate_default=True)\n"
        + _USE,
        "=True",
        "=False",
    ),
    "order of fields": (
        "class A(BaseModel):\n    y: float = 1\n    x: float = 1\n" + _USE,
        "    y: float = 1\n    x: float = 1\n",
        "    x: float = 1\n    y: float = 1\n",
    ),
    "field named as a part of a schema": (
        "class A(BaseModel):\n    metadata: float = 1\n    x: float = 1\n" + _USE,
        "metadata: float = 1",
        "metadata: float = 2",
    ),
    "class of a field": (
        "class B(BaseModel):\n    y: float = 1\nclass A(BaseModel):\n    x: list[B]\n"
        + _USE,
        "y: float = 1",
        "y: float = 2",
    ),
    "class of a field defined later": (
        "class A(BaseModel):\n    x: 'Optional[B]' = None\n"
        "class B(BaseModel):\n    y: float = 1\n"
        "A.model_rebuild(_types_namespace=globals())\n" + _USE,
        "y: float = 1",
        "y: float = 2",
    ),
    "member in a type": (
        _KIND + "class B(BaseModel):\n    x: list[Literal[A.X]]\n"
        "def f(n):\n    return B(x=n).x\n",
        "X = 1",
        "X = 4",
    ),
    "default that is a model": (
        "class B(BaseModel):\n    o: Any = 1\n    k: float = 1\n"
        "class A(BaseModel):\n    x: float = 1\n    b: B = B(o=object(), k=3)\n" + _USE,
        "k=3",
        "k=4",
    ),
    "totality of a typed dictionary": (
        "class B(TypedDict, total=True):\n    y: float\n"
        "class A(BaseModel):\n    x: B\n" + _USE,
        "total=True",
        "total=False",
    ),
    "closed typed dictionary": (
        "class B(TypedDict, closed=True):\n    y: float\n"
        "class A(BaseModel):\n    x: B\n" + _USE,
        "=True",
        "=False",
    ),
    "alias in the metadata of a dataclass": (
        "@dataclasses.dataclass\nclass B:\n    y: float = dataclasses.field("
        "default=1, metadata={'alias': 'p'})\n"
        "class A(BaseModel):\n    x: B\n" + _USE,
        "'p'",
        "'q'",
    ),
    "order of the variables of an alias": (
        _VARIABLES + "P = TypeAliasType('P', dict[T, V], type_params=(T, V))\n"
        "class A(BaseModel):\n    x: P[int, str]\n" + _USE,
        "=(T, V)",
        "=(V, T)",
    ),
    "discriminator": (
        "def kind(v):\n    return 'i' if v > 1 else 'f'\n"
        "class A(BaseModel):\n    x: Annotated[Union[Annotated[int, Tag('i')], "
        "Annotated[float, Tag('f')]], Discriminator(kind)]\n" + _USE,
        "v > 1",
        "v > 2",
    ),
    "constraint of an alias": (
        "P = TypeAliasType('P', Annotated[float, Field(gt=0)])\n"
        "class A(BaseModel):\n    x: list[P]\n" + _USE,
        "gt=0",
        "gt=1",
    ),
    "schema of an own constraint": (
        "class Offset:\n    def __init__(self, k):\n        self.k = k\n"
        "    def __get_pydantic_core_schema__(self, source, handler):\n"
        "        return pydantic.GetCoreSchemaHandler and "
        "__import__('pydantic_core').core_schema"
        ".no_info_after_validator_function(self.add, handler(source))\n"
        "    def add(self, v):\n        return v + self.k\n"
        "class A(BaseModel):\n    x: Annotated[float, Offset(1)]\n" + _USE,
        "Offset(1)",
        "Offset(2)",
    ),
    "type of extra fields": (
        "class A(BaseModel):\n    model_config = ConfigDict(extra='allow')\n"
        "    __pydantic_extra__: Dict[str, int]\n" + _USE,
        "int",
        "float",
    ),
    "types of a generic model": (_GENERIC, "a: T\n    b: V", "a: V\n    b: T"),
    "variables of a generic model": (_GENERIC, "[T, V]", "[V, T]"),
    "argument of a generic base": (
        _VARIABLES + "class G(BaseModel, Generic[T]):\n    x: T\n"
        "class A(G[int]):\n    pass\n" + _USE,
        "G[int]",
        "G[float]",
    ),
    "default of a type variable": (
        "T = TypeVar('T', default=float)\n"
        "class A(BaseModel, Generic[T]):\n    x: T\n" + _USE,
        "=float",
        "=int",
    ),
    "type variable without a default": (
        "T = TypeVar('T', default=float)\n"
        "class A(BaseModel, Generic[T]):\n    x: T\n" + _USE,
        "= TypeVar('T', default=float)",
        "= PlainTypeVar('T')",
    ),
    "root model": (
        "class A(RootModel[list[int]]):\n    pass\nM = A([1])\n" + _SELF,
        "[1]",
        "[2]",
    ),
    "frozen model": (
        "class A(BaseModel, frozen=True):\n    x: float = 1\n"
        "def f(n):\n    return hash(A())\n",
        "= 1",
        "= 2",
    ),
    "method of a model": (_OBJECT + "M = A()\n" + _SELF, "* 2", "* 3"),
    "method that refers to its object": (
        _OBJECT.replace("self.x", "M.x") + "M = A()\n" + _SELF,
        "* 2",
        "* 3",
    ),
    "field of a model": (_OBJECT + "M = [A(x=3)]\n" + _SELF, "x=3", "x=4"),
    "function as a field": (
        _OBJECT + "M = A(x=lambda v: v + 1)\n" + _SELF,
        "v + 1",
        "v + 2",
    ),
    "method of an instrument": (_CARRIED + _SELF, "* 2", "* 3"),
    "field of an instrument": (_CARRIED + _SELF, "k=3", "k=4"),
    "models in sets": (
        "class A(BaseModel):\n    y: int = 0\n    links: set = set()\n"
        "    __hash__ = object.__hash__\nM = A(y=5)\n"
        "for _ in range(3):\n    M = A(links={M})\n" + _SELF,
        "y=5",
        "y=6",
    ),
    "linked models": (_LINKED + _SELF, "y = 50", "y = 60"),
    # pydantic dataclasses, and other classes that pydantic validates
    "constraint of a dataclass": (
        _PYDANTIC + "x: float = Field(1, gt=0)\n" + _USE,
        "gt=0",
        "gt=1",
    ),
    "default of a pydantic dataclass": (
        _PYDANTIC + "x: float = Field(1, gt=0)\n" + _USE,
        "(1,",
        "(2,",
    ),
    "order of a pydantic dataclass": (
        _PYDANTIC + "y: float = 1\n    x: float = 1\n" + _USE,
        "y: float = 1\n    x: float = 1\n",
        "x: float = 1\n    y: float = 1\n",
    ),
    "configuration of a pydantic dataclass": (
        _PYDANTIC.replace("dataclass\n", "dataclass(config={'strict': True})\n")
        + "x: float\n"
        + _USE,
        "True",
        "False",
    ),
}
"""The edits that change fingerprints, by name: a source that defines a
function `f`, the part of it that is edited, and what replaces it."""

for _name, _source in {
    "dataclass": "@dataclasses.dataclass\nclass B:\n",
    "typed dictionary": "class B(TypedDict):\n",
    "named tuple": "class B(NamedTuple):\n",
}.items():
    _source += "    y: Annotated[float, AfterValidator(check)]\n"
    EDITS[f"validated {_name}"] = (
        _CHECK + _source + "def f(n):\n    return TypeAdapter(B)\n",
        "v + 1",
        "v + 2",
    )
    EDITS[f"field that is a {_name}"] = (
        _CHECK + _source + "class A(BaseModel):\n    x: B\n" + _USE,
        "float",
        "int",
    )

ALIKE = {
    "docstring": ('def f(d):\n    """One."""\n    return d\n', "One", "Another"),
    "docstring of a nested function": (
        'def f(d):\n    def g():\n        """One."""\n    return g\n',
        "One",
        "Another",
    ),
    "docstring of a class": (
        'class A:\n    """One."""\n    x = 1\ndef f(n):\n    return A.x\n',
        "One",
        "Another",
    ),
    "comment": ("def f(d):\n    return d  # one\n", "one", "another"),
    "description of a field": (
        "class A(BaseModel):\n    x: float = Field(1, description='one')\n" + _USE,
        "one",
        "another",
    ),
    "attribute that is not a global": (
        "values = 1\ndef f(d):\n    return d.values\n",
        "= 1",
        "= 2",
    ),
    "order of a dictionary": (
        "M = {'a': 1, 'b': 2}\n" + _SELF,
        "'a': 1, 'b': 2",
        "'b': 2, 'a': 1",
    ),
    "order of keys that are not strings": (
        "M = {1: [1], 2: [2]}\n" + _SELF,
        "1: [1], 2: [2]",
        "2: [2], 1: [1]",
    ),
    "order of a set": ("M = {3, 1, 2}\n" + _SELF, "3, 1, 2", "2, 1, 3"),
}
"""The edits that do not change fingerprints, as `EDITS`."""


STEADY = {
    "SciPy distribution": (
        "from scipy.stats import norm\ndef f(n):\n    return norm.rvs()\n"
    ),
    "function of random": "from random import gauss\ndef f(n):\n    return gauss(0, 1)\n",
    "built-in function of random": (
        "from random import random\ndef f(n):\n    return random()\n"
    ),
    "function of numpy.random": (
        "from numpy.random import normal\ndef f(n):\n    return normal()\n"
    ),
    "environment": ("from os import environ\ndef f(n):\n    return environ.get('A')\n"),
    "logger": (
        "import logging\nM = logging.getLogger('a')\n"
        "def f(n):\n    M.debug('called')\n"
    ),
    "single dispatch": (
        "@functools.singledispatch\ndef h(d):\n    return 1\n"
        "def f(n):\n    return h(n)\n"
    ),
    "memory of a function": (
        "@functools.lru_cache\ndef h(d):\n    return 1\ndef f(n):\n    return h(n)\n"
    ),
    "compiled function": (
        "import numba\n@numba.njit\ndef h(d):\n    return d + 1\n"
        "def f(n):\n    return h(n)\n"
    ),
    "study": (
        "M = Study(DesignSpace(a=Integer(1, 2)), lambda d: d, lambda d: {'v': d.a})\n"
        "def f(n):\n    M._ran = True  # (as it does if it has a store)\n"
    ),
    "cache of phases": (
        "M = PhaseCache(len)\ndef f(n):\n    M.hits += 1\n    M._memory[n] = 1\n"
    ),
}
"""Sources of functions `f` whose calls do not change their fingerprints, nor do
other sessions."""

if importlib.util.find_spec("xarray") is not None:
    _DATA = "M = xarray.Dataset({'a': ('x', [1.0, 2.0])}, attrs={'k': 1})\n"
    STEADY["dataset"] = f"import xarray\n{_DATA}def f(n):\n    return M.a.sum()\n"
    for _name, _old, _new in (
        ("values", "2.0", "3.0"),
        ("names", "'a'", "'b'"),
        ("dimensions", "'x'", "'y'"),
        ("attributes", "'k': 1", "'k': 2"),
    ):
        EDITS[f"{_name} of a dataset"] = (STEADY["dataset"], _old, _new)
    EDITS["array of a dataset"] = (
        STEADY["dataset"] + "M = M.a\n",
        "2.0",
        "3.0",
    )

if pydantic.VERSION.startswith("2.6."):
    # (which validates it as any other)
    del EDITS["closed typed dictionary"]


def define(source, shift=0):
    """Gets the function `f` that the source of a notebook defines, after some
    empty lines."""
    namespace = {"__name__": "__main__"}
    code = compile(_HEADER + "\n" * shift + source, "notebook", "exec")
    exec(code, namespace)  # pylint: disable=exec-used
    return namespace["f"]


def get_prints():
    """Gets the fingerprints of the functions of all of the sources, by name."""
    sources = {name: source for name, (source, _, _) in EDITS.items()}
    return {
        name: get_fingerprint(define(source))
        for name, source in {**sources, **STEADY}.items()
    }


class TestEdits(unittest.TestCase):
    """
    Unit tests of the edits that change fingerprints, and of those that do not.
    """

    def test_edits(self):
        """Edits of what may change results change fingerprints, and lines that
        move do not (those beyond 255 have other instructions)."""
        for name, (source, old, new) in EDITS.items():
            with self.subTest(name=name):
                self.assertIn(old, source)
                before = get_fingerprint(define(source))
                for shift in (0, 1, 300):
                    self.assertEqual(before, get_fingerprint(define(source, shift)))
                edited = define(source.replace(old, new))
                self.assertNotEqual(before, get_fingerprint(edited))

    def test_steady(self):
        """Calls of a function do not change its fingerprint by what they change
        of objects whose state is not of the study."""
        for name, source in STEADY.items():
            with self.subTest(name=name):
                function = define(source)
                before = get_fingerprint(function)
                function(1)
                self.assertEqual(before, get_fingerprint(function))

    def test_alike(self):
        """Edits that cannot change results do not change fingerprints."""
        for name, (source, old, new) in ALIKE.items():
            with self.subTest(name=name):
                self.assertIn(old, source)
                edited = define(source.replace(old, new))
                self.assertEqual(
                    get_fingerprint(define(source)), get_fingerprint(edited)
                )


if __name__ == "__main__":
    unittest.main()
