"""
Fingerprints of the definitions of trade studies (design spaces, functions,
and settings), which key persistent results so that results computed with
other definitions are not reused.

A definition (see `get_definition`) describes values as follows (the rules
of `_Describer.describe`), whether they are given (such as the design space
and functions of a study), or are referred to by functions (as globals, the
values they close over, and their defaults), or are within other values:

- By content:

  - plain values (`None`, booleans, numbers, strings, bytes, dates, times,
    durations, slices, and ranges) and their containers (lists, tuples, sets, and
    dictionaries, also as globals, such as a dictionary of instruments),
    long ones by a hash of their items;
  - paths, decimals and fractions, UUIDs, addresses of networks, URLs, and
    regular expressions, by their text;
  - types with arguments, such as `list[float]`, and aliases of types;
  - pydantic models (such as satellites and instruments), by their data;
  - the members of enumerations, by their names and values (as plain values,
    those of installed enumerations that are strings or numbers), and those of
    the study's own by their other attributes;
  - arrays and data frames (by a hash of their data, with geometries by
    their well-known binary and coordinate reference system), and
    geometries;
  - dataclasses (such as cost models), by their fields, but those whose
    metadata has `"fingerprint": False` (such as directories of caches,
    which do not change results);
  - the nodes of design spaces, by their attributes;
  - objects that describe themselves by a method `__fingerprint__()`, by
    the value that it returns, which is described in their place: designs
    (by their design space, decisions, replicate, and scenario), caches
    of satellites (by their function and namespace, not their counts of
    hits and misses, nor what they hold), and statistics (by their
    attributes, such as their column and quantile);
  - partial functions (by their function and arguments), bound methods (by
    their function and object), and functions that decorators wrap (such
    as by `functools.lru_cache`, by the wrapped function).

- By code:

  - functions, by their compiled code (which ties a definition to the
    version of Python, which it records, but not their docstrings or line
    numbers, which do not change results), the values they close over,
    their defaults, and the globals they refer to: those of functions of
    their own module or of a module of the study's own (one that is not
    installed, such as `__main__` or a module next to a notebook) are
    described by code, also as attributes of a module of the study's own
    (`helpers.score`), so that a notebook's function that calls a function
    of such a module is described as the module's copy of it is. What a
    function imports itself (`from helpers import score` within it) is
    described as the globals it refers to are, and a module of the study's
    own that it imports whole (`import helpers`) by its source;
  - the classes of the study's own modules, by the code of their methods
    (and their constants, the members of enumerations, and what pydantic
    validates by: the fields of its models and dataclasses, their
    configuration, and their validators, and the annotations of dataclasses,
    named tuples, and typed dictionaries, but no other annotations, which do
    not change results), and their objects, also those within the models of
    others (such as an instrument of the study's own of a satellite), by
    their classes and their attributes, but those that are mutable containers
    (lists, dictionaries, and sets), which are often state (such as counters
    and records of calls) rather than definitions, unless they are fields of
    a model, and what they often keep once computed (cached properties, and
    the private attributes of models, but for their defaults). Each
    class is described once, apart from the values, which refer to it by its
    name (see `_Describer.klass`).

- By name: the functions of installed modules (as globals of functions),
  classes and built-in functions (but the study's own classes), and modules
  (but the attributes of the study's own modules that functions refer to).

- By type: other objects, such as those of installed classes (a connection,
  or a lock) and those of TAT-C's classes that none of the rules above
  describe, whose state a definition takes not to change results.

- Not at all: data that functions read (such as from files) and the code of
  installed modules other than TAT-C's. Identify them, and the state of
  objects described by type that changes results, by a namespace (see
  `ResultStore` and `SatelliteCache`).

A store or a cache on disk without a namespace gives a warning of the state
that a definition leaves out of the objects that it describes (see
`warn_unseen`): the mutable containers of the study's own classes and their
objects (unless empty), the private attributes of its models that no longer
have their defaults, what these objects keep by the names of their cached
properties (whether they computed it or were given it), and the state of
objects described by type.

TAT-C is described by the source of the modules that the values depend on:
the modules that define the functions, classes, and objects of TAT-C they
refer to, the modules of TAT-C that those import (anywhere in their code,
including imports within functions), and so on, with the resource files
these modules name (such as the instrument catalog). A name imported from a
package depends on the module that defines it, not on every module of the
package, so that `from tatc.analysis import collect_observations` depends
on the module of point sampling (and those it imports), not on the other
analyses. Results computed by a study are then reused after changes to TAT-C
that cannot change them (such as to modules the study does not use), and
not after changes that can.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import abc
import copyreg
import dataclasses
import dis
import enum
import functools
import hashlib
import importlib
import importlib.util
import inspect
import json
import logging
import re
import sys
import types
from collections import Counter
from collections.abc import Callable, Iterable, Mapping, Sequence
from datetime import date, datetime, time, timedelta
from decimal import Decimal
from fractions import Fraction
from ipaddress import (
    IPv4Address,
    IPv4Interface,
    IPv4Network,
    IPv6Address,
    IPv6Interface,
    IPv6Network,
)
from pathlib import Path, PurePath
from typing import Any, get_args, get_origin, get_type_hints
from uuid import UUID

import numpy as np
import pandas as pd
import shapely
import typing_extensions
from pydantic import BaseModel, networks
from pydantic.dataclasses import is_pydantic_dataclass, rebuild_dataclass
from pydantic.fields import FieldInfo, ModelPrivateAttr
from pydantic_core import MultiHostUrl, PydanticUndefined, Url

from .._core.warnings import warn as _warn
from .hashing import canonical, digest
from .nodes import Node
from .sources import (
    _ROOT,
    _is_tatc_module,
    _is_own_file,
    _is_own_module,
    _find_submodule,
    _import,
    _global_names,
    _imported_names,
    _module_files,
    _get_dependencies,
    _hash,
)

if sys.version_info >= (3, 14):
    import annotationlib

_MAX_DEPTH = 24
"""The deepest nesting described, beyond which values are described by type."""

_MAX_ITEMS = 1000
"""The most items of a container described one by one, rather than by a hash
of their descriptions."""

_ANNOTATE = ("__annotate__", "__annotate_func__")
"""The functions of classes that compute annotations (from Python 3.14). They
close over all that their class defines, such as the number of its line, and
what pydantic keeps of it, which differs in every process."""

_LINE = "__firstlineno__"
"""The name that a class gives the number of its line (from Python 3.13)."""

_MUTABLE = (list, dict, set, bytearray)
"""The mutable containers, which are often the state of a class or an object
rather than its definition."""

_KEPT = ("model_computed_fields", "model_config", "model_fields")
"""The members of pydantic models that are their configuration and (in some
versions of pydantic) their fields, which are described on their own."""

_GENERATORS = ("enum", "pydantic")
"""The installed packages that add functions of theirs to the classes that they
make, which are described by name."""

_GIVEN = ("_attitude",)
"""The private attributes of TAT-C's models that they are given (see
`Instrument.bind_attitude`), rather than compute."""

_ANNOTATORS = (
    "annotated_types",
    "annotationlib",
    "pydantic",
    "pydantic_core",
    "typing",
    "typing_extensions",
)
"""The installed packages whose objects within annotations are described by
their attributes, such as the constraints and validators of pydantic."""

_REFERRED = (
    "__value__",
    "__supertype__",
    "__bound__",
    "__constraints__",
    "__default__",
    "__type_params__",
)
"""The attributes by which types refer to others: those of aliases, new types,
and type variables."""

_VARIABLES = ("ParamSpec", "TypeVar", "TypeVarTuple")
"""The types of type variables, which are told apart by their names."""

_TEXTUAL = (
    PurePath,
    Decimal,
    Fraction,
    UUID,
    IPv4Address,
    IPv4Interface,
    IPv4Network,
    IPv6Address,
    IPv6Interface,
    IPv6Network,
    Url,
    MultiHostUrl,
    # (the bases of URLs in later versions of pydantic)
    *(
        getattr(networks, name)
        for name in ("_BaseUrl", "_BaseMultiHostUrl")
        if hasattr(networks, name)
    ),
)
"""The types of values that their text gives in full."""

_NO_DEFAULT = getattr(typing_extensions, "NoDefault", None)
"""The default of type variables without one (`None` is a default)."""

_DOCUMENTATION = (
    "deprecated",
    "description",
    "examples",
    "field_title_generator",
    "json_schema_extra",
    "repr",
    "title",
    "wrapped_property",
)
"""The settings of pydantic that document a field or a model, and do not change
the values that it takes, or are described otherwise."""


def _type(value: Any) -> dict:
    kind = type(value)
    return {"type": f"{kind.__module__}.{kind.__qualname__}"}


def _name(value: Any) -> str:
    return f"{getattr(value, '__module__', None)}.{value.__qualname__}"


def _is_dataclass(value: Any) -> bool:
    """Whether a value is an instance of a dataclass (such as a cost model)."""
    return dataclasses.is_dataclass(value) and not isinstance(value, type)


def _has_fingerprint(value: Any) -> bool:
    """
    Whether a value is an object that describes itself (by a method
    `__fingerprint__`, see `_Describer.fingerprinted`), not a class.
    """
    return callable(getattr(type(value), "__fingerprint__", None))


def _is_own_class(value: Any) -> bool:
    """Whether a value is a class of the study's own (see `_is_own_module`)."""
    return (
        isinstance(value, type)
        and not _is_type_form(value)
        and _is_own_module(value.__module__)
    )


def _is_type_form(value: Any) -> bool:
    """
    Whether a value is a type with arguments (such as `list[float]`, which
    Python 3.10 takes as a class) or an alias of a type, not a class.
    """
    origin = get_origin(value)
    return (origin is not None and origin is not value) or _is_alias(value)


def _is_alias(value: Any) -> bool:
    """Whether a value is an alias of a type (as by a `type` statement)."""
    return type(value).__name__ == "TypeAliasType"


def _is_own_object(value: Any) -> bool:
    """Whether a value is an object of a class of the study's own."""
    return _is_own_module(type(value).__module__)


def _is_member(value: Any) -> bool:
    """
    Whether a value is a member of an enumeration, but those of installed
    enumerations that are also plain values (such as strings), which are
    described as such.
    """
    return isinstance(value, enum.Enum) and (
        _is_own_object(value) or not isinstance(value, _PLAIN)
    )


def _get_attributes(member: enum.Enum) -> dict[str, Any]:
    """Gets the attributes of a member of an enumeration, but those that Python
    gives it (such as its name and value)."""
    return {
        name: attribute
        for name, attribute in vars(member).items()
        if not (name.startswith("_") and name.endswith("_"))
    }


def _has_state(value: Any) -> bool:
    """
    Whether a value that is described by its type may have a state that
    changes results: one of an installed class (not of TAT-C's, whose state
    does not) that has attributes, or that can be copied by its contents (as
    a random generator, not a lock or a connection), and that is not one of
    the objects that its module defines (such as `scipy.stats.norm` or
    `numpy.sqrt`), nor a logger or the type of an annotation.
    """
    kind = type(value)
    if _is_tatc_module(kind.__module__) or kind.__module__ == "typing":
        return False
    if isinstance(value, (logging.Logger, types.GenericAlias)):
        return False
    if value is dataclasses.MISSING:  # (a sentinel of Python's from 3.15)
        return False
    module = sys.modules.get(kind.__module__)
    if any(value is named for named in vars(module).values()) if module else False:
        return False
    if getattr(value, "__dict__", None):
        return True
    return (
        any(getattr(base, "__slots__", ()) for base in kind.__mro__)
        or kind.__reduce__ is not object.__reduce__
        or kind in copyreg.dispatch_table
    )


def _wrapped(value: Any) -> types.FunctionType | None:
    """
    Gets the function that a decorator wraps (such as `functools.lru_cache`,
    or another of `functools.wraps`), if a value is such a wrapper.
    """
    if isinstance(value, (types.FunctionType, type)) or not callable(value):
        return None
    function = getattr(value, "__wrapped__", None)
    return function if isinstance(function, types.FunctionType) else None


def _hash_column(column: pd.Series) -> bytes:
    """
    Gets the hashes of the values of a column (geometries by their
    well-known binary, which is exact).
    """
    if str(column.dtype) == "geometry":
        return b"".join(
            hashlib.sha1(b"" if wkb is None else wkb).digest()
            for wkb in shapely.to_wkb(np.asarray(column, dtype=object))
        )
    try:
        return pd.util.hash_pandas_object(column, index=False).to_numpy().tobytes()
    except TypeError:  # such as of unhashable objects
        return "\x1f".join(repr(item) for item in column.tolist()).encode()


def _dtype(column: pd.Series) -> str:
    """Gets the type of a column (of geometries, with their coordinate
    reference system)."""
    dtype = str(column.dtype)
    return f"{dtype} {column.array.crs}" if dtype == "geometry" else dtype


def _frame(value: pd.DataFrame | pd.Series) -> dict:
    """
    Describes a data frame (or series) by its columns, types, and shape, and
    a hash of its index and values.
    """
    frame = value.to_frame() if isinstance(value, pd.Series) else value
    hasher = hashlib.sha1()
    hasher.update(pd.util.hash_pandas_object(frame.index).to_numpy().tobytes())
    for i in range(frame.shape[1]):
        hasher.update(_hash_column(frame.iloc[:, i]))
    return {
        **_type(value),
        "columns": [str(column) for column in frame.columns],
        "types": [_dtype(frame.iloc[:, i]) for i in range(frame.shape[1])],
        "index": str(frame.index.dtype),
        "shape": list(value.shape),
        "data": hasher.hexdigest(),
    }


def _text(value: Any) -> str:
    """Gets the representation of a value (such as a type), but the addresses
    of objects, which differ in every process."""
    return re.sub(r" at 0x[0-9a-fA-F]+", "", repr(value))


def _settings(value: Any) -> dict[str, Any]:
    """
    Gets the attributes of an object of pydantic or of an annotation (such as
    a constraint, a field, or a type alias) that change the values it takes,
    but those that are not set.
    """
    names = [*_REFERRED, *getattr(value, "__dict__", ())]
    for base in type(value).__mro__:
        slots = vars(base).get("__slots__", ())
        names.extend([slots] if isinstance(slots, str) else slots)
    found = {}
    for name in names:
        if name in _DOCUMENTATION or (name.startswith("_") and name not in _REFERRED):
            continue
        try:
            setting = getattr(value, name, PydanticUndefined)
        except Exception:  # pylint: disable=broad-exception-caught
            continue  # (of an alias of a type that is not defined)
        if setting is PydanticUndefined or setting is _NO_DEFAULT:
            continue
        if setting is not None or name == "__default__":
            found[name] = setting
    if type(value).__name__ in _VARIABLES:
        found["__name__"] = value.__name__
    return found


def _is_incomplete(value: Any) -> bool:
    """Whether a value is a pydantic model or dataclass that refers to classes
    that were not defined when it was, and has not been completed since."""
    return _is_own_class(value) and not getattr(value, "__pydantic_complete__", True)


def _complete(cls: type, names: dict[str, Any] | None = None) -> bool:
    """
    Completes a pydantic model or dataclass that is not complete, as pydantic
    does when it is first used: by the names of its own module and, if given,
    those that a function which uses it closes over. Returns whether it is.
    """
    rebuild = (
        cls.model_rebuild
        if issubclass(cls, BaseModel)
        else functools.partial(rebuild_dataclass, cls)
    )
    if names is not None:
        # (some versions of pydantic take these instead of those of the module)
        module = sys.modules.get(cls.__module__)
        names = {**(vars(module) if module else {}), **names}
    try:
        # (not by the names of this function)
        rebuild(raise_errors=False, _parent_namespace_depth=0, _types_namespace=names)
    except Exception:  # pylint: disable=broad-exception-caught
        pass  # as the study finds when it uses the class
    return not _is_incomplete(cls)


def _get_fields(cls: type) -> dict[str, Any]:
    """
    Gets the fields (and private attributes) of a pydantic model or dataclass,
    or none for other classes. One that refers to classes defined after it is
    completed first (see `_complete`), so that its fields are the same before
    and after it is first used.
    """
    model = issubclass(cls, BaseModel)
    if not model and not is_pydantic_dataclass(cls):
        return {}
    if _is_incomplete(cls):
        _complete(cls)
    if model:
        return {**cls.model_fields, **cls.__private_attributes__}
    return dict(getattr(cls, "__pydantic_fields__"))


def _get_values(value: BaseModel) -> dict[str, Any]:
    """
    Gets the values of the fields of a pydantic model by name, but those that
    it does not have (as one made by `model_construct` may not).
    """
    return {
        name: vars(value)[name]
        for name in type(value).model_fields
        if name in vars(value)
    }


def _has_sets(value: Any, visited: set[int] | None = None) -> bool:
    """
    Whether a value is or holds a set, whose items the data of a pydantic model
    gives in an order that differs in every process (but in the values already
    `visited`, by identity).
    """
    if isinstance(value, (set, frozenset)):
        return True
    if isinstance(value, BaseModel):
        items: Iterable[Any] = [
            *_get_values(value).values(),
            *(value.model_extra or {}).values(),
        ]
    elif isinstance(value, dict):
        items = value.values()
    elif isinstance(value, (list, tuple)):
        items = value
    elif _is_dataclass(value):
        items = [getattr(value, f.name, None) for f in dataclasses.fields(value)]
    else:
        return False
    visited = set() if visited is None else visited
    if id(value) in visited:
        return False
    visited.add(id(value))
    return any(_has_sets(item, visited) for item in items)


def _is_default(value: Any, private: ModelPrivateAttr) -> bool:
    """Whether the value of a private attribute of a pydantic model is its
    default, as far as that is known without calling the study's functions."""
    default = private.default
    return value is default or (
        type(value) is type(default) and _is_constant(default) and value == default
    )


def _name_of(value: Any) -> str:
    """Gets the name of a class, or of an alias of a type."""
    return getattr(value, "__qualname__", None) or value.__name__


def _is_decorated(member: Any) -> bool:
    """Whether a member of a class is a function (or property) that pydantic
    decorates, such as a validator, of a class that is not pydantic's."""
    return type(member).__name__ == "PydanticDescriptorProxy"


def _is_named_tuple(cls: type) -> bool:
    """Whether a class is a named tuple."""
    return issubclass(cls, tuple) and hasattr(cls, "_fields")


def _is_kept(cls: type, name: str) -> bool:
    """
    Whether a member of a class is not the study's own: what Python keeps of
    abstract classes and named tuples, and pydantic of its models (see `_KEPT`).
    """
    return (
        name.startswith("__")
        or (name == "_abc_impl" and isinstance(cls, abc.ABCMeta))
        or (name == "_field_defaults" and _is_named_tuple(cls))
        or (name in _KEPT and issubclass(cls, BaseModel))
    )


def _get_annotations(cls: type) -> dict[str, Any]:
    """
    Gets the annotations by which pydantic validates a class that is not its
    own: a dataclass, a named tuple, or a typed dictionary (none for others).
    """
    if not (
        dataclasses.is_dataclass(cls)
        or hasattr(cls, "__required_keys__")
        or _is_named_tuple(cls)
    ):
        return {}
    return _evaluate_annotations(cls)


def _evaluate_annotations(cls: type) -> dict[str, Any]:
    """Gets the annotations of a class, or their text if they refer to what is
    not defined in its module (such as to classes that a function defines)."""
    try:
        return get_type_hints(cls, include_extras=True)
    except Exception:  # pylint: disable=broad-exception-caught
        return _get_own_annotations(cls)


def _get_own_annotations(cls: type) -> dict[str, Any]:
    """Gets the annotations of a class, but those of its bases, as given."""
    try:
        return dict(inspect.get_annotations(cls))
    except Exception:  # pylint: disable=broad-exception-caught
        pass  # (from Python 3.14, of which some refer to what is not defined)
    if sys.version_info >= (3, 14):
        try:
            return annotationlib.get_annotations(
                cls, format=annotationlib.Format.FORWARDREF
            )
        except Exception:  # pylint: disable=broad-exception-caught
            pass
    return {}


def _get_extra(cls: type) -> Any:
    """Gets the annotation of a pydantic model by which it validates the fields
    that it does not declare, if it has one of its own (or `None`)."""
    name = "__pydantic_extra__"
    own = _get_own_annotations(cls)
    if name not in own:
        return None
    # (evaluated alone, as others of a model may not be)
    alone = {"__annotations__": {name: own[name]}, "__module__": cls.__module__}
    return _evaluate_annotations(type(cls.__name__, (), alone)).get(name)


def _has_contents(cell: Any) -> bool:
    try:
        cell.cell_contents
    except ValueError:  # an empty cell
        return False
    return True


def _attribute(module: types.ModuleType, chain: tuple[str, ...]) -> tuple[str, Any]:
    """
    Gets the value that a chain of attributes of a module reaches, through
    its submodules (stopping at the first value that is not a module), and
    the path to it, or `("", None)` if there is none.
    """
    value: Any = module
    path = []
    for name in chain:
        if not isinstance(value, types.ModuleType):
            break
        if not hasattr(value, name):
            return "", None
        value = getattr(value, name)
        path.append(name)
    return ".".join(path), value


_PLAIN = (type(None), bool, int, float, str, bytes, date, time, timedelta, np.generic)


def _is_constant(value: Any, depth: int = 0) -> bool:
    """
    Whether a value is a constant: a number, string, date or time, member of
    an enumeration, or a (small) tuple or frozen set of them. Mutable
    containers (lists, dictionaries, and sets) are not constants: as
    attributes of classes, they are often state (such as registries) rather
    than definitions.
    """
    if isinstance(value, (*_PLAIN, enum.Enum)):
        return True
    if depth > 3:
        return False
    if isinstance(value, (tuple, frozenset)):
        return len(value) <= _MAX_ITEMS and all(
            _is_constant(v, depth + 1) for v in value
        )
    return False


class _Describer:
    """
    Describes values as plain data (see the module, and `_RULES`), noting
    the modules of the package that they depend on.
    """

    def __init__(self, names: Mapping[int, str] | None = None):
        self.modules: set[str] = set()
        """The modules of the package that the described values refer to."""
        self.unseen: dict[str, None] = {}
        """What of the described values has a state that their descriptions
        leave out (see `warn_unseen`), each once, in order."""
        self.completed = False
        """Whether a class was completed after it was found, and may have been
        described before it was (see `complete`)."""
        self.named: list[Any] = []
        """The classes of the study's own (and aliases of types) that the
        described values refer to, each once, in order."""
        self.known: set[int] = set()
        """The identities of these."""
        self.names = names or {}
        """The names by which descriptions refer to these, by identity, of
        those that are not known by their own (see `_tell_apart`)."""
        self.models: list[BaseModel] | None = None
        """The pydantic models that are being described together (see
        `model`), each once, in order, if any."""
        self.places: dict[int, int] = {}
        """The places of these in their order, by identity."""

    def note(self, module: Any) -> None:
        """Notes a module that a value refers to (if it is of the package)."""
        if _is_tatc_module(module):
            self.modules.add(module)

    def describe(self, value: Any, depth: int = 0, seen: set | None = None) -> Any:
        """
        Describes a value as plain data, by the first rule that it matches
        (see `_RULES`), or by its type if none does.
        """
        seen = set() if seen is None else seen
        rule = _find_rule(value) if depth <= _MAX_DEPTH else None
        if rule is not None:
            return rule(self, value, depth, seen)
        if depth > _MAX_DEPTH or _has_state(value):
            self.unseen[_type(value)["type"]] = None
        self.note(type(value).__module__)
        return _type(value)

    def name(self, value: Any) -> str:
        """
        Names a class (or an alias of a type), which is described apart (see
        `describe_named`).
        """
        if id(value) not in self.known:
            self.known.add(id(value))
            self.named.append(value)
        return self.names.get(id(value)) or _name_of(value)

    def describe_named(self) -> list[dict]:
        """
        Describes the classes (and aliases of types) that the described values
        refer to, and those that these refer to in turn, each once (in the
        order of `named`). However they refer to one another, each is described
        from its own members only, so that neither the number of paths to it
        nor their order matters.
        """
        found = []
        for value in self.named:  # (more are added as these are described)
            found.append(
                self.class_of(value)
                if isinstance(value, type)
                else {
                    name: self.annotation(setting, 0, set())
                    for name, setting in _settings(value).items()
                }
            )
        return found

    def noted(self, module: Any, description: Any) -> Any:
        """Notes a module (see `note`), and gives a description."""
        self.note(module)
        return description

    # the rules of descriptions that are more than one expression (see `_RULES`)

    def dataclass(self, value: Any, depth: int, seen: set) -> dict:
        """
        Describes a dataclass by its fields (but those whose metadata has
        `"fingerprint": False`), and its class, if of the study's own.
        """
        self.note(type(value).__module__)
        described = {
            **_type(value),
            **{
                item.name: self.describe(getattr(value, item.name), depth + 1, seen)
                for item in dataclasses.fields(value)
                if item.metadata.get("fingerprint", True)
            },
        }
        if _is_own_module(type(value).__module__):
            described["class"] = self.klass(type(value))
        return described

    def fingerprinted(self, value: Any, depth: int, seen: set) -> dict:
        """
        Describes an object by the value that its method `__fingerprint__()`
        returns (such as a design by its design space and decisions), which
        identifies what of it changes results.
        """
        self.note(type(value).__module__)
        if id(value) in seen:
            return {**_type(value), "recursive": True}
        seen = seen | {id(value)}
        return {
            **_type(value),
            "fingerprint": self.describe(value.__fingerprint__(), depth + 1, seen),
        }

    def sequence(self, value: list | tuple, depth: int, seen: set) -> Any:
        """Describes a list or tuple by its items (or their hash, if many)."""
        return self.items(value, [self.describe(v, depth + 1, seen) for v in value])

    @staticmethod
    def items(value: Any, described: Any) -> Any:
        """Gets the description of a container by those of its items, or, if
        they are many, by its type, its length, and a hash of them."""
        if len(value) <= _MAX_ITEMS:
            return described
        return {
            **_type(value),
            "length": len(value),
            "data": digest(canonical(described)),
        }

    def array(self, value: np.ndarray, depth: int, seen: set) -> dict:
        """
        Describes an array by its type, shape, and a hash of its data (of the
        descriptions of its items, if they are objects).
        """
        if value.dtype == object:
            items = [self.describe(v, depth + 1, seen) for v in value.ravel()]
            data = digest(canonical(items))
        else:
            data = hashlib.sha1(np.ascontiguousarray(value).tobytes()).hexdigest()
        return {"array": str(value.dtype), "shape": list(value.shape), "data": data}

    def scalar(self, value: np.generic, depth: int, seen: set) -> Any:
        """Describes a numpy scalar as Python's, or, if there is none (such as
        of nanoseconds), by its type and text."""
        item = value.item()
        if isinstance(item, np.generic) or isinstance(
            value, (np.datetime64, np.timedelta64)
        ):
            return {**_type(value), "value": str(value)}
        return self.describe(item, depth, seen)

    def collection(self, value: set | frozenset, depth: int, seen: set) -> Any:
        """
        Describes a set by its sorted items (or their hash, if many). As the
        order of a set differs between processes, each item is described apart
        (see `apart`).
        """
        described = [self.apart(v, depth + 1, seen) for v in value]
        return self.items(value, sorted(described, key=canonical))

    def apart(self, value: Any, depth: int, seen: set) -> Any:
        """
        Describes a value apart from the models that are being described, whose
        places are numbered in the order in which they are found (see `model`),
        so that its description is the same in whichever order it is found.
        """
        models, self.models = self.models, None
        places, self.places = self.places, {}
        described = self.describe(value, depth, seen)
        self.models, self.places = models, places
        return described

    def mapping(self, value: dict, depth: int, seen: set) -> Any:
        """
        Describes a dictionary by its items (sorted pairs, if its keys are
        not strings), or their hash, if many. The items are described in the
        order of their keys, not their own, by which the models that they refer
        to would be numbered (see `model`), but those of keys of the same
        description, which have no such order, apart (see `apart`).
        """
        if all(isinstance(key, str) for key in value):
            described: Any = {
                key: self.describe(item, depth + 1, seen)
                for key, item in sorted(value.items(), key=lambda pair: pair[0])
            }
        else:
            keys = [self.apart(key, depth + 1, seen) for key in value]
            texts = [canonical(key) for key in keys]
            same = Counter(texts)
            pairs = [
                [
                    key,
                    (self.describe if same[text] == 1 else self.apart)(
                        item, depth + 1, seen
                    ),
                ]
                for text, key, item in sorted(
                    zip(texts, keys, value.values()), key=lambda pair: pair[0]
                )
            ]
            described = sorted(pairs, key=canonical)
        return self.items(value, described)

    def member(self, value: enum.Enum, depth: int, seen: set) -> dict:
        """
        Describes a member of an enumeration by its name and value, and its
        class, if of the study's own.
        """
        self.note(type(value).__module__)
        described = {
            **_type(value),
            "name": value.name,
            "value": self.describe(value.value, depth + 1, seen),
        }
        if _is_own_object(value):
            described["class"] = self.klass(type(value))
        return described

    def model(self, value: BaseModel, depth: int, seen: set) -> dict:
        """
        Describes a pydantic model by its data, and the objects of the study's
        own classes within it (see `own_objects`), if any, or by its fields if
        there is no JSON of its data (such as of a function), or not the same
        in every process (see `_has_sets`). One of the study's own classes is
        described by its class and its fields, as its data may leave some out.
        The models that it refers to by its fields, and those that these refer
        to in turn, are described with it, each once, by their places in the
        order in which they are found, each as deep as this one, so that neither
        how deep they are nested nor the number of paths to them matters (but
        within sets, whose items are described apart, see `apart`).
        """
        self.note(type(value).__module__)
        if not _is_own_object(value) and not _has_sets(value):
            try:
                data = value.model_dump(mode="json")
            except Exception:  # pylint: disable=broad-exception-caught
                pass
            else:
                own = self.own_objects(value, depth, seen)
                # (a key that is not the name of a field)
                return {
                    **_type(value),
                    **data,
                    **({"own objects": own} if own else {}),
                }
        if id(value) in seen:
            return {**_type(value), "recursive": True}
        if self.models is not None:
            if id(value) not in self.places:
                self.places[id(value)] = len(self.models)
                self.models.append(value)
            return {**_type(value), "model": self.places[id(value)]}
        self.models, self.places = [value], {id(value): 0}
        # (more are added as these are described)
        described, *others = [
            self.model_of(model, depth, seen) for model in self.models
        ]
        self.models, self.places = None, {}
        return {
            **described,
            **({"models": self.items(others, others)} if others else {}),
        }

    def model_of(self, value: BaseModel, depth: int, seen: set) -> dict:
        """Describes a pydantic model by its fields, and, if it is of the
        study's own, its class and private attributes."""
        self.note(type(value).__module__)
        described = _type(value)
        fields = {**_get_values(value), **(value.model_extra or {})}
        if _is_own_object(value):
            described["class"] = self.klass(type(value))
            fields.update(self.private(value))
        attributes = self.describe(fields, depth + 1, seen | {id(value)})
        return {**described, "attributes": attributes}

    def private(self, value: BaseModel) -> dict[str, Any]:
        """
        Gets the private attributes of a model of the study's own that its
        description includes: those that it is given (see `_GIVEN`). Others
        are often its state, such as what a method computes when it is first
        called, or counts, and are noted as unseen if they do not have their
        defaults (which describe its class), but those that TAT-C declares.
        """
        kept = {}
        cls = type(value)
        for name, attribute in (value.__pydantic_private__ or {}).items():
            if name in _GIVEN:
                kept[name] = attribute
            elif isinstance(attribute, _MUTABLE):
                self.without_state(value, {name: attribute})
            elif not _is_default(
                attribute, cls.__private_attributes__[name]
            ) and not any(
                name in getattr(base, "__private_attributes__", ())
                for base in cls.__mro__
                if _is_tatc_module(base.__module__)
            ):
                self.unseen[f"{cls.__qualname__}.{name} (a private attribute)"] = None
        return kept

    def own_objects(self, value: Any, depth: int, seen: set) -> list:
        """
        Describes the objects of the study's own classes within the fields of
        a model (and their containers). The data of the model has neither
        their methods nor the fields that they add to those of the class that
        the model declares.
        """
        if _is_own_object(value):
            return [self.describe(value, depth + 1, seen)]
        items: Iterable[Any] = ()
        if isinstance(value, BaseModel):
            items = list(_get_values(value).values())
        elif isinstance(value, dict):
            # (in an order that is not that of its items, as `mapping` does)
            pairs = sorted(
                value.items(), key=lambda pair: canonical(self.apart(pair[0], 0, seen))
            )
            items = [item for pair in pairs for item in pair]
        elif isinstance(value, (list, tuple, set, frozenset)):
            items = value
        found = [own for item in items for own in self.own_objects(item, depth, seen)]
        return (
            sorted(found, key=canonical)
            if isinstance(items, (set, frozenset))
            else found
        )

    def node(self, value: Node, depth: int, seen: set) -> dict:
        """Describes a node of a design space by its attributes."""
        self.note(type(value).__module__)
        if id(value) in seen:
            return {**_type(value), "recursive": True}
        seen = seen | {id(value)}
        return {
            **_type(value),
            **{
                name: self.describe(attribute, depth + 1, seen)
                for name, attribute in sorted(vars(value).items())
            },
        }

    def code(
        self, code: types.CodeType, depth: int, seen: set, doc: str | None = None
    ) -> dict:
        """
        Describes compiled code by its instructions, constants, and names (not
        its file or line numbers, which change as code moves, nor the
        docstring `doc` of its function, which does not change results). The
        constants include the small integers that some versions of Python
        load by an instruction of their own (`LOAD_SMALL_INT`, from 3.14)
        rather than from the constants of the code, so that the constants of
        code are its literals in every version.
        """
        if _LINE in code.co_names:
            return self.class_body(code, depth, seen)
        constants = list(code.co_consts)
        if doc is not None and constants and constants[0] == doc:
            constants = constants[1:]
        constants.extend(
            instruction.argval
            for instruction in dis.get_instructions(code)
            if instruction.opname == "LOAD_SMALL_INT"
        )
        return {
            "code": code.co_code.hex(),
            "constants": [self.describe(c, depth + 1, seen) for c in constants],
            "names": list(code.co_names),
        }

    def class_body(self, code: types.CodeType, depth: int, seen: set) -> dict:
        """
        Describes the compiled code of a class that a function defines (as
        `code` does others), but the number of its line, which it stores
        (from Python 3.13). As the bytes of its instructions depend on that
        number, it is described by their names and arguments.
        """
        steps: list[str] = []
        constants: list[Any] = []
        instructions = [
            instruction
            for instruction in dis.get_instructions(code)
            if instruction.opname != "EXTENDED_ARG"
        ]
        for instruction, following in zip(instructions, [*instructions[1:], None]):
            if _LINE in (instruction.argval, following and following.argval):
                continue  # (the number, and the instruction that stores it)
            if (
                instruction.opcode in dis.hasconst
                or instruction.opname == "LOAD_SMALL_INT"
            ):
                steps.append("constant")
                constants.append(instruction.argval)
            else:
                steps.append(f"{instruction.opname} {instruction.argval}")
        return {
            "code": digest(canonical(steps)),
            "constants": [self.describe(c, depth + 1, seen) for c in constants],
            "names": [name for name in code.co_names if name != _LINE],
        }

    def function(self, function: types.FunctionType, depth: int, seen: set) -> dict:
        """
        Describes a function: its code, the values it closes over, its
        defaults, the globals it refers to (see `reference`), and what it
        imports itself (see `imported`), if anything.
        """
        self.note(function.__module__)
        if id(function) in seen:
            return {"function": function.__qualname__, "recursive": True}
        seen = seen | {id(function)}
        cells = {
            name: cell.cell_contents
            for name, cell in zip(
                function.__code__.co_freevars, function.__closure__ or ()
            )
            if _has_contents(cell)
        }
        self.complete(cells)
        closure = {
            name: self.describe(value, depth + 1, seen) for name, value in cells.items()
        }
        referenced = {
            name: self.reference(
                function.__globals__[name], function.__module__, chains, depth, seen
            )
            for name, chains in _global_names(function.__code__).items()
            if name in function.__globals__
        }
        imports = self.imported(function, depth, seen)
        return {
            "function": function.__qualname__,
            **self.code(function.__code__, depth, seen, function.__doc__),
            "closure": closure,
            "defaults": self.describe(function.__defaults__, depth + 1, seen),
            "keyword defaults": self.describe(function.__kwdefaults__, depth + 1, seen),
            "globals": referenced,
            **({"imports": imports} if imports else {}),
        }

    def complete(self, names: dict[str, Any]) -> None:
        """
        Completes the pydantic classes among the values that a function closes
        over by the names of the others (see `_complete`), as pydantic does once
        the function uses them: such as those that another function defines,
        which refer to classes that it defines after them.
        """
        for value in names.values():
            if _is_incomplete(value) and _complete(value, names):
                # (which may have been described before this function)
                self.completed = self.completed or id(value) in self.known

    def imported(self, function: types.FunctionType, depth: int, seen: set) -> dict:
        """
        Describes what a function imports itself (rather than its module) from
        TAT-C and the study's own modules, by module: the names it imports, as
        the globals it refers to (see `reference`), and the modules that it
        imports whole, those of the study's own by their source.
        """
        found: dict[str, Any] = {}
        for name, level, names in _imported_names(function.__code__):
            if level:
                try:
                    name = importlib.util.resolve_name(
                        "." * level + name, function.__globals__.get("__package__")
                    )
                except ImportError:
                    continue
            module = _import(name)
            if module is None:
                continue
            described = found.setdefault(name, {})
            if not names or "*" in names:
                described["module"] = self.source(module)
            for attribute in names:
                if not hasattr(module, attribute):
                    # a submodule that is not loaded yet, described as it is
                    # once the function loads it
                    spec = _find_submodule(module, attribute)
                    if spec is not None:
                        file = spec.origin if spec.has_location else None
                        described[attribute] = self.source_file(spec.name, file)
                        continue
                value = getattr(module, attribute, None)
                described[attribute] = (
                    self.source(value)
                    if isinstance(value, types.ModuleType)
                    else self.reference(value, function.__module__, (), depth, seen)
                )
        return found

    def source(self, module: types.ModuleType) -> dict:
        """Describes a module that a function imports whole: by its name, and,
        if it is of the study's own, its source (as code)."""
        return self.source_file(module.__name__, getattr(module, "__file__", None))

    def source_file(self, name: str, file: str | None) -> dict:
        """Describes a module as `source` does, by its name and its file (if
        any), whether or not it is loaded."""
        self.note(name)
        described: dict[str, Any] = {"module": name}
        if file and not _is_tatc_module(name) and _is_own_file(file):
            described["source"] = {
                "code": _hash(Path(file)),
                "constants": [],
                "names": [],
            }
        return described

    def reference(
        self,
        value: Any,
        module: str,
        chains: Iterable[tuple[str, ...]],
        depth: int,
        seen: set,
    ) -> Any:
        """
        Describes a global that a function of a module refers to: a function
        of another module (or one that a decorator wraps) by its name, unless
        it is of a module of the study's own, a module of the study's own by
        the attributes of it that the function refers to (by their `chains`,
        see `_global_names`), and other values as any other (see `describe`).
        """
        function = _wrapped(value) or value
        if (
            isinstance(function, types.FunctionType)
            and function.__module__ != module
            and not _is_own_module(function.__module__)
        ):
            self.note(function.__module__)
            return {"name": _name(function)}
        if isinstance(value, types.ModuleType) and _is_own_module(value.__name__):
            attributes = {}
            for chain in sorted(chains):
                path, reached = _attribute(value, chain)
                if path:
                    attributes[path] = self.reference(
                        reached, value.__name__, (), depth + 1, seen
                    )
            return {"module": value.__name__, "attributes": attributes}
        return self.describe(value, depth + 1, seen)

    def method(self, value: types.MethodType, depth: int, seen: set) -> dict:
        """Describes a bound method by its function and its object."""
        return {
            "method": self.describe(value.__func__, depth + 1, seen),
            "self": self.describe(value.__self__, depth + 1, seen),
        }

    def partial(self, value: functools.partial, depth: int, seen: set) -> dict:
        """Describes a partial function by its function and arguments."""
        return {
            "partial": self.describe(value.func, depth + 1, seen),
            "arguments": self.describe(value.args, depth + 1, seen),
            "keywords": self.describe(value.keywords, depth + 1, seen),
        }

    def wrapper(self, value: Any, depth: int, seen: set) -> dict:
        """Describes a decorator's wrapper by its type and wrapped function."""
        self.note(type(value).__module__)
        return {
            **_type(value),
            "wrapped": self.describe(_wrapped(value), depth + 1, seen),
        }

    def klass(self, cls: type, *_: Any) -> dict:
        """
        Describes a class of the study's own (see `_is_own_module`) by its
        name, and its definition once, apart (see `class_of`).
        """
        return {"class": self.name(cls)}

    def class_of(self, cls: type) -> dict:
        """
        Describes the definition of a class of the study's own: its bases
        (other than `object`), and members (see `member_of`), the values of an
        enumeration, and, of a pydantic model or dataclass, its fields (see
        `field`), which it does not keep among its members, its configuration,
        and its validators.
        Other dataclasses, named tuples, and typed dictionaries, which pydantic
        validates by their annotations, are described by these, too.
        """
        depth, seen = 0, set[int]()
        fields = _get_fields(cls)
        annotations = {} if fields else _get_annotations(cls)
        members: dict[str, Any] = {}
        # (some versions of Python keep these among the members of the class)
        values = cls.__members__ if issubclass(cls, enum.Enum) else {}
        for name, member in sorted(vars(cls).items()):
            if name not in _ANNOTATE and name not in values:
                members.update(self.member_of(cls, name, member, depth, seen))
        described: dict[str, Any] = {
            "bases": [
                self.describe(base, depth + 1, seen)
                for base in cls.__bases__
                if base is not object
            ],
            "members": members,
        }
        if values:
            described["values"] = {
                name: self.describe(member.value, depth + 1, seen)
                for name, member in values.items()
            }
            attributes = {
                name: self.describe(kept, depth + 1, seen)
                for name, member in values.items()
                if (kept := self.without_state(member, _get_attributes(member)))
            }
            if attributes:
                described["attributes"] = attributes
        if fields:
            described["fields"] = {
                name: self.field(field, depth, seen) for name, field in fields.items()
            }
        if annotations:
            described["annotations"] = {
                name: self.annotation(annotation, depth, seen)
                for name, annotation in annotations.items()
            }
        if values or fields or annotations:
            # (in which fields are validated, and given by position)
            described["order"] = list(values or fields or annotations)
        if hasattr(cls, "__required_keys__"):
            described["keys"] = {
                "required": sorted(cls.__required_keys__),
                "closed": getattr(cls, "__closed__", None),
                "extra": self.annotation(
                    getattr(cls, "__extra_items__", None), depth, seen
                ),
            }
        # the metadata of fields and the type of extra fields by which pydantic
        # validates, and the arguments of generic bases (with the order of the
        # type variables)
        metadata = {
            name: {
                str(key): self.annotation(setting, depth, seen)
                for key, setting in field.metadata.items()
                if key not in _DOCUMENTATION
            }
            for name, field in vars(cls).get("__dataclass_fields__", {}).items()
            if field.metadata
        }
        extra = _get_extra(cls) if issubclass(cls, BaseModel) else None
        generic = [b for b in vars(cls).get("__orig_bases__", ()) if _is_type_form(b)]
        optional = {
            "metadata": metadata,
            "extra": None if extra is None else self.annotation(extra, depth, seen),
            "generic bases": self.annotation(generic, depth, seen),
        }
        described.update({key: part for key, part in optional.items() if part})
        # validators, which apply in order: those of a class that is not
        # pydantic's are among its members
        decorators = [
            [name, self.annotation(member.decorator_info, depth, seen)]
            for name, member in vars(cls).items()
            if _is_decorated(member)
        ]
        kinds = getattr(cls, "__pydantic_decorators__", None)
        for kind in dataclasses.fields(kinds) if kinds is not None else ():
            for name, decorator in getattr(kinds, kind.name).items():
                info = self.annotation(decorator.info, depth, seen)
                decorators.append([kind.name, name, info])
        if decorators:
            described["decorators"] = decorators
        config = getattr(
            cls,
            "model_config" if issubclass(cls, BaseModel) else "__pydantic_config__",
            None,
        )
        if config:
            described["config"] = {
                name: self.annotation(setting, depth, seen)
                for name, setting in config.items()
                if name not in _DOCUMENTATION
            }
        return described

    def member_of(  # pylint: disable=too-many-return-statements
        self, cls: type, name: str, member: Any, depth: int, seen: set
    ) -> dict[str, Any]:
        """
        Describes a member of a class of the study's own, by its name, if it
        changes results: a function (a method, a static or class method, or
        the functions of a property) by its code, and other values (such as
        constants) as any other, but mutable containers, which are often state
        (such as registries), and are noted as unseen unless empty.
        """
        if _is_decorated(member):
            member = member.wrapped
        if isinstance(member, (staticmethod, classmethod)):
            member = member.__func__
        if isinstance(member, functools.cached_property):
            member = member.func
        if isinstance(member, property):
            accessors = (("get", member.fget), ("set", member.fset))
            return {
                name: {
                    part: self.function(accessor, depth + 1, seen)
                    for part, accessor in accessors
                    if isinstance(accessor, types.FunctionType)
                }
            }
        if isinstance(member, types.FunctionType):
            if str(member.__module__).partition(".")[0] in _GENERATORS:
                return {name: self.generated(member, depth, seen)}
            return {name: self.function(member, depth + 1, seen)}
        if _is_kept(cls, name):
            return {}
        if not _is_constant(member):
            if issubclass(cls, enum.Enum):
                return {}  # (what Python keeps of its members)
            if isinstance(member, _MUTABLE):
                if member:
                    kind = f"a {type(member).__name__}"
                    self.unseen[f"{cls.__qualname__}.{name} ({kind})"] = None
                return {}
            if hasattr(type(member), "__get__") and not _is_own_object(member):
                return {}  # (such as those of slots)
        return {name: self.describe(member, depth + 1, seen)}

    def generated(self, function: types.FunctionType, depth: int, seen: set) -> dict:
        """
        Describes a function that Python or pydantic adds to a class (such as
        the hash of a frozen model, by its fields) by its name, and the functions
        of the study's own that it calls (as some versions of pydantic wrap
        the `model_post_init` of a model).
        """
        wrapped = [
            self.function(cell.cell_contents, depth + 1, seen)
            for cell in function.__closure__ or ()
            if _has_contents(cell)
            and isinstance(cell.cell_contents, types.FunctionType)
            and _is_own_module(cell.cell_contents.__module__)
        ]
        return {"name": _name(function), **({"wrapped": wrapped} if wrapped else {})}

    def field(self, field: FieldInfo | ModelPrivateAttr, depth: int, seen: set) -> dict:
        """
        Describes a field (or a private attribute) of a pydantic class by what
        changes the values that it takes: its type and constraints (see
        `annotation`), its default, or the function of it, and its other
        settings, such as its alias.
        """
        settings = _settings(field)
        described: dict[str, Any] = {}
        if "default" in settings or field.default is None:
            default = settings.pop("default", None)
            described["default"] = self.describe(default, depth + 1, seen)
        return {
            **described,
            **{
                name: self.annotation(setting, depth, seen)
                for name, setting in settings.items()
            },
        }

    def annotation(  # pylint: disable=too-many-return-statements
        self, value: Any, depth: int, seen: set
    ) -> Any:
        """
        Describes an annotation by which pydantic validates values, or a part
        of one: a type by its origin and arguments, an object of the study's
        own by its value and its class (whose methods pydantic may call, also
        of a named tuple), the constraints, validators, and settings of
        pydantic by their attributes, classes and functions as the globals of
        a function are (see `reference`), and other objects by their text,
        unless a rule describes them.
        """
        if _is_alias(value):
            return {"alias": self.name(value)}
        if (
            _is_own_object(value)
            and not isinstance(value, type)
            and not _has_fingerprint(value)
        ):
            return {
                **self.klass(type(value)),
                "value": self.describe(value, depth + 1, seen),
            }
        if isinstance(value, (list, tuple)):
            return [self.annotation(item, depth, seen) for item in value]
        if isinstance(value, (FieldInfo, ModelPrivateAttr)):
            return self.field(value, depth, seen)
        if _is_type_form(value):
            return {
                "origin": self.annotation(get_origin(value), depth, seen),
                "arguments": self.annotation(get_args(value), depth, seen),
            }
        annotates = type(value).__module__.partition(".")[0] in _ANNOTATORS
        if _find_rule(value) is not None and not (annotates and _is_dataclass(value)):
            return self.reference(value, "", (), depth, seen)
        if id(value) in seen:
            return {**_type(value), "recursive": True}
        settings = _settings(value) if annotates else {}
        if not settings:
            self.note(type(value).__module__)
            text = _text(value)
            if text != repr(value) and _has_state(value):
                # (the text is that of any object of its class)
                self.unseen[_type(value)["type"]] = None
            return {"text": text}
        seen = seen | {id(value)}
        return {
            **_type(value),
            **{
                name: self.annotation(setting, depth, seen)
                for name, setting in settings.items()
            },
        }

    def instance(self, value: Any, depth: int, seen: set) -> dict:
        """
        Describes an object of a class of the study's own: its class (see
        `klass`) and its attributes, but those that are mutable containers
        (lists, dictionaries, and sets), which are often state (such as
        counters and records of calls).
        """
        if id(value) in seen:
            return {**_type(value), "recursive": True}
        seen = seen | {id(value)}
        if hasattr(value, "__dict__"):
            attributes = dict(vars(value))
        else:
            slots = getattr(type(value), "__slots__", ())
            slots = [slots] if isinstance(slots, str) else list(slots)
            attributes = {n: getattr(value, n) for n in slots if hasattr(value, n)}
        attributes = self.without_state(value, attributes)
        return {
            **_type(value),
            "class": self.klass(type(value)),
            "attributes": self.describe(attributes, depth + 1, seen),
        }

    def without_state(self, value: Any, attributes: dict) -> dict:
        """
        Gets the attributes of an object but its cached properties, which its
        class computes when they are first used, and those that are mutable
        containers. Both are noted as unseen (as a cached property may also be
        given another value), but containers that are empty (as those are likely
        to be records of calls).
        """
        kept = {}
        for name, attribute in attributes.items():
            declared = inspect.getattr_static(type(value), name, None)
            if isinstance(declared, functools.cached_property):
                kind = "a cached property"
                self.unseen[f"{type(value).__qualname__}.{name} ({kind})"] = None
            elif not isinstance(attribute, _MUTABLE):
                kept[name] = attribute
            elif attribute:
                kind = f"a {type(attribute).__name__}"
                self.unseen[f"{type(value).__qualname__}.{name} ({kind})"] = None
        return kept


_RULES: tuple[tuple[tuple[type, ...] | Callable[[Any], bool], Callable], ...] = (
    # (before plain values, as some objects that describe themselves, and the
    # members of some enumerations, are also those)
    (_has_fingerprint, _Describer.fingerprinted),
    (_is_member, _Describer.member),
    # by content: plain values as themselves (floats by their representation,
    # exactly, and numpy scalars as Python's), bytes by their hash, dates and
    # times by their ISO format, and durations by their seconds
    ((type(None), bool, int, str), lambda _, value, *__: value),
    ((float,), lambda _, value, *__: float.__repr__(value)),
    ((np.generic,), _Describer.scalar),
    ((bytes,), lambda _, value, *__: hashlib.sha1(value).hexdigest()),
    ((datetime, date, time), lambda _, value, *__: value.isoformat()),
    ((timedelta,), lambda _, value, *__: {"timedelta": value.total_seconds()}),
    # (compiled code has slices as constants from Python 3.14)
    ((complex,), lambda _, value, *__: {**_type(value), "value": repr(value)}),
    (
        lambda value: isinstance(value, _TEXTUAL) and not _is_own_object(value),
        lambda _, value, *__: {**_type(value), "text": str(value)},
    ),
    (  # (whose own text may be cut short)
        (re.Pattern,),
        lambda _, value, *__: {
            **_type(value),
            "pattern": str(value.pattern),
            "flags": value.flags,
        },
    ),
    (
        (slice, range),
        lambda describer, value, depth, seen: {
            **_type(value),
            "items": [
                describer.describe(item, depth + 1, seen)
                for item in (value.start, value.stop, value.step)
            ],
        },
    ),
    (_is_dataclass, _Describer.dataclass),
    # pydantic models by their data (see `_Describer.model`), arrays and data
    # frames by hashes of their data (see `_Describer.array` and `_frame`), and
    # geometries by a hash of their well-known binary
    ((BaseModel,), _Describer.model),
    # (as the defaults of the fields of other dataclasses)
    ((FieldInfo, ModelPrivateAttr), _Describer.field),
    ((np.ndarray,), _Describer.array),
    ((pd.DataFrame, pd.Series), lambda _, value, *__: _frame(value)),
    (
        (shapely.Geometry,),
        lambda _, value, *__: {
            **_type(value),
            "data": hashlib.sha1(value.wkb).hexdigest(),
        },
    ),
    ((list, tuple), _Describer.sequence),
    ((set, frozenset), _Describer.collection),
    ((dict,), _Describer.mapping),
    ((Node,), _Describer.node),
    ((functools.partial,), _Describer.partial),
    ((types.MethodType,), _Describer.method),
    (lambda value: _wrapped(value) is not None, _Describer.wrapper),
    (_is_type_form, _Describer.annotation),
    # by code
    ((types.CodeType,), _Describer.code),
    ((types.FunctionType,), _Describer.function),
    (_is_own_class, _Describer.klass),
    (_is_own_object, _Describer.instance),
    # by name: classes and built-in functions, and modules
    (
        (types.BuiltinFunctionType, type),
        lambda describer, value, *_: describer.noted(
            getattr(value, "__module__", None), {"name": _name(value)}
        ),
    ),
    (
        (types.ModuleType,),
        lambda describer, value, *_: describer.noted(
            value.__name__, {"module": value.__name__}
        ),
    ),
)
"""What values are described by (see the module): the first rule whose test
(types, or a predicate) a value matches describes it, and a value that
matches none is described by its type (as is one nested too deep)."""


def _find_rule(value: Any) -> Callable | None:
    """Finds the first rule that a value matches (see `_RULES`), if any."""
    for test, rule in _RULES:
        if isinstance(value, test) if isinstance(test, tuple) else test(value):
            return rule
    return None


def describe(value: Any) -> Any:
    """
    Describes a value as plain data, as a definition describes the values it
    is given (see the module and `get_definition`), such as to identify the
    overrides of a scenario by their content.

    Args:
        value (Any): The value.

    Returns:
        Any: the description, as plain data (with those of the classes of the
            study's own that it refers to, if any)
    """
    return _describe_seen(value)[0]


def _describe_seen(value: Any) -> tuple[Any, list[str]]:
    """Describes a value (see `describe`), and gets what of it the description
    does not see (see `warn_unseen`)."""
    describer, described, classes = _describe_all({"value": value})
    return (
        {**described, "classes": classes} if classes else described["value"],
        list(describer.unseen),
    )


def _describe_all(values: Mapping[str, Any]) -> tuple[_Describer, dict, dict]:
    """
    Describes values by name, and, by name, the classes of the study's own that
    they refer to (see `_Describer.describe_named`).

    Classes of the same name (such as those that a function makes) are told
    apart by their descriptions, which may in turn refer to others of the same
    name. The values are therefore described again with the names that tell
    them apart (see `_tell_apart`), until these tell no more of them apart, and
    if classes were completed as they were described.
    """
    names: dict[int, str] = {}
    kept = []  # (so that the identities of classes remain their own)
    while True:
        describer = _Describer(names)
        kept.append(describer)
        described = {name: describer.describe(value) for name, value in values.items()}
        classes = describer.describe_named()
        labels = [describer.name(value) for value in describer.named]
        if describer.completed:
            continue
        found = _tell_apart(describer.named, classes)
        if len(set(found.values())) <= len(set(labels)):
            return describer, described, dict(zip(labels, classes))
        names = found


def _tell_apart(named: Sequence[Any], classes: Sequence[dict]) -> dict[int, str]:
    """
    Names classes, by identity: by their own names, with a number if others of
    the same name have other descriptions. The numbers are in the order of the
    descriptions (first without their code, so that they are likely to be the
    same after it is edited), rather than in the order in which the classes are
    met, which differs in every process for those of a set.
    """
    keys: dict[str, dict[int, tuple[str, str]]] = {}
    for value, described in zip(named, classes):
        key = canonical(_without_code(described)), canonical(described)
        keys.setdefault(_name_of(value), {})[id(value)] = key
    found = {}
    for name, group in keys.items():
        order = {key: i for i, key in enumerate(sorted(set(group.values())))}
        for identity, key in group.items():
            number = order[key] + 1
            found[identity] = f"{name} ({number})" if number > 1 else name
    return found


def get_definition(*values: Any, **named: Any) -> dict:
    """
    Gets the definition of values (such as a design space and the functions
    of a study) that their fingerprint hashes (see `get_fingerprint`): a
    description of each value (see the module), the version of Python (as
    functions are described by their compiled code), and a hash of the
    source of each module of TAT-C (and of each resource file) that the
    values depend on (see the module).

    Args:
        *values (Any): The values, described by their positions.
        **named (Any): The values, described by their names.

    Returns:
        dict: the definition, as plain data (`python`, `values`, `modules`,
            `resources`, and, if the values refer to classes of the study's
            own, `classes`), which `compare_definitions` compares
    """
    return _define(*values, **named)[0]


def _define(*values: Any, **named: Any) -> tuple[dict, list[str]]:
    """
    Gets the definition of values (see `get_definition`), and what of them it
    does not see (see `warn_unseen`): the attributes of objects of the study's
    own classes that are lists, dictionaries, or sets (but empty ones),
    cached properties, or private, by name, and other objects that are
    described only by their type, by type.
    """
    describer, described, classes = _describe_all(
        {**{str(i): value for i, value in enumerate(values)}, **named}
    )
    modules, resources = _get_dependencies(describer.modules)
    files = _module_files()
    definition = {
        "python": f"{sys.implementation.name} {sys.version_info[0]}.{sys.version_info[1]}",
        "values": described,
        "modules": {module: _hash(files[module]) for module in modules},
        "resources": {path: _hash(_ROOT / path) for path in resources},
        **({"classes": classes} if classes else {}),
    }
    return definition, list(describer.unseen)


def warn_unseen(unseen: Sequence[str], keeper: str, results: str) -> None:
    """
    Warns of what the definition of kept results does not see (see
    `_define`), if anything: results are reused although it changes.

    Args:
        unseen (Sequence[str]): What the definition does not see.
        keeper (str): What keeps the results (such as `"the store"`).
        results (str): The results that it keeps (such as `"evaluations"`).
    """
    if not unseen:
        return
    listed = ", ".join(unseen[:5])
    if len(unseen) > 5:
        listed += f", and {len(unseen) - 5} more"
    _warn(
        f"the functions refer to values that their fingerprint does not see: "
        + f"{listed}. If these change, {keeper} gives the {results} of their "
        + "former values. Give an attribute as a tuple or an array, a private "
        + "attribute of a model as a field, the class "
        + "as a dataclass or with a method __fingerprint__ (which returns what "
        + f"identifies its objects), or {keeper} a namespace that changes with them"
    )


def _fingerprint_of(definition: dict) -> str:
    """Gets the fingerprint of a definition (see `get_definition`)."""
    return digest(canonical(definition), 16)


def get_fingerprint(*values: Any, **named: Any) -> str:
    """
    Gets a fingerprint of values (such as a design space and the functions
    of a study): a hash of their definition (see `get_definition`), which
    changes if they do, or if the source of TAT-C that they depend on does.

    Args:
        *values (Any): The values, described by their positions.
        **named (Any): The values, described by their names.

    Returns:
        str: the fingerprint
    """
    return _fingerprint_of(get_definition(*values, **named))


_SHORT = 40
"""The longest value shown in a difference between definitions."""


def _show(value: Any) -> str:
    return value if isinstance(value, str) else json.dumps(value, default=str)


def _differences(before: Any, after: Any, path: str) -> list[str]:
    """
    Gets the differences between descriptions, by the path to each value
    that differs (and the values, if they are short).
    """
    if before == after:
        return []
    if isinstance(before, dict) and isinstance(after, dict):
        found = []
        for key in sorted(set(before) | set(after), key=str):
            inner = f"{path}.{key}" if path else str(key)
            if key not in before:
                found.append(f"{inner} (added)")
            elif key not in after:
                found.append(f"{inner} (removed)")
            else:
                found.extend(_differences(before[key], after[key], inner))
        return found
    if (
        isinstance(before, list)
        and isinstance(after, list)
        and len(before) == len(after)
    ):
        found = []
        for i, (old, new) in enumerate(zip(before, after)):
            found.extend(_differences(old, new, f"{path}[{i}]"))
        return found
    path = path or "values"
    if all(
        not isinstance(v, (dict, list)) and len(_show(v)) <= _SHORT
        for v in (before, after)
    ):
        return [f"{path}: {_show(before)} -> {_show(after)}"]
    return [path]


def _is_code(description: Any) -> bool:
    """Whether a description is of compiled code (see `_Describer.code`)."""
    return isinstance(description, dict) and {"code", "constants", "names"} <= set(
        description
    )


_LOCALS = ".<locals>."
"""The part of the qualified names of nested code, which some versions of
Python (3.10) keep as constants of the code that makes their functions."""


def _literals(constants: list) -> list:
    """
    Gets the literals of the described constants of code, as the same code
    gives them in every version of Python: the items of tuples and frozen
    sets, and the constants of nested code (whose code is inlined by some
    versions), each once, sorted, without `None` (which some versions keep
    as a placeholder of a docstring) and the qualified names of nested code.
    """
    found: dict[str, Any] = {}

    def visit(constant: Any) -> None:
        if constant is None or (isinstance(constant, str) and _LOCALS in constant):
            return
        if isinstance(constant, list):
            for item in constant:
                visit(item)
        elif _is_code(constant):
            for item in constant["constants"]:
                visit(item)
        else:
            found.setdefault(canonical(constant), constant)

    for constant in constants:
        visit(constant)
    return [found[key] for key in sorted(found)]


def _without_code(description: Any) -> Any:
    """
    Gets a description of values without the code of their functions (the
    instructions and names of compiled code, see `_Describer.code`), which is
    the same for the same values with other code (such as a function after
    its expressions are edited, or compiled by another version of Python).
    The constants of the code (such as the numbers of a constraint) are
    values, as its literals (see `_literals`, which every version of Python
    gives alike): functions of other literals are of other studies, whose
    results are not those of the same study with other code.
    """
    if _is_code(description):
        return {
            key: (_literals(value) if key == "constants" else _without_code(value))
            for key, value in description.items()
            if key not in ("code", "names")
        }
    if isinstance(description, dict):
        return {key: _without_code(value) for key, value in description.items()}
    if isinstance(description, list):
        return [_without_code(value) for value in description]
    return description


def _find_stale(
    definition: dict,
    others: Mapping[Any, dict | None],
    count: Callable[[Any], int],
) -> dict[Any, int]:
    """
    Gets the results of the same study (or function) as a definition with
    other code (of its functions, of TAT-C, or of Python), which are not
    reused: the keys of the other definitions (such as the contexts of a
    store, or the folders of a cache) that have the same values but other
    code (see `_without_code`), in their order, with their numbers of
    results (by `count`, a function of a key, 0 for a definition kept
    without results). The results of other studies (such as variants of
    other settings) are not stale, as studies share stores and caches
    freely, and definitions that are `None` (unknown) are of no study.
    """

    def values_of(definition: dict) -> list:
        return [_without_code(definition.get(key, {})) for key in ("values", "classes")]

    values = values_of(definition)
    return {
        key: count(key)
        for key, other in others.items()
        if other is not None and values_of(other) == values
    }


def warn_stale(
    found: Mapping[Any, int],
    definition: dict,
    definition_of: Callable[[Any], dict | None],
    subject: Callable[[int], str],
    remedy: str,
    once: Callable[[], bool] | None = None,
) -> bool:
    """
    Warns (at the user's call) that the results of the same study (or
    function) as a definition with other code (see `_find_stale`) are not
    reused, if any are found, with the differences of the latest of their
    definitions from the definition (see `compare_definitions`).

    Args:
        found (Mapping[Any, int]): The numbers of stale results, by the key
            of their definition, the latest first (see `_find_stale`).
        definition (dict): The definition (see `get_definition`).
        definition_of (Callable[[Any], dict | None]): A function of a key
            that gives its definition.
        subject (Callable[[int], str]): A function of the number of stale
            results that says which they are (such as `"the store has 12
            evaluations of namespace 'a' by this study"`).
        remedy (str): How to remove them.
        once (Callable[[], bool] | None): A function called before warning
            that gives whether to warn (such as only for the first of the
            parallel workers of a study), or `None` to warn.

    Returns:
        bool: whether it warned
    """
    # pylint: disable=too-many-positional-arguments
    found = {key: number for key, number in found.items() if number}
    if not found or (once is not None and not once()):
        return False
    latest = definition_of(next(iter(found))) or {}
    _warn(
        f"{subject(sum(found.values()))} with other code, which are not reused "
        + f"({remedy}); the latest differs in: "
        + "; ".join(compare_definitions(latest, definition))
    )
    return True


def compare_definitions(before: dict, after: dict, limit: int = 5) -> list[str]:
    """
    Compares definitions (see `get_definition`), as to explain why results
    of one are not reused by the other: the version of Python, the values
    that differ (by their path in the description, such as
    `evaluate.closure.offset: 0.0 -> 1.0`, or `evaluate.code` for a change
    to the code of a function), and the modules of TAT-C (and resource
    files) whose source differs, or that only one depends on.

    Args:
        before (dict): A definition.
        after (dict): Another definition.
        limit (int): The most differences listed (and a count of others).

    Returns:
        list[str]: the differences (none if the definitions are the same)
    """
    found = []
    if before.get("python") != after.get("python"):
        found.append(f"python: {before.get('python')} -> {after.get('python')}")
    for kind, path in (("values", ""), ("classes", "class")):
        found.extend(_differences(before.get(kind, {}), after.get(kind, {}), path))
    for kind, label in (("modules", "module"), ("resources", "resource")):
        old, new = before.get(kind, {}), after.get(kind, {})
        for name in sorted(set(old) | set(new)):
            if name not in old:
                found.append(f"{label} {name} (added)")
            elif name not in new:
                found.append(f"{label} {name} (removed)")
            elif old[name] != new[name]:
                found.append(f"{label} {name}")
    if len(found) > limit:
        return found[:limit] + [f"{len(found) - limit} more"]
    return found
