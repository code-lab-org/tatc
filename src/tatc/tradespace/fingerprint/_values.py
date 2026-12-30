"""
Descriptions of the values of a study as plain data (see
`tatc.tradespace.fingerprint`), by a short table of rules (`_RULES`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copyreg
import dataclasses
import enum
import functools
import hashlib
import os
import random
import sys
import types
import warnings
from collections.abc import Callable, Iterable, Mapping, Sequence
from datetime import date, datetime, time, timedelta
from typing import Any, get_origin

import numpy as np
import pandas as pd
import shapely
from pydantic import BaseModel

from ..hashing import canonical, digest
from ..sources import (
    get_wrapped,
    has_fingerprint,
    is_own_class,
    is_own_module,
    is_tatc_module,
)
from ._code import (
    describe_class,
    describe_function,
    describe_installed_function,
    is_computed,
    name_of,
)

_MAX_DEPTH = 60
"""The deepest nesting described, beyond which values are not seen."""

_MAX_ITEMS = 1000
"""The most items of a container described one by one, rather than by a hash
of their descriptions."""

_MAX_OBJECTS = 10_000
"""The most values described within an object of an installed class, beyond which
it is not seen: such as one that leads to all of a session."""

_COMPUTED = ("_hash", "_knots")
"""The private attributes of TAT-C's models that keep what they compute from
their fields (see `tatc.utils.atmosphere.SolarActivityHistory`)."""


_MAX_BYTES = 2**30
"""The largest xarray data described by its content, which may be read from a
file or a server to do so."""

_SHARED = {
    id(getattr(random, "_inst")): "random",
    id(getattr(np.random.mtrand, "_rand")): "numpy.random",
    id(os.environ): "os.environ",
}
"""The names of objects that a session has one of, whose state is not of the
study: the generators of `random` and `numpy.random` (which the distributions of
SciPy refer to), and the variables of the environment."""

_DISPATCHER = functools.singledispatch(len).__code__
"""The code of the functions that `functools.singledispatch` makes."""


class _TooLarge(Exception):
    """An object of an installed class leads to more than `_MAX_OBJECTS`."""


class Describer:
    """
    Describes values as plain data, each by the first rule that it matches (see
    `_RULES`), noting the modules of TAT-C that they depend on.

    Functions, classes, and objects are described once, where they are first
    met, and then by the path to that place, however they refer to one another.
    So are others of the same content (such as copies made by pickling), so that
    a definition does not depend on which references are to the same object.

    Args:
        outer (Describer | None): The describer of a value that holds those of
            this one, which are described apart (see `alone`).
    """

    def __init__(self, outer: Describer | None = None):
        self.code: dict[str, str] = {}
        """The hashes of the code that the values refer to, by its path."""
        self.modules: dict[str, None] = {}
        """The modules of TAT-C that the values refer to, each once."""
        self.unseen: dict[str, None] = {}
        """The paths (and types) of the values whose state descriptions leave
        out, as they cannot be described."""
        self.completed = False
        """Whether pydantic completed a class after it was described."""
        self._homes: set[str] = set() if outer is None else outer._homes
        self._paths: dict[int, str] = {}  # of what is described once
        self._kept: list[Any] = []  # (so that their identities remain theirs)
        # what is being described, by identity: the values around this one
        self._open: set[int] = set() if outer is None else set(outer._open)
        # the hash of the content of what is described once, by its path (and by
        # the identity of its description), and the first path of each content
        self._contents: dict[str, str] = {}
        self._described: dict[int, str] = {}
        self._firsts: dict[str, str] = {}
        # the path of each that is being described, the outermost first, and the
        # paths of its code
        self._around: list[tuple[str, list[str]]] = []
        # the number of values left to describe within an installed object, if any
        self._left: list[int] | None = None if outer is None else outer._left

    def note(self, module: Any) -> None:
        """Notes a module that a value refers to (if it is of TAT-C)."""
        if is_tatc_module(module):
            self.modules[module] = None

    def add_code(self, path: str, code: str) -> None:
        """Adds a hash of code to which what is being described refers."""
        self.code[path] = code
        if self._around:
            self._around[-1][1].append(path)

    def has_described(self, value: Any) -> bool:
        """Whether a function, class, or object is described already."""
        return id(value) in self._paths

    def describe_given(self, value: Any, path: str) -> Any:
        """
        Describes a value that the study is given. If it is a function of an
        installed module (but TAT-C's), the functions of its module are
        described as those of the study's own are.
        """
        function = value
        while isinstance(function, (functools.partial, types.MethodType)):
            function = getattr(function, "func", None) or function.__func__
        function = get_wrapped(function) or function
        if isinstance(function, types.FunctionType):
            self._homes.add(function.__module__)
        return self.describe(value, path)

    def describe(self, value: Any, path: str) -> Any:
        """
        Describes a value.

        Args:
            value (Any): The value.
            path (str): The path to it in the definition.

        Returns:
            Any: the description, as plain data
        """
        for test, rule, once in _RULES:
            if isinstance(value, test) if isinstance(test, tuple) else test(value):
                break
        if once is None:
            return rule(self, value, path)
        key = id(value)
        if key in self._paths:
            return {"same as": self._paths[key]}
        if key in self._open:
            return {"recursive": type(value).__qualname__}
        if len(self._open) >= _MAX_DEPTH:
            return self._leave_out(value, path)
        if self._left is not None:
            self._left[0] -= 1
            if self._left[0] < 0:
                raise _TooLarge
        if once:
            self._paths[key] = path
            self._kept.append(value)
        self._open.add(key)
        try:
            if once:
                return self._describe_once(rule, value, path)
            return rule(self, value, path)
        finally:
            self._open.discard(key)

    def _describe_once(self, rule: Callable, value: Any, path: str) -> dict:
        """Describes a value by a rule, or by the path of one of the same content
        (its description and code) that was described before."""
        self._around.append((path, []))
        try:
            described = rule(self, value, path)
            code = self._around[-1][1]
            content = self._hash([described, [self.code[place] for place in code]])
        finally:
            self._around.pop()
        first = self._firsts.setdefault(content, path)
        if first != path:
            for place in code:
                del self.code[place]
            self._paths[id(value)] = first
            return {"same as": first}
        self._contents[path] = self._described[id(described)] = content
        self._kept.append(described)
        return described

    def _hash(self, described: Any) -> str:
        """Gets a hash of a description, whatever the paths in it."""
        return digest(canonical(self._without_paths(described)))

    def _without_paths(self, described: Any) -> Any:
        """
        Gets a description with the hashes of the content of what is described
        once in its place, wherever it is described, or, for one that is still
        being described, the number of those between.
        """
        if isinstance(described, list):
            return [self._without_paths(part) for part in described]
        if not isinstance(described, dict):
            return described
        if id(described) in self._described:
            return {"content": self._described[id(described)]}
        if list(described) == ["same as"]:
            place = described["same as"]
            around = [path for path, _ in reversed(self._around)]
            if place in self._contents:
                return {"content": self._contents[place]}
            return {"around": around.index(place) if place in around else place}
        return {key: self._without_paths(part) for key, part in described.items()}

    def describe_installed(
        self, rule: Callable[[Any, str], Any], value: Any, path: str
    ) -> Any:
        """
        Describes an object of an installed class (or a function of an installed
        module) by a rule, or by its type if it leads to too many others.
        """
        if self._left is not None:  # (within another)
            return rule(value, path)
        found = (
            self.code,
            self.modules,
            self.unseen,
            self._paths,
            self._contents,
            self._firsts,
        )
        counts = [len(part) for part in found]
        self._left = [_MAX_OBJECTS]
        try:
            return rule(value, path)
        except _TooLarge:
            for part, count in zip(found, counts):
                while len(part) > count:
                    part.popitem()  # (the last added)
            self._paths[id(value)] = path
            return self._leave_out(value, path)
        finally:
            self._left = None

    def describe_items(self, items: Mapping[str, Any], path: str) -> dict[str, Any]:
        """Describes the items of a mapping of names, in the order of these."""
        return {
            name: self.describe(items[name], f"{path}.{name}") for name in sorted(items)
        }

    def alone(self, value: Any, path: str) -> str:
        """
        Gets a hash of the description of a value apart from the others, whose
        order it does not depend on: such as of an item of a set, whose order
        differs in every process.
        """
        inner = Describer(self)
        described = inner.describe(value, "")
        self.modules.update(inner.modules)
        self.unseen.update({f"{path}{name}": None for name in inner.unseen})
        self.completed |= inner.completed
        return digest(canonical([described, inner.code]))

    def _leave_out(self, value: Any, path: str) -> dict:
        """Describes a value by its type only, and notes that it is."""
        kind = name_of(type(value))
        self.unseen[f"{path} ({kind})"] = None
        return {"class": kind}

    def describe_attributes(
        self, value: Any, attributes: Mapping[str, Any], path: str
    ) -> dict[str, Any]:
        """
        Describes the attributes of an object, but its cached properties, which
        follow from the others: those of the study's own classes are noted as
        not seen, as they may be given a value too.
        """
        cls = type(value)
        found = {}
        for name, attribute in attributes.items():
            if not is_computed(cls, name):
                found[name] = attribute
            elif is_own_class(cls):
                self.unseen[f"{path}.{name} (a cached property)"] = None
        return self.describe_items(found, path)

    # the rules that are more than one expression (see `_RULES`)

    def _class_of(self, value: Any, path: str) -> dict[str, Any]:
        return {"class": self.describe(type(value), f"{path}.class")}

    def _shorten(self, value: Any, described: Any) -> Any:
        """Gets the description of a container, or, if its items are many, its
        type, its length, and a hash of the description."""
        if len(value) <= _MAX_ITEMS:
            return described
        return {
            "class": name_of(type(value)),
            "length": len(value),
            "data": self._hash(described),
        }

    def _sequence(self, value: Sequence, path: str) -> Any:
        described = [self.describe(v, f"{path}[{i}]") for i, v in enumerate(value)]
        return self._shorten(value, described)

    def _set(self, value: Iterable, path: str) -> Any:
        items = sorted(self.alone(item, f"{path}[...]") for item in value)
        return self._shorten(items, {"set": items})

    def _mapping(self, value: Mapping, path: str) -> Any:
        """Describes a dictionary by its items, in the order of their keys."""
        if all(map(_is_exactly(str), value)):
            return self._shorten(value, self.describe_items(value, path))
        keyed = sorted(
            ((self._label(key, path), item) for key, item in value.items()),
            key=lambda pair: pair[0],
        )
        labels = [label for label, _ in keyed]
        if len(set(labels)) < len(labels):
            # keys of the same description, which have no order of their own
            pairs = sorted([k, self.alone(v, f"{path}[{k}]")] for k, v in keyed)
        else:
            pairs = [[k, self.describe(v, f"{path}[{k}]")] for k, v in keyed]
        return self._shorten(value, pairs)

    def _label(self, key: Any, path: str) -> str:
        """Gets a text that identifies a key of a dictionary."""
        if isinstance(key, (*_PLAIN, float, date)):
            return canonical(self.describe(key, path))
        return self.alone(key, f"{path}[...]")

    def _array(self, value: np.ndarray, path: str) -> dict:
        if value.dtype.hasobject:
            items = value.ravel().tolist()
            data = self._hash(self._sequence(items, path))
        else:
            data = digest(np.ascontiguousarray(value).tobytes())
        return {"array": str(value.dtype), "shape": list(value.shape), "data": data}

    def _scalar(self, value: np.generic, path: str) -> Any:
        """Describes a numpy scalar as Python's, if there is one (not of
        nanoseconds)."""
        item = value.item()
        if isinstance(item, np.generic) or isinstance(
            value, (np.datetime64, np.timedelta64)
        ):
            return {"class": name_of(type(value)), "value": str(value)}
        return self.describe(item, path)

    def _frame(self, value: pd.DataFrame | pd.Series, path: str) -> dict:
        """
        Describes a data frame (or series) by its columns, types, and shape, and
        a hash of its index and values.
        """
        frame = value.to_frame() if isinstance(value, pd.Series) else value
        columns = [frame.iloc[:, i] for i in range(frame.shape[1])]
        data = [pd.util.hash_pandas_object(frame.index).to_numpy().tobytes()]
        data += [self._hash_column(column, path) for column in columns]
        return {
            "class": name_of(type(value)),
            "columns": [str(column) for column in frame.columns],
            "types": [
                (
                    f"geometry {column.array.crs}"
                    if str(column.dtype) == "geometry"
                    else str(column.dtype)
                )
                for column in columns
            ],
            "index": str(frame.index.dtype),
            "shape": list(value.shape),
            "data": hashlib.sha1(b"".join(data)).hexdigest(),
        }

    def _hash_column(self, column: pd.Series, path: str) -> bytes:
        """Gets a hash of each value of a column (of geometries, by their
        well-known binary, which is exact), or of all if they are objects."""
        if str(column.dtype) == "geometry":
            return b"".join(
                hashlib.sha1(b"" if wkb is None else wkb).digest()
                for wkb in shapely.to_wkb(np.asarray(column, dtype=object))
            )
        if column.dtype == object and pd.api.types.infer_dtype(column) not in _HASHED:
            path = f"{path}[{column.name!r}]"
            return self._hash(self._sequence(column.tolist(), path)).encode()
        return pd.util.hash_pandas_object(column, index=False).to_numpy().tobytes()

    def _xarray(self, value: Any, path: str) -> dict:
        """
        Describes an xarray dataset, array, or variable by its attributes and the
        content of its variables, but not whether they are loaded, which reading
        them changes. Those of large data are noted as not seen.
        """
        parts = {"": value.variable} if hasattr(value, "variable") else {}
        if not parts:
            parts = dict(getattr(value, "variables", {"": value}))
        parts.update(getattr(value, "coords", {}))
        described = {
            "class": name_of(type(value)),
            "name": self.describe(getattr(value, "name", None), f"{path}.name"),
            "attributes": self.describe(dict(value.attrs), f"{path}.attributes"),
            "coordinates": sorted(map(str, getattr(value, "coords", ()))),
        }
        seen = value.nbytes <= _MAX_BYTES
        if not seen:
            self._leave_out(value, path)
        variables = {}
        for name, part in parts.items():
            inner = f"{path}.{name}" if name else path
            variables[str(name)] = {
                "dimensions": [str(dimension) for dimension in part.dims],
                "shape": list(part.shape),
                "attributes": self.describe(dict(part.attrs), f"{inner}.attributes"),
                "data": self.describe(part.values if seen else None, f"{inner}.data"),
            }
        return {**described, "variables": variables}

    def _member(self, value: enum.Enum, path: str) -> dict:
        return {
            **self._class_of(value, path),
            "member": value.name,
            "value": self.describe(value.value, f"{path}.value"),
        }

    def _fingerprinted(self, value: Any, path: str) -> dict:
        """Describes an object by what its method `__fingerprint__()` gives."""
        self.note(type(value).__module__)
        described = self.describe(value.__fingerprint__(), f"{path}.fingerprint")
        return {"class": name_of(type(value)), "fingerprint": described}

    def _dataclass(self, value: Any, path: str) -> dict:
        """Describes a dataclass by its fields, but those whose metadata has
        `"fingerprint": False`, such as directories of caches."""
        fields = {field.name: field for field in dataclasses.fields(value)}
        found = {
            name: getattr(value, name)
            for name, field in fields.items()
            if field.metadata.get("fingerprint", True) and hasattr(value, name)
        }
        if is_own_class(type(value)):  # (with attributes that are not fields)
            others = getattr(value, "__dict__", {})
            found.update((k, v) for k, v in others.items() if k not in fields)
        attributes = self.describe_attributes(value, found, path)
        return {**self._class_of(value, path), **attributes}

    def _model(self, value: BaseModel, path: str) -> dict:
        """Describes a pydantic model by its fields and private attributes."""
        cls = type(value)
        fields = dict(vars(value))
        for name, attribute in (value.__pydantic_private__ or {}).items():
            declared = (name in _COMPUTED) and any(
                name in getattr(base, "__private_attributes__", ())
                for base in cls.__mro__
                if is_tatc_module(base.__module__)
            )
            if not declared:
                fields[name] = attribute
        attributes = self.describe_attributes(value, fields, path)
        described = {**self._class_of(value, path), **attributes}
        if value.model_extra:
            # (a key that is not the name of a field)
            extra = self.describe_items(value.model_extra, f"{path}.extra fields")
            described["extra fields"] = extra
        return described

    def _object(self, value: Any, path: str) -> dict:
        """Describes any other object by its state (see `_describe_state`)."""
        cls = type(value)
        if is_tatc_module(cls.__module__) or is_own_class(cls):
            return self._describe_state(value, path)
        return self.describe_installed(self._describe_state, value, path)

    def _describe_state(self, value: Any, path: str) -> dict:
        """
        Describes an object by its class and its state: what it gives to
        be copied (see `object.__reduce_ex__`), as when it is pickled, but its
        cached properties. An object that cannot be is described by its type.
        One of the study's own classes is described by all of its attributes,
        also those that it does not give.
        """
        cls = type(value)
        own = _get_attributes(value) if is_own_class(cls) else {}
        reduce = copyreg.dispatch_table.get(cls)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")  # (such as of iterators)
                parts = value.__reduce_ex__(2) if reduce is None else reduce(value)
        except Exception:  # pylint: disable=broad-exception-caught
            self.note(cls.__module__)
            described = self._leave_out(value, path)
            if own:
                described.update(self._class_of(value, path))
                described.update(self.describe_attributes(value, own, path))
            return described
        described = self._class_of(value, path)
        if isinstance(parts, str):  # the name of a global, such as `numpy.sin`
            attributes = self.describe_attributes(value, own, path)
            return {**described, "name": parts, **attributes}
        maker, arguments, state, items, pairs = (*parts, None, None, None)[:5]
        if maker is getattr(copyreg, "__newobj__"):
            arguments = arguments[1:]  # (but the class)
        elif maker is not cls:
            described["made by"] = self.describe(maker, f"{path}.made by")
        # (by keys that are not the names of attributes)
        arguments = [a for a in arguments if a is not cls and a is not value]
        if arguments:
            described["made of"] = self._sequence(arguments, f"{path}.made of")
        if (
            isinstance(state, tuple)
            and len(state) == 2
            and isinstance(state[1], dict)
            and isinstance(state[0], (dict, type(None)))
        ):
            state = {**(state[0] or {}), **state[1]}  # (with those of slots)
        if isinstance(state, dict) and all(map(_is_exactly(str), state)):
            own = {**state, **own}
        elif state is not None:
            described["its state"] = self.describe(state, f"{path}.its state")
        described.update(self.describe_attributes(value, own, path))
        if items is not None:
            described["its items"] = self._sequence(list(items), path)
        if pairs is not None:
            described["its items"] = self._mapping(dict(pairs), path)
        return described

    def _function(self, value: types.FunctionType, path: str) -> dict:
        if value.__code__ is _DISPATCHER:
            # by its functions, but not those that it found for types before
            registry = self._mapping(getattr(value, "registry"), f"{path}.registry")
            return {"function": value.__qualname__, "registry": registry}
        module = value.__module__
        if not is_tatc_module(module) and (
            is_own_module(module)
            or module in self._homes
            or module not in sys.modules  # (such as of code that is executed)
        ):
            return describe_function(self, value, path)
        describe = functools.partial(describe_installed_function, self)
        if is_tatc_module(module):
            return describe(value, path)
        return self.describe_installed(describe, value, path)

    def _built_in(self, value: types.BuiltinFunctionType, path: str) -> dict:
        """Describes a built-in function by its name, and the object that it is a
        method of, if any."""
        holder = value.__self__
        if isinstance(holder, (types.ModuleType, type, type(None))):
            return {"name": name_of(value)}
        described = self.describe(holder, f"{path}.object")
        return {"name": value.__qualname__, "object": described}

    def _method(self, value: types.MethodType, path: str) -> dict:
        return {
            "method": self.describe(value.__func__, f"{path}.method"),
            "object": self.describe(value.__self__, f"{path}.object"),
        }

    def _wrapper(self, value: Any, path: str) -> dict:
        self.note(type(value).__module__)
        wrapped = self.describe(get_wrapped(value), f"{path}.wrapped")
        return {"class": name_of(type(value)), "wrapped": wrapped}

    def _alias(self, value: Any, path: str) -> dict:
        """Describes an alias of a type (as by a `type` statement)."""
        try:
            aliased = self.describe(value.__value__, f"{path}.type")
        except NameError:  # (of a type that is not defined)
            aliased = None
        parameters = [str(parameter) for parameter in value.__type_params__]
        return {"alias": value.__name__, "type": aliased, "parameters": parameters}

    def _shared(self, value: Any, path: str) -> dict:
        name = _SHARED[id(value)]
        if value is os.environ:
            self.unseen[f"{path} ({name})"] = None
        return {"name": name}

    def _named(self, value: Any, _: str) -> dict:
        self.note(value.__module__)
        return {"name": name_of(value)}

    def _module(self, value: types.ModuleType, _: str) -> dict:
        self.note(value.__name__)
        return {"module": value.__name__}


_PLAIN = (type(None), bool, int, str)
"""The types of values that are their own descriptions."""

_HASHED = (
    "string",
    "bytes",
    "boolean",
    "integer",
    "floating",
    "decimal",
    "datetime",
    "date",
    "empty",
)
"""The contents of columns of objects (as pandas names them) that pandas hashes
by their values, rather than by text that may differ in every process."""


def _get_attributes(value: Any) -> dict[str, Any]:
    """Gets the attributes that an object has, also those of slots."""
    slots = getattr(copyreg, "_slotnames")(type(value))
    found = {name: getattr(value, name) for name in slots if hasattr(value, name)}
    return {**found, **getattr(value, "__dict__", {})}


def _is_xarray(value: Any) -> bool:
    """Whether a value is of xarray (which TAT-C does not require)."""
    xarray = sys.modules.get("xarray")
    kinds = ("Dataset", "DataArray", "Variable")
    return xarray is not None and isinstance(
        value, tuple(getattr(xarray, kind) for kind in kinds if hasattr(xarray, kind))
    )


def _is_exactly(*kinds: type) -> Callable[[Any], bool]:
    """Gets a test of whether a value is of a type, but not of one based on it
    (which may have attributes and methods)."""
    return lambda value: type(value) in kinds


_RULES: tuple[
    tuple[tuple[type, ...] | Callable[[Any], bool], Callable, bool | None], ...
] = (
    # (before others, as an object that describes itself may be any of them)
    (has_fingerprint, Describer._fingerprinted, False),
    ((enum.Enum,), Describer._member, None),
    (lambda value: id(value) in _SHARED, Describer._shared, None),
    # values by their content: floats by their representation, which is exact
    (_is_exactly(*_PLAIN), lambda _, value, __: value, None),
    (_is_exactly(float), lambda _, value, __: repr(value), None),
    ((np.generic,), Describer._scalar, None),
    ((datetime, date, time), lambda _, value, __: value.isoformat(), None),
    ((timedelta,), lambda _, value, __: {"seconds": value.total_seconds()}, None),
    (
        _is_exactly(bytes, bytearray),
        lambda _, value, __: {"bytes": digest(bytes(value))},
        None,
    ),
    (_is_exactly(complex), lambda _, value, __: {"complex": repr(value)}, None),
    ((pd.DataFrame, pd.Series), Describer._frame, False),
    ((np.ndarray,), Describer._array, False),
    (_is_xarray, Describer._xarray, False),
    (
        (shapely.Geometry,),
        lambda _, value, __: {"geometry": value.geom_type, "data": digest(value.wkb)},
        None,
    ),
    (_is_exactly(list, tuple), Describer._sequence, False),
    (_is_exactly(set, frozenset), Describer._set, False),
    (_is_exactly(dict, types.MappingProxyType), Describer._mapping, False),
    # functions, classes, and modules: the study's own by their code, and others
    # by their names (see `tatc.tradespace.fingerprint._code`)
    ((types.FunctionType,), Describer._function, True),
    ((types.MethodType,), Describer._method, False),
    ((types.BuiltinFunctionType,), Describer._built_in, None),
    ((types.ModuleType,), Describer._module, None),
    (is_own_class, describe_class, True),
    (
        lambda value: isinstance(value, type) and get_origin(value) is None,
        Describer._named,
        None,
    ),
    (lambda value: type(value).__name__ == "TypeAliasType", Describer._alias, True),
    (
        # (but those that keep arguments, which their state has)
        lambda value: get_wrapped(value) is not None
        and not isinstance(value, (functools.partial, np.vectorize))
        and not is_own_class(type(value)),
        Describer._wrapper,
        True,
    ),
    # objects: those of the study's own classes once, as they may refer to one
    # another by many paths, and any others by their state
    (
        lambda value: isinstance(value, BaseModel) and is_own_class(type(value)),
        Describer._model,
        True,
    ),
    ((BaseModel,), Describer._model, False),
    (
        lambda value: dataclasses.is_dataclass(value) and not isinstance(value, type),
        Describer._dataclass,
        False,
    ),
    (lambda _: True, Describer._object, True),
)
"""What values are described by: a test (types, or a predicate), the rule of the
values that match it, and whether each is described once (`True`), wherever it
is met (`False`), or never refers to itself (`None`). The first test applies."""


def describe_all(values: Mapping[str, Any]) -> tuple[Describer, dict[str, Any]]:
    """
    Describes the values that a study is given, by name, again if pydantic
    completes a class that was described before it was complete.
    """
    while True:
        describer = Describer()
        described = {
            name: describer.describe_given(value, name)
            for name, value in values.items()
        }
        if not describer.completed:
            return describer, described
