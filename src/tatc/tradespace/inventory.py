"""
Inventories of trade studies: the values and functions that define a study,
as tables to read, rather than as a key to compare (see
`tatc.tradespace.fingerprint`), which `record_study` records.

An inventory finds the values where the study holds them: in its design
space, in its other arguments (such as the period of its observations and
the cost model of its plan), and in what its own functions refer to (the
globals of its modules, what they import themselves, the values they close
over, and their defaults, but those that a partial function replaces). The
study's own classes, whose objects it holds or makes, are listed with its
functions, by the code of their methods, and the values that these refer to
and the public constants of the classes with its values. A value within
others is named by its path, such as `plan.sizing.specific_impulse`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import ast
import dataclasses
import functools
import inspect
import itertools
import re
import sys
import textwrap
import types
from collections.abc import Callable, Iterable, Iterator, Mapping
from datetime import date, time, timedelta
from enum import Enum
from pathlib import Path, PurePath
from typing import Any, Literal, get_args, get_origin

import numpy as np
import pandas as pd
import shapely
from pydantic import BaseModel
from pydantic_core import PydanticUndefined

from ..catalog import InstrumentEntry, SystemEntry
from .fingerprint import (
    _attribute,
    _has_contents,
    _has_fingerprint,
    _is_own_class,
    _wrapped,
)
from .nodes import (
    Categorical,
    Choice,
    Derived,
    Fixed,
    Group,
    Integer,
    Node,
    Real,
    Repeat,
    Subset,
    Uncertain,
    Variable,
)
from .sources import (
    _LOCAL_LOADS,
    _ROOT,
    _global_names,
    _is_own_file,
    _is_own_module,
    _is_tatc_module,
    _loaded_names,
    _local_imports,
)
from .statistics import Statistic

_MAX_ITEMS = 50
"""The most items of a container listed one by one: a row counts the rest."""

_MAX_DEPTH = 12
"""The deepest nesting listed, beyond which a value is given by its type."""

_MAX_TEXT = 200
"""The most characters of the text of a value given by its representation."""

_UNITS = (
    "decimal degrees",
    "degrees",
    "degrees per second",
    "degrees per second squared",
    "degrees/second",
    "degrees/second^2",
    "degrees/second^3",
    "meters",
    "meters per second",
    "meters/second",
    "square meters",
    "seconds",
    "years",
    "per year",
    "per square meter per year",
    "kelvins",
    "watts",
    "watt-hours",
    "hertz",
    "bits",
    "bits per second",
    "bits per second per hertz",
    "square degrees",
    "km",
    "m",
    "m/s",
    "kg",
    "kg/m^2",
    "kg/m^3",
    "kg/W",
    "W/kg",
    "W/m^2",
    "W",
    "Wh",
    "dB",
    "dBi",
    "dBW",
    "dB/K",
    "K",
    "s",
)
"""The units that the descriptions of parameters give in parentheses."""

_WORDS = (
    "degrees per second",
    "meters per second",
    "degrees",
    "meters",
    "seconds",
    "years",
)
"""The units that a description may qualify with other words (those that begin
with others first)."""

_FURTHER = ("per", "of", "squared", "cubed", "times")
"""The words after units that make them other units (such as the `per` of
"meters per hour"), rather than qualify them."""

_PARENTHESES = re.compile(r"\(([^()]*)\)")
_ARGUMENT = re.compile(r"^(\*{0,2}\w+)(?: \(.*?\))?: (.*)$")


def _first_sentence(text: str) -> str:
    """Gets the first sentence of a description, on one line."""
    text = " ".join(text.split())
    return _short(re.split(r"(?<=[.:])\s", text, maxsplit=1)[0].rstrip(".:"))


def _units_in(description: str) -> str:
    """Gets the units that a description gives in parentheses, or `""`."""
    for found in _PARENTHESES.findall(description):
        units = re.split(r"[,;]", found, maxsplit=1)[0].strip()
        if units in _UNITS:
            return units
        # (such as the meters of "meters above the mean radius")
        for words in _WORDS:
            if units.startswith(words + " "):
                if units[len(words) :].split()[0] not in _FURTHER:
                    return words
    return ""


@functools.cache
def _arguments_in(kind: type) -> dict[str, str]:
    """
    Gets the descriptions of the arguments of a class by its docstring
    (those of its section `Args:`), by name.
    """
    # (which is a descriptor of a class whose objects have their own)
    doc = inspect.cleandoc(kind.__doc__ if isinstance(kind.__doc__, str) else "")
    _, _, section = doc.partition("\nArgs:\n")
    found: dict[str, str] = {}
    name = ""
    for line in section.splitlines():
        if line and not line.startswith(" "):  # the next section
            break
        line = line[4:]
        if line.startswith(" ") or not line:
            if name:
                found[name] += " " + line.strip()
            continue
        # (the type of an argument may take several lines)
        match = _ARGUMENT.match(line)
        name = match[1] if match else ""
        if match:
            found[name] = match[2]
    return found


def _fields_of(value: Any) -> Iterator[tuple[str, Any, str, bool]] | None:
    """
    Gets the fields of a value that has some: the name, value, and
    description of each, and whether it is a default of TAT-C (rather than of
    a class of the study's own, whose defaults the study gives). They are
    those of a
    pydantic model (but its constant fields, such as its type), of a
    dataclass (but those that do not change results, such as directories of
    caches), of an object that describes itself (see
    `tatc.tradespace.fingerprint`), or of an object of a class of the study's
    own (its public attributes), or `None` if the value has no fields.
    """
    kind = type(value)
    texts = _arguments_in(kind)
    if isinstance(value, BaseModel):
        return (
            (
                name,
                getattr(value, name),
                field.description or texts.get(name, ""),
                name not in value.model_fields_set and _is_tatc_field(kind, name),
            )
            for name, field in kind.model_fields.items()
            if not (
                get_origin(field.annotation) is Literal
                and len(get_args(field.annotation)) == 1
            )
        )
    if dataclasses.is_dataclass(value):
        return (
            (
                field.name,
                getattr(value, field.name),
                texts.get(field.name, ""),
                _is_default(field, getattr(value, field.name))
                and _is_tatc_field(kind, field.name),
            )
            for field in dataclasses.fields(value)
            if field.metadata.get("fingerprint", True) or field.metadata.get("record")
        )
    if _has_fingerprint(value):
        described = value.__fingerprint__()
        if isinstance(described, Mapping):
            return ((str(name), item, "", False) for name, item in described.items())
        return None
    if _is_own_module(kind.__module__):
        attributes = _attributes_of(value)
        if attributes:
            return (
                (name, item, texts.get(name, ""), False)
                for name, item in attributes.items()
            )
    return None


def _attributes_of(value: Any) -> dict[str, Any]:
    """Gets the public attributes of an object, by name (also those of the
    `__slots__` of its class)."""
    names = list(getattr(value, "__dict__", {}))
    for kind in type(value).__mro__:
        slots = vars(kind).get("__slots__", ())
        names += [slots] if isinstance(slots, str) else list(slots)
    return {
        name: getattr(value, name)
        for name in dict.fromkeys(names)
        if not name.startswith("_") and hasattr(value, name)
    }


def _model_fields(kind: type) -> Mapping[str, Any]:
    """Gets the fields of a class of a pydantic model or a dataclass (or none,
    of others), by name."""
    if issubclass(kind, BaseModel):
        return kind.model_fields
    return getattr(kind, "__dataclass_fields__", {})


def _is_tatc_field(kind: type, name: str) -> bool:
    """
    Whether the default of a field of a class is TAT-C's: that of a class of
    TAT-C, or one that a class of the study's own inherits from it.
    """
    base = next((c for c in kind.__mro__ if _is_tatc_module(c.__module__)), None)
    if base is None or base is kind:
        return base is kind
    field, inherited = _model_fields(kind)[name], _model_fields(base).get(name)
    return inherited is not None and (
        repr(field.default) == repr(inherited.default)
        and field.default_factory is inherited.default_factory
    )


def _is_default(field: dataclasses.Field, value: Any) -> bool:
    """Whether the value of a field of a dataclass is its default."""
    default = field.default
    if default is dataclasses.MISSING:
        if field.default_factory is dataclasses.MISSING:
            return False
        default = field.default_factory()
    if value is default:
        return True
    try:
        return type(value) is type(default) and bool(value == default)
    except (TypeError, ValueError):  # such as of arrays
        return False


_PLAIN = (bool, int, float, str, date, time, timedelta, np.generic)


def _plain(value: Any) -> Any:
    """Gets a plain value as a number, a boolean, or text."""
    if isinstance(value, np.generic) and not isinstance(
        value, (np.datetime64, np.timedelta64)
    ):
        value = value.item()
    if isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, (date, time)):
        return value.isoformat()  # (a datetime is a date)
    return str(value)


def _short(text: str) -> str:
    """Shortens text that is longer than a value should be to read."""
    text = " ".join(text.split())
    return text if len(text) <= _MAX_TEXT else text[: _MAX_TEXT - 4] + " ..."


def _describe(value: Any) -> str:
    """
    Gets the text of a value that is not plain: of data, of an entry of the
    catalog by its identifier, of a function by its name, and of others by
    their representation, or their type if it has none of its own.
    """
    if value is None:
        return "none"
    data = _data(value)
    if data is not None:
        return data
    if isinstance(value, (InstrumentEntry, SystemEntry)):
        return f"catalog entry {value.id}"
    if isinstance(value, type) or _is_function(value):
        return name_of(value)
    try:
        text = repr(value)
    except Exception:  # pylint: disable=broad-exception-caught
        text = ""
    # (that of `object` has only the address of the object)
    return type(value).__qualname__ if not text or " at 0x" in text else _short(text)


def _is_text(value: Any) -> bool:
    """Whether the text of a value (see `_describe`) says all of it: that of a
    plain value, of an entry of the catalog, or of a short sequence."""
    if value is None or isinstance(value, (*_PLAIN, InstrumentEntry, SystemEntry)):
        return True
    return (
        isinstance(value, (list, tuple, set, frozenset))
        and all(item is None or isinstance(item, _PLAIN) for item in value)
        and not _describe(value).endswith(" ...")
    )


def _data(value: Any) -> str | None:
    """
    Gets the text of data (a table, an array, or a geometry), or `None` if a
    value is none of these.
    """
    if isinstance(value, pd.DataFrame):
        columns = ", ".join(map(str, value.columns))
        return _short(f"table of {len(value)} rows: {columns}")
    if isinstance(value, (pd.Series, pd.Index)):
        return f"{len(value)} values ({value.dtype})"
    if isinstance(value, np.ndarray):
        if value.size <= 12:
            return " ".join(str(value.tolist()).split())
        shape = " x ".join(map(str, value.shape))
        if value.dtype.kind in "iuf":
            low, high = np.nanmin(value), np.nanmax(value)
            return f"{shape} values from {number_text(low)} to {number_text(high)}"
        return f"{shape} values ({value.dtype})"
    if isinstance(value, shapely.Geometry):
        text = value.wkt
        if len(text) <= _MAX_TEXT:
            return text
        bounds = ", ".join(f"{bound:g}" for bound in value.bounds)
        return f"{value.geom_type} within ({bounds})"
    return None


def name_of(function: Callable) -> str:
    """
    Gets the name of a function, with the arguments that a partial function
    gives it.

    Args:
        function (Callable): The function.

    Returns:
        str: the name, such as `collect_observations` or
            `partial(score, scale=2)`
    """
    if isinstance(function, functools.partial):
        given = [_short(repr(value)) for value in function.args]
        given += [f"{k}={_short(repr(v))}" for k, v in function.keywords.items()]
        return f"partial({', '.join([name_of(function.func), *given])})"
    name = getattr(function, "__qualname__", type(function).__qualname__)
    return name.rpartition("<locals>.")[2]


def _source_of(function: types.FunctionType) -> str:
    """
    Gets the source of a function (of a lambda, the lines of its statement),
    or `""` if there is none (such as of a function that is not in a file).
    """
    try:
        # (by its code: `inspect` gives that of the function that it wraps, if any)
        return textwrap.dedent(inspect.getsource(function.__code__)).rstrip()
    except (OSError, TypeError, SyntaxError, IndentationError):
        return ""


def _class_source_of(kind: type) -> str:
    """
    Gets the source of a class, or `""` if there is none. It is found by the
    methods of the class, if it has some, or else in the cells of a notebook,
    as `inspect` finds none of the classes of notebooks.
    """
    try:
        for method in _methods_of(kind):
            lines, _ = inspect.findsource(method.__code__)
            line = method.__code__.co_firstlineno
            if text := _find_class("".join(lines), kind.__name__, line):
                return text
        if kind.__module__ == "__main__" and (text := _cell_source_of(kind)):
            return text
        return textwrap.dedent(inspect.getsource(kind)).rstrip()
    except (OSError, TypeError, SyntaxError, IndentationError):
        return ""


def _find_class(source: str, name: str, line: int | None = None) -> str:
    """
    Gets the source of the last class of a name in the source of a module (or
    the innermost of those around a line), or `""` if there is none.
    """
    found = [
        node
        for node in ast.walk(ast.parse(source))
        if isinstance(node, ast.ClassDef)
        and node.name == name
        and (line is None or node.lineno <= line <= (node.end_lineno or 0))
    ]
    if not found:
        return ""
    node = max(found, key=lambda node: node.lineno)
    first = min([node.lineno, *(d.lineno for d in node.decorator_list)])
    # (not by `splitlines`, which also splits at other characters than Python)
    lines = source.split("\n")[first - 1 : node.end_lineno]
    return textwrap.dedent("\n".join(lines)).rstrip()


def _cell_source_of(kind: type) -> str:
    """
    Gets the source of a class of a notebook from the last cell run that
    defines it (of which IPython keeps the source, as `_ih`), or `""` if there
    is none, or if the notebook has since given its name to another value.
    """
    names = vars(sys.modules["__main__"])
    if names.get(kind.__qualname__) is not kind:  # (or it is within another)
        return ""
    for cell in reversed(names.get("_ih") or []):
        try:
            if text := _find_class(cell, kind.__name__):
                return text
        except SyntaxError:  # of a cell that did not run
            continue
    return ""


def _is_own_code(function: types.FunctionType) -> bool:
    """
    Whether the code of a function is of the study's own (see
    `_is_own_module`), rather than that of a decorator of an installed module,
    whose wrappers have the names of the modules of what they wrap.
    """
    file = function.__code__.co_filename
    return (
        _is_own_module(function.__module__)
        and _is_own_file(file)
        and not Path(file).resolve().is_relative_to(_ROOT)
    )


_ANNOTATE = ("__annotate__", "__annotate_func__")
"""The functions of classes that compute annotations (from Python 3.14)."""


def _methods_of(kind: type) -> Iterator[types.FunctionType]:
    """
    Gets the methods of the study's own that a class defines (and the
    functions of its properties), but those that are generated, such as the
    `__init__` of a dataclass.
    """
    for name, member in vars(kind).items():
        if isinstance(member, property):
            functions = [member.fget, member.fset, member.fdel]
        elif isinstance(member, functools.cached_property):
            functions = [member.func]
        else:
            if isinstance(member, (staticmethod, classmethod)):
                member = member.__func__
            functions = [_wrapped(member) or member]
        for function in functions:
            if not isinstance(function, types.FunctionType) or name in _ANNOTATE:
                continue
            generated = function.__code__.co_filename == "<string>" and (
                name.startswith("__") and name != "__call__"
            )
            if _is_own_code(function) and not generated:
                yield function


def _constants_of(kind: type) -> Iterator[tuple[str, Any]]:
    """
    Gets the public constants that a class defines (or the members of an
    enumeration), by name: its values, but the defaults of its fields.
    """
    if issubclass(kind, Enum):
        yield from kind.__members__.items()
        return
    for name, value in vars(kind).items():
        if name.startswith("_") or name in _model_fields(kind):
            continue
        if name.startswith("model_") and issubclass(kind, BaseModel):
            continue  # (what pydantic keeps of its models)
        if hasattr(type(value), "__get__"):  # such as a method, or a field
            continue
        if (
            isinstance(value, (*_PLAIN, Mapping, list, tuple, set, frozenset))
            or _data(value) is not None
            or (not isinstance(value, type) and _fields_of(value) is not None)
        ):
            yield name, value


def _defaults_of(kind: type) -> Iterator[tuple[str, Any]]:
    """Gets the defaults of the fields of a class (also of a named tuple), by
    name."""
    if issubclass(kind, tuple):
        yield from getattr(kind, "_field_defaults", {}).items()
    missing = (dataclasses.MISSING, PydanticUndefined, None)
    for name, field in _model_fields(kind).items():
        if not any(field.default is m for m in missing[:2]):
            yield name, field.default
        elif not any(field.default_factory is m for m in missing):
            try:
                value = field.default_factory()
            except Exception:  # pylint: disable=broad-exception-caught
                continue  # (such as one by the values of other fields)
            yield name, value


def _given_by(function: functools.partial) -> frozenset[str]:
    """Gets the names of the parameters that a partial function gives."""
    try:
        signature = inspect.signature(function.func)
        given = signature.bind_partial(*function.args, **function.keywords)
        return frozenset({*given.arguments, *function.keywords})
    except (TypeError, ValueError):  # such as of built-in functions
        return frozenset(function.keywords)


def number_text(value: Any) -> str:
    """Gets the text of a number, without the decimals of a whole one."""
    value = _plain(value)
    whole = isinstance(value, float) and value.is_integer() and abs(value) < 1e15
    return str(int(value) if whole else value)


def _bound(value: Any) -> str:
    """Gets the text of a bound of a design variable."""
    return "a function of the design" if callable(value) else number_text(value)


def _options(node: Categorical | Subset) -> str:
    """Gets the text of every option of a design variable."""
    if callable(node.options):
        return "options by a function of the design"
    return ", ".join(
        number_text(option) if isinstance(option, _PLAIN) else _describe(option)
        for option in node.options
    )


def _size_text(size: Any) -> str:
    """Gets the text of the numbers of options that a subset may have."""
    if isinstance(size, Categorical):
        return _options(size)
    if isinstance(size, Integer):
        return f"{_bound(size.low)} to {_bound(size.high)}"
    return str(size)


def describe_domain(node: Variable) -> tuple[str, str]:
    """
    Describes the values that a design variable may take.

    Args:
        node (Variable): The design variable.

    Returns:
        tuple[str, str]: the kind of the variable, such as `integer`, and its
            values, such as `1 to 10 by 1`
    """
    if isinstance(node, (Real, Integer)):
        kind = "real" if isinstance(node, Real) else "integer"
        values = f"{_bound(node.low)} to {_bound(node.high)}"
        if node.step is not None:
            values += f" by {number_text(node.step)}"
        elif getattr(node, "log", False):
            values += " (continuous, logarithmic)"
        else:
            values += " (continuous)"
        return kind, values
    if isinstance(node, Subset):
        return "subset", f"{_size_text(node.size)} of: {_options(node)}"
    if isinstance(node, Categorical):
        return "categorical", _options(node)
    return type(node).__name__.lower(), _short(repr(node))


class Inventory:
    """
    The values and functions that define a trade study (see the module).

    Attributes:
        decisions (list[dict]): The design variables of the design space.
        uncertainties (list[dict]): Its uncertain parameters.
        assumptions (list[dict]): The other values, which the study fixes.
        functions (list[dict]): The functions, with the source of those of
            the study's own.
        entries (dict[tuple[str, str], InstrumentEntry | SystemEntry]): The
            entries of the catalog among the values, by kind (see
            `kind_of`) and identifier, as an instrument and a system may have
            the same.
        texts (set[str]): The text among the values and in the code of the
            study's own functions, which may identify entries of the catalog.
        catalog_kinds (set[str]): The kinds of the entries of the catalog
            that the study's own functions look up (see `kind_of`).
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(self) -> None:
        self.decisions: list[dict[str, Any]] = []
        self.uncertainties: list[dict[str, Any]] = []
        self.assumptions: list[dict[str, Any]] = []
        self.functions: list[dict[str, Any]] = []
        self.entries: dict[tuple[str, str], InstrumentEntry | SystemEntry] = {}
        self.texts: set[str] = set()
        self.catalog_kinds: set[str] = set()
        self._names: dict[str, Any] = {}  # the globals listed, by name
        self._reserved: set[str] = set()  # the names of what is not a global
        self._seen: dict[int, Any] = {}  # what is listed (kept, for its identity)
        self._paths: dict[int, str] = {}  # the names of what is listed
        self._classes: set[int] = set()  # those that have a row
        self._defaults: set[tuple[int, frozenset[str]]] = set()  # those listed

    def _first(self, value: Any, name: str = "") -> bool:
        """Whether an object is not listed yet (and notes that it is, by its
        name, if it has one)."""
        if id(value) in self._seen:
            return False
        self._seen[id(value)] = value
        if name:
            self._paths[id(value)] = name
        return True

    def _add_same(self, row: Callable[[str], None], name: str, value: Any) -> None:
        """Adds a row of an object that is listed by another name."""
        path = self._paths.get(id(value), name)
        if path != name:
            row(f"same as {path}")

    def leave(self, value: Any) -> None:
        """
        Leaves out the values within an object, which are listed otherwise.

        Args:
            value (Any): The object.
        """
        self._first(value)

    def reserve(self, names: Iterable[str]) -> None:
        """
        Keeps names for the values of the study that have them (its design
        variables, its arguments, and its metrics), so that a global of the
        same name has another, and notes of one are not of the other.

        Args:
            names (Iterable[str]): The names, or the paths, of the values.
        """
        for name in names:
            # (and those of what holds them, such as `layout` of `layout.planes`)
            self._reserved.update((name, re.split(r"[.\[]", name, maxsplit=1)[0]))

    # design spaces

    def add_space(self, node: Node, path: str = "") -> None:
        """
        Adds the nodes of a design space, by their paths (with `[*]` for the
        index of any item of a repetition, see `generic_path`).

        Args:
            node (Node): The design space, or a node within it.
            path (str): The path of the node.
        """
        # pylint: disable=too-many-branches
        if isinstance(node, Group):
            for child, value in node.children.items():
                self.add_space(value, f"{path}.{child}" if path else child)
            for constraint in node.constraints:
                place = f" of {path}" if path else ""
                self.add_function(constraint, f"constraint{place}")
        elif isinstance(node, Choice):
            self._add_decision(path, "choice", ", ".join(node.branches))
            self.add_texts(list(node.branches))
            for branch, value in node.branches.items():
                self.add_space(value, f"{path}.{branch}")
        elif isinstance(node, Repeat):
            count = node.count if isinstance(node.count, Node) else Fixed(node.count)
            self.add_space(count, f"{path}.count")
            self.add_space(node.item, f"{path}[*]")
        elif isinstance(node, Variable):
            kind, values = describe_domain(node)
            self._add_decision(path, kind, values)
            size = getattr(node, "size", None)
            for part in ("low", "high", "options"):
                for owner in (node, size):
                    bound = getattr(owner, part, None)
                    if callable(bound):
                        self.add_function(bound, f"{part} of {path}")
                    elif part == "options" and bound is not None:
                        self._add_options(path, bound)
        elif isinstance(node, Uncertain):
            nominal = node.nominal
            if isinstance(nominal, float) and np.isnan(nominal):
                nominal = None
            distribution = node.label
            self.add_texts(nominal)
            # (the label says all of the distributions of TAT-C, but the options of
            # `Uncertain.choice`, which its sampler closes over)
            if not _is_own_function(node.sampler):
                self._add_options(path, _closed_over(node.sampler).get("options", ()))
            if distribution is None or _is_own_function(node.sampler):
                self.add_function(node.sampler, f"distribution of {path}")
            if distribution is None:
                distribution = name_of(node.sampler)
            self.reserve([path])
            self.uncertainties.append(
                {
                    "name": path,
                    "distribution": _short(distribution),
                    "nominal": None if nominal is None else self._text(nominal),
                }
            )
        elif isinstance(node, Derived):
            self.add_function(node.function, f"value of {path}")
        elif isinstance(node, Fixed):
            self.reserve([path])
            self.add(path, node.value, "design space")

    def add_scenarios(self, scenarios: Mapping[str, Mapping[str, Any]]) -> None:
        """
        Adds what the text of the values of scenarios does not describe (see
        `_add_options`), by paths such as `scenarios['low'].rule`.

        Args:
            scenarios (Mapping[str, Mapping[str, Any]]): The values that each
                scenario gives, by name.
        """
        for scenario, values in scenarios.items():
            for name, value in values.items():
                self.add_texts(value)
                if not _is_text(value):
                    self.add(f"scenarios[{scenario!r}].{name}", value, "scenarios")

    def _add_options(self, path: str, options: Iterable[Any]) -> None:
        """
        Adds the options of a value of the design space: what may identify
        entries of the catalog in them, and those that their text does not
        describe in full (functions, and objects with values of their own).
        """
        options = list(options)
        self.add_texts(options)
        for i, option in enumerate(options):
            if not _is_text(option):
                self.add(f"{path}.options[{i}]", option, "design space")

    def _add_decision(self, name: str, kind: str, values: str) -> None:
        self.reserve([name])
        self.decisions.append({"name": name, "kind": kind, "values": values})

    def _text(self, value: Any) -> Any:
        """Gets the text (or number) of a value in a cell of a table."""
        return _plain(value) if isinstance(value, _PLAIN) else _describe(value)

    # values

    def add_texts(self, value: Any) -> None:
        """
        Adds what may identify entries of the catalog in a value that is
        listed otherwise (such as an option, or a value of a scenario): its
        text, that of its items and keys, and the entries among them.

        Args:
            value (Any): The value.
        """
        if isinstance(value, str):
            self.texts.add(value)
        elif isinstance(value, (InstrumentEntry, SystemEntry)):
            self.entries[kind_of(value), value.id] = value
        elif isinstance(value, Mapping):
            self.add_texts([*value, *value.values()])
        elif isinstance(value, (list, tuple, set, frozenset)):
            for item in value:
                self.add_texts(item)

    def add(
        self,
        name: str,
        value: Any,
        part: str,
        description: str = "",
        default: bool = False,
        depth: int = 0,
    ) -> None:
        """
        Adds a value, and those within it by their paths, or the path of an
        object that is already added. A `None` is listed as `none`, and an
        empty container as `empty`, but as arguments that a study does not
        use.

        Args:
            name (str): The name of the value, or its path.
            value (Any): The value.
            part (str): The part of the study that holds it, such as
                `design space`.
            description (str): Its description.
            default (bool): Whether it is a default of TAT-C (rather than
                given by the study).
            depth (int): The number of values that it is within.
        """
        # pylint: disable=too-many-arguments, too-many-positional-arguments
        # pylint: disable=too-many-return-statements, too-many-branches
        # pylint: disable=too-many-statements

        def row(text: Any) -> None:
            self.assumptions.append(
                {
                    "name": name,
                    "value": text,
                    "units": _units_in(description),
                    "description": _first_sentence(description),
                    "part": part,
                    "default": default,
                }
            )

        if isinstance(value, (types.ModuleType, type)):
            if _is_own_class(value):
                self.add_class(value, name)
            return
        if _is_own_class(type(value)) and not (
            isinstance(value, Enum) or _is_function(value)
        ):
            self.add_class(type(value), f"class of {name}", made=False)
        listed = bool(depth) or part in ("design space", "functions")
        if value is None:
            if listed:
                row("none")
            return
        if isinstance(value, str):
            self.texts.add(value)
            if default and not value:
                return
        if isinstance(value, PurePath):
            row(value.name)  # (its directory is that of one computer)
            return
        if isinstance(value, Enum):
            row(_plain(value.value) if isinstance(value.value, _PLAIN) else value.name)
            return
        if isinstance(value, _PLAIN):
            row(_plain(value))
            return
        data = _data(value)
        if data is not None:
            row(data)
            return
        if isinstance(value, Statistic):
            row(repr(value))
            return
        if isinstance(value, (InstrumentEntry, SystemEntry)):
            self.add_texts(value)
            row(_describe(value))
            return
        if isinstance(value, Node):
            row(_short(repr(value)))
            return
        if _is_function(value):
            row(name_of(value))
            self.add_function(value, name)
            return
        if depth > _MAX_DEPTH:
            row(type(value).__qualname__)
            return
        if isinstance(value, Mapping):
            self.add_texts(list(value))  # (its values are added below)
            items = [(f"{name}[{key!r}]", item) for key, item in value.items()]
        elif isinstance(value, (list, tuple, set, frozenset)):
            if value and all(
                item is None or isinstance(item, _PLAIN) for item in value
            ):
                for item in value:
                    if isinstance(item, str):
                        self.texts.add(item)
                row(_sequence(value))
                return
            items = [(f"{name}[{i}]", item) for i, item in enumerate(value)]
        else:
            fields = _fields_of(value)
            if fields is None:
                row(_describe(value))
            elif self._first(value, name):
                for field, item, text, is_default in fields:
                    self.add(
                        f"{name}.{field}",
                        item,
                        part,
                        text,
                        default or is_default,
                        depth + 1,
                    )
            else:
                self._add_same(row, name, value)
            return
        if not items:
            if listed and not default:
                row("empty")
            return
        if not self._first(value, name):
            self._add_same(row, name, value)
        else:
            for key, item in items[:_MAX_ITEMS]:
                self.add(key, item, part, description, default, depth + 1)
            if len(items) > _MAX_ITEMS:
                row(f"{len(items)} items, of which the first {_MAX_ITEMS} are listed")

    # functions

    def _note_lookup(self, function: Any) -> None:
        """Notes the kinds of the entries of the catalog that a function of
        TAT-C looks up, if any."""
        if isinstance(function, types.FunctionType) and _is_tatc_module(
            function.__module__
        ):
            self.catalog_kinds.update(_LOOKUPS.get(function.__name__, ()))

    def add_function(
        self,
        function: Any,
        role: str,
        path: str = "",
        given: frozenset[str] = frozenset(),
    ) -> None:
        """
        Adds a function that the study is given, or that a function of its
        own refers to, and, if the function is the study's own, its source
        and the values that it refers to.

        Args:
            function (Callable): The function.
            role (str): What it is to the study, such as `build`.
            path (str): The name by which the study refers to it, of which
                the values it holds are part, or `""` for its role.
            given (frozenset[str]): The names of the parameters that a partial
                function gives it, whose defaults it does not use.
        """
        # pylint: disable=too-many-branches
        path = path or role
        self._note_lookup(function)
        if isinstance(function, type):
            self.add_class(function, role)
            return
        if isinstance(function, functools.partial):
            for i, value in enumerate(function.args):
                self.add(f"{path}({i})", value, "functions")
            for key, value in function.keywords.items():
                self.add(f"{path}.{key}", value, "functions")
            self.add_function(function.func, role, path, given | _given_by(function))
            return
        wrapped = _wrapped(function)
        if wrapped is not None:
            self.add_function(wrapped, role, path, given)
            return
        if isinstance(function, types.MethodType):
            self.add(path, function.__self__, "functions")
            function = function.__func__
        elif not isinstance(function, (types.FunctionType, types.BuiltinFunctionType)):
            if not self._first(function):
                return
            fields = _fields_of(function) or ()
            for field, item, text, default in fields:
                self.add(f"{path}.{field}", item, "functions", text, default)
            kind = type(function)
            own = _is_own_class(kind)
            self._add_row(function, role, _class_source_of(kind) if own else "")
            if own:
                self._classes.add(id(kind))
                self.add_class(kind, role, made=False)
            return
        while _is_wrapper_of_installed(function):
            function = function.__wrapped__
        own = isinstance(function, types.FunctionType) and _is_own_code(function)
        if own:
            self._add_defaults(function, given)
        if self._first(function):
            self._add_row(function, role, _source_of(function) if own else "")
            if own:
                self._add_references(function)

    def add_class(self, kind: type, role: str, made: bool = True) -> None:
        """
        Adds a class that the study refers to, or that an object that it
        holds is of, and, if it is of the study's own, its source, its
        constants, and the values that its methods refer to.

        Args:
            kind (type): The class.
            role (str): What it is to the study, such as `used by evaluate`.
            made (bool): Whether the study makes objects of the class, whose
                fields may take their defaults, rather than only holds one
                (whose class is not listed if it has no methods, as its
                fields say all of it).
        """
        own = _is_own_class(kind)
        methods = list(_methods_of(kind)) if own else []
        if (made or methods) and id(kind) not in self._classes:
            self._classes.add(id(kind))
            self._add_row(kind, role, _class_source_of(kind) if own else "")
        if own and made and (id(kind), frozenset()) not in self._defaults:
            self._defaults.add((id(kind), frozenset()))
            texts = _arguments_in(kind)
            for name, value in _defaults_of(kind):
                field = _model_fields(kind).get(name)
                text = getattr(field, "description", None) or texts.get(name, "")
                default = field is not None and _is_tatc_field(kind, name)
                path = f"{name_of(kind)}.{name}"
                self._add_reference(path, value, kind, True, text, default)
        if not self._first(kind) or not own:
            return
        for name, value in _constants_of(kind):
            self._add_reference(f"{name_of(kind)}.{name}", value, kind)
        for method in methods:
            self._add_defaults(method)
            self._add_references(method)
        for base in kind.__bases__:
            if _is_own_class(base):
                self.add_class(base, f"base of {name_of(kind)}", made)

    def _add_row(self, function: Any, role: str, code: str) -> None:
        """Adds a row of a function (or a class) and its source."""
        if isinstance(function, type):  # (not the description of a base)
            doc = inspect.cleandoc(function.__doc__ or "")
            if doc.startswith(f"{function.__name__}("):  # that of a dataclass
                doc = ""
        else:
            doc = inspect.getdoc(function) or ""
        self.functions.append(
            {
                "name": name_of(function),
                "role": role,
                "module": getattr(function, "__module__", None) or "",
                "description": _first_sentence(doc.split("\n\n", 1)[0]),
                "code": code,
            }
        )

    def _add_defaults(
        self, function: types.FunctionType, given: frozenset[str] = frozenset()
    ) -> None:
        """Adds the defaults of a function of the study's own, but those of
        the parameters `given` to it."""
        if (id(function), given) in self._defaults:
            return
        self._defaults.add((id(function), given))
        parameters = function.__code__.co_varnames[: function.__code__.co_argcount]
        values = function.__defaults__ or ()
        defaults = dict(zip(parameters[len(parameters) - len(values) :], values))
        defaults.update(function.__kwdefaults__ or {})
        for name, value in defaults.items():
            if name not in given:
                self._add_reference(f"{name_of(function)}.{name}", value, function)

    def _add_references(self, function: types.FunctionType) -> None:
        """Adds what the code of a function of the study's own refers to."""
        self.texts.update(_strings(function.__code__))
        for name, value in _closed_over(function).items():
            self._add_reference(name, value, function)
        referenced = [
            (name, function.__globals__[name], chains)
            for name, chains in _global_names(function.__code__).items()
            if name in function.__globals__  # (rather than built in, or not defined)
        ]
        if imported := _local_imports(function):
            loaded = _loaded_names(function.__code__, _LOCAL_LOADS)
            referenced += [
                (name, value, loaded.get(name, set())) for name, value in imported
            ]
        for name, value, chains in referenced:
            if not isinstance(value, types.ModuleType):
                self._add_reference(name, value, function)
                continue
            for chain in sorted(chains):
                path, item = _attribute(value, chain)
                if path:
                    own = _is_own_module(value.__name__)
                    self._add_reference(f"{name}.{path}", item, function, own)

    def _add_reference(
        self,
        name: str,
        value: Any,
        function: Callable,
        own: bool = True,
        description: str = "",
        default: bool = False,
    ) -> None:
        """
        Adds a value that a function (or a class) refers to by a name: a value
        (`own`, rather than an attribute of an installed module), or a
        function or a class of the study's own. Its description, and whether it
        is a default of TAT-C, are those of `add`.
        """
        # pylint: disable=too-many-arguments, too-many-positional-arguments
        self._note_lookup(value)
        if _is_function(value):
            if _is_own_function(value):
                self.add_function(value, f"used by {name_of(function)}", name)
            return
        if isinstance(value, type):
            if _is_own_class(value):
                self.add_class(value, f"used by {name_of(function)}")
            return
        if not own:
            return
        if self._paths.get(id(value)) == name:  # (an argument of the study)
            return
        # (another value of the name is told apart by the function's name, and
        # those of functions of the same name by a number)
        path = name
        if name in self._reserved:
            path = f"{name_of(function)}: {name}"
        for number in itertools.count(1):
            if path not in self._names:
                self._names[path] = value
                self.add(path, value, "functions", description, default)
                return
            if self._names[path] is value or _same(self._names[path], value):
                return
            path = f"{name_of(function)}: {name}"
            if number > 1:
                path += f" ({number})"


def _closed_over(function: Any) -> dict[str, Any]:
    """Gets the values that a function closes over, by name."""
    if not isinstance(function, types.FunctionType):
        return {}
    cells = zip(function.__code__.co_freevars, function.__closure__ or ())
    return {name: cell.cell_contents for name, cell in cells if _has_contents(cell)}


_LOOKUPS = {
    "build_constellation": ("instrument",),
    "build_payload": ("instrument",),
    "find_entry": ("instrument",),
    "find_reference": ("instrument",),
    "get_entry": ("instrument",),
    "get_entry_ids": ("instrument",),
    "list_entries": ("instrument",),
    "get_spacecraft": ("system",),
    "get_spacecraft_system": ("system",),
    "get_system": ("system",),
    "get_system_ids": ("system",),
    "get_transmitters": ("system",),
    "list_systems": ("system",),
}
"""The functions of TAT-C that look up entries of the catalog by their
identifiers, with the kinds of the entries (see `kind_of`)."""


def kind_of(entry: InstrumentEntry | SystemEntry) -> str:
    """Gets the kind of an entry of the catalog: `instrument` or `system`."""
    return "instrument" if isinstance(entry, InstrumentEntry) else "system"


def _is_wrapper_of_installed(function: Any) -> bool:
    """
    Whether a function is that of a decorator of an installed module that
    wraps one of the study's own, which is listed in its place.
    """
    return (
        isinstance(function, types.FunctionType)
        and _is_own_module(function.__module__)
        and not _is_own_code(function)
        and isinstance(getattr(function, "__wrapped__", None), types.FunctionType)
    )


def _is_function(value: Any) -> bool:
    """
    Whether a value is a function (or a partial function or method), or an
    object that is called as one, rather than a value with fields.
    """
    if isinstance(
        value,
        (
            types.FunctionType,
            types.BuiltinFunctionType,
            types.MethodType,
            functools.partial,
        ),
    ):
        return True
    if isinstance(value, type) or not callable(value):
        return False
    return _wrapped(value) is not None or (
        not isinstance(value, (BaseModel, Node, Statistic))
        and not dataclasses.is_dataclass(value)
        and isinstance(getattr(type(value), "__call__", None), types.FunctionType)
    )


def _is_own_function(function: Any) -> bool:
    """
    Whether a function is of the study's own (see `_is_own_module`), or gives
    arguments of the study's own to another (a partial function).
    """
    function = _wrapped(function) or function
    if isinstance(function, functools.partial):
        return True
    if isinstance(function, types.MethodType) and not isinstance(
        function.__self__, type
    ):
        return _is_own_module(type(function.__self__).__module__)
    if isinstance(
        function, (types.FunctionType, types.MethodType, types.BuiltinFunctionType)
    ):
        return _is_own_module(function.__module__)
    return _is_own_module(type(function).__module__)


def _same(value: Any, other: Any) -> bool:
    """Whether two values are plain and equal."""
    return isinstance(value, _PLAIN) and type(value) is type(other) and value == other


def _strings(code: types.CodeType) -> set[str]:
    """Gets the text in a code (and in its nested code)."""
    found = set()
    for constant in code.co_consts:
        if isinstance(constant, str):
            found.add(constant)
        elif isinstance(constant, tuple):
            found.update(item for item in constant if isinstance(item, str))
        elif isinstance(constant, types.CodeType):
            found |= _strings(constant)
    return found


def _sequence(value: Any) -> str:
    """Gets the text of a sequence (or set) of plain values."""
    items = list(value)
    if isinstance(value, (set, frozenset)):
        items = sorted(items, key=str)
    if len(items) > 12:
        numbers = [i for i in items if isinstance(i, (int, float))]
        if len(numbers) == len(items):
            return (
                f"{len(items)} values from {_plain(min(items))} to {_plain(max(items))}"
            )
    text = ", ".join("none" if i is None else str(_plain(i)) for i in items)
    if len(text) <= _MAX_TEXT:
        return text
    return f"{len(items)} values: {_short(text)}"
