"""
Inventories of trade studies: the values and functions that define a study,
as tables to read, rather than as a key to compare (see
`tatc.tradespace.fingerprint`), which `record_study` records.

An inventory finds the values where the study holds them: in its design
space, in its other arguments (such as the period of its observations and
the cost model of its plan), and in what its own functions refer to (the
globals of its modules, the values they close over, and their defaults). A
value within others is named by its path, such as
`plan.sizing.specific_impulse`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import functools
import inspect
import re
import textwrap
import types
from collections.abc import Callable, Iterator, Mapping
from datetime import date, time, timedelta
from enum import Enum
from pathlib import PurePath
from typing import Any, Literal, get_args, get_origin

import numpy as np
import pandas as pd
import shapely
from pydantic import BaseModel

from ..catalog import InstrumentEntry, SystemEntry
from .fingerprint import _attribute, _has_fingerprint, _wrapped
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
from .sources import _global_names, _imported_names, _is_own_module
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
    "meters",
    "square meters",
    "seconds",
    "years",
    "kelvins",
    "watts",
    "watt-hours",
    "hertz",
    "bits",
    "bits per second",
    "square degrees",
    "km",
    "m",
    "m/s",
    "kg",
    "kg/m^2",
    "kg/m^3",
    "kg/W",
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

_WORDS = ("degrees", "meters", "seconds", "years")
"""The units that a description may qualify with other words."""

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
        if (first := units.split(" ", maxsplit=1)[0]) in _WORDS:
            return first
    return ""


@functools.cache
def _arguments_in(kind: type) -> dict[str, str]:
    """
    Gets the descriptions of the arguments of a class by its docstring
    (those of its section `Args:`), by name.
    """
    doc = inspect.cleandoc(kind.__doc__ or "")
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
    description of each, and whether it is the default. They are those of a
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
                name not in value.model_fields_set,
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
                _is_default(field, getattr(value, field.name)),
            )
            for field in dataclasses.fields(value)
            if field.metadata.get("fingerprint", True)
        )
    if _has_fingerprint(value):
        described = value.__fingerprint__()
        if isinstance(described, Mapping):
            return ((str(name), item, "", False) for name, item in described.items())
        return None
    if _is_own_module(kind.__module__):
        attributes = {
            name: item
            for name, item in getattr(value, "__dict__", {}).items()
            if not name.startswith("_")
        }
        if attributes:
            return (
                (name, item, texts.get(name, ""), False)
                for name, item in attributes.items()
            )
    return None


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
            return f"{shape} values from {low:g} to {high:g}"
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
        return textwrap.dedent(inspect.getsource(function)).rstrip()
    except (OSError, TypeError, SyntaxError, IndentationError):
        return ""


def _number(value: Any) -> str:
    """Gets the text of a number, without the decimals of a whole one."""
    value = _plain(value)
    whole = isinstance(value, float) and value.is_integer() and abs(value) < 1e15
    return str(int(value) if whole else value)


def _bound(value: Any) -> str:
    """Gets the text of a bound of a design variable."""
    return "a function of the design" if callable(value) else _number(value)


def _options(node: Categorical | Subset) -> str:
    """Gets the text of every option of a design variable."""
    if callable(node.options):
        return "options by a function of the design"
    return ", ".join(
        "none" if option is None else _number(option) for option in node.options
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
            values += f" by {_number(node.step)}"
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
        entries (dict[str, InstrumentEntry | SystemEntry]): The entries of
            the catalog among the values, by identifier.
        texts (set[str]): The text among the values and in the code of the
            study's own functions, which may identify entries of the catalog.
        reads_catalog (bool): Whether the study's own functions refer to the
            catalog.
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(self) -> None:
        self.decisions: list[dict[str, Any]] = []
        self.uncertainties: list[dict[str, Any]] = []
        self.assumptions: list[dict[str, Any]] = []
        self.functions: list[dict[str, Any]] = []
        self.entries: dict[str, InstrumentEntry | SystemEntry] = {}
        self.texts: set[str] = set()
        self.reads_catalog = False
        self._names: dict[str, Any] = {}  # the globals listed, by name
        self._seen: dict[int, Any] = {}  # what is listed (kept, for its identity)

    def _first(self, value: Any) -> bool:
        """Whether an object is not listed yet (and notes that it is)."""
        if id(value) in self._seen:
            return False
        self._seen[id(value)] = value
        return True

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
                        self.texts.update(o for o in bound if isinstance(o, str))
        elif isinstance(node, Uncertain):
            nominal = node.nominal
            if isinstance(nominal, float) and np.isnan(nominal):
                nominal = None
            distribution = node.label
            if distribution is None:
                distribution = name_of(node.sampler)
                self.add_function(node.sampler, f"distribution of {path}")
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
            self.add(path, node.value, "design space")

    def _add_decision(self, name: str, kind: str, values: str) -> None:
        self.decisions.append({"name": name, "kind": kind, "values": values})

    def _text(self, value: Any) -> Any:
        """Gets the text (or number) of a value in a cell of a table."""
        if isinstance(value, _PLAIN):
            return _plain(value)
        return _data(value) or _short(repr(value))

    # values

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
        Adds a value, and those within it by their paths, but objects that
        are already added. A `None` is listed as `none` within others (such
        as the options of a model that are not used, or left to TAT-C).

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
            return
        if value is None:
            if depth or part == "design space":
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
            self.entries[value.id] = value
            row(f"catalog entry {value.id}")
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
                row(type(value).__qualname__)
            elif self._first(value):
                for field, item, text, is_default in fields:
                    self.add(
                        f"{name}.{field}",
                        item,
                        part,
                        text,
                        default or is_default,
                        depth + 1,
                    )
            return
        if not items:
            return
        if self._first(value):
            for key, item in items[:_MAX_ITEMS]:
                self.add(key, item, part, description, default, depth + 1)
            if len(items) > _MAX_ITEMS:
                row(f"{len(items)} items, of which the first {_MAX_ITEMS} are listed")

    # functions

    def add_function(self, function: Any, role: str, path: str = "") -> None:
        """
        Adds a function that the study is given, or that a function of its
        own refers to, and, if the function is the study's own, its source
        and the values that it refers to.

        Args:
            function (Callable): The function.
            role (str): What it is to the study, such as `build`.
            path (str): The name by which the study refers to it, of which
                the values it holds are part, or `""` for its role.
        """
        path = path or role
        if isinstance(function, functools.partial):
            for i, value in enumerate(function.args):
                self.add(f"{path}({i})", value, "functions")
            for key, value in function.keywords.items():
                self.add(f"{path}.{key}", value, "functions")
            self.add_function(function.func, role, path)
            return
        wrapped = _wrapped(function)
        if wrapped is not None:
            self.add_function(wrapped, role, path)
            return
        if isinstance(function, types.MethodType):
            owner = function.__self__
            if not isinstance(owner, type):
                self.add(path, owner, "functions")
            function = function.__func__
        elif not isinstance(function, (types.FunctionType, types.BuiltinFunctionType)):
            if not self._first(function):
                return
            fields = _fields_of(function) or ()
            for field, item, text, default in fields:
                self.add(f"{path}.{field}", item, "functions", text, default)
            self._add_function(function, role, type(function).__call__)
            return
        if self._first(function):
            self._add_function(function, role, function)

    def _add_function(self, function: Any, role: str, code: Any) -> None:
        """Adds a row of a function, and what its code refers to if it is
        the study's own."""
        module = getattr(function, "__module__", None) or ""
        own = isinstance(code, types.FunctionType) and _is_own_module(code.__module__)
        doc = inspect.getdoc(function) or ""
        self.functions.append(
            {
                "name": name_of(function),
                "role": role,
                "module": module,
                "description": _first_sentence(doc.split("\n\n", 1)[0]),
                "code": _source_of(code) if own else "",
            }
        )
        if own:
            self._add_references(code)

    def _add_references(self, function: types.FunctionType) -> None:
        """Adds what the code of a function of the study's own refers to."""
        self.texts.update(_strings(function.__code__))
        for name, value in zip(
            function.__code__.co_freevars, function.__closure__ or ()
        ):
            try:
                self._add_reference(name, value.cell_contents, function)
            except ValueError:  # an empty cell
                continue
        parameters = function.__code__.co_varnames[: function.__code__.co_argcount]
        defaults = function.__defaults__ or ()
        given = dict(zip(parameters[len(parameters) - len(defaults) :], defaults))
        given.update(function.__kwdefaults__ or {})
        for name, value in given.items():
            self._add_reference(f"{name_of(function)}.{name}", value, function)
        self.reads_catalog |= any(
            f"{module}.".startswith("tatc.catalog.")
            or (module == "tatc" and "catalog" in names)
            for module, _, names in _imported_names(function.__code__)
        )
        for name, chains in _global_names(function.__code__).items():
            if name not in function.__globals__:  # built in, or not defined
                continue
            value = function.__globals__[name]
            if not isinstance(value, types.ModuleType):
                self._add_reference(name, value, function)
                continue
            for chain in chains:
                path, item = _attribute(value, chain)
                if path:
                    own = _is_own_module(value.__name__)
                    self._add_reference(f"{name}.{path}", item, function, own)

    def _add_reference(
        self, name: str, value: Any, function: types.FunctionType, own: bool = True
    ) -> None:
        """
        Adds a value that a function refers to by a name: a value (`own`,
        rather than an attribute of an installed module), or a function of
        the study's own.
        """
        module = getattr(value, "__module__", None) or ""
        if isinstance(module, str) and module.startswith("tatc.catalog"):
            self.reads_catalog = True
        if _is_function(value):
            if _is_own_function(value):
                self.add_function(value, f"used by {name_of(function)}", name)
            return
        if not own:
            return
        # (another value of the name is told apart by the function's name)
        for path in (name, f"{name_of(function)}: {name}"):
            if path not in self._names:
                self._names[path] = value
                self.add(path, value, "functions")
                return
            if self._names[path] is value or _same(self._names[path], value):
                return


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
