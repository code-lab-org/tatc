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

import functools
import inspect
import itertools
import re
import types
from collections.abc import Callable, Iterable, Mapping
from enum import Enum
from typing import Any, NamedTuple

import numpy as np

from ..catalog import InstrumentEntry, SystemEntry
from ._fields import (
    arguments_in,
    constants_of,
    defaults_of,
    fields_of,
    get_model_fields,
    is_tatc_field,
)
from ._functions import (
    class_source_of,
    given_by,
    is_function,
    is_own_code,
    is_own_function,
    is_wrapper_of_installed,
    methods_of,
    source_of,
    strings_in,
)
from ._texts import (
    PLAIN,
    describe,
    describe_domain,
    first_sentence,
    is_text,
    name_of,
    sequence_text,
    shorten,
    simple_text,
    text_of,
    units_in,
)
from .nodes import (
    Choice,
    Derived,
    Fixed,
    Group,
    Node,
    Repeat,
    Uncertain,
    Variable,
)
from .sources import (
    LOCAL_LOADS,
    get_attribute,
    get_closure,
    get_global_names,
    get_loaded_names,
    get_local_imports,
    get_wrapped,
    is_own_class,
    is_own_module,
    is_tatc_module,
)

_MAX_ITEMS = 50
"""The most items of a container listed one by one: a row counts the rest."""

_MAX_DEPTH = 12
"""The deepest nesting listed, beyond which a value is given by its type."""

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


class _Place(NamedTuple):
    """The place of a value in a study (see `Inventory.add`), and the number of
    values that it is within (its `depth`)."""

    name: str
    part: str
    description: str = ""
    default: bool = False
    depth: int = 0

    @property
    def is_listed_empty(self) -> bool:
        """Whether a value of the place is listed if it is `None` or empty,
        unlike an argument that a study does not use."""
        return bool(self.depth) or self.part in ("design space", "functions")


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

    def _add_same(self, value: Any, place: _Place) -> None:
        """Adds a row of an object that is listed by another name."""
        path = self._paths.get(id(value), place.name)
        if path != place.name:
            self._add_assumption(f"same as {path}", place)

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
            self._add_variable(node, path)
        elif isinstance(node, Uncertain):
            self._add_uncertain(node, path)
        elif isinstance(node, Derived):
            self.add_function(node.function, f"value of {path}")
        elif isinstance(node, Fixed):
            self.reserve([path])
            self.add(path, node.value, "design space")

    def _add_variable(self, node: Variable, path: str) -> None:
        """Adds a design variable, and the functions of its bounds and the
        options that its text does not describe."""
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

    def _add_uncertain(self, node: Uncertain, path: str) -> None:
        """Adds an uncertain parameter, and the function of its distribution,
        unless its label says what it is."""
        nominal = node.nominal
        if isinstance(nominal, float) and np.isnan(nominal):
            nominal = None
        distribution = node.label
        self.add_texts(nominal)
        # (the label says all of the distributions of TAT-C, but the options of
        # `Uncertain.choice`, which its sampler closes over)
        if not is_own_function(node.sampler):
            self._add_options(path, get_closure(node.sampler).get("options", ()))
        if distribution is None or is_own_function(node.sampler):
            self.add_function(node.sampler, f"distribution of {path}")
        if distribution is None:
            distribution = name_of(node.sampler)
        self.reserve([path])
        self.uncertainties.append(
            {
                "name": path,
                "distribution": shorten(distribution),
                "nominal": None if nominal is None else text_of(nominal),
            }
        )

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
                if not is_text(value):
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
            if not is_text(option):
                self.add(f"{path}.options[{i}]", option, "design space")

    def _add_decision(self, name: str, kind: str, values: str) -> None:
        self.reserve([name])
        self.decisions.append({"name": name, "kind": kind, "values": values})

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
        """
        # pylint: disable=too-many-arguments, too-many-positional-arguments
        self._add_value(value, _Place(name, part, description, default))

    def _add_assumption(self, text: Any, place: _Place) -> None:
        """Adds the row of a value, by its text (or number)."""
        self.assumptions.append(
            {
                "name": place.name,
                "value": text,
                "units": units_in(place.description),
                "description": first_sentence(place.description),
                "part": place.part,
                "default": place.default,
            }
        )

    def _add_value(self, value: Any, place: _Place) -> None:
        """Adds a value (see `add`) by its kind: one that a row says all of, a
        function, a container, or an object with fields."""
        # pylint: disable=too-many-branches
        if isinstance(value, (types.ModuleType, type)):
            if is_own_class(value):
                self.add_class(value, place.name)
            return
        if is_own_class(type(value)) and not (
            isinstance(value, Enum) or is_function(value)
        ):
            self.add_class(type(value), f"class of {place.name}", made=False)
        if value is None:
            if place.is_listed_empty:
                self._add_assumption("none", place)
            return
        if isinstance(value, (str, InstrumentEntry, SystemEntry)):
            self.add_texts(value)
        if isinstance(value, str) and place.default and not value:
            return
        text = simple_text(value)
        if text is not None:
            self._add_assumption(text, place)
        elif is_function(value):
            self._add_assumption(name_of(value), place)
            self.add_function(value, place.name)
        elif place.depth > _MAX_DEPTH:
            self._add_assumption(type(value).__qualname__, place)
        elif isinstance(value, (Mapping, list, tuple, set, frozenset)):
            self._add_items(value, place)
        else:
            self._add_fields(value, place)

    def _add_items(self, value: Mapping | Iterable, place: _Place) -> None:
        """Adds the items of a container, or one row of those of a sequence of
        plain values."""
        name = place.name
        if isinstance(value, Mapping):
            self.add_texts(list(value))  # (its values are added below)
            items = [(f"{name}[{key!r}]", item) for key, item in value.items()]
        elif value and all(item is None or isinstance(item, PLAIN) for item in value):
            self.add_texts(value)
            self._add_assumption(sequence_text(value), place)
            return
        else:
            items = [(f"{name}[{i}]", item) for i, item in enumerate(value)]
        if not items:
            if place.is_listed_empty and not place.default:
                self._add_assumption("empty", place)
            return
        if not self._first(value, name):
            self._add_same(value, place)
            return
        for path, item in items[:_MAX_ITEMS]:
            self._add_value(item, place._replace(name=path, depth=place.depth + 1))
        if len(items) > _MAX_ITEMS:
            self._add_assumption(
                f"{len(items)} items, of which the first {_MAX_ITEMS} are listed", place
            )

    def _add_fields(self, value: Any, place: _Place) -> None:
        """Adds the fields of an object, or its text if it has none."""
        fields = fields_of(value)
        if fields is None:
            self._add_assumption(describe(value), place)
        elif self._first(value, place.name):
            for field, item, text, is_default in fields:
                self._add_value(
                    item,
                    _Place(
                        f"{place.name}.{field}",
                        place.part,
                        text,
                        place.default or is_default,
                        place.depth + 1,
                    ),
                )
        else:
            self._add_same(value, place)

    # functions

    def _note_lookup(self, function: Any) -> None:
        """Notes the kinds of the entries of the catalog that a function of
        TAT-C looks up, if any."""
        if isinstance(function, types.FunctionType) and is_tatc_module(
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
            self.add_function(function.func, role, path, given | given_by(function))
            return
        wrapped = get_wrapped(function)
        if wrapped is not None:
            self.add_function(wrapped, role, path, given)
            return
        if isinstance(function, types.MethodType):
            self.add(path, function.__self__, "functions")
            function = function.__func__
        elif not isinstance(function, (types.FunctionType, types.BuiltinFunctionType)):
            self._add_callable(function, role, path)
            return
        while is_wrapper_of_installed(function):
            function = function.__wrapped__
        own = isinstance(function, types.FunctionType) and is_own_code(function)
        if own:
            self._add_defaults(function, given)
        if self._first(function):
            self._add_row(function, role, source_of(function) if own else "")
            if own:
                self._add_references(function)

    def _add_callable(self, function: Any, role: str, path: str) -> None:
        """Adds an object that is called as a function, with its fields."""
        if not self._first(function):
            return
        fields = fields_of(function) or ()
        for field, item, text, default in fields:
            self.add(f"{path}.{field}", item, "functions", text, default)
        kind = type(function)
        own = is_own_class(kind)
        self._add_row(function, role, class_source_of(kind) if own else "")
        if own:
            self._classes.add(id(kind))
            self.add_class(kind, role, made=False)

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
        own = is_own_class(kind)
        methods = list(methods_of(kind)) if own else []
        if (made or methods) and id(kind) not in self._classes:
            self._classes.add(id(kind))
            self._add_row(kind, role, class_source_of(kind) if own else "")
        if own and made:
            self._add_class_defaults(kind)
        if not self._first(kind) or not own:
            return
        for name, value in constants_of(kind):
            self._add_reference(f"{name_of(kind)}.{name}", value, kind)
        for method in methods:
            self._add_defaults(method)
            self._add_references(method)
        for base in kind.__bases__:
            if is_own_class(base):
                self.add_class(base, f"base of {name_of(kind)}", made)

    def _add_class_defaults(self, kind: type) -> None:
        """Adds the defaults of the fields of a class of the study's own."""
        if (id(kind), frozenset()) in self._defaults:
            return
        self._defaults.add((id(kind), frozenset()))
        texts = arguments_in(kind)
        for name, value in defaults_of(kind):
            field = get_model_fields(kind).get(name)
            text = getattr(field, "description", None) or texts.get(name, "")
            default = field is not None and is_tatc_field(kind, name)
            path = f"{name_of(kind)}.{name}"
            self._add_reference(path, value, kind, True, text, default)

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
                "description": first_sentence(doc.split("\n\n", 1)[0]),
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
        self.texts.update(strings_in(function.__code__))
        for name, value in get_closure(function).items():
            self._add_reference(name, value, function)
        referenced = [
            (name, function.__globals__[name], chains)
            for name, chains in get_global_names(function.__code__).items()
            if name in function.__globals__  # (rather than built in, or not defined)
        ]
        if imported := get_local_imports(function):
            loaded = get_loaded_names(function.__code__, LOCAL_LOADS)
            referenced += [
                (name, value, loaded.get(name, set())) for name, value in imported
            ]
        for name, value, chains in referenced:
            if not isinstance(value, types.ModuleType):
                self._add_reference(name, value, function)
                continue
            for chain in sorted(chains):
                path, item = get_attribute(value, chain)
                if path:
                    own = is_own_module(value.__name__)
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
        if is_function(value):
            if is_own_function(value):
                self.add_function(value, f"used by {name_of(function)}", name)
            return
        if isinstance(value, type):
            if is_own_class(value):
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


def _same(value: Any, other: Any) -> bool:
    """Whether two values are plain and equal."""
    return isinstance(value, PLAIN) and type(value) is type(other) and value == other
