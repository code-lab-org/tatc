"""
Descriptions of the functions and classes of a study (see
`tatc.tradespace.fingerprint`), as they are in memory: functions by their
instructions, and classes by their members and, if pydantic validates them, by
the schema that pydantic makes of them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import dis
import enum
import functools
import importlib.util
import inspect
import sys
import types
from collections.abc import Iterator, Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any, NamedTuple

from pydantic import BaseModel, TypeAdapter
from pydantic.dataclasses import is_pydantic_dataclass, rebuild_dataclass

from ..hashing import digest
from ..sources import (
    ANNOTATE,
    find_submodule,
    get_attribute,
    get_closure,
    get_global_names,
    get_imported_names,
    get_wrapped,
    load_module,
    is_own_class,
    is_own_file,
    is_own_module,
    is_tatc_module,
)
from ._modules import hash_file

if TYPE_CHECKING:
    from ._values import Describer

# pylint: disable=no-member  # (flags that `inspect` takes from `dis`)
_PARAMETERS = (
    inspect.CO_VARARGS
    | inspect.CO_VARKEYWORDS
    | inspect.CO_GENERATOR
    | inspect.CO_COROUTINE
    | inspect.CO_ASYNC_GENERATOR
)
"""The flags of code that say how it is called."""

_NOTES = ("__doc__", "__firstlineno__")
"""The names to which the code of a class assigns what does not change results:
its docstring, and the number of its line (from Python 3.13)."""

_FIELD_SETTINGS = (
    "default",
    "default_factory",
    "metadata",
    "init",
    "repr",
    "hash",
    "compare",
    "kw_only",
)
"""The settings of the fields of dataclasses (see `dataclasses.Field`)."""

_GENERATED = (
    *("__init__", "__repr__", "__eq__", "__hash__", "__setattr__", "__delattr__"),
    *("__lt__", "__le__", "__gt__", "__ge__", "__new__"),
)
"""The names of the methods that Python generates (as text) for dataclasses and
named tuples, which follow from their fields and settings."""

_ACCESSORS = (
    types.MemberDescriptorType,
    types.GetSetDescriptorType,
    type(NamedTuple("_Named", [("field", int)]).field),
)
"""The types of the members by which Python gives access to slots, to attributes,
and to the fields of named tuples."""

_PYDANTIC_MEMBERS = ("model_computed_fields", "model_config", "model_fields")
"""What pydantic keeps among the members of models, which their schema has."""


# code


def _constant(value: Any) -> str:
    """Gets the text of a constant of code (of a set, in the same order in every
    process)."""
    if isinstance(value, types.CodeType):
        return hash_code(value)
    if isinstance(value, frozenset):
        return f"{{{', '.join(sorted(map(_constant, value)))}}}"
    if isinstance(value, tuple):
        return f"({', '.join(map(_constant, value))})"
    return repr(value)


def _instructions(code: types.CodeType) -> Iterator[tuple[dis.Instruction, bool]]:
    """
    Gets the instructions of code, and whether each loads a constant, but those
    that assign the docstring and the number of the line of a class (see
    `_NOTES`), and the prefixes of long arguments, which depend on that number.
    """
    found = [i for i in dis.get_instructions(code) if i.opname != "EXTENDED_ARG"]
    for instruction, following in zip(found, [*found[1:], None]):
        # (a literal may have the text of these names)
        assigned = [
            i.argval
            for i in (instruction, following)
            if i is not None and i.opname == "STORE_NAME"
        ]
        if any(name in _NOTES for name in assigned):
            continue
        # (Python 3.14 loads small integers by an instruction of their own)
        constant = instruction.opcode in dis.hasconst
        yield instruction, constant or instruction.opname == "LOAD_SMALL_INT"


def hash_code(code: types.CodeType) -> str:
    """
    Gets a hash of compiled code: its parameters, its instructions with the
    names and constants that they refer to, and the lines that it guards, but
    not its file, the numbers of its lines, nor its docstring, which do not
    change results.
    """
    count = code.co_argcount + code.co_kwonlyargcount
    count += bool(code.co_flags & inspect.CO_VARARGS)
    count += bool(code.co_flags & inspect.CO_VARKEYWORDS)
    steps = [
        repr(
            (
                code.co_argcount,
                code.co_posonlyargcount,
                code.co_kwonlyargcount,
                code.co_flags & _PARAMETERS,
                code.co_varnames[:count],
            )
        )
    ]
    for instruction, constant in _instructions(code):
        value = instruction.argval
        if instruction.opcode in dis.hasjrel or instruction.opcode in dis.hasjabs:
            text = str(value - instruction.offset)
        else:
            text = _constant(value) if constant else str(value)
        steps.append(f"{instruction.opname} {text}")
    if "__firstlineno__" not in code.co_names:
        # (whose offsets in a class depend on the number of its line)
        steps.append(getattr(code, "co_exceptiontable", b"").hex())
    return digest("\n".join(steps), 16)


def get_literals(code: types.CodeType) -> list[str]:
    """
    Gets the text of the literals of code and of the code within it, sorted,
    each once: alike for the same source in every version of Python, which
    group and repeat them differently.
    """
    found: set[str] = set()

    def add(value: Any) -> None:
        if isinstance(value, types.CodeType):
            found.update(get_literals(value))
        elif isinstance(value, tuple):
            for item in value:
                add(item)
        elif value is not None and not (
            # (the names of nested functions, which Python 3.10 keeps)
            isinstance(value, str)
            and ".<locals>." in value
        ):
            found.add(_constant(value))

    for instruction, constant in _instructions(code):
        if constant:
            add(instruction.argval)
    return sorted(found)


# functions


def describe_function(
    describer: Describer, function: types.FunctionType, path: str
) -> dict:
    """
    Describes a function of the study's own: its literals, the values that it
    closes over, its defaults, the globals that it refers to, what it imports
    itself, and its attributes, with a hash of its code apart (see
    `Describer.code`).
    """
    code = function.__code__
    describer.add_code(path, hash_code(code))
    closure = get_closure(function)
    _complete_all(describer, closure)
    referenced = {
        name: _describe_reference(
            describer,
            function.__globals__[name],
            chains,
            f"{path}.globals.{name}",
        )
        for name, chains in sorted(get_global_names(code).items())
        if name in function.__globals__
    }
    parts = {
        "literals": get_literals(code),
        "closure": describer.describe_items(closure, f"{path}.closure"),
        "defaults": describer.describe(
            list(function.__defaults__ or ()), f"{path}.defaults"
        ),
        "keyword defaults": describer.describe(
            function.__kwdefaults__ or {}, f"{path}.keyword defaults"
        ),
        "globals": referenced,
        "imports": _describe_imports(describer, function, f"{path}.imports"),
        "attributes": describer.describe_items(
            {k: v for k, v in vars(function).items() if k != "__wrapped__"},
            f"{path}.attributes",
        ),
    }
    return {
        "function": function.__qualname__,
        **{name: part for name, part in parts.items() if part},
    }


def describe_installed_function(
    describer: Describer, function: types.FunctionType, path: str
) -> dict:
    """
    Describes a function of TAT-C, or of an installed module, by its name and
    the values that it closes over (such as the function that a decorator
    wraps), and, if another function makes it, by its code and defaults.
    """
    describer.note(function.__module__)
    described: dict[str, Any] = {"name": name_of(function)}
    if closure := get_closure(function):
        described["closure"] = describer.describe_items(closure, f"{path}.closure")
    if "<" in function.__qualname__:  # (`<locals>` or `<lambda>`)
        describer.add_code(path, hash_code(function.__code__))
        if function.__defaults__:
            described["defaults"] = describer.describe(
                list(function.__defaults__), f"{path}.defaults"
            )
        if function.__kwdefaults__:
            described["keyword defaults"] = describer.describe(
                function.__kwdefaults__, f"{path}.keyword defaults"
            )
    return described


def name_of(value: Any) -> str:
    """Gets the full name of a function or class."""
    return f"{getattr(value, '__module__', None)}.{value.__qualname__}"


def _describe_reference(
    describer: Describer,
    value: Any,
    chains: set[tuple[str, ...]],
    path: str,
) -> Any:
    """
    Describes a global that a function refers to as any other value, but a
    module of the study's own by the attributes of it that the function refers
    to (by their `chains`, see `get_global_names`).
    """
    if isinstance(value, types.ModuleType) and is_own_module(value.__name__):
        attributes = {}
        for chain in sorted(chains):
            name, reached = get_attribute(value, chain)
            if name:
                attributes[name] = _describe_reference(
                    describer, reached, set(), f"{path}.{name}"
                )
        return {"module": value.__name__, "attributes": attributes}
    return describer.describe(value, path)


def _describe_imports(
    describer: Describer, function: types.FunctionType, path: str
) -> dict:
    """
    Describes what a function imports itself (rather than its module) from
    TAT-C and the study's own modules, by module: the names it imports, as the
    globals it refers to, and the modules that it imports whole, those of the
    study's own by a hash of their source.
    """
    found: dict[str, Any] = {}
    for name, level, names in get_imported_names(function.__code__):
        if level:
            try:
                name = importlib.util.resolve_name(
                    "." * level + name, function.__globals__.get("__package__")
                )
            except ImportError:
                continue
        module = load_module(name)
        if module is None:
            continue
        described = found.setdefault(name, {})
        if not names or "*" in names:
            described["module"] = _describe_source(
                describer, name, getattr(module, "__file__", None), f"{path}.{name}"
            )
        for attribute in names:
            inner = f"{path}.{name}.{attribute}"
            value = getattr(module, attribute, None)
            spec = None
            if not hasattr(module, attribute):
                # a submodule that is not loaded yet, described as it is once the
                # function loads it
                spec = find_submodule(module, attribute)
            if spec is not None:
                file = spec.origin if spec.has_location else None
                described[attribute] = _describe_source(
                    describer, spec.name, file, inner
                )
            elif isinstance(value, types.ModuleType):
                described[attribute] = _describe_source(
                    describer, value.__name__, getattr(value, "__file__", None), inner
                )
            else:
                described[attribute] = describer.describe(value, inner)
    return found


def _describe_source(
    describer: Describer, name: str, file: str | None, path: str
) -> dict:
    """Describes a module that a function imports whole, whether or not it is
    loaded: by its name, and, if it is of the study's own, its source."""
    describer.note(name)
    if file and not is_tatc_module(name) and is_own_file(file):
        describer.add_code(path, hash_file(Path(file)))
    return {"module": name}


# classes


def describe_class(describer: Describer, cls: type, path: str) -> dict:
    """
    Describes a class of the study's own: its bases, its members (functions by
    their code, and other values by their content), the values of an
    enumeration, the fields of a dataclass, and the schema by which pydantic
    validates it, if it does (see `_get_schema`).
    """
    described: dict[str, Any] = {
        "class": cls.__qualname__,
        "bases": [
            describer.describe(base, f"{path}.bases[{i}]")
            for i, base in enumerate(cls.__bases__)
        ],
        "members": {
            name: describer.describe(member, f"{path}.members.{name}")
            for name, member in _get_members(cls)
        },
    }
    if issubclass(cls, enum.Enum):
        described["values"] = [
            [
                name,
                describer.describe(member.value, f"{path}.values.{name}"),
                describer.describe_attributes(
                    member, _get_given(member), f"{path}.values.{name}"
                ),
            ]
            for name, member in cls.__members__.items()
        ]
        return described
    if "__dataclass_fields__" in vars(cls):
        _restore_missing(cls)
        described["fields"] = [
            [
                field.name,
                describer.describe_items(
                    {
                        name: setting
                        for name in _FIELD_SETTINGS
                        if (setting := getattr(field, name)) is not dataclasses.MISSING
                    },
                    f"{path}.fields.{field.name}",
                ),
            ]
            for field in dataclasses.fields(cls)
        ]
        described["settings"] = describer.describe(
            getattr(cls, "__dataclass_params__", None), f"{path}.settings"
        )
    if private := vars(cls).get("__private_attributes__"):
        described["private"] = describer.describe(private, f"{path}.private")
    if parameters := getattr(cls, "__pydantic_generic_metadata__", {}).get(
        "parameters"
    ):
        # (whose types the schema leaves open)
        described["parameters"] = [str(parameter) for parameter in parameters]
        described["types"] = [
            [name, describer.describe(field.annotation, f"{path}.types.{name}")]
            for name, field in cls.model_fields.items()
        ]
    schema = _get_schema(describer, cls)
    if schema is None and _is_validated(cls):
        described["incomplete"] = _describe_incomplete(
            describer, cls, f"{path}.incomplete"
        )
    if schema is not None:
        described["schema"] = _describe_schema(describer, schema, f"{path}.schema", {})
    return described


def _restore_missing(cls: type) -> None:
    """Restores what stands for settings that the fields of a dataclass do not have,
    of which a class sent to a worker has copies (before Python 3.15), which
    neither `dataclasses` nor pydantic takes for it."""
    for field in dataclasses.fields(cls):
        for name in ("default", "default_factory", "kw_only"):
            if type(getattr(field, name)) is type(dataclasses.MISSING):
                setattr(field, name, dataclasses.MISSING)


def _get_given(member: enum.Enum) -> dict[str, Any]:
    """Gets the attributes of a member of an enumeration, but those that Python
    gives it."""
    return {
        name: value
        for name, value in vars(member).items()
        if not (name.startswith("_") and name.endswith("_"))
    }


def get_names_used(cls: type) -> set[str]:
    """
    Gets the names that the classes of TAT-C on which a class is based use: those
    of their fields, and those (and the texts) in the code of their methods, such
    as of the attributes that their objects have.
    """
    names: set[str] = set()

    def add(code: types.CodeType) -> None:
        names.update(code.co_names)
        for constant in code.co_consts:
            if isinstance(constant, types.CodeType):
                add(constant)
            elif isinstance(constant, str):
                names.add(constant)

    for base in cls.__mro__:
        if is_tatc_module(base.__module__):
            names.update(vars(base).get("__dataclass_fields__", ()))
            for _, member in _get_members(base):
                for function in member if isinstance(member, list) else [member]:
                    if isinstance(function, types.FunctionType):
                        add(function.__code__)
    return names


def is_computed(cls: type, name: str) -> bool:
    """Whether an attribute of the objects of a class is a cached property,
    which follows from their others."""
    declared = inspect.getattr_static(cls, name, None)
    return isinstance(declared, functools.cached_property)


def _get_members(cls: type) -> Iterator[tuple[str, Any]]:
    """
    Gets the members of a class by which its objects differ from those of
    others, sorted by name: its functions (also those of its properties, and
    that decorators wrap), and its constants, but what Python and pydantic add.
    """
    for name, member in sorted(vars(cls).items()):
        if type(member).__name__ == "PydanticDescriptorProxy":  # of a validator
            member = member.wrapped
        if isinstance(member, (staticmethod, classmethod)):
            member = member.__func__
        if isinstance(member, functools.cached_property):
            member = member.func
        if isinstance(member, property):
            yield name, [member.fget, member.fset]
        elif isinstance(member, types.FunctionType):
            generated = (
                name in _GENERATED
                and member.__code__.co_filename.startswith("<string>")
                and ("__dataclass_fields__" in vars(cls) or "_fields" in vars(cls))
            )
            if name not in ANNOTATE and not generated:
                yield name, member
        elif get_wrapped(member) is not None:
            yield name, member
        elif not (
            name.startswith("__")
            or type(member).__name__ == "_abc_data"
            or (issubclass(cls, BaseModel) and name in _PYDANTIC_MEMBERS)
            or issubclass(cls, enum.Enum)  # (whose values are described)
            or isinstance(member, _ACCESSORS)
            # (the fields of dataclasses, whose defaults their description has)
            or name in vars(cls).get("__dataclass_fields__", ())
        ):
            yield name, member


# schemas of pydantic


def _is_validated(cls: type) -> bool:
    return issubclass(cls, BaseModel) or is_pydantic_dataclass(cls)


def _get_built_schema(cls: type) -> dict | None:
    """Gets the schema of a pydantic model or dataclass (`None` if it is not
    complete, for which pydantic keeps an object in its place)."""
    # (its own, as pydantic 2.6 raises an error for an attribute that is missing)
    schema = vars(cls).get("__pydantic_core_schema__")
    return schema if isinstance(schema, dict) else None


def _is_incomplete(value: Any) -> bool:
    """Whether a value is a pydantic model or dataclass of the study's own that
    refers to classes that were not defined when it was, and has not been
    completed since."""
    return (
        is_own_class(value)
        and _is_validated(value)
        and _get_built_schema(value) is None
    )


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


def _complete_all(describer: Describer, names: dict[str, Any]) -> None:
    """
    Completes the pydantic classes among the values that a function closes over
    by the names of the others, as pydantic does once the function uses them:
    such as those that another function defines, which refer to classes that it
    defines after them.
    """
    for value in names.values():
        if _is_incomplete(value) and _complete(value, names):
            # (which may have been described before this function)
            describer.completed |= describer.has_described(value)


def _describe_incomplete(describer: Describer, cls: type, path: str) -> dict:
    """Describes the fields of a pydantic model or dataclass that refers to
    classes that are not defined, for which pydantic makes no schema."""
    members = vars(cls)
    fields = members.get("__pydantic_fields__") or members.get("model_fields") or {}
    described = {}
    for name, field in fields.items():
        settings = {"type": field.annotation, "metadata": field.metadata}
        if field.default_factory is not None:
            settings["default factory"] = field.default_factory
        elif not field.is_required():
            settings["default"] = field.default
        described[name] = describer.describe_items(settings, f"{path}.{name}")
    return described


def _get_schema(describer: Describer, cls: type) -> Any:
    """
    Gets the schema by which pydantic validates a class: of a pydantic model or
    dataclass, and of a dataclass, named tuple, or typed dictionary, which it may
    validate as the type of a field. The schema has all that changes the values
    that pydantic takes: types, defaults, constraints, validators, and settings.
    """
    if _is_validated(cls):
        if _is_incomplete(cls):
            _complete(cls)
        return _get_built_schema(cls)
    if not (
        "__dataclass_fields__" in vars(cls)
        or hasattr(cls, "__required_keys__")
        or (issubclass(cls, tuple) and "_fields" in vars(cls))
    ):
        return None
    if cls not in describer.schemas:
        try:
            schema = TypeAdapter(cls).core_schema
        except Exception:  # pylint: disable=broad-exception-caught
            schema = None  # (of types that pydantic does not validate, as arrays)
        describer.schemas[cls] = schema
    return describer.schemas[cls]


def _describe_schema(
    describer: Describer, schema: Any, path: str, names: dict[str, int]
) -> Any:
    """
    Describes a schema of pydantic (or a part of one): plain data, but for the
    classes and functions within it. It leaves out documentation, and names the
    schemas that refer to one another by numbers (`names`), as pydantic names
    them by addresses in memory.
    """
    if isinstance(schema, Mapping):
        described = {}
        for key, part in schema.items():
            inner = f"{path}.{key}"
            if key == "metadata":
                continue
            if key in ("ref", "schema_ref"):
                described[key] = names.setdefault(part, len(names))
            elif key in ("fields", "choices") and isinstance(part, Mapping):
                # (by the names of fields, in the order in which they are validated)
                described[key] = [
                    [str(k), _describe_schema(describer, v, f"{inner}.{k}", names)]
                    for k, v in part.items()
                ]
            elif key == "default":
                described[key] = describer.describe(part, inner)
            else:
                described[key] = _describe_schema(describer, part, inner, names)
        return described
    if isinstance(schema, (list, tuple)):
        return [
            _describe_schema(describer, part, f"{path}[{i}]", names)
            for i, part in enumerate(schema)
        ]
    return describer.describe(schema, path)
