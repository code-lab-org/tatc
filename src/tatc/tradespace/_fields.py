"""
The fields of the values that a study holds, and the constants and defaults
of its classes, with their descriptions (see `tatc.tradespace.inventory`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import functools
import inspect
import re
from collections.abc import Iterator, Mapping
from enum import Enum
from typing import Any, Literal, get_args, get_origin

from pydantic import BaseModel
from pydantic_core import PydanticUndefined

from ._texts import PLAIN, data_text
from .fingerprint import _has_fingerprint
from .sources import _is_own_module, _is_tatc_module

_ARGUMENT = re.compile(r"^(\*{0,2}\w+)(?: \(.*?\))?: (.*)$")


@functools.cache
def arguments_in(kind: type) -> dict[str, str]:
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


def fields_of(value: Any) -> Iterator[tuple[str, Any, str, bool]] | None:
    """
    Gets the fields of a value that has some: the name, value, and
    description of each, and whether it is a default of TAT-C (rather than of
    a class of the study's own, whose defaults the study gives). They are
    those of a pydantic model (but its constant fields, such as its type), of
    a dataclass (but those that do not change results, such as directories of
    caches), of an object that describes itself (see
    `tatc.tradespace.fingerprint`), or of an object of a class of the study's
    own (its public attributes), or `None` if the value has no fields.
    """
    kind = type(value)
    texts = arguments_in(kind)
    if isinstance(value, BaseModel):
        return (
            (
                name,
                getattr(value, name),
                field.description or texts.get(name, ""),
                name not in value.model_fields_set and is_tatc_field(kind, name),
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
                and is_tatc_field(kind, field.name),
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


def get_model_fields(kind: type) -> Mapping[str, Any]:
    """Gets the fields of a class of a pydantic model or a dataclass (or none,
    of others), by name."""
    if issubclass(kind, BaseModel):
        return kind.model_fields
    return getattr(kind, "__dataclass_fields__", {})


def is_tatc_field(kind: type, name: str) -> bool:
    """
    Whether the default of a field of a class is TAT-C's: that of a class of
    TAT-C, or one that a class of the study's own inherits from it.
    """
    base = next((c for c in kind.__mro__ if _is_tatc_module(c.__module__)), None)
    if base is None or base is kind:
        return base is kind
    field, inherited = get_model_fields(kind)[name], get_model_fields(base).get(name)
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


def constants_of(kind: type) -> Iterator[tuple[str, Any]]:
    """
    Gets the public constants that a class defines (or the members of an
    enumeration), by name: its values, but the defaults of its fields.
    """
    if issubclass(kind, Enum):
        yield from kind.__members__.items()
        return
    for name, value in vars(kind).items():
        if name.startswith("_") or name in get_model_fields(kind):
            continue
        if name.startswith("model_") and issubclass(kind, BaseModel):
            continue  # (what pydantic keeps of its models)
        if hasattr(type(value), "__get__"):  # such as a method, or a field
            continue
        if (
            isinstance(value, (*PLAIN, Mapping, list, tuple, set, frozenset))
            or data_text(value) is not None
            or (not isinstance(value, type) and fields_of(value) is not None)
        ):
            yield name, value


def defaults_of(kind: type) -> Iterator[tuple[str, Any]]:
    """Gets the defaults of the fields of a class (also of a named tuple), by
    name."""
    if issubclass(kind, tuple):
        yield from getattr(kind, "_field_defaults", {}).items()
    missing = (dataclasses.MISSING, PydanticUndefined, None)
    for name, field in get_model_fields(kind).items():
        if not any(field.default is m for m in missing[:2]):
            yield name, field.default
        elif not any(field.default_factory is m for m in missing):
            try:
                value = field.default_factory()
            except Exception:  # pylint: disable=broad-exception-caught
                continue  # (such as one by the values of other fields)
            yield name, value
