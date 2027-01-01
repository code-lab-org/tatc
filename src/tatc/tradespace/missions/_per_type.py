"""
Values given for every type of satellite of a mission (one value), or for each (a mapping
by type).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any


def per_type(value: Any, kind: Any, name: str) -> Any:
    """
    Gets the value of a type of satellite, from a value for every type or a
    mapping of each, raising a `ValueError` if the mapping lacks the type
    (`name` names the value in the error).
    """
    if isinstance(value, Mapping):
        if kind not in value:
            raise ValueError(f"no {name} of satellites of type {kind!r}")
        return value[kind]
    return value


def per_type_values(value: Any) -> list:
    """
    Gets the values of every type of satellite, from a value for every type or
    a mapping of each, such as to validate them.
    """
    return list(value.values()) if isinstance(value, Mapping) else [value]
