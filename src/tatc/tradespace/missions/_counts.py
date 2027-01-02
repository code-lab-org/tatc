"""
The checks of counts, such as of satellites or orders, which the values of a design may
give as floats.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any


def to_count(name: str, value: Any, least: int | None = None) -> int:
    """
    Gets a count as an integer.

    Args:
        name (str): The name of the count, for an error.
        value (Any): The count.
        least (int | None): The least that it may be, if any.

    Raises:
        ValueError: If the count is not an integer, or is less.
    """
    if not float(value).is_integer() or (least is not None and value < least):
        limit = "" if least is None else f" of at least {least}"
        raise ValueError(f"{name} must be an integer{limit}, not {value}")
    return int(value)


def to_counts(name: str, values: Sequence[Any]) -> tuple[int, ...]:
    """Gets counts as integers, one for each constellation (see `to_count`)."""
    return tuple(to_count(name, value) for value in values)


def set_counts(instance: Any, *names: str, least: int | None = None) -> None:
    """Sets the fields of counts of a frozen dataclass, but those that are `None`, to
    integers (see `to_count`)."""
    for name in names:
        value = getattr(instance, name)
        if value is not None:
            object.__setattr__(instance, name, to_count(name, value, least))
