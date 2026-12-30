"""
Values as text to read, in the tables of the record of a study (see
`tatc.tradespace.inventory`): numbers, data, and the names of functions, the
domains of design variables, and the units within descriptions.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
import re
from collections.abc import Callable
from datetime import date, time, timedelta
from enum import Enum
from pathlib import PurePath
from typing import Any

import numpy as np
import pandas as pd
import shapely

from ..catalog import InstrumentEntry, SystemEntry
from ._functions import is_function
from .nodes import Categorical, Integer, Node, Real, Subset, Variable
from .statistics import Statistic

_MAX_TEXT = 200
"""The most characters of the text of a value given by its representation."""

PLAIN = (bool, int, float, str, date, time, timedelta, np.generic)
"""The types of plain values, each a number, a boolean, or text in a table."""


def plain(value: Any) -> Any:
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


def number_text(value: Any) -> str:
    """Gets the text of a number, without the decimals of a whole one."""
    value = plain(value)
    whole = isinstance(value, float) and value.is_integer() and abs(value) < 1e15
    return str(int(value) if whole else value)


def shorten(text: str) -> str:
    """Shortens text that is longer than a value should be to read."""
    text = " ".join(text.split())
    return text if len(text) <= _MAX_TEXT else text[: _MAX_TEXT - 4] + " ..."


def describe(value: Any) -> str:
    """
    Gets the text of a value that is not plain: of data, of an entry of the
    catalog by its identifier, of a function by its name, and of others by
    their representation, or their type if it has none of its own.
    """
    if value is None:
        return "none"
    data = data_text(value)
    if data is not None:
        return data
    if isinstance(value, (InstrumentEntry, SystemEntry)):
        return f"catalog entry {value.id}"
    if isinstance(value, type) or is_function(value):
        return name_of(value)
    try:
        text = repr(value)
    except Exception:  # pylint: disable=broad-exception-caught
        text = ""
    # (that of `object` has only the address of the object)
    return type(value).__qualname__ if not text or " at 0x" in text else shorten(text)


def text_of(value: Any) -> Any:
    """Gets the text (or number) of a value in a cell of a table."""
    return plain(value) if isinstance(value, PLAIN) else describe(value)


def simple_text(value: Any) -> Any:
    """
    Gets the text (or number) of a value that has no others within it to list,
    or `None` if it may have some (or is a function).
    """
    if isinstance(value, PurePath):
        return value.name  # (its directory is that of one computer)
    if isinstance(value, Enum):
        return plain(value.value) if isinstance(value.value, PLAIN) else value.name
    if isinstance(value, PLAIN):
        return plain(value)
    if isinstance(value, Statistic):
        return repr(value)
    if isinstance(value, (InstrumentEntry, SystemEntry)):
        return describe(value)
    if isinstance(value, Node):
        return shorten(repr(value))
    return data_text(value)


def is_text(value: Any) -> bool:
    """Whether the text of a value (see `describe`) says all of it: that of a
    plain value, of an entry of the catalog, or of a short sequence."""
    if value is None or isinstance(value, (*PLAIN, InstrumentEntry, SystemEntry)):
        return True
    return (
        isinstance(value, (list, tuple, set, frozenset))
        and all(item is None or isinstance(item, PLAIN) for item in value)
        and not describe(value).endswith(" ...")
    )


def data_text(value: Any) -> str | None:
    """
    Gets the text of data (a table, an array, or a geometry), or `None` if a
    value is none of these.
    """
    if isinstance(value, pd.DataFrame):
        columns = ", ".join(map(str, value.columns))
        return shorten(f"table of {len(value)} rows: {columns}")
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


def sequence_text(value: Any) -> str:
    """Gets the text of a sequence (or set) of plain values."""
    items = list(value)
    if isinstance(value, (set, frozenset)):
        items = sorted(items, key=str)
    if len(items) > 12:
        numbers = [i for i in items if isinstance(i, (int, float))]
        if len(numbers) == len(items):
            return (
                f"{len(items)} values from {plain(min(items))} to {plain(max(items))}"
            )
    text = ", ".join("none" if i is None else str(plain(i)) for i in items)
    if len(text) <= _MAX_TEXT:
        return text
    return f"{len(items)} values: {shorten(text)}"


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
        given = [shorten(repr(value)) for value in function.args]
        given += [f"{k}={shorten(repr(v))}" for k, v in function.keywords.items()]
        return f"partial({', '.join([name_of(function.func), *given])})"
    name = getattr(function, "__qualname__", type(function).__qualname__)
    return name.rpartition("<locals>.")[2]


def _bound(value: Any) -> str:
    """Gets the text of a bound of a design variable."""
    return "a function of the design" if callable(value) else number_text(value)


def _options(node: Categorical | Subset) -> str:
    """Gets the text of every option of a design variable."""
    if callable(node.options):
        return "options by a function of the design"
    return ", ".join(
        number_text(option) if isinstance(option, PLAIN) else describe(option)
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
    return type(node).__name__.lower(), shorten(repr(node))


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


def first_sentence(text: str) -> str:
    """Gets the first sentence of a description, on one line."""
    text = " ".join(text.split())
    return shorten(re.split(r"(?<=[.:])\s", text, maxsplit=1)[0].rstrip(".:"))


def units_in(description: str) -> str:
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
