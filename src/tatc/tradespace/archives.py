"""
Data of trade studies as plain text, which other programs read, and from
which TAT-C reads the same data without running code of the text (see
`tatc.tradespace.StudyRecord.save`): data frames as comma-separated values,
with the types of their columns, and other values as JSON.

A store of results (see `ResultStore`) also encodes values as JSON, but
pickles those that JSON cannot hold, to give them back as they were: only a
store of one's own is safe to read. Here, arrays are given by their items,
and other such values by their representations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import csv
import io
import json
import math
import sys
from collections.abc import Callable, Mapping
from typing import Any

import numpy as np
import pandas as pd
import shapely

from .store import _decode, _encode

_NATIVE = "biufmM"
"""The kinds of the types of columns whose values are written as text that
reads as the same values."""


def write_frame(frame: pd.DataFrame) -> tuple[str, dict[str, Any]]:
    """
    Writes a data frame as comma-separated values, and gives the names,
    types, and encodings of its columns, with which `read_frame` reads it
    exactly. The levels of its index, if it is not of the numbers of its rows,
    are the first columns.
    """
    index = None
    if frame.index.names != [None] or not frame.index.equals(pd.RangeIndex(len(frame))):
        index = list(frame.index.names)
        levels = [
            pd.Series(frame.index.get_level_values(i).array) for i in range(len(index))
        ]
        names = ["" if name is None else name for name in index] + list(frame.columns)
        frame = pd.concat([*levels, frame.reset_index(drop=True)], axis="columns")
        frame.columns = pd.Index(names, dtype=object)
    columns, cells = [], []
    for i, name in enumerate(frame.columns):
        column = frame.iloc[:, i]
        encoding, values = _write_column(column)
        columns.append(
            {
                "name": str(name),
                "type": str(column.dtype),
                "kind": getattr(column.dtype, "kind", "O"),
                "encoding": encoding,
            }
        )
        cells.append(values)
    text = io.StringIO()
    # (before Python 3.11, only text with a character of the terminator of lines
    # is quoted, and a return that is not would read as the end of a row)
    writer = csv.writer(text, lineterminator="\r\n")
    writer.writerow([column["name"] for column in columns])
    writer.writerows(zip(*cells))
    return text.getvalue(), {"index": index, "columns": columns}


# (what pandas raises for the name of a type that it cannot make)
_NO_TYPE = (ImportError, NotImplementedError, TypeError, ValueError)


def _write_column(column: pd.Series) -> tuple[str, list[str]]:
    """
    Writes the values of a column as text: numbers, truth values, and times
    as they are, text as it is if none is empty (so that empty cells are
    missing values), and other values as JSON (or by their representations,
    if JSON cannot hold them).
    """
    kind = getattr(column.dtype, "kind", "O")
    values = column.tolist()
    if kind in _NATIVE:
        write = {
            "M": lambda value: pd.Timestamp(value).isoformat(),
            "m": lambda value: pd.Timedelta(value).isoformat(),
        }
        # (sparse columns give their values as numpy's)
        values = [
            v.item() if isinstance(v, (np.number, np.bool_)) else v for v in values
        ]
        text = write.get(kind, repr)
        return "native", ["" if pd.isna(value) else text(value) for value in values]
    missing = {repr(value) for value in values if not isinstance(value, str)}
    if len(missing) <= 1 and missing <= {"None", "nan", "<NA>"}:
        if all(value != "" for value in values if isinstance(value, str)):
            encoding = {"None": "text, or none", "<NA>": "text, or none"}.get(
                next(iter(missing), ""), "text"
            )
            return encoding, [v if isinstance(v, str) else "" for v in values]
    return "json", [json.dumps(encode_plain(value)) for value in values]


def encode_plain(value: Any) -> Any:
    """
    Encodes a value as JSON data (see `_encode`), with what JSON cannot hold
    in full as text: never as a pickled object, which a later version may not
    read, and which it is not safe to.
    """
    return _encode(value, _encode_other)


def _encode_other(value: Any) -> Any:
    """
    Encodes a value that JSON cannot hold: an array by its type, shape, and
    items (which is decoded as an array), and others by text that leaves
    nothing out: tables as comma-separated values, geometries as well-known
    text, and others by their representations.
    """
    # (not of a class of its own, such as one with a mask)
    # pylint: disable-next=unidiomatic-typecheck
    if type(value) is np.ndarray and value.dtype.kind in "biufUMmO":
        items = value.ravel()
        if value.dtype.kind == "M":
            items = np.datetime_as_string(items)
        elif value.dtype.kind == "m":  # (counts of the unit of its type)
            items = items.astype(np.int64)
        encoded = [encode_plain(item) for item in items.tolist()]
        return {"$array": [str(value.dtype), list(value.shape), encoded]}
    if isinstance(value, (pd.DataFrame, pd.Series)):
        return value.to_csv()
    if isinstance(value, shapely.Geometry):
        return shapely.to_wkt(value, rounding_precision=17)
    # (numpy leaves out the middle of long arrays, and digits, unless told not to)
    with np.printoptions(threshold=sys.maxsize, floatmode="unique"):
        return repr(value)


def _is_pickled(data: Any) -> bool:
    """Whether encoded data (see `_encode`) has a pickled object."""
    if isinstance(data, dict):
        return "$pickle" in data or any(map(_is_pickled, data.values()))
    return isinstance(data, list) and any(map(_is_pickled, data))


def decode_plain(data: Any) -> Any:
    """
    Decodes data of a file (see `encode_plain`).

    Raises:
        ValueError: if it has a pickled object, which could run code.
    """
    if _is_pickled(data):
        raise ValueError("the file has a pickled object, which no record has")
    return _decode(data)


def read_frame(text: str, frame: Mapping[str, Any]) -> pd.DataFrame:
    """Reads a data frame from comma-separated values (see `write_frame`)."""
    columns = frame["columns"]
    cells = pd.read_csv(
        io.StringIO(text),
        header=None,
        dtype=str,
        keep_default_na=False,
        skip_blank_lines=False,
    ).iloc[1:]
    series = [
        _read_column(cells.iloc[:, i].tolist(), **column)
        for i, column in enumerate(columns)
    ]
    names = frame["index"] or []  # (those of the levels of the index)
    levels, series = series[: len(names)], series[len(names) :]
    data = pd.concat(series, axis="columns") if series else pd.DataFrame()
    data.columns = [column["name"] for column in columns[len(names) :]]
    if len(names) == 1:
        data.index = pd.Index(levels[0], name=names[0])
    elif names:
        data.index = pd.MultiIndex.from_arrays(levels, names=names)
    return data


def _read_column(cells: list[str], encoding: str, kind: str, **column) -> pd.Series:
    """
    Reads the values of a column from text (see `_write_column`), as its type,
    or, if that is of a package that is not installed (or it has values of its
    own, such as that of a sparse column), as the type of pandas for its kind.
    """
    dtype = column["type"]
    if encoding == "json":
        return pd.Series(
            [decode_plain(json.loads(cell)) for cell in cells],
            dtype=None if cells and dtype.startswith("str") else object,
        )
    if encoding != "native":
        empty = None if encoding == "text, or none" else math.nan
        values = [cell if cell else empty for cell in cells]
        if dtype in ("object", "string"):
            return pd.Series(values, dtype=dtype)
        return pd.Series(values, dtype=None if values else object)
    if kind in "mM":
        given = pd.Series([cell or None for cell in cells], dtype=object)
        if kind == "M":
            zone = "," in dtype or "tz=" in dtype
            values = pd.to_datetime(given, utc=zone, format="ISO8601")
        else:
            values = pd.to_timedelta(given)
        try:
            return values.astype(dtype)
        except _NO_TYPE:
            return values
    parse: Callable[[str], Any] = {"b": "True".__eq__, "f": float}.get(kind, int)
    parsed = [parse(cell) if cell else None for cell in cells]
    try:
        return pd.Series(parsed, dtype=dtype)
    except _NO_TYPE:
        other = {"b": "boolean", "f": "float64", "i": "Int64", "u": "UInt64"}[kind]
        return pd.Series(parsed, dtype=other)
