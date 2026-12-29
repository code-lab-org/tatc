"""
Results of analyses as JSON data, such as for the response of a service, or
to keep a plan and return to it: tables of results (such as observations),
imaging plans, data flows, and energy balances.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from datetime import datetime, timedelta, timezone, tzinfo
from decimal import Decimal
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely.geometry import mapping, shape

from .. import __version__
from ..analysis import DataFlowResult, EnergyBalance, TaskingPlan
from ..analysis.communications.data_flow import get_storage_state, restore_data_flow
from ..schemas import AttitudeSchedule, Satellite

_FORMAT = 1
"""The version of the layout of the data."""


def to_dict(
    result: pd.DataFrame | TaskingPlan | DataFlowResult | EnergyBalance,
) -> dict[str, Any]:
    """
    Converts results to a dictionary of plain values, which `json.dumps`
    writes, and `from_dict` converts back to the same results::

        text = json.dumps(to_dict(plan))
        plan = from_dict(json.loads(text))

    The dictionary has the `type` of the results, the version of its layout
    (`format`), and the version of TAT-C (`tatc`). That of a table (of `type`
    `"table"`), such as observations, has:

    * `rows`: a mapping of each column to its value, for each row. Times are
      text in ISO 8601, durations are numbers of seconds (or their text, for
      one that a number does not hold to the nanosecond, as may be if longer
      than a month), geometries are GeoJSON geometries (without elevations that are
      missing), and missing values are `null`. Infinite numbers are the text
      `"Infinity"` or `"-Infinity"`, as JSON has no such numbers.
    * `columns`: the type of each column in pandas, by which to read it, with
      a time zone by its name in the IANA database or its offset. That
      of a column of objects which are all times, durations, or geometries is
      `"object[time]"`, `"object[duration]"`, or `"object[geometry]"`. That of
      a categorical column is a mapping: its `categories` (their `type` and
      `values`), and whether they are `ordered`.
    * `index`: the `name`, `type`, and `values` of the index, or `null` for
      row numbers.
    * `geometry`: the column of the geometries of the table, or `null`.
    * `crs`: the coordinate reference system of each column of geometries (of
      that type, not of objects), or `null` for one without any.

    Within other columns of objects, and their lists and mappings, a value
    that JSON does not have is in a mapping that tells what it is:
    `{"$time": text}`, `{"$duration": seconds}`, `{"$geometry": geometry}`, or
    `{"$number": "Infinity"}`. A mapping with a key that starts with `$` is
    within another one (`{"$mapping": mapping}`), to tell it from these.

    The dictionaries of other results have a table for each data frame. That
    of a plan (`"TaskingPlan"`) also has the `attitudes` of its satellites (by
    name) and its satellites (`members`), as their schemas write them. That of
    a data flow (`"DataFlowResult"`) also has the state (`storages`) from
    which `DataFlowResult.find` finds the delivery of observations.

    Args:
        result (pandas.DataFrame | TaskingPlan | DataFlowResult | EnergyBalance):
            The results: a table (such as a `geopandas.GeoDataFrame` of
            observations, or a summary), a plan of `schedule_tasks`, a data
            flow of `compute_data_flow`, or an energy balance of
            `compute_energy_balance`.

    Returns:
        dict[str, Any]: the dictionary

    Raises:
        TypeError: if the results are of another type, or a table has values
            that are neither numbers, text, times, durations, geometries, nor
            lists or mappings (with keys of text) of them.
        ValueError: if a table has several columns of a name, names that are
            not text, an index of several levels, a time zone without a name
            of the IANA database or a fixed offset from UTC (such as those of
            `dateutil` before version 3), or geometries with measures, or with coordinates that
            are missing or infinite (other than elevations that are all
            missing).
    """
    header = {"type": type(result).__name__, "format": _FORMAT, "tatc": __version__}
    if isinstance(result, pd.DataFrame):
        return {**header, "type": "table", **_write_table(result)}
    if isinstance(result, TaskingPlan):
        return {
            **header,
            "observations": _write_table(result.observations),
            "unscheduled": _write_table(result.unscheduled),
            "attitudes": {
                name: _write_plain(attitude.model_dump(mode="json"))
                for name, attitude in result.attitudes.items()
            },
            "members": [
                _write_plain(member.model_dump(mode="json"))
                for member in result.members
            ],
        }
    if isinstance(result, DataFlowResult):
        return {
            **header,
            **{name: _write_table(getattr(result, name)) for name in _FLOW},
            "start": result.start.isoformat(),
            "step": _write_duration(result.step),
            "storages": _write_plain(get_storage_state(result)),
        }
    if isinstance(result, EnergyBalance):
        return {
            **header,
            **{name: _write_table(getattr(result, name)) for name in _ENERGY},
        }
    raise TypeError(
        "the results are a table (a data frame), a TaskingPlan, a DataFlowResult, "
        + f"or an EnergyBalance, not {type(result).__name__}"
    )


def from_dict(
    data: Mapping[str, Any],
) -> pd.DataFrame | TaskingPlan | DataFlowResult | EnergyBalance:
    """
    Converts a dictionary of `to_dict` back to results. Columns have their
    types again, but in columns of objects, missing values are `None`, tuples
    and arrays are lists, and times and durations are those of pandas
    (`pandas.Timestamp`, with its offset from UTC, and `pandas.Timedelta`).

    Args:
        data (Mapping[str, Any]): The dictionary, such as read by
            `json.loads`.

    Returns:
        pandas.DataFrame | TaskingPlan | DataFlowResult | EnergyBalance: the
            results (a `geopandas.GeoDataFrame` for a table with a column of
            geometries)

    Raises:
        ValueError: if the dictionary is not one of `to_dict`, or is one of a
            later version of TAT-C, whose layout this one does not read.
    """
    kind = data.get("type") if isinstance(data, Mapping) else None
    if kind not in _READERS or "format" not in data:
        raise ValueError(
            f"the data is not of results: its type is {kind!r}, not one of "
            + f"{list(_READERS)}"
        )
    if data["format"] > _FORMAT:
        raise ValueError(
            f"the data has format {data['format']}, of a later version of TAT-C "
            + f"({data.get('tatc')}): update TAT-C to read it"
        )
    return _READERS[kind](data)


_FLOW = ("schedule", "links", "storage", "summary", "utilization")
"""The tables of a data flow."""

_ENERGY = ("states", "activities", "summary")
"""The tables of an energy balance."""


# results


def _read_plan(data: Mapping[str, Any]) -> TaskingPlan:
    """Reads a plan."""
    return TaskingPlan(
        observations=_read_table(data["observations"]),
        unscheduled=_read_table(data["unscheduled"]),
        attitudes={
            name: AttitudeSchedule.model_validate(attitude)
            for name, attitude in data["attitudes"].items()
        },
        members=[Satellite.model_validate(member) for member in data["members"]],
    )


def _read_flow(data: Mapping[str, Any]) -> DataFlowResult:
    """Reads a data flow."""
    # (in Python's types, unless they have nanoseconds)
    start, step = pd.Timestamp(data["start"]), _read_duration(data["step"])
    return restore_data_flow(
        {name: _read_table(data[name]) for name in _FLOW},
        start if start.nanosecond else start.to_pydatetime(),
        step if step.nanoseconds else step.to_pytimedelta(),
        data["storages"],
    )


def _read_balance(data: Mapping[str, Any]) -> EnergyBalance:
    """Reads an energy balance."""
    return EnergyBalance(**{name: _read_table(data[name]) for name in _ENERGY})


# tables


def _write_table(frame: pd.DataFrame) -> dict[str, Any]:
    """Writes a data frame (see `to_dict`)."""
    names = list(frame.columns)
    if not all(isinstance(name, str) for name in names) or len(set(names)) < len(names):
        raise ValueError("the names of the columns of a table must be text, each once")
    if frame.index.nlevels > 1:
        raise ValueError("the index of a table has one level: see reset_index")
    index = None
    if not frame.index.equals(pd.RangeIndex(len(frame))) or frame.index.name:
        kind, values = _write_column("index", pd.Series(frame.index))
        index = {"name": frame.index.name, "type": kind, "values": values}
    columns = {name: _write_column(name, frame[name]) for name in names}
    geometry = getattr(frame, "_geometry_column_name", None)
    systems = {
        name: frame[name].array.crs
        for name in names
        if str(frame[name].dtype) == "geometry"
    }
    return {
        "geometry": geometry if geometry in systems else None,
        "crs": {
            name: None if crs is None else crs.to_string()
            for name, crs in systems.items()
        },
        "columns": {name: kind for name, (kind, _) in columns.items()},
        "index": index,
        "rows": [
            dict(zip(names, values))
            for values in (
                zip(*(values for _, values in columns.values()))
                if names
                else ([] for _ in range(len(frame)))
            )
        ],
    }


def _read_table(data: Mapping[str, Any]) -> pd.DataFrame:
    """Reads a data frame (see `_write_table`)."""
    rows, index = data["rows"], data["index"]
    labels: pd.Index = pd.RangeIndex(len(rows))
    if index is not None:
        column = _read_column(index["values"], index["type"])
        labels = pd.Index(column, name=index["name"])
    columns = {
        name: _read_column([row[name] for row in rows], kind, data["crs"].get(name))
        for name, kind in data["columns"].items()
    }
    frame = pd.DataFrame(columns, index=pd.RangeIndex(len(rows)))
    frame.index = labels
    if data["geometry"] is not None:
        return gpd.GeoDataFrame(frame, geometry=data["geometry"])
    return gpd.GeoDataFrame(frame) if data["crs"] else frame


def _write_column(name: str, column: pd.Series) -> tuple[Any, list[Any]]:
    """Writes the type of a column, by which to read it, and its values as
    plain values (see `to_dict`)."""
    if isinstance(column.dtype, pd.CategoricalDtype):
        return _write_categories(name, column)
    dtype, kind = str(column.dtype), getattr(column.dtype, "kind", "O")
    if dtype.startswith("timedelta64"):
        return dtype, _write_durations(column.to_numpy())
    values = [None if _is_missing(value) else value for value in column.tolist()]
    write: Callable[[Any], Any] = _write_value
    if dtype == "geometry":
        write = _write_geometry
    elif kind == "M":
        write = _write_time
        if isinstance(column.dtype, pd.DatetimeTZDtype):
            zone = _write_zone(name, column.dtype.tz)
            dtype = f"datetime64[{column.dtype.unit}, {zone}]"
    elif kind == "m":  # (of pyarrow)
        write = _write_duration
    elif kind == "f":
        write = _write_plain
    elif dtype == "object":
        for item, (types, write_item, _) in _OBJECTS.items():
            found = [isinstance(value, types) for value in values if value is not None]
            if found and all(found):
                dtype, write = f"object[{item}]", write_item
    try:
        return dtype, [None if value is None else write(value) for value in values]
    except (TypeError, ValueError) as error:
        kind_of_error = TypeError if isinstance(error, TypeError) else ValueError
        raise kind_of_error(f"column {name!r}: {error}") from error


def _read_column(values: list[Any], kind: Any, crs: str | None = None) -> pd.Series:
    """Reads the values of a column of a type (see `_write_column`)."""
    if isinstance(kind, Mapping):
        return _read_categories(values, kind)
    if kind == "geometry":
        shapes = [None if value is None else shape(value) for value in values]
        return gpd.GeoSeries(shapes, crs=crs)
    if kind.startswith("object"):
        item = kind[len("object[") : -1]
        read = _OBJECTS[item][2] if item else _read_value
        return pd.Series(
            [None if value is None else read(value) for value in values], dtype=object
        )
    if kind.startswith("datetime64"):
        times = pd.Series(values, dtype=object)
        unit, _, zone = kind[len("datetime64[") : -1].partition(", ")
        dtype = pd.DatetimeTZDtype(unit, _read_zone(zone)) if zone else kind
        return pd.to_datetime(times, utc=bool(zone), format="ISO8601").astype(dtype)
    if kind.startswith("timedelta64"):
        return pd.Series(_read_durations(values, kind))
    # the type of text is `str` from pandas 3, and `object` before
    dtype = pd.Series(["a"]).dtype if kind == "str" else pd.api.types.pandas_dtype(kind)
    # (times and durations of pyarrow)
    convert = {"f": float, "M": pd.Timestamp, "m": _read_duration}.get(dtype.kind)
    if convert is not None:
        values = [None if value is None else convert(value) for value in values]
    return pd.Series(values, dtype=object).astype(dtype)


def _write_categories(name: str, column: pd.Series) -> tuple[Any, list[Any]]:
    """Writes a categorical column (see `_write_column`)."""
    if any(isinstance(category, tuple) for category in column.cat.categories):
        raise TypeError(f"column {name!r}: JSON has no categories of type tuple")
    kind, categories = _write_column(name, pd.Series(column.cat.categories))
    return (
        {
            "categories": {"type": kind, "values": categories},
            "ordered": bool(column.cat.ordered),
        },
        [None if code < 0 else categories[code] for code in column.cat.codes],
    )


def _read_categories(values: list[Any], kind: Mapping[str, Any]) -> pd.Series:
    """Reads a categorical column (see `_write_categories`)."""
    of = kind["categories"]
    categories = pd.Index(_read_column(of["values"], of["type"]))
    codes = np.full(len(values), -1)
    present = [i for i, value in enumerate(values) if value is not None]
    if present:
        found = _read_column([values[i] for i in present], of["type"])
        codes[present] = categories.get_indexer(pd.Index(found))
    return pd.Series(
        pd.Categorical.from_codes(codes, categories, ordered=kind["ordered"])
    )


# values


def _is_missing(value: Any) -> bool:
    """Whether a value is missing (a list or a mapping is not)."""
    return (
        value is None
        or value is pd.NaT
        or value is pd.NA
        or (isinstance(value, (float, np.floating)) and math.isnan(value))
        or (isinstance(value, (np.datetime64, np.timedelta64)) and np.isnat(value))
    )


_PER_SECOND = {"s": 1, "ms": 10**3, "us": 10**6, "ns": 10**9}
"""The number of each unit of the durations of pandas in a second."""


def _write_durations(values: np.ndarray) -> list[Any]:
    """
    Writes durations (of any unit of pandas) in seconds, so that they are read
    exactly: as a number, or as text for one that a number does not hold.
    """
    per = _PER_SECOND[np.datetime_data(values.dtype)[0]]
    written: list[Any] = []
    for count, missing in zip(values.astype("int64").tolist(), np.isnat(values)):
        seconds = None if missing else count / per
        # (the digits of a number hold any count below this)
        if not missing and abs(count) >= 2**50:
            if _count_units(seconds, per) != count:
                seconds = f"{Decimal(count) / per:f}"
        written.append(seconds)
    return written


def _count_units(seconds: float | str, per: int) -> int:
    """Gets a duration (see `_write_durations`) in units, by its digits rather
    than the binary number nearest to them."""
    return round(Decimal(str(seconds)) * per)


def _read_durations(values: list[Any], dtype: str) -> np.ndarray:
    """Reads durations as of a type of numpy (see `_write_durations`)."""
    per = _PER_SECOND[np.datetime_data(np.dtype(dtype))[0]]
    missing = np.iinfo("int64").min  # as numpy has it
    counts = [missing if v is None else _count_units(v, per) for v in values]
    return np.array(counts, dtype="int64").view(dtype)


def _write_duration(value: timedelta | np.timedelta64) -> float | str:
    """Writes a duration in seconds (see `_write_durations`)."""
    return _write_durations(np.array([pd.Timedelta(value).to_timedelta64()]))[0]


def _read_duration(seconds: float | str) -> pd.Timedelta:
    """Reads a duration in seconds."""
    # (those of microseconds may be longer than those of nanoseconds)
    unit = "ns" if _count_units(seconds, 10**9) % 1000 else "us"
    return pd.Timedelta(_read_durations([seconds], f"timedelta64[{unit}]")[0])


def _write_time(value: datetime | np.datetime64) -> str:
    """Writes a time in ISO 8601 (in UTC, if its offset has seconds, as local
    times before time zones do, which pandas does not read)."""
    time = pd.Timestamp(value)
    offset = time.utcoffset()
    if offset is not None and offset % timedelta(minutes=1):
        time = time.tz_convert("UTC")
    return time.isoformat()


def _write_zone(name: str, zone: tzinfo) -> str:
    """
    Writes the time zone of a column: its name in the IANA database, or its
    offset from UTC if it is fixed (whose own name may be that of another
    zone).

    Raises:
        ValueError: if it has neither.
    """
    # (of `zoneinfo` and `dateutil`, and of `pytz`)
    key = getattr(zone, "key", None) or getattr(zone, "zone", None)
    if key is not None:
        return key
    offset = zone.utcoffset(None)
    if offset is None:
        raise ValueError(
            f"column {name!r}: the time zone {zone} has no name of the IANA "
            + "database: see pandas.Series.dt.tz_convert"
        )
    text = datetime.min.replace(tzinfo=timezone(offset)).isoformat()
    return text[len("0001-01-01T00:00:00") :] if offset else "UTC"


def _read_zone(zone: str) -> str | tzinfo | None:
    """Reads a time zone (see `_write_zone`)."""
    if zone.startswith(("+", "-")):
        return datetime.fromisoformat(f"2000-01-01T00:00:00{zone}").tzinfo
    return zone


def _write_geometry(value: shapely.Geometry) -> dict[str, Any]:
    """
    Writes a geometry in GeoJSON, without elevations that are missing.

    Raises:
        ValueError: if other coordinates are missing, any are infinite, or
            it has measures (M), none of which GeoJSON has.
    """
    # (GEOS has measures from version 3.12)
    if shapely.geos_version >= (3, 12, 0) and getattr(value, "has_m", False):
        raise ValueError(
            f"GeoJSON has no measures: {value} (see shapely.force_2d and force_3d)"
        )
    if value.is_empty and value.geom_type == "Point":
        return {"type": "Point", "coordinates": []}  # (an error in shapely 2.0)
    if value.has_z:
        elevations = shapely.get_coordinates(value, include_z=True)[:, 2]
        if np.isnan(elevations).all():
            value = shapely.force_2d(value)
    if not np.isfinite(shapely.get_coordinates(value, include_z=value.has_z)).all():
        raise ValueError(f"GeoJSON has no missing or infinite coordinates: {value}")
    return _write_plain(dict(mapping(value)))


_OBJECTS: dict[str, tuple[Any, Callable[[Any], Any], Callable[[Any], Any]]] = {
    "time": ((datetime, np.datetime64), _write_time, pd.Timestamp),
    "duration": ((timedelta, np.timedelta64), _write_duration, _read_duration),
    "geometry": (shapely.Geometry, _write_geometry, shape),
}
"""The objects that JSON does not have: their types, and the functions that
write and read them, by the name in the type of a column or in a tag."""


def _write_value(value: Any) -> Any:
    """
    Writes a value of a column of objects as plain values, so that
    `_read_value` reads it: tagged, if JSON does not have it (see `to_dict`).

    Raises:
        TypeError: if it has a value of another type.
    """
    if isinstance(value, str):
        return _write_plain(value)
    if _is_missing(value):
        return None
    for name, (types, write, _) in _OBJECTS.items():
        if isinstance(value, types):
            return {f"${name}": write(value)}
    if isinstance(value, np.ndarray):
        # (numpy gives the integers of its times of nanoseconds, not times)
        value = list(value) if value.dtype.kind in "mM" else value.tolist()
    if isinstance(value, (list, tuple)):
        return [_write_value(item) for item in value]
    if isinstance(value, Mapping) and all(isinstance(key, str) for key in value):
        items = {str(key): _write_value(item) for key, item in value.items()}
        tagged = any(key.startswith("$") for key in items)
        return {"$mapping": items} if tagged else items
    plain = _write_plain(value)
    return {"$number": plain} if plain in ("Infinity", "-Infinity") else plain


def _read_value(value: Any) -> Any:
    """Reads a value of a column of objects (see `_write_value`)."""
    if isinstance(value, list):
        return [_read_value(item) for item in value]
    if not isinstance(value, Mapping):
        return value
    tag, content = next(iter(value.items()), ("", None))
    if tag == "$mapping":
        value = content
    elif tag == "$number":
        return float(content)
    elif tag.startswith("$"):
        return _OBJECTS[tag[1:]][2](content)
    return {key: _read_value(item) for key, item in value.items()}


def _write_plain(value: Any) -> Any:
    """
    Writes a value as plain values: numbers (infinite ones as text), text,
    and lists and mappings of them.

    Raises:
        TypeError: if it has a value of another type.
    """
    if isinstance(value, np.generic):
        value = value.item()
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        if math.isnan(value):
            return None
        if math.isinf(value):
            return "Infinity" if value > 0 else "-Infinity"
        return value
    if isinstance(value, np.ndarray):
        value = value.tolist()
    if isinstance(value, (list, tuple)):
        return [_write_plain(item) for item in value]
    if isinstance(value, Mapping) and all(isinstance(key, str) for key in value):
        return {key: _write_plain(item) for key, item in value.items()}
    raise TypeError(
        f"JSON has no values of type {type(value).__name__}: convert them to text "
        + "or numbers"
    )


_READERS: dict[str, Callable[[Mapping[str, Any]], Any]] = {
    "table": _read_table,
    "TaskingPlan": _read_plan,
    "DataFlowResult": _read_flow,
    "EnergyBalance": _read_balance,
}
"""The functions that read results, by their type."""
