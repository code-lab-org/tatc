"""
Results of analyses as JSON data, such as for the response of a service, or
to keep a plan and return to it: tables of results (such as observations),
imaging plans, data flows, and energy balances.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from datetime import datetime, timedelta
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
      text in ISO 8601, durations are numbers of seconds, geometries are
      GeoJSON geometries, and missing values are `null`. Infinite numbers are
      the text `"Infinity"` or `"-Infinity"`, as JSON has no such numbers.
    * `columns`: the type of each column in pandas, by which to read it.
    * `index`: the `name`, `type`, and `values` of the index, or `null` for
      row numbers.
    * `geometry` and `crs`: the column of the geometries of the table and
      their coordinate reference system, or `null`.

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
            lists or mappings of numbers and text.
        ValueError: if a table has several columns of a name, names that are
            not text, an index of several levels, or geometries in several
            coordinate reference systems.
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
            "step": result.step.total_seconds(),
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
    types again, but the missing values of columns of objects are `None`, and
    their tuples are lists.

    Args:
        data (Mapping[str, Any]): The dictionary, such as read by
            `json.loads`.

    Returns:
        pandas.DataFrame | TaskingPlan | DataFlowResult | EnergyBalance: the
            results (a `geopandas.GeoDataFrame` for a table with geometries)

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
    return restore_data_flow(
        {name: _read_table(data[name]) for name in _FLOW},
        datetime.fromisoformat(data["start"]),
        timedelta(seconds=data["step"]),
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
        column = pd.Series(frame.index)
        index = {
            "name": frame.index.name,
            "type": str(column.dtype),
            "values": _write_column("index", column),
        }
    columns = {name: _write_column(name, frame[name]) for name in names}
    geometry = getattr(frame, "_geometry_column_name", None)
    geometry = geometry if geometry in names else None
    crs = None if geometry is None else frame[geometry].crs
    for name in names:
        if str(frame[name].dtype) == "geometry" and frame[name].crs != crs:
            raise ValueError(
                f"the geometries of column {name!r} are in another coordinate "
                + "reference system than those of the table: see to_crs"
            )
    return {
        "geometry": geometry,
        "crs": None if crs is None else crs.to_string(),
        "columns": {name: str(frame[name].dtype) for name in names},
        "index": index,
        "rows": [
            dict(zip(names, values))
            for values in (
                zip(*columns.values()) if names else ([] for _ in range(len(frame)))
            )
        ],
    }


def _read_table(data: Mapping[str, Any]) -> pd.DataFrame:
    """Reads a data frame (see `_write_table`)."""
    rows, index = data["rows"], data["index"]
    labels: pd.Index = pd.RangeIndex(len(rows))
    if index is not None:
        column = _read_column(index["values"], index["type"], None)
        labels = pd.Index(column, name=index["name"])
    columns = {
        name: _read_column([row[name] for row in rows], dtype, data["crs"])
        for name, dtype in data["columns"].items()
    }
    frame = pd.DataFrame(columns, index=pd.RangeIndex(len(rows)))
    frame.index = labels
    if data["geometry"] is not None:
        return gpd.GeoDataFrame(frame, geometry=data["geometry"], crs=data["crs"])
    return frame


def _write_column(name: str, column: pd.Series) -> list[Any]:
    """Writes the values of a column as plain values (see `to_dict`)."""
    kind = getattr(column.dtype, "kind", "O")
    write: Callable[[Any], Any] = _write_plain
    if str(column.dtype) == "geometry":
        write = _write_geometry
    elif kind == "M":
        write = pd.Timestamp.isoformat
    elif kind == "m":
        write = _write_duration
    try:
        return [None if _is_missing(v) else write(v) for v in column.tolist()]
    except TypeError as error:
        raise TypeError(f"column {name!r}: {error}") from error


def _read_column(values: list[Any], dtype: str, crs: str | None) -> pd.Series:
    """Reads the values of a column of a type (see `_write_column`)."""
    if dtype == "geometry":
        shapes = [None if value is None else shape(value) for value in values]
        return gpd.GeoSeries(shapes, crs=crs)
    if dtype.startswith("datetime64"):
        times = pd.Series(values, dtype=object)
        return pd.to_datetime(times, utc="," in dtype, format="ISO8601").astype(dtype)
    if dtype.startswith("timedelta64"):
        # (to the nanosecond, as seconds that are not whole are rounded)
        durations = [None if v is None else round(v * 1e9) for v in values]
        return pd.Series(
            [None if d is None else pd.Timedelta(d, unit="ns") for d in durations],
            dtype=object,
        ).astype(dtype)
    if dtype.casefold().startswith("float"):
        return pd.Series(
            [None if v is None else float(v) for v in values], dtype=object
        ).astype(dtype)
    return pd.Series(values, dtype=object).astype(_known(dtype))


def _known(dtype: str) -> Any:
    """Gets the type of a column of text in this version of pandas: `str` from
    pandas 3, and `object` before."""
    if dtype == "str":
        return pd.Series(["a"]).dtype
    return dtype


def _is_missing(value: Any) -> bool:
    """Whether a value is missing (a list or a mapping is not)."""
    return (
        value is None
        or value is pd.NaT
        or value is pd.NA
        or (isinstance(value, (float, np.floating)) and math.isnan(value))
    )


def _write_duration(value: pd.Timedelta) -> float:
    """Writes a duration in seconds, to the nanosecond (`total_seconds` of
    pandas 2.0 has only its microseconds)."""
    return value / pd.Timedelta(seconds=1)


def _write_geometry(value: shapely.Geometry) -> dict[str, Any]:
    """Writes a geometry in GeoJSON, whose coordinates are lists."""
    return _write_plain(dict(mapping(value)))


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
