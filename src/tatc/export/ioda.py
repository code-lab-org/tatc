"""
Exports observations as the IODA files of the Joint Effort for Data
assimilation Integration (JEDI), in the layout written by JCSDA's
ioda-converters (`pyiodaconv/ioda_conv_engines.py`): a dimension `Location`
of the observations, and groups `MetaData` (places, times, and geometry),
`ObsValue` (values), `ObsError` (standard deviations of their errors), and
`PreQC` (quality flags). Its types and attributes follow the files of
ioda-converters' tests and the rules of ioda's validator
(`share/ioda/yaml/validation/ObsSpace.yaml`). Requires netCDF4.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from os import PathLike
from pathlib import Path
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from .. import __version__
from .._core.results import get_observation_times
from ._common import check_columns, get_places, get_values, is_duration

FLOAT_FILL = np.float32(9.969209968386869e36)
"""The fill value of float32 variables (`get_default_fill_val` of
ioda-converters' `ioda_conv_engines.py`)."""

INT32_FILL = np.int32(-2147483647)
"""The fill value of int32 variables (as of ioda-converters)."""

INT64_FILL = np.int64(-9223372036854775806)
"""The fill value of int64 variables (as of ioda-converters)."""

DATETIME_UNITS = "seconds since 1970-01-01T00:00:00Z"
"""The units of `MetaData/dateTime` (int64 seconds, as of ioda-converters)."""

LAYOUT = "ObsGroup"
"""The data layout of the files (their global attribute `_ioda_layout`, of
version 0, as of ioda's `ObsGroup`)."""

_FILLS = {fill.dtype: fill for fill in (FLOAT_FILL, INT32_FILL, INT64_FILL)}
"""The fill value of each type of variable."""

_GEOMETRY = {
    "sensorZenithAngle": ("platform_alt", True),
    "sensorAzimuthAngle": ("platform_az", False),
    "solarZenithAngle": ("solar_alt", True),
    "solarAzimuthAngle": ("solar_az", False),
}
"""The `MetaData` of the viewing geometry: each from a column of
observations (see `tatc.analysis.collect_observations`), in degrees, and
whether it is a zenith angle (90 degrees less an elevation angle)."""


def _float(values: np.ndarray) -> np.ndarray:
    """Gets float32 values, with the fill value for missing values."""
    return np.where(np.isfinite(values), values, FLOAT_FILL).astype(np.float32)


def _metadata(observations: pd.DataFrame, column: str) -> np.ndarray:
    """Gets the values of a column of metadata: integers (such as identifiers)
    and booleans as int32, or int64 if they need it, and other numbers as
    float32."""
    values = observations[column]
    if not (
        pd.api.types.is_integer_dtype(values) or pd.api.types.is_bool_dtype(values)
    ):
        return _float(get_values(observations, column))
    known = values.dropna()
    for fill in (INT32_FILL, INT64_FILL):
        # the fill value itself would be read as missing
        if known.empty or (
            int(known.min()) > int(fill)
            and int(known.max()) <= np.iinfo(fill.dtype).max
        ):
            return values.to_numpy(dtype=fill.dtype, na_value=fill)
    raise ValueError(f"column {column!r} has integers beyond those of int64")


def _flags(observations: pd.DataFrame, column: str) -> np.ndarray:
    """Gets the values of a column of quality flags as int32."""
    values = get_values(observations, column)
    known = values[np.isfinite(values)]
    if np.any(
        (known != np.round(known))
        | (known <= INT32_FILL)
        | (known > np.iinfo(np.int32).max)
    ):
        raise ValueError(f"the flags of column {column!r} must be int32 integers")
    return np.where(np.isfinite(values), values, INT32_FILL).astype(np.int32)


def _set_attributes(target: Any, attributes: Mapping[str, Any]) -> None:
    """Sets the attributes of a netCDF4 dataset, group, or variable, with
    strings as variable-length strings (as ioda writes them)."""
    for name, value in attributes.items():
        if isinstance(value, str):
            target.setncattr_string(name, value)
        else:
            target.setncattr(name, value)


def _error_column(observations: gpd.GeoDataFrame, column: str) -> str | None:
    """Gets the column of the standard deviations of the errors of a column of
    values (see `tatc.analysis.simulate_observation_errors`), if any."""
    for base in (column, column.removesuffix("_observed")):
        candidate = f"{base}_error_std"
        if candidate in observations.columns:
            return candidate
    return None


def to_ioda(
    observations: gpd.GeoDataFrame,
    path: str | PathLike,
    variables: Mapping[str, str],
    errors: Mapping[str, str] | None = None,
    qc: Mapping[str, str] | None = None,
    units: Mapping[str, str] | None = None,
    metadata: Mapping[str, str] | None = None,
    global_attributes: Mapping[str, Any] | None = None,
    time_column: str | None = None,
) -> None:
    """
    Exports observations (such as those sampled from a nature run with
    simulated errors, see `tatc.analysis.simulate_observation_errors`) as an
    IODA file of JEDI, as the observations of an observing system
    simulation experiment (OSSE) to assimilate: a dimension `Location` of the
    observations, and groups:

    - `MetaData`: `latitude` and `longitude` (degrees, of each point, or a
      point on the surface of each region), `dateTime` (int64 seconds since
      1970-01-01T00:00:00Z), `height` (meters above the WGS 84 ellipsoid, if
      any observation is a point with a z-coordinate), `sensorZenithAngle`,
      `sensorAzimuthAngle`, `solarZenithAngle`, and `solarAzimuthAngle`
      (degrees, from the columns `platform_alt`, `platform_az`, `solar_alt`,
      and `solar_az`, if given), `sequenceNumber` (int32, the `observation`
      of profiles, see `tatc.analysis.sample_profiles`), and other columns of
      numbers (`metadata`: int32, or int64 if they need it, for booleans and
      integers such as identifiers, and float32 for others, with their
      `units`, which ioda's validator requires for all but some identifiers
      and counts);
    - `ObsValue`: the values of each variable (float32), named as JEDI's
      UFO names them (such as `airTemperature`), which the user gives;
    - `ObsError`: the standard deviation of each variable's errors (by
      default, its `{column}_error_std` column, or that of the column without
      its `_observed` suffix, if any);
    - `PreQC`: quality flags of each variable (int32), from columns, if given.

    Missing values are the fill values of ioda-converters (`FLOAT_FILL`,
    `INT32_FILL`, and `INT64_FILL`), durations are in seconds, and geometries
    of other coordinate reference systems are converted to longitudes and
    latitudes. The variable `Location` (int64) holds the index of each
    observation, as ioda writes it (ioda-converters write zeros, and ioda's
    `ObsSpace` does not use its values). String attributes are
    variable-length strings, and the global attributes `_ioda_layout`
    (`LAYOUT`) and `_ioda_layout_version` (0) name the layout, as ioda writes
    them. Files were read by ioda 2.12.0 (of jedi-bundle 2026.1.0), whose
    `ObsSpace` reads the values, missing values, times, and records written,
    and they pass its validator (but for `metadata` names that are not in
    its conventions). Requires netCDF4.

    Args:
        observations (geopandas.GeoDataFrame): The observations.
        path (str | os.PathLike): The file to write.
        variables (Mapping[str, str]): The IODA name of the variable of each
            column of values (such as `{"temperature_observed":
            "airTemperature"}`), without its group.
        errors (Mapping[str, str] | None): The column of the standard
            deviations of the errors of each column of values, or `None` to
            find them (see above).
        qc (Mapping[str, str] | None): The column of the quality flags of
            each column of values, if any.
        units (Mapping[str, str] | None): The units of each column of
            values or of `metadata`, if any.
        metadata (Mapping[str, str] | None): The IODA name of other numeric
            columns to write to `MetaData`, each unlike those written
            from the observations (above).
        global_attributes (Mapping[str, Any] | None): The global attributes
            of the file (besides `converter`).
        time_column (str | None): The column of the times of the
            observations, or `None` (default) for the first of `epoch`,
            `time`, or `closest_time`, or else the midpoint of `start` and
            `end`.

    Raises:
        ValueError: If the observations do not have the columns named, those
            exported are not of numbers or durations (or integers, for `qc`),
            `errors` or `qc` are of columns that are not `variables`, or the
            name of a variable has a group or is that of another in its group.
            After any error, an earlier file is as it was.
    """
    # pylint: disable=import-outside-toplevel,no-member
    import netCDF4

    errors, qc, metadata = errors or {}, qc or {}, metadata or {}
    units = units or {}
    check_columns(
        observations,
        [*variables, *errors.values(), *qc.values(), *metadata, *units],
    )
    for name, columns in (("errors", errors), ("qc", qc)):
        unknown = [column for column in columns if column not in variables]
        if unknown:
            raise ValueError(f"{name} of columns {unknown} that are not variables")
    # the values and attributes of each variable, by group and name, which are
    # all found before the file is written
    contents: dict[tuple[str, str], tuple[np.ndarray, dict[str, str]]] = {}

    def add(group: str, name: str, values: np.ndarray, unit: str | None = None):
        if "/" in name:
            raise ValueError(f"name {name!r} must not have a group (it is in {group})")
        if (group, name) in contents:
            raise ValueError(f"more than one variable is named {group}/{name}")
        contents[(group, name)] = (values, {} if unit is None else {"units": unit})

    def get_unit(column: str) -> str | None:
        return units.get(column, "s" if is_duration(observations, column) else None)

    longitude, latitude, height = get_places(observations)
    times = get_observation_times(observations, time_column)
    seconds = times.dt.round("s").dt.tz_localize(None).to_numpy("datetime64[s]")
    add("MetaData", "latitude", _float(latitude), "degrees_north")
    add("MetaData", "longitude", _float(longitude), "degrees_east")
    add(
        "MetaData",
        "dateTime",
        np.where(np.isnat(seconds), INT64_FILL, seconds.astype(np.int64)),
        DATETIME_UNITS,
    )
    if np.any(np.isfinite(height)):
        add("MetaData", "height", _float(height), "m")
    for name, (column, zenith) in _GEOMETRY.items():
        if column in observations.columns:
            values = get_values(observations, column)
            add("MetaData", name, _float(90 - values if zenith else values), "degree")
    if "observation" in observations.columns:
        sequence = pd.factorize(observations["observation"], sort=True)[0]
        # without units, which ioda's validator prohibits for it
        add(
            "MetaData",
            "sequenceNumber",
            np.where(sequence < 0, INT32_FILL, sequence).astype(np.int32),
        )
    for column, name in metadata.items():
        add("MetaData", name, _metadata(observations, column), get_unit(column))
    for column, name in variables.items():
        unit = get_unit(column)
        add("ObsValue", name, _float(get_values(observations, column)), unit)
        error = errors.get(column, _error_column(observations, column))
        if error is not None:
            add("ObsError", name, _float(get_values(observations, error)), unit)
        if column in qc:
            add("PreQC", name, _flags(observations, qc[column]))

    # written in memory first, so that an error (such as of an attribute's type)
    # leaves any earlier file as it was
    dataset = netCDF4.Dataset("observations.nc4", "w", memory=1)
    try:
        dataset.createDimension("Location", len(observations))
        location = dataset.createVariable("Location", "i8", ("Location",))
        location[:] = np.arange(len(observations), dtype=np.int64)
        _set_attributes(
            dataset,
            {
                "_ioda_layout": LAYOUT,
                "_ioda_layout_version": np.array([0], dtype=np.int32),
                "converter": f"TAT-C {__version__}",
                **(global_attributes or {}),
            },
        )
        groups = {
            name: dataset.createGroup(name)
            for name in ("MetaData", "ObsValue", "ObsError", "PreQC")
        }
        for (group, name), (values, attributes) in contents.items():
            variable = groups[group].createVariable(
                name, values.dtype, ("Location",), fill_value=_FILLS[values.dtype]
            )
            variable[:] = values
            _set_attributes(variable, attributes)
    finally:
        content = dataset.close()
    Path(path).write_bytes(content)
