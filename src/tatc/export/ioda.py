"""
Exports observations as the IODA files of the Joint Effort for Data
assimilation Integration (JEDI), in the layout written by JCSDA's
ioda-converters (`pyiodaconv/ioda_conv_engines.py`): a dimension `Location`
of the observations, a dimension `Channel` of the channels of a radiometer (if
any), and groups `MetaData` (places, times, and geometry), `ObsValue` (values),
`ObsError` (standard deviations of their errors), and `PreQC` (quality flags).
Its types and attributes follow the files of ioda-converters' tests and the
rules of ioda's validator (`share/ioda/yaml/validation/ObsSpace.yaml`).
Requires netCDF4.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterator, Mapping
from datetime import datetime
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

TEXT_FILL = ""
"""The fill value of text variables (variable-length strings)."""

DATETIME_UNITS = "seconds since 1970-01-01T00:00:00Z"
"""The units of `MetaData/dateTime`, and of other times (int64 seconds, as of
ioda-converters)."""

LAYOUT = "ObsGroup"
"""The data layout of the files (their global attribute `_ioda_layout`, of
version 0, as of ioda's `ObsGroup`)."""

_FILLS = {
    **{fill.dtype: fill for fill in (FLOAT_FILL, INT32_FILL, INT64_FILL)},
    np.dtype(object): TEXT_FILL,
}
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


def _seconds(observations: pd.DataFrame, column: str | None) -> np.ndarray:
    """Gets the times of observations (see `get_observation_times`) as int64
    seconds of `DATETIME_UNITS`."""
    times = get_observation_times(observations, column)
    seconds = times.dt.round("s").dt.tz_localize(None).to_numpy("datetime64[s]")
    return np.where(np.isnat(seconds), INT64_FILL, seconds.astype(np.int64))


def _from_categories(values: pd.Series) -> pd.Series:
    """Gets the values of a categorical column in the type of its categories,
    or that which also holds missing values, for integers and booleans."""
    categories = values.cat.categories
    if pd.api.types.is_integer_dtype(categories) or pd.api.types.is_bool_dtype(
        categories
    ):
        categories = pd.Series(categories).convert_dtypes()
    return values.astype(categories.dtype)


def _get_kind(observations: pd.DataFrame, column: str, has_units: bool) -> str:
    """Gets whether a column of metadata has `"text"`, `"times"`, or
    `"numbers"` (or durations), by its type or else its values that are not
    missing. Without any, those of objects are text, unless they have units."""
    values = observations[column]
    if pd.api.types.is_datetime64_any_dtype(values):
        return "times"
    if values.dtype != object:
        return "text" if pd.api.types.is_string_dtype(values) else "numbers"
    known = values.dropna()
    if known.empty:
        return "numbers" if has_units else "text"
    is_text = known.map(lambda value: isinstance(value, str)).to_numpy(dtype=bool)
    if is_text.any():
        if not is_text.all():
            raise ValueError(f"column {column!r} has both text and other values")
        return "text"
    if known.map(lambda value: isinstance(value, datetime)).all():
        return "times"
    return "numbers"


def _metadata(observations: pd.DataFrame, column: str, kind: str) -> np.ndarray:
    """Gets the values of a column of metadata of a kind (see `_get_kind`): text
    as objects, times as int64 seconds, integers (such as identifiers) and
    booleans as int32, or int64 if they need it, and other numbers as float32."""
    values = observations[column]
    if kind == "text":
        return values.astype(object).where(values.notna(), TEXT_FILL).to_numpy()
    if kind == "times":
        return _seconds(observations, column)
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


def _get_channels(
    channels: Mapping[str, int], variables: Mapping[str, str]
) -> dict[str, dict[int | None, str]]:
    """Gets the column of each channel of each variable, by name (the channel
    is `None` for a variable without channels)."""
    columns: dict[str, dict[int | None, str]] = {}
    for column, name in variables.items():
        number = None
        if column in channels:
            number = channels[column]
            if (
                isinstance(number, (bool, np.bool_))
                or not isinstance(number, (int, np.integer))
                or not 0 <= number <= np.iinfo(np.int32).max
            ):
                raise ValueError(
                    f"channel {number!r} of column {column!r} must be an int32 "
                    + "integer that is not negative"
                )
            number = int(number)
        named = columns.setdefault(name, {})
        if number in named or (named and (number is None) != (None in named)):
            raise ValueError(
                f"more than one variable is named ObsValue/{name}: give each "
                + "column its own number in `channels`"
            )
        named[number] = column
    return columns


def _get_variables(
    observations: pd.DataFrame,
    variables: Mapping[str, Mapping[int | None, str]],
    numbers: np.ndarray,
    errors: Mapping[str, str],
    qc: Mapping[str, str],
) -> Iterator[tuple[str, str, np.ndarray, str]]:
    """Gets the values, errors (if any), and flags (if any) of each variable (see
    `_get_channels`), by observation and by channel (of `numbers`) if it has
    channels: the group, name, and values of each, and a column of the variable."""

    def get_floats(column: str) -> np.ndarray:
        return _float(get_values(observations, column))

    def get_flags(column: str) -> np.ndarray:
        return _flags(observations, column)

    for name, columns in variables.items():
        for group, sources, get, fill in (
            ("ObsValue", dict(columns), get_floats, FLOAT_FILL),
            (
                "ObsError",
                {
                    number: errors.get(column, _error_column(observations, column))
                    for number, column in columns.items()
                },
                get_floats,
                FLOAT_FILL,
            ),
            (
                "PreQC",
                {n: qc.get(c) for n, c in columns.items()},
                get_flags,
                INT32_FILL,
            ),
        ):
            found = {n: source for n, source in sources.items() if source is not None}
            if not found:
                continue
            if None in found:
                values = get(found[None])
            else:
                values = np.full((len(observations), len(numbers)), fill)
                for number, source in found.items():
                    values[:, np.searchsorted(numbers, number)] = get(source)
            yield group, name, values, list(columns.values())[0]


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
    channels: Mapping[str, int] | None = None,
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
      of profiles, see `tatc.analysis.sample_profiles`), and other columns
      (`metadata`): text, such as of stations (strings), times (int64, as of
      `dateTime`), booleans and integers, such as identifiers (int32, or
      int64 if they need it), and other numbers (float32), with their
      `units`, which ioda's validator requires of numbers but for some
      identifiers and counts;
    - `ObsValue`: the values of each variable (float32), named as JEDI's
      UFO names them (such as `airTemperature`), which the user gives;
    - `ObsError`: the standard deviation of each variable's errors (by
      default, its `{column}_error_std` column, or that of the column without
      its `_observed` suffix, if any);
    - `PreQC`: quality flags of each variable (int32), from columns, if given.

    A radiometer measures a variable in many `channels`, such as the
    `brightnessTemperature` that each of a sounder's channels measures. Its
    columns, each of one channel, share the name of the variable, whose
    `ObsValue`, `ObsError`, and `PreQC` then have a second dimension
    `Channel`, whose variable (int32), like `MetaData/sensorChannelNumber`,
    holds the number of each channel, in increasing order. The channels of
    the file are those of all of its variables, with missing values for
    those that a variable does not have. JEDI takes radiances, brightness
    temperatures, and emissivities by channel only, even if there is only
    one, so give `channels` for those.

    JEDI's model of radiative transfer (CRTM) also reads `sensorViewAngle`,
    the angle of the view from nadir, and `sensorScanPosition`, the number of
    the view in its scan, which are not written unless `metadata` names them.
    For a sensor that scans across track, the angle is the `scan_angle` of
    `tatc.analysis.compute_observation_quality` (positive to the left of the
    direction of motion, which the files of other sources may define
    otherwise). For a conical scanner, it is instead the `cone_angle` of the
    instrument: its `scan_angle` is across track only.

    Missing values are the fill values of ioda-converters (`FLOAT_FILL`,
    `INT32_FILL`, and `INT64_FILL`) and empty text (`TEXT_FILL`),
    durations are in seconds, and geometries
    of other coordinate reference systems are converted to longitudes and
    latitudes. The variable `Location` (int64) holds the index of each
    observation, as ioda writes it (ioda-converters write zeros, and ioda's
    `ObsSpace` does not use its values). String attributes are
    variable-length strings, and the global attributes `_ioda_layout`
    (`LAYOUT`) and `_ioda_layout_version` (0) name the layout, as ioda writes
    them. Files without channels, text, or other times were read by ioda
    2.12.0 (of jedi-bundle 2026.1.0), whose `ObsSpace` reads the values,
    missing values, times, and records written, and they pass its validator
    (but for `metadata` names that are not in its conventions). Those with
    them follow the rules of its validator and the files of ioda-converters,
    but were not read by ioda. Requires netCDF4.

    Args:
        observations (geopandas.GeoDataFrame): The observations.
        path (str | os.PathLike): The file to write.
        variables (Mapping[str, str]): The IODA name of the variable of each
            column of values (such as `{"temperature_observed":
            "airTemperature"}`), without its group. Columns of different
            `channels` may share a name.
        errors (Mapping[str, str] | None): The column of the standard
            deviations of the errors of each column of values, or `None` to
            find them (see above).
        qc (Mapping[str, str] | None): The column of the quality flags of
            each column of values, if any.
        units (Mapping[str, str] | None): The units of each column of
            values or of `metadata`, if any.
        metadata (Mapping[str, str] | None): The IODA name of other columns
            to write to `MetaData` (such as `{"station":
            "stationIdentification"}`), of text, times, or numbers, each
            unlike those written from the observations (above). A column of
            objects whose values are all missing, or that has no rows, is of
            text, unless it has `units`: give it another type (such as
            `float`) if it is not.
        global_attributes (Mapping[str, Any] | None): The global attributes
            of the file (besides `converter`).
        time_column (str | None): The column of the times of the
            observations, or `None` (default) for the first of `epoch`,
            `time`, or `closest_time`, or else the midpoint of `start` and
            `end`.
        channels (Mapping[str, int] | None): The number of the channel of
            each column of values that is of one (such as `{"tb3_observed": 3,
            "tb4_observed": 4}`), if any.

    Raises:
        ValueError: If the observations do not have the columns named, those
            exported are not of numbers or durations (or integers, for `qc`,
            or also text or times, for `metadata`), `errors`, `qc`, or
            `channels` are of columns that are not `variables`, the columns
            of the channels of a variable have different units, `units` are of
            a column of times, or the name of a variable has a group or is
            that of another in its group (or of the same channel).
            After any error, an earlier file is as it was.
    """
    # pylint: disable=import-outside-toplevel,no-member
    import netCDF4

    errors, qc, metadata = errors or {}, qc or {}, metadata or {}
    units, channels = units or {}, channels or {}
    check_columns(
        observations,
        [*variables, *errors.values(), *qc.values(), *metadata, *units],
    )
    for name, given in (("errors", errors), ("qc", qc), ("channels", channels)):
        unknown = [column for column in given if column not in variables]
        if unknown:
            raise ValueError(f"{name} of columns {unknown} that are not variables")
    observations = observations.assign(
        **{
            column: _from_categories(observations[column])
            for column in metadata
            if isinstance(observations[column].dtype, pd.CategoricalDtype)
        }
    )
    columns = _get_channels(channels, variables)
    # the channels of the file, in order
    numbers = np.array(sorted(set(channels.values())), dtype=np.int32)
    # the values, dimensions, and attributes of each variable, by group and name,
    # which are all found before the file is written
    contents: dict[
        tuple[str, str], tuple[np.ndarray, tuple[str, ...], dict[str, str]]
    ] = {}

    def add(
        group: str,
        name: str,
        values: np.ndarray,
        unit: str | None = None,
        dimensions: tuple[str, ...] = ("Location",),
    ) -> None:
        if "/" in name:
            raise ValueError(f"name {name!r} must not have a group (it is in {group})")
        if (group, name) in contents:
            raise ValueError(f"more than one variable is named {group}/{name}")
        attributes = {} if unit is None else {"units": unit}
        contents[(group, name)] = (values, dimensions, attributes)

    def get_unit(column: str) -> str | None:
        return units.get(column, "s" if is_duration(observations, column) else None)

    for name, named in columns.items():
        if len({get_unit(column) for column in named.values()}) > 1:
            raise ValueError(f"the channels of {name} have different units")
    longitude, latitude, height = get_places(observations)
    add("MetaData", "latitude", _float(latitude), "degrees_north")
    add("MetaData", "longitude", _float(longitude), "degrees_east")
    add("MetaData", "dateTime", _seconds(observations, time_column), DATETIME_UNITS)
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
    if len(numbers):
        # without units, which ioda's validator prohibits for it
        add("MetaData", "sensorChannelNumber", numbers, None, ("Channel",))
    for column, name in metadata.items():
        unit = get_unit(column)
        kind = _get_kind(observations, column, column in units)
        if kind == "times":
            if unit not in (None, DATETIME_UNITS):
                raise ValueError(f"times of column {column!r} are in {DATETIME_UNITS}")
            unit = DATETIME_UNITS
        add("MetaData", name, _metadata(observations, column, kind), unit)
    for group, name, values, column in _get_variables(
        observations, columns, numbers, errors, qc
    ):
        dimensions = ("Location", "Channel")[: values.ndim]
        unit = None if group == "PreQC" else get_unit(column)
        add(group, name, values, unit, dimensions)

    # written in memory first, so that an error (such as of an attribute's type)
    # leaves any earlier file as it was
    dataset = netCDF4.Dataset("observations.nc4", "w", memory=1)
    try:
        dataset.createDimension("Location", len(observations))
        location = dataset.createVariable("Location", "i8", ("Location",))
        location[:] = np.arange(len(observations), dtype=np.int64)
        if len(numbers):
            # from whose values ioda finds the index of each channel
            dataset.createDimension("Channel", len(numbers))
            dataset.createVariable("Channel", "i4", ("Channel",))[:] = numbers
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
        for (group, name), (values, dimensions, attributes) in contents.items():
            variable = groups[group].createVariable(
                name,
                str if values.dtype == object else values.dtype,
                dimensions,
                fill_value=_FILLS[values.dtype],
            )
            variable[:] = values
            _set_attributes(variable, attributes)
    finally:
        content = dataset.close()
    Path(path).write_bytes(content)
