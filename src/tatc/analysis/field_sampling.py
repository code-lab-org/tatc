"""
Methods to sample fields (such as the variables of a nature run in an
observing system simulation experiment, OSSE) at the times and places of
observations: at their points, over the footprints of their samples, inside
their regions, at levels or by weights of levels, and as profiles at heights,
on regular, curvilinear, and unstructured grids.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Any, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

from ..utils._grids import FieldGrid
from .._core.results import get_observation_times
from .._core.time import get_local_solar_hours
from .._core.warnings import warn
from ._inputs import to_geographic
from ._radiometer import sample_radiometer
from ._fields import (
    field_times,
    fix_coordinates,
    get_dimension,
    get_grid,
    get_nearest_cells,
    get_points,
    get_time_steps,
    sample_values,
    select_period,
)
from ._weighted_means import (
    FieldSlices,
    SampleWeights,
    TimeSteps,
    compute_weighted_means,
)

_METHODS = ("nearest", "linear", "footprint", "area", "radiometer")
"""The methods of sampling a field."""

_FOOTPRINTS = ("gaussian", "uniform")
"""The shapes of footprints over which to weight a field."""


def _sample_weighted(
    observations: gpd.GeoDataFrame,
    field: Any,
    times: pd.Series,
    method: str,
    footprint: str,
    time_method: str,
    min_valid_fraction: float,
    dimensions: Mapping[str, str],
) -> tuple[np.ndarray, np.ndarray]:
    """
    Samples a field over the footprint or region of each observation (see
    `sample_field` and `compute_weighted_means`), at each of its levels, if
    any.

    Returns:
        tuple[numpy.ndarray, numpy.ndarray]: the values, and the share of
            each sample's weight on cells with values (`NaN` for a footprint
            of unknown sizes)
    """
    time_dim = get_dimension(field, ["time"], dimensions.get("time"))
    grid = get_grid(field, dimensions, time_dim)
    weights = SampleWeights(
        observations, grid, grid.cell_areas(field), method, footprint
    )
    steps = get_time_steps(
        field, time_dim, field_times(field, time_dim, times), time_method
    )
    return compute_weighted_means(
        weights,
        [FieldSlices(field, grid, time_dim)],
        TimeSteps(*steps),
        min_valid_fraction,
    )[0]


def _get_vertical(
    field: Any, grid: FieldGrid, time_dim: str, dimensions: Mapping[str, str]
) -> str | None:
    """
    Gets the vertical dimension of a field: its dimension besides time and
    those of its grid (named `level` of the dimensions, if given), or `None`
    if it has none.
    """
    other = [dim for dim in field.dims if dim != time_dim and dim not in grid.dims]
    given = dimensions.get("level")
    if given is not None:
        if given not in other:
            raise ValueError(f"the field has no vertical dimension named {given!r}")
        other.remove(given)
    if other and (given is not None or len(other) > 1):
        raise ValueError(
            "the field must have no dimensions besides time, those of its grid "
            + f"{grid.dims}, and a vertical dimension, not {other}: select them first"
        )
    return given or (str(other[0]) if other else None)


def _select_level(field: Any, vertical: str, level: float) -> Any:
    """
    Selects a level of a field: the values at a value of its vertical
    coordinate, interpolated linearly between the levels around it (`NaN`
    beyond its levels), or at a position (from zero) among levels without a
    coordinate.
    """
    coordinate = field[vertical].to_numpy()
    if vertical not in field.coords:
        # (so that the levels selected keep their positions)
        field = field.assign_coords({vertical: coordinate})
    if np.any(coordinate == level):
        return field.sel({vertical: level})
    below, above = coordinate[coordinate < level], coordinate[coordinate > level]
    if len(below) and len(above):
        # (the others need not be read)
        field = field.sel({vertical: [below.max(), above.min()]})
    return field.interp({vertical: level})


def _get_weights(weights: Any, field: Any, vertical: str, count: int) -> np.ndarray:
    """
    Gets the weights of a field's levels: along its vertical dimension (by
    its coordinate, if the weights have one), for every observation or along
    a dimension `observation` (in the order of the observations), with shape
    (levels,) or (observations, levels).
    """
    other = set(weights.dims) - {vertical, "observation"}
    if vertical not in weights.dims or other:
        raise ValueError(
            f"weights must be over the field's vertical dimension {vertical!r} "
            + f"(and optionally 'observation'), not {tuple(weights.dims)}"
        )
    if vertical in weights.coords:
        weights = weights.sel({vertical: field[vertical].to_numpy()})
    elif weights.sizes[vertical] != field.sizes[vertical]:
        raise ValueError(
            f"weights must have the {field.sizes[vertical]} levels of the field"
        )
    if "observation" in weights.dims:
        if weights.sizes["observation"] != count:
            raise ValueError(
                f"weights must have the {count} observations along 'observation'"
            )
        return weights.transpose("observation", vertical).to_numpy().astype(float)
    return weights.to_numpy().astype(float)


def _weigh_field(field: Any, vertical: str, weights: np.ndarray, time_dim: str) -> Any:
    """
    Sums the levels of a field weighted by their weights (see
    `_weigh_levels`), over the levels with values, as a field without its
    vertical dimension. Reads the levels of one time step at once.
    """
    # pylint: disable=import-outside-toplevel
    import xarray as xr

    weight = xr.DataArray(weights, dims=vertical)
    totals = []
    for step in range(field.sizes[time_dim]):
        levels = field.isel({time_dim: slice(step, step + 1)}).load()
        total = levels.fillna(0).dot(weight, dim=vertical)
        totals.append(total.where(levels.notnull().any(vertical)))
    result = xr.concat(totals, dim=time_dim, coords="minimal", compat="override")
    return result.assign_attrs(field.attrs).rename(field.name)


def _weigh_levels(values: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """
    Sums the values of levels (with shape (observations, levels)) weighted by
    their weights, over the levels with values (as of pressure levels below
    the ground), or `NaN` if none has a value.
    """
    weights = np.broadcast_to(weights, values.shape)
    finite = np.isfinite(values)
    total = np.sum(np.where(finite, weights * values, 0), axis=1)
    return np.where(np.any(finite, axis=1), total, np.nan)


def sample_field(
    observations: gpd.GeoDataFrame,
    field: Any,
    name: str | None = None,
    method: str = "nearest",
    time_column: str | None = None,
    dimensions: Mapping[str, str] | None = None,
    footprint: str = "gaussian",
    time_method: str = "nearest",
    min_valid_fraction: float = 0.5,
    level: float | None = None,
    weights: Any = None,
    field_of_view: float | None = None,
) -> gpd.GeoDataFrame:
    """
    Samples a field (such as a variable of a nature run) at the time and place
    of each observation: at its point (or the representative point of its
    region), by the nearest value or by linear interpolation in time and
    space; over the footprint of its sample or inside its region, by the
    mean of the field's cells weighted by the footprint or the region and by
    their areas; or as a wide-field radiometer measures it from a
    satellite's position. Observations outside the period of the field (by more than
    half a time step before its first time or after its last), or outside its
    extent, have no value (`NaN`). Requires xarray.

    The field may be on a regular grid, with latitude and longitude
    dimensions; on a curvilinear grid, with two-dimensional latitude and
    longitude coordinates (as of a regional model on a projected grid, such
    as WRF's `XLAT` and `XLONG`, taken at the first time if they vary in
    time); or on an unstructured grid, with latitude and longitude
    coordinates of a dimension of cells (as of an MPAS mesh's `latCell` and
    `lonCell`, in degrees or, if their units say so, radians). A regular
    grid's extent reaches half a spacing beyond its outer latitudes and,
    unless they go around the globe, longitudes. Grids that are not regular
    are sampled at their nearest cells (found on the sphere, so they may
    cross the antimeridian), and their extent reaches about half the diagonal
    of a cell beyond their outer cells; they cannot be interpolated
    linearly.

    With `method="footprint"`, each observation's sample (see
    `compute_sample_sizes`, whose `sample_along`, `sample_cross`, and
    `sample_azimuth` it needs) is centered at its centroid, its along-track
    size lies in the direction of its azimuth on the ground, and its
    cross-track size perpendicular to it. Its footprint is `"gaussian"`
    (default), with the sizes as the full widths at half maximum, as of the
    response of a beam or pixel, weighted within 1.5 times the larger; or
    `"uniform"`, a rectangle of the sizes. With `method="area"`, the cells
    whose centers lie inside each observation's region (such as the viewed
    part of a feature, see `collect_feature_observations`, centered across
    the antimeridian if split at it) are weighted equally. A footprint or
    region smaller than the cell nearest its center, one without cells whose
    centers are inside it, and a footprint without sizes or an azimuth (as
    of an instrument without samples), take the value of that cell. A
    region's cells on the antimeridian are inside it if it lies on both sides
    (as split at it), and a region may be drawn beyond 180 degrees. The edges
    of regions are straight in longitude and latitude.

    The share of a sample's weight on cells with values is given as
    `{name}_valid_fraction`: the weights of those cells (with their areas)
    relative to the weights of all the cells of the footprint or region
    (with values or not), times the share of the footprint or region within
    the extent of the field (found at points over it). It is less than 1
    where the footprint extends beyond the extent of the field (as of a
    regional nature run) or over cells without values (such as those of a
    field defined only over the ocean), but not for how the cells' centers
    fall in it. Samples whose share is less than `min_valid_fraction` have
    no value; those without sizes have an unknown share (`NaN`). Footprints
    are found in the plane tangent to the Earth at their centers, which suits
    footprints much smaller than the Earth.

    With `method="radiometer"`, each observation is a satellite's position
    (a point with its altitude above the WGS 84 ellipsoid as its z, in
    meters, as of `collect_orbit_track`), and its value is the flux that a
    wide-field radiometer with a cosine response measures from a field of
    Lambertian fluxes (such as the top-of-atmosphere fluxes of the Earth's
    radiation budget), scaled to the surface: the mean of the cells that it
    sees, weighted by the cosine of each cell's emission angle (between its
    normal and the line to the satellite) and of its viewing angle (between
    nadir and the line to the cell), over the square of their distance, and
    by its area. A uniform field gives its value. The cells lie on the WGS 84
    ellipsoid at their latitudes and longitudes, and are seen if the
    satellite is above their horizons and within half its `field_of_view`
    of nadir (`None` for the whole of the Earth it sees, a central angle of
    25.7 degrees at an altitude of 700 km). The share of a view within the
    extent of a field that does not cover the globe is the sum of the
    weights of its cells relative to the integral of the weights over the
    view (a factor of pi times the square of the sine of the half angle that
    the view subtends).

    A field with a vertical dimension (such as the levels of a nature run,
    besides time and those of its grid) is sampled at a `level` (a value of
    its vertical coordinate, such as a pressure, interpolated linearly between
    levels), or as the sum of its levels weighted by `weights` (an
    `xarray.DataArray` over its vertical dimension, as of a column amount's
    layer thicknesses or an instrument's weighting function or averaging
    kernel, which the user gives; levels without values, as below the
    ground, are left out of the sum). Weights over the vertical dimension
    alone are applied to the field before sampling it (by any method);
    weights that vary by observation (along a dimension `observation`, in
    the order of the observations, as of averaging kernels that depend on the
    scene) are applied to the nearest or interpolated values of each
    observation's levels, or to their means over its footprint or region. See
    `sample_profiles` for the values of each level, and `sample_dataset` for
    those over footprints and of several variables at once.

    The time of a sample is that of the nearest time step of the field
    (`time_method="nearest"`, as suits a field of means over intervals
    centered on its times), or its values are interpolated linearly between
    the steps before and after it (`"linear"`, with no value outside the
    field's period), as they are, like those in space, of
    `method="linear"`.

    Args:
        observations (geopandas.GeoDataFrame): The observations, with the time
            (`time_column`) of each sample (and, for footprints, the sizes and
            azimuth of each sample, see `compute_sample_sizes`).
        field (xarray.DataArray): The field, with a dimension of time and the
            latitudes and longitudes of its grid (by default named `time`,
            and any of `lat`, `latitude`, `XLAT`, `latCell`, or `nav_lat`
            and of `lon`, `longitude`, `XLONG`, `lonCell`, or `nav_lon`),
            with longitudes in [-180, 180) or [0, 360). The areas of its
            cells may be given by a coordinate named `cell_area`, `area`, or
            `areaCell` over the dimensions of its grid: in square meters (or
            square kilometers, if its `units` say so), or, if it or the field
            has an attribute `sphere_radius`, on a sphere of that radius,
            scaled to the Earth's (as the areas of an MPAS mesh, on the unit
            sphere if its global attribute `sphere_radius` is 1, which the
            field must copy, as `field.attrs["sphere_radius"] =
            mesh.attrs["sphere_radius"]`).
        name (str | None): The column of the sampled values, or `None` for the
            field's name (or `"value"`).
        method (str): `"nearest"`, `"linear"` (of a regular grid),
            `"footprint"`, `"area"`, or `"radiometer"`.
        time_column (str | None): The column of the times of the samples,
            or `None` (default) for the first of `epoch`, `time`, or
            `closest_time`, or else the midpoint of `start` and `end`.
        dimensions (Mapping[str, str] | None): The names of the field's
            `time` dimension and of its latitudes (`lat`) and longitudes
            (`lon`): the dimensions of a regular grid, or the coordinates of
            another grid, if not the defaults; and of its vertical dimension
            (`level`), if it has others.
        footprint (str): The shape of footprints (`method="footprint"`):
            `"gaussian"` or `"uniform"`.
        time_method (str): The times of samples: `"nearest"` or `"linear"`
            (always linear for `method="linear"`).
        min_valid_fraction (float): The least share of a footprint's or
            region's weight on cells with values for it to have a value.
        level (float | None): The value of the field's vertical coordinate
            at which to sample it, if it has a vertical dimension.
        weights (xarray.DataArray | None): The weights of the field's levels
            (over its vertical dimension, and optionally `observation`), by
            which to sum them, if it has a vertical dimension.
        field_of_view (float | None): The full angle (degrees) of a
            radiometer's view about nadir (`method="radiometer"`), or `None`
            for the whole of the Earth that it sees.

    Returns:
        geopandas.GeoDataFrame: the observations, with the sampled values
            (and, of footprints, regions, and radiometers, the share of their
            weight on cells with values)
    """
    if method not in _METHODS:
        raise ValueError(f"method must be one of {list(_METHODS)}, not {method!r}")
    if footprint not in _FOOTPRINTS:
        raise ValueError(
            f"footprint must be one of {list(_FOOTPRINTS)}, not {footprint!r}"
        )
    if time_method not in ("nearest", "linear"):
        raise ValueError(
            f"time_method must be 'nearest' or 'linear', not {time_method!r}"
        )
    if field_of_view is not None and method != "radiometer":
        raise ValueError("a field_of_view needs method 'radiometer'")
    if field_of_view is not None and not 0 < field_of_view <= 180:
        raise ValueError(f"field_of_view must be in (0, 180], not {field_of_view}")
    name = name or field.name or "value"
    result = observations.copy()
    weighted = method in ("footprint", "area", "radiometer")
    if len(observations) == 0:
        result[name] = pd.Series(dtype=float)
        if weighted:
            result[f"{name}_valid_fraction"] = pd.Series(dtype=float)
        return result
    dimensions = dict(dimensions or {})
    time_dim = get_dimension(field, ["time"], dimensions.get("time"))
    field = fix_coordinates(field, dimensions, time_dim)
    vertical = _get_vertical(
        field, get_grid(field, dimensions, time_dim), time_dim, dimensions
    )
    if vertical is None and (level is not None or weights is not None):
        raise ValueError("a level or weights need a field with a vertical dimension")
    times = get_observation_times(observations, time_column)
    if vertical is not None:
        # (levels are read only for the times of the observations)
        field = select_period(field, time_dim, times)
    if vertical is not None and level is not None:
        if weights is not None:
            raise ValueError("give a level or weights, not both")
        field, vertical = _select_level(field, vertical, level), None
    if vertical is not None and weights is None:
        raise ValueError(
            f"the field has a vertical dimension {vertical!r}: give a level or "
            + "weights to sample it (or see sample_profiles)"
        )
    level_weights = (
        None
        if vertical is None
        else _get_weights(weights, field, vertical, len(observations))
    )
    if level_weights is not None and level_weights.ndim == 1:
        # weights of the levels alone: the weighted column, sampled by any method
        field = _weigh_field(field, vertical, level_weights, time_dim)
        level_weights, vertical = None, None
    if level_weights is not None and method == "radiometer":
        raise ValueError(
            "weights that vary by observation need a method other than 'radiometer'"
        )
    if method == "radiometer":
        result[name], result[f"{name}_valid_fraction"] = sample_radiometer(
            observations,
            field,
            times,
            time_method,
            min_valid_fraction,
            dimensions,
            field_of_view,
        )
        return result
    observations = to_geographic(observations)
    if weighted:
        values, share = _sample_weighted(
            observations,
            field,
            times,
            method,
            footprint,
            time_method,
            min_valid_fraction,
            dimensions,
        )
        if level_weights is not None:
            values, share = _weigh_levels(values, level_weights), share.max(axis=1)
        result[name], result[f"{name}_valid_fraction"] = values, share
        return result
    longitude, latitude = get_points(observations.geometry)
    values = sample_values(
        field, times, longitude, latitude, method, dimensions, time_method
    )
    if level_weights is not None:
        values = _weigh_levels(values, level_weights)
    result[name] = values
    return result


def _find_variables(
    dataset: Any,
    variables: str | Sequence[str] | None,
    dimensions: Mapping[str, str],
    time_dim: str,
) -> dict[str, tuple[Any, FieldGrid]]:
    """
    Finds the variables of a dataset to sample (see `sample_dataset`), and
    their grids: those given, or else those of numbers on a grid.
    """
    names = [variables] if isinstance(variables, str) else variables
    found = {}
    for name in list(dataset.data_vars) if names is None else names:
        if name not in dataset.data_vars:
            raise ValueError(
                f"the dataset has no variable {name!r}, only "
                f"{list(dataset.data_vars)}"
            )
        field = dataset[name]
        if field.dtype.kind not in "biuf":
            if names is None:
                continue
            raise ValueError(f"variable {name!r} is not of numbers: {field.dtype}")
        try:
            grid = get_grid(field, dimensions, time_dim)
        except ValueError as error:
            if names is None:
                continue
            raise ValueError(f"variable {name!r}: {error}") from error
        for dim in set(field.dims) - {time_dim, *grid.dims}:
            if "time" in str(dim).lower() or field[dim].dtype.kind == "M":
                raise ValueError(
                    f"variable {name!r} has a dimension {dim!r}, which looks like "
                    f"its time, besides {time_dim!r}: give dimensions="
                    f"{{'time': {dim!r}}}, or select one of its values"
                )
        if "sphere_radius" in dataset.attrs:
            # (of the areas of a mesh, which may be a global attribute)
            radius = dataset.attrs["sphere_radius"]
            field = field.assign_attrs({"sphere_radius": radius, **field.attrs})
        found[str(name)] = field, grid
    if not found:
        raise ValueError(
            "the dataset has no variables on a grid of latitudes and longitudes "
            f"to sample, of {list(dataset.data_vars)}"
        )
    return found


def _sample_linear(
    field: Any,
    times: pd.Series,
    places: tuple[np.ndarray, np.ndarray],
    dimensions: Mapping[str, str],
    time_dim: str,
) -> np.ndarray:
    """
    Samples a field with any other dimensions by linear interpolation in time
    (if it has it) and space (see `sample_values`).
    """
    if time_dim not in field.dims:
        # the same before and after all times
        period = pd.to_datetime([times.min(), times.max()], utc=True)
        period = period.tz_localize(None) + pd.to_timedelta([-1, 1], unit="D")
        period = period.to_numpy().astype("datetime64[ns]")
        field = field.expand_dims({time_dim: period})
    return sample_values(field, times, *places, "linear", dimensions)


def sample_dataset(  # pylint: disable=too-many-locals
    observations: gpd.GeoDataFrame,
    dataset: Any,
    variables: str | Sequence[str] | None = None,
    method: str = "footprint",
    time_column: str | None = None,
    dimensions: Mapping[str, str] | None = None,
    footprint: str = "gaussian",
    time_method: str = "nearest",
    min_valid_fraction: float = 0.5,
) -> Any:
    """
    Samples the variables of a dataset (such as the temperature, humidity, and
    clouds of a nature run) at the time and place of each observation, at every
    level of each: such as the profiles averaged over the footprint of each
    sounding that a forward model of its radiances needs. Requires xarray.

    Each variable is sampled as `sample_field` samples a field, over the
    footprint of each sample (the default), inside each region, at the
    nearest cell, or by linear interpolation. Its dimensions besides time and
    those of its grid (such as levels, which may differ among variables, or
    the members of an ensemble) are kept, whatever their number. A variable
    without a time (such as the elevation of the surface) is that of any
    time.

    The weights of the cells of each footprint or region are computed once for
    all variables on a grid, and the levels of one time step (or two, for
    `time_method="linear"`) are read at once, a few levels at a time if
    they are large. A dataset of files larger than memory may therefore be
    given as opened (`xarray.open_dataset` or `xarray.open_mfdataset`),
    without loading it, for any method but `"linear"`.

    The mean over a footprint is of each variable alone, over the cells with
    values at each level (such as of pressure levels above the ground), of
    which `{name}_valid_fraction` gives the share. Means of products (such as
    the flux of moisture) need a variable of the product. To sum the levels
    by weights, multiply the result by them::

        profiles = sample_dataset(soundings, nature_run, ["T", "QV"])
        column = (profiles["QV"] * layer_mass).sum("lev", min_count=1)

    Args:
        observations (geopandas.GeoDataFrame): The observations, with the time
            (`time_column`) of each (and, for footprints, the sizes and
            azimuth of each sample, see `compute_sample_sizes`). The heights
            of their points are not used (see `sample_profiles`).
        dataset (xarray.Dataset): The variables, with the time, latitudes, and
            longitudes of their grids as the fields of `sample_field`. They
            may be on several grids of different dimensions.
        variables (str | Sequence[str] | None): The names of the variables to
            sample, or `None` for all those of numbers on a grid.
        method (str): `"footprint"`, `"area"`, `"nearest"`, or `"linear"` (of
            regular grids, in time and space), see `sample_field`.
        time_column (str | None): The column of the times of the samples,
            or `None` (default) for the first of `epoch`, `time`, or
            `closest_time`, or else the midpoint of `start` and `end`.
        dimensions (Mapping[str, str] | None): The names of the dataset's
            `time` dimension, latitudes (`lat`), and longitudes (`lon`), if
            not the defaults (see `sample_field`).
        footprint (str): The shape of footprints (`method="footprint"`):
            `"gaussian"` or `"uniform"`.
        time_method (str): The times of samples: `"nearest"` or `"linear"`
            (always linear for `method="linear"`).
        min_valid_fraction (float): The least share of a footprint's or
            region's weight on cells with values, at each level, for it to
            have a value there.

    Returns:
        xarray.Dataset: the variables, with their attributes, over the
            dimension `observation` (the index of the observations, in
            order) and their other dimensions, with the `time` (UTC),
            `latitude`, and `longitude` of each observation as coordinates,
            and, of footprints and regions, the share of the weight of each
            on cells with values (`{name}_valid_fraction`)

    Raises:
        ValueError: If an option is not known, the dataset has no variables to
            sample or not one of those given, or one given is not of numbers
            or has no grid or another dimension of times, or if observations
            have no sizes of their footprints.
    """
    # pylint: disable=import-outside-toplevel
    import xarray as xr

    if method not in ("footprint", "area", "nearest", "linear"):
        raise ValueError(
            "method must be 'footprint', 'area', 'nearest', or 'linear', not "
            f"{method!r}"
        )
    if footprint not in _FOOTPRINTS:
        raise ValueError(
            f"footprint must be one of {list(_FOOTPRINTS)}, not {footprint!r}"
        )
    if time_method not in ("nearest", "linear"):
        raise ValueError(
            f"time_method must be 'nearest' or 'linear', not {time_method!r}"
        )
    if isinstance(dataset, xr.DataArray):
        dataset = dataset.to_dataset(name=dataset.name or "value")
    dimensions = dict(dimensions or {})
    time_dim = dimensions.setdefault("time", "time")
    dataset = fix_coordinates(dataset, dimensions, time_dim)
    found = _find_variables(dataset, variables, dimensions, time_dim)
    times = pd.to_datetime(get_observation_times(observations, time_column), utc=True)
    observations = to_geographic(observations)
    places = get_points(observations.geometry)
    weighted = method in ("footprint", "area")
    # the variables of each grid, whose weights are the same
    grids: dict[tuple, list[str]] = {}
    for name, (_, grid) in found.items():
        grids.setdefault(grid.dims, []).append(name)
    values: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    steps = _get_steps(dataset, time_dim, times, time_method)
    for names in grids.values():
        if len(observations) == 0 or method == "linear":
            for name in names:
                field, grid = found[name]
                slices = FieldSlices(field, grid, time_dim)
                sampled = np.zeros((0, *slices.shape))
                if len(observations):
                    sampled = _sample_linear(field, times, places, dimensions, time_dim)
                values[name] = sampled, np.zeros((0, *slices.shape))
            continue
        field, grid = found[names[0]]
        weights = SampleWeights(
            observations,
            grid,
            (
                grid.cell_areas(field)
                if weighted
                else np.broadcast_to(1.0, int(np.prod(grid.shape)))
            ),
            method,
            footprint,
            (
                None
                if weighted
                else get_nearest_cells(field, *places, dimensions, time_dim)
            ),
        )
        means = compute_weighted_means(
            weights,
            [FieldSlices(found[name][0], grid, time_dim) for name in names],
            steps,
            min_valid_fraction if weighted else 0.0,
        )
        values.update(zip(names, means))
    result = xr.Dataset(
        coords={
            "observation": _get_labels(observations.index),
            "time": (
                "observation",
                times.dt.tz_localize(None).to_numpy().astype("datetime64[ns]"),
            ),
            "latitude": ("observation", places[1], {"units": "degrees_north"}),
            "longitude": ("observation", places[0], {"units": "degrees_east"}),
        },
        attrs=dataset.attrs,
    )
    for name, (field, grid) in found.items():
        dims = FieldSlices(field, grid, time_dim).dims
        coords = {
            key: coordinate.variable
            for key, coordinate in field.coords.items()
            if coordinate.dims and set(coordinate.dims) <= set(dims)
        }
        result = result.assign_coords(coords)
        means, shares = values[name]
        result[name] = (("observation", *dims), means, dataset[name].attrs)
        if weighted:
            result[f"{name}_valid_fraction"] = (("observation", *dims), shares)
    return result


def _get_steps(
    dataset: Any, time_dim: str, times: pd.Series, time_method: str
) -> TimeSteps:
    """
    Gets the time steps of a dataset at which to sample times, or the first for
    all if it has no time.
    """
    if time_dim not in dataset.dims:
        none = np.zeros(len(times), dtype=int)
        return TimeSteps(none, none, none.astype(float), none.astype(bool))
    return TimeSteps(
        *get_time_steps(
            dataset, time_dim, field_times(dataset, time_dim, times), time_method
        )
    )


def _get_labels(index: pd.Index) -> np.ndarray:
    """Gets the labels of an index, or positions of one of several levels."""
    return np.arange(len(index)) if index.nlevels > 1 else index.to_numpy()


def _interpolate_heights(
    heights: np.ndarray, values: np.ndarray, target: np.ndarray
) -> np.ndarray:
    """
    Interpolates values linearly in height at target heights, for each row of
    heights and values (with shape (rows, levels), in any order of height,
    as of levels from the top down), with `NaN` beyond each row's heights.
    """
    heights = np.where(np.isfinite(values), heights, np.nan)
    order = np.argsort(np.where(np.isfinite(heights), heights, np.inf), axis=1)
    heights = np.take_along_axis(heights, order, axis=1)
    values = np.take_along_axis(values, order, axis=1)
    count = np.sum(np.isfinite(heights), axis=1)
    target = target[:, None]
    above = np.sum(heights < target, axis=1)
    # a target at the lowest height is between it and the next
    above = np.where((above == 0) & (heights[:, 0] == target[:, 0]), 1, above)
    valid = (above > 0) & (above < np.maximum(count, 1)) | (
        (count == 1) & (heights[:, 0] == target[:, 0])
    )
    upper = np.clip(above, 1, heights.shape[1] - 1) if heights.shape[1] > 1 else 0
    lower = np.maximum(upper - 1, 0) if heights.shape[1] > 1 else 0
    rows = np.arange(len(heights))
    h_low, h_high = heights[rows, lower], heights[rows, upper]
    v_low, v_high = values[rows, lower], values[rows, upper]
    with np.errstate(invalid="ignore", divide="ignore"):
        share = np.where(h_high > h_low, (target[:, 0] - h_low) / (h_high - h_low), 0)
    # (at the height of a level, whatever the next level's value, if any)
    result = np.where(share == 0, v_low, v_low + share * (v_high - v_low))
    return np.where(valid, result, np.nan)


def sample_profiles(
    observations: gpd.GeoDataFrame,
    field: Any,
    name: str | None = None,
    heights: Any = None,
    method: str = "nearest",
    time_column: str | None = None,
    dimensions: Mapping[str, str] | None = None,
    at: Literal["heights", "levels"] | None = None,
) -> gpd.GeoDataFrame:
    """
    Samples the levels of a field with a vertical dimension (such as a
    nature run on pressure or model levels) at the time and place of each
    observation (see `sample_field`, by the nearest value or by linear
    interpolation in time and space), in long format: a row for each level
    of each observation, with its `observation` (the index of the
    observation, whose other columns it repeats), and its `level` (the value
    of the field's vertical coordinate) or `height`, and the sampled value.

    The points of an observation at heights (the vertices of a point or
    multipoint with z-coordinates, as the tangent points of a limb scan, see
    `collect_limb_observations`, or the positions of an aircraft) are each
    sampled at their height (meters above the WGS 84 ellipsoid), interpolated
    linearly in height between the levels around it (`NaN` beyond them),
    each a row with its `height` (and no `level`). The heights of the levels
    are those of `heights` (such as the geopotential height of each level,
    sampled as the field, which may vary in time and space), or else the
    field's vertical coordinate, in meters unless their `units` say
    kilometers (those of other units, such as pressures, are not heights, and
    raise an error). Nature runs usually give heights
    above the geoid (mean sea level) rather than the ellipsoid: they differ
    by up to about 100 meters (see `tatc.utils.compute_geoid_height`).

    Other observations (points without heights, and regions, at their
    representative points) are sampled at every level, each a row with its
    `level` (and its `height`, from `heights`, if given, or `NaN`, with a
    warning, if their units are not of length), as the profile of a
    sounding below a satellite. The geometry of each row is the point at
    which it is sampled.

    The points that satellites observe on the ground (as of
    `collect_observations` or `collect_ground_pixels`) also have heights, of
    zero. If every point is at the surface (within a meter of the ellipsoid),
    the observations are therefore sampled at every level. Those of targets
    with elevations are taken as points at heights, with a warning, unless
    `at` says which they are: `"levels"` to sample a profile of every
    observation, or `"heights"` to sample every point that has a height at it.

    Args:
        observations (geopandas.GeoDataFrame): The observations, with the time
            (`time_column`) of each.
        field (xarray.DataArray): The field, with a dimension of time, the
            latitudes and longitudes of its grid (see `sample_field`), and a
            vertical dimension.
        name (str | None): The column of the sampled values, or `None` for the
            field's name (or `"value"`).
        heights (xarray.DataArray | None): The heights (meters) of the field's
            levels, over its vertical dimension (and optionally its time and
            grid), or `None` for the field's vertical coordinate.
        method (str): `"nearest"` or `"linear"` (of a regular grid), in time
            and space.
        time_column (str | None): The column of the times of the samples,
            or `None` (default) for the first of `epoch`, `time`, or
            `closest_time`, or else the midpoint of `start` and `end`.
        dimensions (Mapping[str, str] | None): The names of the field's
            dimensions (see `sample_field`), including its vertical dimension
            (`level`), if not the defaults.
        at (Literal["heights", "levels"] | None): Whether to sample points
            with heights at their `"heights"` or at every one of the
            `"levels"`, or `None` for the levels if all are at the surface,
            and otherwise their heights.

    Returns:
        geopandas.GeoDataFrame: a row for each level (or height) of each
            observation

    Raises:
        ValueError: If the field has no vertical dimension, or points are
            sampled at heights and the units of the heights of its levels
            are not of length.
    """
    if method not in ("nearest", "linear"):
        raise ValueError(
            f"method must be 'nearest' or 'linear', not {method!r} (see "
            "sample_dataset for profiles over footprints and regions)"
        )
    if at not in (None, "heights", "levels"):
        raise ValueError(f"at must be 'heights', 'levels', or None, not {at!r}")
    name = name or field.name or "value"
    dimensions = dict(dimensions or {})
    time_dim = get_dimension(field, ["time"], dimensions.get("time"))
    vertical = _get_vertical(
        field, get_grid(field, dimensions, time_dim), time_dim, dimensions
    )
    if vertical is None:
        raise ValueError("profiles need a field with a vertical dimension")
    levels = field[vertical].to_numpy()
    times = get_observation_times(observations, time_column).reset_index(drop=True)
    observations = to_geographic(observations)
    geometry = observations.geometry.to_numpy()
    # the vertices of points and multipoints, at heights or not
    pointed = np.isin(
        shapely.get_type_id(geometry),
        [shapely.GeometryType.POINT, shapely.GeometryType.MULTIPOINT],
    )
    coordinates, owner = shapely.get_coordinates(
        np.where(pointed, geometry, None), include_z=True, return_index=True
    )
    at_height = _find_heights(coordinates, observations, at)
    vertex_owner = owner[at_height]
    vertices = coordinates[at_height]
    # the other observations: at their representative points
    elevated = np.zeros(len(observations), dtype=bool)
    elevated[vertex_owner] = True
    flat = np.flatnonzero(~elevated)
    flat_longitude, flat_latitude = get_points(observations.geometry.iloc[flat])
    frames, owners = [], []
    columns = observations.drop(columns=observations.geometry.name)
    if len(vertices):
        values = sample_values(
            field,
            times.iloc[vertex_owner],
            vertices[:, 0],
            vertices[:, 1],
            method,
            dimensions,
        )
        level_heights = _sample_heights(
            heights,
            field,
            vertical,
            times.iloc[vertex_owner],
            vertices,
            method,
            dimensions,
        )
        frame = columns.iloc[vertex_owner].reset_index(names="observation")
        frame["level"] = np.nan
        frame["height"] = vertices[:, 2]
        frame[name] = _interpolate_heights(level_heights, values, vertices[:, 2])
        frame["geometry"] = shapely.points(vertices)
        frames.append(frame)
        owners.append(vertex_owner)
    if len(flat):
        values = sample_values(
            field,
            times.iloc[flat],
            flat_longitude,
            flat_latitude,
            method,
            dimensions,
        )
        frame = columns.iloc[np.repeat(flat, len(levels))].reset_index(
            names="observation"
        )
        frame["level"] = np.tile(levels, len(flat))
        if heights is None:
            frame["height"] = np.nan
        elif _get_meters(heights) is None:
            warn(
                f"{_describe_units(heights)} does not give the heights of the "
                "field's levels in meters: the heights of the profiles are NaN"
            )
            frame["height"] = np.nan
        else:
            positions = np.column_stack(
                [flat_longitude, flat_latitude, np.zeros(len(flat))]
            )
            frame["height"] = _sample_heights(
                heights,
                field,
                vertical,
                times.iloc[flat],
                positions,
                method,
                dimensions,
            ).ravel()
        frame[name] = np.reshape(values, -1)
        frame["geometry"] = np.repeat(
            shapely.points(flat_longitude, flat_latitude), len(levels)
        )
        frames.append(frame)
        owners.append(np.repeat(flat, len(levels)))
    if not frames:
        frame = columns.iloc[:0].reset_index(names="observation")
        for column in ("level", "height", name):
            frame[column] = pd.Series(dtype=float)
        frame["geometry"] = pd.Series(dtype=object)
        frames.append(frame)
        owners.append(np.array([], dtype=int))
    result = pd.concat(frames, ignore_index=True)
    # in the order of the observations (by position: their labels may repeat)
    order = np.argsort(np.concatenate(owners), kind="stable")
    return gpd.GeoDataFrame(
        result.iloc[order].reset_index(drop=True),
        geometry="geometry",
        crs=observations.crs,
    )


_SURFACE_HEIGHT = 1.0
"""The greatest height (meters) of a point at the surface (see
`sample_profiles`)."""


def _find_heights(
    coordinates: np.ndarray, observations: gpd.GeoDataFrame, at: str | None
) -> np.ndarray:
    """
    Finds which points (longitudes, latitudes, and heights) of observations
    to sample at their heights, rather than at every level (see
    `sample_profiles`).
    """
    at_height = np.isfinite(coordinates[:, 2])
    if at == "levels":
        return np.zeros(len(coordinates), dtype=bool)
    if at is None and np.any(at_height):
        if np.all(np.abs(coordinates[at_height, 2]) < _SURFACE_HEIGHT):
            return np.zeros(len(coordinates), dtype=bool)
        if "target_hash" in observations.columns:
            warn(
                "observations of targets with elevations are sampled at their "
                "heights only: give at='levels' to sample a profile of each, or "
                "at='heights' to confirm"
            )
    return at_height


_METERS = {
    **dict.fromkeys(("m", "meter", "meters", "metre", "metres", "gpm"), 1.0),
    **dict.fromkeys(("geopotential meter", "geopotential metre"), 1.0),
    **dict.fromkeys(("geopotential meters", "geopotential metres"), 1.0),
    **dict.fromkeys(("km", "kilometer", "kilometers"), 1e3),
    **dict.fromkeys(("kilometre", "kilometres"), 1e3),
}
"""The units of heights, and their lengths (meters)."""


def _get_meters(heights: Any) -> float | None:
    """
    Gets the length (meters) of the units of heights (of a field's levels),
    by their attribute `units` (meters without it), or `None` if they are not
    of length (or have the standard name of a pressure).
    """
    units = str(heights.attrs.get("units", "")).strip().lower()
    if "pressure" in str(heights.attrs.get("standard_name", "")):
        return None
    return _METERS.get(units) if units else 1.0


def _describe_units(heights: Any) -> str:
    """
    Describes heights (of a field's levels) by their name and units.
    """
    units = str(heights.attrs.get("units", "")).strip()
    return f"{heights.name or 'heights'!r} (units {units!r})"


def _sample_heights(
    heights: Any,
    field: Any,
    vertical: str,
    times: pd.Series,
    positions: np.ndarray,
    method: str,
    dimensions: Mapping[str, str],
) -> np.ndarray:
    """
    Gets the heights of a field's levels at times and positions (see
    `sample_profiles`): those of `heights`, over the vertical dimension alone
    or sampled as the field, or else the field's vertical coordinate. Raises
    a `ValueError` if their units are not of length.
    """
    count = len(positions)
    if heights is None:
        heights = field[vertical]
    meters = _get_meters(heights)
    if meters is None:
        raise ValueError(
            f"{_describe_units(heights)} does not give the heights of the "
            "field's levels in meters, at which to sample points with heights: "
            "give them as `heights` (such as the geopotential height), or "
            "at='levels' to sample every level"
        )
    if set(heights.dims) == {vertical}:
        values = heights.sel({vertical: field[vertical].to_numpy()}).to_numpy()
        values = values.astype(float) * meters
        return np.broadcast_to(values, (count, len(values))).copy()
    sampled = sample_values(
        heights, times, positions[:, 0], positions[:, 1], method, dimensions
    )
    return np.reshape(sampled, (count, -1)) * meters


_CLIMATOLOGY_TIME = "_climatology_time"
"""str: The column of the times of the slices of a climatology at which
`sample_climatology` samples it."""

_CLIMATOLOGY_ORIGIN = pd.Timestamp("2000-01-01")
"""pandas.Timestamp: The time of the first slice of a climatology, whose
slices are a day apart, as `sample_climatology` samples them."""


def sample_climatology(
    observations: gpd.GeoDataFrame,
    climatology: Any,
    name: str | None = None,
    method: str = "nearest",
    time_column: str | None = None,
    dimensions: Mapping[str, str] | None = None,
    footprint: str = "gaussian",
    min_valid_fraction: float = 0.5,
    local_time_method: str = "linear",
    variable: str = "mean",
) -> gpd.GeoDataFrame:
    """
    Samples a climatology (such as the mean cloud fraction of each month,
    whose value at a point is the chance that its sky is cloudy, see
    `tatc.preprocess.build_climatology`) at the time of year and place of
    each observation: at the month of its time (universal), and, if the
    climatology has local solar times of day, at the local solar time of its
    place (the universal time plus its longitude, 15 degrees per hour),
    interpolated linearly between the times of the climatology around the
    day (`local_time_method="linear"`) or at the nearest
    (`"nearest"`). Its places are sampled as `sample_field` samples a field
    at a time: by the nearest value, by linear interpolation, over the
    footprint of each sample, or inside each region.

    The chance that an observation is clear of clouds (as for
    `compute_response_statistics` with a `probability_column`) is one less
    the sampled mean cloud fraction.

    Args:
        observations (geopandas.GeoDataFrame): The observations, with the time
            (`time_column`) of each sample (and, for footprints, the sizes and
            azimuth of each sample, see `compute_sample_sizes`).
        climatology (xarray.DataArray | xarray.Dataset): The climatology,
            with a dimension `month` (1 to 12), optionally `local_hour`
            (hours from 0 to 24, in order), and the latitudes and longitudes
            of its grid (see `sample_field`), or a dataset of climatologies
            (such as `build_climatology` gives) of which to sample one
            (`variable`).
        name (str | None): The column of the sampled values, or `None` for the
            climatology's name (or `"value"`).
        method (str): `"nearest"`, `"linear"` (of a regular grid),
            `"footprint"`, or `"area"` (see `sample_field`).
        time_column (str | None): The column of the times of the samples,
            or `None` (default) for the first of `epoch`, `time`, or
            `closest_time`, or else the midpoint of `start` and `end`.
        dimensions (Mapping[str, str] | None): The names of the
            climatology's `month` and `local_hour` dimensions and of its
            latitudes (`lat`) and longitudes (`lon`), if not the defaults.
        footprint (str): The shape of footprints (`method="footprint"`):
            `"gaussian"` or `"uniform"`.
        min_valid_fraction (float): The least share of a footprint's or
            region's weight on cells with values for it to have a value.
        local_time_method (str): The local solar times of day, if the
            climatology has them: `"linear"` or `"nearest"`.
        variable (str): The climatology to sample of a dataset: `"mean"`
            (default), `"count"`, or a fraction of values at most a
            threshold (such as `"at_most_0.1"`).

    Returns:
        geopandas.GeoDataFrame: the observations, with the sampled values
            (and, of footprints and regions, the share of their weight on
            cells with values)

    Raises:
        ValueError: If the climatology has no dimension of months, or its
            months are not 1 to 12, or its local solar times are not in
            order from 0 to 24 hours, or a dataset has no such `variable`.
    """
    # pylint: disable=too-many-locals
    if local_time_method not in ("nearest", "linear"):
        raise ValueError(
            "local_time_method must be 'nearest' or 'linear', not "
            + f"{local_time_method!r}"
        )
    # pylint: disable-next=import-outside-toplevel
    import xarray as xr

    if isinstance(climatology, xr.Dataset):
        if variable not in climatology.data_vars:
            raise ValueError(
                f"the climatology has no variable {variable!r}, only "
                + f"{list(climatology.data_vars)}"
            )
        climatology = climatology[variable]
    dimensions = dict(dimensions or {})
    month_dim = dimensions.pop("month", "month")
    hour_dim = dimensions.pop("local_hour", "local_hour")
    if month_dim not in climatology.dims:
        raise ValueError(f"the climatology has no dimension of months {month_dim!r}")
    months = np.asarray(climatology[month_dim].values)
    if sorted(months.tolist()) != list(range(1, 13)):
        raise ValueError(f"the months must be 1 to 12, not {months.tolist()}")
    name = name or climatology.name or "value"
    has_hours = hour_dim in climatology.dims
    if has_hours:
        centers = np.asarray(climatology[hour_dim].values, dtype=float)
        if np.any(np.diff(centers) <= 0) or centers[0] < 0 or centers[-1] >= 24:
            raise ValueError(
                "the local solar times must be in order from 0 to 24 hours, not "
                + f"{centers.tolist()}"
            )
        field = climatology.stack(_slot=(month_dim, hour_dim))
        slots = len(months) * len(centers)
    else:
        centers = np.empty(0)
        field = climatology.rename({month_dim: "_slot"})
        slots = len(months)
    field = (
        field.drop_vars(
            [v for v in (month_dim, hour_dim, "_slot") if v in field.coords]
        )
        .rename({"_slot": "time"})
        .assign_coords(
            time=_CLIMATOLOGY_ORIGIN + pd.to_timedelta(np.arange(slots), "D")
        )
        .transpose("time", ...)
    )
    field.name = name
    times = get_observation_times(observations, time_column)
    month_index = pd.Index(months).get_indexer(
        pd.to_datetime(times, utc=True).dt.month.to_numpy()
    )
    sample_dimensions = {**dimensions, "time": "time"}

    def at(slot: np.ndarray) -> gpd.GeoDataFrame:
        synthetic = _CLIMATOLOGY_ORIGIN + pd.to_timedelta(slot, "D")
        return sample_field(
            observations.assign(**{_CLIMATOLOGY_TIME: synthetic}),
            field,
            name,
            method=method,
            time_column=_CLIMATOLOGY_TIME,
            dimensions=sample_dimensions,
            footprint=footprint,
            min_valid_fraction=min_valid_fraction,
        ).drop(columns=_CLIMATOLOGY_TIME)

    if len(observations) == 0 or not has_hours:
        return at(month_index)
    count = len(centers)
    longitude, _ = get_points(to_geographic(observations.geometry))
    hours = get_local_solar_hours(times, longitude)
    # the time of the climatology at or before each hour, around the day
    before = (np.searchsorted(centers, hours, side="right") - 1) % count
    after = (before + 1) % count
    span = (centers[after] - centers[before]) % 24
    span = np.where(span == 0, 24.0, span)
    weight = ((hours - centers[before]) % 24) / span
    if local_time_method == "nearest":
        nearest = np.where(weight <= 0.5, before, after)
        return at(month_index * count + nearest)
    first, second = at(month_index * count + before), at(month_index * count + after)
    result = first
    columns = [name] + (
        [f"{name}_valid_fraction"] if f"{name}_valid_fraction" in first else []
    )
    for column in columns:
        low, high = first[column].to_numpy(), second[column].to_numpy()
        result[column] = np.where(
            weight == 0,
            low,
            np.where(weight == 1, high, (1 - weight) * low + weight * high),
        )
    return result
