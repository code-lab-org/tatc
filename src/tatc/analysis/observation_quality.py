"""
Methods to assess the quality of observations: the resolution of their
samples, and the noise of their measurements relative to that of an
instrument's nominal performance (see `tatc.schemas.InstrumentPerformance`),
from which to simulate observation errors in an observing system simulation
experiment (OSSE); and the chance that observations succeed (such as that
their places are clear of clouds), from which to simulate which do, with the
persistence of the weather estimated from a series of a field.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Mapping
from datetime import timedelta

import geopandas as gpd
import numpy as np
import pandas as pd

from ..schemas import AllInstruments, AllPlatforms
from .._core.results import get_observation_times
from .._core.time import get_seconds
from ._frames import get_instruments, get_platform_lookup, get_platforms
from ._inputs import get_chances
from .sample_sizes import _get_sized_instrument, _name_receivers, compute_sample_sizes

_QUALITY_COLUMNS = [
    "resolution_along",
    "resolution_cross",
    "ground_sample_distance",
    "noise_scale",
    "signal_to_noise_ratio",
]
"""The columns of the quality of observations (besides their sample sizes)."""


def compute_observation_quality(
    observations: gpd.GeoDataFrame,
    platforms: AllPlatforms | list[AllPlatforms],
    instrument: AllInstruments | Mapping[str, AllInstruments] | None = None,
) -> gpd.GeoDataFrame:
    """
    Computes the quality of observations: the sizes of their samples (see
    `compute_sample_sizes`: the extent and spacing of each pixel or beam
    along and across track, its azimuth, the slant range, and the scan
    angle), the resolution they bound, and the scaling of the observing
    instrument's nominal performance (see `tatc.schemas.InstrumentPerformance`)
    to the slant range of each observation.

    The resolution along and across track (`resolution_along` and
    `resolution_cross`, meters) is the larger of the size of a sample and the
    spacing between samples, the finest detail an observation can resolve;
    where the samples of an instrument are not modeled (`NaN` sizes, as of an
    instrument without pixels), it is the nominal ground sample distance.

    The performance of the instrument (if given) is scaled by its power laws
    to the slant range (`platform_range`) of each observation, which equals
    the altitude at nadir and grows off nadir (as the range of a lidar's or
    radar's echo does):

    - `ground_sample_distance` (meters): the nominal ground sample distance at
      the slant range (as at nadir at that altitude, without the lengthening
      of an oblique view, which the sample sizes include);
    - `noise_scale`: the factor by which noise relative to the signal grows
      from the reference altitude (`(platform_range / reference_altitude) **
      signal_to_noise_exponent`, 1 for a passive instrument), with which to
      scale an observation error stated at the reference altitude (see
      `simulate_observation_errors`);
    - `signal_to_noise_ratio`: the nominal signal-to-noise ratio divided by
      the noise scale.

    Each is `NaN` for observations without the performance it needs: of
    instruments without performance (or without a ground sample distance or
    signal-to-noise ratio), of radar stations (which have no instruments),
    and of observations without an `instrument` column (such as those of
    `collect_limb_observations`), unless `instrument` gives one. The
    observations of a limb sounder (see `collect_limb_soundings`) have its
    performance at the slant range to the representative tangent point.

    Args:
        observations (geopandas.GeoDataFrame): The observations, with the
                platform and `instrument` that observe each (see
                `compute_sample_sizes`).
        platforms (AllPlatforms | list[AllPlatforms]): The observing
                platforms, including those named by the observations.
        instrument (AllInstruments | Mapping[str, AllInstruments] | None):
                The instrument whose samples and performance to assess in
                place of the observing instrument, or one for each observing
                instrument's name, or `None` for the observing instruments.

    Returns:
        geopandas.GeoDataFrame: The observations, with the columns:

        - `platform_range`: the slant range to the target (meters)
        - `scan_angle`: the angle of the view of the target (degrees)
        - `sample_along` and `sample_cross`: the size of a sample on the
          ground, along and across track (meters)
        - `spacing_along` and `spacing_cross`: the distance between the
          centers of samples (meters)
        - `sample_azimuth`: the direction of the along-track size (degrees
          clockwise from north)
        - `resolution_along` and `resolution_cross`: the finest detail
          resolved (meters)
        - `ground_sample_distance`, `noise_scale`, and
          `signal_to_noise_ratio`: the performance at the slant range (see
          above)
    """
    result = compute_sample_sizes(observations, platforms, instrument)
    for column in _QUALITY_COLUMNS:
        result[column] = np.nan
    if len(result) == 0:
        return result
    lookup = get_platform_lookup(platforms)
    distance = result["platform_range"].to_numpy(dtype=float)
    position = np.arange(len(result))
    columns = {column: result.columns.get_loc(column) for column in _QUALITY_COLUMNS}
    for (key, name), index in (
        pd.DataFrame(
            {
                "key": get_platforms(_name_receivers(observations)),
                "name": get_instruments(observations),
            }
        )
        .groupby(["key", "name"], sort=False, dropna=False)
        .indices.items()
    ):
        index = position[index]
        sized = _get_sized_instrument(lookup[key], name, instrument)
        performance = getattr(sized, "performance", None)
        if performance is None:
            continue
        reach = distance[index]
        result.iloc[index, columns["noise_scale"]] = np.atleast_1d(
            performance.get_noise_scale(reach)
        )
        if performance.ground_sample_distance is not None:
            result.iloc[index, columns["ground_sample_distance"]] = np.atleast_1d(
                performance.get_ground_sample_distance(reach)
            )
        if performance.signal_to_noise_ratio is not None:
            result.iloc[index, columns["signal_to_noise_ratio"]] = np.atleast_1d(
                performance.get_signal_to_noise_ratio(reach)
            )
    nominal = result["ground_sample_distance"].to_numpy(dtype=float)
    for axis in ("along", "cross"):
        resolution = np.fmax(
            result[f"sample_{axis}"].to_numpy(dtype=float),
            result[f"spacing_{axis}"].to_numpy(dtype=float),
        )
        result[f"resolution_{axis}"] = np.where(
            np.isnan(resolution), nominal, resolution
        )
    return result


def _get_values(
    frame: pd.DataFrame, value: float | str | None, default: float
) -> np.ndarray:
    """
    Gets a value for each row of a frame: a number for every row, the values
    of a column (by name), or a default (for `None`).
    """
    if value is None:
        return np.full(len(frame), default)
    if isinstance(value, str):
        if value not in frame.columns:
            raise ValueError(f"the observations have no column {value!r}")
        return frame[value].to_numpy(dtype=float)
    return np.full(len(frame), float(value))


def simulate_observation_errors(
    sampled: gpd.GeoDataFrame,
    name: str,
    standard_deviation: float | str,
    noise_scale: bool | str = True,
    bias: float | str | None = None,
    seed: int | np.random.Generator | None = None,
) -> gpd.GeoDataFrame:
    """
    Simulates the errors of observations of sampled values (such as a field
    of a nature run sampled at observations, see `sample_field`): random
    errors drawn from a normal distribution with a standard deviation (an
    instrument's error at its reference altitude, as a noise equivalent
    temperature difference, which the user gives), scaled by each
    observation's noise scale (see `compute_observation_quality`), plus an
    optional bias. Gives the standard deviation of each observation's error
    (`{name}_error_std`) and its observed value (`{name}_observed`: the
    sampled value plus the bias and the error), as the observations of an
    observing system simulation experiment (OSSE) and their error, which a
    data assimilation system takes. The errors are independent; errors
    correlated between observations (such as those of a scan) are not
    simulated.

    Args:
        sampled (geopandas.GeoDataFrame): The observations, with the sampled
            values (`name`).
        name (str): The column of the sampled values.
        standard_deviation (float | str): The standard deviation of the
            errors at the reference altitude of the instrument's performance,
            for every observation or by a column (as of errors that depend on
            the scene).
        noise_scale (bool | str): `True` (default) to scale the standard
            deviation by each observation's `noise_scale` (see
            `compute_observation_quality`; observations without one, `NaN`,
            are not scaled), `False` not to, or the name of a column of the
            scale.
        bias (float | str | None): The bias of the observations, for every
            observation or by a column, or `None` for none.
        seed (int | numpy.random.Generator | None): The seed of the random
            errors (or a generator of them), for reproducible errors.

    Returns:
        geopandas.GeoDataFrame: the observations, with the standard deviation
            of their errors and their observed values
    """
    if name not in sampled.columns:
        raise ValueError(f"the observations have no column {name!r}")
    if noise_scale is True:
        if "noise_scale" not in sampled.columns:
            raise ValueError(
                "the observations have no noise_scale: see "
                + "tatc.analysis.compute_observation_quality (or noise_scale=False)"
            )
        scale = np.nan_to_num(sampled["noise_scale"].to_numpy(dtype=float), nan=1.0)
    elif noise_scale is False:
        scale = np.ones(len(sampled))
    else:
        scale = _get_values(sampled, noise_scale, 1.0)
    error_std = _get_values(sampled, standard_deviation, 0.0) * scale
    if np.any(error_std < 0):
        raise ValueError("the standard deviation of errors must not be negative")
    generator = (
        seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
    )
    error = generator.standard_normal(len(sampled)) * error_std
    result = sampled.copy()
    result[f"{name}_error_std"] = error_std
    result[f"{name}_observed"] = (
        sampled[name].to_numpy(dtype=float) + _get_values(sampled, bias, 0.0) + error
    )
    return result


def simulate_clear_sky(
    observations: gpd.GeoDataFrame,
    probability_column: str,
    *,
    correlation_time: timedelta | None = None,
    realizations: int = 1,
    name: str = "clear",
    time_column: str | None = None,
    seed: int | np.random.Generator | None = None,
) -> gpd.GeoDataFrame:
    """
    Simulates whether each observation succeeds (`name`, such as whether its
    place is clear of clouds), given the chance that it does
    (`probability_column`, such as one less the mean cloud fraction of a
    climatology, see `sample_climatology`), with the persistence of the
    weather: the successes of a target's observations follow a stationary
    Gaussian process in time (a latent weather), whose correlation decays as
    `exp(-dt / correlation_time)` between observations `dt` apart, so that
    each succeeds where the latent weather is below the quantile of its
    chance. Each observation thus succeeds with its chance, and observations
    close in time (such as those of satellites minutes apart, or on days of
    the same spell of weather) tend to succeed or fail together, which
    lengthens the gaps between successes of a target beyond those of
    independent chances (as `compute_response_statistics` takes them).
    Without a correlation time, observations succeed independently. The
    targets' weather is independent of each other's, and an observation
    without a time succeeds independently of the others.

    Args:
        observations (geopandas.GeoDataFrame): The observations, with the
            `target_hash`, the time (`time_column`), and the chance of
            success (`probability_column`, from 0 to 1) of each.
        probability_column (str): The column of the chances of success.
        correlation_time (datetime.timedelta | None): The time over which the
            correlation of the latent weather decays by a factor of `e`, or
            `None` (default) for independent observations.
        realizations (int): The number of realizations of the weather: with
            more than one, the observations repeat for each, numbered by a
            column `realization` (from 0).
        name (str): The column of the successes.
        time_column (str | None): The column of the times of the
            observations, or `None` (default) for the first of `epoch`,
            `time`, or `closest_time`, or else the midpoint of `start` and
            `end`.
        seed (int | numpy.random.Generator | None): The seed of the random
            weather (or a generator of it), for reproducible successes.

    Returns:
        geopandas.GeoDataFrame: the observations (of each realization), with
            whether each succeeds

    Raises:
        ValueError: If the chances are not from 0 to 1, the correlation time
            is not positive, or the number of realizations is less than one.
    """
    # pylint: disable-next=import-outside-toplevel,no-name-in-module
    from scipy.special import ndtri

    if realizations < 1:
        raise ValueError(f"realizations must be at least 1, not {realizations}")
    if correlation_time is not None and correlation_time <= timedelta(0):
        raise ValueError("the correlation time must be positive")
    chances = get_chances(observations, probability_column)
    generator = (
        seed if isinstance(seed, np.random.Generator) else np.random.default_rng(seed)
    )
    count = len(observations)
    noise = generator.standard_normal((count, realizations))
    if correlation_time is None or count == 0:
        latent = noise
    else:
        times = get_observation_times(observations, time_column)
        seconds = get_seconds(times, times.min())
        codes = pd.factorize(observations["target_hash"].to_numpy())[0]
        order = np.lexsort((seconds, codes))
        # the correlation with the previous observation of the same target
        decay = np.zeros(count)
        same = codes[order][1:] == codes[order][:-1]
        steps = np.diff(seconds[order])
        # an observation without a time is uncorrelated with the one before
        # it, as is the first of each target (steps between targets, which
        # may be negative, are not used)
        linked = same & np.isfinite(steps)
        steps = np.where(linked, steps, 0.0)
        decay[1:] = np.where(
            linked, np.exp(-steps / correlation_time.total_seconds()), 0.0
        )
        innovation = np.sqrt(1 - decay**2)
        ordered = np.empty((count, realizations))
        ordered[0] = noise[order[0]]
        for i in range(1, count):
            ordered[i] = decay[i] * ordered[i - 1] + innovation[i] * noise[order[i]]
        latent = np.empty_like(ordered)
        latent[order] = ordered
    # each succeeds where its latent weather is below the quantile of its chance
    with np.errstate(divide="ignore"):
        thresholds = ndtri(chances)
    succeeded = latent < thresholds[:, None]
    if realizations == 1:
        return observations.assign(**{name: succeeded[:, 0]})
    return pd.concat(
        [
            observations.assign(**{name: succeeded[:, r], "realization": r})
            for r in range(realizations)
        ],
        ignore_index=True,
    )


def estimate_correlation_time(
    values: pd.Series, *, max_lag: int = 5, by_month: bool = True
) -> timedelta | None:
    """
    Estimates the correlation time of the persistence of the weather (see
    `simulate_clear_sky`) from a regular series of a field at a place, such
    as the cloud fraction of a reanalysis each day at the local time of a
    satellite's passes. The values become standard normal scores by their
    ranks (within each month, with `by_month`, so that the seasons do not
    count as persistence), and the autocorrelations of the scores at lags of
    1 to `max_lag` steps are fitted by `exp(-lag / correlation_time)` (least
    squares of their logarithms, through the origin), over the lags up to
    the first whose autocorrelation is not positive.

    Args:
        values (pandas.Series): The values, indexed by times equally spaced
            (missing values, `NaN`, are left out).
        max_lag (int): The most steps of the lags of the fit.
        by_month (bool): `True` (default) to rank the values within each
            month of the year, or `False` to rank them all together.

    Returns:
        datetime.timedelta | None: the correlation time, or `None` if the
            values one step apart are not positively correlated (for
            observations that succeed independently)

    Raises:
        ValueError: If the times are not equally spaced, or the series has
            too few values for the lags, or `max_lag` is less than one.
    """
    # pylint: disable-next=import-outside-toplevel,no-name-in-module
    from scipy.special import ndtri

    if max_lag < 1:
        raise ValueError(f"max_lag must be at least 1, not {max_lag}")
    if len(values) < max_lag + 2:
        raise ValueError(
            f"the series has {len(values)} values, too few for lags of {max_lag} steps"
        )
    index = pd.DatetimeIndex(values.index)
    steps = (index[1:] - index[:-1]).unique()
    if len(steps) != 1 or steps[0] <= pd.Timedelta(0):
        raise ValueError("the times of the series must be equally spaced and in order")
    series = pd.Series(np.asarray(values, dtype=float), index=index)
    groups = index.month if by_month else np.zeros(len(index), dtype=int)
    scores = series.groupby(groups).transform(
        lambda v: ndtri((v.rank(method="average") - 0.5) / v.count())
    )
    lags = np.arange(1, max_lag + 1)
    rho = np.array([scores.autocorr(int(lag)) for lag in lags])
    positive = np.cumprod(np.nan_to_num(rho, nan=0.0) > 0).astype(bool)
    if not positive[0]:
        return None
    lags, rho = lags[positive], rho[positive]
    correlation_steps = -np.sum(lags**2) / np.sum(lags * np.log(rho))
    return timedelta(seconds=float(correlation_steps * steps[0].total_seconds()))
