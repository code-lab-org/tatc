"""
Atmospheric utility functions: the pressure of the lower atmosphere (the U.S.
Standard Atmosphere, 1976) and the density of the thermosphere (NRLMSIS 2.1),
which drags low orbits.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import os
from datetime import datetime, timezone
from functools import cache
from typing import Literal, Union

import numpy as np
import numpy.typing as npt
import pandas as pd
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    PrivateAttr,
    field_validator,
    model_validator,
)

from .._core.time import check_aware, check_times, to_utc_timestamp
from ..constants import JULIAN_YEAR_S, STANDARD_GRAVITY, resources_dir
from ._arrays import broadcast_floats, to_float

# U.S. Standard Atmosphere (1976) layer definitions, valid from 0 to 86 km
# geopotential altitude: for each of the seven layers, the base altitude
# (m), base temperature (K), lapse rate (K/m), and base pressure (Pa).
_LAYER_BASE_ALTITUDE = (0.0, 11000.0, 20000.0, 32000.0, 47000.0, 51000.0, 71000.0)
_LAYER_BASE_TEMPERATURE = (288.15, 216.65, 216.65, 228.65, 270.65, 270.65, 214.65)
_LAYER_LAPSE_RATE = (-0.0065, 0.0, 0.001, 0.0028, 0.0, -0.0028, -0.002)
_LAYER_BASE_PRESSURE = (
    101325.0,
    22632.634393022883,
    5475.157308245898,
    868.0881576113082,
    110.91901929163447,
    66.9471149988061,
    3.957095749749069,
)

_MOLAR_MASS_AIR = 0.0289644  # kg/mol
_GAS_CONSTANT = 8.3144598  # J/(mol*K)
_MAX_ALTITUDE = 86000.0  # m, upper bound of the standard atmosphere model
_MIN_PRESSURE = 0.3023942287612965  # Pa, pressure at _MAX_ALTITUDE (layer 6 formula)


def _get_layer(
    reached: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Gets the layer of the standard atmosphere of each value, from whether it reaches the
    base of each layer above the first (the last axis): the altitude, temperature, lapse
    rate, and pressure at its base, and whether it is isothermal, in which the pressure
    decays exponentially (with a lapse rate of 1 in place of zero, by which the formula of
    the other layers divides).
    """
    layer = np.sum(reached, axis=-1)
    lapse_rate = np.array(_LAYER_LAPSE_RATE)[layer]
    isothermal = lapse_rate == 0.0
    return (
        np.array(_LAYER_BASE_ALTITUDE)[layer],
        np.array(_LAYER_BASE_TEMPERATURE)[layer],
        np.where(isothermal, 1.0, lapse_rate),
        np.array(_LAYER_BASE_PRESSURE)[layer],
        isothermal,
    )


@broadcast_floats
def altitude_to_pressure(altitude: float | np.ndarray) -> float | np.ndarray:
    """
    Fast computation of atmospheric pressure at a specified altitude, using
    the U.S. Standard Atmosphere (1976) model. Inputs outside the model's
    valid range (0 to 86 km) saturate to the pressure at the nearest bound.

    Args:
        altitude (float | numpy.ndarray): Altitude (meters) above mean sea level.

    Returns:
        float | numpy.ndarray: Atmospheric pressure (Pa). Divide by 100 to convert to
            the hPa (millibar) units common in atmospheric science.
    """
    h = np.clip(altitude, 0.0, _MAX_ALTITUDE)
    # select the highest layer whose base altitude is at or below h
    h_b, t_b, l_b, p_b, isothermal = _get_layer(
        h[..., None] >= np.array(_LAYER_BASE_ALTITUDE[1:])
    )
    return np.where(
        isothermal,
        p_b
        * np.exp(
            -STANDARD_GRAVITY * _MOLAR_MASS_AIR * (h - h_b) / (_GAS_CONSTANT * t_b)
        ),
        p_b
        * (t_b / (t_b + l_b * (h - h_b)))
        ** (STANDARD_GRAVITY * _MOLAR_MASS_AIR / (_GAS_CONSTANT * l_b)),
    )


@broadcast_floats
def pressure_to_altitude(pressure: float | np.ndarray) -> float | np.ndarray:
    """
    Fast computation of altitude at a specified atmospheric pressure, using
    the U.S. Standard Atmosphere (1976) model. This is the inverse of
    `altitude_to_pressure`; inputs outside the model's valid range (down to
    the pressure at 86 km) saturate to the altitude at the nearest bound.

    Args:
        pressure (float | numpy.ndarray): Atmospheric pressure (Pa). Multiply hPa
            (millibar) values, common in atmospheric science, by 100 to
            convert to Pa.

    Returns:
        float | numpy.ndarray: Altitude (meters) above mean sea level.
    """
    p = np.clip(pressure, _MIN_PRESSURE, _LAYER_BASE_PRESSURE[0])
    # select the highest layer whose base pressure is at or above p
    # (pressure decreases monotonically with altitude/layer)
    h_b, t_b, l_b, p_b, isothermal = _get_layer(
        p[..., None] <= np.array(_LAYER_BASE_PRESSURE[1:])
    )
    return np.where(
        isothermal,
        h_b
        - (_GAS_CONSTANT * t_b)
        / (STANDARD_GRAVITY * _MOLAR_MASS_AIR)
        * np.log(p / p_b),
        h_b
        + (t_b / l_b)
        * (
            (p / p_b) ** (-_GAS_CONSTANT * l_b / (STANDARD_GRAVITY * _MOLAR_MASS_AIR))
            - 1
        ),
    )


_DENSITY_FILE = os.path.join(resources_dir, "atmosphere", "nrlmsis_density.csv")
"""
The global-mean mass density (kg/m^3) of the thermosphere of NRLMSIS 2.1
(Emmert et al., 2022, https://doi.org/10.1029/2022SW003219) at heights from
100 to 1500 km above the Earth's mean radius, every 5 km, averaged over the
sphere, local times, and seasons, for the long-term reference levels of
solar and geomagnetic activity of ECSS-E-ST-10-04C (Table 6-3); see
`validation/atmosphere/build_density_table.py` of the repository.
"""

MIN_DENSITY_ALTITUDE = 100e3
"""float: The lowest altitude (meters) of the density of the thermosphere
(see `compute_atmospheric_density`), at which an orbit is taken to reenter."""

MAX_DENSITY_ALTITUDE = 1500e3
"""float: The highest altitude (meters) of the density of the thermosphere
(see `compute_atmospheric_density`), above which it is taken to be zero."""

SOLAR_ACTIVITY_LEVELS = {"low": 0.0, "moderate": 0.5, "high": 1.0}
"""dict[str, float]: The index of each reference level of solar and
geomagnetic activity (see `compute_atmospheric_density`): the long-term
values of ECSS-E-ST-10-04C, Table 6-3, low (F10.7 = 65, Ap = 0), moderate
(F10.7 = 140, Ap = 15), and high (F10.7 = 250, Ap = 45)."""

YEAR_S = JULIAN_YEAR_S
"""float: The seconds of a (Julian) year, the unit of the times of solar
cycles and orbit lifetimes."""


class SolarCycle(BaseModel):
    """
    A solar cycle, by which the activity of the Sun (and the density of the
    thermosphere) varies over time as a cosine between the low level of
    activity at its minima and its strength halfway between them: the index
    of activity (see `SolarActivity`) is
    `strength * (1 - cos(2 * pi * (time - minimum) / period)) / 2`. Real
    cycles differ in length (9 to 14 years) and strength, and rise faster
    than they fall; the cosine is a mean cycle for predictions over years,
    such as orbit lifetimes. By default, its minimum is that of December
    2019, which began solar cycle 25 (NASA, "Solar Cycle 25 Is Here", 15
    September 2020,
    https://www.nasa.gov/news-release/solar-cycle-25-is-here-nasa-noaa-scientists-explain-what-that-means/),
    and its strength is the high reference level (1). Recent cycles were
    weaker: the largest 81-day means of the index of measured activity (see
    `compute_activity_index`) were about 0.86 in cycle 23 and 0.57 in cycle
    24, whose activity the default overstates, shortening the lifetimes of
    orbits that decay near its maxima by up to a factor of 4; a strength from a
    forecast of the cycle (or that of the last cycle) predicts them better.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    minimum: datetime = Field(
        datetime(2019, 12, 15, tzinfo=timezone.utc),
        description="The time of a minimum of the cycle (UTC if without time zone).",
    )
    period: float = Field(
        11.0, gt=0, description="The period (years) of the cycle, minimum to minimum."
    )
    strength: float = Field(
        1.0,
        gt=0,
        description="The index of activity at its maxima (1, the high reference "
        + "level, by default; above 1, the density is extrapolated).",
    )

    def get_activity(self, time: datetime | npt.ArrayLike) -> float | npt.NDArray:
        """
        Gets the index of activity at times: 0 at a minimum, its strength at a
        maximum.

        Args:
            time (datetime.datetime | numpy.typing.ArrayLike): The time(s)
                (UTC if without time zone).

        Returns:
            float | numpy.typing.NDArray: The index of activity.
        """
        return self.get_activity_after(get_years_between(self.minimum, time))

    def get_activity_after(self, years: float | npt.ArrayLike) -> float | npt.NDArray:
        """
        Gets the index of activity a number of years after a minimum.

        Args:
            years (float | numpy.typing.ArrayLike): The years after a minimum.

        Returns:
            float | numpy.typing.NDArray: The index of activity.
        """
        activity = (
            self.strength
            * (1 - np.cos(2 * np.pi * np.asarray(years) / self.period))
            / 2
        )
        return to_float(activity)

    def get_peak_activity(self, start: datetime, duration: float) -> float:
        """
        Gets the largest index of activity over a duration from a start.

        Args:
            start (datetime.datetime): The start (UTC if without time zone).
            duration (float): The duration (years).

        Returns:
            float: The largest index of activity.

        Raises:
            ValueError: If the duration is negative.
        """
        _check_duration(duration)
        offset = get_years_between(self.minimum, start)
        # the first maximum (half a period after a minimum) at or after the start
        peak = self.period * (math.ceil(offset / self.period - 0.5) + 0.5)
        if peak - offset <= duration:
            return self.strength
        return max(
            self.get_activity_after(offset), self.get_activity_after(offset + duration)
        )


def _check_duration(duration: float) -> None:
    """
    Checks that a duration (years) of peak activity is not negative.
    """
    if not duration >= 0:
        raise ValueError(f"the duration must not be negative, not {duration}")


_INDEX_COEFFICIENTS = (0.297, 0.2361, 0.06833, 0.4221, 0.4882, -0.0581)
"""The coefficients of `compute_activity_index` (the weights of the daily
flux and of geomagnetic activity, the rate of geomagnetic saturation, and the
constant, linear, and quadratic terms of the index), fitted to NRLMSIS 2.1 by
`validation/atmosphere/fit_activity_index.py` of the repository."""

_INDEX_FLUX_RANGE = (65.0, 418.2)
"""The range (solar flux units) of the effective fluxes of the fit of
`compute_activity_index`, beyond which its index is extrapolated linearly."""

_INDEX_FLUX_CENTER, _INDEX_FLUX_SCALE = 140.0, 100.0
"""The center and scale (solar flux units) of the effective flux in the
quadratic of `compute_activity_index`."""


def _get_effective_flux(
    f107: npt.ArrayLike,
    f107_mean: npt.ArrayLike,
    ap: npt.ArrayLike,
    daily: float,
    geomagnetic: float,
    rate: float,
) -> npt.NDArray:
    """
    Gets the effective flux (solar flux units) of `compute_activity_index`,
    of the form of Jacchia's exospheric temperature, with weights of the
    daily flux and of geomagnetic activity and a rate of saturation.
    """
    f107, f107_mean, ap = (
        np.asarray(value, dtype=float) for value in (f107, f107_mean, ap)
    )
    return (
        f107_mean
        + daily * (f107 - f107_mean)
        + geomagnetic * (ap + 100 * (1 - np.exp(-rate * ap)))
    )


def _compute_activity_index(
    f107: npt.ArrayLike,
    f107_mean: npt.ArrayLike,
    ap: npt.ArrayLike,
    coefficients: tuple[float, ...] = _INDEX_COEFFICIENTS,
    flux_range: tuple[float, float] | None = _INDEX_FLUX_RANGE,
) -> npt.NDArray:
    """
    Computes the index of `compute_activity_index` with coefficients (see
    `_INDEX_COEFFICIENTS`): a quadratic of the effective flux within a range,
    and its tangent beyond it (or the quadratic everywhere for no range), as
    `validation/atmosphere/fit_activity_index.py` fits it.
    """
    constant, linear, quadratic = coefficients[3:]
    flux = _get_effective_flux(f107, f107_mean, ap, *coefficients[:3])
    x = (flux - _INDEX_FLUX_CENTER) / _INDEX_FLUX_SCALE
    if flux_range is None:
        return constant + linear * x + quadratic * x**2
    bounded = (np.clip(flux, *flux_range) - _INDEX_FLUX_CENTER) / _INDEX_FLUX_SCALE
    # the quadratic within the range, and its tangent beyond it
    return (
        constant
        + linear * bounded
        + quadratic * bounded**2
        + (linear + 2 * quadratic * bounded) * (x - bounded)
    )


def compute_activity_index(
    f107: float | npt.ArrayLike,
    f107_mean: float | npt.ArrayLike,
    ap: float | npt.ArrayLike,
) -> float | npt.NDArray:
    """
    Computes the index of solar activity (see `SolarActivity`) of measured
    (or forecast) solar and geomagnetic indices: the index at which TAT-C's
    table of densities best gives NRLMSIS 2.1's global-mean density at them,
    from 200 to 500 km (within 1.3% at 200 km to 7.4% at 500 km rms, biased
    by less than 1%, from 1999 to 2024). It is a quadratic function of an effective flux
    of the form of Jacchia's (1971, "Revised static models of the thermosphere
    and exosphere with empirical temperature profiles", SAO Special Report
    332) exospheric temperature,
    `F_mean + a (F - F_mean) + b (ap + 100 (1 - exp(-k ap)))`, whose
    coefficients are fitted to NRLMSIS 2.1 on a grid of indices (`a = 0.30`,
    `b = 0.24`, `k = 0.068`, smaller weights than Jacchia's, which bias the
    density by -9% at 400 km), and extrapolated linearly beyond the grid. It
    is about 0, 0.5, and 1 at the reference levels, below 0 for a quieter Sun,
    and above 1 for storms (from which the density of the thermosphere is
    extrapolated log-linearly, see `interpolate_density`).

    Args:
        f107 (float | numpy.typing.ArrayLike): The daily F10.7 (solar flux
            units) of the previous day.
        f107_mean (float | numpy.typing.ArrayLike): The 81-day mean of F10.7
            (solar flux units), centered on the day.
        ap (float | numpy.typing.ArrayLike): The geomagnetic index Ap (the
            day's mean of the three-hourly ap).

    Returns:
        float | numpy.typing.NDArray: The index of activity.
    """
    index = _compute_activity_index(f107, f107_mean, ap)
    return to_float(index)


def read_space_weather(
    path: str | os.PathLike, *, predicted: bool = False
) -> pd.DataFrame:
    """
    Reads the daily solar and geomagnetic indices of a space weather file of
    CelesTrak (`SW-All.csv`, https://celestrak.org/SpaceData/, whose columns
    https://celestrak.org/SpaceData/SpaceWx-format.php describes): the
    observed (or interpolated) F10.7, that of the previous day (which NRLMSIS
    and `compute_activity_index` take), its 81-day mean centered on the day,
    and Ap, and if asked NOAA's daily forecasts of the coming 45 days.

    Args:
        path (str | os.PathLike): The path of the file.
        predicted (bool): Whether to keep the daily forecasts (monthly
            forecasts, without Ap, are never kept).

    Returns:
        pandas.DataFrame: a row per day (`date`, UTC midnight, as the index)
            after the first: `f107` (solar flux units), `f107_previous`
            (solar flux units, the previous day's), `f107_mean` (solar flux
            units), `ap`, and `data_type` (`"OBS"` observed, `"INT"`
            interpolated, or `"PRD"` forecast).
    """
    table = pd.read_csv(path)
    types = ["OBS", "INT", "PRD"] if predicted else ["OBS", "INT"]
    table = table[table["F10.7_DATA_TYPE"].isin(types)]
    weather = pd.DataFrame(
        {
            "f107": table["F10.7_OBS"].to_numpy(dtype=float),
            "f107_mean": table["F10.7_OBS_CENTER81"].to_numpy(dtype=float),
            "ap": table["AP_AVG"].to_numpy(dtype=float),
            "data_type": table["F10.7_DATA_TYPE"].to_numpy(dtype=str),
        },
        index=pd.DatetimeIndex(pd.to_datetime(table["DATE"], utc=True), name="date"),
    )
    previous = weather["f107"].shift(1, freq="D").reindex(weather.index)
    weather.insert(1, "f107_previous", previous)
    return weather.dropna(subset=["f107", "f107_previous", "f107_mean", "ap"])


_ActivityAfter = Union[Literal["low", "moderate", "high"], float, SolarCycle, None]


class SolarActivityHistory(BaseModel):
    """
    A history of the activity of the Sun: indices of activity (see
    `SolarActivity`) at times, such as the measured indices of a space
    weather file (see `from_space_weather`), between which the index is
    interpolated linearly, and after which it may follow another activity
    (`then`), such as a solar cycle. Its indices may fall below 0 and exceed
    1, for a quieter Sun than the low reference level and for storms.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    times: tuple[datetime, ...] = Field(
        ...,
        min_length=2,
        description="The times of the indices, increasing (timezone-aware).",
    )
    indices: tuple[float, ...] = Field(..., description="The indices of activity.")
    then: _ActivityAfter = Field(
        None,
        description="The activity after the last time (a reference level, an "
        + "index from 0 to 1, or a solar cycle), or `None` if a time after "
        + "it is an error.",
    )
    _knots: tuple | None = PrivateAttr(None)
    _hash: tuple | None = PrivateAttr(None)

    @field_validator("times")
    @classmethod
    def _check_times(cls, times: tuple[datetime, ...]) -> tuple[datetime, ...]:
        check_times(times)
        if any(later <= earlier for earlier, later in zip(times, times[1:])):
            raise ValueError("the times of a history must increase")
        return times

    @field_validator("then")
    @classmethod
    def _check_then(cls, then: _ActivityAfter) -> _ActivityAfter:
        if then is not None and not isinstance(then, SolarCycle):
            get_solar_activity(then)
        return then

    @model_validator(mode="after")
    def _check_indices(self) -> SolarActivityHistory:
        if len(self.indices) != len(self.times):
            raise ValueError("a history needs an index at each time")
        if not np.all(np.isfinite(self.indices)):
            raise ValueError("the indices of a history must be finite")
        return self

    def __eq__(self, other: object) -> bool:
        # by its fields alone, not its cached arrays
        if not isinstance(other, SolarActivityHistory):
            return NotImplemented
        if self is other:
            return True
        if hash(self) != hash(other):
            return False
        return (self.times, self.indices, self.then) == (
            other.times,
            other.indices,
            other.then,
        )

    def __hash__(self) -> int:
        # of its fields, computed again if they have changed (as in a copy)
        cached = self._hash
        fields = (self.times, self.indices, self.then)
        if cached is None or any(a is not b for a, b in zip(cached[0], fields)):
            cached = (fields, hash(fields))
            self._hash = cached
        return cached[1]

    def _get_knots(self) -> tuple[npt.NDArray, npt.NDArray]:
        """
        Gets the years of its times after the first and its indices, as
        arrays, computed again if its fields have changed (as in a copy).
        """
        knots = self._knots
        if knots is None or knots[0] is not self.times or knots[1] is not self.indices:
            years = np.asarray(
                get_years_between(self.times[0], self.times), dtype=float
            )
            values = np.asarray(self.indices, dtype=float)
            knots = (self.times, self.indices, years, values)
            self._knots = knots
        return knots[2], knots[3]

    @property
    def years(self) -> npt.NDArray:
        """numpy.typing.NDArray: The years of its times after its first."""
        return self._get_knots()[0].copy()

    @classmethod
    def from_space_weather(
        cls,
        weather: pd.DataFrame | str | os.PathLike,
        *,
        start: datetime | None = None,
        end: datetime | None = None,
        then: _ActivityAfter = None,
    ) -> SolarActivityHistory:
        """
        Makes the history of the daily indices of a space weather file (see
        `read_space_weather`): the index of each day (see
        `compute_activity_index`) at its noon, by the F10.7 of the previous
        day, as NRLMSIS takes it, the 81-day mean centered on it, and its Ap.

        Args:
            weather (pandas.DataFrame | str | os.PathLike): The indices (as
                `read_space_weather` reads them), or the path of a file.
            start (datetime.datetime | None): The first time to cover (from
                the noon at or before it, so that a decay may start at it),
                or `None` for the first day of the file (timezone-aware).
            end (datetime.datetime | None): The last time to cover (to the
                noon at or after it), or `None` for the last day of the file
                (timezone-aware).
            then (str | float | SolarCycle | None): The activity after the
                last day (a reference level, an index, or a solar cycle, not
                another history), or `None`.

        Returns:
            SolarActivityHistory: The history.

        Raises:
            ValueError: If the start or end is not timezone-aware, or fewer
                than two days of the file cover them.
        """
        check_aware("the start", start)
        check_aware("the end", end)
        if not isinstance(weather, pd.DataFrame):
            weather = read_space_weather(weather)
        days = weather
        noon = pd.Timedelta(hours=12)
        if start is not None:
            days = days[days.index >= (to_utc_timestamp(start) - noon).floor("D")]
        if end is not None:
            days = days[days.index <= (to_utc_timestamp(end) + noon).floor("D")]
        if len(days) < 2:
            raise ValueError(
                f"the space weather ({weather.index[0]:%Y-%m-%d} to "
                + f"{weather.index[-1]:%Y-%m-%d}) has {len(days)} day(s) from "
                + f"{start} to {end}; a history needs two"
            )
        indices = compute_activity_index(days.f107_previous, days.f107_mean, days.ap)
        times = (days.index + noon).to_pydatetime()
        return cls(times=tuple(times), indices=tuple(indices), then=then)

    def get_activity(self, time: datetime | npt.ArrayLike) -> float | npt.NDArray:
        """
        Gets the index of activity at times.

        Args:
            time (datetime.datetime | numpy.typing.ArrayLike): The time(s):
                timezone-aware datetimes (or pandas times), or numpy
                `datetime64` values in UTC.

        Returns:
            float | numpy.typing.NDArray: The index of activity.

        Raises:
            ValueError: If a time is a naive datetime, before the first, or
                after the last without an activity to follow it.
        """
        check_times(time)
        return self.get_activity_after(get_years_between(self.times[0], time))

    def get_activity_after(self, years: float | npt.ArrayLike) -> float | npt.NDArray:
        """
        Gets the index of activity a number of years after its first time.

        Args:
            years (float | numpy.typing.ArrayLike): The years after its first
                time.

        Returns:
            float | numpy.typing.NDArray: The index of activity.

        Raises:
            ValueError: If a time is before the first, or after the last
                without an activity to follow it.
        """
        knots, values = self._get_knots()
        years = np.asarray(years, dtype=float)
        if np.any(years < 0):
            raise ValueError(f"a time is before the history's first ({self.times[0]})")
        after = years > knots[-1]
        if np.any(after) and self.then is None:
            raise ValueError(
                f"a time is after the history's last ({self.times[-1]}), "
                + "which it has no activity to follow"
            )
        activity = np.interp(years, knots, values)
        if np.any(after):
            activity = np.where(after, self._get_then(years), activity)
        return to_float(activity)

    def _get_then(self, years: npt.NDArray) -> npt.NDArray:
        """
        Gets the index of the activity after the last time, at years after
        the first time.
        """
        if isinstance(self.then, SolarCycle):
            offset = get_years_between(self.then.minimum, self.times[0])
            return np.asarray(self.then.get_activity_after(offset + years))
        return np.full(np.shape(years), get_solar_activity(self.then))

    def get_peak_activity(self, start: datetime, duration: float) -> float:
        """
        Gets the largest index of activity over a duration from a start.

        Args:
            start (datetime.datetime): The start (timezone-aware).
            duration (float): The duration (years).

        Returns:
            float: The largest index of activity.

        Raises:
            ValueError: If the start is naive or before the first time, the
                duration is negative, or it ends after the last time without
                an activity to follow it.
        """
        check_aware("the start", start)
        _check_duration(duration)
        knots, values = self._get_knots()
        begin = get_years_between(self.times[0], start)
        finish = begin + duration
        last = float(knots[-1])
        peak = -math.inf
        if begin <= last:
            # the record's indices within the duration, and its ends
            inside = (knots > begin) & (knots < finish)
            ends = self.get_activity_after([begin, min(finish, last)])
            peak = max(float(np.max(values[inside], initial=-np.inf)), *ends)
        if finish > last:
            if self.then is None:
                self.get_activity_after(finish)  # raises
            after = max(begin, last)
            if isinstance(self.then, SolarCycle):
                then_start = to_utc_timestamp(self.times[0]) + pd.Timedelta(
                    seconds=after * YEAR_S
                )
                then_peak = self.then.get_peak_activity(
                    then_start.to_pydatetime(), finish - after
                )
            else:
                then_peak = get_solar_activity(self.then)
            peak = max(peak, then_peak)
        return float(peak)


SolarActivity = Union[
    Literal["low", "moderate", "high"], float, SolarCycle, SolarActivityHistory
]
"""
The activity of the Sun that sets the density of the thermosphere: a
reference level (`"low"`, `"moderate"`, or `"high"`, see
`SOLAR_ACTIVITY_LEVELS`), an index of activity from 0 (low) to 1 (high), a
solar cycle (`SolarCycle`) by which it varies over time, or a history of
indices (`SolarActivityHistory`), such as measured ones.
"""


def varies_over_time(activity: SolarActivity) -> bool:
    """
    Gets whether an activity varies over time (a solar cycle or a history),
    whose density needs times.

    Args:
        activity (SolarActivity): The activity.

    Returns:
        bool: Whether it varies over time.
    """
    return isinstance(activity, (SolarCycle, SolarActivityHistory))


def get_years_between(
    start: datetime, time: datetime | npt.ArrayLike
) -> float | npt.NDArray:
    """
    Gets the (Julian) years from a time to other times.

    Args:
        start (datetime.datetime): The time from which to count (UTC if
            without time zone).
        time (datetime.datetime | numpy.typing.ArrayLike): The time(s) (UTC if
            without time zone).

    Returns:
        float | numpy.typing.NDArray: The years (negative before the start).
    """
    origin = to_utc_timestamp(start)
    times = pd.to_datetime(time, utc=True)
    years = np.asarray((times - origin) / pd.Timedelta(seconds=1)) / YEAR_S
    return to_float(years)


def get_solar_activity(
    activity: SolarActivity, time: datetime | npt.ArrayLike | None = None
) -> float | npt.NDArray:
    """
    Gets the index of solar activity, from 0 (low) to 1 (high), of a level, an
    index, a solar cycle, or a history at times.

    Args:
        activity (SolarActivity): The activity (see `SolarActivity`).
        time (datetime.datetime | numpy.typing.ArrayLike | None): The time(s)
            of a solar cycle or a history, ignored for a level or an index.

    Returns:
        float | numpy.typing.NDArray: The index of activity.

    Raises:
        ValueError: If a level is not known, an index is not between 0 and 1,
            or a solar cycle or a history has no time (or a time outside a
            history).
    """
    if varies_over_time(activity):
        if time is None:
            raise ValueError(
                "the activity of a solar cycle or a history requires a time"
            )
        return activity.get_activity(time)
    if isinstance(activity, str):
        if activity not in SOLAR_ACTIVITY_LEVELS:
            raise ValueError(
                f"unknown level of solar activity {activity!r}; "
                + f"expected one of {list(SOLAR_ACTIVITY_LEVELS)}"
            )
        return SOLAR_ACTIVITY_LEVELS[activity]
    index = float(activity)
    if not 0 <= index <= 1:
        raise ValueError(f"the index of solar activity must be in [0, 1], not {index}")
    return index


@cache
def _load_densities() -> tuple[npt.NDArray, npt.NDArray]:
    """
    Loads the table of densities.

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the altitudes
            (meters), and the natural logarithms of the densities (kg/m^3) at
            each altitude (rows) and the low, moderate, and high levels of
            activity (columns)
    """
    table = pd.read_csv(_DENSITY_FILE, comment="#")
    altitudes = table["altitude_km"].to_numpy(dtype=float) * 1e3
    log_densities = np.log(table[list(SOLAR_ACTIVITY_LEVELS)].to_numpy(dtype=float))
    return altitudes, log_densities


def interpolate_density(
    altitude: npt.ArrayLike, activity: float | npt.ArrayLike
) -> npt.NDArray:
    """
    Interpolates the density (kg/m^3) of the thermosphere at altitudes
    (meters) and indices of activity (broadcast together, see
    `compute_atmospheric_density`), log-linearly in both: NaN below the
    table, and zero above it. It is the vectorized core of
    `compute_atmospheric_density`, for indices already computed.

    Args:
        altitude (numpy.typing.ArrayLike): The altitude(s) (meters) above the
            mean radius.
        activity (float | numpy.typing.ArrayLike): The index (or indices) of
            activity, from 0 (low) to 1 (high).

    Returns:
        numpy.typing.NDArray: The density (kg/m^3).
    """
    altitudes, log_densities = _load_densities()
    altitude = np.asarray(altitude, dtype=float)
    # piecewise linear in the index of activity: low (0), moderate (0.5),
    # high (1)
    if np.ndim(activity) == 0:
        # one index (as of each step of a decay) needs only the levels about it
        index = float(activity)
        k = 1 if index > 0.5 else 0
        lower, upper = (
            np.interp(altitude, altitudes, log_densities[:, level])
            for level in (k, k + 1)
        )
        fraction = (index - 0.5 * k) / 0.5
    else:
        altitude, activity = np.broadcast_arrays(
            altitude, np.asarray(activity, dtype=float)
        )
        levels = [
            np.interp(altitude, altitudes, log_densities[:, k])
            for k in range(log_densities.shape[1])
        ]
        upper_half = activity > 0.5
        lower = np.where(upper_half, levels[1], levels[0])
        upper = np.where(upper_half, levels[2], levels[1])
        fraction = np.where(upper_half, activity - 0.5, activity) / 0.5
    density = np.exp(lower + fraction * (upper - lower))
    density = np.where(altitude > MAX_DENSITY_ALTITUDE, 0.0, density)
    return np.where(altitude < MIN_DENSITY_ALTITUDE, np.nan, density)


def compute_atmospheric_density(
    altitude: float | npt.ArrayLike,
    activity: SolarActivity = "moderate",
    time: datetime | npt.ArrayLike | None = None,
) -> float | npt.NDArray:
    """
    Computes the mass density of the thermosphere at altitudes above the
    Earth's mean radius (the mean altitude of an orbit, see
    `tatc.schemas.CircularOrbit`), by which drag decays low orbits: the mean
    of NRLMSIS 2.1 (Emmert et al., 2022,
    https://doi.org/10.1029/2022SW003219) over the sphere, local times, and
    seasons, which an orbit averages over its revolutions, interpolated
    log-linearly from a table every 5 km (errors at most 2%, at 125 km, and
    0.04% on average) and between the reference levels of activity (see
    `SolarActivity`). The local density varies about the mean by a factor
    of about 2 (from about 0.4 to 2 times the mean, 5th to 95th percentiles,
    at 400 km), and the mean by the solar activity (by about 24 times from
    low to high at 400 km).

    Args:
        altitude (float | numpy.typing.ArrayLike): The altitude(s) (meters)
            above the mean radius.
        activity (SolarActivity): The solar activity: a reference level, an
            index from 0 (low) to 1 (high), a solar cycle, or a history.
        time (datetime.datetime | numpy.typing.ArrayLike | None): The time(s)
            of a solar cycle or a history (broadcast with the altitudes),
            ignored for a level or an index.

    Returns:
        float | numpy.typing.NDArray: The density (kg/m^3): NaN below 100 km
            (see `MIN_DENSITY_ALTITUDE`), and zero above 1500 km (see
            `MAX_DENSITY_ALTITUDE`).
    """
    index = get_solar_activity(activity, time)
    density = interpolate_density(altitude, index)
    return to_float(density)
