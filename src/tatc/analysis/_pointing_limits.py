"""
The parts of the opportunities to image targets in which the pointing of a
satellite is within its limits (see `tatc.schemas.PointingLimits` and
`tatc.analysis.tasking`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Collection, Mapping

import numpy as np
import numpy.typing as npt
import pandas as pd
import shapely
from skyfield.api import wgs84

from ..schemas.instrument import Instrument
from ..schemas.pointing_limits import PointingLimits
from ..schemas.space import Satellite
from ..utils.projection import compute_view_angles
from .._core.time import to_time
from ._pointing import compute_off_nadir

_STEP = 1.0
"""The step (seconds) at which to sample the pointing over an opportunity,
between which its angles are interpolated (to about 0.001 degrees in low Earth
orbit)."""

_MOST_STEPS = 3600
"""The most steps of an opportunity: the long opportunities of high orbits,
over which angles change slowly, have longer steps."""

_CHUNK = 500_000
"""The number of samples to compute at once, to bound memory."""


def get_limits(
    limits: PointingLimits | Mapping[str, PointingLimits] | None,
    names: Collection[str],
) -> dict[str, PointingLimits]:
    """
    Gets the limits of each satellite that has any (by name), of one for all
    satellites or a mapping of satellites to limits, raising a `ValueError`
    for those of unknown satellites.
    """
    if limits is None:
        return {}
    if isinstance(limits, PointingLimits):
        return {name: limits for name in names}
    unknown = set(limits) - set(names)
    if unknown:
        raise ValueError(
            f"pointing limits of unknown satellites: {sorted(unknown)[:5]}"
        )
    return dict(limits)


def get_max_off_nadir(requests: pd.DataFrame) -> pd.Series | None:
    """
    Gets the maximum off-nadir angle (degrees) of the image of each request
    (its `max_off_nadir`, infinite if missing), or `None` if none has one.
    """
    if "max_off_nadir" not in requests.columns:
        return None
    most = pd.to_numeric(requests["max_off_nadir"]).astype(float)
    if most.isna().all():
        return None
    if (most <= 0).any():
        raise ValueError(
            f"the max_off_nadir of requests must be positive, not {most.min():g}"
        )
    return most.fillna(np.inf)


def _find_periods(
    margins: npt.NDArray, seconds: npt.NDArray, window: npt.NDArray
) -> tuple[npt.NDArray, npt.NDArray, npt.NDArray]:
    """
    Finds the periods in which every margin is not negative, interpolating
    each between samples.

    Args:
        margins (numpy.typing.NDArray): The margins, a row for each limit and
            a column for each sample.
        seconds (numpy.typing.NDArray): The time of each sample.
        window (numpy.typing.NDArray): The window of each sample (samples are
            in order of window and time).

    Returns:
        tuple[numpy.typing.NDArray, ...]: the window, start, and end of each
        period
    """
    before, after = margins[:, :-1], margins[:, 1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        crossing = before / (before - after)
    # the share of each step from which, and until which, all limits are met
    opens = np.where(before >= 0, 0.0, np.where(after >= 0, crossing, 2.0)).max(axis=0)
    closes = np.where(after >= 0, 1.0, np.where(before >= 0, crossing, -1.0)).min(
        axis=0
    )
    steps = np.flatnonzero((opens < closes) & (window[1:] == window[:-1]))
    if len(steps) == 0:
        return np.empty(0, dtype=int), np.empty(0), np.empty(0)
    opens, closes = opens[steps], closes[steps]
    joined = (np.diff(steps) == 1) & (closes[:-1] == 1) & (opens[1:] == 0)
    joined &= window[steps[1:]] == window[steps[:-1]]
    first = np.concatenate([[True], ~joined])
    last = np.concatenate([~joined, [True]])
    length = seconds[steps + 1] - seconds[steps]
    return (
        window[steps[first]],
        (seconds[steps] + opens * length)[first],
        (seconds[steps] + closes * length)[last],
    )


def _limit_windows(
    windows: pd.DataFrame,
    satellite: Satellite,
    instrument: Instrument,
    limits: PointingLimits | None,
    most: npt.NDArray | None,
) -> pd.DataFrame:
    """
    Gets the parts of the opportunities of a satellite within its limits and
    the maximum off-nadir angle of each (if any).
    """
    start = windows["start"].to_numpy(dtype="datetime64[ns]")
    spans = (windows["end"].to_numpy(dtype="datetime64[ns]") - start).astype(np.int64)
    counts = np.ceil(np.clip(spans / 1e9 / _STEP, 1, _MOST_STEPS)).astype(int) + 1
    found = []
    chunks = np.cumsum(counts) // _CHUNK
    for chunk in np.unique(chunks):
        rows = np.flatnonzero(chunks == chunk)
        window = np.repeat(rows, counts[rows])
        # the share of its opportunity at which each sample is
        share = np.concatenate([np.linspace(0, 1, count) for count in counts[rows]])
        offsets = share * spans[window]
        track = satellite.get_track(
            to_time(start[window] + offsets.astype("timedelta64[ns]"))
        )
        points = np.asarray(windows["geometry"], dtype=object)[window]
        target = wgs84.latlon(
            shapely.get_y(points),
            shapely.get_x(points),
            np.nan_to_num(shapely.get_z(points)),
        )
        roll, pitch = compute_view_angles(
            track, target, nadir_reference=instrument.nadir_reference
        )
        margins = []
        if limits is not None:
            incidence = 90 - (track - target.at(track.t)).altaz()[0].degrees
            margins.append(limits.compute_margins(roll, pitch, incidence))
        if most is not None:
            # (a finite angle, for an opportunity without a maximum)
            margins.append(
                (np.minimum(most[window], 180) - compute_off_nadir(roll, pitch))[None]
            )
        index, opens, closes = _find_periods(np.concatenate(margins), offsets, window)
        found.append(
            windows.iloc[index].assign(
                start=pd.to_datetime(
                    start[index] + np.round(opens).astype("timedelta64[ns]"), utc=True
                ),
                end=pd.to_datetime(
                    start[index] + np.round(closes).astype("timedelta64[ns]"), utc=True
                ),
            )
        )
    limited = pd.concat(found)
    return limited[limited["start"] < limited["end"]]


def limit_opportunities(
    opportunities: pd.DataFrame,
    satellites: Mapping[str, tuple[Satellite, Instrument]],
    limits: Mapping[str, PointingLimits],
    most: pd.Series | None,
) -> pd.DataFrame:
    """
    Gets the parts of opportunities in which the pointing of their satellites
    is within their limits, and that of each request within its maximum
    off-nadir angle: an opportunity may have several, or none.

    Args:
        opportunities (pandas.DataFrame): The opportunities (with the columns
            of `tatc.analysis.collect_imaging_opportunities`).
        satellites (Mapping[str, tuple[Satellite, Instrument]]): The satellites
            and the instruments they point (by name).
        limits (Mapping[str, PointingLimits]): The limits of satellites (by
            name).
        most (pandas.Series | None): The maximum off-nadir angle (degrees) of
            each request (by label), if any.

    Returns:
        pandas.DataFrame: the parts, in order of start
    """
    if len(opportunities) == 0 or (not limits and most is None):
        return opportunities
    frames = []
    for name, windows in opportunities.groupby("satellite", sort=False):
        if name not in limits and most is None:
            frames.append(windows)
            continue
        frames.append(
            _limit_windows(
                windows,
                *satellites[name],
                limits.get(name),
                None if most is None else most.loc[windows["request"]].to_numpy(),
            )
        )
    return (
        pd.concat(frames)
        .sort_values(["start", "satellite"], kind="stable")
        .reset_index(drop=True)
    )
