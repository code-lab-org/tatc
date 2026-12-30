"""
The committed images of a schedule of images (see
`tatc.analysis.tasking.schedule_tasks`): those of an earlier plan, which a new
one keeps, as fixed images on the timelines of satellites.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass, field, replace
from datetime import datetime, timedelta
from types import SimpleNamespace
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from ..schemas import Satellite
from .._core.geometry import hash_geometries
from .._core.results import get_span_seconds
from .._core.time import to_utc_timestamp
from ._inputs import to_geographic
from ._pointing import NADIR_VIEW, _get_slew_angle, _Pointing
from ._scheduler import Scheduler, Timelines
from ._timelines import _Image
from .communications.commanding import compute_command_times

_COLUMNS = ("request", "satellite", "start", "end")
"""The columns that committed images need, besides their geometry."""

_SLEW_TOLERANCE = 1e-3
"""The tolerance (seconds) within which the given time of a slew to a
committed image is that from the image before it, besides that of the
interpolation of their pointings (see `_get_angle_tolerance`)."""

_ENERGY_TOLERANCE = 1e-6
"""The tolerance of the energy that committed images discharge beyond that
allowed, as a share of it, for the rounding of the times of their slews."""


def get_releases(
    names: list[str],
    replan_time: datetime | None,
    uplinks: pd.DataFrame | None,
    command_delay: timedelta,
) -> dict[str, pd.Timestamp]:
    """
    Gets the time at which each satellite (by name) is released from an earlier
    plan (see `schedule_tasks`): the time to replan or, with uplinks, that at
    which it then receives a command (or never, if missing). There are none
    without a time to replan.
    """
    if replan_time is None:
        return {}
    time = to_utc_timestamp(replan_time)
    if uplinks is None:
        return dict.fromkeys(names, time)
    commanded = compute_command_times(
        names, [time] * len(names), uplinks, delay=command_delay
    )
    return dict(zip(names, commanded.fillna(pd.Timestamp.max.tz_localize("UTC"))))


@dataclass
class CommittedImages:
    """
    The committed images of a schedule.

    Attributes:
        timelines (dict[str, list[_Image]]): Those of each satellite with any
            (by name), in order.
        records (dict[int, Any]): The fields of the opportunity of each (by
            label, all negative), as those of the others.
        pointings (dict[int, _Pointing]): The pointing of each (by label).
        failed (dict[int, bool] | None): Whether each failed (by label), or
            `None` if none are given to have or not.
    """

    timelines: Timelines = field(default_factory=dict)
    records: dict[int, Any] = field(default_factory=dict)
    pointings: dict[int, _Pointing] = field(default_factory=dict)
    failed: dict[int, bool] | None = None


def check_committed(
    images: gpd.GeoDataFrame,
    imagers: Mapping[str, tuple[Satellite, int]],
    period: tuple[pd.Timestamp, pd.Timestamp],
) -> gpd.GeoDataFrame:
    """
    Checks the committed images of a schedule, and gets them in order of
    start, with UTC times and geographic targets.

    Args:
        images (geopandas.GeoDataFrame): The images (see `schedule_tasks`).
        imagers (Mapping[str, tuple[Satellite, int]]): Each satellite that
            images, and the index of its instrument that does.
        period (tuple[pandas.Timestamp, pandas.Timestamp]): The period.

    Returns:
        geopandas.GeoDataFrame: The images.

    Raises:
        TypeError: If they are not a GeoDataFrame.
        ValueError: If they lack columns, are not of points, are of unknown
            satellites or other instruments, are not in the period, overlap,
            or have volumes that are negative or infinite.
    """
    if not isinstance(images, gpd.GeoDataFrame):
        raise TypeError(
            "committed images must be a TaskingPlan or a GeoDataFrame, "
            f"not a {type(images).__name__}"
        )
    missing = [column for column in _COLUMNS if column not in images.columns]
    if missing:
        raise ValueError(f"the committed images lack the columns {missing}")
    if not (images.geom_type == "Point").all():
        raise ValueError("the committed images must be of points")
    unknown = sorted({str(name) for name in images["satellite"] if name not in imagers})
    if unknown:
        raise ValueError(
            "committed images by satellites that are not given (or do not image): "
            f"{unknown[:5]}. Give those satellites, or leave out their images"
        )
    images = images.assign(
        geometry=to_geographic(images.geometry).to_numpy(),
        start=pd.to_datetime(images["start"], utc=True),
        end=pd.to_datetime(images["end"], utc=True),
    ).set_geometry("geometry")
    if "instrument" in images.columns:
        for name, instrument in zip(images["satellite"], images["instrument"]):
            satellite, index = imagers[name]
            if instrument != satellite.instruments[index].name:
                raise ValueError(
                    f"committed images by instrument {instrument!r} of satellite "
                    f"{name!r}, which images by {satellite.instruments[index].name!r}"
                )
    if not (images["start"] < images["end"]).all():
        raise ValueError("each committed image must end after it starts")
    if (images["start"] < period[0]).any() or (images["end"] > period[1]).any():
        raise ValueError(
            "the committed images must be in the period: give the start of the "
            "first plan, from which the state of the satellites follows"
        )
    images = images.sort_values(["start", "satellite"], kind="stable")
    before = images.groupby("satellite")["end"].shift()
    if (images["start"] < before).any():
        name = images["satellite"][images["start"] < before].iloc[0]
        raise ValueError(f"committed images by satellite {name!r} overlap")
    volumes = _get_numbers(images, "volume")
    if ((volumes < 0) | np.isinf(volumes)).any():
        raise ValueError(
            "the volumes of committed images must be finite and not negative"
        )
    return images.reset_index(drop=True)


def get_failed(images: pd.DataFrame) -> np.ndarray:
    """Gets whether each image failed: not if missing (or without a column)."""
    if "failed" not in images.columns:
        return np.zeros(len(images), dtype=bool)
    return images["failed"].eq(True).to_numpy(dtype=bool, na_value=False)


def _get_numbers(images: pd.DataFrame, column: str) -> np.ndarray:
    """Gets a column of numbers, `NaN` where missing (or without it)."""
    if column not in images.columns:
        return np.full(len(images), np.nan)
    return pd.to_numeric(images[column]).to_numpy(dtype=float, na_value=np.nan)


def _find_opportunity(image: Any, opportunities: pd.DataFrame) -> int | None:
    """Finds the opportunity (by label) that an image is within, if any."""
    found = opportunities.index[
        (opportunities["request"] == image.request)
        & (opportunities["satellite"] == image.satellite)
        & (opportunities["start"] <= image.start)
        & (opportunities["end"] >= image.end)
    ]
    return None if len(found) == 0 else found[0]


def _get_given_pointing(image: Any, step: timedelta) -> _Pointing:
    """
    Gets the pointing of an image by its own angles, sampled at a step from
    its start. Those at one time, such as at the epoch of a plan's image, do
    not tell the views at its start and end, from and to which others slew.
    """
    angles = [getattr(image, name, None) for name in ("roll", "pitch", "yaw")]
    if any(np.ndim(a) != 1 or len(a) == 0 for a in angles[:2]):
        raise ValueError(
            f"the committed image of request {image.request!r} is not within the "
            "given opportunities with angles: give its opportunity as well, or its "
            "roll and pitch angles sampled over the image (as sequences)"
        )
    if not all(
        np.isfinite(np.asarray(a, dtype=float)).all() for a in angles if a is not None
    ):
        raise ValueError("the angles of committed images must be finite")
    return _Pointing.from_samples(image.start, step, *angles)


def build_committed(
    images: gpd.GeoDataFrame,
    imagers: Mapping[str, tuple[Satellite, int]],
    step: timedelta,
    volume_of: Callable[[Any, str, timedelta], float],
    sampled: tuple[pd.DataFrame, Callable[[int], _Pointing]] | None,
) -> CommittedImages:
    """
    Builds the committed images of the timelines of satellites.

    Args:
        images (geopandas.GeoDataFrame): The images (see `check_committed`).
        imagers (Mapping[str, tuple[Satellite, int]]): Each satellite that
            images, and the index of its instrument that does.
        step (datetime.timedelta): The step at which to sample pointings.
        volume_of (Callable[[Any, str, timedelta], float]): Gets the volume
            (bits) of the image of a request by a satellite, of a duration,
            for those not given.
        sampled (tuple[pandas.DataFrame, Callable[[int], _Pointing]] | None):
            Given opportunities with angles, and the pointing of each, or
            `None` for the pointings of the satellites.

    Returns:
        CommittedImages: The images.

    Raises:
        ValueError: If opportunities are given with angles, and an image is
            neither within one nor has angles sampled over it.
    """
    result = CommittedImages()
    volumes = _get_numbers(images, "volume")
    if "failed" in images.columns:
        result.failed = {
            -1 - k: bool(value) for k, value in enumerate(get_failed(images))
        }
    hashes = hash_geometries(images.geometry)
    for k, image in enumerate(images.itertuples(index=False)):
        label = -1 - k
        satellite, index = imagers[image.satellite]
        opportunity = None if sampled is None else _find_opportunity(image, sampled[0])
        if sampled is None:
            pointing = _Pointing(
                satellite,
                satellite.instruments[index],
                image.geometry,
                image.start,
                image.end,
                step,
            )
        elif opportunity is not None:
            pointing = sampled[1](opportunity)
        else:
            pointing = _get_given_pointing(image, step)
        volume = volumes[k]
        if np.isnan(volume):
            volume = volume_of(image.request, image.satellite, image.end - image.start)
        result.records[label] = SimpleNamespace(
            request=image.request,
            target_hash=hashes[k],
            geometry=image.geometry,
            satellite=image.satellite,
            start=image.start,
            end=image.end,
        )
        result.pointings[label] = pointing
        result.timelines.setdefault(image.satellite, []).append(
            _Image(
                image.request,
                image.satellite,
                label,
                image.start,
                image.end,
                pointing.view(image.start),
                pointing.view(image.end),
                volume=volume,
                fixed=True,
            )
        )
    return result


def _get_angle_tolerance(
    satellite: Satellite, index: int, target: Any, time: pd.Timestamp, step: timedelta
) -> float:
    """
    Gets the most (degrees) by which the view of a target at a time may differ
    from one interpolated between samples at up to a step apart, as of the
    opportunity of an earlier plan: an eighth of the second difference of the
    angles over the step, doubled as that changes.
    """
    around = _Pointing(
        satellite, satellite.instruments[index], target, time - step, time + step, step
    )
    return float(
        sum(np.abs(np.diff(angles, 2)).max() for angles in (around.roll, around.pitch))
        / 4
    )


def keep_slews(
    images: gpd.GeoDataFrame,
    committed: CommittedImages,
    scheduler: Scheduler,
    sampling: tuple[Mapping[str, tuple[Satellite, int]], timedelta] | None = None,
) -> None:
    """
    Keeps the given time of the slew to each committed image, if it is from
    the image before it, rather than that of the new plan's pointings, which
    are sampled at other times than those of the earlier plan.

    Args:
        images (geopandas.GeoDataFrame): The images (see `check_committed`).
        committed (CommittedImages): Those of the timelines (changed).
        scheduler (Scheduler): The scheduler.
        sampling (tuple[Mapping[str, tuple[Satellite, int]], timedelta] | None):
            Each satellite that images with the index of its instrument, and
            the step at which their pointings are sampled, or `None` for given
            angles, whose views are the same in both plans.

    Raises:
        ValueError: If the times are numbers rather than spans of time.
    """
    if "slew_time" not in images.columns:
        return
    given = get_span_seconds(images, "slew_time").to_numpy()

    def get_tolerance(image: _Image, time: pd.Timestamp) -> float:
        imagers, step = sampling
        target = committed.records[image.opportunity].geometry
        return _get_angle_tolerance(*imagers[image.satellite], target, time, step)

    for name, timeline in committed.timelines.items():
        agility = scheduler.agility_of(name)
        previous = None
        for image in timeline:
            view = NADIR_VIEW if previous is None else previous.last
            angle = _get_slew_angle(agility, view, image.first)
            seconds = given[-1 - image.opportunity]
            is_same = abs(seconds - agility.get_slew_time(angle)) <= _SLEW_TOLERANCE
            if not is_same and sampling is not None and np.isfinite(seconds):
                tolerance = get_tolerance(image, image.start)
                if previous is not None:
                    tolerance += get_tolerance(previous, previous.end)
                times = agility.get_slew_time(
                    [max(angle - tolerance, 0.0), angle + tolerance]
                )
                is_same = (
                    min(times) - _SLEW_TOLERANCE
                    <= seconds
                    <= max(times) + _SLEW_TOLERANCE
                )
            if is_same:
                image.slew = (previous, float(seconds))
            previous = image


def check_resources(committed: CommittedImages, scheduler: Scheduler) -> None:
    """
    Checks that the storage and battery of each satellite allow its committed
    images. To the rounding of their slews, a battery allows what they take.

    Args:
        committed (CommittedImages): The committed images.
        scheduler (Scheduler): The scheduler (whose limits may be replaced).

    Raises:
        ValueError: If they do not.
    """
    advice = (
        ": give the downlinks and options of their plan, or leave out those that "
        "are not to be"
    )
    for name, timeline in committed.timelines.items():
        storage = scheduler.storages.get(name)
        if storage is not None and not storage.is_within(timeline):
            raise ValueError(
                f"the committed images do not fit the storage of satellite {name!r}"
                + advice
            )
        battery = scheduler.batteries.get(name)
        if battery is None:
            continue
        most = scheduler.get_charge(timeline, name).discharged.max()
        if most > battery.allowed * (1 + _ENERGY_TOLERANCE):
            raise ValueError(
                f"the battery of satellite {name!r} does not power its committed "
                "images" + advice
            )
        if most > battery.allowed:
            scheduler.batteries[name] = replace(battery, allowed=float(most))
