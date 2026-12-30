"""
The committed images of a schedule of images (see
`tatc.analysis.tasking.schedule_tasks`): those of an earlier plan, which a new
one keeps, as fixed images on the timelines of satellites.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import replace
from datetime import datetime, timedelta
from types import SimpleNamespace
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd

from .._core.geometry import hash_geometries
from .._core.results import get_span_seconds
from .._core.time import to_utc_timestamp
from ._imagers import Imager, Opportunities
from ._inputs import to_geographic
from ._pointing import NADIR_VIEW, get_slew_angle, Pointing
from ._timelines import Image, Timelines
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


def check_committed(
    images: gpd.GeoDataFrame,
    imagers: Mapping[str, Imager],
    period: tuple[pd.Timestamp, pd.Timestamp],
) -> gpd.GeoDataFrame:
    """
    Checks the committed images of a schedule, and gets them in order of
    start, with UTC times and geographic targets.

    Args:
        images (geopandas.GeoDataFrame): The images (see `schedule_tasks`).
        imagers (Mapping[str, Imager]): The satellites that image, by name.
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
            expected = imagers[name].instrument.name
            if instrument != expected:
                raise ValueError(
                    f"committed images by instrument {instrument!r} of satellite "
                    f"{name!r}, which images by {expected!r}"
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


def _get_given_pointing(image: Any, step: timedelta) -> Pointing:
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
    return Pointing.from_samples(image.start, step, *angles)


def build_committed(
    images: gpd.GeoDataFrame,
    opportunities: Opportunities,
    volume_of: Callable[[Any, str, timedelta], float],
) -> Timelines:
    """
    Builds the committed images of the timelines of satellites, each with an
    opportunity of its own (whose label is -1 less its position among them),
    which is added to the others.

    Args:
        images (geopandas.GeoDataFrame): The images (see `check_committed`).
        opportunities (Opportunities): The opportunities (changed).
        volume_of (Callable[[Any, str, timedelta], float]): Gets the volume
            (bits) of the image of a request by a satellite, of a duration,
            for those not given.

    Returns:
        dict[str, list[Image]]: The images of each satellite with any (by
            name), in order.

    Raises:
        ValueError: If opportunities are given with angles, and an image is
            neither within one nor has angles sampled over it.
    """
    timelines: Timelines = {}
    volumes, failed = _get_numbers(images, "volume"), get_failed(images)
    hashes = hash_geometries(images.geometry)
    for k, image in enumerate(images.itertuples(index=False)):
        imager, step = opportunities.imagers[image.satellite], opportunities.step
        within = None
        if opportunities.is_sampled:
            within = _find_opportunity(image, opportunities.frame)
        if not opportunities.is_sampled:
            pointing = Pointing(
                imager.satellite,
                imager.instrument,
                image.geometry,
                image.start,
                image.end,
                step,
            )
        elif within is not None:
            pointing = opportunities.get_pointing(within)
        else:
            pointing = _get_given_pointing(image, step)
        volume = volumes[k]
        if np.isnan(volume):
            volume = volume_of(image.request, image.satellite, image.end - image.start)
        label = -1 - k
        record = SimpleNamespace(
            request=image.request,
            target_hash=hashes[k],
            geometry=image.geometry,
            satellite=image.satellite,
            start=image.start,
            end=image.end,
        )
        opportunities.add(label, record, pointing)
        timelines.setdefault(image.satellite, []).append(
            Image(
                image.request,
                image.satellite,
                label,
                image.start,
                image.end,
                pointing.view(image.start),
                pointing.view(image.end),
                volume=volume,
                fixed=True,
                failed=bool(failed[k]),
            )
        )
    return timelines


def _get_angle_tolerance(
    imager: Imager, target: Any, time: pd.Timestamp, step: timedelta
) -> float:
    """
    Gets the most (degrees) by which the view of a target at a time may differ
    from one interpolated between samples at up to a step apart, as of the
    opportunity of an earlier plan: an eighth of the second difference of the
    angles over the step, doubled as that changes.
    """
    around = Pointing(
        imager.satellite, imager.instrument, target, time - step, time + step, step
    )
    return float(
        sum(np.abs(np.diff(angles, 2)).max() for angles in (around.roll, around.pitch))
        / 4
    )


def keep_slews(
    images: gpd.GeoDataFrame, timelines: Timelines, opportunities: Opportunities
) -> None:
    """
    Keeps the given time of the slew to each committed image, if it is from
    the image before it, rather than that of the new plan's pointings, which
    are sampled at other times than those of the earlier plan (but for given
    angles, whose views are the same in both plans).

    Args:
        images (geopandas.GeoDataFrame): The images (see `check_committed`).
        timelines (dict[str, list[Image]]): Those of each satellite (changed).
        opportunities (Opportunities): The opportunities, with those of the
            images.

    Raises:
        ValueError: If the times are numbers rather than spans of time.
    """
    if "slew_time" not in images.columns:
        return
    given = get_span_seconds(images, "slew_time").to_numpy()

    def get_tolerance(image: Image, time: pd.Timestamp) -> float:
        imager = opportunities.imagers[image.satellite]
        target = opportunities.records[image.opportunity].geometry
        return _get_angle_tolerance(imager, target, time, opportunities.step)

    for name, timeline in timelines.items():
        agility = opportunities.imagers[name].agility
        previous = None
        for image in timeline:
            view = NADIR_VIEW if previous is None else previous.last
            angle = get_slew_angle(agility, view, image.first)
            seconds = given[-1 - image.opportunity]
            is_same = abs(seconds - agility.get_slew_time(angle)) <= _SLEW_TOLERANCE
            if not is_same and not opportunities.is_sampled and np.isfinite(seconds):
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


def check_resources(timelines: Timelines, imagers: Mapping[str, Imager]) -> None:
    """
    Checks that the storage and battery of each satellite allow its committed
    images. To the rounding of their slews, a battery allows what they take.

    Args:
        timelines (dict[str, list[Image]]): The committed images of each
            satellite.
        imagers (Mapping[str, Imager]): The satellites that image, by name
            (the limits of whose batteries may be replaced).

    Raises:
        ValueError: If they do not.
    """
    advice = (
        ": give the downlinks and options of their plan, or leave out those that "
        "are not to be"
    )
    for name, timeline in timelines.items():
        imager = imagers[name]
        if imager.storage is not None and not imager.storage.is_within(timeline):
            raise ValueError(
                f"the committed images do not fit the storage of satellite {name!r}"
                + advice
            )
        battery = imager.battery
        if battery is None:
            continue
        most = imager.get_charge(timeline).discharged.max()
        if most > battery.allowed * (1 + _ENERGY_TOLERANCE):
            raise ValueError(
                f"the battery of satellite {name!r} does not power its committed "
                "images" + advice
            )
        if most > battery.allowed:
            imager.battery = replace(battery, allowed=float(most))
