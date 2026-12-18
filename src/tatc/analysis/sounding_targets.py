"""
Methods to collect the soundings of limb sounders and radio occultation
receivers as observations of targets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta
from typing import Any

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from shapely import geometry as geo

from ..constants import EARTH_MEAN_RADIUS
from ..schemas import LimbSounder, OccultationReceiver, ReflectometryReceiver, Satellite
from ..utils.geometry import hash_geometry
from .._core.geometry import get_point_coordinates
from .architecture import _split_targets
from ._inputs import check_instrument_index, check_satellites
from .._core.time import check_time_window
from .limb_sampling import collect_limb_soundings
from .ro_sampling import collect_occultations
from ._frames import get_empty_coverage_frame


def _collect_soundings(
    satellite: Satellite,
    start: datetime,
    end: datetime,
    instrument_index: int | None,
    transmitters: Satellite | list[Satellite] | None,
    time_step: timedelta,
) -> pd.DataFrame:
    """
    Collects the soundings of a satellite's sounders (see
    `collect_sounding_observations`): the representative point (`position`)
    and time of each, with its `satellite`, `instrument`, `start`, and `end`.
    """
    # pylint: disable=too-many-positional-arguments
    if instrument_index is None:
        instruments = satellite.instruments
    else:
        instruments = [
            satellite.instruments[check_instrument_index(satellite, instrument_index)]
        ]
    kinds = {
        kind
        for kind in (LimbSounder, OccultationReceiver)
        if any(isinstance(instrument, kind) for instrument in instruments)
    }
    if instrument_index is not None and not kinds:
        instrument = instruments[0]
        if isinstance(instrument, ReflectometryReceiver):
            raise ValueError(
                f"instrument_index {instrument_index} of {satellite.name!r} is the "
                f"ReflectometryReceiver {instrument.name!r}, whose reflections "
                "collect_reflections collects"
            )
        raise ValueError(
            f"instrument_index {instrument_index} of {satellite.name!r} is the "
            f"{type(instrument).__name__} {instrument.name!r}, not a sounder"
        )
    frames = []
    if LimbSounder in kinds:
        frames.append(collect_limb_soundings(satellite, start, end, instrument_index))
    if OccultationReceiver in kinds:
        if transmitters is None:
            raise ValueError(
                f"{satellite.name!r} carries an OccultationReceiver, whose "
                "occultations need transmitters (see tatc.catalog.get_transmitters)"
            )
        frames.append(
            collect_occultations(
                satellite,
                transmitters,
                start,
                end,
                instrument_index,
                time_step=time_step,
            ).rename(columns={"receiver": "satellite"})
        )
    columns = ["satellite", "instrument", "position", "start", "end", "time"]
    frames = [frame[columns] for frame in frames if not frame.empty]
    if not frames:
        return pd.DataFrame(columns=columns)
    return pd.concat(frames, ignore_index=True)


def _get_unit_vectors(longitude: np.ndarray, latitude: np.ndarray) -> np.ndarray:
    """Gets the unit vectors of positions (longitudes and latitudes, degrees)."""
    lon, lat = np.radians(longitude), np.radians(latitude)
    return np.stack(
        [np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], -1
    )


def collect_sounding_observations(
    targets: Any,
    platform: Any,
    start: datetime,
    end: datetime,
    *,
    radius: float,
    transmitters: Satellite | list[Satellite] | None = None,
    instrument_index: int | None = None,
    time_step: timedelta = timedelta(seconds=10),
) -> gpd.GeoDataFrame:
    """
    Collects the soundings of the limb sounders and radio occultation receivers
    that a satellite carries (see `collect_limb_soundings` and
    `collect_occultations`) as observations of points and regions, with the
    columns of the observations of `collect_observations`: a point is observed
    by each sounding whose representative point (its `position`, at the
    sounder's sample elevation) lies within a `radius` of it (a great-circle
    distance, on a sphere of the Earth's mean radius), and a region by each
    sounding whose representative point lies within it. Each observation's
    `epoch` is the sounding's time, its `start` and `end` the sounding's, and
    its `geometry` the point (with its elevation as its z coordinate) or, for
    a region, the sounding's representative point (the part of the region
    observed), with the target's `target_hash`. The angles of the satellite
    seen from a target (`platform_alt` and `platform_az`) are `NaN`, as a
    sounding does not view its targets.

    It is an analysis of one platform for a trade study's observations (see
    `tatc.tradespace.Observations`), called as `analysis(targets, platform,
    start, end)` with its options given by `functools.partial` (for example,
    `partial(collect_sounding_observations, radius=250e3, transmitters=gnss)`),
    so that a study's metrics of revisits and coverage count soundings. A
    platform other than a satellite, or a satellite without sounders, has no
    such observations, nor have reflectometry receivers (see
    `collect_reflections`). The observations of other instruments are collected by
    `collect_platform_observations` (whose `instrument_index` of `None` skips
    sounders), which an analysis may combine with these.

    Args:
        targets (Any): The point(s) and region(s) of interest (see
            `collect_platform_observations`).
        platform (Any): The observing platform.
        start (datetime.datetime): Start of analysis period.
        end (datetime.datetime): End of analysis period.
        radius (float): The distance (meters) from a point within which a
            sounding observes it.
        transmitters (Satellite | list[Satellite] | None): The transmitters of
            radio occultations (see `tatc.catalog.get_transmitters`), needed
            for a satellite that carries an occultation receiver.
        instrument_index (int | None): The index of the sounder on the
            satellite, or `None` for every sounder it carries.
        time_step (datetime.timedelta): The time step with which each
            occultation is sampled.

    Returns:
        geopandas.GeoDataFrame: The observations, sorted by start time.
    """
    if radius <= 0:
        raise ValueError("radius must be positive")
    check_time_window(start, end)
    empty = get_empty_coverage_frame(True)
    if not isinstance(platform, Satellite):
        return empty
    satellite = check_satellites(platform)[0]
    points, regions = _split_targets(targets)
    soundings = _collect_soundings(
        satellite, start, end, instrument_index, transmitters, time_step
    )
    if soundings.empty:
        return empty
    positions = soundings["position"].to_numpy()
    longitude, latitude = shapely.get_x(positions), shapely.get_y(positions)
    from scipy.spatial import cKDTree  # pylint: disable=import-outside-toplevel

    # the soundings within the great-circle radius of a point: within its chord
    tree = cKDTree(_get_unit_vectors(longitude, latitude))
    chord = 2 * np.sin(min(radius / EARTH_MEAN_RADIUS, np.pi) / 2)
    rows = []
    for point in points:
        target = geo.Point(*get_point_coordinates(point))
        near = np.zeros(len(positions), dtype=bool)
        near[tree.query_ball_point(_get_unit_vectors(target.x, target.y), chord)] = True
        rows.append((hash_geometry(target), [target] * int(near.sum()), near))
    for region in regions:
        inside = shapely.contains_xy(region, longitude, latitude)
        rows.append((hash_geometry(region), list(positions[inside]), inside))
    frames = [
        pd.DataFrame(
            {
                "target_hash": target_hash,
                "geometry": geometries,
                "satellite": soundings["satellite"].to_numpy()[selected],
                "instrument": soundings["instrument"].to_numpy()[selected],
                "start": soundings["start"].to_numpy()[selected],
                "epoch": soundings["time"].to_numpy()[selected],
                "end": soundings["end"].to_numpy()[selected],
                "platform_alt": np.nan,
                "platform_az": np.nan,
            }
        )
        for target_hash, geometries, selected in rows
        if selected.any()
    ]
    if not frames:
        return empty
    observations = pd.concat(frames, ignore_index=True)
    for column in ("start", "epoch", "end"):
        observations[column] = pd.to_datetime(observations[column], utc=True)
    return gpd.GeoDataFrame(
        observations.sort_values("start", kind="stable", ignore_index=True),
        geometry="geometry",
        crs="EPSG:4326",
    )
