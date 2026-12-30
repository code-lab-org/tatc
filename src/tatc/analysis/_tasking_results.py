"""
The results of a schedule of images (see
`tatc.analysis.tasking.schedule_tasks`): the images of the timelines of
satellites as observations, and the attitudes of the satellites over time.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import geopandas as gpd
import pandas as pd
from skyfield.api import wgs84

from .._core.time import to_time
from ..schemas.attitude import Attitude, AttitudeSchedule, TargetAttitude
from ..schemas.surface.point import Point
from ._frames import (
    BOOL,
    DURATION,
    FLOAT,
    OBJECT,
    PLATFORM_ANGLES,
    get_empty_observation_frame,
)
from ._imagers import Opportunities
from ._pointing import NADIR_VIEW, get_slew_angle
from ._timelines import ANGLE_TOLERANCE, Image, Timelines, get_slew_times

_IMAGE_TYPES = {
    **PLATFORM_ANGLES,
    "request": OBJECT,
    "roll": FLOAT,
    "pitch": FLOAT,
    "off_nadir": FLOAT,
    "slew_angle": FLOAT,
    "slew_time": DURATION,
    "volume": FLOAT,
    "failed": BOOL,
}
"""The type of each column of the images of a tasking plan after those of
observations (see `TaskingPlan.observations`)."""


def build_observations(
    timelines: Timelines, opportunities: Opportunities
) -> gpd.GeoDataFrame:
    """
    Builds the observations of the images of the timelines of satellites (see
    `TaskingPlan.observations`), with the `volume` of each and whether it
    `failed`, in order of start.
    """
    rows = []
    for name, timeline in timelines.items():
        if not timeline:
            continue
        imager = opportunities.imagers[name]
        origin = NADIR_VIEW
        for image, slew in zip(timeline, get_slew_times(timeline, imager.agility)):
            opportunity = opportunities.records[image.opportunity]
            epoch = (image.start + (image.end - image.start) / 2).floor("us")
            view = opportunities.get_pointing(image.opportunity).view(epoch)
            target = opportunity.geometry
            track = imager.satellite.get_track(to_time(epoch.to_pydatetime()))
            topos = wgs84.latlon(target.y, target.x, target.z if target.has_z else 0)
            altitude, azimuth, _ = (track - topos.at(track.t)).altaz()
            rows.append(
                {
                    "target_hash": opportunity.target_hash,
                    "geometry": target,
                    "satellite": name,
                    "instrument": imager.instrument.name,
                    "start": image.start,
                    "epoch": epoch,
                    "end": image.end,
                    "platform_alt": float(altitude.degrees),
                    "platform_az": float(azimuth.degrees),
                    "request": image.request,
                    "roll": float(view.angles[0]),
                    "pitch": float(view.angles[1]),
                    "off_nadir": view.off_nadir,
                    "slew_angle": get_slew_angle(imager.agility, origin, image.first),
                    "slew_time": pd.Timedelta(seconds=slew),
                    "volume": image.volume,
                    "failed": image.failed,
                }
            )
            origin = image.last
    empty = get_empty_observation_frame(extra=_IMAGE_TYPES)
    if not rows:
        return empty
    frame = pd.DataFrame(rows, columns=list(empty.columns)).sort_values(
        ["start", "satellite"], kind="stable"
    )
    return gpd.GeoDataFrame(
        frame.reset_index(drop=True), geometry="geometry", crs="EPSG:4326"
    )


def build_attitudes(
    timelines: Timelines, opportunities: Opportunities, start: pd.Timestamp
) -> dict[str, AttitudeSchedule]:
    """
    Builds the attitude of each satellite over time (by name) from its images,
    from the start of the period.
    """
    attitudes = {}
    for name, timeline in timelines.items():
        # given angles are within reach throughout
        reach = 90.0
        if timeline and not opportunities.is_sampled:
            reach = opportunities.imagers[name].reach
        attitudes[name] = _build_attitude(timeline, opportunities, start, reach)
    return attitudes


def _build_attitude(
    timeline: list[Image],
    opportunities: Opportunities,
    start: pd.Timestamp,
    reach: float,
) -> AttitudeSchedule:
    """
    Builds the attitude of a satellite over time: pointing at the target of
    each image during it (within the reach of the body, in degrees from
    nadir), and at nadir, without observing, between them.
    """
    starts, attitudes, observing = [start.to_pydatetime()], [Attitude()], [False]
    for image in timeline:
        target = opportunities.records[image.opportunity].geometry
        point = Point(
            latitude=target.y,
            longitude=target.x,
            elevation=target.z if target.has_z else 0,
        )
        starts.append(image.start.floor("us").to_pydatetime())
        attitudes.append(
            TargetAttitude(
                targets=[point],
                max_off_nadir_angle=min(reach + ANGLE_TOLERANCE, 89.99),
            )
        )
        observing.append(True)
        starts.append(image.end.floor("us").to_pydatetime())
        attitudes.append(Attitude())
        observing.append(False)
    return AttitudeSchedule.from_attitudes(starts, attitudes, observing)
