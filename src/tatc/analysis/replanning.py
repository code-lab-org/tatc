"""
Methods to replan the images of agile satellites as conditions change (see
`tatc.analysis.tasking.schedule_tasks`): the images of an earlier plan that a
new one keeps.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from datetime import datetime, timedelta

import geopandas as gpd
import pandas as pd

from .._core.results import get_spans
from .._core.time import check_aware
from ._tasking_committed import get_releases
from .tasking import TaskingPlan


def select_committed_images(
    plan: TaskingPlan | gpd.GeoDataFrame,
    replan_time: datetime,
    *,
    uplinks: pd.DataFrame | None = None,
    command_delay: timedelta = timedelta(0),
) -> gpd.GeoDataFrame:
    """
    Selects the images of a plan to which its satellites are committed when
    it is replanned: those to which they start to slew before the time to
    replan. With uplinks, a satellite carries out the plan until it receives
    another, at its first uplink contact at or after the time to replan (plus
    a `command_delay`, see `compute_command_times`), and so is committed to its
    images until then (to all of them, without such a contact).

    The new plan keeps them (`committed` images of `schedule_tasks`, with the
    same `replan_time`, uplinks, and delay), and schedules the requests of the
    others again, with any new ones. To hold the plan for longer, such as while
    replanning, give a later time.

    Args:
        plan (TaskingPlan | geopandas.GeoDataFrame): The plan, or its images,
            each with its `satellite` and `start` (and optionally `slew_time`,
            the time of the slew to it, by default none).
        replan_time (datetime.datetime): The time to replan.
        uplinks (pandas.DataFrame | None): The uplink contacts of the
            satellites (see `schedule_tasks`), or `None` for satellites
            commanded at the time to replan.
        command_delay (datetime.timedelta): The time from that to replan to
            when a command may be sent.

    Returns:
        geopandas.GeoDataFrame: The images, with the columns of the plan's.

    Raises:
        ValueError: If the time is not timezone-aware, the images or the
            uplinks lack columns, or the times of slews are numbers rather
            than spans of time.

    Example:
        A plan of a day's images, replanned after 6 hours, of which cloudy ones
        are taken again (see the example of `collect_observations` for the
        other inputs)::

            from datetime import timedelta
            import geopandas as gpd
            from tatc.analysis import schedule_tasks, select_committed_images
            from tatc.schemas import Agility

            requests = gpd.GeoDataFrame(geometry=points, crs="EPSG:4326")
            options = {"agility": Agility(max_rate=1), "dwell": timedelta(seconds=10)}
            plan = schedule_tasks(satellite, requests, start, end, **options)
            replan_time = start + timedelta(hours=6)
            committed = select_committed_images(plan, replan_time)
            committed["failed"] = False  # or True for each cloudy image
            plan = schedule_tasks(
                satellite,
                requests,
                start,
                end,
                committed=committed,
                replan_time=replan_time,
                **options,
            )
    """
    check_aware("replan_time", replan_time)
    images = plan.observations if isinstance(plan, TaskingPlan) else plan
    missing = [c for c in ("satellite", "start") if c not in images.columns]
    if missing:
        raise ValueError(f"the images lack the columns {missing}")
    begins = pd.to_datetime(images["start"], utc=True)
    if "slew_time" in images.columns:
        begins = begins - get_spans(images, "slew_time").fillna(pd.Timedelta(0))
    releases = get_releases(
        list(images["satellite"].unique()), replan_time, uplinks, command_delay
    )
    released = pd.Series(
        [releases[name] for name in images["satellite"]],
        index=images.index,
        dtype="datetime64[ns, UTC]",
    )
    return images[begins < released].reset_index(drop=True)
