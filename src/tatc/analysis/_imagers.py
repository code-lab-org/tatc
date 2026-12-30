"""
The satellites that image the requests of a schedule (see
`tatc.analysis.tasking.schedule_tasks`), with what limits the images of each,
and their opportunities to do so.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from datetime import timedelta
from functools import partial
from typing import TYPE_CHECKING, Any, TypeVar

import geopandas as gpd
import numpy as np
import numpy.typing as npt
import pandas as pd

from ..schemas.agility import Agility
from ..schemas.instrument import Instrument
from ..schemas.space import Satellite
from ._pointing import Pointing
from ._timelines import Image, OrbitLimit, Power, Room, get_slew_times

if TYPE_CHECKING:
    from ._tasking_energy import EnergyLimit, EnergyState
    from ._tasking_storage import StorageLimit

_State = TypeVar("_State")


@dataclass
class Imager:
    """
    A satellite that images requests, and what limits its images.

    Attributes:
        satellite (Satellite): The satellite.
        instrument (Instrument): Its instrument that images.
        agility (Agility): Its agility.
        released (pandas.Timestamp | None): The time at which it is released
            from an earlier plan, before which it does not slew to other
            images, or `None` for the start of the period.
        orbit_limit (OrbitLimit | None): The most images in each of its
            orbits, if limited.
        storage (StorageLimit | None): The limit of its storage, if any.
        battery (EnergyLimit | None): The limit of its battery, if any.
    """

    satellite: Satellite
    instrument: Instrument
    agility: Agility
    released: pd.Timestamp | None = None
    orbit_limit: OrbitLimit | None = None
    storage: StorageLimit | None = None
    battery: EnergyLimit | None = None
    _states: dict[str, tuple[list[Image], int, Any]] = field(
        default_factory=dict, repr=False
    )

    @property
    def name(self) -> str:
        """str: The name of the satellite."""
        return self.satellite.name

    @property
    def reach(self) -> float:
        """float: The reach of the body (degrees from nadir)."""
        return self.instrument.field_of_regard / 2

    @property
    def is_shared(self) -> bool:
        """bool: Whether its images share its storage or its battery."""
        return self.storage is not None or self.battery is not None

    def _get_state(
        self, kind: str, timeline: list[Image], compute: Callable[[], _State]
    ) -> _State:
        """
        Gets the state of a kind of limit with a timeline. Keeps that of the
        last timeline, which changes only as images are inserted in it.
        """
        kept = self._states.get(kind)
        if kept is None or kept[0] is not timeline or kept[1] != len(timeline):
            kept = (timeline, len(timeline), compute())
            self._states[kind] = kept
        return kept[2]

    def get_room(self, timeline: list[Image], volume: float, dwell: float) -> Room:
        """
        Gets the first and last times in each gap of a timeline at which the
        storage (of an imager with a limit of it) has room for an image of a
        volume (bits) and dwell time (seconds).
        """
        state = self._get_state(
            "storage", timeline, partial(self.storage.get_state, timeline)
        )
        return self.storage.get_spans(state, volume, dwell)

    def get_charge(self, timeline: list[Image]) -> EnergyState:
        """
        Gets the state of the battery (of an imager with a limit of it) with
        a timeline.
        """
        return self._get_state(
            "battery",
            timeline,
            lambda: self.battery.get_state(
                timeline, get_slew_times(timeline, self.agility)
            ),
        )

    def get_power(self, timeline: list[Image]) -> Power | None:
        """
        Gets whether the battery can power another image than those of a
        timeline, as a function of its times (see `EnergyLimit.can_power`), or
        `None` without a limit.
        """
        if self.battery is None:
            return None
        return partial(self.battery.can_power, self.get_charge(timeline))

    def is_powered(self, timeline: list[Image]) -> bool:
        """Gets whether the battery (if limited) powers a timeline."""
        return self.battery is None or self.battery.is_within(self.get_charge(timeline))

    def get_sharing(
        self, timeline: list[Image], span: tuple[int, int], share: float
    ) -> tuple[list[Image], npt.NDArray]:
        """
        Gets the images of a timeline that share the storage or the battery
        with one during a span (nanoseconds), and what each takes of it: its
        volume, or the time of its slew and dwell. A share (from 0 to 1)
        chooses which, with limits of both.
        """
        if self.battery is None or (self.storage is not None and share < 0.5):
            images = self.storage.get_busy_images(timeline, span)
            return images, np.array([image.volume for image in images]) + 1.0
        images = self.battery.get_busy_images(self.get_charge(timeline), timeline, span)
        return images, np.array(
            [i.slew[1] + (i.end - i.start).total_seconds() for i in images]
        )


class Opportunities:
    """
    The opportunities to image requests, and the pointing of the satellite in
    each.

    Args:
        frame (geopandas.GeoDataFrame): The opportunities (see
            `tatc.analysis.collect_imaging_opportunities`), optionally with
            angles.
        imagers (Mapping[str, Imager]): The satellites that image, by name.
        step (datetime.timedelta): The step at which to sample pointings, or
            at which the given angles are sampled.
    """

    def __init__(
        self,
        frame: gpd.GeoDataFrame,
        imagers: Mapping[str, Imager],
        step: timedelta,
    ):
        self.frame, self.imagers, self.step = frame, imagers, step
        self.is_sampled = {"roll", "pitch"} <= set(frame.columns)
        """bool: Whether the angles are given, which are within reach throughout,
        rather than those of the satellites."""
        # each read as attributes of a record rather than of a pandas row,
        # which is far slower as they are read many times
        self.records: dict[int, Any] = dict(
            zip(frame.index, frame.itertuples(index=False))
        )
        """dict[int, Any]: The fields of each opportunity, by its label."""
        self.by_request: Mapping[Any, Sequence[int]] = frame.groupby(
            "request", sort=False
        ).groups
        """Mapping[Any, Sequence[int]]: The labels of the opportunities of each
        request, in order of start."""
        self._pointings: dict[int, Pointing] = {}

    def add(self, label: int, record: Any, pointing: Pointing) -> None:
        """
        Adds the opportunity of a committed image, which is not among those of
        its request.
        """
        self.records[label] = record
        self._pointings[label] = pointing

    def get_pointing(self, label: int) -> Pointing:
        """
        Gets the pointing in an opportunity (by label), computed once.
        """
        if label not in self._pointings:
            record = self.records[label]
            if self.is_sampled:
                pointing = Pointing.from_samples(
                    record.start,
                    self.step,
                    record.roll,
                    record.pitch,
                    getattr(record, "yaw", None),
                )
            else:
                imager = self.imagers[record.satellite]
                pointing = Pointing(
                    imager.satellite,
                    imager.instrument,
                    record.geometry,
                    record.start,
                    record.end,
                    self.step,
                )
            self._pointings[label] = pointing
        return self._pointings[label]
