"""
Schemas of the soundings of catalog configurations: limb scans, radio
occultations, and GNSS reflections.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copy
from collections.abc import Mapping, Sequence
from datetime import datetime, timedelta
from typing import Annotated, Literal

import geopandas as gpd
from pydantic import Field, model_validator

from ..analysis import collect_limb_soundings, collect_occultations, collect_reflections
from ..schemas import (
    LimbSounder,
    OccultationReceiver,
    ReceiverAntenna,
    RecordingYield,
    ReflectometryReceiver,
    Satellite,
    ScanDirection,
    ScanStart as LimbScanStart,
)
from ..schemas.resources import InstrumentPerformance, InstrumentResources
from ._base import CatalogModel, check_provenance
from ._deferred import get_loader
from .specifications import Provenance

# the name of the sounder of a sounding analyzed on its own (see
# `LimbScan.collect_observations`, `Occultation.collect_observations`, and
# `Reflection.collect_observations`)
_SOUNDING_NAME = "Sounding"


class ScanStart(CatalogModel):
    """
    The start of a vertical scan in a limb sounder's cycle of scans.
    """

    offset: float = Field(
        ..., ge=0, description="The time (seconds) from the start of the cycle."
    )
    direction: ScanDirection = Field(
        ..., description="Whether the scan sweeps `upward` or `downward`."
    )


class LimbScan(CatalogModel):
    """
    The vertical scans of a limb sounder, from which its `tatc.schemas.LimbSounder`
    is constructed: scans of the same elevations, in a cycle of scans (one or
    more, such as alternating upward and downward scans) that repeats from the
    start of an analysis. The phase of the cycle, which depends on the
    instrument's clock, is not modeled.
    """

    type: Literal["limb"] = Field("limb", description="The kind of sounding.")
    scan_azimuth: float = Field(
        ...,
        ge=0,
        lt=360,
        description="The viewing azimuth (degrees) from the inertial velocity, in "
        + "the local horizontal plane (0 forward, 90 to the left, toward the orbit "
        + "normal).",
    )
    scan_elevations: tuple[float, ...] = Field(
        ...,
        min_length=2,
        description="The tangent point elevations (meters) of the samples of a scan.",
    )
    scan_duration: float = Field(
        ..., gt=0, description="The time (seconds) to sweep the elevations."
    )
    scans: tuple[ScanStart, ...] = Field(
        ..., min_length=1, description="The starts of the scans of a cycle."
    )
    cycle_period: float = Field(
        ..., gt=0, description="The time (seconds) between starts of the cycle."
    )
    sample_elevation: float = Field(
        ...,
        description="The tangent point elevation (meters) of the representative "
        + "position and time of each scan.",
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value."
    )

    @model_validator(mode="after")
    def _check_scans(self) -> "LimbScan":
        check_provenance(
            set(type(self).model_fields) - {"type", "provenance"}, self.provenance
        )
        # the limb sounder checks its scans (their offsets and sample elevation)
        self.construct_instrument(_SOUNDING_NAME)
        return self

    def construct_instrument(
        self,
        name: str,
        *,
        performance: InstrumentPerformance | None = None,
        resources: InstrumentResources | None = None,
    ) -> LimbSounder:
        """
        Constructs the limb sounder of these scans.

        Args:
            name (str): The instrument's name.
            performance (InstrumentPerformance | None): The instrument's
                performance, if any.
            resources (InstrumentResources | None): The instrument's resources,
                if any.

        Returns:
            LimbSounder: The limb sounder.
        """
        return LimbSounder(
            name=name,
            scan_azimuth=self.scan_azimuth,
            scan_elevations=list(self.scan_elevations),
            scan_duration=timedelta(seconds=self.scan_duration),
            scans=[
                LimbScanStart(
                    offset=timedelta(seconds=scan.offset), direction=scan.direction
                )
                for scan in self.scans
            ],
            cycle_period=timedelta(seconds=self.cycle_period),
            sample_elevation=self.sample_elevation,
            performance=copy.deepcopy(performance),
            resources=copy.deepcopy(resources),
        )

    def get_scan_times(
        self, start: datetime, end: datetime
    ) -> dict[ScanDirection, list[datetime]]:
        """
        Gets the start times of the scans of each direction, in cycles that repeat
        from the start of an analysis until its end (see
        `tatc.schemas.LimbSounder.get_scan_times`).

        Args:
            start (datetime.datetime): The start of the analysis.
            end (datetime.datetime): The end of the analysis.

        Returns:
            dict[ScanDirection, list[datetime.datetime]]: The start times, by
            direction.
        """
        return self.construct_instrument(_SOUNDING_NAME).get_scan_times(start, end)

    def collect_observations(
        self,
        satellites: Satellite | list[Satellite],
        start: datetime,
        end: datetime,
    ) -> gpd.GeoDataFrame:
        """
        Collects the limb sounding observations of scans that repeat from the start
        of an analysis by satellites that carry these scans' limb sounder, in
        place of their instruments (see `tatc.analysis.collect_limb_soundings`).

        Args:
            satellites (Satellite | list[Satellite]): The satellites.
            start (datetime.datetime): The start of the analysis.
            end (datetime.datetime): The end of the analysis.

        Returns:
            geopandas.GeoDataFrame: The observations of the scans, by time.
        """
        sounder = self.construct_instrument(_SOUNDING_NAME)
        return collect_limb_soundings(_carrying(satellites, sounder), start, end).drop(
            columns="instrument"
        )


class _NavigationSounding(CatalogModel):
    """
    The soundings of a receiver of signals of navigation satellites (its
    radio occultations or reflections), with the constellations it tracks.
    """

    constellations: tuple[str, ...] = Field(
        ...,
        min_length=1,
        description="The constellations of transmitters tracked, by the "
        + "identifiers of the catalog's navigation systems (`gps`, `glonass`, "
        + "`galileo`, or `beidou`), whose satellites are the transmitters of an "
        + "analysis (see `get_transmitters`).",
    )

    def get_transmitters(
        self,
        epoch: datetime | None = None,
        *,
        element_sets: Mapping[int, Sequence[str]] | None = None,
    ) -> list[Satellite]:
        """
        Builds the satellites of the constellations tracked, from the catalog's
        navigation systems (see `tatc.catalog.get_transmitters`): their
        planes, with each satellite's node and phase relative to the others,
        at an epoch (such as the start of an analysis), or the orbits of their
        element sets.

        Args:
            epoch (datetime.datetime | None): The epoch of the idealized orbits,
                without element sets.
            element_sets (Mapping[int, Sequence[str]] | None): The lines of the
                element sets of the transmitters, by NORAD catalog number, if
                their orbits are not idealized.

        Returns:
            list[Satellite]: The transmitters.
        """
        return get_loader().get_transmitters(
            self.constellations, epoch, element_sets=element_sets
        )


class Occultation(_NavigationSounding):
    """
    The radio occultations of a receiver of signals of navigation satellites, from
    which its `tatc.schemas.OccultationReceiver` is constructed.
    """

    type: Literal["occultation"] = Field(
        "occultation", description="The kind of sounding."
    )
    max_yaw: float = Field(
        ...,
        gt=0,
        lt=90,
        description="The maximum yaw (degrees) of a transmitter from the "
        + "receiver's velocity or anti-velocity, for a valid occultation.",
    )
    range_elevation: tuple[float, float] = Field(
        ...,
        description="The lower and upper tangent point elevations (meters) of a "
        + "valid occultation.",
    )
    sample_elevation: float = Field(
        ...,
        description="The tangent point elevation (meters, of the straight line, "
        + "without refraction) of the representative position and time.",
    )
    recording_yield: dict[str, RecordingYield] | None = Field(
        default=None,
        description="The shares of the occultations of each constellation "
        + "tracked that the receiver records, of setting and rising occultations "
        + "(see `tatc.schemas.OccultationReceiver.recording_yield`), or `None` "
        + "if not cataloged (every occultation is recorded).",
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "Occultation":
        described = set(type(self).model_fields) - {"type", "provenance"}
        if self.recording_yield is None:
            described.discard("recording_yield")
        check_provenance(described, self.provenance)
        lower, upper = self.range_elevation
        if not lower < self.sample_elevation < upper:
            raise ValueError("the sample elevation is within the range of elevations")
        if self.recording_yield is not None and set(self.recording_yield) != set(
            self.constellations
        ):
            raise ValueError(
                "the recording yield has one of each constellation tracked "
                f"({sorted(self.constellations)}), not {sorted(self.recording_yield)}"
            )
        return self

    def construct_instrument(
        self,
        name: str,
        *,
        performance: InstrumentPerformance | None = None,
        resources: InstrumentResources | None = None,
        recorded: bool = True,
    ) -> OccultationReceiver:
        """
        Constructs the occultation receiver of these occultations.

        Args:
            name (str): The instrument's name.
            performance (InstrumentPerformance | None): The instrument's
                performance, if any.
            resources (InstrumentResources | None): The instrument's resources,
                if any.
            recorded (bool): True, for a receiver with the recording yield (if
                cataloged); False, for one that records every occultation (its
                geometry alone).

        Returns:
            OccultationReceiver: The occultation receiver.
        """
        return OccultationReceiver(
            name=name,
            constellations=list(self.constellations),
            max_yaw=self.max_yaw,
            range_elevation=self.range_elevation,
            sample_elevation=self.sample_elevation,
            recording_yield=(
                copy.deepcopy(self.recording_yield)
                if recorded and self.recording_yield is not None
                else 1
            ),
            performance=copy.deepcopy(performance),
            resources=copy.deepcopy(resources),
        )

    def collect_observations(
        self,
        receivers: Satellite | list[Satellite],
        transmitters: Satellite | list[Satellite],
        start: datetime,
        end: datetime,
        time_step: timedelta = timedelta(seconds=10),
        *,
        recorded: bool = True,
    ) -> gpd.GeoDataFrame:
        """
        Collects the radio occultation observations of satellites that carry this
        receiver, in place of their instruments (see
        `tatc.analysis.collect_occultations`): those it records, with its
        recording yield (if cataloged), or every one.

        Args:
            receivers (Satellite | list[Satellite]): The satellites.
            transmitters (Satellite | list[Satellite]): The satellites of the
                constellations tracked (such as `get_transmitters(start)`, or
                satellites of current element sets).
            start (datetime.datetime): The start of the analysis.
            end (datetime.datetime): The end of the analysis.
            time_step (datetime.timedelta): The time step with which each
                occultation is sampled.
            recorded (bool): True, for the occultations recorded (with the
                recording yield, if cataloged); False, for every occultation.

        Returns:
            geopandas.GeoDataFrame: The occultations.
        """
        receiver = self.construct_instrument(_SOUNDING_NAME, recorded=recorded)
        return collect_occultations(
            _carrying(receivers, receiver),
            transmitters,
            start,
            end,
            time_step=time_step,
        ).drop(columns="instrument")


class Reflection(_NavigationSounding):
    """
    The reflections of navigation satellites' signals tracked by a GNSS
    reflectometry receiver, from which its `tatc.schemas.ReflectometryReceiver`
    is constructed.
    """

    type: Literal["reflectometry"] = Field(
        "reflectometry", description="The kind of sounding."
    )
    antennas: tuple[ReceiverAntenna, ...] = Field(
        ...,
        min_length=1,
        description="The receiving antennas, fixed in the satellite's body "
        + "(see `tatc.schemas.ReceiverAntenna`).",
    )
    max_reflections: int = Field(
        ...,
        ge=1,
        description="The most reflections tracked at once, those of the "
        + "greatest range-corrected gain.",
    )
    min_range_corrected_gain: float = Field(
        ...,
        ge=0,
        description="The least range-corrected gain of a reflection tracked "
        + "(see `tatc.schemas.ReflectometryReceiver`).",
    )
    max_incidence_angle: float = Field(
        ...,
        gt=0,
        le=90,
        description="The largest incidence angle (degrees) of a reflection "
        + "tracked.",
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "Reflection":
        check_provenance(
            set(type(self).model_fields) - {"type", "provenance"}, self.provenance
        )
        # the reflectometry receiver checks its antennas (their names)
        self.construct_instrument(_SOUNDING_NAME)
        return self

    def construct_instrument(
        self,
        name: str,
        *,
        performance: InstrumentPerformance | None = None,
        resources: InstrumentResources | None = None,
        tracked: bool = True,
    ) -> ReflectometryReceiver:
        """
        Constructs the reflectometry receiver of these reflections.

        Args:
            name (str): The instrument's name.
            performance (InstrumentPerformance | None): The instrument's
                performance, if any.
            resources (InstrumentResources | None): The instrument's resources,
                if any.
            tracked (bool): True, for a receiver that tracks its
                `max_reflections`; False, for one that tracks every reflection
                its thresholds allow (its geometry alone).

        Returns:
            ReflectometryReceiver: The reflectometry receiver.
        """
        return ReflectometryReceiver(
            name=name,
            constellations=list(self.constellations),
            antennas=[antenna.model_copy(deep=True) for antenna in self.antennas],
            max_reflections=self.max_reflections if tracked else None,
            min_range_corrected_gain=self.min_range_corrected_gain,
            max_incidence_angle=self.max_incidence_angle,
            performance=copy.deepcopy(performance),
            resources=copy.deepcopy(resources),
        )

    def collect_observations(
        self,
        receivers: Satellite | list[Satellite],
        transmitters: Satellite | list[Satellite],
        start: datetime,
        end: datetime,
        time_step: timedelta = timedelta(seconds=1),
        *,
        tracked: bool = True,
    ) -> gpd.GeoDataFrame:
        """
        Collects the reflections tracked by satellites that carry this receiver,
        in place of their instruments (see `tatc.analysis.collect_reflections`).
        Their attitudes orient the receiver's antennas, such as a roll that an
        operator holds for a time (not cataloged; for example,
        `tatc.schemas.Attitude(velocity_frame="inertial", roll_angle=16)`).

        Args:
            receivers (Satellite | list[Satellite]): The satellites.
            transmitters (Satellite | list[Satellite]): The satellites of the
                constellations tracked (such as `get_transmitters(start)`, or
                satellites of current element sets).
            start (datetime.datetime): The start of the analysis.
            end (datetime.datetime): The end of the analysis.
            time_step (datetime.timedelta): The time step.
            tracked (bool): True, for the reflections tracked (at most
                `max_reflections` at once); False, for every reflection that the
                thresholds allow.

        Returns:
            geopandas.GeoDataFrame: The reflections.
        """
        # pylint: disable=too-many-arguments
        receiver = self.construct_instrument(_SOUNDING_NAME, tracked=tracked)
        return collect_reflections(
            _carrying(receivers, receiver, keep_attitude=True),
            transmitters,
            start,
            end,
            time_step=time_step,
        ).drop(columns="instrument")


AllSoundings = Annotated[
    LimbScan | Occultation | Reflection, Field(discriminator="type")
]


def _carrying(
    satellites: Satellite | Sequence[Satellite],
    sounder: LimbSounder | OccultationReceiver | ReflectometryReceiver,
    keep_attitude: bool = False,
) -> list[Satellite]:
    """
    Gets copies of satellites that carry a sounder in place of their
    instruments, without an attitude (which a limb sounder or occultation
    receiver does not use) unless `keep_attitude` (for a reflectometry
    receiver, whose antennas are fixed in the body).
    """
    if not isinstance(satellites, (list, tuple)):
        satellites = [satellites]
    return [
        satellite.model_copy(
            update={
                "instruments": [sounder],
                **({} if keep_attitude else {"attitude": None}),
            }
        )
        for satellite in satellites
    ]
