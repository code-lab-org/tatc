"""
Object schemas for catalog entries of validated instruments, and the payloads
built from them. The schemas of their validation records are in
`tatc.catalog.records`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copy
import functools
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from datetime import date, datetime, time, timedelta, timezone
from typing import TYPE_CHECKING, Annotated, Any, Literal

import geopandas as gpd
import numpy as np
from pydantic import ConfigDict, Field, model_validator

from .._core.time import check_aware
from .._core.warnings import warn
from ..analysis import (
    collect_limb_soundings,
    collect_occultations,
    collect_reflections,
)
from ..schemas import (
    Attitude,
    AttitudeSchedule,
    ConicalInstrument,
    GlintAttitude,
    InSituInstrument,
    Instrument,
    LimbSounder,
    OccultationReceiver,
    RecordingYield,
    PointedInstrument,
    ReceiverAntenna,
    ReflectometryReceiver,
    Satellite,
    ScanDirection,
    TargetAttitude,
)
from ..schemas import ScanStart as LimbScanStart
from ..schemas.communication import (
    Receiver,
    RelayCommunications,
    SpacecraftCommunications,
    StationCommunications,
    Transmitter,
)
from ..schemas.orbit import AllOrbits
from ..schemas.resources import (
    InstrumentPerformance,
    InstrumentResources,
    SpacecraftResources,
)
from ..schemas.space.base import AllAttitudes
from ..utils import (
    VelocityFrame,
    compute_along_track_field_of_view,
    compute_ascending_argument_of_latitude,
    compute_subsolar_latitude,
)
from .records import (
    Period,
    ValidationRecord,
    _CatalogModel,
    _get_days_apart,
    _get_digest,
)
from .standard import (
    EntryValidation,
    Grade,
    InstrumentClass,
    _TieredEntry,
    evaluate_entry,
    get_gates,
    serves,
)

if TYPE_CHECKING:
    from .system_schemas import Spacecraft

# the instrument schemas, by their `type`
_INSTRUMENT_CLASSES: dict[str, type[Instrument]] = {
    cls.model_fields["type"].default: cls
    for cls in (Instrument, PointedInstrument, ConicalInstrument, InSituInstrument)
}
_TAILORED = {"tailor": "time_step"}
_TAILORED_FIELD = "along_track_field_of_view"
# the provenance of parameters whose origin is the same in every configuration
_DEFAULT_PROVENANCE = {
    _TAILORED_FIELD: {
        "kind": "derived",
        "source": "compute_along_track_field_of_view, from the orbit and time step",
    },
    "is_swept": {
        "kind": "derived",
        "source": "Models the view as sweeping along track, so that its swaths are "
        "the strips its cross-track line sweeps, as observations of points do",
    },
}
# the kind of sounding of the classes of sounders, by class
_SOUNDING_TYPES = {
    InstrumentClass.LIMB: "limb",
    InstrumentClass.OCCULTATION: "occultation",
    InstrumentClass.REFLECTOMETRY: "reflectometry",
}
# the name of the sounder of a sounding analyzed on its own (see
# `LimbScan.collect_observations`, `Occultation.collect_observations`, and
# `Reflection.collect_observations`)
_SOUNDING_NAME = "Sounding"
# the attitudes that a configuration may give, by their `type`
_ATTITUDE_TYPES = {
    "attitude": Attitude,
    "glint": GlintAttitude,
    "target": TargetAttitude,
}


def _loader() -> Any:
    """
    Gets the catalog's loader, which finds the entries, systems, and spacecraft
    that others name; deferred, as the loader imports the schemas.
    """
    # pylint: disable-next=import-outside-toplevel,cyclic-import
    from . import loader

    return loader


class Provenance(_CatalogModel):
    """
    The origin of a parameter value.
    """

    kind: Literal["nominal", "measured", "derived", "placeholder"] = Field(
        ...,
        description="Origin of the value: `nominal`, a published specification; "
        + "`measured`, fitted to reference data; `derived`, computed from other "
        + "values; or `placeholder`, without physical meaning.",
    )
    source: str = Field(..., description="Where the value comes from.")
    platforms: tuple[str, ...] | None = Field(
        default=None,
        min_length=1,
        description="The platforms to whose data a measured value was fitted.",
    )
    period: Period | None = Field(
        default=None,
        description="The period of the data to which a measured value was fitted, "
        + "from which the gap to the data of its tests is computed.",
    )

    @model_validator(mode="after")
    def _check_measured(self) -> "Provenance":
        if self.kind == "measured" and (self.platforms is None or self.period is None):
            raise ValueError("a measured value needs its platforms and period")
        return self


def _check_provenance(described: set[str], provenance: dict[str, Any]) -> None:
    """
    Checks that each value has a provenance.
    """
    if described != set(provenance):
        raise ValueError(
            "each value needs provenance: "
            f"{sorted(described.symmetric_difference(provenance))}"
        )


def _check_sourced(model: Any, paired: Mapping[str, str] | None = None) -> set[str]:
    """
    Checks that a model of sourced values gives at least one value and a
    provenance for each value given (and only those), and that each value
    given of `paired` gives the value it is paired with (such as its exponent).
    A value set to `None` (as a model dumped with its defaults gives it) is not
    given. Returns the names of the values given.
    """
    given = {
        name
        for name in model.model_fields_set - {"provenance"}
        if getattr(model, name) is not None
    }
    if not given:
        raise ValueError("sourced values need at least one value")
    _check_provenance(given, model.provenance)
    for value, partner in (paired or {}).items():
        if value in given and partner not in given:
            raise ValueError(f"{value} needs its {partner}")
    return given


def _to_core(model: Any, core: type[Any]) -> Any:
    """
    Gets the core model of a model of sourced values, without its provenance.
    """
    return core(**model.model_dump(exclude={"provenance"}, exclude_unset=True))


class PerformanceSpecification(InstrumentPerformance):
    """
    The nominal performance of an instrument (see
    `tatc.schemas.InstrumentPerformance`), with the origin of each value given.
    A ground sample distance or signal-to-noise ratio needs its exponent.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value given, by its field."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "PerformanceSpecification":
        given = _check_sourced(
            self,
            {
                "ground_sample_distance": "ground_sample_distance_exponent",
                "ground_sample_distance_exponent": "ground_sample_distance",
                "signal_to_noise_ratio": "signal_to_noise_exponent",
            },
        )
        if given == {"reference_altitude"}:
            raise ValueError(
                "a performance needs a ground sample distance, a signal-to-noise "
                "ratio, or the exponent of the scaling of noise"
            )
        return self

    def to_performance(self) -> InstrumentPerformance:
        """
        Gets the performance without its provenance.

        Returns:
            InstrumentPerformance: The performance.
        """
        return _to_core(self, InstrumentPerformance)


class ResourceSpecification(InstrumentResources):
    """
    The resources of an instrument (see `tatc.schemas.InstrumentResources`),
    with the origin of each value given.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value given, by its field."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "ResourceSpecification":
        _check_sourced(self)
        return self

    def to_resources(self) -> InstrumentResources:
        """
        Gets the resources without their provenance.

        Returns:
            InstrumentResources: The resources.
        """
        return _to_core(self, InstrumentResources)


class SpacecraftResourceSpecification(SpacecraftResources):
    """
    The resources of a spacecraft (see `tatc.schemas.SpacecraftResources`),
    with the origin of each value given.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value given, by its field."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "SpacecraftResourceSpecification":
        _check_sourced(self)
        return self

    def to_resources(self) -> SpacecraftResources:
        """
        Gets the resources without their provenance.

        Returns:
            SpacecraftResources: The resources.
        """
        return _to_core(self, SpacecraftResources)


def _check_described(
    model: Any, sourced: tuple[str, ...] | None = None, exempt: tuple[str, ...] = ()
) -> None:
    """
    Checks that a model gives a provenance for each value given (and only
    those) of the `sourced` fields (by default, every field other than its
    provenance and the `exempt` fields, which describe rather than measure),
    other than values at their defaults.
    """
    names = (
        sourced
        if sourced is not None
        else tuple(n for n in type(model).model_fields if n not in exempt)
    )
    fields = type(model).model_fields
    # (a value at its default, as a model dumped with its defaults gives it,
    # is not given)
    given = {
        name
        for name in model.model_fields_set & set(names)
        if name != "provenance"
        and getattr(model, name) is not None
        and getattr(model, name) != fields[name].default
    }
    _check_provenance(given, model.provenance)


class TransmitterSpecification(Transmitter):
    """
    A transmitter of a spacecraft (see `tatc.schemas.Transmitter`), with the
    origin of each value given (other than its name and link).
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value given, by its field."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "TransmitterSpecification":
        _check_described(self, exempt=("type", "name", "link", "provenance"))
        return self

    def to_transmitter(self) -> Transmitter:
        """
        Gets the transmitter without its provenance.

        Returns:
            Transmitter: The transmitter.
        """
        return _to_core(self, Transmitter)


class ReceiverSpecification(Receiver):
    """
    A receiver of a ground station or relay (see `tatc.schemas.Receiver`),
    with the origin of each value given.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value given, by its field."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "ReceiverSpecification":
        _check_described(self, exempt=("type", "provenance"))
        return self

    def to_receiver(self) -> Receiver:
        """
        Gets the receiver without its provenance.

        Returns:
            Receiver: The receiver.
        """
        return _to_core(self, Receiver)


class SpacecraftCommunicationsSpecification(_CatalogModel):
    """
    The transmitters of a spacecraft and when it downlinks the data it
    observes during a contact (see `tatc.schemas.SpacecraftCommunications`),
    with the origin of each value: at least one of them. The data it
    generates is that of the instruments it carries (see
    `tatc.analysis.get_generation_rate`).
    """

    transmitters: tuple[TransmitterSpecification, ...] = Field(
        (), description="The transmitters, if known."
    )
    during_contact: Literal["next", "end", "immediate"] | None = Field(
        default=None,
        description="When the spacecraft downlinks the data it observes "
        + "during a contact (see "
        + "`tatc.schemas.SpacecraftCommunications.during_contact`), if known.",
    )
    provenance: dict[str, Provenance] = Field(
        {}, description="The origin of `during_contact`, if given."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "SpacecraftCommunicationsSpecification":
        if not self.transmitters and self.during_contact is None:
            raise ValueError("give the transmitters, during_contact, or both")
        _check_provenance(
            {"during_contact"} if self.during_contact is not None else set(),
            self.provenance,
        )
        return self

    def to_communications(self) -> SpacecraftCommunications:
        """
        Gets the communications without their provenance.

        Returns:
            SpacecraftCommunications: The communications.
        """
        return SpacecraftCommunications(
            transmitters=[t.to_transmitter() for t in self.transmitters],
            **(
                {}
                if self.during_contact is None
                else {"during_contact": self.during_contact}
            ),
        )


class StationCommunicationsSpecification(_CatalogModel):
    """
    The antennas and receivers of a ground station (see
    `tatc.schemas.StationCommunications`), with the origin of each value.
    """

    antennas: int = Field(
        ..., gt=0, description="The number of antennas of the station."
    )
    receivers: tuple[ReceiverSpecification, ...] = Field(
        (), description="The receivers, at most one per band."
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of the number of antennas."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "StationCommunicationsSpecification":
        _check_described(self, sourced=("antennas",))
        self.to_communications()  # (one receiver per band)
        return self

    def to_communications(self) -> StationCommunications:
        """
        Gets the communications without their provenance.

        Returns:
            StationCommunications: The communications.
        """
        return StationCommunications(
            antennas=self.antennas,
            receivers=[r.to_receiver() for r in self.receivers],
        )


class RelayServiceSpecification(_CatalogModel):
    """
    A service of a data relay (see `tatc.schemas.RelayCommunications`): the
    number of antennas of each relay satellite that provide it, the receivers
    of its return link, and the rate at which each relay satellite forwards
    its data to the ground, with the origin of each value.
    """

    description: str | None = Field(None, description="What the service is.")
    antennas: int = Field(
        ..., gt=0, description="The number of antennas of each relay satellite."
    )
    receivers: tuple[ReceiverSpecification, ...] = Field(
        (), description="The receivers of the return link, at most one per band."
    )
    feeder_rate: float | None = Field(
        None,
        gt=0,
        description="The rate (bits per second) at which each relay satellite "
        + "forwards the service's data to the ground, if known.",
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of the number of antennas and feeder rate."
    )

    @model_validator(mode="after")
    def _check_values(self) -> "RelayServiceSpecification":
        _check_described(self, sourced=("antennas", "feeder_rate"))
        self.to_communications()  # (one receiver per band)
        return self

    def to_communications(self) -> RelayCommunications:
        """
        Gets the communications of the relay without their provenance.

        Returns:
            RelayCommunications: The communications.
        """
        return RelayCommunications(
            antennas=self.antennas,
            receivers=[r.to_receiver() for r in self.receivers],
            feeder_rate=self.feeder_rate,
        )


class InstrumentSpecification(_CatalogModel):
    """
    The class and parameters of an instrument, from which objects are constructed.
    The provenance of an along-track field of view tailored to the time step and
    of `is_swept` may be omitted, as it is the same in every configuration.
    """

    type: str = Field(
        ...,
        description="The instrument class: `instrument`, `pointed`, `conical`, or "
        + "`in_situ` (the `type` of its schema).",
    )
    parameters: dict[str, Any] = Field(..., description="The instrument's fields.")
    provenance: dict[str, Provenance] = Field(
        default_factory=dict,
        description="The origin of each parameter, except for its name.",
    )

    @model_validator(mode="before")
    @classmethod
    def _add_default_provenance(cls, data: Any) -> Any:
        if not isinstance(data, dict) or not isinstance(data.get("parameters"), dict):
            return data
        parameters, provenance = data["parameters"], dict(data.get("provenance", {}))
        for field, default in _DEFAULT_PROVENANCE.items():
            applies = (
                parameters.get(field) == _TAILORED
                if field == _TAILORED_FIELD
                else field in parameters
            )
            if applies and field not in provenance:
                provenance[field] = default
        return {**data, "provenance": provenance}

    @model_validator(mode="after")
    def _check_parameters(self) -> "InstrumentSpecification":
        if self.type not in _INSTRUMENT_CLASSES:
            raise ValueError(
                f"unknown instrument type {self.type!r}: {sorted(_INSTRUMENT_CLASSES)}"
            )
        fields = set(_INSTRUMENT_CLASSES[self.type].model_fields) - {"type"}
        sourced = {"performance", "resources"} & set(self.parameters)
        if sourced:
            raise ValueError(
                f"{sorted(sourced)} belong to the entry or the configuration, "
                "with their provenance, not to an instrument's parameters"
            )
        if "velocity_frame" in self.parameters:
            raise ValueError(
                "velocity_frame belongs to the configuration, as it sets the "
                "attitude of the space system"
            )
        unknown = set(self.parameters) - fields
        if unknown:
            raise ValueError(f"unknown {self.type} parameters: {sorted(unknown)}")
        _check_provenance(set(self.parameters) - {"name"}, self.provenance)
        if "name" not in self.parameters:
            raise ValueError("an instrument specification needs a name")
        if (
            self.type == "pointed"
            and self.is_tailored
            and not self.parameters.get("is_swept")
        ):
            raise ValueError(
                "a pointed instrument whose along-track field of view is tailored "
                "to a time step must be swept (is_swept), so that its swaths are "
                "the strips its cross-track line sweeps rather than its view "
                "tailored to the time step"
            )
        # constructing an example checks the values of the parameters
        self.construct_instrument(1.0)
        return self

    @property
    def is_tailored(self) -> bool:
        """
        Whether the along-track field of view is tailored to a time step.
        """
        return self.parameters.get(_TAILORED_FIELD) == _TAILORED

    def construct_instrument(
        self,
        tailored_field_of_view: float | None,
        *,
        performance: InstrumentPerformance | None = None,
        resources: InstrumentResources | None = None,
    ) -> Instrument:
        """
        Constructs a new instrument that shares no state with this specification.

        Args:
            tailored_field_of_view (float | None): The along-track field of view
                (degrees), if this specification tailors it to a time step.
            performance (InstrumentPerformance | None): The instrument's
                performance, if any.
            resources (InstrumentResources | None): The instrument's resources,
                if any.

        Returns:
            Instrument: The instrument.
        """
        parameters = copy.deepcopy(self.parameters)
        if self.is_tailored:
            parameters[_TAILORED_FIELD] = tailored_field_of_view
        return _INSTRUMENT_CLASSES[self.type](
            **parameters,
            performance=copy.deepcopy(performance),
            resources=copy.deepcopy(resources),
        )


@functools.lru_cache(maxsize=4096)
def _get_noon_subsolar_latitude(day: date) -> float:
    """
    Gets the subsolar latitude (degrees) at noon (UTC) of a day.
    """
    return compute_subsolar_latitude(
        datetime.combine(day, time(12), tzinfo=timezone.utc)
    )


class TiltSchedule(_CatalogModel):
    """
    A pitch of the body that changes between aft and fore twice an orbit, on a
    schedule that depends on the day, as OCI's tilt does to avoid sun glint. After
    the ascending node, the pitch changes from aft to fore where the satellite's
    geodetic latitude reaches the subsolar latitude at noon (UTC) of the day plus an
    offset that alternates with the parity of the day of the year (UTC); it changes
    back at a fixed argument of latitude. Each change is linear over an arc of the
    orbit, within an interval in which the instruments do not observe.
    """

    fore_pitch_angle: float = Field(
        ..., ge=-90, le=90, description="The pitch angle (degrees) of the fore tilt."
    )
    aft_pitch_angle: float = Field(
        ..., ge=-90, le=90, description="The pitch angle (degrees) of the aft tilt."
    )
    odd_day_offset: float = Field(
        ...,
        ge=-45,
        le=45,
        description="On days of odd day of the year, the latitude (degrees) of the "
        + "change to fore, from the subsolar latitude.",
    )
    even_day_offset: float = Field(
        ...,
        ge=-45,
        le=45,
        description="On days of even day of the year, the latitude (degrees) of the "
        + "change to fore, from the subsolar latitude.",
    )
    transition: float = Field(
        ...,
        gt=0,
        lt=90,
        description="The arc of argument of latitude (degrees) over which each "
        + "change is linear.",
    )
    return_argument_of_latitude: float = Field(
        ...,
        ge=90,
        le=270,
        description="The argument of latitude (degrees) of the middle of the "
        + "change back to aft.",
    )
    blind_before: float = Field(
        ...,
        ge=0,
        le=600,
        description="The time (seconds) before the middle of each change from "
        + "which the instruments do not observe.",
    )
    blind_after: float = Field(
        ...,
        ge=0,
        le=600,
        description="The time (seconds) after the middle of each change at which "
        + "the instruments observe again.",
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value."
    )

    @model_validator(mode="after")
    def _check_provenance(self) -> "TiltSchedule":
        _check_provenance(
            set(type(self).model_fields) - {"provenance"}, self.provenance
        )
        return self

    def get_switch_latitude(self, day: date) -> float:
        """
        Gets the geodetic latitude (degrees) at which the pitch changes from aft to
        fore on a day.

        Args:
            day (datetime.date): The day (UTC).

        Returns:
            float: The latitude (degrees).
        """
        offset = (
            self.odd_day_offset
            if day.timetuple().tm_yday % 2 == 1
            else self.even_day_offset
        )
        return _get_noon_subsolar_latitude(day) + offset

    def get_pitch_angle_profile(
        self, day: date, orbit: AllOrbits
    ) -> list[tuple[float, float]]:
        """
        Gets the pitch angle profile of a day, as (argument of latitude, pitch angle)
        pairs.

        Args:
            day (datetime.date): The day (UTC).
            orbit (AllOrbits): The orbit.

        Returns:
            list[tuple[float, float]]: The profile.
        """
        switch = self._get_switch_argument_of_latitude(day, orbit)
        half = self.transition / 2
        back = self.return_argument_of_latitude
        return sorted(
            (float(np.mod(argument, 360)), angle)
            for argument, angle in (
                (switch - half, self.aft_pitch_angle),
                (switch + half, self.fore_pitch_angle),
                (back - half, self.fore_pitch_angle),
                (back + half, self.aft_pitch_angle),
            )
        )

    def get_blind_intervals(
        self, day: date, orbit: AllOrbits
    ) -> list[tuple[float, float]] | None:
        """
        Gets the intervals of argument of latitude (degrees) of a day in which the
        instruments do not observe, around each change, at the orbit's mean rate.

        Args:
            day (datetime.date): The day (UTC).
            orbit (AllOrbits): The orbit.

        Returns:
            list[tuple[float, float]] | None: The (start, end) pairs, or `None` if
                the instruments always observe.
        """
        if self.blind_before + self.blind_after == 0:
            return None
        rate = 360 / orbit.get_orbit_period().total_seconds()
        return sorted(
            (
                float(np.mod(middle - self.blind_before * rate, 360)),
                float(np.mod(middle + self.blind_after * rate, 360)),
            )
            for middle in (
                self._get_switch_argument_of_latitude(day, orbit),
                self.return_argument_of_latitude,
            )
        )

    def _get_switch_argument_of_latitude(self, day: date, orbit: AllOrbits) -> float:
        """
        Gets the argument of latitude (degrees) of the middle of the change from aft
        to fore on a day.
        """
        return compute_ascending_argument_of_latitude(
            self.get_switch_latitude(day),
            orbit.get_mean_altitude(),
            orbit.get_inclination(),
        )

    def build_schedule(
        self,
        orbit: AllOrbits,
        start: datetime,
        end: datetime,
        velocity_frame: VelocityFrame,
        attitude: dict[str, Any],
    ) -> AttitudeSchedule:
        """
        Builds a schedule of attitudes, one for each day (UTC) from the start to the
        end of an analysis.

        Args:
            orbit (AllOrbits): The orbit.
            start (datetime.datetime): The start of the analysis (timezone-aware).
            end (datetime.datetime): The end of the analysis (timezone-aware).
            velocity_frame (VelocityFrame): The velocity frame of the attitude.
            attitude (dict[str, Any]): Other fields of the attitude.

        Returns:
            AttitudeSchedule: The schedule.

        Raises:
            ValueError: If the start or end is not timezone-aware, or the end
                precedes the start.
        """
        check_aware("start", start)
        check_aware("end", end)
        first, last = (t.astimezone(timezone.utc).date() for t in (start, end))
        if end < start:
            raise ValueError("the end of the analysis precedes its start")
        days = [first + timedelta(days=i) for i in range((last - first).days + 1)]
        return AttitudeSchedule.from_attitudes(
            [datetime.combine(day, time(0), tzinfo=timezone.utc) for day in days],
            [
                Attitude(
                    velocity_frame=velocity_frame,
                    pitch_angle_profile=self.get_pitch_angle_profile(day, orbit),
                    blind_intervals=self.get_blind_intervals(day, orbit),
                    **copy.deepcopy(attitude),
                )
                for day in days
            ],
        )


class ScanStart(_CatalogModel):
    """
    The start of a vertical scan in a limb sounder's cycle of scans.
    """

    offset: float = Field(
        ..., ge=0, description="The time (seconds) from the start of the cycle."
    )
    direction: ScanDirection = Field(
        ..., description="Whether the scan sweeps `upward` or `downward`."
    )


class LimbScan(_CatalogModel):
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
        _check_provenance(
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


class _NavigationSounding(_CatalogModel):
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
        return _loader().get_transmitters(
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
        _check_provenance(described, self.provenance)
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
        _check_provenance(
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


class Configuration(_CatalogModel):
    """
    A way of modeling an instrument for a use, as it was validated: instruments
    whose views are analyzed, or a sounding (of a limb sounder, radio
    occultation receiver, or reflectometry receiver), from which its sounder is
    constructed.
    """

    grade: Grade = Field(..., description="The use for which it is validated.")
    description: str = Field(..., description="What the configuration represents.")
    platforms: tuple[str, ...] = Field(
        ..., min_length=1, description="The platforms on which it was tested."
    )
    velocity_frame: VelocityFrame = Field(
        ..., description="The velocity frame of the attitude of the space system."
    )
    attitude: dict[str, Any] = Field(
        default_factory=dict,
        description="Other fields of the attitude of the space system: that of "
        + "its body, which every instrument it carries shares, so that "
        + "configurations carried together (see `build_payload`) must have the "
        + "same. Angles that orient one instrument on the body, such as the yaw "
        + "of its scan line, are its instrument's parameters (`yaw_angle`, "
        + "`roll_angle`, and `pitch_angle` of a pointed instrument).",
    )
    tilt_schedule: TiltSchedule | None = Field(
        default=None,
        description="A pitch of the body that changes by day, from which a "
        + "schedule of attitudes is built for the period of an analysis.",
    )
    instruments: tuple[InstrumentSpecification, ...] = Field(
        default=(), description="The instruments, unless a sounding is analyzed."
    )
    sounding: AllSoundings | None = Field(
        default=None,
        description="The sounding of a limb sounder, radio occultation receiver, "
        + "or reflectometry receiver, from which its sounder "
        + "(`tatc.schemas.LimbSounder`, `tatc.schemas.OccultationReceiver`, or "
        + "`tatc.schemas.ReflectometryReceiver`) is constructed, instead of "
        + "instruments whose views are analyzed.",
    )
    instrument_index: int = Field(
        default=0,
        ge=0,
        description="The index of the instrument to analyze by default, of "
        + "`alternatives`.",
    )
    grouping: Literal["union", "alternatives"] | None = Field(
        default=None,
        description="How multiple instruments relate: `union`, parts of one "
        + "view that are analyzed together; or `alternatives`, separately valid "
        + "views that are analyzed one at a time. Only for multiple instruments.",
    )
    limitations: tuple[str, ...] = Field(
        default=(), description="What this configuration does not represent."
    )
    performance: PerformanceSpecification | None = Field(
        default=None,
        description="The instrument's performance in this configuration, if it "
        + "differs from the entry's (such as the resolution of a mode of a "
        + "synthetic aperture radar), which it replaces. It is not part of the "
        + "digest.",
    )
    resources: ResourceSpecification | None = Field(
        default=None,
        description="The instrument's resources in this configuration, if they "
        + "differ from the entry's, which they replace. They are not part of "
        + "the digest.",
    )

    @model_validator(mode="after")
    def _check_instruments(self) -> "Configuration":
        if self.sounding is not None:
            if self.instruments or self.attitude or self.tilt_schedule is not None:
                raise ValueError(
                    "a sounding is analyzed without instruments or an attitude"
                )
            if self.velocity_frame != VelocityFrame.INERTIAL:
                raise ValueError(
                    "a sounding's azimuths are measured from the inertial velocity, "
                    "so its velocity_frame is inertial"
                )
            if self.instrument_index or self.grouping is not None:
                raise ValueError("a sounding has no instrument_index or grouping")
            return self
        if not self.instruments:
            raise ValueError("a configuration needs instruments or a sounding")
        names = [i.parameters["name"] for i in self.instruments]
        if len(set(names)) != len(names):
            # compute_sample_sizes finds instruments by name
            raise ValueError(f"instrument names must be unique: {names}")
        if self.instrument_index >= len(self.instruments):
            raise ValueError("instrument_index is out of range")
        if self.instrument_index and self.grouping != "alternatives":
            raise ValueError("only alternatives have an instrument_index")
        if (self.grouping is None) != (len(self.instruments) == 1):
            raise ValueError("multiple instruments, and only they, need a grouping")
        self._check_attitude()
        return self

    def _check_attitude(self) -> None:
        """
        Checks the fields of the attitude, whose schemas ignore unknown fields.
        """
        kind = self.attitude.get("type", "attitude")
        if kind not in _ATTITUDE_TYPES:
            raise ValueError(
                f"unknown attitude type {kind!r}: {sorted(_ATTITUDE_TYPES)}"
            )
        if "velocity_frame" in self.attitude:
            raise ValueError("velocity_frame belongs to the configuration")
        unknown = set(self.attitude) - set(_ATTITUDE_TYPES[kind].model_fields)
        if unknown:
            raise ValueError(
                f"unknown fields of an attitude of type {kind!r}: {sorted(unknown)}"
            )
        if self.tilt_schedule is not None:
            if kind != "attitude":
                raise ValueError(f"a {kind} attitude has no tilt schedule")
            if {"pitch_angle", "pitch_angle_profile", "blind_intervals"} & set(
                self.attitude
            ):
                raise ValueError(
                    "a tilt schedule sets the pitch and blind intervals of the attitude"
                )
        self.make_attitude()  # (checks the values of the fields)

    def make_attitude(self) -> Attitude | GlintAttitude | TargetAttitude:
        """
        Makes the attitude of the configuration: of the type its `type` names
        (`attitude` by default, `glint`, or `target`), in its velocity frame.

        Returns:
            Attitude | GlintAttitude | TargetAttitude: The attitude.
        """
        fields = copy.deepcopy(self.attitude)
        kind = _ATTITUDE_TYPES[fields.pop("type", "attitude")]
        return kind(velocity_frame=self.velocity_frame, **fields)

    def _get_measured(self) -> list[Provenance]:
        """
        Gets the provenance of the values fitted to reference data.
        """
        provenances = [
            provenance
            for instrument in self.instruments
            for provenance in instrument.provenance.values()
        ]
        if self.tilt_schedule is not None:
            provenances += list(self.tilt_schedule.provenance.values())
        if self.sounding is not None:
            provenances += list(self.sounding.provenance.values())
        return [
            provenance for provenance in provenances if provenance.kind == "measured"
        ]

    def get_holdout_gap(
        self, period: str, platform_periods: Mapping[str, str] | None = None
    ) -> int | None:
        """
        Gets the days between the data to which values were fitted and the data
        of a test: between the nearest days of the periods. An instrument's
        fitted values apply on every platform, so the period of the test (of
        every platform's data) is compared with them.

        Args:
            period (str): The period of the data of the test (see `Period`).
            platform_periods (Mapping[str, str] | None): The period of each
                platform's data, if they differ (within `period`), which does
                not change the gap.

        Returns:
            int | None: The days, or `None` if no value was fitted.
        """
        del platform_periods
        measured = self._get_measured()
        if not measured:
            return None
        return min(_get_days_apart(p.period, period) for p in measured)

    @property
    def digest(self) -> str:
        """
        A digest of the values that affect analysis results, with which a
        validation record identifies the configuration it tested.
        """
        content = {
            "velocity_frame": self.velocity_frame.value,
            "attitude": self.attitude,
            "instruments": [
                {"type": i.type, "parameters": i.parameters} for i in self.instruments
            ],
        }
        if self.tilt_schedule is not None:
            # keyed as when the field was named `attitude_schedule`, so that the
            # digests of the records stay those of the configurations they tested
            content["attitude_schedule"] = self.tilt_schedule.model_dump(
                mode="json", exclude={"provenance"}
            )
        if self.sounding is not None:
            # a recording yield that is not cataloged leaves the digest as before
            # the field existed
            content["sounding"] = self.sounding.model_dump(
                mode="json",
                exclude={"provenance"}
                | (
                    {"recording_yield"}
                    if getattr(self.sounding, "recording_yield", None) is None
                    else set()
                ),
            )
        return _get_digest(content)

    def construct_instruments(
        self,
        name: str,
        tailored_field_of_view: float | None,
        *,
        performance: InstrumentPerformance | None = None,
        resources: InstrumentResources | None = None,
    ) -> list[Instrument]:
        """
        Constructs the instruments of this configuration: its sounder, or the
        instruments of its specifications, each with the performance given, and
        with the resources given to the sounder or to the instrument analyzed by
        default (so that a satellite's totals count them once).

        Args:
            name (str): The name of a sounder (of its entry).
            tailored_field_of_view (float | None): The along-track field of
                view (degrees) of specifications that tailor it to a time step.
            performance (InstrumentPerformance | None): The instrument's
                performance, if any.
            resources (InstrumentResources | None): The instrument's resources,
                if any.

        Returns:
            list[Instrument]: The instruments.
        """
        if self.sounding is not None:
            return [
                self.sounding.construct_instrument(
                    name, performance=performance, resources=resources
                )
            ]
        return [
            instrument.construct_instrument(
                tailored_field_of_view,
                performance=performance,
                resources=resources if i == self.instrument_index else None,
            )
            for i, instrument in enumerate(self.instruments)
        ]

    def serves(self, grade: Grade | str) -> bool:
        """
        Checks whether this configuration serves a use (see
        `tatc.catalog.standard.serves`).

        Args:
            grade (Grade | str): The grade of the use.

        Returns:
            bool: `True`, if it serves the use.
        """
        return serves(self.grade, grade)


def _get_platform_suffix(configuration: Configuration) -> str | None:
    """
    Gets the suffix of the platform of a configuration tested on one platform
    (such as `_noaa_20`), or `None` for several platforms.
    """
    if len(configuration.platforms) != 1:
        return None
    return "_" + configuration.platforms[0].replace("-", "_")


class DataProduct(_CatalogModel):
    """
    A data product of an instrument.
    """

    name: str = Field(..., description="Product name.")
    provider: str = Field(..., description="The organization that distributes it.")
    url: str = Field(..., description="Where to find it.")
    access: Literal["open", "registration"] = Field(
        ..., description="`open`, or free with `registration`."
    )


@dataclass(frozen=True)
class InstrumentPayload:
    """
    Instruments with the attitude that they were validated with, which must be
    used together. Analyze them with the `instrument_index`: of the instrument
    to analyze, or `None` to analyze the instruments together (as the parts of
    one view).
    """

    instruments: list[Instrument]
    attitude: AllAttitudes | AttitudeSchedule | None
    instrument_index: int | None
    references: tuple[str, ...]
    """The configurations, as `entry:configuration`."""
    transferred: bool
    """Whether a configuration was not tested on the platform modeled."""
    limitations: tuple[str, ...]
    sounding: LimbScan | Occultation | Reflection | None = None
    """
    The sounding of a configuration of a limb sounder, radio occultation
    receiver, or reflectometry receiver, from which its instrument was
    constructed, if any.
    """

    def to_satellite(
        self,
        orbit: AllOrbits,
        *,
        name: str,
        resources: SpacecraftResources | None = None,
        communications: SpacecraftCommunications | None = None,
    ) -> Satellite:
        """
        Builds a satellite that carries the instruments with their attitude.
        Analyze it with the `instrument_index` of this payload: a sounder's
        observations with `tatc.analysis.collect_limb_soundings` or
        `tatc.analysis.collect_occultations` (or `collect_reflections`), and
        the views of other
        instruments with the other analyses, which skip sounders for an
        `instrument_index` of `None`.

        Args:
            orbit (AllOrbits): The orbit.
            name (str): The satellite's name.
            resources (SpacecraftResources | None): The spacecraft's resources,
                if any.
            communications (SpacecraftCommunications | None): The
                spacecraft's communications, if any.

        Returns:
            Satellite: The satellite.
        """
        return Satellite(
            name=name,
            orbit=orbit,
            instruments=self.instruments,
            attitude=self.attitude,
            resources=resources,
            communications=communications,
        )


class InstrumentEntry(_TieredEntry, _CatalogModel):
    """
    An instrument of a past or present mission, in configurations validated
    against its data products.
    """

    id: str = Field(..., description="Entry identifier.")
    name: str = Field(..., description="Instrument name.")
    aliases: tuple[str, ...] = Field(default=(), description="Other names.")
    instrument_class: InstrumentClass = Field(..., description="Instrument class.")
    selection: str = Field(..., description="Why the instrument is cataloged.")
    platforms: tuple[str, ...] = Field(
        ...,
        min_length=1,
        description="The spacecraft that carry it, by the identifiers of the "
        + "catalog's systems (see `get_spacecraft`).",
    )
    data_products: tuple[DataProduct, ...] = Field(
        ..., min_length=1, description="Its principal data products."
    )
    default_configuration: str = Field(
        ..., description="The configuration used if none is specified."
    )
    configurations: dict[str, Configuration] = Field(
        ..., min_length=1, description="The ways of modeling it, by identifier."
    )
    limitations: tuple[str, ...] = Field(
        default=(), description="What no configuration represents."
    )
    performance: PerformanceSpecification | None = Field(
        default=None,
        description="The instrument's nominal performance (its ground sample "
        + "distance and signal-to-noise ratio, and their scaling with "
        + "altitude), unless a configuration replaces it. It is not validated "
        + "and does not affect which observations are made.",
    )
    resources: ResourceSpecification | None = Field(
        default=None,
        description="The instrument's mass, power, and data rate, unless a "
        + "configuration replaces them. They are not validated.",
    )
    record: ValidationRecord | None = Field(
        default=None, description="The results of its validation."
    )

    @model_validator(mode="after")
    def _check_references(self) -> "InstrumentEntry":
        if self.default_configuration not in self.configurations:
            raise ValueError("default_configuration is not a configuration")
        platforms = set(self.platforms)
        if len(platforms) != len(self.platforms):
            raise ValueError("platforms must be distinct")
        for key, configuration in self.configurations.items():
            unknown = set(configuration.platforms) - platforms
            if unknown:
                raise ValueError(f"{key}: unknown platforms {sorted(unknown)}")
            # checks that the class has gates at this grade
            get_gates(self.instrument_class, configuration.grade)
            kind = _SOUNDING_TYPES.get(self.instrument_class)
            if configuration.sounding is None and kind is not None:
                raise ValueError(
                    f"{key}: a {kind} sounder's configuration has a sounding"
                )
            if configuration.sounding is not None and (
                configuration.sounding.type != kind
            ):
                raise ValueError(
                    f"{key}: a {configuration.sounding.type} sounding belongs to "
                    f"the {configuration.sounding.type} class"
                )
        if len({c.platforms for c in self.configurations.values()}) > 1:
            # references may name a configuration without its platform
            for key, configuration in self.configurations.items():
                suffix = _get_platform_suffix(configuration)
                if suffix is None or not key.endswith(suffix):
                    raise ValueError(
                        f"{key}: in an entry with configurations tested on "
                        "different platforms, each is tested on one platform and "
                        "its name ends with it (such as swath_noaa_20)"
                    )
        if self.record is not None:
            if self.record.entry_id != self.id:
                raise ValueError("the record belongs to a different entry")
            unknown = set(self.record.configurations) - set(self.configurations)
            if unknown:
                raise ValueError(f"records of unknown {sorted(unknown)}")
            for key, record in self.record.configurations.items():
                tested = set(self.configurations[key].platforms)
                if not set(record.platforms) <= tested:
                    raise ValueError(
                        f"{key}: the record's platforms {list(record.platforms)} "
                        f"are not those tested, {sorted(tested)}"
                    )
                transferred = set(record.transfers)
                if transferred & tested or not transferred <= platforms:
                    raise ValueError(
                        f"{key}: transfers must be to other platforms of the entry"
                    )
        return self

    @property
    def validation(self) -> EntryValidation:
        """
        The validation status of this entry, computed from its records and the
        standard rather than declared (see `tatc.catalog.standard.evaluate_entry`).
        """
        return evaluate_entry(self)

    def get_spacecraft(self) -> list[Spacecraft]:
        """
        Gets the spacecraft that carry this instrument, from the catalog's
        systems (with their names, NORAD catalog numbers, and status).

        Returns:
            list[Spacecraft]: The spacecraft, in the order of `platforms`.
        """
        return [_loader().get_spacecraft(platform) for platform in self.platforms]

    def summarize(self) -> dict[str, Any]:
        """
        Summarizes the entry, as a row of a table of entries (such as
        `pandas.DataFrame([e.summarize() for e in list_entries()])`).

        Returns:
            dict[str, Any]: Its `entry` (identifier), `instrument` (name),
            `class`, validation `tier`, `configurations` (comma-separated), and
            `platforms` (the names of its spacecraft, comma-separated).
        """
        return {
            "entry": self.id,
            "instrument": self.name,
            "class": self.instrument_class.value,
            "tier": self.validation.tier.value,
            "configurations": ", ".join(self.configurations),
            "platforms": ", ".join(s.name for s in self.get_spacecraft()),
        }

    def _find_platform(self, platform: str | None) -> str | None:
        """
        Gets the identifier of a platform given by its identifier or name
        (ignoring case), or the platform as given if it is not cataloged.
        """
        if platform is None or platform in self.platforms:
            return platform
        return _loader().find_platform(platform)

    def get_variants(self, name: str) -> list[str]:
        """
        Gets the configurations that a name refers to: the configuration of that
        identifier, or else those whose identifier is the name followed by their
        platform (such as `swath_noaa_20` and `swath_noaa_21` for `swath`), in
        an entry with configurations tested on different platforms.

        Args:
            name (str): The name.

        Returns:
            list[str]: The identifiers of the configurations, empty if none.
        """
        if name in self.configurations:
            return [name]
        if len({c.platforms for c in self.configurations.values()}) == 1:
            return []
        return [
            key
            for key, c in self.configurations.items()
            if key == f"{name}{_get_platform_suffix(c)}"
        ]

    def get_performance(
        self, configuration: str | None = None
    ) -> InstrumentPerformance | None:
        """
        Gets the instrument's nominal performance in a configuration: the
        configuration's, or else the entry's.

        Args:
            configuration (str | None): The identifier of the configuration, or
                a name of its variants (see `get_variants`), or `None` for the
                default configuration.

        Returns:
            InstrumentPerformance | None: The performance, or `None` if not
                given.
        """
        specification = self._get_sourced(configuration, "performance")
        return None if specification is None else specification.to_performance()

    def get_resources(
        self, configuration: str | None = None
    ) -> InstrumentResources | None:
        """
        Gets the instrument's resources in a configuration: the
        configuration's, or else the entry's.

        Args:
            configuration (str | None): The identifier of the configuration, or
                a name of its variants (see `get_variants`), or `None` for the
                default configuration.

        Returns:
            InstrumentResources | None: The resources, or `None` if not given.
        """
        specification = self._get_sourced(configuration, "resources")
        return None if specification is None else specification.to_resources()

    def _get_sourced(self, configuration: str | None, field: str) -> Any:
        """
        Gets the sourced values of a field (`performance` or `resources`) of a
        configuration, or else of the entry.
        """
        key = self.select_configuration(configuration)
        selected = getattr(self.configurations[key], field)
        return getattr(self, field) if selected is None else selected

    def select_configuration(
        self,
        configuration: str | None = None,
        *,
        grade: Grade | str | None = None,
        platform: str | None = None,
    ) -> str:
        """
        Selects a configuration: one that serves a use (see `Configuration.serves`)
        and was tested on a platform, preferring the default configuration and then
        those at the grade of the default. A name selects among the configurations
        it refers to (see `get_variants`), so that `swath` selects `swath_noaa_21`
        for the platform `noaa-21`, and otherwise prefers the platforms of the
        default configuration. Without a configuration tested on the platform, it
        selects among the others (a transfer, on which `build` warns).

        Args:
            configuration (str | None): The identifier of the configuration, or a
                name of its variants (see `get_variants`), or `None` to select
                any configuration.
            grade (Grade | str | None): The grade of the use, if any.
            platform (str | None): The identifier or name of the platform
                modeled, if any.

        Returns:
            str: The identifier of the configuration.

        Raises:
            ValueError: If the configuration is unknown, or none serves the use.
        """
        platform = self._find_platform(platform)
        default = self.configurations[self.default_configuration]
        if configuration is not None:
            variants = self.get_variants(configuration)
            if not variants:
                raise ValueError(
                    f"unknown configuration {configuration!r} of {self.id!r}: "
                    f"{sorted(self.configurations)}"
                )
            tested = [
                k for k in variants if platform in self.configurations[k].platforms
            ]
            key = min(
                tested or variants,
                key=lambda k: self.configurations[k].platforms != default.platforms,
            )
            if grade is not None and not self.configurations[key].serves(grade):
                raise ValueError(
                    f"configuration {key!r} of {self.id!r} is at the "
                    f"{self.configurations[key].grade.value} grade"
                )
            return key
        candidates = [
            key
            for key, c in self.configurations.items()
            if grade is None or c.serves(grade)
        ]
        if not candidates:
            raise ValueError(
                f"{self.id!r} has no configuration at the {Grade(grade).value} grade"
            )
        tested = [k for k in candidates if platform in self.configurations[k].platforms]
        candidates = tested or candidates
        return min(
            candidates,
            key=lambda k: (
                k != self.default_configuration,
                self.configurations[k].grade != default.grade,
            ),
        )

    def build(
        self,
        *,
        configuration: str | None = None,
        grade: Grade | str | None = None,
        orbit: AllOrbits | None = None,
        time_step: float | None = None,
        attitude: AllAttitudes | AttitudeSchedule | None = None,
        platform: str | None = None,
        start: datetime | None = None,
        end: datetime | None = None,
    ) -> InstrumentPayload:
        """
        Builds the instruments of a configuration with the attitude they were
        validated with. Each call builds new objects. Every instrument has the
        configuration's performance (see `get_performance`), and the one
        analyzed by default (at its `instrument_index`, the first of the
        parts of one view) has its resources (see `get_resources`), so that
        the totals of a satellite's instruments count them once.

        Args:
            configuration (str | None): The identifier of the configuration, or a
                name of its variants (such as `swath` for `swath_noaa_20`), or
                `None` to select one by grade and platform (see
                `select_configuration`), by default the default configuration.
            grade (Grade | str | None): The grade of the use, if any.
            orbit (AllOrbits | None): The orbit, if the configuration tailors a
                field of view to a time step or schedules its tilt.
            time_step (float | None): The analysis time step (seconds), if the
                configuration tailors a field of view to it.
            attitude (AllAttitudes | AttitudeSchedule | None): An attitude to use
                instead of the validated one (for example, a schedule of yaw
                flips), in the same velocity frame. A sounding is analyzed
                without one, except a reflectometry receiver's, whose antennas
                are fixed in the body (for example,
                `Attitude(velocity_frame="inertial", roll_angle=16)`, a roll).
            platform (str | None): The identifier or name of the platform
                modeled, if any, which selects the configuration tested on it. Using a
                configuration on a platform on which it was not tested gives a
                warning.
            start (datetime.datetime | None): The start of the analysis
                (timezone-aware), if the configuration schedules its tilt by
                day.
            end (datetime.datetime | None): The end of the analysis
                (timezone-aware), if the configuration schedules its tilt by
                day.

        Returns:
            InstrumentPayload: The instruments, attitude, and analysis settings.

        Raises:
            ValueError: If the configuration is unknown or does not serve the
                grade, tailoring lacks an orbit or time step, a schedule lacks
                an orbit or the period of the analysis, or an attitude has
                another velocity frame or is given to a sounding other than a
                reflectometry receiver's.
        """
        platform = self._find_platform(platform)
        key = self.select_configuration(configuration, grade=grade, platform=platform)
        selected = self.configurations[key]
        tailored = None
        if any(instrument.is_tailored for instrument in selected.instruments):
            if orbit is None or time_step is None:
                raise ValueError(
                    f"configuration {key!r} of {self.id!r} tailors its along-track "
                    "field of view, which needs an orbit and a time step"
                )
            tailored = compute_along_track_field_of_view(
                orbit.get_mean_altitude(),
                time_step,
                orbit.get_inclination(),
                eccentricity=orbit.get_eccentricity(),
            )
        transferred = platform is not None and platform not in selected.platforms
        if transferred:
            warn(
                f"configuration {key!r} of {self.id!r} was tested on "
                f"{list(selected.platforms)}, not on {platform!r}",
            )
        if attitude is None and selected.tilt_schedule is not None:
            if orbit is None or start is None or end is None:
                raise ValueError(
                    f"configuration {key!r} of {self.id!r} schedules its tilt by "
                    "day, which needs an orbit and the start and end of the analysis"
                )
            attitude = selected.tilt_schedule.build_schedule(
                orbit, start, end, selected.velocity_frame, selected.attitude
            )
        # a reflectometry receiver's antennas are fixed in the body, which an
        # attitude orients; other soundings are analyzed without one
        turning = isinstance(selected.sounding, Reflection)
        if selected.sounding is not None and not turning and attitude is not None:
            raise ValueError(
                f"configuration {key!r} of {self.id!r} is a sounding, analyzed "
                "without an attitude"
            )
        performance, resources = (
            self.get_performance(key),
            self.get_resources(key),
        )
        return InstrumentPayload(
            instruments=selected.construct_instruments(
                self.name, tailored, performance=performance, resources=resources
            ),
            attitude=(
                None
                if selected.sounding is not None and (not turning or attitude is None)
                else self._build_attitude(selected, attitude)
            ),
            instrument_index=(
                None if selected.grouping == "union" else selected.instrument_index
            ),
            references=(f"{self.id}:{key}",),
            transferred=transferred,
            limitations=(*self.limitations, *selected.limitations),
            sounding=(
                None
                if selected.sounding is None
                else selected.sounding.model_copy(deep=True)
            ),
        )

    @staticmethod
    def _build_attitude(
        selected: Configuration, attitude: AllAttitudes | AttitudeSchedule | None
    ) -> AllAttitudes | AttitudeSchedule | None:
        """
        Gets the attitude of a configuration, or checks one that replaces it.

        Args:
            selected (Configuration): The configuration.
            attitude (AllAttitudes | AttitudeSchedule | None): The replacement,
                or `None`.

        Returns:
            AllAttitudes | AttitudeSchedule | None: The attitude, or `None` for a
            body aligned with the nadir frame (as for an Earth-fixed frame
            without other fields).

        Raises:
            ValueError: If the replacement has another velocity frame.
        """
        if attitude is not None:
            attitudes = (
                [segment.attitude for segment in attitude.segments]
                if isinstance(attitude, AttitudeSchedule)
                else [attitude]
            )
            frames = {a.velocity_frame for a in attitudes}
            if frames != {selected.velocity_frame}:
                raise ValueError(
                    "the attitude must have the validated velocity frame: "
                    f"{selected.velocity_frame.value}"
                )
            return attitude
        if (
            selected.velocity_frame == VelocityFrame.EARTH_FIXED
            and not selected.attitude
        ):
            return None
        return selected.make_attitude()

    def to_satellite(
        self,
        orbit: AllOrbits,
        *,
        configuration: str | None = None,
        grade: Grade | str | None = None,
        time_step: float | None = None,
        attitude: AllAttitudes | AttitudeSchedule | None = None,
        platform: str | None = None,
        name: str | None = None,
        start: datetime | None = None,
        end: datetime | None = None,
    ) -> Satellite:
        """
        Builds a satellite that carries the instruments of a configuration (see
        `build`), which is analyzed with an `instrument_index` of 0, as the
        analysis functions do by default. A configuration analyzed otherwise (the
        parts of one view, or alternatives that analyze another instrument by
        default) needs `build(...).to_satellite(orbit, name=name)` and the
        payload's `instrument_index`.

        Args:
            orbit (AllOrbits): The orbit.
            configuration (str | None): The identifier of the configuration, or a
                name of its variants, or `None` to select one by grade and
                platform (see `select_configuration`).
            grade (Grade | str | None): The grade of the use, if any.
            time_step (float | None): The analysis time step (seconds), if the
                configuration tailors a field of view to it.
            attitude (AllAttitudes | AttitudeSchedule | None): An attitude to use
                instead of the validated one.
            platform (str | None): The identifier or name of the platform
                modeled.
            name (str | None): The satellite's name, or `None` for the
                instrument's.
            start (datetime.datetime | None): The start of the analysis, if the
                configuration schedules its tilt by day.
            end (datetime.datetime | None): The end of the analysis, if the
                configuration schedules its tilt by day.

        Returns:
            Satellite: The satellite.

        Raises:
            ValueError: If the configuration is not analyzed with an
                `instrument_index` of 0.
        """
        payload = self.build(
            configuration=configuration,
            grade=grade,
            orbit=orbit,
            time_step=time_step,
            attitude=attitude,
            platform=platform,
            start=start,
            end=end,
        )
        if payload.instrument_index != 0:
            raise ValueError(
                f"{payload.references[0]} is analyzed with instrument_index="
                f"{payload.instrument_index}, which a satellite does not carry: use "
                "build(...).to_satellite(orbit, name=name) and the payload's "
                "instrument_index"
            )
        return payload.to_satellite(orbit, name=self.name if name is None else name)
