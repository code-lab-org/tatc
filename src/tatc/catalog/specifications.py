"""
Schemas of the specifications of catalog entries and systems, each value with its
provenance: performance, resources, communications, and instruments.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copy
from collections.abc import Mapping
from typing import Any, Literal

from pydantic import ConfigDict, Field, model_validator

from ..schemas import ConicalInstrument, InSituInstrument, Instrument, PointedInstrument
from ..schemas.communication import (
    Receiver,
    RelayCommunications,
    SpacecraftCommunications,
    StationCommunications,
    Transmitter,
)
from ..schemas.resources import (
    InstrumentPerformance,
    InstrumentResources,
    SpacecraftResources,
)
from ._base import CatalogModel, check_provenance
from .records import Period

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


class Provenance(CatalogModel):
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
    check_provenance(given, model.provenance)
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
    check_provenance(given, model.provenance)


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


class SpacecraftCommunicationsSpecification(CatalogModel):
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
        check_provenance(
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


class StationCommunicationsSpecification(CatalogModel):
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


class RelayServiceSpecification(CatalogModel):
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


class InstrumentSpecification(CatalogModel):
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
        check_provenance(set(self.parameters) - {"name"}, self.provenance)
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
