"""
Base object schemas for space systems.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copy
from typing import Annotated, Any

from pydantic import BaseModel, Field, field_serializer, model_validator

from ..attitude import Attitude, AttitudeSchedule, GlintAttitude, TargetAttitude
from ..communication import SpacecraftCommunications
from ..instrument import AllInstruments, InSituInstrument, Instrument
from ..resources import InstrumentResources, SpacecraftResources

AllAttitudes = Annotated[
    Attitude | TargetAttitude | GlintAttitude | AttitudeSchedule,
    Field(discriminator="type"),
]
"""Attitudes of a space system: about nadir, pointed at targets or the sun glint, or scheduled."""


class SpaceSystem(BaseModel):
    """
    Base class for space systems.
    """

    name: str = Field(
        ...,
        description="Space system name.",
        examples=["International Space Station"],
    )
    instruments: list[AllInstruments] = Field(
        default=[Instrument()],
        min_length=1,
        description="List of assigned instruments.",
    )
    attitude: AllAttitudes | None = Field(
        default=None,
        description="Attitude of the spacecraft's body (or a schedule of "
        + "attitudes), from which the views of its instruments are rotated, or "
        + "`None` for a body aligned with the nadir frame (each instrument's "
        + "`velocity_frame` then orients it).",
    )
    resources: SpacecraftResources | None = Field(
        default=None,
        description="The mass, power, life, and data handling of the "
        + "spacecraft (of each member, for a constellation), if given.",
    )
    communications: SpacecraftCommunications | None = Field(
        default=None,
        description="The transmitters of the spacecraft (of each member, for a "
        + "constellation) and how it generates data, if given (see "
        + "`tatc.analysis.compute_data_flow`).",
    )

    @model_validator(mode="after")
    def _check_in_situ(self) -> "SpaceSystem":
        """
        Checks that no instrument is in situ, which only a surface platform
        carries.
        """
        for instrument in self.instruments:
            if isinstance(instrument, InSituInstrument):
                raise ValueError(
                    f"Instrument {instrument.name!r} is an InSituInstrument, "
                    + "which only a surface platform carries."
                )
        return self

    @model_validator(mode="after")
    def _check_velocity_frames(self) -> "SpaceSystem":
        """
        Checks that instruments do not set a velocity frame if the attitude
        sets the body's.
        """
        if self.attitude is not None:
            for instrument in self.instruments:
                if "velocity_frame" in instrument.model_fields_set:
                    raise ValueError(
                        f"Instrument {instrument.name!r} sets a velocity frame, "
                        + "but the attitude sets the body's (see Attitude.velocity_frame)."
                    )
        return self

    @field_serializer("instruments", mode="wrap")
    def _serialize_instruments(
        self, instruments: Any, handler: Any
    ) -> list[dict[str, Any]]:
        """
        Omits the velocity frames of instruments if the attitude sets the
        body's, so serialized data passes `_check_velocity_frames` when loaded.
        """
        data = handler(instruments)
        if self.attitude is not None:
            for instrument in data:
                instrument.pop("velocity_frame", None)
        return data

    def get_instrument(self, index: int = 0) -> Instrument:
        """
        Gets an instrument carried by this space system, with its views
        rotated from the axes of the body in its attitude (see
        `Instrument.bind_attitude`).

        Args:
            index (int): The index of the instrument.

        Returns:
            Instrument: the instrument
        """
        instrument = self.instruments[index]
        if self.attitude is None:
            return instrument
        return instrument.bind_attitude(self.attitude)

    def with_swath_width(
        self,
        swath_width: float,
        *,
        instrument_index: int = 0,
        instrument: Instrument | None = None,
        elevation: float = 0.0,
    ) -> SpaceSystem:
        """
        Gets a copy of this space system whose instrument (at an index) has
        the field of regard that spans a swath on the ground at the mean
        altitude of its orbit (see `Instrument.with_swath_width`), so that
        satellites at different altitudes, such as a fleet built from element
        sets (see `tatc.preprocess.satellites_from_element_sets`), observe
        swaths of the same width rather than fields of regard of the same
        angle::

            fleet = [s.with_swath_width(25e3) for s in satellites_from_element_sets("planet.txt")]

        The altitude is that of the orbit's first element set (for an orbit
        of several, see `GeneralPerturbationsOrbit.get_mean_altitude`) or of
        a constellation's orbit (that of its members).

        Args:
            swath_width (float): The width (meters) of the swath on the ground.
            instrument_index (int): The index of the instrument to size
                (default 0, the first).
            instrument (Instrument | None): An instrument to size in place of
                the one at the index (such as a camera named for the study),
                or `None` (default) to size the one at the index.
            elevation (float): The elevation (meters) of the swath above the
                mean Earth radius (default 0).

        Returns:
            SpaceSystem: The copy.

        Raises:
            TypeError: If the instrument is not an `Instrument` (whose field
                of regard alone sets its swath).
            ValueError: If there is no instrument at the index, or the swath
                is not positive or reaches beyond the horizon of the altitude.
        """
        instruments = list(self.instruments)
        if not 0 <= instrument_index < len(instruments):
            raise ValueError(
                f"{self.name!r} has no instrument at index {instrument_index} "
                + f"(it has {len(instruments)})"
            )
        base = instrument if instrument is not None else instruments[instrument_index]
        altitude = self.orbit.get_mean_altitude()  # pylint: disable=no-member
        try:
            instruments[instrument_index] = base.with_swath_width(
                altitude, swath_width, elevation
            )
        except ValueError as error:
            raise ValueError(f"{error} ({self.name!r})") from error
        return self.model_copy(update={"instruments": instruments})

    def _member_fields(self) -> dict[str, Any]:
        """
        Gets copies of the fields that a constellation shares with each of its
        members: the instruments, attitude, resources, and communications.

        Returns:
            dict[str, Any]: The fields, by name.
        """
        return {
            "instruments": copy.deepcopy(self.instruments),
            "attitude": copy.deepcopy(self.attitude),
            "resources": copy.deepcopy(self.resources),
            "communications": copy.deepcopy(self.communications),
        }

    def get_payload_resources(self) -> InstrumentResources:
        """
        Gets the total resources of the instruments carried by this space
        system (of each member, for a constellation; see
        `InstrumentResources.total`).

        Returns:
            InstrumentResources: The totals.
        """
        return InstrumentResources.total(i.resources for i in self.instruments)
