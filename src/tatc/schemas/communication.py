"""
Object schemas for the communications of spacecraft, ground stations, and
relays: coarse radio transmitters and receivers from which link budgets
estimate the rates at which data flow, the generation of data onboard, and
the options of data flow analyses (see `tatc.analysis.compute_data_flow`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
import os
from collections.abc import Sequence
from datetime import timedelta
from typing import Annotated, Literal

import numpy as np
import yaml
from pydantic import (
    BaseModel,
    ConfigDict,
    Field,
    PositiveInt,
    field_validator,
    model_validator,
)

from ..constants import resources_dir

Band = Literal["S", "X", "Ku", "Ka"]
"""A radio frequency band of space communications (see
`tatc.utils.get_band` for its nominal frequency and atmospheric
attenuation)."""


class LinkMode(BaseModel):
    """
    One modulation and coding of a link: the rate of information it carries
    and the energy per bit to noise density (Eb/N0) it requires at the
    target error rate. A transmitter with several modes adapts its rate to
    the link (adaptive coding and modulation); one with one mode has a fixed
    rate.
    """

    model_config = ConfigDict(extra="forbid")

    name: str | None = Field(
        None, description="The name of the mode, if any.", examples=["QPSK 3/4"]
    )
    data_rate: float = Field(
        ...,
        gt=0,
        description="The rate (bits per second) of information.",
        examples=[150e6],
    )
    required_ebn0: float = Field(
        ...,
        description="The energy per bit to noise density (dB) required at "
        + "the target error rate.",
        examples=[4.5],
    )


class ShannonModem(BaseModel):
    """
    A modem whose rate follows the capacity of its channel less a gap, for
    when the modes of a link are unknown: the rate is
    `bandwidth * log2(1 + snr / gap)` (with the signal-to-noise ratio `snr`
    and `gap` as ratios), at most `max_spectral_efficiency * bandwidth`.
    """

    model_config = ConfigDict(extra="forbid")

    bandwidth: float = Field(
        ...,
        gt=0,
        description="The bandwidth (hertz) of the channel.",
        examples=[375e6],
    )
    gap: float = Field(
        3,
        ge=0,
        description="The gap (dB) between the rate and the capacity of the "
        + "channel, for the modulations and codes of the modem.",
    )
    max_spectral_efficiency: float | None = Field(
        None,
        gt=0,
        description="The maximum spectral efficiency (bits per second per "
        + "hertz) of the modem's modes, or `None` for none.",
        examples=[4.45],
    )


class Transmitter(BaseModel):
    """
    A radio transmitter of a spacecraft, which sends data down to ground
    stations (a `downlink`) or across to the satellites of a relay (a
    `crosslink`). Its effective isotropic radiated power (EIRP) is given
    directly (`eirp`) or as the `power` into an antenna of `antenna_gain` (or
    of `antenna_diameter`, a parabolic antenna). Without either, or without a
    receiver to close the link, its rate is the highest it can send (the
    `max_data_rate`, or the rate of its fastest mode) whenever it is in
    contact.
    """

    model_config = ConfigDict(extra="forbid")

    type: Literal["radio"] = Field("radio", description="The type of transmitter.")
    name: str | None = Field(
        None,
        description="The name of the transmitter, or `None` to name it by its "
        + "band and link.",
        examples=["X-band downlink"],
    )
    link: Literal["downlink", "crosslink"] = Field(
        "downlink",
        description="The link of the transmitter: down to ground stations or "
        + "across to the satellites of a relay.",
    )
    band: Band = Field(..., description="The frequency band.", examples=["X"])
    frequency: float | None = Field(
        None,
        gt=0,
        description="The carrier frequency (hertz), or `None` for the nominal "
        + "frequency of the band.",
        examples=[8.2e9],
    )
    eirp: float | None = Field(
        None,
        description="The effective isotropic radiated power (dBW), if given "
        + "rather than the power and antenna.",
        examples=[20],
    )
    power: float | None = Field(
        None,
        gt=0,
        description="The radio frequency power (watts) into the antenna.",
        examples=[5],
    )
    antenna_gain: float | None = Field(
        None,
        description="The gain (dBi) of the antenna.",
        examples=[15],
    )
    antenna_diameter: float | None = Field(
        None,
        gt=0,
        description="The diameter (meters) of a parabolic antenna.",
        examples=[0.3],
    )
    antenna_efficiency: float = Field(
        0.55,
        gt=0,
        le=1,
        description="The aperture efficiency of a parabolic antenna.",
    )
    losses: float = Field(
        0,
        ge=0,
        description="The losses (dB) of the link not counted in the EIRP or the "
        + "receiver's G/T, such as pointing and polarization losses.",
        examples=[1],
    )
    margin: float = Field(
        3,
        ge=0,
        description="The margin (dB) that the link must keep above the "
        + "energy per bit to noise density its mode requires.",
    )
    carrier_to_interference: float | None = Field(
        None,
        description="The carrier to interference ratio (dB) of the link, of "
        + "all interference combined that fades with the carrier or does not "
        + "change with the atmosphere (such as the link's own "
        + "cross-polarization and intermodulation, or any interference under "
        + "uplink power control), in its `interference_bandwidth`, or `None` "
        + "for none. It is held under any attenuation (rain's depolarization, "
        + "which lowers the cross-polarization discrimination, is not "
        + "modeled).",
        examples=[20],
    )
    carrier_to_external_interference: float | None = Field(
        None,
        description="The carrier to interference ratio (dB) of the link under "
        + "a clear sky, of all interference combined that does not share the "
        + "carrier's path through the atmosphere (such as the carriers of "
        + "other earth stations into a satellite's receiver: adjacent "
        + "satellites and channels), in its `interference_bandwidth`, or "
        + "`None` for none. It falls by the carrier's attenuation beyond the "
        + "clear-sky loss, and rises by an attenuation below it (see "
        + "`tatc.utils.compute_link_rate`).",
        examples=[27],
    )
    interference_bandwidth: float | None = Field(
        None,
        gt=0,
        description="The bandwidth (hertz) in which the carrier to "
        + "interference ratios are given, such as the carrier's (the modem's "
        + "bandwidth, if not given). It only converts the ratios to densities: "
        + "the rates follow from the modes or modem.",
        examples=[500e6],
    )
    modes: list[LinkMode] = Field(
        [],
        description="The modulations and codes of the link (one for a fixed "
        + "rate; the fastest that closes is used).",
    )
    modem: ShannonModem | None = Field(
        None,
        description="A modem whose rate follows the capacity of the channel, "
        + "for when the modes are unknown.",
    )
    max_data_rate: float | None = Field(
        None,
        gt=0,
        description="The maximum rate (bits per second) of information.",
        examples=[150e6],
    )

    @model_validator(mode="after")
    def _check_power(self) -> Transmitter:
        antenna = (self.antenna_gain is not None, self.antenna_diameter is not None)
        if self.eirp is not None:
            if self.power is not None or any(antenna):
                raise ValueError(
                    "give either the eirp or the power and antenna, not both"
                )
        elif self.power is not None or any(antenna):
            if self.power is None or sum(antenna) != 1:
                raise ValueError(
                    "the power requires exactly one of antenna_gain or "
                    + "antenna_diameter"
                )
        if not self.modes and self.modem is None and self.max_data_rate is None:
            raise ValueError("give at least one of modes, modem, or max_data_rate")
        ratios = (self.carrier_to_interference, self.carrier_to_external_interference)
        if (
            any(r is not None for r in ratios)
            and self.get_interference_bandwidth() is None
        ):
            raise ValueError(
                "the carrier to interference ratios require the "
                + "interference_bandwidth (or a modem)"
            )
        return self

    def get_interference_bandwidth(self) -> float | None:
        """
        Gets the bandwidth (hertz) in which the carrier to interference ratios
        are given: its `interference_bandwidth`, or its modem's, if given.

        Returns:
            float | None: The bandwidth, or `None` if not given.
        """
        if self.interference_bandwidth is not None:
            return self.interference_bandwidth
        return self.modem.bandwidth if self.modem is not None else None

    def get_name(self) -> str:
        """
        Gets the name of the transmitter: its `name`, or its band and link.

        Returns:
            str: The name.
        """
        return self.name if self.name is not None else f"{self.band}-band {self.link}"

    def get_max_data_rate(self) -> float:
        """
        Gets the highest rate (bits per second) the transmitter can send: the
        least of its `max_data_rate`, its fastest mode, and its modem's
        maximum, of those given.

        Returns:
            float: The rate (bits per second), infinite if only a modem without
                a maximum spectral efficiency limits it.
        """
        limits = []
        if self.max_data_rate is not None:
            limits.append(self.max_data_rate)
        if self.modes:
            limits.append(max(mode.data_rate for mode in self.modes))
        if self.modem is not None and self.modem.max_spectral_efficiency is not None:
            limits.append(self.modem.bandwidth * self.modem.max_spectral_efficiency)
        return min(limits) if limits else float("inf")

    def has_budget(self) -> bool:
        """
        Checks whether the transmitter gives what a link budget needs: its
        EIRP (or power and antenna) and its modes or modem.

        Returns:
            bool: `True` if a link budget can estimate its rate
        """
        return (self.eirp is not None or self.power is not None) and bool(
            self.modes or self.modem is not None
        )


class Receiver(BaseModel):
    """
    A radio receiver of a ground station or relay satellite in one band. Its
    figure of merit, the ratio of its antenna's gain to its system noise
    temperature (G/T), is given directly (`g_over_t`) or as the
    `antenna_diameter` of a parabolic antenna and its
    `system_noise_temperature`. Without either, a link to it is not budgeted
    (its rate is the transmitter's highest). The system noise temperature is
    that under a clear sky, the least: a ground station's receiver with a
    `medium_temperature` adds the noise of the atmosphere's attenuation
    beyond the clear sky, and none for less (see
    `tatc.utils.compute_link_rate`).
    """

    model_config = ConfigDict(extra="forbid")

    type: Literal["radio"] = Field("radio", description="The type of receiver.")
    band: Band = Field(..., description="The frequency band.", examples=["X"])
    g_over_t: float | None = Field(
        None,
        description="The figure of merit (dB/K): the antenna's gain over the "
        + "system noise temperature, if given rather than the antenna and "
        + "temperature.",
        examples=[31.0],
    )
    antenna_diameter: float | None = Field(
        None,
        gt=0,
        description="The diameter (meters) of a parabolic antenna.",
        examples=[11.3],
    )
    antenna_efficiency: float = Field(
        0.55,
        gt=0,
        le=1,
        description="The aperture efficiency of a parabolic antenna.",
    )
    system_noise_temperature: float | None = Field(
        None,
        gt=0,
        description="The system noise temperature (kelvins) under a clear "
        + "sky: with the `antenna_diameter`, or with the `g_over_t` and a "
        + "`medium_temperature` (then only for the noise of attenuations).",
        examples=[150],
    )
    medium_temperature: float | None = Field(
        None,
        gt=0,
        description="The mean temperature (kelvins) of the atmosphere seen by "
        + "a ground station's antenna (about 275 K, ITU-R P.618), whose noise "
        + "an attenuation beyond the clear sky adds to the system noise "
        + "temperature (see `tatc.utils.compute_sky_noise_temperature`), or "
        + "`None` to add none (such as for a satellite's receiver, which sees "
        + "the warm Earth).",
        examples=[275],
    )
    losses: float = Field(
        0,
        ge=0,
        description="The losses (dB) of the receiver not counted in its G/T.",
    )
    zenith_attenuation: float | None = Field(
        None,
        ge=0,
        description="The attenuation (dB) of the atmosphere at zenith at a "
        + "ground station, or `None` for the nominal attenuation of the band "
        + "(not applied between satellites).",
        examples=[0.2],
    )
    max_data_rate: float | None = Field(
        None,
        gt=0,
        description="The maximum rate (bits per second) the receiver (or the "
        + "service it provides) accepts.",
        examples=[300e6],
    )

    @model_validator(mode="after")
    def _check_merit(self) -> Receiver:
        diameter = self.antenna_diameter is not None
        temperature = self.system_noise_temperature is not None
        if self.g_over_t is not None and diameter:
            raise ValueError(
                "give either g_over_t or the antenna and noise temperature, not both"
            )
        if (
            self.g_over_t is not None
            and temperature
            and self.medium_temperature is None
        ):
            raise ValueError(
                "give the system_noise_temperature with g_over_t only for the "
                + "noise of attenuations (with the medium_temperature)"
            )
        if self.g_over_t is None and diameter != temperature:
            raise ValueError(
                "the antenna_diameter requires the system_noise_temperature "
                + "(and vice versa)"
            )
        if self.medium_temperature is not None and not temperature:
            raise ValueError(
                "the medium_temperature requires the system_noise_temperature"
            )
        return self

    def has_budget(self) -> bool:
        """
        Checks whether the receiver gives what a link budget needs: its G/T
        (or antenna and noise temperature).

        Returns:
            bool: `True` if a link budget can use it
        """
        return self.g_over_t is not None or self.antenna_diameter is not None


AllTransmitters = Annotated[Transmitter, Field(discriminator="type")]
"""Transmitters of a spacecraft (only radio ones for now)."""

AllReceivers = Annotated[Receiver, Field(discriminator="type")]
"""Receivers of a ground station or relay (only radio ones for now)."""


class MultibeamPayload(BaseModel):
    """
    The user payload of a communications satellite (such as of a broadband
    constellation): spot beams that serve the cells of its footprint, each
    with a share of the spectrum by a frequency reuse, divided into carriers
    that share the payload's power, whose rate at the edge of coverage
    follows from a link budget to a user terminal (see
    `tatc.analysis.compute_satellite_capacity`). Coarse, for concept
    studies: interference is a carrier to interference ratio of every link
    (`carrier_to_interference`, such as from the other beams), not computed
    from the beams' patterns, and the scheduling of users is not modeled
    (beyond the reuse and the efficiency of framing).

    The gain of each beam is given (`beam_gain`), or that of a parabolic
    antenna (`antenna_diameter`), or that of beams that share a part of the
    field of regard (`coverage_share`: the share of the solid angle of the
    field of regard that the beams cover together, each the same part).
    """

    model_config = ConfigDict(extra="forbid")

    type: Literal["multibeam"] = Field("multibeam", description="The type of payload.")
    band: Band = Field(..., description="The frequency band.", examples=["Ka"])
    frequency: float | None = Field(
        None,
        gt=0,
        description="The carrier frequency (hertz), or `None` for the nominal "
        + "frequency of the band.",
        examples=[20e9],
    )
    power: float = Field(
        ...,
        gt=0,
        description="The radio frequency power (watts) shared by the carriers "
        + "of the beams.",
        examples=[200],
    )
    beams: PositiveInt = Field(
        ...,
        description="The most beams formed at once (such as by a phased array).",
        examples=[16],
    )
    bandwidth: float = Field(
        ...,
        gt=0,
        description="The spectrum (hertz) of the user links.",
        examples=[2e9],
    )
    reuse: PositiveInt = Field(
        1,
        description="The frequency reuse factor: the number of parts (colors) of "
        + "the spectrum, of which each beam uses one.",
        examples=[4],
    )
    carrier_bandwidth: float = Field(
        ...,
        gt=0,
        description="The bandwidth (hertz) occupied by a carrier.",
        examples=[250e6],
    )
    guard_bandwidth: float = Field(
        0,
        ge=0,
        description="The guard band (hertz) between carriers.",
    )
    beam_gain: float | None = Field(
        None,
        description="The gain (dBi) of each beam, if given.",
        examples=[35],
    )
    antenna_diameter: float | None = Field(
        None,
        gt=0,
        description="The diameter (meters) of a parabolic antenna of each beam, "
        + "if given rather than its gain.",
    )
    coverage_share: float | None = Field(
        None,
        gt=0,
        le=1,
        description="The share of the solid angle of the field of regard that "
        + "the beams cover together, if given rather than their gain.",
        examples=[0.1],
    )
    antenna_efficiency: float = Field(
        0.55,
        gt=0,
        le=1,
        description="The aperture efficiency of the beams.",
    )
    losses: float = Field(
        0,
        ge=0,
        description="The losses (dB) of the links not counted in the gain or "
        + "the terminal's G/T, such as output backoff and line losses.",
    )
    margin: float = Field(
        3,
        ge=0,
        description="The margin (dB) that the links must keep above the energy "
        + "per bit to noise density of their mode.",
    )
    carrier_to_interference: float | None = Field(
        None,
        description="The carrier to interference ratio (dB) of the links, of "
        + "all interference combined (such as from the other beams and "
        + "satellites, cross-polarization, and intermodulation), in a "
        + "carrier's bandwidth, under the clear sky of the capacity, or "
        + "`None` for links without interference.",
        examples=[18],
    )
    modes: list[LinkMode] = Field(
        [],
        description="The modulations and codes of the carriers (the fastest "
        + "that closes is used).",
    )
    modem: ShannonModem | None = Field(
        None,
        description="A modem whose rate follows the capacity of the channel, "
        + "for when the modes are unknown.",
    )
    framing_efficiency: float = Field(
        1,
        gt=0,
        le=1,
        description="The share of a carrier's rate that carries users' data, "
        + "after the framing and guard times of multiple access (such as "
        + "time-division multiple access).",
    )

    @model_validator(mode="after")
    def _check_payload(self) -> MultibeamPayload:
        given = [
            self.beam_gain is not None,
            self.antenna_diameter is not None,
            self.coverage_share is not None,
        ]
        if sum(given) != 1:
            raise ValueError(
                "give exactly one of beam_gain, antenna_diameter, or coverage_share"
            )
        if not self.modes and self.modem is None:
            raise ValueError("give the modes or modem of the carriers")
        if self.carriers_per_beam() < 1:
            raise ValueError(
                "a beam's share of the bandwidth (bandwidth / reuse) is smaller "
                + "than a carrier and its guard band"
            )
        return self

    def carriers_per_beam(self) -> int:
        """
        Gets the carriers of each beam: as many as its share of the spectrum
        (`bandwidth / reuse`) holds, with their guard bands.

        Returns:
            int: The number of carriers.
        """
        return int(
            self.bandwidth
            / self.reuse
            / (self.carrier_bandwidth + self.guard_bandwidth)
            + 1e-9
        )


class DataGeneration(BaseModel):
    """
    How a spacecraft generates data: at a `rate` (by default, the total data
    rate of its instruments; see `SpaceSystem.get_payload_resources`) for a
    fraction `duty_cycle` of the time, while it is active (`always`, while
    the spacecraft is `sunlit`, or while the point below it is in daylight,
    `day`).
    """

    model_config = ConfigDict(extra="forbid")

    rate: float | None = Field(
        None,
        ge=0,
        description="The rate (bits per second) of generation while active, or "
        + "`None` for the total data rate of the instruments.",
        examples=[10e6],
    )
    duty_cycle: float = Field(
        1,
        gt=0,
        le=1,
        description="The fraction of the active time in which data is "
        + "generated (spread evenly).",
    )
    activity: Literal["always", "sunlit", "day"] = Field(
        "always",
        description="When the spacecraft is active: always, while it is "
        + "sunlit, or while the point below it is in daylight.",
    )


class SpacecraftCommunications(BaseModel):
    """
    The communications of a spacecraft: its transmitters, how it generates
    the data they send, and when it downlinks the data it observes during a
    contact. Its storage is its resources' `storage` (see
    `SpacecraftResources`), unlimited if not given.
    """

    model_config = ConfigDict(extra="forbid")

    transmitters: list[AllTransmitters] = Field(
        [], description="The transmitters (each sends over one link at a time)."
    )
    generation: DataGeneration = Field(
        DataGeneration(), description="How the spacecraft generates data."
    )
    during_contact: Literal["next", "end", "immediate"] = Field(
        "end",
        description="When the spacecraft downlinks the data it observes "
        + "during a contact, in latencies by timing alone (see "
        + "`tatc.analysis.compute_latencies` and "
        + "`tatc.analysis.evaluate_architecture`): at the end of the contact, "
        + "after the data recorded before it (`end`); at the start of its next "
        + "contact, as a recorder played back once per contact (`next`); or "
        + "as it observes it, streamed (`immediate`).",
    )


def _check_bands(receivers: list[AllReceivers]) -> list[AllReceivers]:
    """
    Checks that receivers have different bands, raising a `ValueError` otherwise.
    """
    bands = [receiver.band for receiver in receivers]
    if len(bands) != len(set(bands)):
        raise ValueError("give at most one receiver per band")
    return receivers


class StationCommunications(BaseModel):
    """
    The communications of a ground station: the number of antennas (each
    receiving from one satellite at a time) and the receivers in each band.
    Without receivers, a station receives in every band without a link
    budget.
    """

    model_config = ConfigDict(extra="forbid")

    antennas: PositiveInt = Field(
        1,
        description="The number of antennas, each receiving from one satellite "
        + "at a time.",
    )
    receivers: list[AllReceivers] = Field(
        [],
        description="The receivers (at most one per band), or none to receive "
        + "in every band without a link budget.",
    )

    _check_bands = field_validator("receivers")(_check_bands)


class RelayCommunications(BaseModel):
    """
    The communications of a relay: the number of single-access antennas of
    each relay satellite (each receiving from one satellite at a time), the
    receivers of the return link from users in each band, and the rate at
    which each relay satellite forwards data to the ground (its feeder link),
    shared by its users. The relay stores nothing: data flows through it as
    it is received.
    """

    model_config = ConfigDict(extra="forbid")

    antennas: PositiveInt = Field(
        1,
        description="The number of antennas of each relay satellite, each "
        + "receiving from one satellite at a time.",
    )
    receivers: list[AllReceivers] = Field(
        [],
        description="The receivers of each relay satellite (at most one per "
        + "band), or none to receive in every band without a link budget.",
    )
    feeder_rate: float | None = Field(
        None,
        gt=0,
        description="The rate (bits per second) at which each relay satellite "
        + "forwards data to the ground, shared by its users, or `None` for no "
        + "limit.",
        examples=[600e6],
    )

    _check_bands = field_validator("receivers")(_check_bands)


class DataFlow(BaseModel):
    """
    Options of a data flow analysis (see `tatc.analysis.compute_data_flow`):
    the step of the grid of time on which links are scheduled and storage is
    tracked (the accuracy of times), the backlog of data stored on each
    spacecraft at the start, what generates data, when links are released,
    and whether data generated during a link is streamed.
    """

    model_config = ConfigDict(extra="forbid", frozen=True)

    step: timedelta = Field(
        timedelta(seconds=30),
        gt=timedelta(0),
        description="The step of the grid of time.",
    )
    initial_backlog: float = Field(
        0,
        ge=0,
        description="The volume (bits) of data stored on each spacecraft at "
        + "the start.",
    )
    release: Literal["empty", "end"] = Field(
        "empty",
        description="When a link is released: once the spacecraft's storage "
        + "empties (then requested again once more than `min_backlog` is "
        + "stored), or at the end of its contact (as for a scheduled pass).",
    )
    min_backlog: float = Field(
        0,
        ge=0,
        description="The volume (bits) stored above which a spacecraft "
        + 'requests a link, with `release="empty"`.',
    )
    generation: Literal["spacecraft", "observations"] = Field(
        "spacecraft",
        description="What generates data: each spacecraft at its rate while "
        + "active (see `DataGeneration`), whether or not it observes, or its "
        + "`observations`, each with its own volume, or at the rate of its "
        + "instrument while it observes (see "
        + "`tatc.analysis.compute_observation_volumes`), such as the images of "
        + "a tasking plan.",
    )
    streaming: bool = Field(
        True,
        description="Whether a spacecraft sends the data it generates during "
        + "a link as it is generated, or records it and plays it back at the "
        + "end of the link's contact, after the data stored before (as on a "
        + "scheduled pass): once the capacity left in the contact (at the "
        + "link's current rate) no longer exceeds the data stored and still "
        + "to generate in it, holding the link until then.",
    )
    strict: bool = Field(
        False,
        description="Whether to raise an error for a satellite whose data "
        + "flow cannot be modeled (without a rate of generation or of any "
        + "link), rather than to warn and find its latencies by timing alone.",
    )


@functools.cache
def _load_standards() -> dict:
    """Loads the modes of the standards of modulation and coding."""
    path = os.path.join(resources_dir, "communications", "modcods.yml")
    with open(path, encoding="utf-8") as file:
        return yaml.safe_load(file)["standards"]


def get_link_modes(
    standard: Literal["dvb-s2", "dvb-s2x", "ccsds"],
    symbol_rate: float,
    names: Sequence[str] | None = None,
    implementation_loss: float = 0,
    linear: bool = True,
) -> list[LinkMode]:
    """
    Gets the modes (modulations and codes) of a standard at a symbol rate:
    the rate of information of each is the symbol rate times its spectral
    efficiency (information bits per symbol), and the energy per bit to noise
    density it requires is its published threshold plus an implementation
    loss. The thresholds of DVB-S2 (ETSI EN 302 307-1) are ideal, for normal
    frames without pilots; those of DVB-S2X (ETSI EN 302 307-2, the modes of
    64, 128, and 256 points of broadband links among them) are ideal, for
    normal frames of an AWGN linear channel, and include DVB-S2's; those of
    CCSDS codes are at the error rates their sources state. DVB-S2X's modes
    whose names end in -L are designed for linear channels, not for
    transponders driven near saturation (`linear=False` leaves them out).

    Args:
        standard (Literal["dvb-s2", "dvb-s2x", "ccsds"]): The standard.
        symbol_rate (float): The symbol rate (symbols per second).
        names (Sequence[str] | None): The names of the modes to get, or `None`
            for all of them.
        implementation_loss (float): The loss (dB) of a modem from the
            published thresholds.
        linear (bool): Whether to include the modes designed for linear
            channels (names ending in -L), when `names` is `None`.

    Returns:
        list[LinkMode]: The modes, by increasing rate.

    Raises:
        ValueError: If the standard or a name is not known.
    """
    standards = _load_standards()
    if standard not in standards:
        raise ValueError(
            f"unknown standard {standard!r}; known standards are {sorted(standards)}"
        )
    table = {}
    for included in standards[standard].get("includes", []):
        table |= {mode["name"]: mode for mode in standards[included]["modes"]}
    table |= {mode["name"]: mode for mode in standards[standard]["modes"]}
    if names is None:
        names = [name for name in table if linear or not name.endswith("-L")]
    unknown = [name for name in names if name not in table]
    if unknown:
        raise ValueError(
            f"unknown modes {unknown} of {standard!r}; known modes are {list(table)}"
        )
    modes = []
    for name in names:
        mode = table[name]
        efficiency = float(mode["spectral_efficiency"])
        if "required_ebn0" in mode:
            ebn0 = float(mode["required_ebn0"])
        else:
            ebn0 = float(mode["required_esn0"]) - 10 * np.log10(efficiency)
        modes.append(
            LinkMode(
                name=name,
                data_rate=symbol_rate * efficiency,
                required_ebn0=ebn0 + implementation_loss,
            )
        )
    return sorted(modes, key=lambda mode: mode.data_rate)
