"""
Schemas of catalog entries of validated instruments, in configurations, and the
payloads built from them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import copy
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import datetime
from typing import Any, Literal

from pydantic import Field, model_validator

from .._core.warnings import warn
from ..schemas import (
    Attitude,
    AttitudeSchedule,
    GlintAttitude,
    Instrument,
    Satellite,
    TargetAttitude,
)
from ..schemas.communication import SpacecraftCommunications
from ..schemas.orbit import AllOrbits
from ..schemas.resources import (
    InstrumentPerformance,
    InstrumentResources,
    SpacecraftResources,
)
from ..schemas.space.base import AllAttitudes
from ..utils import VelocityFrame, compute_along_track_field_of_view
from ._base import CatalogModel, get_digest
from ._deferred import get_loader
from .records import ValidationRecord, _get_days_apart
from .soundings import AllSoundings, LimbScan, Occultation, Reflection
from .specifications import (
    InstrumentSpecification,
    PerformanceSpecification,
    Provenance,
    ResourceSpecification,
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
from .systems import Spacecraft
from .tilt_schedules import TiltSchedule

# the kind of sounding of the classes of sounders, by class
_SOUNDING_TYPES = {
    InstrumentClass.LIMB: "limb",
    InstrumentClass.OCCULTATION: "occultation",
    InstrumentClass.REFLECTOMETRY: "reflectometry",
}


# the attitudes that a configuration may give, by their `type`
_ATTITUDE_TYPES = {
    "attitude": Attitude,
    "glint": GlintAttitude,
    "target": TargetAttitude,
}


class Configuration(CatalogModel):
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
        return get_digest(content)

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


class DataProduct(CatalogModel):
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
    """The configurations, as ``entry:configuration``."""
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


class InstrumentEntry(_TieredEntry, CatalogModel):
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
        return [get_loader().get_spacecraft(platform) for platform in self.platforms]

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
        return get_loader().find_platform(platform)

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
