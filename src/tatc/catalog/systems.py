"""
Schemas of catalog systems in general and of satellite systems, with their
spacecraft, and the satellites built from them. The orbits of satellite systems
are in `tatc.catalog.system_orbits`, and networks of stations are in
`tatc.catalog.networks`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from datetime import date, datetime, timedelta
from typing import Any, Literal

from pydantic import Field, model_validator

from .._core.warnings import warn
from ..schemas import (
    AttitudeSchedule,
    GeneralPerturbationsOrbit,
    GroundStation,
    RepeatGroundTrackOrbit,
    Satellite,
)
from ..schemas.architecture import Relay
from ..schemas.space.base import AllAttitudes
from ._base import CatalogModel, as_list, get_digest
from ._deferred import get_loader
from .records import ValidationRecord
from .specifications import (
    Provenance,
    RelayServiceSpecification,
    SpacecraftCommunicationsSpecification,
    SpacecraftResourceSpecification,
)
from .standard import EntryValidation, Grade, Tier, _TieredEntry
from .system_configurations import OrbitConfiguration, _SystemConfiguration
from .system_standard import (
    SystemClass,
    SystemGrade,
    evaluate_system,
    get_orbit_type,
    get_system_gates,
)


class Spacecraft(CatalogModel):
    """
    A satellite of a system, with its status on a date. Instrument entries refer
    to the satellites that carry them by identifier.
    """

    id: str = Field(..., description="Spacecraft identifier.")
    name: str = Field(..., description="Spacecraft name.")
    norad_id: int = Field(
        ...,
        gt=0,
        description="NORAD catalog number, from which to obtain current orbital "
        + "elements, which are not cataloged because they age (the catalog's "
        + "orbits are idealized).",
    )
    status: Literal["operational", "extended", "storage", "retired"] = Field(
        ...,
        description="The status on the date `as_of` (`storage` for a spare kept "
        + "in orbit, out of service), which selects the satellites built by "
        + "default (those neither retired nor in storage) but is not a value of "
        + "a configuration (its tests include every spacecraft).",
    )
    as_of: date = Field(..., description="The date of the status.")
    resources: SpacecraftResourceSpecification | None = Field(
        default=None,
        description="The spacecraft's mass, power, design life, and data "
        + "handling, with their provenance, which the satellites built of it "
        + "have (see `SatelliteSystem.build`). They are not validated and are "
        + "not part of a configuration's digest.",
    )
    communications: SpacecraftCommunicationsSpecification | None = Field(
        default=None,
        description="The spacecraft's transmitters and when it downlinks the "
        + "data it observes during a contact, with their provenance, which the "
        + "satellites built of it have (see `SatelliteSystem.build`, "
        + "`tatc.analysis.compute_data_flow`, and "
        + "`tatc.analysis.evaluate_architecture`). They are not validated and "
        + "are not part of a configuration's digest.",
    )


class SystemEntry(_TieredEntry, CatalogModel):
    """
    A system of a past or present program, in configurations validated against
    reference data, from which to build the platforms of baseline systems in
    pre-phase A studies: a `SatelliteSystem`, a `RadarNetwork`, a
    `SurfaceNetwork`, or a `GroundNetwork`, parsed by its `system_class` with
    `parse_system`.
    """

    id: str = Field(..., description="Entry identifier.")
    name: str = Field(..., description="System name.")
    aliases: tuple[str, ...] = Field(default=(), description="Other names.")
    system_class: SystemClass = Field(..., description="System class.")
    selection: str = Field(..., description="Why the system is cataloged.")
    operator: str = Field(..., description="The organizations that operate it.")
    default_configuration: str = Field(
        ..., description="The configuration used if none is specified."
    )
    configurations: dict[str, _SystemConfiguration] = Field(
        ..., min_length=1, description="The ways of modeling it, by identifier."
    )
    limitations: tuple[str, ...] = Field(
        default=(), description="What no configuration represents."
    )
    record: ValidationRecord | None = Field(
        default=None, description="The results of its validation."
    )

    @model_validator(mode="before")
    @classmethod
    def _check_class(cls, data: Any) -> Any:
        if cls is SystemEntry:
            raise TypeError(
                "a SystemEntry is a SatelliteSystem, RadarNetwork, "
                "SurfaceNetwork, or GroundNetwork: parse one with parse_system"
            )
        return data

    @model_validator(mode="after")
    def _check_entry(self) -> SystemEntry:
        if self.default_configuration not in self.configurations:
            raise ValueError("default_configuration is not a configuration")
        for configuration in self.configurations.values():
            # checks that the class has gates at this grade
            get_system_gates(self.system_class, configuration.grade)
        if self.record is not None:
            self._check_record()
        return self

    def _get_platforms(self) -> set[str]:
        """
        Gets the platforms that a record may name.
        """
        return {self.id}

    def _check_record(self) -> None:
        """
        Checks that the record is of this system's configurations and platforms.
        """
        if self.record.entry_id != self.id:
            raise ValueError("the record belongs to a different system")
        unknown = set(self.record.configurations) - set(self.configurations)
        if unknown:
            raise ValueError(f"records of unknown {sorted(unknown)}")
        platforms = self._get_platforms()
        for key, record in self.record.configurations.items():
            if not set(record.platforms) <= platforms:
                raise ValueError(
                    f"{key}: the record's platforms {list(record.platforms)} are "
                    f"not of the system, {sorted(platforms)}"
                )
            if record.transfers:
                raise ValueError(f"{key}: a system's record has no transfers")

    @property
    def validation(self) -> EntryValidation:
        """
        The validation status of this system, computed from its records and the
        standard rather than declared (see
        `tatc.catalog.system_standard.evaluate_system`).
        """
        return evaluate_system(self)

    def get_digest(self, configuration: str) -> str:
        """
        Gets the digest of the values of a configuration that affect analysis
        results, with which a validation record identifies the configuration it
        tested.

        Args:
            configuration (str): The identifier of the configuration.

        Returns:
            str: The digest.
        """
        return get_digest(
            {
                **self.configurations[configuration].get_content(),
                **self._get_shared_content(),
            }
        )

    def _get_shared_content(self) -> dict[str, Any]:
        """
        Gets the values of the entry that every configuration uses (such as a
        network's table of stations), which are part of their digests.
        """
        return {}

    def _get_shared_provenance(self) -> list[Provenance]:
        """
        Gets the provenance of the entry's values that every configuration uses,
        from which their tests are held out.
        """
        return []

    def get_holdout_gap(
        self,
        configuration: str,
        period: str,
        platform_periods: Mapping[str, str] | None = None,
        *,
        platforms: Sequence[str] | None = None,
    ) -> int | None:
        """
        Gets the days between the data to which a configuration's values were
        fitted and the data of a test (see
        `_SystemConfiguration.get_holdout_gap`).

        Args:
            configuration (str): The identifier of the configuration.
            period (str): The period of the data of the test (see `Period`).
            platform_periods (Mapping[str, str] | None): The period of each
                tested platform's data, if they differ.
            platforms (Sequence[str] | None): The platforms tested, if not
                every platform of the configuration.

        Returns:
            int | None: The days, or `None` if no value was fitted.
        """
        return self.configurations[configuration].get_holdout_gap(
            period,
            platform_periods,
            platforms=platforms,
            others=self._get_shared_provenance(),
        )

    def get_member_names(self) -> dict[str, str]:
        """
        Gets the names of the system's members (its spacecraft, or its
        stations) by their identifiers. Satellites are built under their names
        (such as "NOAA-20"), and stations under their identifiers (such as
        "KTLX"), as they are known.

        Returns:
            dict[str, str]: The names, by identifier.
        """
        raise NotImplementedError

    def get_member_id(self, member: str) -> str:
        """
        Gets the identifier of a member given by its identifier or name
        (ignoring case), such as the name of a built satellite.

        Args:
            member (str): The identifier or name.

        Returns:
            str: The identifier.

        Raises:
            KeyError: If the system has no such member.
            ValueError: If several members have the name (such as the radars of
                Portland, Maine, and Portland, Oregon), or identifiers that
                differ from the one given only in case.
        """
        (identifier,) = self._find_members([member])
        if identifier is None:
            raise KeyError(f"{self.id} has no member {member!r}")
        return identifier

    def _find_members(self, members: Iterable[str]) -> list[str | None]:
        """
        Finds the identifiers of members given by their identifiers or names
        (ignoring case, unless an identifier is given exactly: those of some
        members differ only in case), or `None` for each that the system does
        not have.

        Raises:
            ValueError: If several members have a name, or an identifier that
                is not given exactly.
        """
        names = self.get_member_names()
        identifiers: dict[str, list[str]] = {}
        for identifier in names:
            identifiers.setdefault(identifier.casefold(), []).append(identifier)
        named: dict[str, list[str]] = {}
        for identifier, name in names.items():
            named.setdefault(str(name).casefold(), []).append(identifier)
        found: list[str | None] = []
        for member in members:
            wanted = member.casefold()
            matches = (
                [member]
                if member in names
                else identifiers.get(wanted) or named.get(wanted, [None])
            )
            if len(matches) > 1:
                raise ValueError(
                    f"{self.id} has several members named {member!r}: give the "
                    f"identifier, one of {matches}"
                )
            found.append(matches[0])
        return found

    def _check_distinct(self, members: Sequence[str]) -> None:
        """
        Checks that members to build, by their identifiers, are given once.
        """
        if len(set(members)) != len(members):
            repeated = sorted({m for m in members if members.count(m) > 1})
            raise ValueError(
                f"members of {self.id} are given more than once: {repeated}"
            )

    def _select(
        self, configuration: str | None, grade: SystemGrade | str | None
    ) -> str:
        """
        Selects the configuration to build (see `select_configuration`), with a
        warning if it is not validated.
        """
        key = self.select_configuration(configuration, grade=grade)
        validation = self.validation.configurations[key]
        if validation.tier != Tier.VALIDATED:
            warn(
                f"{self.id}:{key} is {validation.tier.value}, not validated: "
                f"{'; '.join(validation.gaps)}",
            )
        return key

    def get_members(self) -> list[str]:
        """
        Gets the identifiers of the system's members: its spacecraft, or its
        stations.

        Returns:
            list[str]: The identifiers.
        """
        return list(self.get_member_names())

    def get_default_members(self) -> list[str]:
        """
        Gets the identifiers of the members built by default: the spacecraft
        that are neither retired nor in storage, or every station.

        Returns:
            list[str]: The identifiers.
        """
        return self.get_members()

    def summarize(self) -> dict[str, Any]:
        """
        Summarizes the system, as a row of a table of systems (such as
        `pandas.DataFrame([s.summarize() for s in list_systems()])`).

        Returns:
            dict[str, Any]: Its `system` (identifier), `name`, `class`,
            validation `tier`, `configurations` (comma-separated), number of
            `members` (spacecraft or stations), number of those built by
            default (`active`: spacecraft neither retired nor in storage, or
            every station), and `role` (`observing`, `transmitting` for
            navigation satellites, `relaying` for data relay satellites, or
            `receiving` for ground stations).
        """
        return {
            "system": self.id,
            "name": self.name,
            "class": self.system_class.value,
            "tier": self.validation.tier.value,
            "configurations": ", ".join(self.configurations),
            "members": len(self.get_members()),
            "active": len(self.get_default_members()),
            "role": getattr(
                self,
                "role",
                (
                    "receiving"
                    if self.system_class == SystemClass.GROUND_NETWORK
                    else "observing"
                ),
            ),
        }

    def select_configuration(
        self,
        configuration: str | None = None,
        *,
        grade: SystemGrade | str | None = None,
    ) -> str:
        """
        Selects a configuration: the one named, or else the default if it
        serves the grade (if any), or else the first that serves the grade.

        Args:
            configuration (str | None): The identifier of a configuration.
            grade (SystemGrade | str | None): The grade of the use.

        Returns:
            str: The identifier of the configuration.

        Raises:
            ValueError: If the configuration is unknown or does not serve the
                grade, or no configuration serves the grade.
        """
        if configuration is not None:
            if configuration not in self.configurations:
                raise ValueError(
                    f"{self.id} has no configuration {configuration!r}: "
                    f"{sorted(self.configurations)}"
                )
            if grade is not None and not self.configurations[configuration].serves(
                grade
            ):
                raise ValueError(
                    f"{self.id}:{configuration} does not serve the "
                    f"{SystemGrade(grade).value} grade"
                )
            return configuration
        if grade is None or self.configurations[self.default_configuration].serves(
            grade
        ):
            return self.default_configuration
        for key, candidate in self.configurations.items():
            if candidate.serves(grade):
                return key
        raise ValueError(
            f"{self.id} has no configuration that serves the "
            f"{SystemGrade(grade).value} grade"
        )


class SatelliteSystem(SystemEntry):
    """
    A satellite program: its spacecraft, and the orbits of its configurations.
    """

    system_class: Literal[
        SystemClass.SUN_SYNCHRONOUS, SystemClass.INCLINED, SystemClass.GEOSTATIONARY
    ] = Field(..., description="System class.")
    spacecraft: tuple[Spacecraft, ...] = Field(
        ..., min_length=1, description="The satellites of the system."
    )
    role: Literal["observing", "transmitting", "relaying"] = Field(
        default="observing",
        description="What the satellites do: `observing`, carrying the instruments "
        + "of the instrument catalog that list them; `transmitting`, as the "
        + "navigation satellites whose signals radio occultation receivers sound "
        + "(see `tatc.analysis.collect_ro_observations`), which carry none; or "
        + "`relaying`, as data relay satellites, which carry none and relay the "
        + "data of other satellites to the ground (see `build_relay`).",
    )
    configurations: dict[str, OrbitConfiguration] = Field(
        ..., min_length=1, description="The ways of modeling it, by identifier."
    )
    services: dict[str, RelayServiceSpecification] = Field(
        default={},
        description="The services of a relaying system, by identifier (such as "
        + "a single access service in a band), each with the antennas and "
        + "receivers of its satellites (see `build_relay`). They are not "
        + "validated and are not part of a configuration's digest.",
    )

    @model_validator(mode="after")
    def _check_services(self) -> SatelliteSystem:
        if self.services and self.role != "relaying":
            raise ValueError("only a relaying system has services")
        return self

    @model_validator(mode="after")
    def _check_orbits(self) -> SatelliteSystem:
        spacecraft = {s.id for s in self.spacecraft}
        if len(spacecraft) != len(self.spacecraft):
            raise ValueError("spacecraft identifiers must be distinct")
        for key, configuration in self.configurations.items():
            unknown = set(configuration.orbits) - spacecraft
            if unknown:
                raise ValueError(f"{key}: unknown spacecraft {sorted(unknown)}")
            wanted = get_orbit_type(self.system_class, configuration.grade)
            for name, orbit in configuration.orbits.items():
                if orbit.type != wanted:
                    raise ValueError(
                        f"{key}: {name}'s orbit at the "
                        f"{configuration.grade.value} grade of a "
                        f"{self.system_class.value} system is of type {wanted}"
                    )
                if isinstance(orbit, RepeatGroundTrackOrbit) and (
                    orbit.is_sun_synchronous()
                    != (self.system_class == SystemClass.SUN_SYNCHRONOUS)
                ):
                    raise ValueError(
                        f"{key}: {name}'s repeat orbit has an inclination only "
                        "if it is not sun-synchronous"
                    )
        return self

    def _get_platforms(self) -> set[str]:
        return {s.id for s in self.spacecraft}

    def get_member_names(self) -> dict[str, str]:
        return {s.id: s.name for s in self.spacecraft}

    def get_default_members(self) -> list[str]:
        return [s.id for s in self.spacecraft if s.status not in ("retired", "storage")]

    def get_spacecraft(self, spacecraft: str) -> Spacecraft:
        """
        Gets a spacecraft of this system by its identifier or name (ignoring
        case).

        Args:
            spacecraft (str): The identifier or name of the spacecraft.

        Returns:
            Spacecraft: The spacecraft.

        Raises:
            KeyError: If the system has no such spacecraft.
        """
        wanted = spacecraft.casefold()
        for candidate in self.spacecraft:
            if wanted in (candidate.id.casefold(), candidate.name.casefold()):
                return candidate
        raise KeyError(
            f"{self.id} has no spacecraft {spacecraft!r}: "
            f"{[s.id for s in self.spacecraft]}"
        )

    def get_payload_references(self, spacecraft: str) -> list[str]:
        """
        Gets the instrument catalog's entries that list a spacecraft of this
        system, including those of limb sounders, radio occultation
        receivers, and GNSS reflectometry receivers (see
        `tatc.schemas.LimbSounder`, `tatc.schemas.OccultationReceiver`, and
        `tatc.schemas.ReflectometryReceiver`).

        Args:
            spacecraft (str): The identifier or name of the spacecraft.

        Returns:
            list[str]: The identifiers of the entries.
        """
        spacecraft_id = self.get_spacecraft(spacecraft).id
        return [entry.id for entry in get_loader().find_entries(platform=spacecraft_id)]

    def _get_references(
        self, payload: bool | str | Sequence[str], members: list[str]
    ) -> dict[str, list[str]]:
        """
        Gets the references of the instrument catalog that each member carries:
        its cataloged instruments, or those given that list it.
        """
        if payload is False:
            return {member: [] for member in members}
        if payload is True:
            return {member: self.get_payload_references(member) for member in members}
        # (a reference may name a configuration after a colon; one given twice
        # is kept, for `build_payload` to reject)
        platforms = [
            (reference, get_loader().find_reference(reference)[0].platforms)
            for reference in as_list(payload)
        ]
        carried = {
            member: [ref for ref, listed in platforms if member in listed]
            for member in members
        }
        uncarried = [
            ref
            for ref, _ in platforms
            if not any(ref in references for references in carried.values())
        ]
        if uncarried:
            raise ValueError(
                f"no satellite built of {self.id} carries {uncarried} (see "
                "get_payload_references)"
            )
        return carried

    def _get_built_members(
        self, key: str | None, element_sets: Mapping[int, Sequence[str]] | None
    ) -> list[str]:
        """
        Gets the spacecraft built by default: those of a configuration, or with
        element sets, neither retired nor in storage (with a warning naming
        those without element sets).
        """
        if element_sets is None:
            members = [
                m
                for m in self.get_default_members()
                if m in self.configurations[key].orbits
            ]
            if not members:
                raise ValueError(
                    f"every spacecraft of {self.id}:{key} is retired or in "
                    "storage; give members"
                )
            return members
        defaults = [self.get_spacecraft(m) for m in self.get_default_members()]
        members = [s.id for s in defaults if s.norad_id in element_sets]
        if not members:
            raise ValueError(
                f"no spacecraft of {self.id} that is neither retired nor in "
                "storage has element sets; give members"
            )
        absent = [s.name for s in defaults if s.norad_id not in element_sets]
        if absent:
            warn(f"{self.id}: no element sets of {absent}, which are not built")
        return members

    @staticmethod
    def _build_element_set_orbits(
        spacecraft: list[Spacecraft], element_sets: Mapping[int, Sequence[str]]
    ) -> list[GeneralPerturbationsOrbit]:
        """
        Builds the orbits of spacecraft from their element sets, by NORAD
        catalog number.
        """
        absent = [
            f"{s.name} ({s.norad_id})"
            for s in spacecraft
            if s.norad_id not in element_sets
        ]
        if absent:
            raise ValueError(f"no element sets of {absent}")
        return [
            GeneralPerturbationsOrbit.from_tle(list(element_sets[s.norad_id]))
            for s in spacecraft
        ]

    def build(
        self,
        configuration: str | None = None,
        *,
        grade: SystemGrade | str | None = None,
        members: str | Sequence[str] | None = None,
        epoch: datetime | None = None,
        start: datetime | None = None,
        end: datetime | None = None,
        payload: bool | str | Sequence[str] | None = None,
        time_step: float | None = None,
        instrument_grade: Grade | str | None = None,
        attitude: AllAttitudes | AttitudeSchedule | None = None,
        element_sets: Mapping[int, Sequence[str]] | None = None,
    ) -> list[Satellite]:
        """
        Builds the satellites of a configuration (see `select_configuration`),
        named by their spacecraft's `name`, with their spacecraft's `resources`
        (if cataloged), with the orbits of
        `OrbitConfiguration.build_orbits`: an orbit at the plane grade is built
        at the `epoch` (by default, the `start`), with the relative phases of a
        constellation whose operator maintains them, or else with phases (and,
        for inclined orbits, nodes) spaced evenly among the satellites built; a
        geostationary orbit or one maintained on a repeat ground track is built
        for any epoch. With `element_sets` (such as those of
        `tatc.utils.read_element_sets`), the satellites instead have the orbits
        of their spacecraft's element sets, found by NORAD catalog number (see
        `tatc.schemas.GeneralPerturbationsOrbit.from_tle`), and no
        configuration is selected. Satellites carry the instruments of the instrument
        catalog's entries that list them (see `get_payload_references`), built
        with `tatc.catalog.build_payload` for the spacecraft, when a `time_step`
        is given (most imagers and sounders tailor a field of view to it),
        including limb sounders and radio occultation receivers (whose
        observations `tatc.analysis.collect_limb_soundings` and
        `tatc.analysis.collect_occultations` collect). A configuration that is
        not validated warns. A satellite that carries none has TAT-C's default
        instrument, which observes within a field of regard of 180 degrees,
        with a warning, as do the satellites of a system whose `role` is
        `transmitting` (such as those of a navigation system, the transmitters
        of `tatc.analysis.collect_occultations`; see
        `tatc.catalog.get_transmitters`) or `relaying` (see `build_relay`),
        without one.

        Args:
            configuration (str | None): The configuration, if not selected by
                grade.
            grade (SystemGrade | str | None): The grade of the use, if any.
            members (str | Sequence[str] | None): The identifiers (or names) of
                the spacecraft to build, in the order of the satellites. By
                default, the spacecraft of the configuration that are neither
                retired nor in storage.
            epoch (datetime | None): The epoch of orbits at the plane grade (or
                of geostationary orbits).
            start (datetime | None): The start of the analysis, for instruments
                that schedule their tilt by day, and the default epoch.
            end (datetime | None): The end of the analysis, for instruments that
                schedule their tilt by day.
            payload (bool | str | Sequence[str] | None): Whether satellites
                carry their cataloged instruments, or the references of the
                instrument catalog to carry (such as `["viirs", "atms:swath"]`,
                see `tatc.catalog.build_payload`), each on the satellites its
                entry lists. By default, their cataloged instruments if a
                `time_step` is given, or else none (with a warning).
            time_step (float | None): The analysis time step (seconds), for
                instruments that tailor a field of view to it (most imagers and
                sounders that scan across track).
            instrument_grade (Grade | str | None): The grade of the instruments'
                configurations, if any (see `tatc.catalog.build_payload`).
            attitude (AllAttitudes | AttitudeSchedule | None): The attitude of
                the satellites, if not their instruments' (see
                `tatc.catalog.build_payload`), also of those that carry none.
            element_sets (Mapping[int, Sequence[str]] | None): The lines of
                the element sets of satellites, by NORAD catalog number, whose
                orbits the satellites built have instead of a configuration's;
                by default, the spacecraft built are then those neither retired
                nor in storage that have element sets (with a warning naming
                those that do not).

        Returns:
            list[Satellite]: The satellites.

        Raises:
            ValueError: If a member has no orbit in the configuration (or no
                element sets) or is given more than once, an orbit needs an
                epoch, every spacecraft of the configuration is retired or in
                storage (or none that is not has element sets) and no members
                are given, a given reference is carried by no satellite built,
                an instrument needs a time step, or element sets are given with
                a configuration, grade, or epoch.
            KeyError: If a member is not a spacecraft of the system.
        """
        if element_sets is not None and (
            configuration is not None or grade is not None or epoch is not None
        ):
            raise ValueError(
                "element sets give the orbits: give no configuration, grade, or epoch"
            )
        key = None if element_sets is not None else self._select(configuration, grade)
        if self.role in ("transmitting", "relaying"):
            if payload not in (None, False):
                kind = "transmitters" if self.role == "transmitting" else "relays"
                raise ValueError(
                    f"{self.id}'s satellites are {kind}, which carry no "
                    "cataloged instruments"
                )
            payload = False
        if payload is None:
            payload = time_step is not None
            if not payload:
                warn(
                    "the satellites carry no cataloged instruments without a "
                    "time_step (give one, or payload=False)",
                )
        if members is None:
            members = self._get_built_members(key, element_sets)
        spacecraft = [self.get_spacecraft(member) for member in as_list(members)]
        ids = [s.id for s in spacecraft]
        self._check_distinct(ids)
        references = self._get_references(payload, ids)
        orbits = (
            self.configurations[key].build_orbits(ids, epoch or start)
            if element_sets is None
            else self._build_element_set_orbits(spacecraft, element_sets)
        )
        satellites = []
        for member, orbit in zip(spacecraft, orbits):
            resources = (
                None if member.resources is None else member.resources.to_resources()
            )
            communications = (
                None
                if member.communications is None
                else member.communications.to_communications()
            )
            if not references[member.id]:
                if payload is not False:
                    carried = (
                        "no cataloged instrument"
                        if payload is True
                        else "none of the instruments given"
                    )
                    warn(
                        f"{member.name} carries {carried}, so it has TAT-C's "
                        "default instrument (a field of regard of 180 deg)",
                    )
                satellites.append(
                    Satellite(
                        name=member.name,
                        orbit=orbit,
                        attitude=attitude,
                        resources=resources,
                        communications=communications,
                    )
                )
                continue
            try:
                built = get_loader().build_payload(
                    references[member.id],
                    orbit=orbit,
                    grade=instrument_grade,
                    time_step=time_step,
                    attitude=attitude,
                    platform=member.id,
                    start=start,
                    end=end,
                )
            except ValueError as error:
                if time_step is None and "time step" in str(error):
                    raise ValueError(
                        f"{member.name}'s instruments need build(time_step=...), the "
                        f"time step of the analysis: {error}"
                    ) from error
                raise
            satellites.append(
                built.to_satellite(
                    orbit,
                    name=member.name,
                    resources=resources,
                    communications=communications,
                )
            )
        return satellites

    def build_relay(
        self,
        configuration: str | None = None,
        *,
        grade: SystemGrade | str | None = None,
        members: str | Sequence[str] | None = None,
        epoch: datetime | None = None,
        name: str | None = None,
        ground_stations: Sequence[GroundStation] = (),
        min_grazing_altitude: float = 0,
        max_range: float | None = None,
        min_access_time: timedelta = timedelta(0),
        service: str | None = None,
        element_sets: Mapping[int, Sequence[str]] | None = None,
    ) -> Relay:
        """
        Builds the relay of a system whose `role` is `relaying` (see
        `tatc.schemas.Relay`): its satellites (see `build`), which satellites of
        an architecture contact by line of sight (see
        `tatc.analysis.collect_relay_contacts`). Without `ground_stations`, each
        relay satellite is assumed to be always in contact with the ground (as
        those of a geostationary relay are with the terminals that serve them).

        Args:
            configuration (str | None): The configuration, if not selected by
                grade.
            grade (SystemGrade | str | None): The grade of the use, if any.
            members (str | Sequence[str] | None): The identifiers (or names) of
                the spacecraft to build, by default those neither retired nor
                in storage.
            epoch (datetime | None): The epoch of the orbits, if needed.
            name (str | None): The name of the relay, by default the system's
                identifier.
            ground_stations (Sequence[GroundStation]): The ground stations that
                receive the relay's data, if any.
            min_grazing_altitude (float): The minimum altitude (meters) of the
                line of sight between a satellite and a relay satellite.
            max_range (float | None): The maximum range (meters), if any.
            min_access_time (timedelta): The minimum duration of a contact.
            service (str | None): The service (see `services`) whose antennas
                and receivers the relay's satellites have (see
                `tatc.schemas.RelayCommunications`), or `None` for none (any
                number of antennas, without a link budget).
            element_sets (Mapping[int, Sequence[str]] | None): The lines of
                the element sets of the relay satellites, by NORAD catalog
                number, if their orbits are not a configuration's (see
                `build`).

        Returns:
            Relay: The relay.

        Raises:
            ValueError: If the system's role is not `relaying`, or the service
                is unknown.
        """
        if self.role != "relaying":
            raise ValueError(
                f"{self.id}'s satellites are not relays (its role is {self.role})"
            )
        if service is not None and service not in self.services:
            raise ValueError(
                f"{self.id} has no service {service!r}; its services are "
                + f"{sorted(self.services)}"
            )
        satellites = self.build(
            configuration,
            grade=grade,
            members=members,
            epoch=epoch,
            payload=False,
            element_sets=element_sets,
        )
        return Relay(
            name=self.id if name is None else name,
            satellites=satellites,
            ground_stations=list(ground_stations),
            min_grazing_altitude=min_grazing_altitude,
            max_range=max_range,
            min_access_time=min_access_time,
            communications=(
                None if service is None else self.services[service].to_communications()
            ),
        )
