"""
Object schemas for catalog systems: satellite programs, radar networks, and
surface networks, in configurations validated against reference data (such as
the element sets of satellites, or the metadata of stations), and the platforms
built from them. The orbits of satellite systems are in
`tatc.catalog.system_orbits`. Their records are those of instrument entries
(`tatc.catalog.records`), and their standard is `tatc.catalog.system_standard`.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
import hashlib
import io
import pathlib
from collections.abc import Iterable, Mapping, Sequence
from datetime import date, datetime, timedelta
from typing import Annotated, Any, ClassVar, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from pydantic import Field, TypeAdapter, model_validator
from shapely.geometry.base import BaseGeometry

from .._core.warnings import warn
from ..analysis import collect_downlinks, schedule_contacts
from ..schemas import (
    AttitudeSchedule,
    GeneralPerturbationsOrbit,
    GroundStation,
    InSituInstrument,
    RadarStation,
    RepeatGroundTrackOrbit,
    Satellite,
    SurfacePlatform,
)
from ..schemas.architecture import Relay
from ..schemas.orbit import AllOrbits
from ..schemas.space.base import AllAttitudes
from ..schemas.surface.radar import RadarBand
from ..utils import compute_geoid_height
from .records import ValidationRecord, _CatalogModel, _get_days_apart, _get_digest
from .schemas import (
    InstrumentSpecification,
    Provenance,
    RelayServiceSpecification,
    SpacecraftCommunicationsSpecification,
    SpacecraftResourceSpecification,
    StationCommunicationsSpecification,
    _check_provenance,
    _loader,
)
from .standard import EntryValidation, Grade, Tier, _TieredEntry
from .system_orbits import (
    RELATIVE_VALUES,
    CatalogOrbit,
    InclinedPlane,
    SunSynchronousPlane,
    get_orbit_values,
)
from .system_standard import (
    SystemClass,
    SystemGrade,
    evaluate_system,
    get_orbit_type,
    get_system_gates,
    serves_system,
)

_TABLES = pathlib.Path(__file__).parents[1] / "resources" / "systems" / "tables"


class Spacecraft(_CatalogModel):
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


def _as_list(values: str | Sequence[str]) -> list[str]:
    """Gets identifiers given as one string or a sequence of strings."""
    return [values] if isinstance(values, str) else list(values)


def _get_measured(provenances: Iterable[Provenance]) -> list[Provenance]:
    """Gets the provenance of the values fitted to reference data."""
    return [p for p in provenances if p.kind == "measured"]


class _SystemConfiguration(_CatalogModel):
    """
    Base class of system configurations.
    """

    grade: SystemGrade = Field(..., description="The use for which it is validated.")
    description: str = Field(..., description="What the configuration represents.")
    limitations: tuple[str, ...] = Field(
        default=(), description="What it does not represent."
    )

    def get_fitted(self, platform: str | None = None) -> list[Provenance]:
        """
        Gets the provenance of the values fitted to reference data: of a
        platform's values, for a configuration whose values are each
        platform's, or else of all of them.

        Args:
            platform (str | None): The identifier of a tested platform, if any.

        Returns:
            list[Provenance]: The provenance of the fitted values.
        """
        raise NotImplementedError

    def get_content(self) -> dict[str, Any]:
        """
        Gets the values that affect analysis results.

        Returns:
            dict[str, Any]: The values.
        """
        raise NotImplementedError

    def get_tested_platforms(self) -> list[str]:
        """
        Gets the platforms on which the configuration is tested: its spacecraft,
        or, for a network, nothing (its record names the network).

        Returns:
            list[str]: The identifiers.
        """
        return []

    def get_relative_values(self) -> tuple[str, ...]:
        """
        Gets the values of the orbits relative to each other that the
        configuration gives (`phase`, `right_ascension_ascending_node`), whose
        gates the standard applies too: none, but for orbits.

        Returns:
            tuple[str, ...]: The names of the values.
        """
        return ()

    def get_holdout_gap(
        self,
        period: str,
        platform_periods: Mapping[str, str] | None = None,
        *,
        platforms: Sequence[str] | None = None,
        others: Sequence[Provenance] = (),
    ) -> int | None:
        """
        Gets the days between the data to which values were fitted and the data
        of a test: the least days between the nearest days of the periods of the
        data to which values were fitted and of the data with which they were
        tested. A spacecraft's values are compared with its own test data (from
        `platform_periods`, if given, or else `period`).

        Args:
            period (str): The period of the data of the test (see `Period`).
            platform_periods (Mapping[str, str] | None): The period of each
                tested platform's data, if they differ (see
                `ConfigurationRecord.platform_periods`).
            platforms (Sequence[str] | None): The platforms tested, by default
                those of `platform_periods`, or else every platform of the
                configuration.
            others (Sequence[Provenance]): The provenance of other values
                tested with the configuration (such as a network's table).

        Returns:
            int | None: The days, or `None` if no value was fitted.
        """
        if platform_periods:
            periods = dict(platform_periods)
        else:
            tested = (
                self.get_tested_platforms() if platforms is None else list(platforms)
            )
            periods = dict.fromkeys(tested or [None], period)
        fitted = [
            (provenance, test_period)
            for platform, test_period in periods.items()
            for provenance in self.get_fitted(platform)
        ]
        fitted += [(p, period) for p in _get_measured(others)]
        if not fitted:
            return None
        return min(_get_days_apart(p.period, test) for p, test in fitted)

    def serves(self, grade: SystemGrade | str) -> bool:
        """
        Checks whether this configuration serves a use (see
        `tatc.catalog.system_standard.serves_system`).

        Args:
            grade (SystemGrade | str): The grade of the use.

        Returns:
            bool: `True`, if it serves the use.
        """
        return serves_system(self.grade, grade)


class OrbitConfiguration(_SystemConfiguration):
    """
    The orbits of a satellite system's spacecraft, as validated for a use.
    """

    orbits: dict[str, CatalogOrbit] = Field(
        ..., min_length=1, description="The orbit of each spacecraft, by identifier."
    )
    provenance: dict[str, dict[str, Provenance]] = Field(
        ...,
        description="The origin of each value of each orbit, by spacecraft and "
        + "field (`ascending_node` for both its time and longitude).",
    )

    @model_validator(mode="after")
    def _check_provenance(self) -> OrbitConfiguration:
        if set(self.provenance) != set(self.orbits):
            raise ValueError("each orbit needs provenance, by spacecraft")
        for spacecraft, orbit in self.orbits.items():
            _check_provenance(get_orbit_values(orbit), self.provenance[spacecraft])
        for field in RELATIVE_VALUES:
            given = {
                getattr(orbit, field) is not None
                for orbit in self.orbits.values()
                if field in type(orbit).model_fields
            }
            if len(given) > 1:
                raise ValueError(f"{field} is given for every orbit or for none")
        return self

    def get_relative_values(self) -> tuple[str, ...]:
        """
        Gets the values of the orbits relative to each other that the
        configuration gives (`phase`, `right_ascension_ascending_node`), which
        the standard tests.

        Returns:
            tuple[str, ...]: The names of the values.
        """
        return tuple(
            field
            for field in RELATIVE_VALUES
            if any(getattr(o, field, None) is not None for o in self.orbits.values())
        )

    def build_orbits(
        self, members: Sequence[str], epoch: datetime | None = None
    ) -> list[AllOrbits]:
        """
        Builds the orbits of spacecraft. An orbit at the plane grade is built at
        the epoch with its cataloged phase (and, for an inclined orbit, right
        ascension of ascending node), if any, or else with phases (and nodes)
        spaced evenly among the orbits built at the plane grade, so that
        satellites that share a plane are not built at the same position. A
        geostationary orbit, maintained at its longitude, is built at the epoch
        (or at `SLOT_EPOCH`), and an orbit maintained on a repeat ground track is
        pinned to its ascending node.

        Args:
            members (Sequence[str]): The identifiers of the spacecraft.
            epoch (datetime | None): The epoch of orbits at the plane grade.

        Returns:
            list[AllOrbits]: The orbits, in the order of the members.

        Raises:
            ValueError: If a spacecraft has no orbit, or an orbit at the plane
                grade has no epoch.
        """
        unknown = [m for m in members if m not in self.orbits]
        if unknown:
            raise ValueError(f"no orbits of {unknown} in this configuration")
        planes = [
            m
            for m in members
            if isinstance(self.orbits[m], (SunSynchronousPlane, InclinedPlane))
        ]
        if planes and epoch is None:
            raise ValueError(f"{planes[0]}'s orbit is built at an epoch (or start)")
        spread = {m: 360 * i / len(planes) for i, m in enumerate(planes)}
        orbits = []
        for member in members:
            orbit = self.orbits[member]
            phase = getattr(orbit, "phase", None)
            node = getattr(orbit, "right_ascension_ascending_node", None)
            orbits.append(
                orbit.build(
                    epoch,
                    phase=spread.get(member, 0) if phase is None else phase,
                    right_ascension_ascending_node=(
                        spread.get(member, 0) if node is None else node
                    ),
                )
            )
        return orbits

    def get_tested_platforms(self) -> list[str]:
        return list(self.orbits)

    def get_fitted(self, platform: str | None = None) -> list[Provenance]:
        values = (
            self.provenance.values()
            if platform is None
            else [self.provenance.get(platform, {})]
        )
        return _get_measured(p for value in values for p in value.values())

    def get_content(self) -> dict[str, Any]:
        return {
            "orbits": {
                key: orbit.model_dump(mode="json", exclude_none=True)
                for key, orbit in self.orbits.items()
            }
        }


class RadarConfiguration(_SystemConfiguration):
    """
    The scanning of a radar network's stations, as validated for a use, such as
    a volume coverage pattern of weather radars.
    """

    _VALUES: ClassVar[tuple[str, ...]] = (
        "band",
        "max_range",
        "min_elevation_angle",
        "max_elevation_angle",
        "beam_width",
    )

    band: RadarBand = Field(..., description="The frequency band.")
    max_range: float = Field(..., gt=0, description="Maximum slant range (meters).")
    min_elevation_angle: float = Field(
        ...,
        ge=-90,
        le=90,
        description="Lowest scanned elevation angle (degrees), unless a station "
        + "of the table gives its own.",
    )
    max_elevation_angle: float = Field(
        ..., ge=0, le=90, description="Highest scanned elevation angle (degrees)."
    )
    beam_width: float = Field(
        ..., ge=0, le=180, description="Half-power beam width (degrees)."
    )
    volume_coverage_patterns: tuple[int, ...] = Field(
        default=(),
        description="The volume coverage patterns that the configuration "
        + "represents, by number (such as 12 and 212), with which its coverage is "
        + "compared with the volumes the radars scanned (part of its digest, as "
        + "they select the volumes of its tests).",
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of each value, by field."
    )

    @model_validator(mode="after")
    def _check_values(self) -> RadarConfiguration:
        _check_provenance(set(self._VALUES), self.provenance)
        if self.max_elevation_angle < self.min_elevation_angle:
            raise ValueError("max_elevation_angle is below min_elevation_angle")
        return self

    def get_fitted(self, platform: str | None = None) -> list[Provenance]:
        del platform
        return _get_measured(self.provenance.values())

    def get_content(self) -> dict[str, Any]:
        return {
            "radar": self.model_dump(mode="json", include=set(self._VALUES)),
            "volume_coverage_patterns": list(self.volume_coverage_patterns),
        }


class SurfaceConfiguration(_SystemConfiguration):
    """
    The instruments of a surface network's stations, as validated for a use.
    """

    height: float = Field(
        ..., gt=0, description="Height (meters) of the instruments above the ground."
    )
    instruments: tuple[InstrumentSpecification, ...] = Field(
        ..., min_length=1, description="The instruments of each station."
    )
    provenance: dict[str, Provenance] = Field(
        ..., description="The origin of the height (`height`)."
    )

    @model_validator(mode="after")
    def _check_values(self) -> SurfaceConfiguration:
        _check_provenance({"height"}, self.provenance)
        return self

    def get_fitted(self, platform: str | None = None) -> list[Provenance]:
        del platform
        provenances = list(self.provenance.values()) + [
            provenance
            for instrument in self.instruments
            for provenance in instrument.provenance.values()
        ]
        return _get_measured(provenances)

    def get_content(self) -> dict[str, Any]:
        return {
            "height": self.height,
            "instruments": [
                {"type": i.type, "parameters": i.parameters} for i in self.instruments
            ],
        }


class GroundConfiguration(_SystemConfiguration):
    """
    The ground stations of a network that receive the data of a program's
    satellites, as validated for a use.
    """

    members: tuple[str, ...] = Field(
        default=(),
        description="The identifiers of the stations that serve the use (such "
        + "as a program), in order, or none for every station.",
    )
    min_elevation_angle: float = Field(
        ...,
        ge=0,
        le=90,
        description="The minimum elevation angle (degrees) of a contact.",
    )
    turnaround: float | None = Field(
        default=None,
        gt=0,
        description="The least time (seconds) between the contacts that a "
        + "satellite uses, such as for one contact per orbit (see "
        + "`GroundNetwork.collect_contacts`), or none for every contact.",
    )
    provenance: dict[str, Provenance] = Field(
        ...,
        description="The origin of the members (`members`, if given), the "
        + "minimum elevation angle (`min_elevation_angle`), and the turnaround "
        + "(`turnaround`, if given).",
    )

    @model_validator(mode="after")
    def _check_values(self) -> GroundConfiguration:
        _check_provenance(
            {"min_elevation_angle"}
            | ({"members"} if self.members else set())
            | ({"turnaround"} if self.turnaround is not None else set()),
            self.provenance,
        )
        return self

    def get_fitted(self, platform: str | None = None) -> list[Provenance]:
        del platform
        return _get_measured(self.provenance.values())

    def get_content(self) -> dict[str, Any]:
        content: dict[str, Any] = {
            "members": list(self.members),
            "min_elevation_angle": self.min_elevation_angle,
        }
        # (only if given, so that the digests of other configurations hold)
        if self.turnaround is not None:
            content["turnaround"] = self.turnaround
        return content


@functools.lru_cache(maxsize=None)
def _read_table(file: str) -> tuple[pd.DataFrame, str]:
    """
    Reads a table of stations and its digest (of its bytes, with line endings
    normalized, as git may check the file out with either).
    """
    content = (_TABLES / file).read_bytes().replace(b"\r\n", b"\n")
    table = pd.read_csv(
        io.BytesIO(content), dtype={"id": str, "name": str, "wban": str}
    )
    return table, hashlib.sha256(content).hexdigest()


class StationTable(_CatalogModel):
    """
    The stations of a network, in a table of comma-separated values: an
    identifier (`id`), `name`, `latitude` and `longitude` (decimal degrees),
    the elevation of the `ground` (meters above mean sea level, as published),
    and, for radars, the `height` (meters) of the antenna above the ground and
    an optional lowest elevation angle of the station's own
    (`min_elevation_angle`, degrees), or, for surface stations, an optional
    WBAN identifier (`wban`). Heights above mean sea level are converted
    to the WGS 84 ellipsoid with the EGM2008 geoid when stations are built (see
    `tatc.utils.compute_geoid_height`).
    """

    file: str = Field(..., description="The file, among the packaged tables.")
    as_of: date = Field(..., description="The date of the snapshot.")
    provenance: Provenance = Field(
        ...,
        description="Where the table comes from: `measured`, with the date of the "
        + "snapshot (`as_of`) as its period, so that tests of its stations' "
        + "positions and membership are held out from it.",
    )

    @model_validator(mode="after")
    def _check_table(self) -> StationTable:
        if not (_TABLES / self.file).is_file():
            raise ValueError(f"no packaged table {self.file!r}")
        if (
            self.provenance.kind == "measured"
            and self.provenance.period != self.as_of.isoformat()
        ):
            raise ValueError(
                f"the table's provenance has the period {self.provenance.period!r}, "
                f"not the date of its snapshot ({self.as_of})"
            )
        return self

    def load(self) -> pd.DataFrame:
        """
        Loads the table.

        Returns:
            pandas.DataFrame: A copy of the table.
        """
        return _read_table(self.file)[0].copy()

    @property
    def digest(self) -> str:
        """
        A digest of the table's contents.
        """
        return _read_table(self.file)[1]


class SystemEntry(_TieredEntry, _CatalogModel):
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
        return _get_digest(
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
                Portland, Maine, and Portland, Oregon).
        """
        (identifier,) = self._find_members([member])
        if identifier is None:
            raise KeyError(f"{self.id} has no member {member!r}")
        return identifier

    def _find_members(self, members: Iterable[str]) -> list[str | None]:
        """
        Finds the identifiers of members given by their identifiers or names
        (ignoring case), or `None` for each that the system does not have.

        Raises:
            ValueError: If several members have a name.
        """
        names = self.get_member_names()
        identifiers = {identifier.casefold(): identifier for identifier in names}
        named: dict[str, list[str]] = {}
        for identifier, name in names.items():
            named.setdefault(str(name).casefold(), []).append(identifier)
        found: list[str | None] = []
        for member in members:
            wanted = member.casefold()
            matches = (
                [identifiers[wanted]]
                if wanted in identifiers
                else named.get(wanted, [None])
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
        return [entry.id for entry in _loader().find_entries(platform=spacecraft_id)]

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
            (reference, _loader().find_reference(reference)[0].platforms)
            for reference in _as_list(payload)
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
        spacecraft = [self.get_spacecraft(member) for member in _as_list(members)]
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
                built = _loader().build_payload(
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


class _NetworkSystem(SystemEntry):
    """
    Base class of networks of stations, whose positions are in a table.
    """

    # the columns of the table that every station gives, and those it may give
    _REQUIRED_COLUMNS: ClassVar[tuple[str, ...]] = (
        "id",
        "name",
        "latitude",
        "longitude",
        "ground",
    )
    _OPTIONAL_COLUMNS: ClassVar[tuple[str, ...]] = ()

    stations: StationTable = Field(..., description="The stations of the network.")

    @model_validator(mode="after")
    def _check_stations(self) -> _NetworkSystem:
        table = self.stations.load()
        required = self._REQUIRED_COLUMNS
        missing = [c for c in required if c not in table.columns]
        unknown = [
            c for c in table.columns if c not in required + self._OPTIONAL_COLUMNS
        ]
        if missing or unknown:
            raise ValueError(
                f"the table of stations has columns {list(table.columns)}: "
                f"missing {missing}, unknown {unknown}"
            )
        if table["id"].duplicated().any() or table["id"].isna().any():
            raise ValueError("stations need distinct identifiers")
        if table[list(required)].isna().any().any():
            raise ValueError(f"stations need values of {list(required)}")
        if (
            not (table.latitude.abs() <= 90).all()
            or not (table.longitude.abs() <= 180).all()
        ):
            raise ValueError("stations need latitudes and longitudes in degrees")
        return self

    def get_member_names(self) -> dict[str, str]:
        table = self.stations.load()
        return dict(zip(table["id"], table["name"]))

    def _get_shared_content(self) -> dict[str, Any]:
        return {"table": self.stations.digest}

    def _get_shared_provenance(self) -> list[Provenance]:
        return [self.stations.provenance]

    def _select_stations(
        self,
        members: str | Sequence[str] | None,
        region: BaseGeometry | gpd.GeoSeries | gpd.GeoDataFrame | None,
        defaults: Sequence[str] = (),
    ) -> tuple[pd.DataFrame, np.ndarray]:
        """
        Selects the rows of stations to build, with the elevations (meters) of
        their ground above the WGS 84 ellipsoid: the members given, or else the
        `defaults` of a configuration, or else every station.
        """
        table = self.stations.load()
        if members is None and defaults:
            table = table.set_index("id", drop=False).loc[list(defaults)]
        elif members is not None:
            members = _as_list(members)
            identifiers = self._find_members(members)
            unknown = [m for m, i in zip(members, identifiers) if i is None]
            if unknown:
                raise ValueError(f"{self.id} has no stations {sorted(unknown)}")
            self._check_distinct(identifiers)
            # in the order of the members
            table = table.set_index("id", drop=False).loc[identifiers]
        if region is not None:
            within = _is_within(
                region, table.longitude.to_numpy(), table.latitude.to_numpy()
            )
            if members is not None and not within.all():
                warn(
                    f"stations {list(table.id[~within])} are not within the region",
                )
            table = table[within]
            if table.empty:
                warn(f"no stations of {self.id} are within the region")
        ground = table.ground.to_numpy() + compute_geoid_height(
            table.longitude.to_numpy(), table.latitude.to_numpy()
        )
        return table, np.atleast_1d(ground)


class RadarNetwork(_NetworkSystem):
    """
    A network of weather radars: its stations, and their scanning in each
    configuration.
    """

    _REQUIRED_COLUMNS: ClassVar[tuple[str, ...]] = (
        *_NetworkSystem._REQUIRED_COLUMNS,
        "height",
    )
    _OPTIONAL_COLUMNS: ClassVar[tuple[str, ...]] = ("min_elevation_angle",)

    system_class: Literal[SystemClass.RADAR_NETWORK] = Field(
        ..., description="System class."
    )
    configurations: dict[str, RadarConfiguration] = Field(
        ..., min_length=1, description="The ways of modeling it, by identifier."
    )

    def build(
        self,
        configuration: str | None = None,
        *,
        grade: SystemGrade | str | None = None,
        members: str | Sequence[str] | None = None,
        region: BaseGeometry | gpd.GeoSeries | gpd.GeoDataFrame | None = None,
    ) -> list[RadarStation]:
        """
        Builds the radar stations of a configuration (see
        `select_configuration`), named by their identifiers (see
        `get_member_names`), at the elevations of their ground above the WGS 84
        ellipsoid (the table's height above mean sea level plus the EGM2008
        geoid height). Terrain masks are not built (see
        `tatc.preprocess.compute_terrain_mask_for_station`).

        Args:
            configuration (str | None): The configuration, if not selected by
                grade.
            grade (SystemGrade | str | None): The grade of the use, if any.
            members (str | Sequence[str] | None): The identifiers (or names)
                of the stations to build, in the order of the stations. By
                default, every station (in the order of the table).
            region (shapely.geometry.base.BaseGeometry | geopandas.GeoSeries | geopandas.GeoDataFrame | None):
                A region (longitude and latitude, unless it is a series or data
                frame of another coordinate reference system) within which to
                build stations. A region across the antimeridian has longitudes
                beyond 180 degrees (such as from 170 to 190), or is split there.

        Returns:
            list[RadarStation]: The stations.

        Raises:
            ValueError: If a member is unknown, given more than once, or a name
                that several stations have.
        """
        selected = self.configurations[self._select(configuration, grade)]
        table, ground = self._select_stations(members, region)
        return [
            _build_radar(selected, row, elevation)
            for row, elevation in zip(table.itertuples(), ground)
        ]


class SurfaceNetwork(_NetworkSystem):
    """
    A network of surface stations: its stations, and their instruments in each
    configuration.
    """

    _OPTIONAL_COLUMNS: ClassVar[tuple[str, ...]] = ("wban",)

    system_class: Literal[SystemClass.SURFACE_NETWORK] = Field(
        ..., description="System class."
    )
    configurations: dict[str, SurfaceConfiguration] = Field(
        ..., min_length=1, description="The ways of modeling it, by identifier."
    )

    def build(
        self,
        configuration: str | None = None,
        *,
        grade: SystemGrade | str | None = None,
        members: str | Sequence[str] | None = None,
        region: BaseGeometry | gpd.GeoSeries | gpd.GeoDataFrame | None = None,
        radius: float | None = None,
    ) -> list[SurfacePlatform]:
        """
        Builds the surface stations of a configuration (see
        `select_configuration`), named by their identifiers (such as ICAO
        codes; see `get_member_names`), at the elevations of their ground above
        the WGS 84 ellipsoid (the table's height above mean sea level plus the
        EGM2008 geoid height).

        Args:
            configuration (str | None): The configuration, if not selected by
                grade.
            grade (SystemGrade | str | None): The grade of the use, if any.
            members (str | Sequence[str] | None): The identifiers (or names)
                of the stations to build, in the order of the stations. By
                default, every station (in the order of the table).
            region (shapely.geometry.base.BaseGeometry | geopandas.GeoSeries | geopandas.GeoDataFrame | None):
                A region (longitude and latitude, unless it is a series or data
                frame of another coordinate reference system) within which to
                build stations. A region across the antimeridian has longitudes
                beyond 180 degrees (such as from 170 to 190), or is split there.
            radius (float | None): The radius (meters) of the area that the
                in-situ instruments represent, for the variable of a study,
                instead of the cataloged assumption.

        Returns:
            list[SurfacePlatform]: The stations.

        Raises:
            ValueError: If a member is unknown, given more than once, or a name
                that several stations have.
        """
        selected = self.configurations[self._select(configuration, grade)]
        table, ground = self._select_stations(members, region)
        instruments = [spec.construct_instrument(None) for spec in selected.instruments]
        if radius is not None:
            instruments = [
                (
                    InSituInstrument(**{**instrument.model_dump(), "radius": radius})
                    if isinstance(instrument, InSituInstrument)
                    else instrument
                )
                for instrument in instruments
            ]
        return [
            SurfacePlatform(
                name=row.id,
                latitude=row.latitude,
                longitude=row.longitude,
                elevation=float(elevation),
                height=selected.height,
                instruments=[instrument.model_copy() for instrument in instruments],
            )
            for row, elevation in zip(table.itertuples(), ground)
        ]


class GroundNetwork(_NetworkSystem):
    """
    A network of ground stations that receive the data of satellites (see
    `tatc.schemas.GroundStation` and `tatc.analysis.collect_downlinks`): its
    stations, and those that serve each use (such as a program) in each
    configuration.
    """

    system_class: Literal[SystemClass.GROUND_NETWORK] = Field(
        ..., description="System class."
    )
    configurations: dict[str, GroundConfiguration] = Field(
        ..., min_length=1, description="The ways of modeling it, by identifier."
    )
    terminals: dict[str, StationCommunicationsSpecification] = Field(
        default={},
        description="The antennas and receivers of stations, by identifier, "
        + "which the stations built have (see `build`). They are not validated "
        + "and are not part of a configuration's digest.",
    )

    @model_validator(mode="after")
    def _check_members(self) -> GroundNetwork:
        stations = set(self.get_member_names())
        for key, configuration in self.configurations.items():
            unknown = set(configuration.members) - stations
            if unknown:
                raise ValueError(f"{key}: unknown stations {sorted(unknown)}")
        unknown = set(self.terminals) - stations
        if unknown:
            raise ValueError(f"terminals of unknown stations {sorted(unknown)}")
        return self

    def build(
        self,
        configuration: str | None = None,
        *,
        grade: SystemGrade | str | None = None,
        members: str | Sequence[str] | None = None,
        region: BaseGeometry | gpd.GeoSeries | gpd.GeoDataFrame | None = None,
        min_elevation_angle: float | None = None,
        communications: bool = True,
    ) -> list[GroundStation]:
        """
        Builds the ground stations of a configuration (see
        `select_configuration`): those that serve its use (or `members`),
        named by their identifiers (see `get_member_names`), at the elevations
        of their ground above the WGS 84 ellipsoid (the table's height above
        mean sea level plus the EGM2008 geoid height), with its minimum
        elevation angle.

        Args:
            configuration (str | None): The configuration, if not selected by
                grade.
            grade (SystemGrade | str | None): The grade of the use, if any.
            members (str | Sequence[str] | None): The identifiers (or names)
                of the stations to build, in the order of the stations. By
                default, those of the configuration (or every station, in the
                order of the table).
            region (shapely.geometry.base.BaseGeometry | geopandas.GeoSeries | geopandas.GeoDataFrame | None):
                A region (longitude and latitude, unless it is a series or data
                frame of another coordinate reference system) within which to
                build stations. A region across the antimeridian has longitudes
                beyond 180 degrees (such as from 170 to 190), or is split there.
            min_elevation_angle (float | None): The minimum elevation angle
                (degrees) of a contact, instead of the configuration's.
            communications (bool): Whether the stations have their antennas
                and receivers (see `terminals`), if cataloged.

        Returns:
            list[GroundStation]: The stations.

        Raises:
            ValueError: If a member is unknown, given more than once, or a name
                that several stations have.
        """
        selected = self.configurations[self._select(configuration, grade)]
        table, ground = self._select_stations(members, region, selected.members)
        angle = (
            selected.min_elevation_angle
            if min_elevation_angle is None
            else min_elevation_angle
        )
        return [
            GroundStation(
                name=row.id,
                latitude=row.latitude,
                longitude=row.longitude,
                elevation=float(elevation),
                min_elevation_angle=angle,
                communications=(
                    self.terminals[row.id].to_communications()
                    if communications and row.id in self.terminals
                    else None
                ),
            )
            for row, elevation in zip(table.itertuples(), ground)
        ]

    def collect_contacts(
        self,
        satellites: Satellite | Sequence[Satellite],
        start: datetime,
        end: datetime,
        configuration: str | None = None,
        *,
        grade: SystemGrade | str | None = None,
        members: str | Sequence[str] | None = None,
        min_elevation_angle: float | None = None,
    ) -> pd.DataFrame:
        """
        Collects the contacts that satellites use with the stations of a
        configuration (see `build` and `tatc.analysis.collect_downlinks`), as
        downlinks for `tatc.analysis.compute_latencies`: every contact, or,
        with the configuration's `turnaround`, those that each satellite uses
        one at a time, at least the turnaround apart, for the most minutes of
        contact (see `tatc.analysis.schedule_contacts`).

        Args:
            satellites (Satellite | Sequence[Satellite]): The satellites.
            start (datetime.datetime): Start of the analysis period.
            end (datetime.datetime): End of the analysis period.
            configuration (str | None): The configuration, if not selected by
                grade.
            grade (SystemGrade | str | None): The grade of the use, if any.
            members (str | Sequence[str] | None): The identifiers (or names)
                of the stations, by default those of the configuration.
            min_elevation_angle (float | None): The minimum elevation angle
                (degrees) of a contact, instead of the configuration's.

        Returns:
            pandas.DataFrame: The contacts (see
                `tatc.analysis.collect_downlinks`), sorted by start.
        """
        # (build warns if the configuration is not validated)
        key = self.select_configuration(configuration, grade=grade)
        selected = self.configurations[key]
        stations = self.build(
            key,
            members=members,
            min_elevation_angle=min_elevation_angle,
            communications=False,
        )
        contacts = collect_downlinks(stations, satellites, start, end)
        if selected.turnaround is None or contacts.empty:
            return contacts
        scheduled = schedule_contacts(
            contacts, turnaround=timedelta(seconds=selected.turnaround)
        )
        return scheduled.sort_values("start", kind="stable").reset_index(drop=True)


AnySystem = Annotated[
    SatelliteSystem | RadarNetwork | SurfaceNetwork | GroundNetwork,
    Field(discriminator="system_class"),
]
"""A catalog system, by its `system_class`."""

_SYSTEM_ADAPTER: TypeAdapter[
    SatelliteSystem | RadarNetwork | SurfaceNetwork | GroundNetwork
] = TypeAdapter(AnySystem)


def parse_system(data: Mapping[str, Any]) -> SystemEntry:
    """
    Parses a system as the schema of its class: a `SatelliteSystem`, a
    `RadarNetwork`, a `SurfaceNetwork`, or a `GroundNetwork`.

    Args:
        data (Mapping[str, Any]): The system's fields.

    Returns:
        SystemEntry: The system.

    Raises:
        pydantic.ValidationError: If the data are not of a valid system.
    """
    return _SYSTEM_ADAPTER.validate_python(data)


def _is_within(
    region: BaseGeometry | gpd.GeoSeries | gpd.GeoDataFrame,
    longitude: np.ndarray,
    latitude: np.ndarray,
) -> np.ndarray:
    """
    Checks whether positions are within a region as drawn, whose longitudes may
    be beyond 180 degrees (as of one across the antimeridian).
    """
    if isinstance(region, (gpd.GeoSeries, gpd.GeoDataFrame)):
        shapes = region.geometry
        if shapes.crs is not None:
            shapes = shapes.to_crs("EPSG:4326")
        region = shapes.union_all()
    return np.any(
        [
            shapely.intersects_xy(region, longitude + turn, latitude)
            for turn in (-360, 0, 360)
        ],
        axis=0,
    )


def _build_radar(
    configuration: RadarConfiguration, row: Any, elevation: float
) -> RadarStation:
    """
    Builds a radar station of a table's row.
    """
    own = getattr(row, "min_elevation_angle", np.nan)
    return RadarStation(
        name=row.id,
        latitude=row.latitude,
        longitude=row.longitude,
        elevation=float(elevation),
        height=float(row.height),
        band=configuration.band,
        max_range=configuration.max_range,
        min_elevation_angle=(
            configuration.min_elevation_angle if pd.isna(own) else float(own)
        ),
        max_elevation_angle=configuration.max_elevation_angle,
        beam_width=configuration.beam_width,
    )
