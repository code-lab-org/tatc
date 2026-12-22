"""
Schemas of the configurations of catalog systems: the orbits of satellites, and
the models of radar, surface, and ground stations.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from datetime import datetime
from typing import Any, ClassVar

from pydantic import Field, model_validator

from ..schemas.orbit import AllOrbits
from ..schemas.surface.radar import RadarBand
from ._base import CatalogModel, check_provenance
from .records import _get_days_apart
from .specifications import InstrumentSpecification, Provenance
from .system_orbits import (
    CatalogOrbit,
    InclinedPlane,
    RELATIVE_VALUES,
    SunSynchronousPlane,
    get_orbit_values,
)
from .system_standard import SystemGrade, serves_system


def _get_measured(provenances: Iterable[Provenance]) -> list[Provenance]:
    """Gets the provenance of the values fitted to reference data."""
    return [p for p in provenances if p.kind == "measured"]


class _SystemConfiguration(CatalogModel):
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
            check_provenance(get_orbit_values(orbit), self.provenance[spacecraft])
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
        check_provenance(set(self._VALUES), self.provenance)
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

    height: float | None = Field(
        default=None,
        gt=0,
        description="Height (meters) of the instruments above the ground, or "
        + "`None` for each station's own, in the `height` column of the network's "
        + "table (such as the top measurement level of each tower).",
    )
    max_range: float | None = Field(
        default=None,
        gt=0,
        description="The greatest horizontal distance (meters) from each station "
        + "at which its instruments observe (`SurfacePlatform.max_range`), if "
        + "any.",
    )
    instruments: tuple[InstrumentSpecification, ...] = Field(
        ..., min_length=1, description="The instruments of each station."
    )
    provenance: dict[str, Provenance] = Field(
        default={},
        description="The origin of the height (`height`) and greatest range "
        + "(`max_range`), if given (the heights of the table have the table's "
        + "provenance).",
    )

    @model_validator(mode="after")
    def _check_values(self) -> SurfaceConfiguration:
        given = {k for k in ("height", "max_range") if getattr(self, k) is not None}
        check_provenance(given, self.provenance)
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
        content: dict[str, Any] = {
            "height": self.height,
            "instruments": [
                {"type": i.type, "parameters": i.parameters} for i in self.instruments
            ],
        }
        if self.max_range is not None:
            content["max_range"] = self.max_range
        return content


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
        check_provenance(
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
