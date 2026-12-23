"""
Schemas of the catalog's networks of radar, surface, and ground stations, whose
positions are in tables, and the platforms built from them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
import hashlib
import io
import pathlib
from collections.abc import Sequence
from datetime import date, datetime, timedelta
from typing import Any, ClassVar, Literal

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
from pydantic import Field, model_validator
from shapely.geometry.base import BaseGeometry

from .._core.warnings import warn
from ..analysis import collect_downlinks, schedule_contacts
from ..schemas import (
    GroundStation,
    InSituInstrument,
    RadarStation,
    Satellite,
    SurfacePlatform,
)
from ..utils import compute_geoid_height
from ._base import CatalogModel, as_list
from .specifications import Provenance, StationCommunicationsSpecification
from .system_configurations import (
    GroundConfiguration,
    RadarConfiguration,
    SurfaceConfiguration,
)
from .system_standard import SystemClass, SystemGrade
from .systems import SystemEntry

_TABLES = pathlib.Path(__file__).parents[1] / "resources" / "systems" / "tables"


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


class StationTable(CatalogModel):
    """
    The stations of a network, in a table of comma-separated values: an
    identifier (`id`), `name`, `latitude` and `longitude` (decimal degrees),
    the elevation of the `ground` (meters above mean sea level, the EGM2008 geoid),
    and, for radars, the `height` (meters) of the antenna above the ground and
    an optional lowest elevation angle of the station's own
    (`min_elevation_angle`, degrees), or, for surface stations, an optional
    WBAN identifier (`wban`), an optional `height` (meters) of the station's
    instruments above the ground, for configurations that give none, and an
    optional `heading` (degrees clockwise from north) that orients the views of
    its instruments (see `tatc.schemas.SurfacePlatform`). Heights
    above mean sea level are converted to the WGS 84 ellipsoid with the EGM2008
    geoid when stations are built (see `tatc.utils.compute_geoid_height`).
    Elevations known to be above another vertical datum (such as NAVD 88) are
    converted to the geoid when a table is built, as its provenance and
    `vertical_datum` state; others are as published, and may differ by up to
    about 1.8 m in the United States.
    """

    file: str = Field(..., description="The file, among the packaged tables.")
    as_of: date = Field(..., description="The date of the snapshot.")
    vertical_datum: Literal["EGM2008"] | None = Field(
        None,
        description="The vertical datum of the table's `ground`: `EGM2008` if its "
        + "elevations are above that geoid (or are of a sea surface or above a local "
        + "mean sea level, taken as the geoid), or have been converted to it, or "
        + "`None` if they are as published, above a mean sea level that their "
        + "source does not identify. Either is built as above the geoid.",
    )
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
            members = as_list(members)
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
    configuration. A configuration without a `height` builds each station's
    instruments at the station's own height, in the table's `height` column,
    and a table's `heading` column orients each station's views.
    """

    _OPTIONAL_COLUMNS: ClassVar[tuple[str, ...]] = ("wban", "height", "heading")

    system_class: Literal[SystemClass.SURFACE_NETWORK] = Field(
        ..., description="System class."
    )
    configurations: dict[str, SurfaceConfiguration] = Field(
        ..., min_length=1, description="The ways of modeling it, by identifier."
    )

    @model_validator(mode="after")
    def _check_heights(self) -> SurfaceNetwork:
        table = self.stations.load()
        own = [k for k, c in self.configurations.items() if c.height is None]
        if own:
            if "height" not in table.columns or not (table["height"] > 0).all():
                raise ValueError(
                    f"configurations {own} give no height, so every station of "
                    "the table needs a positive height"
                )
        if (
            "heading" in table.columns
            and not ((table["heading"] >= 0) & (table["heading"] < 360)).all()
        ):
            raise ValueError("stations need headings from 0 to 360 degrees")
        return self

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
                height=(
                    float(row.height) if selected.height is None else selected.height
                ),
                heading=float(getattr(row, "heading", 0)),
                max_range=selected.max_range,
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
