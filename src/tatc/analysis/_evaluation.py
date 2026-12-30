"""
The evaluation of an architecture from the analyses of its members (see
`tatc.analysis.evaluate_architecture`), in stages that trade studies share
(see `tatc.tradespace.ObservationStudy`), which cache the analyses of their
satellites.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import itertools
import numbers
from collections.abc import Callable, Iterable, Mapping
from datetime import datetime, timedelta
from typing import Any, Protocol

import geopandas as gpd
import numpy as np
import pandas as pd

from .._core.results import get_observation_ends, get_observation_times
from .._core.time import to_utc
from .._core.warnings import warn
from ..schemas import AllPlatforms, GroundStation, Satellite
from ..schemas.architecture import (
    ActiveWindow,
    Architecture,
    Crosslinks,
    Member,
    Relay,
    _field_of,
)
from ..schemas.communication import DataFlow
from ._platforms import PLATFORM_KINDS, get_platform_kind
from .communications.data_flow import (
    DataFlowResult,
    analyze_data_flow,
    find_data_flow_downlinks,
)
from .communications._downlinks import downlink_data
from .communications._during_contact import DuringContact, check_during_contact_option
from .communications.crosslinks import collect_crosslinks
from .communications._routes import as_nanoseconds
from .communications.latency_sampling import collect_downlinks, collect_relay_contacts
from ._frames import (
    get_empty_crosslinks_frame,
    get_empty_footprint_observations,
    get_empty_relay_contacts_frame,
)

_KINDS = {
    "satellites": "satellite",
    "aircraft": "aircraft",
    "surface_platforms": "surface_platform",
    "radar_stations": "radar_station",
    "ground_stations": "ground_station",
    "relays": "relay",
}
"""The kind of the members of each field of an architecture, as named in the
results (the column of each kind of platform, see `PLATFORM_KINDS`)."""


def _kind_of(member: Member) -> str:
    """Gets the kind of a member, as named in results (such as `satellite`)."""
    return _KINDS[_field_of(member)]


def concat_frames(
    frames: list[pd.DataFrame], empty: Callable[[], gpd.GeoDataFrame]
) -> gpd.GeoDataFrame:
    """
    Concatenates the frames that are not empty, sorted (stably) by start, or
    gets an empty frame if all are.
    """
    frames = [frame for frame in frames if len(frame) > 0]
    if not frames:
        return empty()
    if len(frames) == 1:
        frame = frames[0]
    else:
        frame = pd.concat(frames, ignore_index=True)
    frame = frame.sort_values("start", kind="stable").reset_index(drop=True)
    if not isinstance(frame, gpd.GeoDataFrame):
        frame = gpd.GeoDataFrame(frame, geometry="geometry", crs="EPSG:4326")
    return frame


class _Analyses(Protocol):
    """
    The analyses of the members of an architecture (see
    `ArchitectureEvaluation`): the observations of a platform, and the
    contacts of a satellite with ground stations and relays, each over a
    period.
    """

    def observe(
        self, platform: AllPlatforms, start: datetime, end: datetime
    ) -> pd.DataFrame:
        """Gets the observations of the targets by a platform over a period."""
        raise NotImplementedError

    def contact(
        self,
        satellite: Satellite,
        ground_stations: list[GroundStation],
        relays: list[Relay],
        start: datetime,
        end: datetime,
    ) -> pd.DataFrame:
        """Gets the contacts of a satellite with ground stations and relays."""
        raise NotImplementedError

    def crosslink(
        self,
        satellites: list[Satellite],
        pairs: list[tuple[int, int]],
        crosslinks: Crosslinks,
        start: datetime,
        end: datetime,
    ) -> pd.DataFrame:
        """
        Gets the crosslinks of pairs of satellites (indices) over a period
        (see `tatc.analysis.collect_crosslinks`), by the geometry of
        `crosslinks` (not its pairs or times).
        """
        raise NotImplementedError


def collect_pair_crosslinks(
    satellites: list[Satellite],
    pairs: list[tuple[int, int]],
    crosslinks: Crosslinks,
    start: datetime,
    end: datetime,
) -> gpd.GeoDataFrame:
    """
    Collects the crosslinks of pairs of satellites (indices) over a period
    (see `collect_crosslinks`), by the geometry of `crosslinks` (not its
    pairs or times).
    """
    return collect_crosslinks(
        satellites,
        start,
        end,
        links=crosslinks.links,
        pairs=pairs,
        min_grazing_altitude=crosslinks.min_grazing_altitude,
        max_range=crosslinks.max_range,
        plane_tolerance=crosslinks.plane_tolerance,
    )


def collect_contacts(
    satellite: Satellite,
    ground_stations: list[GroundStation],
    relays: list[Relay],
    start: datetime,
    end: datetime,
) -> pd.DataFrame:
    """
    Collects the contacts of a satellite with ground stations (see
    `collect_downlinks`) and relays (see `collect_relay_contacts`) over a
    period, with the columns of relay contacts (no relay for a ground
    station's).
    """
    frames = []
    if ground_stations:
        downlinks = collect_downlinks(ground_stations, satellite, start, end)
        if len(downlinks) > 0:
            frames.append(downlinks.assign(relay=None, relay_satellite=None))
    if relays:
        frames.append(collect_relay_contacts(relays, satellite, start, end))
    columns = list(get_empty_relay_contacts_frame().columns)
    contacts = concat_frames(frames, get_empty_relay_contacts_frame)
    return contacts[columns]


def _clip_contacts(
    contacts: pd.DataFrame,
    window: ActiveWindow,
    min_access_time: timedelta,
) -> pd.DataFrame:
    """
    Clips contacts to the window in which their ground station or relay is
    active, keeping those that last at least its minimum access time, with
    each epoch at the midpoint of the part kept.
    """
    if window.start is None and window.end is None:
        return contacts
    start, end = contacts["start"], contacts["end"]
    if window.start is not None:
        start = start.clip(lower=pd.Timestamp(window.start))
    if window.end is not None:
        end = end.clip(upper=pd.Timestamp(window.end))
    duration = end - start
    kept = (duration > timedelta(0)) & (duration >= min_access_time)
    clipped = contacts.assign(start=start, end=end, epoch=start + duration / 2)
    return clipped[kept.to_numpy()]


@dataclasses.dataclass(frozen=True)
class ArchitectureParts:
    """
    The analyses of the members of an architecture over a period, from which
    the evaluations of it and of other architectures of its members (and
    others) are assembled (see `ArchitectureEvaluation`).

    Attributes:
        analyses (_Analyses): The analyses of members.
        start (datetime): The start of the period.
        end (datetime): The end of the period.
        observed (dict): The observations of each platform (by name and
            content: a platform that changes is analyzed again).
        contacts (dict): The contacts of each satellite (by name and content)
            with each ground station and relay (by name and content), over
            the part of the period in which the satellite is active.
        crosslinks (dict): The crosslinks of each pair of satellites (by
            their names and contents, and the geometry of the crosslinks),
            over the period.
    """

    analyses: _Analyses
    start: datetime
    end: datetime
    observed: dict = dataclasses.field(default_factory=dict)
    contacts: dict = dataclasses.field(default_factory=dict)
    crosslinks: dict = dataclasses.field(default_factory=dict)

    def observations_of(
        self, architecture: Architecture, platform: AllPlatforms
    ) -> pd.DataFrame | None:
        """
        Gets the observations of a platform of an architecture over the part
        of the period in which it is active (analyzed if needed), or `None`
        if it is not active in the period.
        """
        period = architecture.get_active_period(platform.name, self.start, self.end)
        if period is None:
            return None
        key = (platform.name, _geometric_content(platform), period)
        if key not in self.observed:
            self.observed[key] = self.analyses.observe(platform, *period)
        return self.observed[key]

    def contacts_of(
        self, architecture: Architecture, satellite: Satellite
    ) -> list[pd.DataFrame]:
        """
        Gets the contacts of a satellite of an architecture with its ground
        stations and relays (each analyzed if needed, all those of the
        satellite that are not together), clipped to the windows in which
        the ground stations and relays are active.
        """
        period = architecture.get_active_period(satellite.name, self.start, self.end)
        if period is None:
            return []
        endpoints = [*architecture.ground_stations, *architecture.relays]
        content = _geometric_content(satellite)
        keys = {
            id(endpoint): (
                satellite.name,
                content,
                period,
                endpoint.name,
                _geometric_content(endpoint),
            )
            for endpoint in endpoints
        }
        missing = [e for e in endpoints if keys[id(e)] not in self.contacts]
        if missing:
            stations = [e for e in missing if isinstance(e, GroundStation)]
            relays = [e for e in missing if isinstance(e, Relay)]
            contacts = self.analyses.contact(satellite, stations, relays, *period)
            for endpoint in missing:
                if isinstance(endpoint, Relay):
                    mine = contacts["relay"].eq(endpoint.name)
                else:
                    mine = contacts["relay"].isna() & contacts["ground_station"].eq(
                        endpoint.name
                    )
                self.contacts[keys[id(endpoint)]] = contacts[mine.to_numpy()]
        return [
            _clip_contacts(
                self.contacts[keys[id(endpoint)]],
                architecture.get_window(endpoint.name),
                endpoint.min_access_time,
            )
            for endpoint in endpoints
        ]

    def crosslinks_of(self, architecture: Architecture) -> pd.DataFrame:
        """
        Gets the crosslinks of the satellites of an architecture (see
        `Crosslinks`), each pair's analyzed if needed (all those missing
        together, over the period), clipped to the part of the period in
        which both satellites are active.
        """
        settings = architecture.crosslinks
        if settings is None:
            return get_empty_crosslinks_frame()
        periods = {
            satellite.name: period
            for satellite in architecture.satellites
            if (
                period := architecture.get_active_period(
                    satellite.name, self.start, self.end
                )
            )
            is not None
        }
        satellites = [s for s in architecture.satellites if s.name in periods]
        named = (
            None
            if settings.pairs is None
            else {frozenset(pair) for pair in settings.pairs}
        )
        pairs = [
            (a, b)
            for a, b in itertools.combinations(satellites, 2)
            if named is None or frozenset((a.name, b.name)) in named
        ]
        geometry = settings.model_dump_json(
            exclude={"pairs", "crosslink_time", "buffer_time"}
        )
        contents = {s.name: _geometric_content(s) for s in satellites}
        keys = {
            (a.name, b.name): (
                geometry,
                *sorted([(a.name, contents[a.name]), (b.name, contents[b.name])]),
            )
            for a, b in pairs
        }
        missing = [
            (a, b) for a, b in pairs if keys[a.name, b.name] not in self.crosslinks
        ]
        if missing:
            involved = list({s.name: s for pair in missing for s in pair}.values())
            index = {s.name: i for i, s in enumerate(involved)}
            found = self.analyses.crosslink(
                involved,
                [(index[a.name], index[b.name]) for a, b in missing],
                settings,
                self.start,
                self.end,
            )
            groups = {
                frozenset(pair): rows
                for pair, rows in found.groupby(
                    ["satellite", "crosslink_satellite"], sort=False
                )
            }
            for a, b in missing:
                self.crosslinks[keys[a.name, b.name]] = groups.get(
                    frozenset((a.name, b.name)), found.iloc[:0]
                )
        # the crosslinks of the pairs of satellites active together, clipped
        # to when both are (only those of pairs active for part of the period)
        frames, firsts, lasts = [], [], []
        for a, b in pairs:
            first = max(to_utc(periods[name][0]) for name in (a.name, b.name))
            last = min(to_utc(periods[name][1]) for name in (a.name, b.name))
            rows = self.crosslinks[keys[a.name, b.name]]
            if last > first and len(rows) > 0:
                frames.append(rows)
                firsts.append(pd.Timestamp(first).value)
                lasts.append(pd.Timestamp(last).value)
        if not frames:
            return get_empty_crosslinks_frame()
        crosslinks = pd.concat(frames, ignore_index=True)
        counts = [len(rows) for rows in frames]
        first, last = np.repeat(firsts, counts), np.repeat(lasts, counts)
        clipped = (first > pd.Timestamp(self.start).value) | (
            last < pd.Timestamp(self.end).value
        )
        if clipped.any():
            start = np.maximum(as_nanoseconds(crosslinks["start"]), first)
            end = np.minimum(as_nanoseconds(crosslinks["end"]), last)
            kept = ~clipped | (end > start)
            crosslinks = crosslinks.assign(
                start=pd.to_datetime(start, utc=True), end=pd.to_datetime(end, utc=True)
            )
            crosslinks["epoch"] = crosslinks["epoch"].where(
                ~clipped,
                crosslinks["start"] + (crosslinks["end"] - crosslinks["start"]) / 2,
            )
            crosslinks = crosslinks[kept]
        return crosslinks.sort_values("start", kind="stable").reset_index(drop=True)


def _geometric_content(model: Any) -> str:
    """
    Gets a key of the content of a member that sets its observations or
    contacts (its JSON without its communications and resources, which do not
    change them, nor those of a relay's satellites and ground stations).
    """
    exclude: dict[str, Any] = {
        name: True
        for name in ("communications", "resources")
        if name in type(model).model_fields
    }
    if isinstance(model, Relay):
        exclude["satellites"] = {"__all__": {"communications", "resources"}}
        exclude["ground_stations"] = {"__all__": {"communications"}}
    return model.model_dump_json(exclude=exclude)


def _get_options(
    architecture: Architecture, during_contact: DuringContact | None
) -> dict[str, DuringContact]:
    """
    Gets the `during_contact` option of each satellite of an architecture:
    the option given, or else that of the satellite's communications (see
    `SpacecraftCommunications.during_contact`, `"end"` without
    communications).
    """
    return {
        satellite.name: (
            during_contact
            if during_contact is not None
            else (
                satellite.communications.during_contact
                if satellite.communications is not None
                else "end"
            )
        )
        for satellite in architecture.satellites
    }


def _assemble(
    architecture: Architecture,
    parts: ArchitectureParts,
    during_contact: DuringContact | None,
    data_path: bool,
    data_flow: DataFlow | None = None,
) -> tuple[gpd.GeoDataFrame, gpd.GeoDataFrame, DataFlowResult | None]:
    """
    Assembles the observations of an architecture's platforms and the
    downlinks of its satellites from the analyses of its members (see
    `ArchitectureParts`), with the downlink of each observation if it has a
    `data_path`: by timing alone, or through the flow of data of its
    satellites with a `data_flow` model (see `compute_data_flow`), whose
    result is also given. By timing alone, each satellite's observations are
    downlinked by the `during_contact` option given, or else its own (see
    `_get_options`).
    """
    frames = []
    for platform in architecture.platforms:
        observed = parts.observations_of(architecture, platform)
        if observed is not None:
            frames.append(observed)
    columns = [
        kind.column
        for kind in PLATFORM_KINDS
        if any(get_platform_kind(p) is kind for p in architecture.platforms)
    ]
    observations = concat_frames(
        frames,
        lambda: get_empty_footprint_observations(columns or ["satellite"], True),
    )
    downlinks = concat_frames(
        [
            contacts
            for satellite in architecture.satellites
            for contacts in parts.contacts_of(architecture, satellite)
        ],
        get_empty_relay_contacts_frame,
    )
    if data_path:
        # (one without an end is downlinked after its time, but generates data
        # only as given)
        observed = observations.assign(
            epoch=get_observation_times(observations).dt.as_unit("ns").to_numpy(),
            end=get_observation_ends(observations).array,
        )
        routed = data_flow is None and architecture.crosslinks is not None
        if data_flow is None:
            found = downlink_data(
                observed,
                downlinks,
                _get_options(architecture, during_contact),
                parts.crosslinks_of(architecture) if routed else None,
                crosslink_time=(
                    architecture.crosslinks.crosslink_time if routed else timedelta(0)
                ),
                buffer_time=(
                    architecture.crosslinks.buffer_time if routed else timedelta(0)
                ),
            )
        else:
            periods = {
                satellite.name: period
                for satellite in architecture.satellites
                if (
                    period := architecture.get_active_period(
                        satellite.name, parts.start, parts.end
                    )
                )
                is not None
            }
            flow = analyze_data_flow(
                downlinks,
                [s for s in architecture.satellites if s.name in periods],
                architecture.ground_stations,
                architecture.relays,
                start=parts.start,
                end=parts.end,
                model=data_flow,
                periods=periods,
                observations=(
                    observations if data_flow.generation == "observations" else None
                ),
            )
            found = find_data_flow_downlinks(observed, downlinks, flow)
        observations = observations.assign(
            ground_station=found["ground_station"],
            relay=found["relay"],
            **(
                {
                    "downlink_satellite": found["downlink_satellite"],
                    "hops": found["hops"],
                }
                if routed
                else {}
            ),
            downlinked=found["downlinked"],
            latency=found["downlinked"] - observed["epoch"],
        )
        if data_flow is not None:
            observations = observations.assign(lost=found["lost"].to_numpy())
            return observations, downlinks, flow
    return observations, downlinks, None


def _members_of(values: Iterable[Any]) -> list[Member]:
    """Flattens members given alone or in lists."""
    flat = []
    for value in values:
        if isinstance(value, (list, tuple)):
            flat.extend(value)
        else:
            flat.append(value)
    return flat


def _contribution(value: Any, other: Any) -> Any:
    """
    Gets the difference of two values of a metric (`value - other`), if both
    are numbers (or times), or else `None`.
    """
    if isinstance(value, bool) or isinstance(other, bool):
        return None
    if value is None or other is None:
        return None
    if isinstance(value, (numbers.Number, np.number, timedelta, pd.Timedelta)):
        try:
            return value - other
        except TypeError:
            return None
    return None


@dataclasses.dataclass(frozen=True, eq=False)
class ArchitectureEvaluation:  # pylint: disable=too-many-instance-attributes
    """
    The evaluation of an architecture over a period (see
    `evaluate_architecture`): the observations of the targets by its
    platforms, the downlinks of its satellites, and the metrics of the
    observations. The value of each member is measured by evaluating the
    architecture without it (`leave_one_out`) and of candidates by
    evaluating it with each (`add_one`), from the same analyses of its
    members (each member is analyzed once).

    Attributes:
        architecture (Architecture): The architecture.
        start (datetime): The start of the period.
        end (datetime): The end of the period.
        observations (geopandas.GeoDataFrame): The observations of every
            platform (each over the part of the period in which it is
            active), sorted by start time, with the platform columns of each
            kind (see `collect_platform_observations`) and, if the
            architecture has ground stations or relays, the downlink of
            each (see `DATA_PATH_COLUMNS`): its `ground_station`, `relay`,
            the time it is `downlinked`, and its `latency` (missing without
            one, as for the observations of platforms other than satellites,
            see `tatc.analysis.compute_latencies`), with crosslinks, the
            satellite that downlinks it and the crosslinks that carry it
            there (see `CROSSLINK_COLUMNS`), and with a data flow model,
            whether each is `lost` (see `DATA_FLOW_COLUMNS`).
        downlinks (geopandas.GeoDataFrame): The contacts of the satellites
            with the ground stations (see `collect_downlinks`) and the relays
            (see `collect_relay_contacts`), with the columns of relay
            contacts (no relay for a ground station's), each over the part
            of the period in which both are active.
        metrics (dict | None): The metrics of the observations, if any.
        flow (DataFlowResult | None): The flow of data of the satellites to
            the ground stations and relays, with a data flow model (see
            `compute_data_flow`).
    """

    architecture: Architecture
    start: datetime
    end: datetime
    observations: gpd.GeoDataFrame
    downlinks: gpd.GeoDataFrame
    metrics: dict | None
    _: dataclasses.KW_ONLY
    metric: Callable[[pd.DataFrame], Mapping[str, Any]] | None = dataclasses.field(
        default=None, repr=False
    )
    during_contact: DuringContact | None = None
    data_path: bool = False
    data_flow: DataFlow | None = None
    flow: DataFlowResult | None = dataclasses.field(default=None, repr=False)
    _parts: ArchitectureParts | None = dataclasses.field(default=None, repr=False)

    def _of(self, architecture: Architecture) -> ArchitectureEvaluation:
        """
        Evaluates another architecture over the period, with the analyses of
        this one's members (and of others as needed), with the columns of the
        downlinks of observations if this evaluation has them (or the other
        architecture has ground stations or relays).
        """
        data_path = self.data_path or bool(
            architecture.ground_stations or architecture.relays
        )
        observations, downlinks, flow = _assemble(
            architecture, self._parts, self.during_contact, data_path, self.data_flow
        )
        return ArchitectureEvaluation(
            architecture,
            self.start,
            self.end,
            observations,
            downlinks,
            None if self.metric is None else dict(self.metric(observations)),
            metric=self.metric,
            during_contact=self.during_contact,
            data_path=data_path,
            data_flow=self.data_flow,
            flow=flow,
            _parts=self._parts,
        )

    def without_members(self, *names: str | Iterable[str]) -> ArchitectureEvaluation:
        """
        Evaluates the architecture without members (see
        `Architecture.without_members`), from the analyses of this
        evaluation.

        Args:
            *names (str | Iterable[str]): The names of the members (or lists
                of them).

        Returns:
            ArchitectureEvaluation: the evaluation
        """
        return self._of(self.architecture.without_members(*names))

    def with_members(
        self,
        *members: Member | Iterable[Member],
        windows: Mapping[str, ActiveWindow] | None = None,
    ) -> ArchitectureEvaluation:
        """
        Evaluates the architecture with other members (see
        `Architecture.with_members`), analyzing only the new members (and
        the contacts of the satellites with new ground stations and relays).

        Args:
            *members (Member | Iterable[Member]): The members (or lists of
                them).
            windows (Mapping[str, ActiveWindow] | None): The windows of the
                new members, if any.

        Returns:
            ArchitectureEvaluation: the evaluation
        """
        return self._of(self.architecture.with_members(*members, windows=windows))

    def _check_metrics(self) -> None:
        if self.metric is None:
            raise ValueError(
                "the value of members is measured by metrics: evaluate the "
                + "architecture with metrics"
            )

    def _compare(
        self, evaluations: dict[str, tuple[str, ArchitectureEvaluation]], sign: int
    ) -> pd.DataFrame:
        """
        Tabulates the metrics of other evaluations (by label, with a kind)
        and their contributions: the differences from this one's (or from
        theirs, with a negative sign).
        """
        rows = []
        for label, (kind, evaluation) in evaluations.items():
            row: dict[str, Any] = {"member": label, "kind": kind}
            row.update(evaluation.metrics)
            for name, value in evaluation.metrics.items():
                base = self.metrics.get(name)
                row[f"{name} contribution"] = (
                    _contribution(value, base)
                    if sign > 0
                    else _contribution(base, value)
                )
            rows.append(row)
        names = list(self.metrics)
        columns = ["member", "kind", *names, *(f"{n} contribution" for n in names)]
        frame = pd.DataFrame(rows, columns=columns if not rows else None)
        if rows:
            ordered = [c for c in columns if c in frame.columns]
            frame = frame[ordered + [c for c in frame.columns if c not in ordered]]
        return frame.set_index("member")

    def leave_one_out(
        self, members: Iterable[str] | Mapping[str, str | Iterable[str]] | None = None
    ) -> pd.DataFrame:
        """
        Measures the value of members of the architecture by leaving each
        out: the metrics of the architecture without it and its
        contribution to each numeric metric (the metric with it, this
        evaluation's, minus that without it), such as of a satellite, a
        ground station, a relay, or a group of members (such as a radar
        network, or a constellation's satellites). The architecture without
        each is assembled from the analyses of this evaluation.

        Args:
            members (Iterable[str] | Mapping[str, str | Iterable[str]] | None):
                The names of the members to leave out, or groups of members
                (each by a label) to leave out together, or `None` for each
                member.

        Returns:
            pandas.DataFrame: a row of each member (or group, of kind
                `group`) by name (or label), `member`, with its `kind`, the
                metrics without it, and the contribution to each metric
                (`<metric> contribution`, missing for metrics that are not
                numbers or times)

        Raises:
            ValueError: if the evaluation has no metrics.
            KeyError: if a name is not of a member.
        """
        self._check_metrics()
        if members is None:
            members = [member.name for member in self.architecture.members]
        if isinstance(members, Mapping):
            groups = {
                str(label): [names] if isinstance(names, str) else list(names)
                for label, names in members.items()
            }
        else:
            groups = {name: [name] for name in members}
        evaluations = {}
        for label, names in groups.items():
            kinds = {_kind_of(self.architecture.get_member(name)) for name in names}
            kind = kinds.pop() if len(kinds) == 1 and len(names) == 1 else "group"
            evaluations[label] = (kind, self.without_members(names))
        return self._compare(evaluations, -1)

    def add_one(
        self, candidates: Iterable[Member] | Mapping[str, Member | Iterable[Member]]
    ) -> pd.DataFrame:
        """
        Measures the value of candidates to add to the architecture by adding
        each: the metrics of the architecture with it and its contribution to
        each numeric metric (the metric with it minus this evaluation's),
        such as of a satellite, a ground station, a relay, or a group of
        members (such as a constellation's satellites). Only the candidates
        (and the contacts of satellites with new ground stations and relays)
        are analyzed, each once.

        Args:
            candidates (Iterable[Member] | Mapping[str, Member | Iterable[Member]]):
                The members to add, each by its name, or groups of members
                (each by a label) to add together. A candidate active only in
                a window is given in a group by a mapping of the window
                (`{"label": (member, ActiveWindow(...))}`).

        Returns:
            pandas.DataFrame: a row of each candidate (or group, of kind
                `group`) by name (or label), `member`, with its `kind`, the
                metrics with it, and the contribution to each metric
                (`<metric> contribution`, missing for metrics that are not
                numbers or times)

        Raises:
            ValueError: if the evaluation has no metrics.
        """
        self._check_metrics()
        if isinstance(candidates, Mapping):
            groups = dict(candidates)
        else:
            groups = {member.name: member for member in candidates}
        evaluations = {}
        for label, value in groups.items():
            windows = None
            if (
                isinstance(value, tuple)
                and len(value) == 2
                and isinstance(value[1], ActiveWindow)
            ):
                value, window = value
                windows = {member.name: window for member in _members_of([value])}
            members = _members_of([value])
            kinds = {_kind_of(member) for member in members}
            kind = kinds.pop() if len(kinds) == 1 and len(members) == 1 else "group"
            evaluations[str(label)] = (
                kind,
                self.with_members(members, windows=windows),
            )
        return self._compare(evaluations, 1)


def evaluate_parts(
    architecture: Architecture,
    parts: ArchitectureParts,
    metrics: Callable[[pd.DataFrame], Mapping[str, Any]] | None,
    during_contact: DuringContact | None,
    data_flow: DataFlow | None = None,
) -> ArchitectureEvaluation:
    """
    Evaluates an architecture from the analyses of its members (see
    `ArchitectureParts`), such as cached analyses (see `tatc.tradespace.Observations`).
    """
    if during_contact is not None:
        check_during_contact_option(during_contact)
    if data_flow is not None and set(
        _get_options(architecture, during_contact).values()
    ) - {"end"}:
        warn(
            "during_contact is ignored with a data flow model, through which "
            + "data is delivered as links allow (see DataFlow.streaming for "
            + "data generated during a contact)"
        )
    if data_flow is not None and architecture.crosslinks is not None:
        warn(
            "crosslinks are ignored with a data flow model, which routes data "
            + "only from each satellite to its downlinks and relays"
        )
    seed = ArchitectureEvaluation(
        architecture,
        parts.start,
        parts.end,
        get_empty_footprint_observations(["satellite"], True),
        get_empty_relay_contacts_frame(),
        None,
        metric=metrics,
        during_contact=during_contact,
        data_path=False,
        data_flow=data_flow,
        _parts=parts,
    )
    return seed._of(architecture)  # pylint: disable=protected-access
