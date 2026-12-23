"""
Writes the documentation page of the catalog's systems (satellite programs,
radar networks, and surface networks) from their entries and validation records,
so that the page cannot differ from them. `docs/conf.py` runs it on each build.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import pathlib

from catalog_page import REPOSITORY, escape, heading, list_table, render_sourced

from tatc.catalog import (
    SYSTEM_STANDARD_VERSION,
    SatelliteSystem,
    get_system,
    get_system_ids,
)
from tatc.catalog.standard import MIN_HOLDOUT_GAP_DAYS
from tatc.catalog.system_orbits import describe_orbit
from tatc.catalog.system_schemas import (
    GroundConfiguration,
    OrbitConfiguration,
    RadarConfiguration,
)


def render_configuration(entry, key: str) -> str:
    """
    Writes the section of a configuration of a system.

    Args:
        entry (SystemEntry): The system.
        key (str): The identifier of the configuration.

    Returns:
        str: The section.
    """
    configuration = entry.configurations[key]
    validation = entry.validation.configurations[key]
    record = validation.record
    default = " (default)" if key == entry.default_configuration else ""
    parts = [
        heading(f"``{key}``{default}", "-"),
        f"**Tier:** `{validation.tier.value}`. **Grade:** "
        f"`{configuration.grade.value}`.\n",
        escape(configuration.description) + "\n",
    ]
    if isinstance(configuration, OrbitConfiguration):
        names = {s.id: s.name for s in entry.spacecraft}
        parts.append(
            list_table(
                ["Spacecraft", "Orbit"],
                [
                    [escape(names[sid]), escape(describe_orbit(orbit))]
                    for sid, orbit in configuration.orbits.items()
                ],
                [25, 75],
            )
        )
    elif isinstance(configuration, RadarConfiguration):
        parts.append(
            f"{configuration.band.value} band, {configuration.max_range / 1e3:g} km, "
            f"{configuration.min_elevation_angle:g} to "
            f"{configuration.max_elevation_angle:g} deg, beam width "
            f"{configuration.beam_width:g} deg.\n"
        )
    elif isinstance(configuration, GroundConfiguration):
        members = ", ".join(configuration.members) or "every station"
        parts.append(
            f"Stations: {escape(members)}; minimum elevation angle "
            f"{configuration.min_elevation_angle:g} deg.\n"
        )
    else:
        parts.append(
            (
                "Instruments at each station's height above the ground (of the "
                "table): "
                if configuration.height is None
                else f"Instruments {configuration.height:g} m above the ground: "
            )
            + ", ".join(
                f"{escape(spec.parameters['name'])} (``{spec.type}``)"
                for spec in configuration.instruments
            )
            + (
                ""
                if configuration.max_range is None
                else f", observing within {configuration.max_range:g} m"
            )
            + ".\n"
        )
    if record is not None:
        if validation.holdout_gap_days is None:
            gap = "no fitted values"
        elif validation.holdout_gap_days == 0:
            gap = "no holdout"
        else:
            gap = f"{validation.holdout_gap_days} days from the fitting data"
        source = f"`{record.source} <{REPOSITORY}{record.source}>`_"
        parts.append(
            f"**Reference:** {escape(record.reference)}, {record.period} "
            f"({gap}). **Results:** {source}, TAT-C {record.tatc_version}, version "
            f"{record.standard_version} of the system standard.\n"
        )
    rows = []
    for result in validation.gates:
        gate = result.gate
        if result.value is None:
            value, outcome = "not tested", "untested"
        else:
            value = gate.format_value(result.value)
            scopes = [
                m.scope
                for m in record.metrics
                if m.name == gate.metric and m.value == result.value and m.scope
            ]
            if scopes:
                value += f" ({escape(scopes[0])})"
            outcome = "pass" if result.passed else "**fail**"
        rows.append([gate.label, value, gate.format_limit(), outcome])
    parts.append("Gates, with the worst result over the spacecraft tested:\n")
    parts.append(
        list_table(["Metric", "Result", "Limit", "Outcome"], rows, [40, 30, 15, 15])
    )
    if validation.evidence_gaps:
        parts.append("Other gaps:\n")
        parts.append(
            "\n".join(f"* {escape(text)}" for text in validation.evidence_gaps) + "\n"
        )
    if configuration.limitations:
        parts.append("Limitations:\n")
        parts.append(
            "\n".join(f"* {escape(text)}" for text in configuration.limitations) + "\n"
        )
    return "\n".join(parts)


def _sources_of(model) -> str:
    """Writes the distinct sources of a model of sourced values."""
    sources = dict.fromkeys(f"{p.kind}: {p.source}" for p in model.provenance.values())
    return " ".join(escape(source) for source in sources)


def _receiver_rows(name: str, antennas: int, receivers) -> list[list[str]]:
    """Writes the rows of the receivers of a station or service."""
    if not receivers:
        return [[name, str(antennas), "any", "", "", "(no receivers published)"]]
    return [
        [
            name,
            str(antennas),
            r.band,
            f"{r.g_over_t:g}" if r.g_over_t is not None else "",
            f"{r.max_data_rate / 1e6:g}" if r.max_data_rate else "",
            _sources_of(r),
        ]
        for r in receivers
    ]


def render_communications(entry) -> str:
    """
    Writes the communications of a system: the transmitters of its
    spacecraft, the services of a relay, or the terminals of ground stations.

    Args:
        entry: The system.

    Returns:
        str: The tables, or an empty string without communications.
    """
    parts = []
    header = [
        "Station",
        "Antennas",
        "Band",
        "G/T (dB/K)",
        "Max rate (Mbit/s)",
        "Source",
    ]
    widths = [12, 8, 6, 8, 10, 56]
    if isinstance(entry, SatelliteSystem):
        rows = [
            [
                escape(spacecraft.name),
                escape(t.get_name()),
                t.band,
                f"{t.frequency / 1e9:g}" if t.frequency else "",
                f"{t.max_data_rate / 1e6:g}" if t.max_data_rate else "",
                _sources_of(t),
            ]
            for spacecraft in entry.spacecraft
            if spacecraft.communications is not None
            for t in spacecraft.communications.transmitters
        ]
        if rows:
            parts.append(
                "Transmitters of mission data, down to ground stations or across "
                "to relays (nominal, and not validated):\n"
            )
            parts.append(
                list_table(
                    [
                        "Spacecraft",
                        "Transmitter",
                        "Band",
                        "Frequency (GHz)",
                        "Rate (Mbit/s)",
                        "Source",
                    ],
                    rows,
                    [14, 16, 6, 8, 8, 48],
                )
            )
        for key, service in entry.services.items():
            parts.append(
                f'Service ``{key}`` (``build_relay(service="{key}")``): '
                + escape(service.description or "")
                + f" Antennas of each satellite: {service.antennas} "
                + f"({_sources_of(service)}).\n"
            )
            header[0] = "Service"
            parts.append(
                list_table(
                    header,
                    _receiver_rows(key, service.antennas, service.receivers),
                    widths,
                )
            )
    elif getattr(entry, "terminals", None):
        rows = []
        for station, terminal in entry.terminals.items():
            rows += _receiver_rows(
                escape(station), terminal.antennas, terminal.receivers
            )
        parts.append(
            "Terminals of stations (their antennas and receivers, nominal, and "
            "not validated; antennas: "
            + "; ".join(dict.fromkeys(_sources_of(t) for t in entry.terminals.values()))
            + "):\n"
        )
        parts.append(list_table(header, rows, widths))
    return "\n".join(parts)


def render_entry(entry) -> str:
    """
    Writes the section of a system.

    Args:
        entry (SystemEntry): The system.

    Returns:
        str: The section.
    """
    validation = entry.validation
    parts = [
        f".. _system-{entry.id}:\n",
        heading(entry.name, "="),
        f'**System:** ``get_system("{entry.id}")``. **Class:** '
        f"``{entry.system_class.value}``. **Tier:** `{validation.tier.value}`. "
        f"**Operator:** {escape(entry.operator)}."
        + {
            "transmitting": " **Role:** transmitting (navigation satellites, the "
            "transmitters of radio occultations).\n",
            "relaying": " **Role:** relaying (data relay satellites, built as a "
            "relay with ``build_relay``).\n",
        }.get(getattr(entry, "role", "observing"), "\n"),
    ]
    if entry.aliases:
        parts.append("**Also known as:** " + escape(", ".join(entry.aliases)) + ".\n")
    parts.append(escape(entry.selection) + "\n")
    if isinstance(entry, SatelliteSystem):
        parts.append(
            list_table(
                ["Spacecraft", "NORAD ID", "Status"],
                [
                    [
                        f"{escape(s.name)} (``{s.id}``)",
                        str(s.norad_id),
                        f"{s.status} as of {s.as_of.isoformat()}",
                    ]
                    for s in entry.spacecraft
                ],
                [40, 20, 40],
            )
        )
        groups = []  # spacecraft of the same resources, in order
        for spacecraft in entry.spacecraft:
            if spacecraft.resources is None:
                continue
            for resources, names in groups:
                if resources == spacecraft.resources:
                    names.append(spacecraft.name)
                    break
            else:
                groups.append((spacecraft.resources, [spacecraft.name]))
        for resources, names in groups:
            parts.append(
                f"Resources of {escape(', '.join(names))} (nominal, and not "
                "validated):\n"
            )
            parts.append(render_sourced([resources]))
    else:
        table = entry.stations
        path = f"src/tatc/resources/systems/tables/{table.file}"
        datum = (
            "a mean sea level as published"
            if table.vertical_datum is None
            else f"the {table.vertical_datum} geoid"
        )
        parts.append(
            f"**Stations:** {len(entry.get_members())}, as of {table.as_of.isoformat()} "
            f"(`{table.file} <{REPOSITORY}{path}>`_), at elevations above {datum}, from: "
            f"{escape(table.provenance.source)}.\n"
        )
    communications = render_communications(entry)
    if communications:
        parts.append(communications)
    if validation.missing_grades:
        parts.append(
            "Gaps of the system:\n\n"
            + "\n".join(
                f"* no configuration at the {grade.value} grade"
                for grade in validation.missing_grades
            )
            + "\n"
        )
    if entry.limitations:
        parts.append(
            "Limitations of every configuration:\n\n"
            + "\n".join(f"* {escape(text)}" for text in entry.limitations)
            + "\n"
        )
    for key in entry.configurations:
        parts.append(render_configuration(entry, key))
    return "\n".join(parts)


def render() -> str:
    """
    Writes the systems page.

    Returns:
        str: The page, as reStructuredText.
    """
    entries = sorted(
        (get_system(system_id) for system_id in get_system_ids()),
        key=lambda e: (e.system_class.value, e.name.lower()),
    )
    summary = list_table(
        ["System", "Class", "Tier", "Configurations", "Members"],
        [
            [
                f":ref:`{escape(e.name)} <system-{e.id}>`",
                f"``{e.system_class.value}``",
                f"`{e.validation.tier.value}`",
                ", ".join(
                    f"``{key}`` ({c.grade.value}, "
                    f"{e.validation.configurations[key].tier.value})"
                    for key, c in e.configurations.items()
                ),
                (
                    ", ".join(escape(s.name) for s in e.spacecraft)
                    if isinstance(e, SatelliteSystem)
                    else f"{len(e.get_members())} stations"
                ),
            ]
            for e in entries
        ],
        [20, 14, 10, 30, 26],
    )
    intro = f"""\
.. This page is written by systems_page.py on each build. Do not edit it.

==============
System Catalog
==============

The systems of :mod:`tatc.catalog` are satellite programs, radar networks, and
surface networks, from which to build the platforms of baseline systems in
pre-phase A studies, such as the programs of record that a proposed system adds
to. Each system states what was tested, against what reference data, and how
well. This page is written from the systems and their records when the
documentation is built.

A system's tier is computed from its results and the thresholds of the
:ref:`system standard <system-standard>` (version {SYSTEM_STANDARD_VERSION}),
and cannot be declared. Values fitted to reference data are tested on data at
least {MIN_HOLDOUT_GAP_DAYS} days from their fitting data. A system's tier for a
use is that of its weakest configuration at the use's grade (`get_tier`), by
which systems can be listed.

.. code-block:: python

    from tatc.catalog import get_system, list_systems

    jpss = get_system("jpss")
    jpss.validation  # tier, gate results, and gaps of each configuration
    list_systems(tier="validated", grade="ground_track")  # validated for tracks
    # the planes of the orbits, at an epoch, with their cataloged instruments
    satellites = jpss.build(epoch=start, time_step=10)
    # orbits maintained on JPSS's repeat ground track, at any epoch
    satellites = jpss.build("ground_track", time_step=10)
    radars = get_system("nexrad").build(region=region)
    stations = get_system("uscrn").build(radius=10000)

Satellites carry the instruments of the instrument catalog (:doc:`catalog`) that
list them, and instrument entries list their satellites by the systems'
spacecraft identifiers. Orbits are idealized, so that they do not age as
element sets do: an orbit at the plane grade has the relative phases of a
constellation whose operator maintains them, or else phases (and, if inclined,
nodes) spaced evenly among the satellites built, so it represents the
statistics of revisits and coverage; an orbit at the ground track grade follows the maintained repeat ground track, so
it also represents where, and to about a minute when, passes occur. Build orbits
from current element sets (by NORAD catalog number) for passes to seconds.

Stations are built from dated tables, at their ground elevations above the WGS
84 ellipsoid (heights above mean sea level plus the EGM2008 geoid height; those
known to be published above another vertical datum, such as NAVD 88, are converted
to the geoid in the table, and those above a mean sea level that is not identified
may be off by up to about 1.8 m in the United States), with
the scanning of a radar network's configuration or the instruments of a surface
network's. The footprint of an in-situ instrument (``InSituInstrument``) is a
disk of an assumed radius, which a study should set for its variable. Aircraft
and their sensors are not cataloged here: HyPlan catalogs them, and
:mod:`tatc.preprocess` adapts them (``aircraft_from_hyplan``,
``trajectory_from_waypoints``, and ``instrument_from_sensor``).

"""
    body = "\n".join(render_entry(entry) for entry in entries)
    return intro + summary + "\n" + body


def write_systems_page(path: pathlib.Path) -> None:
    """
    Writes the systems page, if it changed, so that unchanged builds stay cached.

    Args:
        path (pathlib.Path): The file to write.
    """
    text = render()
    if not path.exists() or path.read_text(encoding="utf-8") != text:
        path.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    write_systems_page(pathlib.Path(__file__).parent / "systems.rst")
