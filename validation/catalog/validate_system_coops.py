"""
Validates the catalog's NOAA CO-OPS water level stations (system
`coops_water_levels`) against the water levels the stations report, as of the
day of the run (UTC).

* Siting: the table's water surface elevations (its `ground`) compared with the
  mean water level each station reports over the `REPORTING_DAYS` days before
  the day of the run, on the same datum (NAVD 88 at a tidal station leveled to
  it, IGLD 85 on the Great Lakes, or the station's mean sea level), which
  averages out most of the tide. A difference is the water's departure from
  the datum's mean in the week (sea level change since the National Tidal
  Datum Epoch of 1983 to 2001, surge, and the seasonal and yearly levels of the
  Great Lakes) or an error of the table's datums. The stations' positions are
  not tested: CO-OPS surveys its stations' positions, and the other lists of
  them (NDBC's active stations and the NWS's National Water Prediction Service)
  give them only to within a median of 60 to 80 m and a 95th percentile of 0.6
  to 1.2 km of CO-OPS's, rounded or of other sensors.
* Membership: the stations of CO-OPS's list of water level stations that
  reported a water level in the `REPORTING_DAYS` days before the day of the
  run, compared with the table's stations. As the table is built from the same
  list, recall measures the stations added to the network since the table's
  snapshot (and those of the list left out of the table, which have no datums),
  and precision the table's stations that no longer report, so a test is held
  out from the snapshot by `MIN_HOLDOUT_GAP_DAYS`.

With `--fit`, it builds the table instead
(`resources/systems/tables/coops_water_levels.csv`) from the CO-OPS Metadata
API: each station of its list of water level stations, by its station
identifier, at its position, with the elevation (meters above mean sea level)
of its mean water surface as its `ground`: its mean sea level above NAVD 88 (or
the vertical datum of a territory, such as PRVD02), where the station is leveled
to one; the Low Water Datum of a Great Lake (IGLD 85) on the Great Lakes; and 0
(its own mean sea level) at a tidal station leveled to no vertical datum.
Stations without datums are left out. Downloads are cached in a folder of the
day.

Usage:
    python validate_system_coops.py coops_water_levels DIRECTORY --fit
    python validate_system_coops.py coops_water_levels DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import pathlib
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timedelta, timezone

import pandas as pd

from tatc.catalog import SystemClass, SystemEntry
from validation_io.cli import SystemRun, parse_system_run
from validation_io.records import (
    REPOSITORY,
    p95_metric,
    system_result,
    value_metric,
    write_system_record,
)
from validation_io.stations import cached_download, membership

TABLES = REPOSITORY / "src" / "tatc" / "resources" / "systems" / "tables"
METADATA = "https://api.tidesandcurrents.noaa.gov/mdapi/prod/webapi/"
DATA = "https://api.tidesandcurrents.noaa.gov/api/prod/datagetter"
# the vertical datums of a state or territory to which tidal stations are
# leveled, by their names in the stations' datums
VERTICAL_DATUMS = ("NAVD88", "PRVD02", "VIVD09", "GUVD04", "ASVD02")
# the Low Water Datum of a Great Lakes station, on IGLD 85
LAKE_DATUM = "GL_LWD"
# the days before the day of the run within which a station is reporting
REPORTING_DAYS = 7
# the concurrent requests of the stations' data
WORKERS = 8
REFERENCE = (
    "the mean water level each station reports over a week, on its datum, and "
    "the stations reporting water levels to CO-OPS"
)


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """Gets the day of a run: today, as the stations reporting are those of now."""
    del entry, fitting
    return [today()]


def read_stations(directory: pathlib.Path) -> pd.DataFrame:
    """Reads CO-OPS's list of water level stations, indexed by identifier."""
    data = json.loads(
        cached_download(
            METADATA + "stations.json",
            directory / "stations.json",
            type="waterlevels",
        )
    )
    return pd.DataFrame(data["stations"]).set_index("id")


def read_datums(station: str, directory: pathlib.Path) -> dict[str, float]:
    """Reads a station's datums (meters above its station datum), by name."""
    data = json.loads(
        cached_download(
            METADATA + f"stations/{station}/datums.json",
            directory / "datums" / f"{station}.json",
            units="metric",
        )
    )
    return {
        datum["name"]: datum["value"]
        for datum in data.get("datums") or []
        if datum.get("value") is not None
    }


def get_reference(datums: dict[str, float]) -> tuple[str, float] | None:
    """
    Gets a station's datum of its data (`NAVD`, `IGLD`, or `MSL`) and the
    elevation of its mean water surface above mean sea level (meters), or
    `None` if it has no datums.
    """
    if LAKE_DATUM in datums:
        return "IGLD", datums[LAKE_DATUM]
    if "MSL" not in datums:
        return None
    for name in VERTICAL_DATUMS:
        if name in datums:
            return ("NAVD" if name == "NAVD88" else "MSL"), datums["MSL"] - datums[name]
    return "MSL", 0.0


def read_references(
    stations: pd.DataFrame, directory: pathlib.Path
) -> dict[str, tuple[str, float] | None]:
    """Gets the datum of the data and the water surface of each station."""
    with ThreadPoolExecutor(WORKERS) as executor:
        datums = list(executor.map(lambda s: read_datums(s, directory), stations.index))
    return {s: get_reference(d) for s, d in zip(stations.index, datums)}


def build_table(directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of the network's stations (see `--fit`)."""
    stations = read_stations(directory)
    references = read_references(stations, directory)
    missing = [s for s, r in references.items() if r is None]
    print(f"  {len(missing)} stations without datums, left out:")
    for station in missing:
        print(f"    {station} {stations.name[station]}, {stations.state[station]}")
    stations = stations.drop(missing)
    states = stations.state.where(stations.state.str.len() == 2)
    return (
        pd.DataFrame(
            {
                "id": stations.index,
                "name": (stations.name.str.strip() + ", " + states).fillna(
                    stations.name.str.strip()
                ),
                "latitude": stations.lat,
                "longitude": stations.lng,
                "ground": [round(references[s][1], 3) for s in stations.index],
            }
        )
        .reset_index(drop=True)
        .sort_values("id")
    )


def read_water_levels(station: str, datum: str, directory: pathlib.Path) -> pd.Series:
    """
    Reads a station's water levels (meters, on a datum, 6-minute) of the
    `REPORTING_DAYS` days before the day of the run, by time (UTC), empty if
    it reported none.
    """
    data = json.loads(
        cached_download(
            DATA,
            directory / "water_levels" / f"{station}-{datum}.json",
            station=station,
            product="water_level",
            datum=datum,
            begin_date=f"{today() - timedelta(days=REPORTING_DAYS):%Y%m%d}",
            end_date=f"{today():%Y%m%d}",
            units="metric",
            time_zone="gmt",
            format="json",
            application="tatc_validation",
        )
    )
    values = [
        (pd.Timestamp(v["t"]), float(v["v"])) for v in data.get("data", []) if v["v"]
    ]
    return pd.Series(dict(values), dtype=float)


def read_reports(
    directory: pathlib.Path,
) -> tuple[dict[str, str], dict[str, pd.Series]]:
    """
    Reads the water levels of every station of the day's list, on its datum
    (`STND` where it has none), with each station's datum.
    """
    stations = read_stations(directory)
    references = read_references(stations, directory)
    datums = {s: (r[0] if r else "STND") for s, r in references.items()}
    with ThreadPoolExecutor(WORKERS) as executor:
        levels = executor.map(
            lambda s: read_water_levels(s, datums[s], directory), datums
        )
        return datums, dict(zip(datums, levels))


def test(table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of the network's table."""
    datums, levels = read_reports(directory)
    reporting = {s for s, level in levels.items() if len(level)}
    indexed = table.set_index("id")
    errors = {}
    for station, row in indexed.iterrows():
        if station not in reporting:
            continue
        mean = levels[station].mean()
        # levels on a station's mean sea level are above the table's ground
        # where it is leveled to a vertical datum other than NAVD 88
        if datums[station] == "MSL":
            mean += row.ground
        errors[station] = row.ground - mean
    errors = pd.Series(errors)
    print(
        f"  {len(errors)} of {len(table)} stations with water levels; median "
        f"mean water level above the table's {-errors.median():+.3f} m"
    )
    for station, error in errors[errors.abs() > 0.5].sort_values().items():
        print(f"    {station} {indexed.name[station]}: {error:+.2f} m")
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {sorted(reporting - set(table.id))}")
    print(f"  not reporting: {sorted(set(table.id) - reporting)}")
    return [
        p95_metric("ground_elevation_error_p95", errors.to_numpy()),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
    ]


def fit(run: SystemRun, directory: pathlib.Path) -> None:
    """Builds the table of the network's stations."""
    table = build_table(directory)
    path = TABLES / run.entry.stations.file
    table.to_csv(path, index=False, lineterminator="\n")
    print(
        f"wrote {len(table)} stations to {path}; set the table's as_of and the "
        f"period of its provenance to {today()} in {run.entry.id}.yml"
    )


def main():
    """Builds or tests the network's table, as the command line asks."""
    run = parse_system_run(
        __doc__,
        system_classes=[SystemClass.SURFACE_NETWORK],
        default_days=default_days,
    )
    if run.entry.id != "coops_water_levels":
        raise SystemExit("this script validates coops_water_levels")
    if run.days != [today()]:
        raise SystemExit("the stations reporting are those of today; give no days")
    directory = run.directory / f"{today()}"
    if run.fit:
        fit(run, directory)
        return
    metrics = test(run.entry.stations.load(), directory)
    for metric in metrics:
        print(f"  {metric['name']}: {metric['value']}")
    results = {}
    for key in run.configurations:
        if run.write:
            run.warn_holdout(key)
        results[key] = system_result(
            run.entry,
            key,
            source=run.source,
            reference=REFERENCE,
            period=run.period,
            platforms=[run.entry.id],
            metrics=metrics,
        )
    if run.write:
        write_system_record(run.entry, results)


if __name__ == "__main__":
    main()
