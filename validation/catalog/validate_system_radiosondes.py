"""
Validates the catalog's radiosonde stations (system `radiosondes`) against an
independent DEM and the stations launching, as of the last day of NOAA's
Integrated Global Radiosonde Archive (IGRA) on the day of the run.

* Siting: the table's ground elevations compared with those of the Copernicus
  DEM GLO-30 at its positions, for the stations whose elevation was in IGRA's list
  when the table was built (the DEM gave the others', which `DEM_ELEVATIONS`
  lists). IGRA's positions and elevations are those of the
  WMO's station metadata (OSCAR/Surface), and no independent source gives those
  of the whole network, so the positions are not tested; an elevation far from
  the DEM's shows a station whose position or elevation is wrong.
* Membership: the fixed stations with at least `MIN_LAUNCHES` soundings of the
  boundary layer in the `REPORTING_DAYS` days ending on the archive's last day,
  compared with the table's stations. As the table is built from the same
  archive, recall measures the stations that began (or resumed) launching since
  the table's snapshot, and precision the table's stations that stopped, so a
  test is held out from the snapshot by `MIN_HOLDOUT_GAP_DAYS` and the
  `REPORTING_DAYS`. Those always include a whole calendar month, as the archive
  seems to add the soundings of some stations by the month: in the archives
  ending on 28 and 31 December 2026, those of 36 stations of many countries, most
  launching daily, ended on 30 November.

A sounding of the boundary layer has at least `MIN_LEVELS` levels of temperature
and of humidity within `LOW` of the pressure of its first level, which leaves
out stations that launch only balloons tracked for winds (pilot balloons).

With `--fit`, it builds the table instead
(`resources/systems/tables/radiosondes.csv`): each such station, by its IGRA
identifier (whose first two letters are its FIPS country code, and whose last
five digits are its WMO number), at the position and elevation of IGRA's list, or
the elevation of the Copernicus DEM where the list has none (whose identifiers it
writes to `DEM_ELEVATIONS`, so that no test compares the DEM with itself).
It prints the hours of the launches, which the catalog does not hold.

Downloads (about 300 MB) are cached in a folder of the archive's last day, as a
file of the launches of each station.

Usage:
    python validate_system_radiosondes.py radiosondes DIRECTORY --fit
    python validate_system_radiosondes.py radiosondes DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import io
import pathlib
import re
import zipfile
from concurrent.futures import ProcessPoolExecutor
from datetime import date, datetime, timedelta

import numpy as np
import pandas as pd

from tatc.catalog import SystemClass
from tatc.catalog.records import format_period
from validation_io.archives import get_with_retries
from validation_io.cli import parse_system_run
from validation_io.records import (
    REPOSITORY,
    p95_metric,
    system_result,
    value_metric,
    write_system_record,
)
from validation_io.stations import cached_download, membership, read_dem_elevations

TABLES = REPOSITORY / "src" / "tatc" / "resources" / "systems" / "tables"
IGRA = "https://www.ncei.noaa.gov/data/integrated-global-radiosonde-archive/"
STATIONS = IGRA + "doc/igra2-station-list.txt"
# the soundings of each station since January 1 of this year or the last
SOUNDINGS = IGRA + "access/data-y2d/"
# the columns of the list of stations
COLUMNS = {
    "id": (0, 11),
    "latitude": (12, 20),
    "longitude": (21, 30),
    "ground": (31, 37),
    "state": (38, 40),
    "name": (41, 71),
}
# the pressure (Pa) below that of a sounding's first level within which its
# levels are counted (about the lowest 3 km), and the fewest of a sounding
LOW, MIN_LEVELS = 30000, 3
# the days over which a station's soundings are counted (the fewest that always
# include a whole calendar month), and the fewest of them
REPORTING_DAYS, MIN_LAUNCHES = 61, 2
# the identifiers of the table's stations whose elevations are the Copernicus DEM's
DEM_ELEVATIONS = pathlib.Path(__file__).parent / "radiosondes_dem_elevations.txt"
# the concurrent downloads
WORKERS = 6
REFERENCE = (
    "the ground elevations of the Copernicus DEM GLO-30, and the stations "
    "launching radiosondes in NOAA's Integrated Global Radiosonde Archive"
)


def list_files() -> tuple[dict[str, str], date]:
    """
    Lists the archive's files of soundings, by station, and gets the day they
    were last changed.
    """
    listing = get_with_retries(SOUNDINGS).text
    files = {
        name[:11]: name for name in re.findall(r'href="(\w{11}-data[^"]+)"', listing)
    }
    changed = re.findall(r"(\d{4}-\d{2}-\d{2}) \d{2}:\d{2}", listing)
    return files, max(datetime.strptime(d, "%Y-%m-%d").date() for d in changed)


def parse_launches(text: str) -> pd.DataFrame:
    """
    Parses a file of soundings to a row for each: its day, nominal hour (UTC, 99
    if unknown), and levels of temperature (`low_t`) and humidity (`low_q`)
    within `LOW` of the pressure of its first.
    """
    rows, floor = [], None
    for line in text.splitlines():
        if line.startswith("#"):
            rows.append(
                {
                    "date": f"{line[13:17]}-{line[18:20]}-{line[21:23]}",
                    "hour": int(line[24:26]),
                    "low_t": 0,
                    "low_q": 0,
                }
            )
            floor = None
            continue
        pressure = int(line[9:15])
        if pressure <= 0:
            continue
        if floor is None:
            floor = pressure - LOW
        if pressure >= floor:
            # -8888 is a value removed by quality control, and -9999 a missing one
            rows[-1]["low_t"] += int(line[22:27]) > -8888
            rows[-1]["low_q"] += int(line[28:33]) > -8888 or int(line[34:39]) > -8888
    return pd.DataFrame(rows, columns=["date", "hour", "low_t", "low_q"])


def read_launches(file: str, directory: pathlib.Path) -> pd.DataFrame:
    """Reads the launches of a station's file, cached in a directory."""
    path = directory / "launches" / f"{file[:11]}.csv"
    if not path.exists():
        archive = zipfile.ZipFile(
            io.BytesIO(get_with_retries(SOUNDINGS + file).content)
        )
        launches = parse_launches(archive.read(archive.namelist()[0]).decode("ascii"))
        path.parent.mkdir(parents=True, exist_ok=True)
        # renamed when complete, so that an interrupted run leaves no partial file
        temporary = path.with_suffix(".part")
        launches.to_csv(temporary, index=False)
        temporary.replace(path)
    return pd.read_csv(path, parse_dates=["date"])


def read_soundings(
    files: dict[str, str], directory: pathlib.Path
) -> tuple[pd.DataFrame, list[date]]:
    """
    Reads the soundings of the boundary layer of every station (`station`,
    `date`, `hour`) in the `REPORTING_DAYS` days ending on the archive's last
    day, and those days.
    """
    with ProcessPoolExecutor(WORKERS) as executor:
        tables = list(
            executor.map(read_launches, files.values(), [directory] * len(files))
        )
    table = pd.concat(tables, keys=files, names=["station"]).reset_index("station")
    last = table.date.max().date()
    days = [last - timedelta(days=i) for i in reversed(range(REPORTING_DAYS))]
    low = (table.low_t >= MIN_LEVELS) & (table.low_q >= MIN_LEVELS)
    return table[low & (table.date >= pd.Timestamp(days[0]))], days


def read_stations(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads IGRA's list of stations that are not mobile (ships), without its rows of
    totals, which have no identifier.
    """
    text = cached_download(STATIONS, directory / "stations.txt").decode("utf-8")
    table = pd.DataFrame(
        {key: line[slice(*span)].strip() for key, span in COLUMNS.items()}
        for line in text.splitlines()
        if line[:11].strip()
    )
    for column in ("latitude", "longitude", "ground"):
        table[column] = table[column].astype(float)
    # a missing elevation is -999.9 (or -998.8), and mobile stations have a latitude
    # of -98.8888
    table["ground"] = table.ground.where(table.ground > -900)
    return table[table.latitude >= -90].set_index("id")


def get_launching(soundings: pd.DataFrame, stations: pd.DataFrame) -> set[str]:
    """Gets the fixed stations with at least `MIN_LAUNCHES` of the soundings."""
    counts = soundings.station.value_counts()
    return set(counts[counts >= MIN_LAUNCHES].index) & set(stations.index)


def build_table(
    soundings: pd.DataFrame, stations: pd.DataFrame, directory: pathlib.Path
) -> tuple[pd.DataFrame, list[str]]:
    """
    Builds the table of the network's stations (see `--fit`), and lists those
    whose elevations are the DEM's.
    """
    table = stations.loc[sorted(get_launching(soundings, stations))].copy()
    missing = table.ground.isna()
    print(
        f"  {missing.sum()} stations without an elevation in the list, given the DEM's"
    )
    table.loc[missing, "ground"] = read_dem_elevations(
        table[missing], directory / "missing.json", dep=False
    ).round(1)
    if table.ground.isna().any():
        print(
            f"  left out, outside the DEM too: {list(table.index[table.ground.isna()])}"
        )
        table = table.dropna(subset="ground")
    table["name"] = [
        f"{row.name_}, {row.state}" if row.state else row.name_
        for row in table.rename(columns={"name": "name_"}).itertuples()
    ]
    used = soundings[soundings.station.isin(table.index)]
    daily = used.groupby("station").size() / REPORTING_DAYS
    print(f"  launches a day by station: {daily.describe().round(2).to_dict()}")
    share = 100 * used.hour.value_counts(normalize=True)
    print(f"  percent of launches by nominal hour: {share.round(1).head(8).to_dict()}")
    columns = ["id", "name", "latitude", "longitude", "ground"]
    return table.reset_index()[columns], list(table.index[missing[table.index]])


def test(
    table: pd.DataFrame,
    soundings: pd.DataFrame,
    stations: pd.DataFrame,
    directory: pathlib.Path,
) -> list[dict]:
    """Tests the siting and membership of the network's table."""
    indexed = table.set_index("id")
    dem = read_dem_elevations(indexed, directory / "dem.json", dep=False)
    # not those that the DEM gave, even if the archive's list has them by now
    listed = ~indexed.index.isin(DEM_ELEVATIONS.read_text().split())
    errors = (indexed.ground - dem)[listed].dropna()
    print(
        f"  {len(errors)} of {len(table)} stations with an elevation and a DEM; median "
        f"ground above it {np.median(errors):+.1f} m, median error "
        f"{np.median(errors.abs()):.1f} m"
    )
    for station, error in errors[errors.abs() > 50].sort_values().items():
        print(f"    {station} {indexed.name[station]}: {error:+.0f} m")
    launching = get_launching(soundings, stations)
    recall, precision = membership(set(table.id), launching)
    print(f"  missing from the table: {sorted(launching - set(table.id))}")
    print(f"  not launching: {sorted(set(table.id) - launching)}")
    return [
        p95_metric("ground_elevation_error_p95", errors.to_numpy()),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
    ]


def main():
    """Builds or tests the table of the network's stations."""
    run = parse_system_run(__doc__, system_classes=[SystemClass.SURFACE_NETWORK])
    if run.entry.id != "radiosondes":
        raise SystemExit("this script validates radiosondes")
    if run.days:
        raise SystemExit("the days are those of the archive, so none can be given")
    files, changed = list_files()
    directory = run.directory / f"{changed}"
    soundings, days = read_soundings(files, directory)
    stations = read_stations(directory)
    period = format_period(days)
    print(f"  {len(files)} stations in the archive, which ends on {days[-1]}")
    if run.fit:
        table, of_dem = build_table(soundings, stations, directory)
        path = TABLES / run.entry.stations.file
        table.to_csv(path, index=False, lineterminator="\n")
        DEM_ELEVATIONS.write_text("\n".join(of_dem) + "\n", newline="\n")
        print(
            f"wrote {len(table)} stations to {path}, and the {len(of_dem)} with the "
            f"DEM's elevations to {DEM_ELEVATIONS}; set the table's as_of to "
            f"{days[-1]}, and the period of its provenance to the same day, in "
            f"{run.entry.id}.yml"
        )
        return
    metrics = test(run.entry.stations.load(), soundings, stations, directory)
    for metric in metrics:
        print(f"  {metric['name']}: {metric['value']}")
    results = {}
    for key in run.configurations:
        if run.write:
            run.warn_holdout(key, period)
        results[key] = system_result(
            run.entry,
            key,
            source=run.source,
            reference=REFERENCE,
            period=period,
            platforms=[run.entry.id],
            metrics=metrics,
        )
    if run.write:
        write_system_record(run.entry, results)


if __name__ == "__main__":
    main()
