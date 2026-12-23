"""
Validates the catalog's Tropical Atmosphere Ocean (TAO) array (system `tao`)
against the GPS positions of its moorings on later days and the moorings
reporting data, as of the day of the run (UTC).

* Siting: the table's positions compared with the median GPS fixes of each
  mooring (hourly, to 0.01 degrees, from NDBC's TAO data download) over the
  days of the test, which are held out from those of the table by at least
  `MIN_HOLDOUT_GAP_DAYS`. A mooring swings about its anchor within a watch
  circle of about 3 nautical miles, so the errors measure that swing (and the
  rounding of the fixes) more than the table's fit. The percent of the
  table's moorings with fixes on those days is `reference_matched`. The days
  default to the `TEST_DAYS` days ending `TEST_LAG_DAYS` before the day of the
  run, as the download has positions only through about a month before, or, if
  those are too close to the table's snapshot, to the last that are held out
  before it. The elevations (0, the sea surface) are not tested.
* Membership: the active sites of the TAO download's list that have reported
  sea surface temperature or surface meteorological data (winds, air
  temperature, humidity) in the `REPORTING_DAYS` days before the day of the
  run, compared with the table's moorings. They are held out from the table's
  snapshot in a run at least `MIN_HOLDOUT_GAP_DAYS` + `REPORTING_DAYS` days
  after it.

With `--fit`, it builds the table instead
(`resources/systems/tables/tao.csv`) from NDBC's lists: each active station of
its TAO program, by its WMO identifier, at the median GPS fix of its latest
deployment over the `FIT_DAYS` days ending on its last fix on or before the
last day of the fit (by default the `FIT_DAYS` days ending `FIT_LAG_DAYS`
before the day of the run), with a `ground` of 0 (the sea surface). Its
positions are those the moorings were deployed to, which differ from the
nominal sites of NDBC's lists by up to hundreds of kilometers. Downloads are
cached in a folder of the day.

Usage:
    python validate_system_tao.py tao DIRECTORY [DAY ...] --fit
    python validate_system_tao.py tao DIRECTORY [DAY ...] [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import pathlib
import re
import xml.etree.ElementTree as ET
from datetime import date, datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.catalog import SystemClass, SystemEntry
from tatc.catalog.records import format_period
from tatc.catalog.standard import MIN_HOLDOUT_GAP_DAYS
from validation_io.archives import get_with_retries
from validation_io.cli import SystemRun, parse_system_run
from validation_io.records import (
    REPOSITORY,
    p95_metric,
    system_result,
    value_metric,
    write_system_record,
)
from validation_io.stations import cached_download, horizontal_errors, membership

TABLES = REPOSITORY / "src" / "tatc" / "resources" / "systems" / "tables"
ACTIVE = "https://www.ndbc.noaa.gov/activestations.xml"
TAO = "https://tao.ndbc.noaa.gov/"
# the sites of the TAO download (by WMO identifier, with the names of its
# files, such as T2S155W), active or historical
SITES = TAO + "taostations.json"
# the form of the TAO download, which answers with links to the files it made
DOWNLOAD = TAO + "data-download/"
PROGRAM = "TAO"
# the days over which a mooring's GPS fixes are pooled to fit its position
FIT_DAYS = 14
# the days before the day of the run on which the fit ends by default: the
# lag of the download's positions and the holdout gap
FIT_LAG_DAYS = 70
# the days of the test of positions, and the days before the day of the run on
# which they end by default (the download's positions lag about a month), unless
# they are too close to the table's snapshot (see `default_days`)
TEST_DAYS = 7
TEST_LAG_DAYS = 31
# the days before the day of the run within which a mooring is reporting
REPORTING_DAYS = 7
# the days of GPS fixes read before the fit's last day, to find a mooring's
# latest fixes if it has none on the days of the fit
HISTORY_DAYS = 730
# the kinds of data of the TAO download that show a mooring reporting
REPORTED = ("sst", "met")
# the columns of data in the rows of each kind of file, which codes of their
# quality and mode follow: longitude and latitude; sea surface temperature; and
# winds (4), air temperature, and relative humidity
COLUMNS = {"pos": 2, "sst": 1, "met": 6}
# what the TAO download answers if a site has no data on the days
NO_DATA = "No files match search criteria"
REFERENCE = (
    "the GPS positions of the moorings and the moorings reporting sea surface "
    "temperature or surface meteorological data, from NDBC's TAO data download"
)


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """
    Gets the days of a run's positions: those of the fit (`FIT_DAYS` days
    ending `FIT_LAG_DAYS` before the day of the run) or of the test
    (`TEST_DAYS` days ending `TEST_LAG_DAYS` before it). If any day of the test
    is fewer than `MIN_HOLDOUT_GAP_DAYS` after the table's snapshot, the test's
    days end that long before the snapshot instead, which is still after the
    days of the fit by more than that.
    """
    count, lag = (FIT_DAYS, FIT_LAG_DAYS) if fitting else (TEST_DAYS, TEST_LAG_DAYS)
    last = today() - timedelta(days=lag)
    if not fitting:
        snapshot, gap = entry.stations.as_of, timedelta(days=MIN_HOLDOUT_GAP_DAYS)
        if last - timedelta(days=count - 1) < snapshot + gap:
            last = min(last, snapshot - gap)
    return [last - timedelta(days=i) for i in reversed(range(count))]


def read_active(directory: pathlib.Path) -> pd.DataFrame:
    """Reads NDBC's active stations of its TAO program, indexed by identifier."""
    root = ET.fromstring(cached_download(ACTIVE, directory / "activestations.xml"))
    rows = [
        station.attrib
        for station in root.iter("station")
        if station.get("pgm") == PROGRAM
    ]
    return pd.DataFrame(rows).set_index("id")


def read_sites(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads the sites of the TAO download, indexed by identifier (a site listed
    once as a mooring and once for its current meter is one site).
    """
    sites = pd.DataFrame(json.loads(cached_download(SITES, directory / "sites.json")))
    return sites.drop_duplicates("id").set_index("id")


def download(
    name: str, kind: str, first: date, last: date, directory: pathlib.Path
) -> str:
    """
    Downloads (once) a site's data of a kind (such as `pos`, `sst`, or `met`)
    at their highest resolution from the TAO download, as its text file (empty
    if the download answers that it has no data on the days). Any other answer
    without a file raises `RuntimeError`, and is not cached.
    """
    path = directory / "tao" / f"{name}_{kind}_{first}_{last}.ascii"
    if not path.exists():
        form = get_with_retries(
            DOWNLOAD + "process-results.php",
            params={
                "type": kind,
                "reso": "hres",
                "startdate": f"{first}",
                "enddate": f"{last}",
                "format": "ascii",
                "compression": "none",
                "stations": name,
            },
        ).text
        link = re.search(r'href="(cache/[^"]+\.ascii)"', form)
        if link:
            text = get_with_retries(DOWNLOAD + link.group(1)).text
        elif NO_DATA in form:
            text = ""
        else:
            raise RuntimeError(f"the TAO download gave no file of {name}'s {kind} data")
        if link and not text.startswith("Platform:"):
            raise RuntimeError(f"the file of {name}'s {kind} data is malformed")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
    return path.read_text()


def read_rows(text: str, kind: str) -> pd.DataFrame:
    """
    Reads the rows of a file of a kind of the TAO download: their times (UTC),
    values (`NaN` where missing, without the codes of quality that follow
    them), and deployments.
    """
    missing = {float(m) for m in re.findall(r"(-[\d.]+) = missing", text)}
    rows = []
    deployment = None
    for line in text.splitlines():
        match = re.match(r"(\d{8}) (\d{6})((?:\s+-?[\d.]+)+)", line)
        if match is None:
            continue
        extra = re.search(r"\s([A-Z]{2}\d{3}[A-Z]-\d{8})\s", line)
        deployment = extra.group(1) if extra else deployment
        values = [float(v) for v in match.group(3).split()[: COLUMNS[kind]]]
        rows.append(
            {
                "time": datetime.strptime(
                    match.group(1) + match.group(2), "%Y%m%d%H%M%S"
                ),
                "values": [np.nan if v in missing else v for v in values],
                "deployment": deployment,
            }
        )
    return pd.DataFrame(rows, columns=["time", "values", "deployment"])


def read_fixes(text: str) -> pd.DataFrame:
    """Reads the GPS fixes of a file of positions (longitude, latitude)."""
    rows = read_rows(text, "pos")
    fixes = pd.DataFrame(rows["values"].tolist(), columns=["longitude", "latitude"])
    fixes["time"] = rows.time
    fixes["deployment"] = rows.deployment
    return fixes.dropna()


def median_position(fixes: pd.DataFrame) -> tuple[float, float]:
    """
    Gets the median position (latitude, longitude) of GPS fixes, across the
    antimeridian if they straddle it.
    """
    longitude = float(np.median(fixes.longitude % 360))
    longitude = longitude - 360 if longitude >= 180 else longitude
    return round(float(np.median(fixes.latitude)), 3), round(longitude, 3)


def fit_position(fixes: pd.DataFrame) -> tuple[tuple, set[date]]:
    """
    Fits a mooring's position: the median of the fixes of its latest
    deployment over the `FIT_DAYS` days ending on its last fix. Returns the
    position and the days of its fixes.
    """
    latest = fixes[fixes.deployment == fixes.deployment.iloc[-1]]
    end = latest.time.iloc[-1].date()
    used = latest[latest.time.dt.date > end - timedelta(days=FIT_DAYS)]
    return median_position(used), set(used.time.dt.date)


def print_offsets(table: pd.DataFrame) -> None:
    """Prints the distances of the table's positions from the nominal sites."""
    nominal = table[["nominal_latitude", "nominal_longitude"]].set_axis(
        ["latitude", "longitude"], axis=1
    )
    offsets = pd.Series(horizontal_errors(table, nominal), index=table.index) / 1e3
    print(f"  median distance from the nominal sites {offsets.median():.0f} km")
    for station, offset in offsets[offsets > 50].sort_values().items():
        print(f"    {station} {table.name[station]}: {offset:.0f} km")


def build_table(run: SystemRun, directory: pathlib.Path) -> tuple[pd.DataFrame, str]:
    """
    Builds the table of the array's moorings (see `--fit`), and the period of
    the fixes of its positions (which the table's provenance does not state:
    its period is the day of its snapshot of the active stations).
    """
    active = read_active(directory)
    sites = read_sites(directory)
    last = run.days[-1]
    days = set()
    rows = []
    for station in active.itertuples():
        nominal = (float(station.lat), float(station.lon))
        fixes = read_fixes(
            download(
                sites.name[station.Index],
                "pos",
                last - timedelta(days=HISTORY_DAYS),
                last,
                directory,
            )
        )
        label = f"{station.Index} {station.name}"
        if fixes.empty:
            print(f"  {label}: no fixes, at its nominal site")
            position = nominal
        else:
            position, used = fit_position(fixes)
            if max(used) < run.days[0]:
                print(f"  {label}: no fixes on the fit's days, at its latest")
            days |= used
        rows.append(
            {
                "id": station.Index,
                "name": station.name,
                "latitude": position[0],
                "longitude": position[1],
                "ground": 0.0,
                "nominal_latitude": nominal[0],
                "nominal_longitude": nominal[1],
            }
        )
    table = pd.DataFrame(rows).set_index("id")
    print_offsets(table)
    table = table.sort_index().reset_index()
    columns = ["id", "name", "latitude", "longitude", "ground"]
    return table[columns], format_period(days)


def get_reporting(directory: pathlib.Path) -> tuple[set[str], list[date]]:
    """
    Gets the active sites of the TAO download that reported a value of sea
    surface temperature or surface meteorological data in the `REPORTING_DAYS`
    days before the day of the run, and those days.
    """
    sites = read_sites(directory)
    days = [today() - timedelta(days=i) for i in range(REPORTING_DAYS, 0, -1)]
    reporting = set()
    for site in sites[sites.status == "ACTIVE"].itertuples():
        for kind in REPORTED:
            text = download(site.name, kind, days[0], days[-1], directory)
            rows = read_rows(text, kind)
            if any(not np.isnan(v).all() for v in rows["values"]):
                reporting.add(site.Index)
                break
    return reporting, days


def read_positions(
    stations: pd.Index, first: date, last: date, directory: pathlib.Path
) -> pd.DataFrame:
    """
    Reads the median GPS positions (`latitude`, `longitude`) of the moorings
    with fixes on the days from `first` to `last`, indexed by identifier.
    """
    sites = read_sites(directory)
    positions = {}
    for station in stations:
        fixes = read_fixes(download(sites.name[station], "pos", first, last, directory))
        if not fixes.empty:
            positions[station] = median_position(fixes)
    return pd.DataFrame.from_dict(
        positions, orient="index", columns=["latitude", "longitude"]
    )


def test(
    table: pd.DataFrame, run: SystemRun, directory: pathlib.Path
) -> tuple[list[dict], list[date]]:
    """
    Tests the positions and membership of the array's table. Returns the
    metrics and the days of their data.
    """
    indexed = table.set_index("id")
    reference = read_positions(indexed.index, run.days[0], run.days[-1], directory)
    errors = pd.Series(horizontal_errors(indexed, reference), index=reference.index)
    print(
        f"  {len(errors)} of {len(table)} moorings with fixes on the days; median "
        f"error {errors.median():.0f} m"
    )
    print(f"  without fixes: {sorted(set(indexed.index) - set(reference.index))}")
    for station, error in errors[errors > 5000].sort_values().items():
        print(f"    {station} {indexed.name[station]}: {error / 1e3:.1f} km")
    reporting, days = get_reporting(directory)
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {sorted(reporting - set(table.id))}")
    print(f"  not reporting: {sorted(set(table.id) - reporting)}")
    metrics = [
        p95_metric("horizontal_error_p95", errors.to_numpy()),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
        value_metric("reference_matched", 100 * len(errors) / len(table)),
    ]
    return metrics, sorted(set(run.days) | set(days))


def fit(run: SystemRun, directory: pathlib.Path) -> None:
    """Builds the table of the array's moorings."""
    table, period = build_table(run, directory)
    path = TABLES / run.entry.stations.file
    table.to_csv(path, index=False, lineterminator="\n")
    print(
        f"wrote {len(table)} moorings to {path} (with the GPS fixes of {period}); "
        f"set the table's as_of and the period of its provenance to {today()}, "
        f"and the last day of its fixes to {run.days[-1]}, in {run.entry.id}.yml"
    )


def main():
    """Builds or tests the table of the array's moorings."""
    run = parse_system_run(
        __doc__,
        system_classes=[SystemClass.SURFACE_NETWORK],
        default_days=default_days,
    )
    if run.entry.id != "tao":
        raise SystemExit("this script validates tao")
    directory = run.directory / f"{today()}"
    if run.fit:
        fit(run, directory)
        return
    metrics, days = test(run.entry.stations.load(), run, directory)
    period = format_period(days)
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
