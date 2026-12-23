"""
Validates the catalog's networks of the USDA Natural Resources Conservation
Service (NRCS) (systems `snotel` and `scan`) against an independent DEM and the
stations reporting data, as of the day of the run (UTC).

* Siting: the table's ground elevations compared with those of the USGS 3D
  Elevation Program's (3DEP) 1/3 arc-second DEM at its positions (or of the
  Copernicus DEM GLO-30, where 3DEP has no data), an independent survey. Both
  are converted from NAVD 88 to the EGM2008 geoid by the same heights. No
  independent source gives the stations' positions more precisely than about
  1 km (NCEI's GHCN-Daily inventory rounds them to 0.01 degrees, and HADS
  does not list the stations, which report by meteor burst or cellular modem
  rather than GOES), so the positions are not tested.
* Membership: the stations of the network with a daily value of any of its
  main measurements (snow water equivalent, snow depth, precipitation, or air
  temperature for SNOTEL, some of whose stations have no snow pillow; soil
  moisture at any of the standard depths for SCAN) in the `REPORTING_DAYS` days
  before the day of the run, compared with the table's stations. As the table
  is built from the NRCS's listing of the same day, recall measures the
  stations added to the network since the table's snapshot, and precision the
  table's stations that no longer report, so a test is held out from the
  snapshot by `MIN_HOLDOUT_GAP_DAYS`.

With `--fit`, it builds the table instead (`resources/systems/tables/<id>.csv`)
from the NRCS's Air and Water Database (AWDB) REST API: each active station of
the network, by its station triplet (such as `301:CA:SNTL`), at its position,
with its ground elevation (from the NRCS's feet), converted to meters above the
EGM2008 geoid. The NRCS does not state its vertical datum, which is taken to be
NAVD 88, or a territory's (see `validation_io.stations.get_dep_zeros`): the
elevations are those of 3DEP, which is above it, to a median of 0.3 m or less, in
the conterminous United States and (for SNOTEL) in Alaska, where the zero of NAVD
88 is a median of about 0.7 m and 1.2 m below the geoid, and NGVD 29 fits less
well. Downloads are cached in a folder of the day.

Usage:
    python validate_system_nrcs.py snotel DIRECTORY --fit
    python validate_system_nrcs.py snotel DIRECTORY [--write]
    python validate_system_nrcs.py scan DIRECTORY --fit
    python validate_system_nrcs.py scan DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import pathlib
from datetime import date, datetime, timedelta, timezone

import numpy as np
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
from validation_io.stations import (
    FEET,
    cached_download,
    convert_ground,
    membership,
    read_ground_elevations,
)

TABLES = REPOSITORY / "src" / "tatc" / "resources" / "systems" / "tables"
AWDB = "https://wcc.sc.egov.usda.gov/awdbRestApi/services/v1/"
# each system's network code and the elements (codes and heights or depths, in
# inches) of its main measurements, any of which shows that a station reports
NETWORKS = {
    # snow water equivalent (which about 3% of the stations do not measure),
    # snow depth, accumulated precipitation, and average air temperature
    "snotel": ("SNTL", ("WTEQ", "SNWD", "PREC", "TAVG")),
    # soil moisture (percent volume) at the standard depths
    "scan": ("SCAN", ("SMS:-2", "SMS:-4", "SMS:-8", "SMS:-20", "SMS:-40")),
}
# the days before the day of the run within which a station is reporting
REPORTING_DAYS = 7
REFERENCE = (
    "the ground elevations of the USGS 3DEP 1/3 arc-second DEM, and the stations "
    "reporting {} to the NRCS's Air and Water Database"
)
MEASUREMENTS = {
    "snotel": "snow water equivalent, snow depth, precipitation, or air temperature",
    "scan": "soil moisture at any standard depth",
}


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """
    Gets the days of the data of a run: today for the fit, and for the test also
    the `REPORTING_DAYS` days before it, as the stations reporting are those of
    now. The test's record and its holdout gap are of all of these days.
    """
    del entry
    count = 0 if fitting else REPORTING_DAYS
    return [today() - timedelta(days=i) for i in range(count, -1, -1)]


def read_stations(system: str, directory: pathlib.Path) -> pd.DataFrame:
    """Reads the NRCS's listing of a network's active stations."""
    network, _ = NETWORKS[system]
    stations = json.loads(
        cached_download(
            AWDB + "stations",
            directory / f"{system}-stations.json",
            stationTriplets=f"*:*:{network}",
            activeOnly="true",
            returnForecastPointMetadata="false",
            returnReservoirMetadata="false",
            returnStationElements="false",
        )
    )
    table = pd.DataFrame(stations)
    table = table[table.networkCode == network]
    missing = table[["latitude", "longitude", "elevation"]].isna().any(axis=1)
    print(f"  {missing.sum()} of {len(table)} stations without a position, left out")
    return table[~missing]


def build_table(system: str, directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of a network's stations (see `--fit`)."""
    stations = read_stations(system, directory)
    table = pd.DataFrame(
        {
            "id": stations.stationTriplet,
            "name": stations.name.str.strip().str.replace(r"\s+", " ", regex=True)
            + ", "
            + stations.stateCode,
            "latitude": stations.latitude,
            "longitude": stations.longitude,
            "ground": (stations.elevation * FEET).round(1),
        }
    ).sort_values("id")
    return table.assign(ground=convert_ground(table, directory, 1))


def get_reporting(system: str, directory: pathlib.Path) -> set[str]:
    """
    Gets the stations of a network with a daily value of any of its main
    measurements in the `REPORTING_DAYS` days before the day of the run.
    """
    network, elements = NETWORKS[system]
    reporting = set()
    # one element at a time: the API limits the station elements of a request
    for element in elements:
        data = json.loads(
            cached_download(
                AWDB + "data",
                directory / f"{system}-data-{element.replace(':', '')}.json",
                stationTriplets=f"*:*:{network}",
                elements=element,
                duration="DAILY",
                beginDate=f"{today() - timedelta(days=REPORTING_DAYS)}",
                endDate=f"{today()}",
            )
        )
        reporting |= {
            station["stationTriplet"]
            for station in data
            if any(
                value.get("value") is not None
                for series in station["data"]
                for value in series.get("values", [])
            )
        }
    return reporting


def test(system: str, table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of a network's table."""
    indexed = table.set_index("id")
    dem = read_ground_elevations(indexed, directory)
    errors = (indexed.ground - dem).dropna()
    print(
        f"  {len(errors)} of {len(table)} stations within the DEMs; median ground "
        f"above them {np.median(errors):+.2f} m"
    )
    for station, error in errors[errors.abs() > 25].sort_values().items():
        print(f"    {station} {indexed.name[station]}: {error:+.1f} m")
    reporting = get_reporting(system, directory)
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {sorted(reporting - set(table.id))}")
    print(f"  not reporting: {sorted(set(table.id) - reporting)}")
    return [
        p95_metric("ground_elevation_error_p95", errors.to_numpy()),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
    ]


def fit(run: SystemRun, directory: pathlib.Path) -> None:
    """Builds the table of a network's stations."""
    table = build_table(run.entry.id, directory)
    path = TABLES / run.entry.stations.file
    table.to_csv(path, index=False, lineterminator="\n")
    print(
        f"wrote {len(table)} stations to {path}; set the table's as_of and the "
        f"period of its provenance to {today()} in {run.entry.id}.yml"
    )


def main():
    run = parse_system_run(
        __doc__,
        system_classes=[SystemClass.SURFACE_NETWORK],
        default_days=default_days,
    )
    if run.entry.id not in NETWORKS:
        raise SystemExit(f"this script validates {', '.join(NETWORKS)}")
    if run.days != default_days(run.entry, run.fit):
        raise SystemExit("the stations reporting are those of today; give no days")
    directory = run.directory / f"{today()}"
    if run.fit:
        fit(run, directory)
        return
    metrics = test(run.entry.id, run.entry.stations.load(), directory)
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
            reference=REFERENCE.format(MEASUREMENTS[run.entry.id]),
            period=run.period,
            platforms=[run.entry.id],
            metrics=metrics,
        )
    if run.write:
        write_system_record(run.entry, results)


if __name__ == "__main__":
    main()
