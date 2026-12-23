"""
Validates the catalog's NDBC weather buoys (system `ndbc_buoys`) against an
independent DEM and the buoys reporting data, as of the day of the run (UTC).

* Siting: the table's water surface elevations (its `ground`) compared with
  those of the Copernicus DEM GLO-30 at its positions (0 over the sea, and the
  surface of hydro-flattened lakes, above the EGM2008 geoid rather than the
  International Great Lakes Datum), where the DEM has tiles (near coasts and
  on the Great Lakes, not in the open ocean). No independent source gives the
  buoys' positions more precisely than about 1 km (the GTS reports of OSMC and
  the metadata of OceanOPS round them to 0.1 and 0.01 degrees), and a moored
  buoy moves about its anchor by up to a few kilometers, so the positions are
  not tested.
* Membership: the buoys of the day's list with an observation of standard
  meteorological data in the `REPORTING_DAYS` days before the day of the run
  (in NDBC's real-time files), compared with the table's buoys. As the
  table is built from a list of the same kind, recall measures the buoys added
  to the network since the table's snapshot, and precision the table's buoys
  that no longer report (or not at the time: adrift, awaiting service, or
  removed for a Great Lakes winter), so a test is held out from the snapshot by
  `MIN_HOLDOUT_GAP_DAYS`.

With `--fit`, it builds the table instead
(`resources/systems/tables/ndbc_buoys.csv`) from NDBC's lists: each active
station of its Meteorological/Ocean program that is a moored buoy (NDBC lists
its Great Lakes buoys as `other`), by its WMO identifier, at the position of
its current deployment in NDBC's station metadata, with the site elevation of
NDBC's active stations (meters above mean sea level: 0 at sea, the surface of
a Great Lake) as its `ground`, and its anemometer's height above the water
(meters) as its `height`. Downloads are cached in a folder of the day.

Usage:
    python validate_system_ndbc.py ndbc_buoys DIRECTORY --fit
    python validate_system_ndbc.py ndbc_buoys DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import pathlib
import re
import xml.etree.ElementTree as ET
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
from validation_io.stations import cached_download, membership, read_dem_elevations

TABLES = REPOSITORY / "src" / "tatc" / "resources" / "systems" / "tables"
NDBC = "https://www.ndbc.noaa.gov/"
ACTIVE = NDBC + "activestations.xml"
METADATA = NDBC + "metadata/stationmetadata.xml"
# the files of each station's standard meteorological data of the last 45 days,
# listed with the times they were last changed (UTC)
REAL_TIME = NDBC + "data/realtime2/"
PROGRAM = "NDBC Meteorological/Ocean"
# the types of the active stations that are moored buoys: NDBC lists its Great
# Lakes buoys as "other" (and its coastal stations as "fixed")
TYPES = ("buoy", "other")
# the days before the day of the run within which a buoy is reporting
REPORTING_DAYS = 7
REFERENCE = (
    "the water surface elevations of the Copernicus DEM GLO-30, and the buoys "
    "reporting standard meteorological data to NDBC"
)


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """
    Gets the days of the data of a run: today for the fit, and for the test also
    the `REPORTING_DAYS` days before it, as the buoys reporting are those of
    now. The test's record and its holdout gap are of all of these days.
    """
    del entry
    count = 0 if fitting else REPORTING_DAYS
    return [today() - timedelta(days=i) for i in range(count, -1, -1)]


def read_active(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads NDBC's active stations that are moored buoys of its program, indexed
    by identifier.
    """
    root = ET.fromstring(cached_download(ACTIVE, directory / "activestations.xml"))
    rows = [
        station.attrib
        for station in root.iter("station")
        if station.get("pgm") == PROGRAM and station.get("type") in TYPES
    ]
    return pd.DataFrame(rows).set_index("id")


def read_deployments(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads the current deployment (the history without an end) of each station
    in NDBC's station metadata, indexed by identifier.
    """
    root = ET.fromstring(cached_download(METADATA, directory / "stationmetadata.xml"))
    rows = []
    for station in root.iter("station"):
        current = [h.attrib for h in station.iter("history") if not h.get("stop")]
        if len(current) == 1:
            rows.append({"id": station.get("id"), **current[0]})
    return pd.DataFrame(rows).set_index("id")


def build_table(directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of the network's buoys (see `--fit`)."""
    active = read_active(directory)
    deployments = read_deployments(directory)
    missing = active.index.difference(deployments.index)
    print(
        f"  {len(missing)} buoys without a current deployment, left out: {list(missing)}"
    )
    active = active.drop(missing)
    current = deployments.loc[active.index]
    elevation = pd.to_numeric(active.elev, errors="coerce")
    elevation = elevation.fillna(pd.to_numeric(current.elev, errors="coerce"))
    table = pd.DataFrame(
        {
            "id": active.index,
            "name": active.name.str.strip().str.replace(r"\s+", " ", regex=True),
            "latitude": current.lat.astype(float),
            "longitude": current.lng.astype(float),
            "ground": elevation.fillna(0.0),
            "height": current.anemom_height.astype(float),
        }
    ).reset_index(drop=True)
    moved = active[
        (active.lat.astype(float) - current.lat.astype(float)).abs()
        + (active.lon.astype(float) - current.lng.astype(float)).abs()
        > 0.01
    ]
    for buoy in moved.itertuples():
        print(
            f"  {buoy.Index}: listed at {buoy.lat}, {buoy.lon} (adrift?), "
            "built at its deployment"
        )
    return table.sort_values("id")


def read_latest_observation(buoy: str, directory: pathlib.Path) -> datetime | None:
    """
    Reads the time (UTC) of the latest observation in a buoy's real-time file
    of standard meteorological data, which lists the latest first.
    """
    text = cached_download(
        f"{REAL_TIME}{buoy}.txt", directory / "realtime2" / f"{buoy}.txt"
    ).decode()
    for line in text.splitlines():
        if line.strip() and not line.startswith("#"):
            return datetime(*(int(field) for field in line.split()[:5]))
    return None


def get_reporting(directory: pathlib.Path) -> set[str]:
    """
    Gets the buoys of the day's list whose latest observation of standard
    meteorological data is in the `REPORTING_DAYS` days before the day of the
    run. NDBC keeps changing a buoy's real-time file for several days after its
    last observation, so the files that changed are only the candidates.
    """
    listing = cached_download(REAL_TIME, directory / "realtime2.html").decode()
    since = datetime.combine(
        today() - timedelta(days=REPORTING_DAYS), datetime.min.time()
    )
    changed = {
        station
        for station, time in re.findall(
            r'href="(\w+)\.txt">.*?</a></td><td align="right">([\d-]+ [\d:]+)',
            listing,
        )
        if datetime.strptime(time, "%Y-%m-%d %H:%M") >= since
    }
    latest = {
        buoy: read_latest_observation(buoy, directory)
        for buoy in sorted(changed & set(read_active(directory).index))
    }
    return {buoy for buoy, time in latest.items() if time and time >= since}


def test(table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of the network's table."""
    indexed = table.set_index("id")
    dem = read_dem_elevations(indexed, directory / "dem.json", dep=False)
    errors = (indexed.ground - dem).dropna()
    print(
        f"  {len(errors)} of {len(table)} buoys within the DEM's tiles; median "
        f"water surface above it {np.median(errors):+.2f} m"
    )
    for buoy, error in errors[errors.abs() > 1].sort_values().items():
        print(f"    {buoy} {indexed.name[buoy]}: {error:+.1f} m")
    reporting = get_reporting(directory)
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {sorted(reporting - set(table.id))}")
    print(f"  not reporting: {sorted(set(table.id) - reporting)}")
    return [
        p95_metric("ground_elevation_error_p95", errors.to_numpy()),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
    ]


def fit(run: SystemRun, directory: pathlib.Path) -> None:
    """Builds the table of the network's buoys."""
    table = build_table(directory)
    path = TABLES / run.entry.stations.file
    table.to_csv(path, index=False, lineterminator="\n")
    print(
        f"wrote {len(table)} buoys to {path}; set the table's as_of and the "
        f"period of its provenance to {today()} in {run.entry.id}.yml"
    )


def main():
    run = parse_system_run(
        __doc__,
        system_classes=[SystemClass.SURFACE_NETWORK],
        default_days=default_days,
    )
    if run.entry.id != "ndbc_buoys":
        raise SystemExit("this script validates ndbc_buoys")
    if run.days != default_days(run.entry, run.fit):
        raise SystemExit("the buoys reporting are those of today; give no days")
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
