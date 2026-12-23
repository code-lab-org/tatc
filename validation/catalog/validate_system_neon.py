"""
Validates the catalog's NEON networks (systems `neon_terrestrial` and
`neon_aquatic`) against independent station metadata and the stations reporting
data, as of the day of the run (UTC).

* Siting: the ground elevations of the table's stations compared with the USGS
  3D Elevation Program (3DEP), through its Elevation Point Query Service
  (bare-earth elevations of an independent survey, above NAVD 88 or the local
  vertical datum; over water, the surface of hydro-flattened water bodies), both
  converted to the EGM2008 geoid by the same heights. The
  positions of `neon_terrestrial`'s towers are compared with those of the
  AmeriFlux network's NEON sites (a separate product, compiled from NEON's
  metadata, so that it tests the table's transcription and drift more than its
  accuracy); AmeriFlux's elevations are not compared, as some are of the site
  rather than the tower, kilometers off. The percent of the table's towers found
  in AmeriFlux is `reference_matched`. No independent source gives the positions
  of `neon_aquatic`'s sensors, so its positions are not tested.
* Membership: the sites whose data of the network's product (the triple
  aspirated air temperature DP1.00003.001 at the top of each tower, or the water
  quality DP1.20288.001 of each aquatic site's sondes) include the latest month
  that NEON's sites have published, compared with the table's stations. As the
  table is built from the same sites, recall measures the stations added to the
  network since the table's snapshot, and precision the table's stations that no
  longer report, so a test is held out from the snapshot by
  `MIN_HOLDOUT_GAP_DAYS`.

With `--fit`, it builds the table instead (`resources/systems/tables/<id>.csv`)
from NEON's Data Portal API, at surveyed positions and elevations, converted to
meters above the EGM2008 geoid from NAVD 88, or a territory's vertical datum, to
which NEON refers its heights with the GEOID12A and GEOID12B models (NEON
Coordinate Systems Specification, NEON.DOC.005011). Those in Hawaii are as given,
as these models' surface there is within about 0.25 m of EGM2008:

* `neon_terrestrial`: each site with a tower, at the tower's position and ground
  elevation, with the height above the ground of its top measurement level
  (`height`), where its eddy covariance and top-of-tower meteorological sensors
  are.
* `neon_aquatic`: each site with a water body (a wadeable stream, a lake, or a
  river), at its primary water-quality sensors: the buoy of a lake or river, or
  the downstream sensor station (S2) of a stream, the latest activated where it
  has moved.

Downloads are cached in a folder of the day.

Usage:
    python validate_system_neon.py neon_terrestrial DIRECTORY --fit
    python validate_system_neon.py neon_terrestrial DIRECTORY [--write]
    python validate_system_neon.py neon_aquatic DIRECTORY --fit
    python validate_system_neon.py neon_aquatic DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import pathlib
import re
import time
from datetime import date, datetime, timezone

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
    cached_download,
    convert_ground,
    get_dep_zeros,
    horizontal_errors,
    membership,
)

TABLES = REPOSITORY / "src" / "tatc" / "resources" / "systems" / "tables"
NEON_API = "https://data.neonscience.org/api/v0/"
AMERIFLUX = "https://amfcdn.lbl.gov/api/v1/site_display/AmeriFlux"
EPQS = "https://epqs.nationalmap.gov/v1/json"
# the elevations of EPQS below which a point has no data
EPQS_MISSING = -1e5
# the requests of EPQS for a point before giving up
EPQS_ATTEMPTS = 5
# the data product whose latest month gives the stations reporting
MEMBERSHIP_PRODUCTS = {
    # triple aspirated air temperature, measured at the top of each tower
    "neon_terrestrial": "DP1.00003.001",
    # water quality, measured by each aquatic site's sondes
    "neon_aquatic": "DP1.20288.001",
}
REFERENCES = {
    "neon_terrestrial": (
        "AmeriFlux's NEON sites (tower positions), the USGS 3DEP Elevation Point "
        "Query Service (ground elevations), and the towers whose data NEON "
        "publishes for its latest month"
    ),
    "neon_aquatic": (
        "The USGS 3DEP Elevation Point Query Service (ground elevations) and the "
        "aquatic sites whose water quality NEON publishes for its latest month"
    ),
}
# the sensors of each type of water body
WATER_BODIES = {"STREAM": "S2LOC", "LAKE": "BUOY", "RIVER": "BUOY"}


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """Gets the day of a run: today, as the stations reporting are those of now."""
    del entry, fitting
    return [today()]


def read_sites(directory: pathlib.Path) -> list[dict]:
    """Reads NEON's sites, with the data products and months of each."""
    return json.loads(cached_download(NEON_API + "sites", directory / "sites.json"))[
        "data"
    ]


def read_location(name: str, directory: pathlib.Path) -> dict:
    """Reads a named location of NEON's (such as a site, tower, or level)."""
    data = cached_download(
        NEON_API + f"locations/{name}", directory / "locations" / f"{name}.json"
    )
    location = json.loads(data)["data"]
    location["properties"] = {
        p["locationPropertyName"].removeprefix("Value for "): p["locationPropertyValue"]
        for p in location.get("locationProperties", [])
    }
    return location


def get_period(location: dict) -> dict:
    """Gets the latest active period of a location (empty if it gives none)."""
    periods = location.get("activePeriods") or [{}]
    return periods[-1]


def is_active(location: dict) -> bool:
    """Checks that a location has not been deactivated."""
    return get_period(location).get("deactivatedDate") is None


def read_tower(site: dict, directory: pathlib.Path) -> dict | None:
    """
    Reads the tower of a site, if it has an active one: its position, ground
    elevation, and the height of its top measurement level.
    """
    children = read_location(site["siteCode"], directory)["locationChildren"]
    towers = [
        tower
        for tower in (
            read_location(name, directory)
            for name in children
            if name.startswith("TOWER")
        )
        if is_active(tower)
    ]
    if not towers:
        return None
    if len(towers) > 1:
        raise ValueError(f"{site['siteCode']} has {len(towers)} active towers")
    (tower,) = towers
    levels = [
        float(level["properties"]["DistZaxsLvlMeasTow"])
        for level in (
            read_location(name, directory)
            for name in tower["locationChildren"]
            if name.startswith("LEVEL")
        )
        if is_active(level) and "DistZaxsLvlMeasTow" in level["properties"]
    ]
    return {
        "id": site["siteCode"],
        "name": site["siteName"],
        "latitude": tower["locationDecimalLatitude"],
        "longitude": tower["locationDecimalLongitude"],
        "ground": round(tower["locationElevation"], 2),
        "height": round(max(levels), 2),
    }


def read_sensors(site: dict, directory: pathlib.Path) -> dict | None:
    """
    Reads the primary water-quality sensors of a site, if it has a water body:
    the active buoy of a lake or river, or the active downstream sensor station
    of a stream (the latest activated, where it has moved).
    """
    children = read_location(site["siteCode"], directory)["locationChildren"]
    bodies = [
        read_location(name, directory)
        for name in children
        if name.startswith(tuple(WATER_BODIES))
    ]
    if not bodies:
        return None
    if len(bodies) > 1:
        raise ValueError(f"{site['siteCode']} has {len(bodies)} water bodies")
    (body,) = bodies
    prefix = WATER_BODIES[body["locationType"]]
    sensors = [
        sensor
        for sensor in (
            read_location(name, directory)
            for name in body["locationChildren"]
            if name.startswith(prefix)
        )
        if is_active(sensor) and sensor.get("locationDecimalLatitude") is not None
    ]
    if not sensors:
        raise ValueError(f"{site['siteCode']} has no active {prefix} with a position")
    sensor = max(sensors, key=lambda s: get_period(s).get("activatedDate") or "")
    return {
        "id": site["siteCode"],
        "name": site["siteName"],
        "latitude": sensor["locationDecimalLatitude"],
        "longitude": sensor["locationDecimalLongitude"],
        "ground": round(sensor["locationElevation"], 2),
    }


STATIONS = {"neon_terrestrial": read_tower, "neon_aquatic": read_sensors}


def build_table(system: str, directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of a network's stations (see `--fit`)."""
    rows = []
    for site in read_sites(directory):
        station = STATIONS[system](site, directory)
        if station is not None:
            rows.append(station)
    table = pd.DataFrame(rows).sort_values("id")
    return table.assign(ground=convert_ground(table, directory, 2))


def read_ameriflux(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads the positions of AmeriFlux's NEON sites (named US-x.., with the NEON
    site code in parentheses), indexed by the NEON site code.
    """
    sites = json.loads(cached_download(AMERIFLUX, directory / "ameriflux.json"))
    rows = []
    for site in sites:
        match = re.search(r"\(([A-Z]{4})\)", site["SITE_NAME"])
        if site["SITE_ID"].startswith("US-x") and match:
            location = site["GRP_LOCATION"]
            rows.append(
                {
                    "id": match.group(1),
                    "latitude": float(location["LOCATION_LAT"]),
                    "longitude": float(location["LOCATION_LONG"]),
                }
            )
    return pd.DataFrame(rows).drop_duplicates("id").set_index("id")


def read_3dep(station: pd.Series, directory: pathlib.Path) -> float:
    """
    Gets the 3DEP ground elevation (meters) at a station's position, `NaN`
    where 3DEP has no data. The service reports some errors as text with a
    successful status, so only a response with a value is kept in the cache,
    and others are requested again.
    """
    path = directory / "epqs" / f"{station.id}.json"
    for attempt in range(EPQS_ATTEMPTS):
        data = cached_download(
            EPQS,
            path,
            x=station.longitude,
            y=station.latitude,
            units="Meters",
            wkid=4326,
            includeDate="false",
        )
        try:
            value = json.loads(data)["value"]
            break
        except (ValueError, KeyError, TypeError):
            path.unlink()
            if attempt < EPQS_ATTEMPTS - 1:
                time.sleep(2**attempt)
    else:
        raise RuntimeError(f"no 3DEP elevation of {station.id}: {data[:200]!r}")
    elevation = np.nan if value is None else float(value)
    return np.nan if elevation < EPQS_MISSING else elevation


def get_reporting(system: str, directory: pathlib.Path) -> set[str]:
    """
    Gets the sites whose data of the network's product include the latest month
    of any site's.
    """
    product = MEMBERSHIP_PRODUCTS[system]
    months = {
        site["siteCode"]: p["availableMonths"]
        for site in read_sites(directory)
        for p in site["dataProducts"]
        if p["dataProductCode"] == product
    }
    latest = max(max(m) for m in months.values() if m)
    print(f"  latest month of {product}: {latest}")
    return {site for site, m in months.items() if latest in m}


def test(system: str, table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of a network's table."""
    positions, matched = [], []
    if system == "neon_terrestrial":
        indexed = table.set_index("id")
        ameriflux = read_ameriflux(directory)
        found = indexed.index.isin(ameriflux.index)
        print(f"  {found.sum()} of {len(table)} towers in AmeriFlux")
        positions = [
            p95_metric(
                "horizontal_error_p95", horizontal_errors(indexed[found], ameriflux)
            )
        ]
        # the percent of the table's towers whose positions are compared, which
        # no gate tests beyond its threshold
        matched = [value_metric("reference_matched", 100 * found.mean())]
    dem = np.array([read_3dep(row, directory) for _, row in table.iterrows()])
    dem += get_dep_zeros(
        table.longitude.to_numpy(), table.latitude.to_numpy(), directory
    )
    errors = table.ground.to_numpy() - dem
    for row, error in zip(table.itertuples(), errors):
        if not abs(error) <= 5:
            print(f"  {row.id}: ground {row.ground} m, 3DEP {row.ground - error:.2f} m")
    reporting = get_reporting(system, directory)
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {sorted(reporting - set(table.id))}")
    print(f"  not reporting: {sorted(set(table.id) - reporting)}")
    return [
        *positions,
        p95_metric("ground_elevation_error_p95", errors[np.isfinite(dem)]),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
        *matched,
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
    if run.entry.id not in STATIONS:
        raise SystemExit(f"this script validates {' and '.join(STATIONS)}")
    if run.days != [today()]:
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
            reference=REFERENCES[run.entry.id],
            period=run.period,
            platforms=[run.entry.id],
            metrics=metrics,
        )
    if run.write:
        write_system_record(run.entry, results)


if __name__ == "__main__":
    main()
