"""
Validates the catalog's USGS streamgage network (system `usgs_streamgages`)
against independent station metadata and the streamgages reporting data, as of
the day of the run (UTC).

* Siting: the table's positions compared with those of the National Weather
  Service's crosswalk of USGS streamgages (HADS), by site number (a separate
  product, compiled from the USGS's metadata, so that it tests the table's
  transcription and drift more than its accuracy). The percent of the table's
  streamgages found in it is `reference_matched`. The table's ground
  elevations (of the 3DEP DEM at each streamgage) are compared with the water
  surface each streamgage reports: the elevation of its gage datum plus its
  latest gage height, where the gage datum is on a vertical datum of mean sea
  level (such as NAVD 88 or NGVD 29) and the streamgage has one current
  series of gage height. A gage height that is itself an elevation (see
  `ELEVATION_STAGE`) is the water surface, without the datum.
* Membership: the stream sites (streams, canals, ditches, and tidal streams)
  whose latest record of gage height or discharge is at most `REPORTING_DAYS`
  days before the day of the run, compared with the table's streamgages. A
  record without a value counts: the USGS keeps the series of a streamgage
  current while it is out of service for a season, ice, or repairs (with a
  qualifier such as `SEASONAL`, `ICE`, or `EQUIP`), and the streamgage is still
  part of the network. The number of these is printed. As the table is built
  from the same data, recall measures the streamgages added to the network
  since the table's snapshot, and precision the table's streamgages that no
  longer have current records, so a test is held out from the snapshot by
  `MIN_HOLDOUT_GAP_DAYS`.

With `--fit`, it builds the table instead
(`resources/systems/tables/usgs_streamgages.csv`) from the USGS Water Data
APIs: each stream site with a current record of gage height or discharge (with
or without a value, as above), by its monitoring location identifier (such as
`USGS-01646500`), at its position, with the ground elevation (meters above mean
sea level) of the USGS 3D Elevation Program's 1/3 arc-second DEM there (or of
the Copernicus DEM GLO-30, where 3DEP has no data). Downloads are cached in a
folder of the day.

Usage:
    python validate_system_streamgages.py usgs_streamgages DIRECTORY --fit
    python validate_system_streamgages.py usgs_streamgages DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import hashlib
import json
import math
import pathlib
from datetime import date, datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.catalog import SystemClass, SystemEntry
from tatc.preprocess import get_copernicus_dem_tile_urls, sample_dem_elevation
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
WATER_DATA = "https://api.waterdata.usgs.gov/ogcapi/v0/collections/"
HADS = "https://hads.ncep.noaa.gov/USGS/ALL_USGS-HADS_SITES.txt"
# the 1/3 arc-second tiles of 3DEP, named by their northwest corners
DEP_TILE = (
    "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/"
    "{0}/USGS_13_{0}.tif"
)
# discharge and gage height
PARAMETERS = {"00060": "discharge", "00065": "gage height"}
GAGE_HEIGHT = "00065"
# the site types of streams, canals, ditches, and tidal streams
SITE_TYPES = ("ST", "ST-CA", "ST-DCH", "ST-TS")
# the vertical datums of mean sea level, on which gage datums are compared
VERTICAL_DATUMS = ("NAVD88", "NGVD29", "PRVD02", "LMSL")
# the days since a streamgage's latest record within which it is reporting
REPORTING_DAYS = 7
# some streamgages (as at lakes and dams) report the elevation of the water as
# their gage height: those above this height (feet) and within half of it from
# the elevation of their gage datum. Lower ones are ambiguous, and are taken as
# heights above the datum.
ELEVATION_STAGE = 100
# the monitoring locations of each request of their metadata
CHUNK = 250
FEET = 0.3048
REFERENCE = (
    "the National Weather Service's HADS crosswalk of USGS streamgages "
    "(positions), the water surface each streamgage reports (its gage datum plus "
    "its latest gage height), and the stream sites with current records of gage "
    "height or discharge (with or without a value)"
)


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """
    Gets the days of the data of a run: today for the fit, and for the test also
    the `REPORTING_DAYS` days before it, as the streamgages reporting are those of
    now. The test's record and its holdout gap are of all of these days.
    """
    del entry
    count = 0 if fitting else REPORTING_DAYS
    return [today() - timedelta(days=i) for i in range(count, -1, -1)]


def read_latest(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads the latest value of every continuous series of discharge and gage
    height, following the pages of the API (`NaN` for a record without a number).
    """
    rows = []
    for parameter in PARAMETERS:
        url = WATER_DATA + "latest-continuous/items"
        params = {
            "f": "json",
            "parameter_code": parameter,
            "limit": 50000,
            "skipGeometry": "true",
            "properties": "monitoring_location_id,parameter_code,time,value",
        }
        page = 0
        while url:
            data = json.loads(
                cached_download(
                    url, directory / "latest" / f"{parameter}-{page}.json", **params
                )
            )
            rows += [feature["properties"] for feature in data["features"]]
            url = next(
                (link["href"] for link in data["links"] if link["rel"] == "next"),
                None,
            )
            params, page = {}, page + 1
    latest = pd.DataFrame(rows)
    latest["time"] = pd.to_datetime(latest.time, utc=True, format="ISO8601")
    latest["value"] = pd.to_numeric(latest.value, errors="coerce")
    return latest


def read_sites(ids: list[str], directory: pathlib.Path) -> pd.DataFrame:
    """Reads the metadata of monitoring locations, indexed by identifier."""
    rows = []
    for start in range(0, len(ids), CHUNK):
        chunk = sorted(ids[start : start + CHUNK])
        key = hashlib.sha1(",".join(chunk).encode()).hexdigest()[:16]
        data = json.loads(
            cached_download(
                WATER_DATA + "monitoring-locations/items",
                directory / "sites" / f"{key}.json",
                f="json",
                limit=2 * CHUNK,
                **{
                    "filter-lang": "cql2-text",
                    "filter": "id IN (" + ",".join(f"'{i}'" for i in chunk) + ")",
                },
            )
        )
        for feature in data["features"]:
            site = feature["properties"]
            geometry = feature["geometry"] or {"coordinates": (np.nan, np.nan)}
            site["longitude"], site["latitude"] = geometry["coordinates"]
            rows.append(site)
    return pd.DataFrame(rows).set_index("id")


def get_reporting(directory: pathlib.Path) -> pd.DataFrame:
    """
    Gets the stream sites whose latest record of gage height or discharge is
    within `REPORTING_DAYS` of the day of the run, with their metadata. Those
    whose records have no value (such as in their off season) are included.
    """
    latest = read_latest(directory)
    since = pd.Timestamp(today() - timedelta(days=REPORTING_DAYS), tz="UTC")
    latest = latest[latest.time >= since]
    ids = sorted(set(latest.monitoring_location_id))
    sites = read_sites(ids, directory)
    streams = sites[sites.site_type_code.isin(SITE_TYPES) & sites.latitude.notna()]
    print(f"  {len(streams)} of {len(ids)} reporting locations are stream sites")
    valued = set(latest[latest.value.notna()].monitoring_location_id)
    print(f"  {len(set(streams.index) - valued)} of them have no current value")
    return streams


def dep_tile(longitude: float, latitude: float) -> str:
    """Gets the name of the 3DEP 1/3 arc-second tile of a position."""
    north, west = math.floor(latitude) + 1, -math.floor(longitude)
    return f"{'n' if north >= 0 else 's'}{abs(north):02d}{'w' if west >= 0 else 'e'}{abs(west):03d}"


def read_dem(table: pd.DataFrame, directory: pathlib.Path) -> pd.Series:
    """
    Gets the ground elevations (meters above mean sea level) of the 3DEP DEM at
    the table's streamgages, or of the Copernicus DEM where 3DEP has no data
    (`NaN` where neither has), cached in a file of the run's folder.
    """
    path = directory / "dem.json"
    cache = json.loads(path.read_text()) if path.exists() else {}
    for count, row in enumerate(table.itertuples()):
        key = f"{row.longitude:.6f},{row.latitude:.6f}"
        if key in cache:
            continue
        sources = [
            DEP_TILE.format(dep_tile(row.longitude, row.latitude)),
            *get_copernicus_dem_tile_urls(row.longitude, row.latitude),
        ]
        try:
            cache[key] = sample_dem_elevation(sources, row.longitude, row.latitude)
        except ValueError:
            cache[key] = None
        if count % 100 == 0:
            print(f"  {count} of {len(table)} elevations", flush=True)
            path.write_text(json.dumps(cache))
    path.write_text(json.dumps(cache))
    values = [
        cache[f"{row.longitude:.6f},{row.latitude:.6f}"] for row in table.itertuples()
    ]
    return pd.Series(
        [np.nan if v is None else v for v in values], index=table.index, dtype=float
    )


def build_table(directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of the network's streamgages (see `--fit`)."""
    sites = get_reporting(directory)
    table = pd.DataFrame(
        {
            "id": sites.index,
            "name": sites.monitoring_location_name.str.strip().to_numpy(),
            "latitude": sites.latitude.round(6).to_numpy(),
            "longitude": sites.longitude.round(6).to_numpy(),
        }
    ).sort_values("id")
    table["ground"] = read_dem(table, directory).round(2)
    missing = table.ground.isna()
    print(f"  {missing.sum()} streamgages without DEM data, left out")
    return table[~missing]


def read_hads(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads the positions of the NWS's crosswalk of USGS streamgages, indexed by
    monitoring location identifier (of the USGS's site numbers). A site number
    listed more than once (under several NWS identifiers) is left out only if
    its positions differ.
    """
    text = cached_download(HADS, directory / "hads.txt").decode("latin-1")
    rows = []
    for line in text.splitlines()[4:]:
        fields = [field.strip() for field in line.split("|")]
        if len(fields) < 6 or not fields[1].isdigit():
            continue
        try:
            latitude, longitude = (_from_dms(field) for field in fields[4:6])
        except (ValueError, IndexError):
            continue
        rows.append((f"USGS-{fields[1]}", latitude, longitude))
    hads = pd.DataFrame(rows, columns=["id", "latitude", "longitude"])
    hads = hads.drop_duplicates()
    return hads.drop_duplicates("id", keep=False).set_index("id")


def _from_dms(text: str) -> float:
    """Converts degrees, minutes, and seconds (`"-134 42 37.8"`) to degrees."""
    degrees, minutes, seconds = text.split()
    sign = -1 if degrees.startswith("-") else 1
    return sign * (abs(float(degrees)) + float(minutes) / 60 + float(seconds) / 3600)


def read_water_surfaces(directory: pathlib.Path) -> pd.Series:
    """
    Gets the elevation (meters above mean sea level) of the water surface that
    each reporting streamgage gives: its gage datum plus its latest gage
    height, where the gage datum is on a vertical datum of mean sea level and
    the streamgage has one current series of gage height (with a value). A gage
    height that is itself an elevation (see `ELEVATION_STAGE`) is the surface.
    """
    latest = read_latest(directory)
    since = pd.Timestamp(today() - timedelta(days=REPORTING_DAYS), tz="UTC")
    heights = latest[(latest.parameter_code == GAGE_HEIGHT) & (latest.time >= since)]
    heights = heights.drop_duplicates("monitoring_location_id", keep=False)
    heights = heights.set_index("monitoring_location_id").value
    sites = get_reporting(directory)
    datums = sites.altitude[sites.vertical_datum.isin(VERTICAL_DATUMS)].dropna()
    common = datums.index.intersection(heights.index)
    datums, heights = datums[common].astype(float), heights[common]
    elevations = (heights > ELEVATION_STAGE) & ((heights - datums).abs() < heights / 2)
    print(f"  {elevations.sum()} gage heights are elevations")
    return (FEET * heights.where(elevations, datums + heights)).dropna()


def test(table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of the network's table."""
    indexed = table.set_index("id")
    hads = read_hads(directory)
    matched = indexed.index.isin(hads.index)
    horizontal = horizontal_errors(indexed[matched], hads)
    print(f"  {matched.sum()} of {len(table)} streamgages in HADS")
    surfaces = read_water_surfaces(directory)
    common = indexed.index.intersection(surfaces.index)
    vertical = (indexed.ground[common] - surfaces[common]).to_numpy()
    print(
        f"  {len(common)} streamgages with water surfaces; median ground above "
        f"them {np.median(vertical):.2f} m"
    )
    reporting = set(get_reporting(directory).index)
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {len(reporting - set(table.id))} streamgages")
    print(f"  not reporting: {len(set(table.id) - reporting)} streamgages")
    return [
        p95_metric("horizontal_error_p95", horizontal),
        p95_metric("ground_elevation_error_p95", vertical),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
        # the percent of the table's streamgages whose positions are compared,
        # which no gate tests beyond its threshold
        value_metric("reference_matched", 100 * matched.mean()),
    ]


def fit(run: SystemRun, directory: pathlib.Path) -> None:
    """Builds the table of the network's streamgages."""
    table = build_table(directory)
    path = TABLES / run.entry.stations.file
    table.to_csv(path, index=False, lineterminator="\n")
    print(
        f"wrote {len(table)} streamgages to {path}; set the table's as_of and the "
        f"period of its provenance to {today()} in {run.entry.id}.yml"
    )


def main():
    run = parse_system_run(
        __doc__,
        system_classes=[SystemClass.SURFACE_NETWORK],
        default_days=default_days,
    )
    if run.entry.id != "usgs_streamgages":
        raise SystemExit("this script validates usgs_streamgages")
    if run.days != default_days(run.entry, run.fit):
        raise SystemExit("the streamgages reporting are those of today; give no days")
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
