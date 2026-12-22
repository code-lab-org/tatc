"""
Validates the catalog's PhenoCam network (system `phenocam`) against independent
station metadata and the cameras reporting images, as of the day of the run
(UTC).

* Siting: the table's camera positions compared with those of the towers that
  carry them, where known: the NEON towers of the catalog (`neon_terrestrial`)
  for NEON's tower cameras (top and bottom, data products DP1.00033 and
  DP1.00042), and the AmeriFlux site of the first of a camera's flux sites, for
  other cameras at flux sites (whose cameras are usually on the flux tower, but
  may be elsewhere at the site). The percent of the table's cameras so compared
  is `reference_matched`. Ground elevations are compared with the USGS 3D
  Elevation Program's 1/3 arc-second DEM (bare-earth elevations above NAVD 88,
  or the local vertical datum), where it covers the cameras (the United States).
* Membership: the cameras that PhenoCam lists (active, with a compass
  orientation) whose latest image is at most `REPORTING_DAYS` days before the
  day of the run, compared with the table's cameras. As the table is built from
  the same listing, recall measures the cameras added to the network since the
  table's snapshot, and precision the table's cameras that no longer report, so
  a test is held out from the snapshot by `MIN_HOLDOUT_GAP_DAYS`.

With `--fit`, it builds the table instead
(`resources/systems/tables/phenocam.csv`) from PhenoCam's API: each active camera
with a compass orientation and an elevation, at its position and ground
elevation (meters, as PhenoCam gives them, taken to be above mean sea level),
with the azimuth of its orientation as its `heading`. It leaves out cameras whose
descriptions say that their positions are deliberately offset, and those whose
elevations differ from 3DEP by more than `MAX_GROUND_ERROR` (which are errors,
and count against the recall while they report). Downloads are cached in a folder
of the day.

Usage:
    python validate_system_phenocam.py phenocam DIRECTORY --fit
    python validate_system_phenocam.py phenocam DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import math
import pathlib
import re
from datetime import date, datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.catalog import SystemClass, SystemEntry, get_system
from tatc.preprocess import sample_dem_elevation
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
CAMERAS = "https://phenocam.nau.edu/api/cameras/"
AMERIFLUX = "https://amfcdn.lbl.gov/api/v1/site_display/AmeriFlux"
# the 1/3 arc-second tiles of 3DEP, named by their northwest corners
DEP_TILE = (
    "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/"
    "{0}/USGS_13_{0}.tif"
)
# the azimuths (degrees clockwise from north) of the points of the compass
COMPASS = "N NNE NE ENE E ESE SE SSE S SSW SW WSW W WNW NW NNW".split()
HEADINGS = {point: 22.5 * i for i, point in enumerate(COMPASS)}
# the days since a camera's latest image within which it is reporting
REPORTING_DAYS = 7
# the greatest difference (meters) of a camera's ground elevation from 3DEP
MAX_GROUND_ERROR = 500
# the description of a camera listed away from its actual position
OFFSET_POSITION = re.compile(r"actual location offset", re.IGNORECASE)
# NEON's tower cameras, named by site
NEON_TOWER_CAMERA = re.compile(r"NEON\.D\d\d\.([A-Z]{4})\.DP1\.000(33|42)")
REFERENCE = (
    "the NEON towers of the catalog and AmeriFlux's sites (positions of cameras on "
    "towers), the USGS 3DEP 1/3 arc-second DEM (ground elevations), and the "
    "cameras PhenoCam lists with recent images"
)


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """Gets the day of a run: today, as the cameras reporting are those of now."""
    del entry, fitting
    return [today()]


def read_cameras(directory: pathlib.Path) -> list[dict]:
    """Reads PhenoCam's cameras, following the pages of its API."""
    cameras, url, page = [], CAMERAS, 0
    while url:
        data = json.loads(
            cached_download(
                url,
                directory / "cameras" / f"page-{page}.json",
                **({"format": "json", "limit": 2000} if page == 0 else {}),
            )
        )
        cameras += data["results"]
        url, page = data.get("next"), page + 1
    return cameras


def is_listed(camera: dict) -> bool:
    """
    Checks that a camera is of the table: active, with a compass orientation
    and an elevation, and not described as listed away from its position.
    """
    orientation = camera["sitemetadata"].get("camera_orientation")
    description = camera["sitemetadata"].get("site_description") or ""
    return (
        bool(camera["active"])
        and orientation in HEADINGS
        and camera["Elev"] is not None
        and OFFSET_POSITION.search(description) is None
    )


def build_table(directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of the network's cameras (see `--fit`)."""
    cameras = read_cameras(directory)
    listed = [c for c in cameras if is_listed(c)]
    active = sum(bool(c["active"]) for c in cameras)
    print(
        f"  {len(listed)} of {active} active cameras with orientations, elevations, "
        "and positions"
    )
    rows = [
        {
            "id": camera["Sitename"],
            "name": (camera["sitemetadata"].get("site_description") or "").strip()
            or camera["Sitename"],
            "latitude": camera["Lat"],
            "longitude": camera["Lon"],
            "ground": float(camera["Elev"]),
            "heading": HEADINGS[camera["sitemetadata"]["camera_orientation"]],
        }
        for camera in listed
    ]
    table = pd.DataFrame(rows).sort_values("id")
    errors = table.set_index("id").ground - read_3dep(table, directory)
    wrong = errors[errors.abs() > MAX_GROUND_ERROR]
    for camera, error in wrong.items():
        print(f"  left out {camera}: its elevation is {error:+.0f} m from 3DEP")
    return table[~table.id.isin(wrong.index)]


def read_tower_positions(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads the positions of the towers that carry cameras, indexed by camera: the
    catalog's NEON towers, and the AmeriFlux sites of cameras at flux sites.
    """
    towers = get_system("neon_terrestrial").stations.load().set_index("id")
    sites = {
        site["SITE_ID"]: site["GRP_LOCATION"]
        for site in json.loads(cached_download(AMERIFLUX, directory / "ameriflux.json"))
    }
    rows = []
    for camera in read_cameras(directory):
        match = NEON_TOWER_CAMERA.fullmatch(camera["Sitename"])
        if match is not None:
            if match.group(1) in towers.index:
                tower = towers.loc[match.group(1)]
                rows.append((camera["Sitename"], tower.latitude, tower.longitude))
            continue
        names = re.split(r"[\s,;]+", camera["sitemetadata"].get("flux_sitenames") or "")
        known = [name for name in names if name in sites]
        if known:
            location = sites[known[0]]
            rows.append(
                (
                    camera["Sitename"],
                    float(location["LOCATION_LAT"]),
                    float(location["LOCATION_LONG"]),
                )
            )
    return pd.DataFrame(rows, columns=["id", "latitude", "longitude"]).set_index("id")


def dep_tile(longitude: float, latitude: float) -> str:
    """Gets the name of the 3DEP 1/3 arc-second tile of a position."""
    north, west = math.floor(latitude) + 1, -math.floor(longitude)
    return f"{'n' if north >= 0 else 's'}{abs(north):02d}{'w' if west >= 0 else 'e'}{abs(west):03d}"


def read_3dep(table: pd.DataFrame, directory: pathlib.Path) -> pd.Series:
    """
    Gets the 3DEP ground elevations (meters) at the table's cameras, `NaN` where
    3DEP has no data, cached in a file of the run's folder.
    """
    path = directory / "3dep.json"
    cache = json.loads(path.read_text()) if path.exists() else {}
    for row in table.itertuples():
        if row.id in cache:
            continue
        url = DEP_TILE.format(dep_tile(row.longitude, row.latitude))
        try:
            cache[row.id] = sample_dem_elevation(url, row.longitude, row.latitude)
        except ValueError:
            cache[row.id] = None
        path.write_text(json.dumps(cache))
    return pd.Series(
        [np.nan if cache[i] is None else cache[i] for i in table.id], index=table.id
    )


def get_reporting(directory: pathlib.Path) -> set[str]:
    """
    Gets the listed cameras whose latest image is within `REPORTING_DAYS` of
    the day of the run.
    """
    since = (today() - timedelta(days=REPORTING_DAYS)).isoformat()
    return {
        camera["Sitename"]
        for camera in read_cameras(directory)
        if is_listed(camera) and (camera["date_last"] or "") >= since
    }


def test(table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of the network's table."""
    indexed = table.set_index("id")
    towers = read_tower_positions(directory)
    matched = indexed.index.isin(towers.index)
    horizontal = horizontal_errors(indexed[matched], towers)
    print(f"  {matched.sum()} of {len(table)} cameras on known towers")
    for camera, error in zip(indexed.index[matched], horizontal):
        if error > 100:
            print(f"  {camera}: {error:.0f} m from its tower")
    dem = read_3dep(table, directory)
    errors = indexed.ground - dem
    print(f"  {errors.notna().sum()} of {len(table)} cameras within 3DEP")
    reporting = get_reporting(directory)
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {sorted(reporting - set(table.id))}")
    print(f"  not reporting: {len(set(table.id) - reporting)} cameras")
    return [
        p95_metric("horizontal_error_p95", horizontal),
        p95_metric("ground_elevation_error_p95", errors.dropna().to_numpy()),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
        value_metric("reference_matched", 100 * matched.mean()),
    ]


def fit(run: SystemRun, directory: pathlib.Path) -> None:
    """Builds the table of the network's cameras."""
    table = build_table(directory)
    path = TABLES / run.entry.stations.file
    table.to_csv(path, index=False, lineterminator="\n")
    print(
        f"wrote {len(table)} cameras to {path}; set the table's as_of and the "
        f"period of its provenance to {today()} in {run.entry.id}.yml"
    )


def main():
    run = parse_system_run(
        __doc__,
        system_classes=[SystemClass.SURFACE_NETWORK],
        default_days=default_days,
    )
    if run.entry.id != "phenocam":
        raise SystemExit("this script validates phenocam")
    if run.days != [today()]:
        raise SystemExit("the cameras reporting are those of today; give no days")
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
