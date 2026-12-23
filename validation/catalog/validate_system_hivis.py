"""
Validates the catalog's USGS HIVIS cameras (system `hivis`) against the
streamgages that carry them and the cameras reporting images, as of the day of
the run (UTC).

* Siting: the table's camera positions compared with those of the streamgages
  of the catalog (`usgs_streamgages`) at the USGS sites that the National
  Imagery Management System (NIMS) links the cameras to. The percent of the
  table's cameras so compared is `reference_matched`. The table's ground
  elevations (of the 3DEP DEM at each camera) are compared with the water
  surface that each camera's streamgage reports (its gage datum plus its latest
  gage height; see `validate_system_streamgages.py`).
* Membership: the cameras that NIMS lists as enabled and not hidden whose
  newest image is at most `REPORTING_DAYS` days before the day of the run,
  compared with the table's cameras. As the table is built from the same
  listing, recall measures the cameras added to the network since the table's
  snapshot, and precision the table's cameras that no longer report, so a test
  is held out from the snapshot by `MIN_HOLDOUT_GAP_DAYS`.

With `--fit`, it builds the table instead (`resources/systems/tables/hivis.csv`)
from NIMS's API: each reporting camera, by its NIMS identifier, at its position,
with the ground elevation (meters above the EGM2008 geoid) of the USGS 3D Elevation
Program's 1/3 arc-second DEM there (or of the Copernicus DEM GLO-30, where 3DEP
has no data), converted as for the streamgages. Downloads are cached in a folder of the day.

Usage:
    python validate_system_hivis.py hivis DIRECTORY --fit
    python validate_system_hivis.py hivis DIRECTORY [--write]

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import pathlib
from datetime import date, datetime, timedelta, timezone

import numpy as np
import pandas as pd

from tatc.catalog import SystemClass, SystemEntry, get_system
from validate_system_streamgages import read_water_surfaces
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
    horizontal_errors,
    membership,
    read_ground_elevations,
)

TABLES = REPOSITORY / "src" / "tatc" / "resources" / "systems" / "tables"
CAMERAS = "https://api.waterdata.usgs.gov/nims/cameras"
# the days since a camera's newest image within which it is reporting
REPORTING_DAYS = 7
REFERENCE = (
    "the streamgages of the catalog that carry the cameras (positions), the water "
    "surface each streamgage reports (its gage datum plus its latest gage "
    "height), and the cameras NIMS lists with recent images"
)


def today() -> date:
    """The day of the run (UTC)."""
    return datetime.now(timezone.utc).date()


def default_days(entry: SystemEntry, fitting: bool) -> list[date]:
    """
    Gets the days of the data of a run: today for the fit, and for the test also
    the `REPORTING_DAYS` days before it, as the cameras reporting are those of
    now. The test's record and its holdout gap are of all of these days.
    """
    del entry
    count = 0 if fitting else REPORTING_DAYS
    return [today() - timedelta(days=i) for i in range(count, -1, -1)]


def read_cameras(directory: pathlib.Path) -> pd.DataFrame:
    """Reads the enabled cameras of NIMS, indexed by identifier."""
    data = cached_download(CAMERAS, directory / "cameras.json", enabled="true")
    cameras = pd.DataFrame(json.loads(data)).set_index("camId")
    cameras["newest"] = pd.to_datetime(cameras.newestImageDT, utc=True)
    return cameras


def get_reporting(directory: pathlib.Path) -> pd.DataFrame:
    """
    Gets the cameras that are not hidden whose newest image is within
    `REPORTING_DAYS` of the day of the run.
    """
    cameras = read_cameras(directory)
    since = pd.Timestamp(today() - timedelta(days=REPORTING_DAYS), tz="UTC")
    hidden = cameras.hideCam.eq(True)
    return cameras[~hidden & (cameras.newest >= since)]


def build_table(directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of the network's cameras (see `--fit`)."""
    cameras = get_reporting(directory)
    print(f"  {len(cameras)} cameras reporting")
    table = pd.DataFrame(
        {
            "id": cameras.index,
            "name": cameras.camName.str.strip().to_numpy(),
            "latitude": cameras.lat.astype(float).round(6).to_numpy(),
            "longitude": cameras.lng.astype(float).round(6).to_numpy(),
        }
    ).sort_values("id")
    table["ground"] = read_ground_elevations(table, directory).round(2)
    missing = table.ground.isna()
    print(f"  {missing.sum()} cameras without DEM data, left out")
    return table[~missing]


def get_streamgages(directory: pathlib.Path) -> pd.Series:
    """
    Gets the streamgage of the catalog (`usgs_streamgages`) that carries each
    camera, of the USGS site that NIMS links it to, indexed by camera.
    """
    sites = "USGS-" + read_cameras(directory).nwisId.dropna()
    gauges = get_system("usgs_streamgages").stations.load()
    return sites[sites.isin(gauges.id)]


def test(table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of the network's table."""
    indexed = table.set_index("id")
    streamgages = get_streamgages(directory)
    matched = indexed.index.isin(streamgages.index)
    gauges = get_system("usgs_streamgages").stations.load().set_index("id")
    positions = gauges.loc[streamgages, ["latitude", "longitude"]]
    positions.index = streamgages.index
    horizontal = horizontal_errors(indexed[matched], positions)
    print(f"  {matched.sum()} of {len(table)} cameras at catalog streamgages")
    surfaces = read_water_surfaces(directory / "streamgages", grids=directory)
    common = streamgages.index.intersection(indexed.index)
    common = common[streamgages[common].isin(surfaces.index)]
    vertical = (
        indexed.ground[common] - surfaces[streamgages[common]].to_numpy()
    ).to_numpy()
    print(
        f"  {len(common)} cameras with water surfaces; median ground above them "
        f"{np.median(vertical):.2f} m"
    )
    reporting = set(get_reporting(directory).index)
    recall, precision = membership(set(table.id), reporting)
    print(f"  missing from the table: {sorted(reporting - set(table.id))}")
    print(f"  not reporting: {sorted(set(table.id) - reporting)}")
    return [
        p95_metric("horizontal_error_p95", horizontal),
        p95_metric("ground_elevation_error_p95", vertical),
        value_metric("membership_recall", recall),
        value_metric("membership_precision", precision),
        # the percent of the table's cameras whose positions are compared, which
        # no gate tests beyond its threshold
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
    """Builds or validates the table of the network's cameras."""
    run = parse_system_run(
        __doc__,
        system_classes=[SystemClass.SURFACE_NETWORK],
        default_days=default_days,
    )
    if run.entry.id != "hivis":
        raise SystemExit("this script validates hivis")
    if run.days != default_days(run.entry, run.fit):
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
