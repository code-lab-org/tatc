"""
Validates the catalog's NOAA CO-OPS water level stations (system
`coops_water_levels`) against the water levels the stations report, as of the
day of the run (UTC).

* Siting: the table's water surface elevations (its `ground`) compared with the
  mean water level each station reports over the `REPORTING_DAYS` days before
  the day of the run, on a datum fixed to the land (NAVD 88 at a tidal station
  leveled to it, IGLD 85 on the Great Lakes, or the Columbia River Datum),
  which averages out most of the tide. A difference is the water's departure
  from the datum's mean in the week (sea level change since the National Tidal
  Datum Epoch of 1983 to 2001, surge, river flow, and the seasonal and yearly
  levels of the Great Lakes) or an error of the table. The other stations
  report only on their own mean sea level, which says nothing of its elevation,
  so they are not tested; their number is printed. Both sides use the same
  heights of the datums' zeros above the EGM2008 geoid, so an error of those
  heights is not seen here. As a check of them, the script prints the range of
  the table's elevations at the leveled tidal stations of each datum, which
  should be those of the ocean's surface about the geoid (within about 0.6 m,
  or 1.2 m in the western Pacific), or higher up rivers. The stations' positions are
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
identifier, at its position, with the elevation (meters above the EGM2008
geoid, to which the catalog refers its elevations) of its mean water surface as
its `ground`:

* at a tidal station leveled to NAVD 88 (or the vertical datum of a territory,
  such as PRVD02), its mean sea level above that datum, plus the height of the
  datum's zero above EGM2008. The zero is not on the geoid: it is about 1 m
  below it on the Pacific coast, 0.4 m on the Atlantic coast, and 0.2 m on the
  Gulf coast. Its height is that of NOAA's hybrid geoid model of the datum
  (GEOID18, or GEOID12B in Alaska and the Pacific), which is above the
  ellipsoid of NAD 83, transformed to ITRF2014 (WGS 84), less EGM2008's.
* at a tidal station of the Columbia River that is not leveled to NAVD 88 but
  has the Columbia River Datum, the same, with the height of that datum above
  NAVD 88 from NOAA's VDatum. The river stands about 2 m above NAVD 88 there.
* on the Great Lakes, the lake's Low Water Datum (IGLD 85), converted as NAVD
  88, whose zero IGLD 85 shares (its dynamic heights differ from NAVD 88's by
  a few centimeters).
* at any other tidal station, exactly 0: its own mean sea level, taken as the
  geoid. No other station has 0.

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
from dataclasses import dataclass
from datetime import date, datetime, timedelta, timezone

import numpy as np
import pandas as pd
from pyproj import Transformer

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
VDATUM = "https://vdatum.noaa.gov/vdatumweb/api/convert"
GRIDS = "https://cdn.proj.org/"
# the vertical datums to which tidal stations are leveled, by their names in the
# stations' datums, each with the grids of NOAA's hybrid geoid models that give
# the height of its zero above the ellipsoid of a realization of NAD 83 (EPSG),
# in order of preference
VERTICAL_DATUMS = {
    "NAVD88": (("us_noaa_g2018u0.tif", "us_noaa_g2012ba0.tif"), "EPSG:6319"),
    "PRVD02": (("us_noaa_g2018p0.tif",), "EPSG:6319"),
    "VIVD09": (("us_noaa_g2018p0.tif",), "EPSG:6319"),
    "GUVD04": (("us_noaa_g2012bg0.tif",), "EPSG:6324"),
    "ASVD02": (("us_noaa_g2012bs0.tif",), "EPSG:6321"),
}
# the EGM2008 geoid's heights above the WGS 84 ellipsoid
GEOID_GRID = "us_nga_egm08_25.tif"
# ITRF2014, and the epoch of the realizations of NAD 83
ITRF, EPOCH = "EPSG:7912", 2010.0
# the Low Water Datum of a Great Lakes station, on IGLD 85
LAKE_DATUM = "GL_LWD"
# the Columbia River Datum of a station
RIVER_DATUM = "CRD_OFFSET"
# the datums of the reported water levels that are fixed to the land
FIXED_DATUMS = ("NAVD", "IGLD", "CRD")
# the days before the day of the run within which a station is reporting
REPORTING_DAYS = 7
# the concurrent requests of the stations' data
WORKERS = 8
REFERENCE = (
    "the mean water level each station reports over a week, where it is on a "
    "datum fixed to the land (NAVD 88, IGLD 85, or the Columbia River Datum), "
    "and the stations reporting water levels to CO-OPS"
)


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


@dataclass
class Reference:
    """
    The mean water surface of a station: the datum of its reported water levels
    (`NAVD`, `IGLD`, `CRD`, or `MSL`), the vertical datum it is leveled to (one
    of `VERTICAL_DATUMS`, or `None`), the surface above the reported datum, or
    above the vertical datum for `MSL` (meters), and the height of that datum's
    zero above the EGM2008 geoid (meters).
    """

    datum: str
    vertical: str | None
    surface: float
    zero: float = 0.0

    @property
    def ground(self) -> float:
        """The elevation of the surface above the EGM2008 geoid (meters)."""
        return self.surface + self.zero


def get_reference(datums: dict[str, float]) -> Reference | None:
    """
    Gets a station's mean water surface on its datum, whose zero is yet to be
    placed (see `read_references`), or `None` if it has no datums.
    """
    if LAKE_DATUM in datums:
        return Reference("IGLD", "NAVD88", datums[LAKE_DATUM])
    if "MSL" not in datums:
        return None
    for name in VERTICAL_DATUMS:
        if name in datums:
            datum = "NAVD" if name == "NAVD88" else "MSL"
            return Reference(datum, name, datums["MSL"] - datums[name])
    if RIVER_DATUM in datums:
        return Reference("CRD", "NAVD88", datums["MSL"] - datums[RIVER_DATUM])
    return Reference("MSL", None, 0.0)


def sample_grid(
    name: str, longitude: np.ndarray, latitude: np.ndarray, directory: pathlib.Path
) -> np.ndarray:
    """
    Samples a grid of geoid heights (meters above its ellipsoid) as distributed
    by PROJ, `NaN` outside of it.
    """
    path = directory / "grids" / name
    cached_download(GRIDS + name, path)
    transformer = Transformer.from_pipeline(
        "+proj=pipeline +step +proj=unitconvert +xy_in=deg +xy_out=rad "
        f'+step +proj=vgridshift +grids="{path.resolve().as_posix()}" +multiplier=1 '
        "+step +proj=unitconvert +xy_in=rad +xy_out=deg"
    )
    height = transformer.transform(longitude, latitude, np.zeros(len(longitude)))[2]
    return np.where(np.isfinite(height), height, np.nan)


def get_datum_zeros(
    datum: str, longitude: np.ndarray, latitude: np.ndarray, directory: pathlib.Path
) -> np.ndarray:
    """
    Gets the heights of a vertical datum's zero above the EGM2008 geoid (meters)
    at positions.
    """
    grids, crs = VERTICAL_DATUMS[datum]
    height = np.full(len(longitude), np.nan)
    for grid in grids:
        if np.isnan(height).any():
            sampled = sample_grid(grid, longitude, latitude, directory)
            height = np.where(np.isnan(height), sampled, height)
    if np.isnan(height).any():
        raise ValueError(f"no geoid model of {datum} covers every station")
    # from the ellipsoid of NAD 83 to that of ITRF2014 (WGS 84)
    height = Transformer.from_crs(crs, ITRF, always_xy=True).transform(
        longitude, latitude, height, np.full(len(longitude), EPOCH)
    )[2]
    return height - sample_grid(GEOID_GRID, longitude, latitude, directory)


def read_river_datum(
    station: str, longitude: float, latitude: float, directory: pathlib.Path
) -> float:
    """
    Reads the height of the Columbia River Datum above NAVD 88 (meters) at a
    position from NOAA's VDatum (one request at a time, as it drops others).
    """
    path = directory / "river_datum" / f"{station}.json"
    frame = {"h_frame": "NAD83_NSRS2007", "v_unit": "m", "v_geoid": "geoid09"}
    data = json.loads(
        cached_download(
            VDATUM,
            path,
            s_x=longitude,
            s_y=latitude,
            s_z=0,
            region="westcoast",
            s_v_frame="CRD",
            t_v_frame="NAVD88",
            **{f"{end}_{key}": value for end in "st" for key, value in frame.items()},
        )
    )
    height = float(data.get("t_z", "nan"))
    if not abs(height) < 100:
        path.unlink()
        raise ValueError(f"VDatum has no river datum at {station}: {data}")
    return height


def read_references(
    stations: pd.DataFrame, directory: pathlib.Path
) -> dict[str, Reference | None]:
    """Gets the mean water surface of each station (`None` without datums)."""
    with ThreadPoolExecutor(WORKERS) as executor:
        datums = list(executor.map(lambda s: read_datums(s, directory), stations.index))
    references = {s: get_reference(d) for s, d in zip(stations.index, datums)}
    for vertical in VERTICAL_DATUMS:
        leveled = [s for s, r in references.items() if r and r.vertical == vertical]
        if not leveled:
            continue
        longitude, latitude = (
            stations.loc[leveled, name].to_numpy(dtype=float) for name in ("lng", "lat")
        )
        zeros = get_datum_zeros(vertical, longitude, latitude, directory)
        for station, zero in zip(leveled, zeros):
            references[station].zero = float(zero)
    for station, reference in references.items():
        if reference and reference.datum == "CRD":
            reference.zero += read_river_datum(
                station, *stations.loc[station, ["lng", "lat"]], directory
            )
    return references


def build_table(directory: pathlib.Path) -> pd.DataFrame:
    """Builds the table of the network's stations (see `--fit`)."""
    stations = read_stations(directory)
    references = read_references(stations, directory)
    missing = [s for s, r in references.items() if r is None]
    print(f"  {len(missing)} stations without datums, left out:")
    for station in missing:
        print(f"    {station} {stations.name[station]}, {stations.state[station]}")
    stations = stations.drop(missing)
    ground = {s: round(references[s].ground, 3) for s in stations.index}
    # an elevation of 0 marks a station leveled to no vertical datum
    for station, value in ground.items():
        if value == 0 and references[station].vertical is not None:
            raise ValueError(f"{station} is leveled, but its elevation rounds to 0")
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
                "ground": list(ground.values()),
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
) -> tuple[dict[str, Reference | None], dict[str, pd.Series]]:
    """
    Reads the water levels of every station of the day's list, on its datum
    (`STND` where it has none), with each station's mean water surface.
    """
    stations = read_stations(directory)
    references = read_references(stations, directory)
    datums = {s: (r.datum if r else "STND") for s, r in references.items()}
    with ThreadPoolExecutor(WORKERS) as executor:
        levels = executor.map(
            lambda s: read_water_levels(s, datums[s], directory), datums
        )
        return references, dict(zip(datums, levels))


def test(table: pd.DataFrame, directory: pathlib.Path) -> list[dict]:
    """Tests the siting and membership of the network's table."""
    references, levels = read_reports(directory)
    reporting = {s for s, level in levels.items() if len(level)}
    indexed = table.set_index("id")
    for vertical in VERTICAL_DATUMS:
        ground = indexed.ground[
            [
                s
                for s in indexed.index
                if (r := references.get(s)) and r.vertical == vertical
                if r.datum != "IGLD"
            ]
        ]
        if len(ground):
            print(
                f"  {len(ground)} tidal stations on {vertical}: elevations "
                f"{ground.min():+.2f} to {ground.max():+.2f} m, median "
                f"{ground.median():+.2f} m"
            )
    # a level on a station's own mean sea level says nothing of its elevation
    tested = [
        s
        for s in indexed.index
        if s in reporting and (r := references[s]) and r.datum in FIXED_DATUMS
    ]
    errors = pd.Series(
        {s: indexed.ground[s] - (levels[s].mean() + references[s].zero) for s in tested}
    )
    print(
        f"  {len(errors)} of {len(table)} stations with water levels on a datum "
        f"fixed to the land; median mean water level above the table's "
        f"{-errors.median():+.3f} m"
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
    if run.days != default_days(run.entry, run.fit):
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
