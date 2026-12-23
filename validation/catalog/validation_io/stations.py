"""
The stations of the catalog's networks compared with independent sources: the
NEXRAD Level II archive on AWS (the radars' own metadata and the volumes they
scanned), NCEI's station tables, the ground elevations of public DEMs (and the
vertical datums they are above), and the stations that report data on days.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import io
import json
import logging
import math
import pathlib
import re
import struct
from datetime import date

import numpy as np
import pandas as pd
from pyproj import Geod, Transformer

from .archives import get_with_retries

LEVEL_2 = "https://unidata-nexrad-level2.s3.amazonaws.com/"
# NCEI's Historical Observing Metadata Repository (HOMR): its tables of the
# stations of a network (such as nexrad, asos, or awos)
HOMR_FILE = "https://www.ncei.noaa.gov/access/homr/file/{}-stations.txt"
# the 1/3 arc-second tiles of the USGS 3D Elevation Program (3DEP), named by
# their northwest corners
DEP_TILE = (
    "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/current/"
    "{0}/USGS_13_{0}.tif"
)
GRIDS = "https://cdn.proj.org/"
# the vertical datums of the United States and its territories (by their names in
# the datums of NOAA's tidal stations), each with the grids of NOAA's hybrid geoid
# models that give the height of its zero above the ellipsoid of a realization of
# NAD 83 (EPSG), in order of preference
VERTICAL_DATUMS = {
    "NAVD88": (("us_noaa_g2018u0.tif", "us_noaa_g2012ba0.tif"), "EPSG:6319"),
    "PRVD02": (("us_noaa_g2018p0.tif",), "EPSG:6319"),
    "VIVD09": (("us_noaa_g2018p0.tif",), "EPSG:6319"),
    "GUVD04": (("us_noaa_g2012bg0.tif",), "EPSG:6324"),
    "ASVD02": (("us_noaa_g2012bs0.tif",), "EPSG:6321"),
}
# the vertical datums of 3DEP, of which the first whose geoid models cover a
# position is its own (VIVD09 has the grid of PRVD02)
DEP_DATUMS = ("NAVD88", "PRVD02", "GUVD04", "ASVD02")
# the longitudes and latitudes of the islands of Hawaii, whose heights in 3DEP are
# above local mean sea level: no geoid model places it (GEOID12B's surface there is
# a gravimetric geoid, within about 0.25 m of EGM2008)
HAWAII = (-161, 18, -154, 23)
# the EGM2008 geoid's heights above the WGS 84 ellipsoid
GEOID_GRID = "us_nga_egm08_25.tif"
# ITRF2014, and the epoch of the realizations of NAD 83
ITRF, EPOCH = "EPSG:7912", 2010.0
GEOD = Geod(ellps="WGS84")
FEET = 0.3048


def cached_download(url: str, path: pathlib.Path, **params) -> bytes:
    """
    Downloads a file once, to a path (with the query `params`, if any), and
    reads it.
    """
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(get_with_retries(url, params=params or None).content)
    return path.read_bytes()


def dep_tile(longitude: float, latitude: float) -> str:
    """Gets the name of the 3DEP 1/3 arc-second tile of a position."""
    north, west = math.floor(latitude) + 1, -math.floor(longitude)
    return f"{'n' if north >= 0 else 's'}{abs(north):02d}{'w' if west >= 0 else 'e'}{abs(west):03d}"


def read_dem_elevations(
    table: pd.DataFrame,
    path: pathlib.Path,
    dep: bool = True,
    copernicus: bool = True,
) -> pd.Series:
    """
    Gets the ground elevations (meters) of the 3DEP 1/3 arc-second DEM at a
    table's positions (with `latitude` and `longitude`), or of the Copernicus DEM
    GLO-30 where 3DEP has no data (or only of one of them, without `dep` or
    `copernicus`), `NaN` where neither has, by the table's index. Elevations are
    above each DEM's own vertical datum, NAVD 88 or a local one for 3DEP and the
    EGM2008 geoid for Copernicus (see `read_ground_elevations`). Over water, both
    give the surface of their hydro-flattened water bodies (and the Copernicus DEM
    0 over the sea). Elevations are cached by position in a JSON file at `path`.
    """
    # pylint: disable=import-outside-toplevel
    from tatc.preprocess import get_copernicus_dem_tile_urls, sample_dem_elevation

    cache = json.loads(path.read_text()) if path.exists() else {}
    keys = [f"{row.longitude:.6f},{row.latitude:.6f}" for row in table.itertuples()]
    for count, (key, row) in enumerate(zip(keys, table.itertuples())):
        if key in cache:
            continue
        sources = []
        if dep:
            sources.append(DEP_TILE.format(dep_tile(row.longitude, row.latitude)))
        if copernicus:
            sources += get_copernicus_dem_tile_urls(row.longitude, row.latitude)
        try:
            cache[key] = sample_dem_elevation(sources, row.longitude, row.latitude)
        except ValueError:
            cache[key] = None
        if count % 100 == 0:
            print(f"  {count} of {len(table)} elevations", flush=True)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(cache))
    return pd.Series(
        [np.nan if cache[key] is None else cache[key] for key in keys],
        index=table.index,
        dtype=float,
    )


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
    at positions, `NaN` where no geoid model of the datum covers them.
    """
    grids, crs = VERTICAL_DATUMS[datum]
    height = np.full(len(longitude), np.nan)
    for grid in grids:
        if np.isnan(height).any():
            sampled = sample_grid(grid, longitude, latitude, directory)
            height = np.where(np.isnan(height), sampled, height)
    # from the ellipsoid of NAD 83 to that of ITRF2014 (WGS 84)
    height = Transformer.from_crs(crs, ITRF, always_xy=True).transform(
        longitude, latitude, height, np.full(len(longitude), EPOCH)
    )[2]
    height = np.where(np.isfinite(height), height, np.nan)
    return height - sample_grid(GEOID_GRID, longitude, latitude, directory)


def get_dep_zeros(
    longitude: np.ndarray, latitude: np.ndarray, directory: pathlib.Path
) -> np.ndarray:
    """
    Gets the heights of the zero of 3DEP's vertical datum above the EGM2008
    geoid (meters) at positions: of NAVD 88 in the conterminous United States and
    Alaska, or a territory's datum. It is 0 in Hawaii, where 3DEP's heights are
    above local mean sea level, which is taken as the geoid.
    """
    west, south, east, north = HAWAII
    zeros = np.where(
        (west <= longitude)
        & (longitude <= east)
        & (south <= latitude)
        & (latitude <= north),
        0.0,
        np.nan,
    )
    for datum in DEP_DATUMS:
        missing = np.isnan(zeros)
        if missing.any():
            zeros[missing] = get_datum_zeros(
                datum, longitude[missing], latitude[missing], directory
            )
    if np.isnan(zeros).any():
        raise ValueError("no vertical datum of 3DEP covers every position")
    return zeros


def convert_ground(
    table: pd.DataFrame, directory: pathlib.Path, decimals: int
) -> pd.Series:
    """
    Converts the elevations (`ground`, meters) of a table's stations from the
    vertical datum of their part of the United States (see `get_dep_zeros`, whose
    datums they share) to the EGM2008 geoid, rounded to a number of decimals.
    """
    zeros = get_dep_zeros(
        table.longitude.to_numpy(dtype=float),
        table.latitude.to_numpy(dtype=float),
        directory,
    )
    return (table.ground + zeros).round(decimals)


def read_ground_elevations(table: pd.DataFrame, directory: pathlib.Path) -> pd.Series:
    """
    Gets the ground elevations above the EGM2008 geoid (meters) at a table's
    positions, by its index: those of the 3DEP 1/3 arc-second DEM, converted from
    its vertical datum (see `get_dep_zeros`), or of the Copernicus DEM GLO-30,
    which are above the geoid already, where 3DEP has no data (`NaN` where
    neither has). The elevations of each DEM are cached in a file of their own.
    """
    ground = read_dem_elevations(table, directory / "3dep.json", copernicus=False)
    of_dep = ground.notna()
    positions = table[of_dep]
    ground[of_dep] += get_dep_zeros(
        positions.longitude.to_numpy(dtype=float),
        positions.latitude.to_numpy(dtype=float),
        directory,
    )
    if not of_dep.all():
        ground[~of_dep] = read_dem_elevations(
            table[~of_dep], directory / "copernicus.json", dep=False
        )
    print(
        f"  ground elevations: {of_dep.sum()} of 3DEP, "
        f"{(~of_dep & ground.notna()).sum()} of the Copernicus DEM"
    )
    return ground


def read_homr_table(kind: str, directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads HOMR's fixed-width table of a network's stations (such as `nexrad`,
    `asos`, or `awos`), cached in a directory, as text.
    """
    text = cached_download(HOMR_FILE.format(kind), directory / f"{kind}-stations.txt")
    lines = [line for line in text.decode("utf-8").splitlines() if line.strip()]
    spans = [(m.start(), m.end()) for m in re.finditer(r"-+", lines[1])]
    return pd.read_fwf(
        io.StringIO("\n".join(lines)), colspecs=spans, skiprows=[1], dtype=str
    )


def list_level_2_stations(day: date) -> list[str]:
    """Lists the stations with Level II volumes on a day (UTC)."""
    listing = get_with_retries(
        LEVEL_2,
        params={"list-type": "2", "prefix": f"{day:%Y/%m/%d}/", "delimiter": "/"},
    ).text
    return re.findall(rf"<Prefix>{day:%Y/%m/%d}/([A-Z0-9]+)/</Prefix>", listing)


def list_level_2_volumes(day: date, station: str) -> list[str]:
    """Lists the keys of a station's Level II volumes on a day (UTC)."""
    keys, token = [], None
    while True:
        params = {"list-type": "2", "prefix": f"{day:%Y/%m/%d}/{station}/"}
        if token:
            params["continuation-token"] = token
        listing = get_with_retries(LEVEL_2, params=params).text
        keys += re.findall(r"<Key>(.*?)</Key>", listing)
        match = re.search(
            r"<NextContinuationToken>(.*?)</NextContinuationToken>", listing
        )
        if match is None:
            return [key for key in keys if key.endswith("_V06")]
        token = match.group(1)


def fetch_level_2(key: str, directory: pathlib.Path, records: int | None = 3) -> bytes:
    """
    Fetches a Level II volume (cached in a directory): its first records (each a
    compressed block of radials, after a 24-byte header), or all of it.
    """
    path = directory / (key.replace("/", "_") + (f".{records}" if records else ""))
    if path.exists():
        return path.read_bytes()
    if records is None:
        data = get_with_retries(LEVEL_2 + key).content
    else:
        data, chunk = b"", 2**20
        while True:
            response = get_with_retries(
                LEVEL_2 + key,
                headers={"Range": f"bytes={len(data)}-{len(data) + chunk - 1}"},
            )
            data += response.content
            end, count = 24, 0
            while count < records and end + 4 <= len(data):
                size = abs(struct.unpack(">i", data[end : end + 4])[0])
                if end + 4 + size > len(data):
                    break
                end, count = end + 4 + size, count + 1
            if count == records or len(response.content) < chunk:
                data = data[:end]
                break
    directory.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    return data


def _wrap(angle: float) -> float:
    """Wraps an elevation angle (degrees) to [-180, 180)."""
    return angle - 360 if angle >= 180 else angle


def describe_level_2(data: bytes) -> dict:
    """
    Describes a Level II volume: the radar's position, ground (m above mean sea
    level), and feedhorn height (m), its volume coverage pattern (VCP) and the
    commanded elevation angles of its cuts, and, for a whole volume, the lowest
    and highest scanned elevation angles and the reflectivity range (m) of its
    lowest sweep.
    """
    # pylint: disable-next=import-outside-toplevel
    from metpy.io import Level2File

    logging.getLogger("metpy.io.nexrad").setLevel(logging.ERROR)
    volume = Level2File(io.BytesIO(data))
    if not volume.sweeps or not volume.sweeps[0] or volume.vcp_info is None:
        raise ValueError("the volume's records hold no radials")
    site = volume.sweeps[0][0][1]
    description = {
        "latitude": float(site.lat),
        "longitude": float(site.lon),
        "ground": float(site.site_amsl),
        "height": float(site.feedhorn_agl),
        "vcp": int(volume.vcp_info.num),
        "commanded": [round(_wrap(cut.el_angle), 2) for cut in volume.vcp_info.els],
    }
    scanned = [
        float(np.median([_wrap(radial[0].el_angle) for radial in sweep]))
        for sweep in volume.sweeps
        if sweep
    ]
    if scanned:
        description["lowest"] = min(scanned)
        description["highest"] = max(scanned)
        for sweep in volume.sweeps:
            moments = sweep[0][4]
            if b"REF" in moments:
                header = moments[b"REF"][0]
                description["range"] = float(
                    (header.first_gate + header.gate_width * header.num_gates) * 1e3
                )
                break
    return description


def read_ncei_nexrad(directory: pathlib.Path) -> pd.DataFrame:
    """
    Reads NCEI's table of NEXRAD stations (see `read_homr_table`): its WSR-88D
    radars (not the Terminal Doppler Weather Radars it also lists), indexed by
    ICAO identifier, with their positions (`LAT` and `LON`, degrees) and the
    antenna's elevation in meters above mean sea level (`antenna`).
    """
    table = read_homr_table("nexrad", directory)
    # the WSR-88D radars, without the FAA's Terminal Doppler Weather Radars
    table = table[table["STNTYPE"] == "NEXRAD"].copy()
    for column in ("LAT", "LON", "ELEV"):
        table[column] = table[column].astype(float)
    table["antenna"] = table["ELEV"] * FEET
    return table.set_index("ICAO")


def horizontal_errors(table: pd.DataFrame, reference: pd.DataFrame) -> np.ndarray:
    """
    Gets the geodesic distances (m) between the positions of a table's stations
    and those of a reference (both with `latitude` and `longitude`), by index.
    """
    common = table.index.intersection(reference.index)
    _, _, distance = GEOD.inv(
        table.loc[common, "longitude"].to_numpy(),
        table.loc[common, "latitude"].to_numpy(),
        reference.loc[common, "longitude"].to_numpy(),
        reference.loc[common, "latitude"].to_numpy(),
    )
    return np.asarray(distance)


def membership(table_ids: set[str], reporting: set[str]) -> tuple[float, float]:
    """
    Compares a table's stations with the stations reporting data: the recall
    (percent of reporting stations in the table) and precision (percent of the
    table's stations reporting).
    """
    both = len(table_ids & reporting)
    return 100 * both / len(reporting), 100 * both / len(table_ids)
