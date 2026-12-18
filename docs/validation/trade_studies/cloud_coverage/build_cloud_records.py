"""
Builds the records of clouds of ValidateCloudFreeRevisitSentinel2, for the
four sites of McGrath et al., "Satellite coverage assessment considering
cloud cover," AAS/AIAA Astrodynamics Specialist Conference, 2023
(https://strathprints.strath.ac.uk/86636/), Table 1, from 2018 to 2022:

* Sentinel-2: every Level 2A product of the paper's tile of each site whose
  footprint contains the site, from the Microsoft Planetary Computer's
  catalog (anonymous access), with the cloud cover of its tile
  (`eo:cloud_cover`, %) and the classes of its scene classification (SCL)
  within 500 m of the site (a 1 km square of 20 m pixels): cloud of medium
  and high probability and thin cirrus (8, 9, 10), cloud shadow (3), snow
  (11), and no data or saturated (0, 1). A datatake processed more than once
  keeps its latest processing.
* MODIS: the daytime cloud fraction of the cloud mask
  (`Cloud_Fraction_Day_Mean`) of the 1-degree cell of each site from Terra's
  daily atmosphere product (MOD08_D3, collection 6.1), and the mean of each
  month of every cell from Terra's and Aqua's monthly products (MOD08_M3,
  MYD08_M3, `Cloud_Fraction_Day_Mean_Mean`), read from LAADS's OPeNDAP
  server (which needs a NASA Earthdata login, in a .netrc file, whose
  profile has approved the LAADS Web application).
* ERA5: the hourly total cloud cover (%) of each site from the Open-Meteo
  historical weather API (https://open-meteo.com, ERA5 at 0.25 degrees,
  CC BY 4.0).

    python build_cloud_records.py [sentinel2] [modis-daily] [modis-monthly] [era5]

writes, beside this script, sentinel2_acquisitions.csv, modis_daily_sites.csv,
modis_monthly_cloud_fraction.nc (the mean of each month of 2018 to 2022, by
platform), modis_monthly_sites.csv (each month at each site), and
era5_hourly_sites.csv.gz.
"""

import concurrent.futures
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

HERE = Path(__file__).parent
START, END = "2018-01-01", "2022-12-31"
# site: (latitude, longitude, Sentinel-2 tile), of the paper's Table 1 and text
SITES = {
    "Solway Firth": (55.0, -3.5, "30UVF"),
    "Madrid": (40.0, -3.5, "30TVK"),
    "Vilnius": (55.0, 25.0, "35ULA"),
    "Bobo-Dioulasso": (11.0, -4.3, "30PUT"),
}
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1/search"
TOKEN = "https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a"
LAADS = (
    "https://ladsweb.modaps.eosdis.nasa.gov/opendap/RemoteResources/laads/allData/61"
)
OPEN_METEO = "https://archive-api.open-meteo.com/v1/archive"
SCL_CLASSES = {"cloud": (8, 9, 10), "shadow": (3,), "snow": (11,), "no_data": (0, 1)}
HALF_WIDTH = 500  # m, of the square of the scene classification about a site


def _retry(call, attempts=8):
    """Calls a function until it returns, waiting longer after each failure."""
    for attempt in range(attempts):
        try:
            return call()
        except (requests.RequestException, OSError, RuntimeError) as error:
            if attempt == attempts - 1:
                raise
            print(f"  retrying after {error!r}", flush=True)
            time.sleep(5 * (attempt + 1))
    return None


def _post(url, body):
    response = requests.post(url, json=body, timeout=180)
    if response.status_code >= 500:
        raise RuntimeError(f"{response.status_code} from {url}")
    response.raise_for_status()
    return response.json()


def _search_products(latitude, longitude, tile):
    """The catalog's products of a tile whose footprint contains a site."""
    body = {
        "collections": ["sentinel-2-l2a"],
        "datetime": f"{START}T00:00:00Z/{END}T23:59:59Z",
        "intersects": {"type": "Point", "coordinates": [longitude, latitude]},
        "query": {"s2:mgrs_tile": {"eq": tile}},
        "limit": 250,
    }
    items, url = [], STAC
    while True:
        page = _retry(lambda: _post(url, body))
        items += page["features"]
        following = [link for link in page.get("links", []) if link["rel"] == "next"]
        if not following:
            return items
        url, body = following[0]["href"], following[0].get("body", body)


def _read_scl(href, latitude, longitude):
    """The counts of the classes of the scene classification about a site."""
    # pylint: disable-next=import-outside-toplevel
    import rasterio
    from pyproj import Transformer
    from rasterio.windows import from_bounds

    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR"):
        with rasterio.open(href) as source:
            x, y = Transformer.from_crs(4326, source.crs, always_xy=True).transform(
                longitude, latitude
            )
            window = from_bounds(
                x - HALF_WIDTH,
                y - HALF_WIDTH,
                x + HALF_WIDTH,
                y + HALF_WIDTH,
                source.transform,
            )
            values = source.read(1, window=window, boundless=True, fill_value=0)
    counts = {"pixels": values.size}
    for name, classes in SCL_CLASSES.items():
        counts[f"scl_{name}"] = int(np.isin(values, classes).sum())
    return counts


def build_sentinel2():
    """Writes sentinel2_acquisitions.csv."""
    rows = []
    for site, (latitude, longitude, tile) in SITES.items():
        items = _search_products(latitude, longitude, tile)
        print(f"{site}: {len(items)} products", flush=True)
        for item in items:
            p = item["properties"]
            rows.append(
                {
                    "site": site,
                    "product": item["id"],
                    "platform": p["platform"],
                    "time": p["datetime"],
                    "relative_orbit": p.get("sat:relative_orbit"),
                    "tile": p["s2:mgrs_tile"],
                    "processing_baseline": p.get("s2:processing_baseline"),
                    "generated": item["id"].split("_")[-1],
                    "tile_cloud_cover": p["eo:cloud_cover"],
                    "scl": item["assets"]["SCL"]["href"],
                }
            )
    products = pd.DataFrame(rows)
    # a datatake processed more than once keeps its latest processing
    products = (
        products.sort_values("generated")
        .drop_duplicates(["site", "platform", "time"], keep="last")
        .sort_values(["site", "time"])
        .reset_index(drop=True)
    )
    print(f"{len(products)} acquisitions after duplicates", flush=True)
    token = {
        "value": requests.get(TOKEN, timeout=60).json()["token"],
        "at": time.time(),
    }

    def read(row):
        def attempt():
            if time.time() - token["at"] > 1800:
                token["value"] = requests.get(TOKEN, timeout=60).json()["token"]
                token["at"] = time.time()
            latitude, longitude, _ = SITES[row.site]
            return _read_scl(f"{row.scl}?{token['value']}", latitude, longitude)

        return _retry(attempt)

    with concurrent.futures.ThreadPoolExecutor(16) as pool:
        counts = list(pool.map(read, products.itertuples()))
    products = pd.concat([products.drop(columns="scl"), pd.DataFrame(counts)], axis=1)
    products.to_csv(HERE / "sentinel2_acquisitions.csv", index=False)


def _laads_session():
    # pylint: disable-next=import-outside-toplevel
    import earthaccess

    earthaccess.login(strategy="netrc")
    return earthaccess.get_requests_https_session()


def _granules(short_name, start=START, end=END):
    """The names of a product's granules (files) from NASA's CMR."""
    # pylint: disable-next=import-outside-toplevel
    import earthaccess

    found = earthaccess.search_data(
        short_name=short_name, version="6.1", temporal=(start, end)
    )
    names = {
        Path(link).name
        for g in found
        for link in g.data_links()
        if link.endswith(".hdf")
    }
    # granules that only touch the period (such as the month before) are left out
    first, last = int(start[:4]), int(end[:4])
    return sorted(
        n for n in names if first <= int(re.search(r"\.A(\d{4})", n).group(1)) <= last
    )


def _read_opendap(session, short_name, name, constraint):
    """A subset of a variable of a granule from LAADS's OPeNDAP server."""
    # pylint: disable-next=import-outside-toplevel
    import netCDF4

    year, day = re.search(r"\.A(\d{4})(\d{3})\.", name).groups()
    url = f"{LAADS}/{short_name}/{year}/{day}/{name}.dap.nc4"

    def attempt():
        response = session.get(url, params={"dap4.ce": constraint}, timeout=600)
        if response.status_code != 200 or not response.content.startswith(b"\x89HDF"):
            raise RuntimeError(f"{response.status_code} from {url}")
        dataset = netCDF4.Dataset("memory", memory=response.content)
        variable = dataset.variables[constraint.strip("/").split("[")[0]]
        variable.set_auto_maskandscale(True)
        return np.ma.filled(variable[:].astype(float), np.nan)

    return pd.Timestamp(f"{year}-01-01") + pd.Timedelta(days=int(day) - 1), _retry(
        attempt
    )


def _cell(latitude, longitude):
    """The row and column of the 1-degree MOD08 cell (from 90 N, 180 W) of a site."""
    return int(np.floor(90 - latitude)), int(np.floor(longitude + 180))


def build_modis_daily():
    """Writes modis_daily_sites.csv."""
    session = _laads_session()
    names = _granules("MOD08_D3")
    print(f"MOD08_D3: {len(names)} days", flush=True)
    cells = {site: _cell(lat, lon) for site, (lat, lon, _) in SITES.items()}
    rows_, cols_ = zip(*cells.values())
    top, bottom = min(rows_) - 1, max(rows_) + 1
    left, right = min(cols_) - 1, max(cols_) + 1
    constraint = f"/Cloud_Fraction_Day_Mean[{top}:1:{bottom}][{left}:1:{right}]"

    def read(name):
        return _read_opendap(session, "MOD08_D3", name, constraint)

    records = []
    with concurrent.futures.ThreadPoolExecutor(8) as pool:
        for k, (day, values) in enumerate(pool.map(read, names)):
            for site, (row, col) in cells.items():
                r, c = row - top, col - left
                records.append(
                    {
                        "date": day.date(),
                        "site": site,
                        "cloud_fraction": values[r, c],
                        "cloud_fraction_3x3": np.nanmean(
                            values[r - 1 : r + 2, c - 1 : c + 2]
                        ),
                    }
                )
            if k % 100 == 0:
                print(f"  {k} of {len(names)}", flush=True)
    pd.DataFrame(records).to_csv(HERE / "modis_daily_sites.csv", index=False)


def build_modis_monthly():
    """Writes modis_monthly_cloud_fraction.nc and modis_monthly_sites.csv."""
    # pylint: disable-next=import-outside-toplevel
    import xarray as xr

    session = _laads_session()
    climatologies, records = {}, []
    for platform, short_name in (("Terra", "MOD08_M3"), ("Aqua", "MYD08_M3")):
        names = _granules(short_name)
        print(f"{short_name}: {len(names)} months", flush=True)

        def read(name, short_name=short_name):
            return _read_opendap(
                session, short_name, name, "/Cloud_Fraction_Day_Mean_Mean"
            )

        with concurrent.futures.ThreadPoolExecutor(8) as pool:
            months = list(pool.map(read, names))
        field = xr.DataArray(
            np.stack([values for _, values in months]),
            dims=("time", "lat", "lon"),
            coords={
                "time": [day for day, _ in months],
                "lat": 89.5 - np.arange(180),
                "lon": -179.5 + np.arange(360),
            },
        )
        for site, (lat, lon, _) in SITES.items():
            row, col = _cell(lat, lon)
            for day, values in months:
                records.append(
                    {
                        "month": day.strftime("%Y-%m"),
                        "platform": platform,
                        "site": site,
                        "cloud_fraction": values[row, col],
                    }
                )
        climatologies[platform] = field.groupby("time.month").mean("time")
    climatology = xr.concat(
        list(climatologies.values()), dim=pd.Index(list(climatologies), name="platform")
    ).astype("float32")
    climatology.name = "cloud_fraction"
    climatology.attrs = {
        "long_name": "mean daytime cloud fraction of the MODIS cloud mask, 2018 to 2022",
        "source": "MOD08_M3 and MYD08_M3 collection 6.1, Cloud_Fraction_Day_Mean_Mean",
    }
    climatology.to_netcdf(
        HERE / "modis_monthly_cloud_fraction.nc",
        encoding={
            "cloud_fraction": {
                "zlib": True,
                "complevel": 9,
                "dtype": "int16",
                "scale_factor": 1e-4,
                "_FillValue": -9999,
            }
        },
    )
    pd.DataFrame(records).to_csv(HERE / "modis_monthly_sites.csv", index=False)


def build_era5():
    """Writes era5_hourly_sites.csv.gz."""
    frames = []
    for site, (latitude, longitude, _) in SITES.items():
        params = {
            "latitude": latitude,
            "longitude": longitude,
            "start_date": START,
            "end_date": END,
            "hourly": "cloud_cover",
            "models": "era5",
            "timezone": "UTC",
        }
        data = _retry(
            lambda params=params: requests.get(
                OPEN_METEO, params=params, timeout=300
            ).json()
        )
        frames.append(
            pd.DataFrame(
                {
                    "time": data["hourly"]["time"],
                    "site": site,
                    "cloud_cover": data["hourly"]["cloud_cover"],
                }
            )
        )
        print(
            f"{site}: grid {data['latitude']:.3f}, {data['longitude']:.3f}", flush=True
        )
    pd.concat(frames).to_csv(HERE / "era5_hourly_sites.csv.gz", index=False)


if __name__ == "__main__":
    BUILDERS = {
        "sentinel2": build_sentinel2,
        "modis-daily": build_modis_daily,
        "modis-monthly": build_modis_monthly,
        "era5": build_era5,
    }
    for argument in sys.argv[1:] or list(BUILDERS):
        print(f"== {argument}", flush=True)
        BUILDERS[argument]()
