"""
Builds the records of CYGNSS's reflections of ValidateReflectionsCYGNSS from
its Level 1 data (CYGNSS Level 1 Science Data Record, version 3.2, at
PO.DAAC: https://doi.org/10.5067/CYGNS-L1X32), read as subsets of variables
from NASA Earthdata's OPeNDAP server (which needs a NASA Earthdata login, in a
.netrc file, as `earthaccess` reads it). The subsets of each spacecraft and
day (about 45 MB each) are kept in `../../data/cygnss`.

    python build_cygnss_records.py [download] [pattern] [geometry] [tracked] [coverage]

writes, beside this script:

* cygnss_gain_pattern.nc: the median gain (dBi) of each antenna (starboard 2,
  port 3) toward the specular points it received, by the angle off nadir
  (1 degree) and azimuth (2 degrees) of the body, from every spacecraft on 12
  to 14 December 2026, with the count of each;
* cygnss_roll.csv: each spacecraft's median roll (degrees) by hour, 12 to 14
  December;
* cygnss_geometry_20261213.csv.gz: the positions (Earth-fixed, meters) of the
  receiver, transmitter, and specular point, the specular point's elevation,
  incidence angle, and body angles of every reflection every 2 minutes on 13
  December;
* cygnss_tracked_20261213.csv.gz: the PRN, figure of merit, and antenna of
  every reflection tracked every 10 seconds on 13 December;
* cygnss_coverage_20261213.nc: whether each 0.25-degree cell from 45 S to
  45 N had a specular point of each spacecraft in each 6 hours of 13 December
  (bit k of the hours 6k to 6k + 6), and the counts of specular points by
  latitude (1 degree), every second.

`validation/catalog/validate_catalog_ddmi.py` reads the same subsets with this
script's `granules`, `read`, `seconds_of`, `every`, and `spacecraft_of`.
"""

import concurrent.futures
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

HERE = Path(__file__).parent
CACHE = HERE / ".." / ".." / "data" / "cygnss"
COLLECTION = "C2832195379-POCLOUD"
SHORT_NAME = "CYGNSS_L1_V3.2"
PATTERN_DAYS = ["2026-12-12", "2026-12-13", "2026-12-14"]
TEST_DAY = "2026-12-13"
VARIABLES = [
    "ddm_timestamp_utc",
    *(f"sc_pos_{c}" for c in "xyz"),
    *(f"sc_vel_{c}" for c in "xyz"),
    "sc_roll",
    "sc_pitch",
    "sc_yaw",
    *(f"tx_pos_{c}" for c in "xyz"),
    *(f"sp_pos_{c}" for c in "xyz"),
    "sp_lat",
    "sp_lon",
    "sp_alt",
    "prn_code",
    "sp_rx_gain",
    "sp_theta_body",
    "sp_az_body",
    "sp_inc_angle",
    "ddm_ant",
    "prn_fig_of_merit",
]


def granules(day):
    """The names of the granules of a day that start on it."""
    # pylint: disable-next=import-outside-toplevel
    import earthaccess

    found = earthaccess.search_data(
        short_name=SHORT_NAME, temporal=(day, day + "T23:59:59")
    )
    stamp = "s" + day.replace("-", "")
    return sorted(
        {g["umm"]["GranuleUR"] for g in found if stamp in g["umm"]["GranuleUR"]}
    )


def download():
    """Downloads the subsets of the granules of the days."""
    # pylint: disable=import-outside-toplevel
    import earthaccess
    import requests

    earthaccess.login(strategy="netrc")
    session = earthaccess.get_requests_https_session()
    CACHE.mkdir(parents=True, exist_ok=True)

    def fetch(name):
        path = CACHE / (name + ".nc4")
        if path.exists():
            return name, "cached"
        url = (
            f"https://opendap.earthdata.nasa.gov/collections/{COLLECTION}/granules/"
            f"{name}.dap.nc4?dap4.ce=" + ";".join("/" + v for v in VARIABLES)
        )
        error = None
        for attempt in range(5):
            try:
                response = session.get(url, timeout=900)
            except requests.RequestException as exception:
                error = exception
            else:
                if response.status_code == 200:
                    path.write_bytes(response.content)
                    return name, f"{len(response.content) / 1e6:.1f} MB"
                error = f"HTTP {response.status_code}"
            time.sleep(10 * (attempt + 1))
        raise RuntimeError(f"{name}: {error}")

    names = [name for day in PATTERN_DAYS for name in granules(day)]
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        for name, status in pool.map(fetch, names):
            print(name, status)


def _files(day=None):
    """The cached subsets (of a day)."""
    stamp = "" if day is None else "s" + day.replace("-", "")
    return sorted(CACHE.glob(f"cyg0*{stamp}*.nc4"))


def read(path, names):
    """The variables of a subset, as arrays (fill values as NaN or 0)."""
    with xr.open_dataset(path, decode_times=False, mask_and_scale=True) as data:
        return {name: data[name].values for name in names}


def spacecraft_of(path):
    """The flight model of a subset (as 1 for cyg01)."""
    return int(path.name[3:5])


def seconds_of(path):
    """The seconds of the day of each sample."""
    with xr.open_dataset(path, decode_times=False) as data:
        units = data["ddm_timestamp_utc"].attrs["units"]
        seconds = data["ddm_timestamp_utc"].values
    start = pd.Timestamp(units.split("since ")[1][:26])
    return (start - start.normalize()).total_seconds() + seconds


def every(seconds, interval):
    """The indices of the samples nearest each whole multiple of an interval (seconds)."""
    nearest = np.round(seconds)
    return np.flatnonzero(
        (np.abs(seconds - nearest) < 0.26) & (nearest % interval == 0)
    )


def pattern():
    """Tabulates the gain of each antenna by the body's directions, and the rolls."""
    frames, rolls = [], []
    for path in _files():
        values = read(
            path,
            [
                "sp_theta_body",
                "sp_az_body",
                "sp_rx_gain",
                "ddm_ant",
                "prn_code",
                "sc_roll",
            ],
        )
        valid = (
            (values["prn_code"] > 0)
            & np.isfinite(values["sp_rx_gain"])
            & (values["sp_rx_gain"] > -50)
        )
        frames.append(
            pd.DataFrame(
                {
                    "antenna": values["ddm_ant"][valid].astype(int),
                    "off_nadir": np.clip(
                        np.floor(values["sp_theta_body"][valid]), 0, 89
                    )
                    + 0.5,
                    "azimuth": (np.floor(values["sp_az_body"][valid] / 2) * 2) % 360
                    + 1.0,
                    "gain": values["sp_rx_gain"][valid],
                }
            )
        )
        day = path.name[12:20]
        hour = (seconds_of(path) // 3600).astype(int)
        roll = pd.Series(np.degrees(values["sc_roll"])).groupby(hour).median()
        rolls.append(
            pd.DataFrame(
                {
                    "spacecraft": spacecraft_of(path),
                    "day": day,
                    "hour": roll.index,
                    "roll": roll.round(2).values,
                }
            )
        )
    frame = pd.concat(frames)
    grouped = frame.groupby(["antenna", "off_nadir", "azimuth"]).gain
    table = xr.Dataset(
        {"gain": grouped.median().to_xarray(), "count": grouped.size().to_xarray()}
    )
    table = table.reindex(
        off_nadir=np.arange(90) + 0.5, azimuth=np.arange(0, 360, 2) + 1.0
    )
    table["gain"] = table.gain.astype("float32")
    table["count"] = table["count"].fillna(0).astype("int32")
    table.gain.attrs.update(
        units="dBi", long_name="median gain toward the specular points received"
    )
    table.attrs["source"] = (
        f"{SHORT_NAME} sp_rx_gain, sp_theta_body, sp_az_body, ddm_ant, {', '.join(PATTERN_DAYS)}"
    )
    table.to_netcdf(
        HERE / "cygnss_gain_pattern.nc",
        encoding={"gain": {"zlib": True}, "count": {"zlib": True}},
    )
    pd.concat(rolls).to_csv(HERE / "cygnss_roll.csv", index=False)
    print(len(frame), "gains;", int((table["count"] > 0).sum()), "bins")


def geometry():
    """Samples the geometry of the reflections every 2 minutes of the test day."""
    rows = []
    names = [
        *(f"sc_pos_{c}" for c in "xyz"),
        *(f"sc_vel_{c}" for c in "xyz"),
        "sc_roll",
        "sc_pitch",
        "sc_yaw",
        *(f"tx_pos_{c}" for c in "xyz"),
        *(f"sp_pos_{c}" for c in "xyz"),
        "sp_alt",
        "sp_inc_angle",
        "sp_theta_body",
        "sp_az_body",
        "prn_code",
        "ddm_ant",
    ]
    for path in _files(TEST_DAY):
        seconds = seconds_of(path)
        values = read(path, names)
        index = every(seconds, 120)
        for slot in range(4):
            frame = pd.DataFrame(
                {
                    "spacecraft": spacecraft_of(path),
                    "second": np.round(seconds[index], 3),
                    "slot": slot,
                }
            )
            for name in names:
                value = (
                    values[name][index]
                    if values[name].ndim == 1
                    else values[name][index, slot]
                )
                frame[name] = value
            rows.append(frame[frame.prn_code > 0])
    frame = pd.concat(rows, ignore_index=True)
    frame.to_csv(
        HERE / f"cygnss_geometry_{TEST_DAY.replace('-', '')}.csv.gz",
        index=False,
        float_format="%.6g",
    )
    print(len(frame), "sampled reflections")


def tracked():
    """Records the reflections tracked every 10 seconds of the test day."""
    rows = []
    for path in _files(TEST_DAY):
        seconds = seconds_of(path)
        values = read(path, ["prn_code", "prn_fig_of_merit", "ddm_ant"])
        index = every(seconds, 10)
        for slot in range(4):
            frame = pd.DataFrame(
                {
                    "spacecraft": spacecraft_of(path),
                    "second": np.round(seconds[index]).astype(int),
                    "prn": values["prn_code"][index, slot],
                    "figure_of_merit": values["prn_fig_of_merit"][index, slot],
                    "antenna": values["ddm_ant"][index, slot],
                }
            )
            rows.append(frame[frame.prn > 0])
    frame = pd.concat(rows, ignore_index=True).sort_values(
        ["spacecraft", "second", "prn"]
    )
    # without the reflections of no figure of merit or antenna (fill values)
    frame = frame.dropna(subset=["figure_of_merit", "antenna"]).astype(
        {"prn": int, "figure_of_merit": int, "antenna": int}
    )
    frame.to_csv(
        HERE / f"cygnss_tracked_{TEST_DAY.replace('-', '')}.csv.gz", index=False
    )
    print(len(frame), "tracked reflections")


def coverage():
    """Grids the specular points of each spacecraft every second of the test day."""
    latitudes = np.arange(-45, 45, 0.25) + 0.125
    longitudes = np.arange(-180, 180, 0.25) + 0.125
    # of each spacecraft, from all its granules of the day
    masks, counts, spans = {}, {}, {}
    for path in _files(TEST_DAY):
        seconds = seconds_of(path)
        values = read(path, ["sp_lat", "sp_lon", "prn_code"])
        whole = every(seconds, 1)
        lat = values["sp_lat"][whole].ravel()
        lon = (values["sp_lon"][whole].ravel() + 180) % 360 - 180
        hours = np.repeat(seconds[whole] // 3600, 4)
        valid = (
            (values["prn_code"][whole].ravel() > 0)
            & np.isfinite(lat)
            & np.isfinite(lon)
        )
        lat, lon, hours = lat[valid], lon[valid], hours[valid]
        mask = np.zeros((len(latitudes), len(longitudes)), dtype=np.uint8)
        inside = np.abs(lat) < 45
        row = ((lat[inside] + 45) // 0.25).astype(int)
        column = np.clip(
            ((lon[inside] + 180) // 0.25).astype(int), 0, len(longitudes) - 1
        )
        for k in range(4):
            in_bin = (hours[inside] // 6) == k
            np.bitwise_or.at(mask, (row[in_bin], column[in_bin]), np.uint8(1 << k))
        key = spacecraft_of(path)
        count = np.histogram(lat, bins=np.arange(-90, 91, 1))[0]
        span = (seconds[whole].min(), seconds[whole].max())
        if key in masks:
            mask |= masks[key]
            count += counts[key]
            span = (min(span[0], spans[key][0]), max(span[1], spans[key][1]))
        masks[key], counts[key], spans[key] = mask, count, span
    spacecraft = sorted(masks)
    data = xr.Dataset(
        {
            "sampled": (
                ("spacecraft", "lat", "lon"),
                np.stack([masks[key] for key in spacecraft]),
            ),
            "count": (
                ("spacecraft", "latitude_band"),
                np.stack([counts[key] for key in spacecraft]).astype("int32"),
            ),
            "first_second": (
                "spacecraft",
                np.array([spans[key][0] for key in spacecraft]),
            ),
            "last_second": (
                "spacecraft",
                np.array([spans[key][1] for key in spacecraft]),
            ),
        },
        coords={
            "spacecraft": spacecraft,
            "lat": latitudes,
            "lon": longitudes,
            "latitude_band": np.arange(-90, 90) + 0.5,
        },
    )
    data.sampled.attrs["comment"] = (
        "bit k: a specular point in hours 6k to 6k + 6 (UTC) of the day"
    )
    data.to_netcdf(
        HERE / f"cygnss_coverage_{TEST_DAY.replace('-', '')}.nc",
        encoding={"sampled": {"zlib": True}, "count": {"zlib": True}},
    )
    print({key: int((masks[key] > 0).sum()) for key in spacecraft}, "cells sampled")


if __name__ == "__main__":
    steps = {
        "download": download,
        "pattern": pattern,
        "geometry": geometry,
        "tracked": tracked,
        "coverage": coverage,
    }
    for step in sys.argv[1:] or list(steps):
        print("==", step)
        steps[step]()
