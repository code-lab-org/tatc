"""
The radio occultation profiles of UCAR's COSMIC Data Analysis and Archive Center
(CDAAC, https://data.cosmic.ucar.edu/gnss-ro), which needs no account: the Level 2
archives of a day of a mission's profiles, read once and kept as a table of the
profiles in a data directory.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import dataclasses
import io
import pathlib
import tarfile
import threading
from datetime import date, datetime, timedelta, timezone

import netCDF4
import numpy as np
import pandas as pd

from .archives import get_with_retries

CDAAC = "https://data.cosmic.ucar.edu/gnss-ro"
# the constellation of each transmitter code of a file stamp
CONSTELLATIONS = {"G": "gps", "R": "glonass", "E": "galileo", "C": "beidou"}
# the columns of a table of profiles (see `read_ionospheric_profiles`)
COLUMNS = [
    "receiver",
    "transmitter",
    "constellation",
    "time",
    "is_rising",
    "orbit_altitude",
    "top",
    "bottom",
    "latitude",
    "longitude",
    "elevation",
]
# netCDF4 (HDF5) is not thread-safe: files are read one at a time
_NETCDF_LOCK = threading.Lock()


@dataclasses.dataclass(frozen=True)
class Processing:
    """
    A processing of a mission's profiles in CDAAC's archive: its folder (such as
    `cosmic2/provisional/spaceWeather`) and the tag of its file names (such as
    `prov1`).
    """

    folder: str
    tag: str

    def get_url(self, product: str, day: date) -> str:
        """Gets the URL of the archive of a product's profiles on a day."""
        doy = day.timetuple().tm_yday
        return (
            f"{CDAAC}/{self.folder}/level2/{day.year}/{doy:03d}/"
            f"{product}_{self.tag}_{day.year}_{doy:03d}.tar.gz"
        )


PROCESSINGS = {
    # COSMIC-2's provisional space weather products, from 2019
    "cosmic2": Processing("cosmic2/provisional/spaceWeather", "prov1"),
    # COSMIC's post-processing, from 2014 to 2020 (ionospheric profiles of
    # setting occultations only)
    "cosmic": Processing("cosmic1/postProc", "postProc"),
    # COSMIC's 2013 reprocessing, from 2006 to 2014
    "cosmic-repro2013": Processing("cosmic1/repro2013", "repro2013"),
}


def _read_ionospheric_profile(dataset: netCDF4.Dataset, elevation: float) -> dict:
    """
    Reads an ionospheric profile: its file stamp (such as
    `C2E2.2026.134.00.01.R09`, of the receiver, start, and transmitter), its
    direction, the receiver's orbit altitude, the profile's top and bottom, and
    the location of its level nearest an elevation.
    """
    stamp = dataset.getncattr("fileStamp")
    satellite, year, doy, hour, minute, transmitter = stamp.split(".")
    altitude, latitude, longitude = (
        np.asarray(dataset[name][:], dtype=float)
        for name in ("MSL_alt", "GEO_lat", "GEO_lon")
    )
    i = int(np.nanargmin(np.abs(altitude - elevation / 1e3)))
    return {
        "receiver": satellite,
        "transmitter": transmitter,
        "constellation": CONSTELLATIONS.get(transmitter[0]),
        "time": datetime(int(year), 1, 1, int(hour), int(minute), tzinfo=timezone.utc)
        + timedelta(days=int(doy) - 1),
        "is_rising": not bool(dataset.getncattr("setting")),
        "orbit_altitude": float(dataset.getncattr("edorbalt")) * 1e3,
        "top": float(dataset.getncattr("topalt")) * 1e3,
        "bottom": float(dataset.getncattr("botalt")) * 1e3,
        "latitude": float(latitude[i]),
        "longitude": float(longitude[i]),
        "elevation": float(altitude[i]) * 1e3,
    }


def read_ionospheric_profiles(
    processing: str | Processing,
    day: date,
    directory: str | pathlib.Path,
    elevation: float = 300e3,
) -> pd.DataFrame:
    """
    Reads the ionospheric profiles (`ionPrf`) of a day of a mission from CDAAC's
    archive of the day (tens of megabytes), once: the table of its profiles is
    kept in a directory (`cdaac/<folder>/ionPrf_<tag>_<year>_<doy>_<elevation>km.csv`,
    such as `ionPrf_prov1_2026_134_300km.csv`), and the
    archive is not. Each profile has its `receiver` (such as `C2E2`), the
    `transmitter` (such as `G05`) and its `constellation` (such as `gps`), its
    start `time` (to the minute), whether it `is_rising`, the receiver's
    `orbit_altitude`, its `top` and `bottom` (meters), and the `latitude`,
    `longitude`, and `elevation` of its level nearest an elevation. The profiles
    are those that start on the day (an archive also holds some of the days
    before and after).

    Args:
        processing (str | Processing): The processing, or its key in
            `PROCESSINGS` (`cosmic2`, `cosmic`, or `cosmic-repro2013`).
        day (datetime.date): The day (UTC).
        directory (str | pathlib.Path): The data directory.
        elevation (float): The elevation (meters) at which profiles are located.

    Returns:
        pandas.DataFrame: The profiles, in order of time.
    """
    if isinstance(processing, str):
        processing = PROCESSINGS[processing]
    if isinstance(day, datetime):
        day = day.date()
    doy = day.timetuple().tm_yday
    path = (
        pathlib.Path(directory)
        / "cdaac"
        / processing.folder
        / f"ionPrf_{processing.tag}_{day.year}_{doy:03d}_{elevation / 1e3:g}km.csv"
    )
    if not path.exists():
        response = get_with_retries(processing.get_url("ionPrf", day))
        rows = []
        with _NETCDF_LOCK, tarfile.open(fileobj=io.BytesIO(response.content)) as tar:
            for member in tar.getmembers():
                if not member.isfile():
                    continue
                content = tar.extractfile(member).read()
                with netCDF4.Dataset(member.name, memory=content) as dataset:
                    rows.append(_read_ionospheric_profile(dataset, elevation))
        path.parent.mkdir(parents=True, exist_ok=True)
        # the columns are written even of an archive without profiles
        pd.DataFrame(rows, columns=COLUMNS).to_csv(path, index=False)
    profiles = pd.read_csv(path, parse_dates=["time"])
    start = pd.Timestamp(day, tz="UTC")
    profiles = profiles[
        (profiles.time >= start) & (profiles.time < start + pd.Timedelta(days=1))
    ]
    return profiles.sort_values("time", kind="stable", ignore_index=True)
