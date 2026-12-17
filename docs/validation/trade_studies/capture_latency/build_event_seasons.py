"""
Builds the seasons of the events of ValidateCaptureLatencyNanosatellites, the
fire and landslide applications of Cheng and Lucia, "Geoduck: Nanosatellite
Constellation Scheduling for Low Latency Event Detection," SenSys 2025
(https://doi.org/10.1145/3715014.3722080), Section 6 and Fig. 9:

* Fires: NASA FIRMS active fires of MODIS Collection 6.1 (Terra and Aqua),
  from its yearly country files
  (https://firms.modaps.eosdis.nasa.gov/data/country/modis/YEAR/modis_YEAR_COUNTRY.csv),
  2018 to 2022, detections of presumed vegetation fires (type 0) of any
  confidence, in a box about each of the paper's six regions.
* Landslides: NASA's Global Landslide Catalog (from the export of its
  Cooperative Open Online Landslide Repository at
  https://data.wprdc.org/dataset/landslides, globallandslides.csv), 2011 to
  2017, events of any category in the United States by state.

The paper names its regions but not their bounds: the boxes below are this
notebook's, as is each region's representative place (the paper selects a
random cell of a grid of about 5 km), here the center of the 0.05-degree cell
of the most events of the region's years.

    python build_event_seasons.py path/to/firms path/to/globallandslides.csv

writes, beside this script, regions.csv (each region's box and place),
fire_detections.csv (detections a day of each region, days with any), and
landslide_events.csv (events a day of each state, days with any).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

FIRE_YEARS = range(2018, 2023)
LANDSLIDE_YEARS = range(2011, 2018)
CELL = 0.05
# region: (FIRMS country file, south, north, west, east)
FIRE_REGIONS = {
    "US (Southern California)": ("United_States", 32.5, 35.5, -121.0, -114.0),
    "Indonesia (Sumatra)": ("Indonesia", -6.0, 6.0, 95.0, 106.0),
    "Brazil (Amazon Forest)": ("Brazil", -12.0, 0.0, -70.0, -48.0),
    "Australia (Simpson Desert)": ("Australia", -28.0, -22.0, 133.0, 140.0),
    "Russia (Siberia)": ("Russian_Federation", 50.0, 70.0, 90.0, 140.0),
    "Zambia (Kafue)": ("Zambia", -17.0, -13.5, 25.0, 27.0),
}
LANDSLIDE_STATES = ("California", "Oregon", "Washington")


def _place(latitudes: pd.Series, longitudes: pd.Series) -> tuple[float, float]:
    """
    The center of the cell of the most events (the first of ties, by
    latitude and longitude).
    """
    rows = np.floor(latitudes.to_numpy() / CELL).astype(int)
    columns = np.floor(longitudes.to_numpy() / CELL).astype(int)
    cells = pd.Series(1, index=pd.MultiIndex.from_arrays([rows, columns]))
    counts = cells.groupby(level=[0, 1]).sum().sort_index()
    row, column = counts.idxmax()
    return round((row + 0.5) * CELL, 3), round((column + 0.5) * CELL, 3)


def _in_box(
    table: pd.DataFrame, south: float, north: float, west: float, east: float
) -> pd.Series:
    """
    Whether each row's latitude and longitude are within a box, whose
    longitudes run east from `west` to `east` (across the antimeridian if
    `west` is greater than `east`).
    """
    longitudes = table["longitude"]
    within = (
        longitudes.between(west, east)
        if west <= east
        else (longitudes >= west) | (longitudes <= east)
    )
    return table["latitude"].between(south, north) & within


def _daily(dates: pd.Series, region: str, column: str) -> pd.DataFrame:
    """
    The number of events of each day with any.
    """
    counts = pd.to_datetime(dates).dt.date.value_counts().sort_index()
    return pd.DataFrame(
        {"date": counts.index.astype(str), "region": region, column: counts.values}
    )


def main(firms: Path, landslides: Path) -> None:
    """
    Builds the regions and their events.
    """
    here = Path(__file__).parent
    regions, fires = [], []
    for region, (country, south, north, west, east) in FIRE_REGIONS.items():
        detections = []
        for year in FIRE_YEARS:
            table = pd.read_csv(
                firms / f"modis_{year}_{country}.csv",
                usecols=["latitude", "longitude", "acq_date", "type"],
            )
            detections.append(
                table[(table["type"] == 0) & _in_box(table, south, north, west, east)]
            )
        table = pd.concat(detections)
        latitude, longitude = _place(table["latitude"], table["longitude"])
        regions.append(("fire", region, south, north, west, east, latitude, longitude))
        fires.append(_daily(table["acq_date"], region, "detections"))
    catalog = pd.read_csv(
        landslides,
        usecols=["ev_date", "ctry_code", "div_name", "latitude", "longitude"],
    )
    dates = pd.to_datetime(catalog["ev_date"], errors="coerce")
    events = []
    for state in LANDSLIDE_STATES:
        table = catalog[
            (catalog["ctry_code"] == "US")
            & (catalog["div_name"] == state)
            & dates.dt.year.isin(list(LANDSLIDE_YEARS))
        ]
        latitude, longitude = _place(table["latitude"], table["longitude"])
        regions.append(
            ("landslide", state, np.nan, np.nan, np.nan, np.nan, latitude, longitude)
        )
        events.append(_daily(table["ev_date"], state, "events"))
    pd.DataFrame(
        regions,
        columns=[
            "application",
            "region",
            "south",
            "north",
            "west",
            "east",
            "latitude",
            "longitude",
        ],
    ).to_csv(here / "regions.csv", index=False)
    pd.concat(fires).to_csv(here / "fire_detections.csv", index=False)
    pd.concat(events).to_csv(here / "landslide_events.csv", index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
