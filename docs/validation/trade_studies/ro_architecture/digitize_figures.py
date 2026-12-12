"""
Digitize Figures 1-4 of NOAA NESDIS's Radio Occultation Architecture Analysis
of Alternatives, Phase 1 Executive Summary (NESDIS-RPT-8010.1, January 2025).

The figures are raster images embedded in the PDF, so this script reads their
JPEG streams from the file itself (no PDF library), calibrates each plot's
axes from its own marks, and reads the four colored curves (black global, red
tropics, green mid-latitudes, blue polar) column by column:

- years: the vertical gridlines, one each year from 2024 to 2038;
- values: the tick marks beside the labels on the right axis, which sit at
  the labeled values (daily profiles on a logarithmic axis in Figures 1-2,
  percent of grid cells refreshed in six hours on a linear axis in Figures
  3-4). Each fit reports its largest residual in pixels.

Each curve is a daily series; a column's value is the middle of the curve's
saturated pixels there (the shaded spread and the pale criterion lines are
left out by color). The output gives, for each figure, band and year, the mean
and median of the column values over the middle 80% of that year (away from
the steps at the year's ends), in long format.

It also reads the mission bars above each plot (`nesdis2025_flyout.csv`): each
mission's first and last year, the end of its nominal (dark) part before an
estimated extension (hatched), and the years of the steps of COSMIC-2's
degradation line.

Usage:
    python digitize_figures.py NESDIS-RPT-8010-1-...-FINAL.pdf [output.csv [flyout.csv]]

Without paths, both tables are written beside this script. With an output path
alone, the mission bars are written beside it, named after it with a
`_flyout` suffix (`test.csv` and `test_flyout.csv`), so that the committed
tables are only replaced when no path is given.

The PDF is at
https://nesdis.noaa.gov/s3/2025-04/NESDIS-RPT-8010-1-Radio-Occultation-Architecture-Analysis-of-Alternatives-Phase-1-Executive-Summary_4-03-25-FINAL.pdf
"""

import csv
import io
import re
import sys
from pathlib import Path

import numpy as np
from PIL import Image

# figure number: (metric, scenario, labeled values of the right axis, top to bottom)
FIGURES = {
    1: ("profiles", "baseline", [20000, 12000, 6000, 3100, 2400, 1000, 500]),
    2: ("profiles", "commercial", [20000, 12000, 6000, 3100, 2400, 1000, 500]),
    3: ("refresh", "commercial", [100, 90, 75, 50, 25, 0]),
    4: ("refresh", "recommended", [100, 90, 75, 50, 25, 0]),
}
YEARS = list(range(2024, 2039))
BANDS = ["global", "tropics", "mid-latitudes", "polar"]
# share of each year's columns read, centered (away from the steps at its ends)
INNER = 0.8
# least share of those columns in which a curve must be visible to be read
MIN_COLUMNS = 0.2
# the labels of the mission bars, from the top (COSMIC-2's is an outline, below them)
BAR_NAMES = [
    "Other",
    "PAZ",
    "Metop-SG B",
    "Metop-SG A",
    "Sentinel-6B",
    "Sentinel-6A",
    "Metop-C",
    "Metop-B",
]
# the bar below COSMIC-2's in Figures 2 to 4
ADDITION = "Commercial and/or Addition"


def read_figures(pdf: Path) -> list[Image.Image]:
    """The four figure images (DCT streams at least 2000 pixels wide), in
    the order of their PDF object numbers (pages 9-12)."""
    data = pdf.read_bytes()
    images = []
    for match in re.finditer(rb"(\d+) 0 obj\s*<<(.*?)>>\s*stream\r?\n", data, re.S):
        header = match.group(2)
        width = re.search(rb"/Width (\d+)", header)
        if b"/DCTDecode" not in header or not width or int(width.group(1)) < 2000:
            continue
        start = match.end()
        end = data.index(b"endstream", start)
        stream = data[start : data.rindex(b"\xff\xd9", start, end) + 2]
        images.append(
            (int(match.group(1)), Image.open(io.BytesIO(stream)).convert("RGB"))
        )
    if len(images) != len(FIGURES):
        raise ValueError(f"expected {len(FIGURES)} figure images, found {len(images)}")
    return [image for _, image in sorted(images, key=lambda item: item[0])]


def _runs(indices: np.ndarray, gap: int = 3) -> list[np.ndarray]:
    if len(indices) == 0:
        return []
    return np.split(indices, np.where(np.diff(indices) > gap)[0] + 1)


def find_year_columns(pixels: np.ndarray, top: int, bottom: int) -> np.ndarray:
    """Columns of the 15 yearly gridlines: long, light, unsaturated vertical lines."""
    region = pixels[top:bottom]
    gray = (
        (np.ptp(region, axis=2) < 15) & (region[..., 0] > 150) & (region[..., 0] < 230)
    )
    counts = gray.sum(axis=0)
    runs = _runs(np.where(counts > 0.4 * (bottom - top))[0])
    columns = np.array([run.mean() for run in runs])
    # the gridlines are evenly spaced; the right axis border follows them
    spacing = np.median(np.diff(columns))
    lines = [columns[0]]
    for column in columns[1:]:
        if abs(column - lines[-1] - spacing) < 0.1 * spacing:
            lines.append(column)
    if len(lines) != len(YEARS):
        raise ValueError(f"found {len(lines)} year gridlines, expected {len(YEARS)}")
    return np.array(lines)


def find_value_rows(
    pixels: np.ndarray, x_end: float, count: int
) -> tuple[np.ndarray, float, int]:
    """Rows of the tick marks between the labels and the right axis: the
    first `count` dark runs from the top, in the first column right of the
    plot where they are all short. Also gives the row of the bottom axis (the
    next run, or the last tick where the axis is that tick)."""
    height = pixels.shape[0]
    # below the mission bars and above the year labels at the bottom
    top = int(0.4 * height)
    for x in range(int(x_end) + 15, int(x_end) + 45):
        dark = np.where(pixels[top : height - 40, x].max(axis=1) < 120)[0]
        runs = _runs(dark, gap=2)
        if len(runs) >= count and all(len(run) <= 6 for run in runs[:count]):
            ticks = np.array([top + run.mean() for run in runs[:count]])
            axis = top + runs[count][0] if len(runs) > count else ticks[-1]
            return ticks, axis, x
    raise ValueError("no column of tick marks found")


def classify(pixels: np.ndarray) -> dict[str, np.ndarray]:
    """Masks of each curve's saturated pixels."""
    r, g, b = (pixels[..., i].astype(int) for i in range(3))
    return {
        "global": (np.maximum(np.maximum(r, g), b) < 55),
        "tropics": (r > 170) & (g < 90) & (b < 90),
        "mid-latitudes": (g > 90) & (r < 80) & (b < 80) & (g - r > 50),
        "polar": (b > 170) & (r < 90) & (g < 90),
    }


def digitize(image: Image.Image, figure: int) -> tuple[list[dict], dict]:
    metric, scenario, labels = FIGURES[figure]
    pixels = np.asarray(image)
    height = pixels.shape[0]
    # the plot lies below the mission bars: find the ticks first
    years_x = find_year_columns(pixels, height // 2, height - 100)
    rows, axis, tick_x = find_value_rows(pixels, years_x[-1], len(labels))
    values = np.asarray(labels, dtype=float)
    scale = np.log10(values) if metric == "profiles" else values
    slope, intercept = np.polyfit(scale, rows, 1)
    residual = np.abs(rows - (intercept + slope * scale)).max()

    def to_value(row):
        z = (row - intercept) / slope
        return 10**z if metric == "profiles" else z

    # rows of the plot: from the top label (no curve rises above it) to the
    # bottom axis, which leaves out the mission bars above and the year
    # labels below
    top, bottom = int(rows[0]) - 3, int(axis) - 3
    masks = classify(pixels[top:bottom])
    # the label boxes at the right cover the curves of the last year: their
    # rows are left out of the columns they span
    box_left = int(years_x[-1] - 0.95 * (years_x[-1] - years_x[-2]))
    for row in rows:
        r0, r1 = max(int(row - 36) - top, 0), max(int(row + 36) - top, 0)
        for mask in masks.values():
            mask[r0:r1, box_left:] = False
    out = []
    for band in BANDS:
        mask = masks[band]
        for i, year in enumerate(YEARS[:-1]):
            x0, x1 = years_x[i], years_x[i + 1]
            margin = (1 - INNER) / 2 * (x1 - x0)
            series = []
            for x in range(int(np.ceil(x0 + margin)), int(x1 - margin) + 1):
                hits = np.where(mask[:, x])[0]
                if len(hits) >= 2:
                    series.append(to_value(top + np.median(hits)))
            # too few columns: the curve is hidden (by another, or a label)
            if len(series) < MIN_COLUMNS * INNER * (x1 - x0):
                continue
            out.append(
                {
                    "figure": figure,
                    "metric": metric,
                    "scenario": scenario,
                    "band": band,
                    "year": year,
                    "mean": round(float(np.mean(series)), 1),
                    "median": round(float(np.median(series)), 1),
                    "columns": len(series),
                }
            )
    calibration = {
        "figure": figure,
        "year_spacing": round(float(np.diff(years_x).mean()), 2),
        "tick_column": tick_x,
        "value_fit_residual_px": round(float(residual), 2),
    }
    return out, calibration


def read_flyout(image: Image.Image, figure: int) -> list[dict]:
    """The mission bars above the plot: each bar's first and last year, and
    the end of its dark (nominal) part before a hatched extension; and the
    years of the steps of COSMIC-2's degradation line, one a satellite lost.
    The bars are found by their fill (dark blue, orange, or hatched gray) and
    named in order from the top, as the figure labels them."""
    pixels = np.asarray(image).astype(int)
    height = pixels.shape[0]
    years_x = find_year_columns(pixels, height // 2, height - 100)

    def to_year(x):
        return float(np.interp(x, years_x, YEARS))

    r, g, b = pixels[..., 0], pixels[..., 1], pixels[..., 2]
    navy = (b > 90) & (r < 50) & (g < 50)
    orange = (r > 180) & (g > 80) & (g < 150) & (b < 80)
    hatched = (np.ptp(pixels, axis=2) < 15) & (r > 60) & (r < 200)
    # the gridlines are gray too: their columns are left out
    off_grid = np.abs(np.arange(pixels.shape[1])[:, None] - years_x[None]).min(1) > 4
    fill = (navy | orange | hatched) & off_grid
    top = int(0.45 * height)  # the bars lie above the plot
    # below the year labels at the top
    rows = 60 + np.where(fill[60:top].sum(axis=1) > 150)[0]
    bars = [run for run in _runs(rows, gap=2) if len(run) >= 30]
    names = BAR_NAMES + ([] if figure == 1 else [ADDITION])
    if len(bars) != len(names):
        raise ValueError(
            f"found {len(bars)} bars in Figure {figure}, expected {len(names)}"
        )

    def whole(year):
        if abs(year - round(year)) > 0.15:
            raise ValueError(f"a bar's edge at {year:.2f} is not at a year")
        return round(year)

    out = []
    for name, run in zip(names, bars):
        band = slice(int(run.mean()) - 8, int(run.mean()) + 8)
        columns = np.where(fill[band].mean(axis=0) > 0.3)[0]
        dark = np.where(navy[band].mean(axis=0) > 0.3)[0]
        nominal = dark.max() if len(dark) else columns.max()
        out.append(
            {
                "figure": figure,
                "mission": name,
                "start": whole(to_year(columns.min())),
                "nominal_end": whole(to_year(nominal)),
                "end": whole(to_year(columns.max())),
                "losses": "",
            }
        )
    # COSMIC-2's degradation line (dark red) lies below the last named bar
    below = slice(bars[len(BAR_NAMES) - 1][-1] + 5, bars[len(BAR_NAMES) - 1][-1] + 130)
    line = (r > 90) & (r < 190) & (g < 90) & (b < 120) & (r - b > 20)
    middle = np.array(
        [np.median(np.where(c)[0]) if c.any() else np.nan for c in line[below].T]
    )
    steps = [
        x
        for x in range(1, len(middle))
        if np.isfinite(middle[x - 1] + middle[x]) and abs(middle[x] - middle[x - 1]) > 2
    ]
    losses = sorted({whole(to_year(x)) for x in steps})
    out.append(
        {
            "figure": figure,
            "mission": "COSMIC-2",
            "start": YEARS[0],
            "nominal_end": YEARS[-1],
            "end": YEARS[-1],
            "losses": ";".join(str(year) for year in losses),
        }
    )
    return out


def _write(rows: list[dict], output: Path) -> None:
    with open(output, "w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} rows to {output}")


def main(pdf: str, output: str | None = None, flyout_output: str | None = None) -> None:
    if output is None:
        output = Path(__file__).with_name("nesdis2025_figures.csv")
        flyout_output = flyout_output or output.with_name("nesdis2025_flyout.csv")
    output = Path(output)
    flyout_output = Path(
        flyout_output or output.with_name(f"{output.stem}_flyout{output.suffix}")
    )
    rows, flyout = [], []
    for figure, image in zip(FIGURES, read_figures(Path(pdf))):
        digitized, calibration = digitize(image, figure)
        print(calibration)
        rows.extend(digitized)
        flyout.extend(read_flyout(image, figure))
    _write(rows, output)
    _write(flyout, flyout_output)


if __name__ == "__main__":
    main(*sys.argv[1:])
