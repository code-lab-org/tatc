"""
Digitizes Figs. 4, 5, and 6 of Crisp et al. (2021), "System modelling of very
low Earth orbit satellites for Earth observation," Acta Astronautica 187,
475-491 (https://doi.org/10.1016/j.actaastro.2021.07.004), from the vector
paths of the published PDF, for ValidateAltitudeSizingVLEO.

Each axis is calibrated by its gridlines. A curve of Figs. 4 and 6 (the outline
of a stroked line) is read as the mean of its outline's crossings of each
altitude; a band of the stacked areas of Fig. 5 as the distance between its
lowest and highest crossings. Values at the gaps of dashed curves are omitted,
as are those of bands clipped at the top of their axes, and the marker of each
curve's lowest-mass design is recorded (to check the digitization against
Tables 4 and 6).

Requires PyMuPDF (not a dependency of TAT-C) and the paper's PDF:

    python digitize_figures.py path/to/paper.pdf

writes crisp2021_figures.csv beside this script.
"""

import csv
import sys
from pathlib import Path

import numpy as np
import pymupdf

COLORS = {
    (0.0, 0.447, 0.741): "blue",
    (0.851, 0.325, 0.098): "orange",
    (0.929, 0.694, 0.125): "yellow",
    (0.494, 0.184, 0.557): "purple",
    (0.467, 0.675, 0.188): "green",
    (0.302, 0.745, 0.933): "lightblue",
    (0.635, 0.078, 0.184): "red",
}
# the subsystems of the stacked areas of Fig. 5, by color (its legend)
SUBSYSTEMS = {
    "blue": "payload",
    "orange": "propulsion",
    "yellow": "guidance, navigation, and control",
    "purple": "communications",
    "green": "thermal",
    "lightblue": "electrical power system",
    "red": "structure and mechanisms",
}
# the curves of Figs. 4 and 6, by color and order of drawing (solid, then dashed)
CASES = {
    4: {
        ("blue", 0): "VHR-1",
        ("blue", 1): "VHR-2",
        ("orange", 0): "VHR-3",
        ("orange", 1): "VHR-4",
    },
    6: {
        ("blue", 0): "SAR-1",
        ("blue", 1): "SAR-2",
        ("orange", 0): "SAR-3",
        ("orange", 1): "SAR-4",
    },
}
STEP = 5.0  # km, the spacing of the digitized altitudes
CLIPPED = 0.002  # the fraction of an axis within which a band's top is clipped


def get_color(drawing):
    """The color of a drawing: its fill (Figs. 4 and 5 fill the outlines of
    their lines) or its stroke (Fig. 6 strokes its lines)."""
    color = drawing.get("fill") or drawing.get("color")
    return COLORS.get(tuple(round(c, 3) for c in color)) if color else None


def get_segments(drawing):
    segments = []
    for item in drawing["items"]:
        if item[0] == "l":
            segments.append((item[1].x, item[1].y, item[2].x, item[2].y))
        elif item[0] == "re":
            r = item[1]
            segments += [
                (r.x0, r.y0, r.x1, r.y0),
                (r.x1, r.y0, r.x1, r.y1),
                (r.x1, r.y1, r.x0, r.y1),
                (r.x0, r.y1, r.x0, r.y0),
            ]
        elif item[0] == "c":
            segments.append((item[1].x, item[1].y, item[4].x, item[4].y))
    return np.array(segments)


def get_crossings(segments, x):
    """The heights at which segments cross a vertical line."""
    x0, y0, x1, y1 = segments.T
    crosses = (np.minimum(x0, x1) <= x) & (x < np.maximum(x0, x1))
    t = (x - x0[crosses]) / (x1[crosses] - x0[crosses])
    return y0[crosses] + t * (y1[crosses] - y0[crosses])


def inside(rect, box):
    return (
        box[0] - 2 <= rect.x0
        and rect.x1 <= box[2] + 2
        and box[1] - 2 <= rect.y0
        and rect.y1 <= box[3] + 2
    )


def get_axes(page, box, gray, altitudes, values):
    """Maps of page coordinates to altitudes and values, fit to the gridlines."""
    xs, ys = [], []
    for drawing in page.get_drawings():
        fill = drawing.get("fill")
        if not fill or tuple(round(c, 3) for c in fill) != gray:
            continue
        rect = drawing["rect"]
        if not inside(rect, box):
            continue
        if rect.width < 1 and rect.height > 30:
            xs.append((rect.x0 + rect.x1) / 2)
        elif rect.height < 1 and rect.width > 30:
            ys.append((rect.y0 + rect.y1) / 2)

    def merge(v):
        v = np.sort(v)
        return [g.mean() for g in np.split(v, np.where(np.diff(v) > 1)[0] + 1)]

    xs, ys = merge(xs), sorted(merge(ys), reverse=True)
    assert len(xs) == len(altitudes) and len(ys) == len(values), (len(xs), len(ys))
    ax, bx = np.polyfit(xs, altitudes, 1)
    ay, by = np.polyfit(ys, values, 1)
    return (lambda x: ax * x + bx), (lambda a: (a - bx) / ax), (lambda y: ay * y + by)


def digitize_curves(page, figure, box, gray, altitudes, values):
    to_altitude, from_altitude, to_value = get_axes(page, box, gray, altitudes, values)
    grid = np.arange(150, 800 + STEP / 2, STEP)
    rows, seen = [], {}
    for drawing in page.get_drawings():
        color, rect = get_color(drawing), drawing["rect"]
        if color is None or not inside(rect, box):
            continue
        items = [item[0] for item in drawing["items"]]
        if set(items) == {"re"}:
            continue  # a legend's line
        segments = get_segments(drawing)
        if len(segments) < 20:  # a marker of the lowest-mass design
            continue
        case = CASES[figure][color, seen.get(color, 0)]
        seen[color] = seen.get(color, 0) + 1
        for altitude in grid:
            crossings = get_crossings(segments, from_altitude(altitude))
            if len(crossings):
                value = to_value(crossings.mean())
                rows.append((figure, case, "total", "mass", altitude, value))
    # the markers, matched to the nearest curve of their color (Fig. 6 strokes
    # each of its markers twice)
    markers = set()
    for drawing in page.get_drawings():
        color, rect = get_color(drawing), drawing["rect"]
        if color is None or not inside(rect, box) or len(drawing["items"]) >= 20:
            continue
        if {item[0] for item in drawing["items"]} == {"re"}:
            continue
        altitude = to_altitude((rect.x0 + rect.x1) / 2)
        value = to_value((rect.y0 + rect.y1) / 2)
        if altitude > 700 or (color, round(altitude), round(value)) in markers:
            continue  # the legend's lines and markers, or a marker's second stroke
        markers.add((color, round(altitude), round(value)))
        candidates = []
        for (c, _), case in CASES[figure].items():
            if c != color:
                continue
            curve = [(a, v) for f, k, _, _, a, v in rows if k == case]
            nearest = min(curve, key=lambda av: abs(av[0] - altitude))
            candidates.append((abs(nearest[1] - value), case))
        rows.append(
            (figure, min(candidates)[1], "lowest mass", "mass", altitude, value)
        )
    return rows


def digitize_bands(page, case, quantity, box, gray, values):
    _, from_altitude, to_value = get_axes(page, box, gray, range(200, 801, 100), values)
    grid = np.arange(150, 800 + STEP / 2, STEP)
    rows = []
    for drawing in page.get_drawings():
        color, rect = get_color(drawing), drawing["rect"]
        if color is None or not inside(rect, box):
            continue
        if {item[0] for item in drawing["items"]} == {"re"} and rect.width < 50:
            continue  # a legend's patch
        segments = get_segments(drawing)
        for altitude in grid:
            crossings = get_crossings(segments, from_altitude(altitude))
            if len(crossings) < 2:
                continue
            low, high = to_value(crossings.max()), to_value(crossings.min())
            if high > values[-1] * (1 - CLIPPED):
                continue  # clipped at the top of the axis
            rows.append((5, case, SUBSYSTEMS[color], quantity, altitude, high - low))
    return rows


def main(path):
    document = pymupdf.open(path)
    figures, sar = document[11], document[13]
    gray4, gray5, gray6 = (
        (0.851, 0.851, 0.851),
        (0.874, 0.874, 0.874),
        (0.875, 0.875, 0.875),
    )
    rows = digitize_curves(
        figures,
        4,
        (103.53, 65.94, 519.67, 324.29),
        gray4,
        range(200, 801, 100),
        range(0, 3501, 500),
    )
    for case, x0, x1 in (("VHR-2", 95.46, 296.36), ("VHR-4", 320.07, 520.96)):
        rows += digitize_bands(
            figures,
            case,
            "mass",
            (x0, 427.97, x1, 539.81),
            gray5,
            list(range(0, 4001, 1000)),
        )
        rows += digitize_bands(
            figures,
            case,
            "power",
            (x0, 577.31, x1, 689.16),
            gray5,
            list(range(0, 5001, 1000)),
        )
    rows += digitize_curves(
        sar,
        6,
        (118.63, 59.0, 502.14, 291.2),
        gray6,
        range(200, 801, 100),
        range(0, 2501, 500),
    )
    out = Path(__file__).with_name("crisp2021_figures.csv")
    with open(out, "w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(
            ["figure", "case", "subsystem", "quantity", "altitude", "value"]
        )
        for figure, case, subsystem, quantity, altitude, value in rows:
            writer.writerow(
                [figure, case, subsystem, quantity, f"{altitude:.1f}", f"{value:.2f}"]
            )
    print(f"wrote {len(rows)} rows to {out}")


if __name__ == "__main__":
    main(sys.argv[1])
