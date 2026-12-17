"""
Digitizes Figs. 5 to 8, 11 to 14, and 16 of Cheng and Lucia, "Geoduck:
Nanosatellite Constellation Scheduling for Low Latency Event Detection,"
SenSys 2025, pp. 547-559 (https://doi.org/10.1145/3715014.3722080), from the
vector paths of the published PDF, for ValidateCaptureLatencyNanosatellites.

Each axis is calibrated by its tick marks and their labels (a least-squares
line). A curve is read at the vertices of its path; a band (the spread of
visits over longitudes of Fig. 5, and of Fig. 8) as its lowest and highest
crossings of each vertex of the curve within it; a bar as the top of its
rectangle, with the ends of its error bar, if any. Series are named by the
legend of their axes (by color), and bars are grouped by the categories of
their axis, in order.

Requires PyMuPDF (not a dependency of TAT-C) and the paper's PDF:

    python digitize_figures.py path/to/paper.pdf

writes cheng2025_figures.csv beside this script, with the figure, panel,
series, x (a number, or a bar's category), y, and, for bars with error bars,
y_low and y_high.
"""

import csv
import sys
from pathlib import Path

import numpy as np
import pymupdf

# the axes of each page (0-based), in the order of `_axes`: (figure, panel)
PANELS = {
    4: [
        ("5", "visits"),
        ("6", "intervals"),
        ("7", "intervals"),
        ("8a", "earth observation 25 km"),
        ("8b", "earth observation 200 km"),
        ("8c", "communication"),
    ],
    8: [
        ("11a", "fire median"),
        ("11b", "landslide median"),
        ("11a", "fire tail"),
        ("11b", "landslide tail"),
        ("12", "median"),
        ("12", "tail"),
        ("13", "energy"),
    ],
    9: [
        ("14", "median"),
        ("16", "median"),
        ("14", "tail"),
        ("16", "tail"),
    ],
}
# the categories of the bars of each figure, in order along the axis
CATEGORIES = {
    "11a": ["Australia", "Brazil", "Indonesia", "Russia", "US", "Zambia"],
    "11b": ["California", "Oregon", "Washington"],
    "14": ["0", "30", "60"],
    "16": ["1", "2", "3", "5"],
}
# the series of figures without legends
SINGLE = {"5": "Planet"}
GRAY = (0.26, 0.26, 0.26)


def _color(value):
    return None if value is None else tuple(round(c, 3) for c in value)


def _is_black(value):
    return value is not None and max(value) < 0.01


def _is_white(value):
    return value is not None and min(value) > 0.99


def _number(text):
    text = text.replace("−", "-").rstrip("x")
    try:
        return float(text)
    except ValueError:
        return None


def _axes(drawings):
    """
    The rectangles of the axes: white rectangles with tick marks at their
    left side, in rows (of tops within 20 points), each from left to right.
    """
    axes = []
    for drawing in drawings:
        rect = drawing["rect"]
        if (
            len(drawing["items"]) == 1
            and drawing["items"][0][0] == "re"
            and _is_white(drawing.get("fill"))
            and len(_ticks(drawings, rect, "y")) >= 2
        ):
            axes.append(rect)
    axes.sort(key=lambda r: r.y0)
    rows, top = [], None
    for rect in axes:
        if top is None or rect.y0 - top > 20:
            rows.append([])
            top = rect.y0
        rows[-1].append(rect)
    return [rect for row in rows for rect in sorted(row, key=lambda r: r.x0)]


def _ticks(drawings, rect, axis):
    """
    The positions of the tick marks of an axis of axes.
    """
    positions = []
    for drawing in drawings:
        r = drawing["rect"]
        if not _is_black(drawing.get("fill")):
            continue
        if axis == "y" and abs(r.x1 - rect.x0) < 0.3 and abs(r.y1 - r.y0) < 0.01:
            if rect.y0 - 0.5 <= r.y0 <= rect.y1 + 0.5:
                positions.append(r.y0)
        if axis == "x" and abs(r.y0 - rect.y1) < 0.3 and abs(r.x1 - r.x0) < 0.01:
            if rect.x0 - 0.5 <= r.x0 <= rect.x1 + 0.5:
                positions.append(r.x0)
    return sorted(set(round(p, 2) for p in positions))


def _calibration(drawings, words, rect, axis):
    """
    The linear map of an axis from page coordinates to values, fitted to its
    tick marks and labels, or None for an axis of categories.
    """
    pairs = []
    for position in _ticks(drawings, rect, axis):
        # the nearest label beside the tick, outside the axes
        candidates = []
        for x0, y0, x1, y1, text, *_ in words:
            value = _number(text)
            if value is None:
                continue
            cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
            if axis == "y" and rect.x0 - 20 < x1 <= rect.x0 + 0.5:
                if abs(cy - position) < 3:
                    candidates.append((abs(cy - position), value))
            if axis == "x" and rect.y1 - 0.5 <= y0 < rect.y1 + 10:
                if abs(cx - position) < 6:
                    candidates.append((abs(cx - position), value))
        if candidates:
            pairs.append((position, min(candidates)[1]))
    if len(pairs) < 2:
        return None
    slope, intercept = np.polyfit(*np.array(pairs).T, 1)
    return lambda p: slope * np.asarray(p) + intercept


def _legend(drawings, words, rect):
    """
    The label of each color of the legend of axes (the legend's box nearest
    above or within them, of axes that overlap it horizontally, as of the
    upper of axes that share a legend): its entries are short lines or small
    rectangles inside the legend's box, labeled by the words to their right
    on the same line.
    """
    boxes = [
        d["rect"]
        for d in drawings
        if _color(d.get("color")) == (0.8, 0.8, 0.8)
        and _is_white(d.get("fill"))
        and d["rect"].x0 < rect.x1
        and d["rect"].x1 > rect.x0
        and d["rect"].y0 < rect.y1
    ]
    if not boxes:
        return {}
    box = min(boxes, key=lambda b: max(0.0, rect.y0 - b.y1))
    entries = []
    for d in drawings:
        r = d["rect"]
        if not box.contains(r) or r == box:
            continue
        color = _color(d.get("color") if d.get("fill") is None else d.get("fill"))
        if color is None or _is_white(color):
            continue
        if r.width < 15 and r.height < 5:
            entries.append((r, color))
    labels = {}
    for r, color in entries:
        cy = (r.y0 + r.y1) / 2
        right = [e.x0 for e, _ in entries if abs((e.y0 + e.y1) / 2 - cy) < 1]
        right = [x for x in right if x > r.x1] + [box.x1]
        text = [
            w
            for w in words
            if abs((w[1] + w[3]) / 2 - cy) < 2 and r.x1 < w[0] < min(right)
        ]
        labels[color] = " ".join(w[4] for w in sorted(text)).replace("≈", "~")
    return labels


def _vertices(drawing):
    points = []
    for item in drawing["items"]:
        if item[0] == "l":
            if not points:
                points.append((item[1].x, item[1].y))
            points.append((item[2].x, item[2].y))
    return np.array(points)


def _crossings(polygon, x):
    """
    The page heights at which a closed polygon crosses a vertical line.
    """
    ys = []
    closed = np.vstack([polygon, polygon[:1]])
    for (x0, y0), (x1, y1) in zip(closed[:-1], closed[1:]):
        if (x0 - x) * (x1 - x) <= 0 and x0 != x1:
            ys.append(y0 + (y1 - y0) * (x - x0) / (x1 - x0))
    return ys


def _panel_rows(figure, panel, drawings, words, rect):
    """
    The rows of the curves, bands, or bars of axes.
    """
    fx = _calibration(drawings, words, rect, "x")
    fy = _calibration(drawings, words, rect, "y")
    labels = _legend(drawings, words, rect) or {
        _color(d["color"]): SINGLE[figure]
        for d in drawings
        if rect.contains(d["rect"]) and d.get("fill") is None and len(d["items"]) > 3
    }
    inside = [
        d
        for d in drawings
        if rect.contains(d["rect"]) or rect.intersects(d["rect"])
        if d["rect"].width < rect.width * 1.01 and d["rect"].height < rect.height * 1.01
    ]
    rows = []
    if figure in CATEGORIES:
        bars = [
            d
            for d in inside
            if d["items"][0][0] == "re"
            and d.get("color") is None
            and _color(d.get("fill")) in labels
            and abs(d["rect"].y1 - rect.y1) < 0.3
        ]
        errors = [
            d
            for d in inside
            if _color(d.get("color")) == GRAY
            and abs(d["rect"].x1 - d["rect"].x0) < 0.01
        ]
        centers = sorted({round((d["rect"].x0 + d["rect"].x1) / 2, 1) for d in bars})
        groups = np.array_split(np.array(centers), len(CATEGORIES[figure]))
        for d in bars:
            center = (d["rect"].x0 + d["rect"].x1) / 2
            group = next(
                k for k, g in enumerate(groups) if np.any(np.abs(g - center) < 0.2)
            )
            error = [e["rect"] for e in errors if abs(e["rect"].x0 - center) < 0.5]
            row = {
                "figure": figure,
                "panel": panel,
                "series": labels[_color(d["fill"])],
                "x": CATEGORIES[figure][group],
                "y": round(float(fy(d["rect"].y0)), 3),
            }
            if error:
                row["y_low"] = round(float(fy(error[0].y1)), 3)
                row["y_high"] = round(float(fy(error[0].y0)), 3)
            rows.append(row)
        return rows
    curves = [
        d
        for d in inside
        if d.get("fill") is None
        and _color(d.get("color")) in labels
        and len(d["items"]) > 3
    ]
    bands = [
        d
        for d in inside
        if d.get("fill") is not None
        and _color(d.get("fill")) == _color(d.get("color"))
        and len(d["items"]) > 3
    ]
    for d in curves:
        color = _color(d["color"])
        points = _vertices(d)
        band = [b for b in bands if _color(b["fill"]) == color]
        polygon = _vertices(band[0]) if band else None
        for x, y in points:
            row = {
                "figure": figure,
                "panel": panel,
                "series": labels[color],
                "x": round(float(fx(x)), 4),
                "y": round(float(fy(y)), 4),
            }
            if polygon is not None:
                ys = _crossings(polygon, x)
                if ys:
                    row["y_low"] = round(float(fy(max(ys))), 4)
                    row["y_high"] = round(float(fy(min(ys))), 4)
            rows.append(row)
    return rows


def main(pdf: Path) -> None:
    """
    Digitizes the figures.
    """
    document = pymupdf.open(pdf)
    rows = []
    for page, panels in PANELS.items():
        drawings = document[page].get_drawings()
        words = document[page].get_text("words")
        axes = _axes(drawings)
        if len(axes) != len(panels):
            raise ValueError(f"page {page + 1}: {len(axes)} axes, not {len(panels)}")
        for rect, (figure, panel) in zip(axes, panels):
            rows.extend(_panel_rows(figure, panel, drawings, words, rect))
    columns = ["figure", "panel", "series", "x", "y", "y_low", "y_high"]
    with open(
        Path(__file__).parent / "cheng2025_figures.csv",
        "w",
        newline="",
        encoding="utf-8",
    ) as file:
        writer = csv.DictWriter(file, fieldnames=columns)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
