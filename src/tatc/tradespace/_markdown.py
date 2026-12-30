"""
Records of trade studies as documents in Markdown (see
`tatc.tradespace.StudyRecord.to_markdown`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
import pandas as pd

from .values import generic_path

if TYPE_CHECKING:
    from .record import StudyRecord

_TITLES = {
    "objectives": "Objectives",
    "requirements": "Requirements",
    "decisions": "Decisions",
    "uncertainties": "Uncertain parameters",
    "scenarios": "Scenarios",
    "assumptions": "Assumptions",
    "catalog": "Catalog entries",
    "metrics": "Metrics",
}
"""The titles of the tables of a record, by name."""

_CELLS = {
    "designs_meeting": "designs that meet it",
    "designs_judged": "designs judged",
}
"""The titles of columns that differ from their names."""


def write_document(record: StudyRecord, *, defaults: bool, functions: bool) -> str:
    """Writes a record as a document (see `StudyRecord.to_markdown`)."""
    lines = [f"# {record.title or 'Trade study'}", ""]
    if record.notes:
        lines += [record.notes.strip(), ""]
    for name in ("objectives", "requirements"):
        lines += _write_section(_TITLES[name], getattr(record, name))
    if len(record.requirements) and _is_repeated(record):
        lines += [
            "A design meets a requirement if it does in each of its groups.",
            "",
        ]
    lines += _write_designs(record)
    for name in ("decisions", "uncertainties", "scenarios"):
        lines += _write_section(_TITLES[name], getattr(record, name))
    if defaults or not record.assumptions["default"].any():
        lines += _write_section(_TITLES["assumptions"], record.assumptions)
    else:
        default = record.assumptions["default"].astype(bool)
        given = record.assumptions[~default].drop(columns="default")
        lines += _write_section("Assumptions", given)
        count = int(default.sum())
        others = "value is a default" if count == 1 else "values are defaults"
        lines += [f"{count} other {others} of TAT-C, not listed.", ""]
    for name in ("catalog", "metrics"):
        lines += _write_section(_TITLES[name], getattr(record, name))
    settings = pd.DataFrame(
        {"setting": list(record.settings), "value": list(record.settings.values())}
    )
    settings["setting"] = settings["setting"].str.replace("_", " ")
    lines += _write_section("Settings", settings)
    versions = pd.DataFrame(
        {"package": list(record.versions), "version": list(record.versions.values())}
    )
    lines += _write_section("Versions", versions)
    lines += _write_section("Functions", record.functions.drop(columns="code"))
    if functions:
        for code in record.functions["code"].drop_duplicates():
            if code:
                # (a fence longer than any within the code)
                runs = [len(run) for run in re.findall("`+", code)]
                fence = "`" * max([3, *(run + 1 for run in runs)])
                lines += [f"{fence}python", code, fence, ""]
    lines += [f"Recorded {record.created:%Y-%m-%d %H:%M} UTC.", ""]
    return "\n".join(lines)


def _is_repeated(record: StudyRecord) -> bool:
    """Whether designs are judged in several groups (such as scenarios),
    each a row of the summary."""
    return (
        record.summary is not None
        and "design" in record.summary.columns
        and bool(record.summary["design"].duplicated().any())
    )


def _write_designs(record: StudyRecord) -> list[str]:
    """
    Writes the efficient designs of the summary, by the values of their
    decisions and the statistics of the criteria.
    """
    summary = record.summary
    if summary is None or "pareto" not in summary.columns:
        return []
    front = summary[summary["pareto"].astype(bool)]
    groups = [c for c in record.settings.get("judged_by", ()) if c in front.columns]
    names = [
        *groups,
        "design",
        "description",
        *record.decisions["name"],
        *record.objectives["name"],
        *(record.requirements["statistic"] if len(record.requirements) else ()),
    ]
    shown = [
        column
        for column in front.columns
        if generic_path(str(column)) in names or column in names
    ]
    # (in the order of names; the items of repetitions in their order)
    shown.sort(key=lambda c: names.index(c if c in names else generic_path(str(c))))
    front = front[shown].dropna(axis="columns", how="all")
    units = dict(zip(record.decisions["name"], record.decisions["units"]))
    for table, key in (
        (record.requirements, "statistic"),
        (record.objectives, "name"),
    ):
        if len(table):
            units.update(
                (name, unit) for name, unit in zip(table[key], table["units"]) if unit
            )
    titles = {}
    for column in front.columns:
        unit = units.get(column, units.get(generic_path(str(column)), ""))
        titles[column] = f"{column} ({unit})" if unit else column
    count, total = len(front), len(summary)
    place = " in their groups" if groups else ""
    if _is_repeated(record):
        total = summary["design"].nunique()
        count = summary["design"][summary["pareto"].astype(bool)].nunique()
        place = " in one or more of their groups"
    text = f"{count} of the {total} designs judged are efficient{place}" + (
        " and meet the requirements." if len(record.requirements) else "."
    )
    if len(front) == 0:
        return ["## Efficient designs", "", text, ""]
    return [
        "## Efficient designs",
        "",
        text,
        "",
        # (statistics to six digits, as the summary has them in full)
        *_write_table(
            front.rename(columns=titles),
            [
                12 if generic_path(str(c)) in set(record.decisions["name"]) else 6
                for c in front.columns
            ],
        ),
    ]


def _write_section(title: str, frame: pd.DataFrame) -> list[str]:
    """
    Writes a table under a title, without the columns that are empty (or
    nothing, if the table is).
    """
    if len(frame) == 0:
        return []
    empty = [
        column
        for column in frame.columns
        if column == "statistic"  # (which the text of a requirement names)
        or all(value is None or value == "" for value in frame[column].tolist())
    ]
    frame = frame.drop(columns=empty)
    titles = {c: _CELLS.get(c, str(c).replace("_", " ")) for c in frame.columns}
    return [f"## {title}", "", *_write_table(frame.rename(columns=titles))]


def _write_table(frame: pd.DataFrame, digits: Sequence[int] | None = None) -> list[str]:
    """Writes a table in Markdown, with the numbers of each column to some
    digits, or else in full."""
    digits = digits or [0] * frame.shape[1]
    rows = [
        [_write_cell(column) for column in frame.columns],
        ["---"] * frame.shape[1],
    ] + [
        [_write_cell(value, count) for value, count in zip(row, digits)]
        for row in frame.astype(object).itertuples(index=False, name=None)
    ]
    return ["| " + " | ".join(row) + " |" for row in rows] + [""]


def _write_cell(value: Any, digits: int = 0) -> str:
    """Writes a value in a cell of a table in Markdown (a number to some
    digits, or in full if 0)."""
    # pylint: disable=too-many-return-statements
    if value is None or value is pd.NaT or value is pd.NA:
        return ""
    if isinstance(value, (bool, np.bool_)):
        return "yes" if value else "no"
    if isinstance(value, (float, np.floating)):
        if math.isnan(value):
            return ""
        if float(value).is_integer() and abs(value) < 1e15:
            return str(int(value))
        return f"{value:.{digits}g}" if digits else repr(float(value))
    if isinstance(value, Mapping):
        return ", ".join(
            f"{_write_cell(k)}: {_write_cell(item)}" for k, item in value.items()
        )
    if isinstance(value, (list, tuple)):
        return ", ".join(map(_write_cell, value))
    return _escape(" ".join(str(value).split()))


def _escape(text: str) -> str:
    """
    Escapes what Markdown would format of text in a table, but code between
    backquotes, which it shows as it is (except for the bars of tables).
    """
    parts = text.split("`")
    if len(parts) % 2 == 0:  # a backquote without another
        parts = [text.replace("`", r"\`")]
    parts[::2] = [re.sub(r"([*<$]|(?<!\w)_)", r"\\\1", part) for part in parts[::2]]
    return "`".join(parts).replace("|", r"\|")
