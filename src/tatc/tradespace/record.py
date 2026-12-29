"""
Records of trade studies: what a study decided, assumed, required, and
found, in tables to read and review, and in a file that opens without the
code of the study (see `record_study`).

A store of results (see `ResultStore`) serves to reuse them: it keys them by
a fingerprint, and holds them as the study's code computed them. A record
serves to review a study and to keep it: its tables say in words what the
fingerprint only identifies, and its file has no code to run, but plain text
that other programs read.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dataclasses
import importlib.metadata
import json
import math
import os
import platform
import re
import uuid
import zipfile
from collections.abc import Iterable, Iterator, Mapping, Sequence
from datetime import datetime, timezone
from typing import Any

import numpy as np
import pandas as pd
from pydantic import BaseModel

from .. import __version__
from ..catalog import (
    InstrumentEntry,
    SystemEntry,
    get_entry,
    get_entry_ids,
    get_spacecraft,
    get_system,
    get_system_ids,
)
from .archives import decode_plain, encode_plain, read_frame, write_frame
from .criteria import Criteria, Objectives
from .fingerprint import _fingerprint_of, _is_own_class, compare_definitions
from .inventory import Inventory, kind_of, number_text
from .space import STATUS_COLUMNS, Design
from .statistics import Maximum, Mean, Minimum, Quantile, StandardDeviation
from .study import Study
from .summary import summarize
from .values import generic_path, named

_FORMAT = 1
"""The version of the format of the files of records."""

_NOTES = ("units", "source", "description")
"""What a study notes of its values and metrics, by name."""

_TABLES: dict[str, tuple[str, tuple[str, ...]]] = {
    "objectives": (
        "Objectives",
        ("name", "direction", "definition", "tolerance", "units", "source"),
    ),
    "requirements": (
        "Requirements",
        (
            "id",
            "requirement",
            "statistic",
            "definition",
            "units",
            "source",
            "designs_meeting",
            "designs_judged",
        ),
    ),
    "decisions": (
        "Decisions",
        ("name", "kind", "values", "units", "description", "source"),
    ),
    "uncertainties": (
        "Uncertain parameters",
        ("name", "distribution", "nominal", "units", "description", "source"),
    ),
    "scenarios": ("Scenarios", ("scenario", "name", "value", "units")),
    "assumptions": (
        "Assumptions",
        ("name", "value", "units", "description", "source", "part", "default"),
    ),
    "catalog": (
        "Catalog entries",
        (
            "id",
            "name",
            "kind",
            "configuration",
            "basis",
            "tier",
            "value",
            "origin",
            "source",
        ),
    ),
    "metrics": ("Metrics", ("name", "units", "description", "source")),
    "functions": (
        "Functions",
        ("name", "role", "module", "description", "code"),
    ),
}
"""The tables of a record: their titles and columns, by name, in the order in
which they are read."""

_CELLS = {
    "designs_meeting": "designs that meet it",
    "designs_judged": "designs judged",
}
"""The titles of columns that differ from their names."""


@dataclasses.dataclass(frozen=True, eq=False)
class StudyRecord:  # pylint: disable=too-many-instance-attributes
    """
    A record of a trade study (see `record_study`), as tables (data frames)
    to read. In a notebook, it shows as its text (see `to_markdown`).

    Attributes:
        title (str): The title of the study.
        notes (str): Notes on the study, such as its purpose and decision.
        created (datetime): When the record was made (UTC).
        settings (dict[str, Any]): The settings of the study (its class,
            fingerprint, replicates, seed, and use of common random numbers),
            how its criteria group its results, and the numbers of designs
            and evaluations of the results.
        versions (dict[str, str]): The versions of Python, TAT-C, and the
            packages that it requires.
        objectives (pandas.DataFrame): The objectives of the criteria: the
            `name` and `direction` of each, the `definition` of its statistic,
            and its `tolerance`, `units`, and `source`.
        requirements (pandas.DataFrame): The requirements of the criteria:
            the `id`, text (`requirement`), `statistic` (by name) and its
            `definition`, `units`, and `source` of each, and how many designs
            meet it (`designs_meeting`, in every group in which they are
            judged, if the criteria have groups) of those judged
            (`designs_judged`).
        decisions (pandas.DataFrame): The design variables: the `name`
            (path), `kind`, `values`, `units`, `description`, and `source` of
            each.
        uncertainties (pandas.DataFrame): The uncertain parameters: the
            `name`, `distribution`, `nominal` value, `units`, `description`,
            and `source` of each.
        scenarios (pandas.DataFrame): The `name` and `value` of each value
            that a `scenario` gives, and its `units`.
        assumptions (pandas.DataFrame): The other values that define the
            study: the `name`, `value`, `units`, `description`, and `source`
            of each, the `part` of the study that holds it, and whether it is
            a `default` of TAT-C, rather than given by the study.
        catalog (pandas.DataFrame): The values of the entries of the catalog
            that the study uses: the `id`, `name`, and `kind` of the entry,
            its `configuration`, the `basis` of that (`given` to
            `record_study`, or `inferred` from the names in the study, which
            may also name other things) and its validation `tier`, and the
            name (`value`), `origin` (such as `nominal` or `measured`), and
            `source` of each value.
        metrics (pandas.DataFrame): The metrics of the results: the `name`,
            `units`, `description`, and `source` of each.
        functions (pandas.DataFrame): The functions of the study: the `name`,
            `role` in the study, `module`, and `description` of each, and
            the `code` of those of the study's own.
        results (pandas.DataFrame | None): The results of the study (a row
            per evaluation, see `Study.run`), if given.
        summary (pandas.DataFrame | None): The summary of its designs by the
            criteria (a row per design, see `summarize`), if there is one.
        definition (dict): The definition of the study, which its fingerprint
            hashes (see `Study.definition`), by which `differences` compares.
    """

    title: str
    notes: str
    created: datetime
    settings: dict[str, Any]
    versions: dict[str, str]
    objectives: pd.DataFrame
    requirements: pd.DataFrame
    decisions: pd.DataFrame
    uncertainties: pd.DataFrame
    scenarios: pd.DataFrame
    assumptions: pd.DataFrame
    catalog: pd.DataFrame
    metrics: pd.DataFrame
    functions: pd.DataFrame
    results: pd.DataFrame | None = None
    summary: pd.DataFrame | None = None
    definition: dict = dataclasses.field(default_factory=dict, repr=False)

    def __repr__(self) -> str:
        return (
            f"StudyRecord({self.title!r}, {len(self.decisions)} decisions, "
            + f"{len(self.assumptions)} assumptions, "
            + f"{0 if self.results is None else len(self.results)} results)"
        )

    def differences(self, study: Study, limit: int = 20) -> list[str]:
        """
        Compares the study that was recorded with a study: whether the
        results of one are those of the other, such as before a recorded
        study is run again, or extended.

        Args:
            study (Study): The study.
            limit (int): The most differences listed (and a count of others).

        Returns:
            list[str]: what differs of the definitions, such as
                `space.altitude.high: 700000.0 -> 800000.0` (none if they are
                the same), which includes the versions of Python and the
                modules of TAT-C that the study depends on, but not the
                replicates and scenarios, which do not change an evaluation
        """
        after = json.loads(json.dumps(study.definition))
        return compare_definitions(self.definition, after, limit=limit)

    # reading

    def to_markdown(self, *, defaults: bool = True, functions: bool = True) -> str:
        """
        Writes the record as a document (in Markdown, with tables as GitHub
        and Jupyter show them): its objectives and requirements, the
        efficient designs, its decisions, uncertain parameters, scenarios,
        and assumptions, the entries of the catalog, its metrics, settings,
        and versions, and its functions.

        Args:
            defaults (bool): Whether to list the assumptions that are
                defaults of TAT-C (or else only to count them).
            functions (bool): Whether to give the code of the study's own
                functions.

        Returns:
            str: the document
        """
        lines = [f"# {self.title or 'Trade study'}", ""]
        if self.notes:
            lines += [self.notes.strip(), ""]
        for name in ("objectives", "requirements"):
            lines += self._section(name)
        if len(self.requirements) and self._is_repeated():
            lines += [
                "A design meets a requirement if it does in each of its groups.",
                "",
            ]
        lines += self._designs()
        for name in ("decisions", "uncertainties", "scenarios"):
            lines += self._section(name)
        if defaults or not self.assumptions["default"].any():
            lines += self._section("assumptions")
        else:
            default = self.assumptions["default"].astype(bool)
            given = self.assumptions[~default].drop(columns="default")
            lines += _section("Assumptions", given)
            count = int(default.sum())
            others = "value is a default" if count == 1 else "values are defaults"
            lines += [f"{count} other {others} of TAT-C, not listed.", ""]
        for name in ("catalog", "metrics"):
            lines += self._section(name)
        settings = pd.DataFrame(
            {"setting": list(self.settings), "value": list(self.settings.values())}
        )
        settings["setting"] = settings["setting"].str.replace("_", " ")
        lines += _section("Settings", settings)
        versions = pd.DataFrame(
            {"package": list(self.versions), "version": list(self.versions.values())}
        )
        lines += _section("Versions", versions)
        lines += _section("Functions", self.functions.drop(columns="code"))
        if functions:
            for code in self.functions["code"].drop_duplicates():
                if code:
                    # (a fence longer than any within the code)
                    runs = [len(run) for run in re.findall("`+", code)]
                    fence = "`" * max([3, *(run + 1 for run in runs)])
                    lines += [f"{fence}python", code, fence, ""]
        lines += [f"Recorded {self.created:%Y-%m-%d %H:%M} UTC.", ""]
        return "\n".join(lines)

    def _repr_markdown_(self) -> str:
        return self.to_markdown(defaults=False, functions=False)

    def _section(self, name: str) -> list[str]:
        """Writes a table by its name (or nothing, if it is empty)."""
        return _section(_TABLES[name][0], getattr(self, name))

    def _is_repeated(self) -> bool:
        """Whether designs are judged in several groups (such as scenarios),
        each a row of the summary."""
        return (
            self.summary is not None
            and "design" in self.summary.columns
            and bool(self.summary["design"].duplicated().any())
        )

    def _designs(self) -> list[str]:
        """
        Writes the efficient designs of the summary, by the values of their
        decisions and the statistics of the criteria.
        """
        summary = self.summary
        if summary is None or "pareto" not in summary.columns:
            return []
        front = summary[summary["pareto"].astype(bool)]
        groups = [c for c in self.settings.get("judged_by", ()) if c in front.columns]
        names = [
            *groups,
            "design",
            "description",
            *self.decisions["name"],
            *self.objectives["name"],
            *(self.requirements["statistic"] if len(self.requirements) else ()),
        ]
        shown = [
            column
            for column in front.columns
            if generic_path(str(column)) in names or column in names
        ]
        # (in the order of names; the items of repetitions in their order)
        shown.sort(key=lambda c: names.index(c if c in names else generic_path(str(c))))
        front = front[shown].dropna(axis="columns", how="all")
        units = dict(zip(self.decisions["name"], self.decisions["units"]))
        for table, key in (
            (self.requirements, "statistic"),
            (self.objectives, "name"),
        ):
            if len(table):
                units.update(
                    (name, unit)
                    for name, unit in zip(table[key], table["units"])
                    if unit
                )
        titles = {}
        for column in front.columns:
            unit = units.get(column, units.get(generic_path(str(column)), ""))
            titles[column] = f"{column} ({unit})" if unit else column
        count, total = len(front), len(summary)
        place = " in their groups" if groups else ""
        if self._is_repeated():
            total = summary["design"].nunique()
            count = summary["design"][summary["pareto"].astype(bool)].nunique()
            place = " in one or more of their groups"
        text = f"{count} of the {total} designs judged are efficient{place}" + (
            " and meet the requirements." if len(self.requirements) else "."
        )
        if len(front) == 0:
            return ["## Efficient designs", "", text, ""]
        return [
            "## Efficient designs",
            "",
            text,
            "",
            # (statistics to six digits, as the summary has them in full)
            *_table(
                front.rename(columns=titles),
                [
                    12 if generic_path(str(c)) in set(self.decisions["name"]) else 6
                    for c in front.columns
                ],
            ),
        ]

    # files

    def save(self, path: str | os.PathLike) -> None:
        """
        Saves the record to an archive: a ZIP file, of plain text that opens
        without TAT-C or Python, now or in years. It replaces a file of the
        path, once it is complete (a file is kept if saving fails). The
        archive has:

        * `record.md`: the record as a document (see `to_markdown`).
        * `record.json`: the tables of the record, its settings, and its
          versions, and the types of the columns of its results.
        * `results.csv` and `summary.csv`: the results and their summary, if
          the record has them.
        * `definition.json`: the definition of the study.

        The archive has the source of the study's own functions, and what is
        in its results (including the messages of errors), so look at it
        before sharing it with others than the study's authors.

        Args:
            path (str | os.PathLike): The path of the file, such as
                `study.zip`.
        """
        content: dict[str, Any] = {
            "format": _FORMAT,
            "title": self.title,
            "notes": self.notes,
            "created": self.created.isoformat(),
            "settings": self.settings,
            "versions": self.versions,
            "tables": {
                name: {
                    "columns": list(getattr(self, name).columns),
                    "rows": [
                        [encode_plain(_missing(value)) for value in row]
                        for row in getattr(self, name)
                        .astype(object)
                        .itertuples(index=False, name=None)
                    ],
                }
                for name in _TABLES
            },
            "frames": {},
        }
        files = {"record.md": self.to_markdown()}
        for name in ("results", "summary"):
            frame = getattr(self, name)
            if frame is not None:
                files[f"{name}.csv"], columns = write_frame(frame)
                content["frames"][name] = columns
        files["record.json"] = json.dumps(content, indent=1, ensure_ascii=False)
        files["definition.json"] = json.dumps(self.definition)
        target = os.path.realpath(path)
        partial = f"{target}.{uuid.uuid4().hex}.tmp"
        try:
            with zipfile.ZipFile(partial, "x", zipfile.ZIP_DEFLATED) as archive:
                for name, text in files.items():
                    archive.writestr(name, text)
            os.replace(partial, target)
        finally:
            if os.path.exists(partial):
                os.remove(partial)

    @classmethod
    def load(cls, path: str | os.PathLike) -> StudyRecord:
        """
        Loads a record from an archive (see `save`), without the code of the
        study. It runs no code of the archive, so archives of others are safe
        to load.

        Args:
            path (str | os.PathLike): The path of the file.

        Returns:
            StudyRecord: the record

        Raises:
            ValueError: if the file is not a record, or is one of a later
                version of TAT-C, whose format this one does not read.
        """
        try:
            with zipfile.ZipFile(path) as archive:
                names = set(archive.namelist())
                if not {"record.json", "definition.json"} <= names:
                    raise ValueError(f"{os.fspath(path)!r} is not a record of a study")
                content = json.loads(archive.read("record.json"))
                if content["format"] > _FORMAT:
                    raise ValueError(
                        f"the record has format {content['format']}, of a later "
                        + f"version of TAT-C ({content['versions'].get('tatc')}): "
                        + "update TAT-C to load it, or read the files in it"
                    )
                definition = json.loads(archive.read("definition.json"))
                frames = {
                    name: read_frame(archive.read(f"{name}.csv").decode(), columns)
                    for name, columns in content["frames"].items()
                }
        except zipfile.BadZipFile as error:
            raise ValueError(
                f"{os.fspath(path)!r} is not a record of a study"
            ) from error
        return cls(
            title=content["title"],
            notes=content["notes"],
            created=datetime.fromisoformat(content["created"]),
            settings=content["settings"],
            versions=content["versions"],
            definition=definition,
            **{
                name: _frame_of(
                    [decode_plain(row) for row in table["rows"]],
                    table["columns"],
                )
                for name, table in content["tables"].items()
            },
            **frames,
        )


def record_study(
    study: Study,
    criteria: Criteria | Objectives | None = None,
    results: pd.DataFrame | None = None,
    *,
    summary: pd.DataFrame | None = None,
    title: str = "",
    notes: str = "",
    units: Mapping[str, str] | None = None,
    sources: Mapping[str, str] | None = None,
    descriptions: Mapping[str, str] | None = None,
    catalog: Iterable[str] | Mapping[str, str | None] = (),
) -> StudyRecord:
    """
    Records a trade study, for those who review it and those who return to
    it: its objectives and requirements, the designs it finds efficient, and
    the decisions, uncertain parameters, and assumptions that these depend
    on, with their units and sources::

        record = record_study(
            study,
            criteria,
            results,
            title="Constellation trade",
            units={"altitude": "m", "cost": "M$"},
            sources={"plan.cost_model": "Cost review, 2026-11"},
        )
        print(record.to_markdown())
        record.save("trade.zip")  # and StudyRecord.load("trade.zip")

    The assumptions are what the study holds besides its decisions: the
    fixed values of its design space, its other arguments (such as the period
    of its observations and the cost model of its plan), and the values that
    its own functions refer to (such as the constants of the notebook, see
    `tatc.tradespace.inventory`). A value within another is named by its
    path, such as `plan.sizing.specific_impulse`. Numbers written in the code
    of a function are not listed, but the record has the code. TAT-C gives
    the units and descriptions of its own parameters, and marks its defaults;
    the study gives those of its own values, and the sources of any.

    The entries of the instrument and system catalog that the study uses are
    recorded with the validation tier of each configuration that it uses, and
    the source of each value. They are inferred, if the functions of the study
    look up entries of the catalog, by the identifiers, names, aliases, and
    references (such as `atms:swath_noaa_20`) in its design space (the options
    of its variables, and the branches of its choices), its scenarios, and its
    values and functions. Their configurations are inferred likewise, with the
    default. As a word may name something else, the `basis` of these rows is
    `inferred`: name the entries and their configurations in `catalog` to
    record just those of an entry, and name there others that the study uses,
    such as an instrument that is built before the study is defined, or those
    that the satellites of a system carry.

    A record finds what a study assumes in the values that it holds and in the
    code of its functions, which cannot show everything: not what a function
    computes the name of, or reads (such as from a file, a database, or the
    environment), nor the code and the constants of installed packages. Read
    the record before relying on it, and note what it leaves out in `notes`,
    or give it to the study as a value of its design space or a constant.

    Args:
        study (Study): The study.
        criteria (Criteria | Mapping[str | Statistic, str] | None): The
            criteria by which its designs are judged (whose requirements may
            have an `id` and a `source`, see `Requirement`), or a mapping of
            objectives to their directions.
        results (pandas.DataFrame | None): Its results (see `Study.run`).
        summary (pandas.DataFrame | None): The summary of its designs, such as
            that of a refinement or a confirmation, or `None` for that of the
            results by the criteria (see `summarize`), if both are given. The
            names of its index (such as `design`), if any, are kept as columns.
        title (str): A title.
        notes (str): Notes, such as the purpose of the study, and what was
            decided and why (Markdown is kept).
        units (Mapping[str, str] | None): The units of values and metrics, by
            name: decisions, uncertain parameters, and assumptions by their
            names in the record (such as `layout.walker.altitude`, or the name
            of a constant), and metrics by their columns in the results. The
            statistics of a metric (such as its quantile) have its units.
        sources (Mapping[str, str] | None): The sources of values and
            metrics, by name. The source of a value applies to the values
            within it that have none of their own, such as `plan.cost_model`.
        descriptions (Mapping[str, str] | None): Descriptions of values and
            metrics, by name.
        catalog (Iterable[str] | Mapping[str, str | None]): The identifiers
            (or names or aliases) of entries of the catalog that the
            study uses, or a mapping of each to the configuration that it
            uses (`None` for the default). A reference such as
            `atms:swath_noaa_20` gives both, and several those of an entry
            that is used in several configurations. Of an instrument and a
            system of the same identifier, a configuration names the one that
            has it.

    Returns:
        StudyRecord: the record

    Raises:
        KeyError: if the catalog has no entry or configuration of a name.
        TypeError: if the study is not a `Study`.
        ValueError: if units, sources, or descriptions name what the study
            does not have, or the results have designs or scenarios that it
            does not.
    """
    # pylint: disable=too-many-locals
    if not isinstance(study, Study):
        raise TypeError(f"a record is of a Study, not a {type(study).__name__}")
    if criteria is not None:
        criteria = Criteria.of(criteria)
    designs: list[Design] = []
    if results is not None:
        results = _without_index(results)
        designs = _designs_in(study, results)
    if summary is not None:
        summary = _without_index(summary)
    elif results is not None and criteria is not None:
        summary = summarize(results, criteria)
    paths = {path for design in designs for path in design.flat()}
    metrics = _get_metrics(results, paths, criteria)
    inventory = _take_inventory(study, [row["name"] for row in metrics])
    given: dict[str, dict[str, str]] = {
        "units": dict(units or {}),
        "source": dict(sources or {}),
        "description": dict(descriptions or {}),
    }
    frames = {
        "decisions": inventory.decisions,
        "uncertainties": inventory.uncertainties,
        "assumptions": inventory.assumptions,
        "metrics": metrics,
    }
    _annotate(frames, given)
    noted = {row["name"]: row for rows in frames.values() for row in rows}
    frames["scenarios"] = [
        {
            "scenario": scenario,
            "name": name,
            "value": inventory._text(value),  # pylint: disable=protected-access
            "units": noted.get(name, {}).get("units", ""),
        }
        for scenario, values in (study.scenarios or {}).items()
        # (one that gives no value is the study as its design space has it)
        for name, value in (values or {"": "no overrides"}).items()
    ]
    frames["catalog"] = _get_catalog(inventory, catalog)
    frames["functions"] = inventory.functions
    frames["objectives"], frames["requirements"] = _get_criteria(
        criteria, summary, noted
    )
    # (as it is loaded, so that a record and its file are alike)
    definition = json.loads(json.dumps(study.definition))
    return StudyRecord(
        title=title,
        notes=notes,
        created=datetime.now(timezone.utc).replace(microsecond=0),
        settings=_get_settings(study, definition, criteria, results),
        versions=_get_versions(),
        results=results,
        summary=summary,
        definition=definition,
        **{
            name: _frame_of(
                [[row.get(column, "") for column in columns] for row in frames[name]],
                columns,
            )
            for name, (_, columns) in _TABLES.items()
        },
    )


def _without_index(frame: pd.DataFrame) -> pd.DataFrame:
    """Gets a table whose rows are numbered, with the named levels of its index
    (such as its designs) as its first columns, unless it has them."""
    levels = {
        name: frame.index.get_level_values(i).array
        for i, name in enumerate(frame.index.names)
        if name is not None and name not in frame.columns
    }
    frame = frame.reset_index(drop=True)
    for i, (name, values) in enumerate(levels.items()):
        frame.insert(i, name, values)
    return frame


def _frame_of(rows: list[list[Any]], columns: Sequence[str]) -> pd.DataFrame:
    """
    Gets a table of a record, whose columns of values of several kinds (and
    of none) are of objects, as they are given.
    """
    frame = pd.DataFrame(rows, columns=list(columns), dtype=object)
    for column in frame.columns:
        if column == "default" or column.startswith("designs_"):
            values = frame[column].tolist()
            if values and all(isinstance(value, (bool, int)) for value in values):
                frame[column] = values
    return frame


def _designs_in(study: Study, results: pd.DataFrame) -> list[Design]:
    """
    Gets the designs of results (each once), which must be of the study's
    design space, as their scenarios must be of the study.

    Raises:
        ValueError: if they are not.
    """
    if "design" not in results.columns:
        raise ValueError("the results have no designs: give those of Study.run")
    try:
        designs = list(study.space.designs_of(results.drop_duplicates("design")))
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(
            f"the results are not of the designs of the study: {error}"
        ) from error
    scenarios = set(study.scenarios or {})
    found = (
        set(results["scenario"].dropna()) if "scenario" in results.columns else set()
    )
    if found - scenarios:
        raise ValueError(
            "the results have scenarios that the study does not: "
            + f"{sorted(found - scenarios)}"
        )
    return designs


def _take_inventory(study: Study, metrics: Iterable[str] = ()) -> Inventory:
    """
    Lists the values and functions that define a study: its design space, and
    its other arguments but its settings (which the record gives apart). The
    globals of the names of its `metrics` have others.
    """
    # pylint: disable=protected-access
    inventory = Inventory()
    inventory.add_space(study.space)
    settings = {"space", *study._settings()}
    arguments = {
        name: value
        for name, value in _get_arguments(study).items()
        if name not in settings and value is not None
    }
    inventory.reserve([*arguments, *metrics])
    inventory.leave(study)  # (which its own methods, if functions of it, hold)
    inventory.add_scenarios(study.scenarios or {})
    # the parts before the functions, whose globals they often are
    for functions in (False, True):
        for name, value in arguments.items():
            is_function = callable(value) and (
                not dataclasses.is_dataclass(value)
                or isinstance(value, type)
                or _is_own_class(type(value))
            )
            if is_function == functions:
                if is_function:
                    inventory.add_function(value, name)
                elif name in study.space.children:  # not the value of designs
                    inventory.add(f"study.{name}", value, "study")
                else:
                    inventory.add(name, value, name)
    if _is_own_class(type(study)):
        inventory.add_class(type(study), "study", made=False)
    return inventory


def _get_arguments(study: Study) -> dict[str, Any]:
    """
    Gets the arguments of a study, by name, or, of a class of study that does
    not give them (see `Study.replace`), its functions and other public
    attributes.
    """
    # pylint: disable=protected-access
    try:
        return study._arguments()
    except TypeError:
        return {name: value for name, value in vars(study).items() if name[:1] != "_"}


def _get_metrics(
    results: pd.DataFrame | None, paths: set[str], criteria: Criteria | None
) -> list[dict[str, Any]]:
    """
    Gets a row for each metric: the columns of the results that are neither
    of their status nor values of the designs (by their `paths`), and those
    that the criteria name.
    """
    names: list[str] = []
    if criteria is not None:
        names += [name for name in criteria.metrics if name not in STATUS_COLUMNS]
    if results is not None:
        names += [
            str(column)
            for column in results.columns
            if column not in {*STATUS_COLUMNS, *paths, "description"}
        ]
    return [{"name": name} for name in dict.fromkeys(names)]


def _annotate(
    frames: Mapping[str, list[dict[str, Any]]], given: Mapping[str, dict[str, str]]
) -> None:
    """
    Adds the units, sources, and descriptions given, by name, to the rows of
    values and metrics: a source also to those of the values within the one
    it names (such as `plan.cost_model.launch` of `plan.cost_model`).

    Raises:
        ValueError: if a name is not of a value or a metric.
    """
    rows = [row for table in frames.values() for row in table]
    names = [row["name"] for row in rows]
    parents = {parent for name in names for parent in _parents_of(name)}
    for note in _NOTES:
        known = {*names, *parents} if note == "source" else set(names)
        unknown = [name for name in given[note] if name not in known]
        if unknown:
            raise ValueError(
                f"{'sources' if note == 'source' else note} of names that the "
                + "record does not have: "
                + ", ".join(named(name, sorted(known)) for name in unknown)
            )
        for row in rows:
            row.setdefault(note, "")
            # (notes of the decisions of any item are also of those of each, that
            # criteria may name as metrics)
            holders = [row["name"], generic_path(row["name"])]
            if note == "source":
                holders += [parent for name in holders for parent in _parents_of(name)]
            for name in holders:
                if name in given[note]:
                    row[note] = given[note][name]
                    break


def _parents_of(name: str) -> list[str]:
    """
    Gets the paths of the values that a value is within, the closest first,
    such as `a.b[0]`, `a.b`, and `a` of `a.b[0].c`.
    """
    parents = []
    depth = 0
    quote = ""  # (that of a key, whose text may have any of these characters)
    skip = False
    for i, character in enumerate(name):
        if skip:
            skip = False
        elif quote:
            skip = character == "\\"
            quote = "" if character == quote else quote
        elif depth and character in "'\"":
            quote = character
        elif character == "[":
            if depth == 0 and i:
                parents.append(name[:i])
            depth += 1
        elif character == "]":
            depth -= 1
        elif character == "." and depth == 0 and i:
            parents.append(name[:i])
    return parents[::-1]


def _get_criteria(
    criteria: Criteria | None,
    summary: pd.DataFrame | None,
    noted: Mapping[str, Mapping[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """
    Gets a row for each objective and each requirement of criteria, with the
    units and source of its metric (or the requirement's own source), and how
    many designs of the summary meet each requirement.
    """
    if criteria is None:
        return [], []
    designs = pd.Series(dtype=object)
    if summary is not None:
        designs = summary["design"] if "design" in summary else summary.index
        designs = pd.Series(np.asarray(designs, dtype=object))

    def describe(name: str) -> dict[str, Any]:
        statistic = criteria.statistic_of(name)
        metrics = [noted[c] for c in statistic.columns if c in noted]
        # of a probability, or of a utility of metrics, no metric's units
        single = (
            len(metrics) == 1
            and isinstance(statistic, _OF_UNITS)
            and isinstance(statistic.column, str)
        )
        return {
            "definition": (
                f"mean of {name}" if statistic == Mean(name) else repr(statistic)
            ),
            "units": metrics[0]["units"] if single else "",
            "source": "; ".join(
                dict.fromkeys(m["source"] for m in metrics if m["source"])
            ),
        }

    objectives = [
        {
            "name": name,
            "direction": {"min": "minimize", "max": "maximize"}[direction],
            "tolerance": criteria.tolerances.get(name, ""),
            **describe(name),
        }
        for name, direction in criteria.objectives.items()
    ]
    requirements = []
    for requirement in criteria.requirements:
        described = describe(requirement.name)
        if requirement.source is not None:
            described["source"] = requirement.source
        row = {
            "id": requirement.id or "",
            # (with every digit of its value, unlike its text)
            "requirement": f"{requirement.name} {requirement.operator} "
            + number_text(requirement.value),
            "statistic": requirement.name,
            **described,
        }
        if summary is not None and requirement.name in summary.columns:
            values = summary[requirement.name].to_numpy(dtype=float)
            # (a design has a row for each group in which it is judged)
            judged = ~np.isnan(values)
            met = pd.Series(requirement.met(values)[judged])
            met = met.groupby(designs[judged].to_numpy()).all()
            row["designs_meeting"] = int(met.sum())
            row["designs_judged"] = len(met)
        requirements.append(row)
    return objectives, requirements


_OF_UNITS = (Mean, Quantile, Minimum, Maximum, StandardDeviation)
"""The statistics that have the units of their metric."""


def _get_catalog(
    inventory: Inventory, catalog: Iterable[str] | Mapping[str, str | None]
) -> list[dict[str, Any]]:
    """
    Gets a row for each value of the entries of the catalog that a study uses
    (see `record_study`), with its source (or a row for a configuration whose
    values have none).

    Raises:
        KeyError: if the catalog has no entry of a name, or no entry of the
            name has a configuration.
    """
    texts = {text.casefold() for text in inventory.texts}
    entries = _infer_entries(inventory, texts)
    chosen: dict[tuple[str, str], list[str]] = {}  # configurations, if given
    given = catalog if isinstance(catalog, Mapping) else dict.fromkeys(catalog)
    for text, configuration in given.items():
        name, _, reference = text.partition(":")
        if reference and configuration not in (None, reference):
            raise ValueError(f"two configurations of {text!r}: {configuration!r}")
        configuration = configuration or reference or None
        found = []
        for get in (get_entry, get_system):
            try:
                found.append(get(name))
            except KeyError:
                continue
        if not found:
            raise KeyError(f"the catalog has no instrument or system {name!r}")
        # (an instrument and a system may have the same name)
        having = [
            (entry, key)
            for entry in found
            if (key := _select(entry, configuration)) is not None
        ]
        if not having:
            known = [key for entry in found for key in entry.configurations]
            raise KeyError(f"no configuration {configuration!r} of {name!r}: {known}")
        for entry, key in having:
            entries.setdefault((kind_of(entry), entry.id), entry)
            keys = chosen.setdefault((kind_of(entry), entry.id), [])
            if key not in keys:
                keys.append(key)
    rows = []
    for (kind, _), entry in entries.items():
        if (kind, entry.id) in chosen:
            used, basis = chosen[kind, entry.id], "given"
        else:
            used, basis = _infer_configurations(entry, texts), "inferred"
        members = _spacecraft_in(entry, texts) or getattr(entry, "spacecraft", ())
        validations = entry.validation.configurations
        for key in used:
            common = {
                "id": entry.id,
                "name": entry.name,
                "kind": kind,
                "configuration": key,
                "basis": basis,
                "tier": validations[key].tier.value,
            }
            sources = dict.fromkeys(
                [
                    *_provenance_in(entry.configurations[key], members),
                    *(
                        (f"{member.id} {name}", origin, source)
                        for member in members
                        for name, origin, source in _provenance_in(member)
                    ),
                ]
            )
            rows += [
                {**common, "value": value, "origin": origin, "source": source}
                for value, origin, source in sources
            ] or [common]
    return rows


def _infer_entries(
    inventory: Inventory, texts: set[str]
) -> dict[tuple[str, str], InstrumentEntry | SystemEntry]:
    """
    Gets the entries of the catalog that a study holds, and those named among
    its texts, by kind and identifier, if its functions look up entries of the
    kind. A system may be built with instruments (its payload), so those named
    are of a study that looks up systems too, but by names that are not also
    of a system.
    """
    entries = dict(inventory.entries)
    kinds = inventory.catalog_kinds
    found = {}
    if "system" in kinds:
        systems = map(get_system, get_system_ids())
        found = {
            ("system", entry.id): entry
            for entry in systems
            if _is_named(entry, texts) or _spacecraft_in(entry, texts)
        }
        if "instrument" not in kinds:
            texts = texts - {
                name
                for entry in found.values()
                for item in (entry, *getattr(entry, "spacecraft", ()))
                for name in _names_of(item)
            }
    if kinds:
        words = texts | {text.partition(":")[0] for text in texts}
        for entry in map(get_entry, get_entry_ids()):
            if _is_named(entry, words):
                entries.setdefault(("instrument", entry.id), entry)
    for key, system in found.items():
        entries.setdefault(key, system)
    return entries


def _infer_configurations(
    entry: InstrumentEntry | SystemEntry, texts: set[str]
) -> list[str]:
    """
    Gets the configurations of an entry that a study may use: those of its
    references among the texts (such as `atms:swath_noaa_20`), and, unless it
    has only references, the default and those named among the texts, by
    their identifiers or those of their variants (such as `swath`), for any
    platform, and for the platforms among the texts.
    """
    names = _names_of(entry)
    carriers: list[str | None] = [None]  # (platforms)
    if isinstance(entry, InstrumentEntry):
        carriers += [
            carrier
            for carrier in dict.fromkeys(
                name for c in entry.configurations.values() for name in c.platforms
            )
            if not texts.isdisjoint(_platform_names(carrier))
        ]
    references = [text.partition(":") for text in sorted(texts)]
    referred = [part for name, _, part in references if part and name in names]
    words: list[str | None] = [*referred]
    if not referred or names & texts:
        words = [None, *sorted(texts), *referred]
    found = [_select(entry, word, carrier) for word in words for carrier in carriers]
    return [key for key in dict.fromkeys(found) if key is not None] or [
        entry.default_configuration
    ]


def _select(
    entry: InstrumentEntry | SystemEntry,
    configuration: str | None,
    carrier: str | None = None,
) -> str | None:
    """
    Gets the identifier of a configuration of an entry of the catalog by its
    name (ignoring case, or of a variant of an instrument, for a platform if
    given), of its default by `None`, or `None` if it has none of the name.
    """
    keys = {key.casefold(): key for key in entry.configurations}
    if configuration is not None:
        configuration = keys.get(configuration.casefold(), configuration)
    if isinstance(entry, InstrumentEntry):
        try:
            return entry.select_configuration(configuration, platform=carrier)
        except ValueError:
            return None
    if configuration is None:
        return entry.default_configuration
    return configuration if configuration in entry.configurations else None


def _platform_names(carrier: str) -> set[str]:
    """Gets the names of a platform of an instrument, without case."""
    try:
        return _names_of(get_spacecraft(carrier)) | {carrier.casefold()}
    except KeyError:  # one that is not a spacecraft of the catalog
        return {carrier.casefold()}


def _names_of(entry: Any) -> set[str]:
    """Gets the names of an entry or a spacecraft of the catalog (its
    identifier, its name, and its aliases), without case."""
    names = (entry.id, entry.name, *getattr(entry, "aliases", ()))
    return {name.casefold() for name in names}


def _is_named(entry: Any, texts: set[str]) -> bool:
    """Whether an entry or a spacecraft of the catalog is named (by its
    identifier, its name, or an alias, ignoring case) among texts."""
    return not texts.isdisjoint(_names_of(entry))


def _spacecraft_in(entry: InstrumentEntry | SystemEntry, texts: set[str]) -> list[Any]:
    """Gets the spacecraft of a system that are named among texts."""
    members = getattr(entry, "spacecraft", ())
    return [member for member in members if _is_named(member, texts)]


def _provenance_in(
    value: Any, members: Sequence[Any] = ()
) -> Iterator[tuple[str, str, str]]:
    """
    Gets the name, origin, and source of each value within a part of an entry
    of the catalog that has a provenance, which that of a system may give for
    each spacecraft (only those of the `members` used).
    """
    if isinstance(value, Mapping):
        items: Iterable[Any] = value.values()
    elif isinstance(value, (list, tuple)):
        items = value
    elif isinstance(value, BaseModel):
        for name, origin in (getattr(value, "provenance", None) or {}).items():
            if not isinstance(origin, Mapping):
                yield name, origin.kind, origin.source
            elif any(name == member.id for member in members):
                for part, source in origin.items():
                    yield f"{name} {part}", source.kind, source.source
        items = [
            getattr(value, name)
            for name in type(value).model_fields
            if name != "provenance"
        ]
    else:
        return
    for item in items:
        yield from _provenance_in(item, members)


def _get_settings(
    study: Study,
    definition: dict,
    criteria: Criteria | None,
    results: pd.DataFrame | None,
) -> dict[str, Any]:
    """Gets the settings of a study, and the numbers of its results."""
    settings: dict[str, Any] = {
        "study": type(study).__name__,
        "fingerprint": _fingerprint_of(definition),
        # (which may be numpy's, that JSON does not hold)
        "replicates": int(study.replicates),
        "seed": int(study.seed),
        "common_random_numbers": bool(study.common_random_numbers),
    }
    if criteria is not None and criteria.by:
        settings["judged_by"] = list(criteria.by)
    if criteria is not None and criteria.across is not None:
        across = criteria.across
        settings["judged_across"] = f"{across.column}, by the {across.rule}"
        if across.rules:
            settings["judged_across_rules"] = dict(across.rules)
        if across.weights is not None:
            settings["judged_across_weights"] = {
                str(group): float(weight) for group, weight in across.weights.items()
            }
    if results is not None:
        evaluations = results.drop_duplicates(
            [c for c in ("design", "replicate", "scenario") if c in results.columns]
        )
        settings["designs_evaluated"] = int(results["design"].nunique())
        settings["evaluations"] = len(evaluations)
        if "feasible" in evaluations.columns:
            feasible = evaluations["feasible"].astype(bool)
            settings["infeasible_evaluations"] = int((~feasible).sum())
    return settings


def _get_versions() -> dict[str, str]:
    """
    Gets the versions of Python, TAT-C, and the packages that TAT-C requires
    (and those of its options that are installed).
    """
    # (of TAT-C by its code, as the metadata of an editable installation are those
    # of when it was installed)
    versions = {"python": platform.python_version(), "tatc": __version__}
    for name in _get_required():
        try:
            versions[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            continue
    return versions


def _get_required() -> list[str]:
    """Gets the names of the packages that TAT-C requires, and of those of
    its options that a trade study may use."""
    try:
        required = importlib.metadata.requires("tatc") or []
    except importlib.metadata.PackageNotFoundError:
        return []
    names = set()
    for text in required:
        extra = re.search(r"extra\s*==\s*['\"]([\w-]+)['\"]", text)
        if extra is None or extra[1] in _EXTRAS:
            names.add(re.split(r"[^\w.-]", text.strip(), maxsplit=1)[0])
    return sorted(names, key=str.casefold)


_EXTRAS = ("tradespace",)
"""The options of TAT-C whose packages may compute the results of a study."""


def _missing(value: Any) -> Any:
    """Gets `None` for a missing value of a table."""
    return None if value is None or value is pd.NaT or value is pd.NA else value


# tables as text


def _section(title: str, frame: pd.DataFrame) -> list[str]:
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
    return [f"## {title}", "", *_table(frame.rename(columns=titles))]


def _table(frame: pd.DataFrame, digits: Sequence[int] | None = None) -> list[str]:
    """Writes a table in Markdown, with the numbers of each column to some
    digits, or else in full."""
    digits = digits or [0] * frame.shape[1]
    rows = [[_cell(column) for column in frame.columns], ["---"] * frame.shape[1]] + [
        [_cell(value, count) for value, count in zip(row, digits)]
        for row in frame.astype(object).itertuples(index=False, name=None)
    ]
    return ["| " + " | ".join(row) + " |" for row in rows] + [""]


def _cell(value: Any, digits: int = 0) -> str:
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
        return ", ".join(f"{_cell(k)}: {_cell(item)}" for k, item in value.items())
    if isinstance(value, (list, tuple)):
        return ", ".join(map(_cell, value))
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
