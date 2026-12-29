"""
Unit tests for tatc.tradespace.record and tatc.tradespace.inventory.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=missing-function-docstring, protected-access

import csv
import dataclasses
import functools
import io
import json
import tempfile
import unittest
import warnings
import zipfile
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from tatc import catalog
from tatc.schemas import Instrument
from tatc.sizing import SpacecraftSizing
from tatc.tradespace import (
    Across,
    Categorical,
    Choice,
    CostModel,
    Criteria,
    DeploymentSchedule,
    Derived,
    DesignSpace,
    Infeasible,
    Integer,
    MissionPlan,
    Observations,
    ObservationStudy,
    Probability,
    Quantile,
    Real,
    Repeat,
    Requirement,
    SatelliteCost,
    Study,
    StudyRecord,
    Subset,
    Targets,
    Uncertain,
    build_constellation,
    planes_space,
    record_study,
    summarize,
)
from tatc.tradespace.archives import read_frame, write_frame
from tatc.tradespace.inventory import Inventory, _arguments_in, _units_in
from tatc.tradespace.record import _escape, _parents_of

START = datetime(2026, 7, 1, tzinfo=timezone.utc)
SCALE = 2.5
WEIGHTS = {"low": 1, "high": [1, 2, 3]}
SAMPLES = np.arange(40.0)
UNUSED = "nothing refers to this"


@dataclasses.dataclass(frozen=True)
class Link:
    """
    A link.

    Args:
        rate (float): The rate (bits per second). It is fixed.
        margin (float): The margin
            (dB), over two lines.
        folder (str): Where it is kept.
    """

    rate: float
    margin: float = 3.0
    folder: str = dataclasses.field(default="here", metadata={"fingerprint": False})


LINK = Link(1e6)


@dataclasses.dataclass(frozen=True)
class Radio:
    """A radio."""

    power: float
    link: Link = Link(9.0)


class Gain:
    """
    A gain.

    Args:
        factor (float): The factor (dB).
    """

    def __init__(self, factor):
        self.factor = factor
        self._hidden = "hidden"

    def __call__(self, value):
        return value * self.factor


GAIN = Gain(4.0)


def scaled(value):
    """Scales a value. More is said here."""
    return value * SCALE


def build(d):
    """Builds a design."""
    if d.n == 3 and d.altitude == 500e3:
        raise Infeasible("too low")
    return d.n


def evaluate(n, offset=0.5):
    """Evaluates a design."""
    return {
        "score": scaled(n) + offset + WEIGHTS["low"] + SAMPLES[0] + LINK.rate * 0,
        "gain": GAIN(n),
    }


SPACE = DesignSpace(
    n=Integer(1, 3),
    altitude=Real(400e3, 600e3, step=100e3),
    limit=12.0,
    phase=Uncertain.uniform(0, 360),
    double=Derived(lambda d: d.n * 2),
    constraints=[lambda d: d.n - 5],
)


def make_study(**options):
    return Study(SPACE, build, evaluate, replicates=2, **options)


CRITERIA = Criteria(
    {"score": "max", Quantile("gain", 0.9): "min"},
    requirements=[
        Requirement("score", ">=", 5, id="R-1", source="Charter, section 2"),
        Requirement(Probability("gain", ">", 4), ">=", 0.5),
    ],
    tolerances={"score": "5%"},
)


def by_name(frame):
    return frame.set_index("name")


class TestRequirementNotes(unittest.TestCase):
    """The identifier and the source of a requirement."""

    def test_do_not_change_it(self):
        noted = Requirement("cost", "<=", 5, id="R-1", source="Charter")
        plain = Requirement("cost", "<=", 5)
        self.assertEqual(noted, plain)
        self.assertEqual(str(noted), str(plain))
        self.assertEqual((plain.id, plain.source), (None, None))

    def test_do_not_change_fingerprints(self):
        def study_of(requirement):
            def score(n):
                return {"score": float(requirement.met(np.array([n]))[0])}

            return Study(SPACE, build, score)

        self.assertEqual(
            study_of(Requirement("a", "<=", 5)).fingerprint,
            study_of(Requirement("a", "<=", 5, id="1", source="b")).fingerprint,
        )


class TestInventory(unittest.TestCase):
    """The values and functions of a study."""

    def test_nodes(self):
        inventory = Inventory()
        inventory.add_space(
            DesignSpace(
                kind=Choice(a=DesignSpace(x=Integer(0, 4, step=2)), b=DesignSpace()),
                orbits=Repeat(
                    DesignSpace(y=Real(1, 100, log=True), w=5), count=Integer(1, 2)
                ),
                fixed=Repeat(DesignSpace(y=Real(0, 1)), count=2),
                sites=Subset(["p", "q", "r"], size=Integer(1, 2)),
                later=Integer(0, lambda d: 3),
                name=Categorical(["viirs", None]),
                seed=Uncertain(lambda rng: 1, nominal=7),
            )
        )
        found = {row["name"]: row for row in inventory.decisions}
        self.assertEqual(
            {name: (row["kind"], row["values"]) for name, row in found.items()},
            {
                "kind": ("choice", "a, b"),
                "kind.a.x": ("integer", "0 to 4 by 2"),
                "orbits.count": ("integer", "1 to 2 by 1"),
                "orbits[*].y": ("real", "1 to 100 (continuous, logarithmic)"),
                "fixed[*].y": ("real", "0 to 1 (continuous)"),
                "sites": ("subset", "1 to 2 of: p, q, r"),
                "later": ("integer", "0 to a function of the design by 1"),
                "name": ("categorical", "viirs, none"),
            },
        )
        fixed = {row["name"]: row["value"] for row in inventory.assumptions}
        self.assertEqual(fixed, {"orbits[*].w": 5, "fixed.count": 2})
        self.assertEqual(inventory.uncertainties[0]["nominal"], 7)
        roles = {row["role"] for row in inventory.functions}
        self.assertEqual(roles, {"high of later", "distribution of seed"})
        self.assertTrue({"viirs", "p", "q", "r"} <= inventory.texts)

    def test_values_of_functions(self):
        inventory = Inventory()
        inventory.add_function(evaluate, "evaluate")
        values = {row["name"]: row for row in inventory.assumptions}
        self.assertEqual(
            {name: row["value"] for name, row in values.items()},
            {
                "evaluate.offset": 0.5,
                "SCALE": 2.5,
                "WEIGHTS['low']": 1,
                "WEIGHTS['high']": "1, 2, 3",
                "SAMPLES": "40 values from 0 to 39",
                "LINK.rate": 1e6,
                "LINK.margin": 3.0,
                "GAIN.factor": 4.0,
            },
        )
        self.assertEqual(values["LINK.rate"]["units"], "bits per second")
        self.assertEqual(
            values["LINK.rate"]["description"], "The rate (bits per second)"
        )
        self.assertEqual(values["LINK.margin"]["units"], "dB")
        self.assertFalse(values["LINK.rate"]["default"])
        self.assertTrue(values["LINK.margin"]["default"])
        functions = {row["name"]: row for row in inventory.functions}
        self.assertEqual(set(functions), {"evaluate", "scaled", "Gain"})
        self.assertEqual(functions["scaled"]["role"], "used by evaluate")
        self.assertEqual(functions["scaled"]["description"], "Scales a value")
        self.assertTrue(functions["scaled"]["code"].startswith("def scaled(value):"))

    def test_functions_of_tatc_have_no_code(self):
        inventory = Inventory()
        inventory.add_function(functools.partial(summarize, spread=False), "metrics")
        (row,) = inventory.functions
        self.assertEqual((row["name"], row["code"]), ("summarize", ""))
        self.assertEqual(inventory.assumptions[0]["name"], "metrics.spread")

    def test_same_names_of_different_values(self):
        def first():
            return offset

        offset = 1

        def closing(offset):
            def second():
                return offset + first()

            return second

        inventory = Inventory()
        inventory.add_function(closing(2), "evaluate")
        inventory.add_function(closing(2), "evaluate")
        self.assertEqual(
            [(row["name"], row["value"]) for row in inventory.assumptions],
            [("offset", 1), ("second: offset", 2)],
        )

    def test_long_containers(self):
        inventory = Inventory()
        inventory.add("links", [Link(float(i)) for i in range(60)], "study")
        rows = inventory.assumptions
        self.assertEqual(len(rows), 2 * 50 + 1)
        self.assertEqual(
            rows[-1]["value"], "60 items, of which the first 50 are listed"
        )

    def test_data(self):
        inventory = Inventory()
        inventory.add("table", pd.DataFrame({"a": [1, 2]}), "study")
        inventory.add("file", Path("some") / "folder" / "data.nc", "study")
        inventory.add("numbers", tuple(range(20)), "study")
        inventory.add("nothing", (), "study")
        inventory.add("unused", None, "study")
        self.assertEqual(
            {row["name"]: row["value"] for row in inventory.assumptions},
            {
                "table": "table of 2 rows: a",
                "file": "data.nc",
                "numbers": "20 values from 0 to 19",
            },
        )

    def test_defaults_within_defaults(self):
        inventory = Inventory()
        inventory.add("given", Radio(1.0, Link(8.0)), "study")
        inventory.add("default", Radio(1.0), "study")
        defaults = {row["name"]: row["default"] for row in inventory.assumptions}
        self.assertFalse(defaults["given.link.rate"])
        self.assertFalse(defaults["default.power"])
        self.assertTrue(defaults["default.link.rate"])

    def test_units(self):
        self.assertEqual(
            _units_in("The width (see `a`), of the beam (degrees)."), "degrees"
        )
        self.assertEqual(_units_in("The mass (kg, at launch)."), "kg")
        self.assertEqual(_units_in("The share (see `a`)."), "")
        self.assertEqual(
            _arguments_in(Link)["margin"], "The margin (dB), over two lines."
        )


class TestRecord(unittest.TestCase):
    """The tables of a record."""

    @classmethod
    def setUpClass(cls):
        cls.study = make_study()
        cls.results = cls.study.run()
        cls.record = record_study(
            cls.study,
            CRITERIA,
            cls.results,
            title="A trade",
            notes="Why it was made.",
            units={
                "score": "points",
                "gain": "dB",
                "altitude": "m",
                "SCALE": "points",
            },
            sources={"LINK": "Data sheet", "LINK.margin": "Review", "score": "Users"},
            descriptions={"n": "Satellites", "score": "How good it is"},
        )

    def test_criteria(self):
        objectives = by_name(self.record.objectives)
        self.assertEqual(list(objectives.index), ["score", "gain p90"])
        self.assertEqual(list(objectives.direction), ["maximize", "minimize"])
        self.assertEqual(objectives.units["score"], "points")
        self.assertEqual(objectives.units["gain p90"], "dB")
        self.assertEqual(objectives.tolerance["score"], "5%")
        self.assertEqual(objectives.definition["gain p90"], "Quantile('gain', 0.9)")
        first, second = self.record.requirements.itertuples()
        self.assertEqual(
            (first.id, first.requirement, first.source),
            ("R-1", "score >= 5", "Charter, section 2"),
        )
        summary = summarize(self.results, CRITERIA)
        # (a design of three satellites at 500 km is infeasible)
        self.assertEqual((first.designs_meeting, first.designs_judged), (5, 8))
        self.assertEqual(first.designs_meeting, (summary.score >= 5).sum())
        self.assertEqual((second.id, second.units), ("", ""))  # of a probability

    def test_notes(self):
        decisions = by_name(self.record.decisions)
        self.assertEqual(decisions.units["altitude"], "m")
        self.assertEqual(decisions.description["n"], "Satellites")
        assumptions = by_name(self.record.assumptions)
        self.assertEqual(assumptions.source["LINK.rate"], "Data sheet")
        self.assertEqual(assumptions.source["LINK.margin"], "Review")
        self.assertEqual(assumptions.units["LINK.rate"], "bits per second")
        self.assertEqual(assumptions.value["limit"], 12.0)
        self.assertNotIn("UNUSED", assumptions.index)
        metrics = by_name(self.record.metrics)
        self.assertEqual(set(metrics.index), {"score", "gain"})
        self.assertEqual(metrics.description["score"], "How good it is")

    def test_unknown_names(self):
        for option in ("units", "sources", "descriptions"):
            with self.subTest(option=option):
                with self.assertRaisesRegex(ValueError, "scor.*did you mean 'score'"):
                    record_study(
                        self.study, CRITERIA, self.results, **{option: {"scor": "a"}}
                    )
        with self.assertRaisesRegex(ValueError, "LINK"):  # units of one value only
            record_study(self.study, units={"LINK": "m"})

    def test_settings(self):
        settings = self.record.settings
        self.assertEqual(settings["fingerprint"], self.study.fingerprint)
        self.assertEqual(settings["designs_evaluated"], 9)
        self.assertEqual(settings["evaluations"], 18)
        self.assertEqual(settings["infeasible_evaluations"], 2)
        self.assertEqual(settings["replicates"], 2)
        self.assertIn("numpy", self.record.versions)
        self.assertEqual(list(self.record.versions)[0], "python")

    def test_study_alone(self):
        record = record_study(self.study)
        self.assertIsNone(record.results)
        self.assertIsNone(record.summary)
        self.assertEqual(len(record.metrics), 0)
        text = record.to_markdown()
        self.assertIn("## Decisions", text)
        self.assertNotIn("## Requirements", text)
        self.assertNotIn("## Efficient designs", text)

    def test_summary_given(self):
        summary = summarize(self.results, CRITERIA)
        summary["pareto"] = False
        record = record_study(self.study, CRITERIA, self.results, summary=summary)
        self.assertIn("0 of the 8 designs judged are efficient", record.to_markdown())

    def test_errors(self):
        with self.assertRaisesRegex(TypeError, "a record is of a Study"):
            record_study(SPACE)
        others = Study(SPACE.extend(n=Integer(4, 5)), build, evaluate).run()
        with self.assertRaisesRegex(ValueError, "not of the designs of the study"):
            record_study(make_study(), CRITERIA, others.drop(columns="altitude"))
        with self.assertRaisesRegex(ValueError, "no designs"):
            record_study(self.study, CRITERIA, self.results.drop(columns="design"))

    def test_scenarios(self):
        study = make_study(scenarios={"low": {"limit": 1.0}, "high": {"limit": 20.0}})
        results = study.run()
        record = record_study(
            study,
            Criteria({"score": "max"}, across=Across("scenario", "worst")),
            results,
            units={"limit": "units"},
        )
        self.assertEqual(
            record.scenarios.to_numpy().tolist(),
            [["low", "limit", 1.0, "units"], ["high", "limit", 20.0, "units"]],
        )
        self.assertEqual(record.settings["judged_across"], "scenario, by the worst")
        with self.assertRaisesRegex(ValueError, "scenarios that the study does not"):
            record_study(self.study, None, results)
        grouped = Criteria({"score": "max"}, by="scenario")
        text = record_study(study, grouped, results).to_markdown()
        self.assertIn("efficient in their groups", text)
        self.assertIn("| scenario | design |", text)

    def test_differences(self):
        self.assertEqual(self.record.differences(make_study()), [])
        changed = make_study().replace(space=SPACE.extend(limit=13.0))
        self.assertEqual(
            self.record.differences(changed),
            ["space.children.limit.value: 12.0 -> 13.0"],
        )


class TestMissionRecord(unittest.TestCase):
    """The record of a study of observations and a mission."""

    def test_parts(self):
        space = DesignSpace(
            layout=planes_space(
                planes=Integer(1, 2),
                altitude=500e3,
                inclination=60,
            )
        )
        plan = MissionPlan(
            DeploymentSchedule(years=5),
            CostModel(SatelliteCost(development=40, first_unit=10)),
            sizing=SpacecraftSizing(payload_mass_fraction=0.3, specific_impulse=220),
        )

        def satellites(d):
            imager = Instrument(name="imager", field_of_regard=60)
            return build_constellation(d.layout, imager, epoch=START)

        study = ObservationStudy(
            space,
            satellites,
            Observations(
                Targets(pd.DataFrame({"a": [1]})),
                START,
                timedelta(days=1),
                directory="cache",
            ),
            len,
            plan=plan,
        )
        record = record_study(study, sources={"plan.cost_model": "Quote"})
        values = by_name(record.assumptions)
        self.assertEqual(values.value["plan.sizing.specific_impulse"], 220)
        self.assertEqual(values.units["plan.sizing.specific_impulse"], "seconds")
        self.assertFalse(values.default["plan.sizing.specific_impulse"])
        self.assertTrue(values.default["plan.sizing.drag_coefficient"])
        self.assertEqual(
            values.source["plan.cost_model.satellites.development"], "Quote"
        )
        self.assertEqual(values.source["plan.schedule.years"], "")
        self.assertEqual(values.value["observations.start"], START.isoformat())
        self.assertEqual(values.value["study.layout"], "layout")
        self.assertFalse([name for name in values.index if "directory" in name])
        roles = dict(zip(record.functions["role"], record.functions["name"]))
        self.assertEqual(roles["build"], "satellites")
        self.assertEqual(
            roles["observations.analysis"], "collect_platform_observations"
        )


class TestCatalogRecord(unittest.TestCase):
    """The entries of the catalog that a study uses."""

    def test_found_in_functions(self):
        def of_catalog(d):
            return catalog.get_entry(d.instrument)

        def of_system(d):
            from tatc.catalog import (  # pylint: disable=import-outside-toplevel
                get_spacecraft,
            )

            return get_spacecraft("noaa-20"), d

        space = DesignSpace(instrument=Categorical(["viirs", "gmi"]))
        record = record_study(Study(space, of_catalog, len))
        self.assertEqual(set(record.catalog["id"]), {"viirs", "gmi"})
        entry = catalog.get_entry("viirs")
        rows = record.catalog[record.catalog["id"] == "viirs"]
        self.assertEqual(set(rows.configuration), {entry.default_configuration})
        self.assertEqual(set(rows.tier), {"validated"})
        self.assertIn("field_of_regard", set(rows.value))
        self.assertTrue(rows.source.str.len().gt(0).all())
        # (without the catalog, the text names nothing in it)
        self.assertEqual(len(record_study(Study(space, lambda d: 1, len)).catalog), 0)
        rows = record_study(Study(space, of_system, len)).catalog
        self.assertIn("jpss", set(rows["id"]))
        values = set(rows[rows["id"] == "jpss"].value)
        self.assertIn("noaa-20 mean_altitude", values)
        self.assertFalse([value for value in values if value.startswith("noaa-21")])

    def test_given(self):
        study = make_study()
        rows = record_study(study, catalog=["atms"]).catalog
        self.assertEqual(set(rows["id"]), {"atms"})
        rows = record_study(study, catalog={"viirs": "zones_noaa_20"}).catalog
        self.assertEqual(set(rows.configuration), {"zones_noaa_20"})
        with self.assertRaisesRegex(KeyError, "no instrument or system 'atmz'"):
            record_study(study, catalog=["atmz"])
        with self.assertRaisesRegex(KeyError, "no configuration 'zone' of 'viirs'"):
            record_study(study, catalog={"viirs": "zone"})


class TestMarkdown(unittest.TestCase):
    """The record as a document."""

    @classmethod
    def setUpClass(cls):
        cls.study = make_study()
        cls.record = record_study(
            cls.study, CRITERIA, cls.study.run(), title="A trade", units={"score": "p"}
        )

    def test_document(self):
        text = self.record.to_markdown()
        self.assertTrue(text.startswith("# A trade\n"))
        self.assertIn("| R-1 | score >= 5 |", text)
        self.assertIn("| altitude | real | 400000 to 600000 by 100000 |", text)
        self.assertIn("score (p)", text)
        self.assertIn("```python\ndef scaled(value):", text)
        for line in text.split("```python")[0].splitlines():
            if line.startswith("|"):
                self.assertTrue(line.endswith(" |"))

    def test_efficient_designs(self):
        text = self.record.to_markdown()
        front = self.record.summary[self.record.summary.pareto]
        section = text.partition("## Efficient designs")[2].partition("## ")[0]
        self.assertIn(f"{len(front)} of the 8 designs judged are", section)
        rows = [line for line in section.splitlines() if line.startswith("| ")]
        self.assertEqual(len(rows), len(front) + 2)

    def test_options(self):
        text = self.record.to_markdown(defaults=False, functions=False)
        self.assertNotIn("LINK.margin", text)
        self.assertIn("1 other value is a default of TAT-C, not listed.", text)
        self.assertNotIn("```", text)
        self.assertEqual(self.record._repr_markdown_(), text)

    def test_escape(self):
        self.assertEqual(_escape("a|b_c"), r"a\|b_c")
        self.assertEqual(_escape("__main__"), r"\__main__")
        self.assertEqual(_escape("`a*b` * $5"), r"`a*b` \* \$5")
        self.assertEqual(_escape("a ` * b"), r"a \` \* b")

    def test_code_with_fences(self):
        record = dataclasses.replace(
            self.record,
            functions=self.record.functions.assign(code='"""\n```python\n"""'),
        )
        self.assertIn('````python\n"""\n```python\n"""\n````', record.to_markdown())


class TestArchive(unittest.TestCase):
    """The files of records."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name) / "study.zip"

    def test_round_trip(self):
        study = make_study()
        record = record_study(study, CRITERIA, study.run(), title="Étude", notes="a\nb")
        record.save(self.path)
        loaded = StudyRecord.load(self.path)
        for field in dataclasses.fields(StudyRecord):
            before, after = getattr(record, field.name), getattr(loaded, field.name)
            with self.subTest(field=field.name):
                if isinstance(before, pd.DataFrame):
                    pd.testing.assert_frame_equal(before, after)
                else:
                    self.assertEqual(before, after)
        self.assertEqual(loaded.to_markdown(), record.to_markdown())
        self.assertEqual(loaded.differences(study), [])
        with zipfile.ZipFile(self.path) as archive:
            self.assertEqual(
                set(archive.namelist()),
                {
                    "record.md",
                    "record.json",
                    "results.csv",
                    "summary.csv",
                    "definition.json",
                },
            )
            self.assertEqual(archive.read("record.md").decode(), record.to_markdown())
            table = pd.read_csv(io.BytesIO(archive.read("results.csv")))
        np.testing.assert_array_equal(table["score"], record.results["score"])

    def test_columns(self):
        times = pd.Series(
            pd.to_datetime(["2026-01-01T00:00:00.123456", None], format="ISO8601")
        )
        frame = pd.DataFrame(
            {
                "float": [0.1 + 0.2, np.nan],
                "integer": [2**60, -1],
                "nullable": pd.array([1, None], dtype="Int64"),
                "truth": [True, False],
                "maybe": pd.array([True, None], dtype="boolean"),
                "text": ['a,"b"\r\n', None],
                "digits": ["007", "1e3"],
                "blank": ["", "a"],
                "time": times,
                "aware": times.dt.tz_localize("UTC"),
                "duration": pd.Series([pd.Timedelta("1h1us"), pd.NaT]),
                "tuple": pd.Series([(1, "a"), ()], dtype=object),
                "mixed": pd.Series([1, "1"], dtype=object),
                "none": pd.Series([None, None], dtype=object),
            }
        )
        text, columns = write_frame(frame)
        columns = json.loads(json.dumps(columns))
        read = read_frame(text, columns)
        pd.testing.assert_frame_equal(read, frame)
        indexed = frame.set_index("digits")
        pd.testing.assert_frame_equal(read_frame(*write_frame(indexed)), indexed)
        empty = frame.iloc[:0]
        self.assertEqual(
            list(read_frame(*write_frame(empty)).columns), list(frame.columns)
        )
        self.assertEqual(next(csv.reader(io.StringIO(text)))[0], "float")

    def test_objects_without_pickles(self):
        frame = pd.DataFrame({"a": pd.Series([Link(1.0), {"$pickle": 1}])})
        text, columns = write_frame(frame)
        read = read_frame(text, columns)
        self.assertEqual(read["a"].tolist(), [repr(Link(1.0)), {"$pickle": 1}])

    def test_refuses_pickles(self):
        study = make_study()
        record_study(study).save(self.path)
        with zipfile.ZipFile(self.path) as archive:
            files = {name: archive.read(name) for name in archive.namelist()}
        content = json.loads(files["record.json"])
        content["tables"]["decisions"]["rows"][0][0] = {"$pickle": "gASVAA=="}
        files["record.json"] = json.dumps(content)
        with zipfile.ZipFile(self.path, "w") as archive:
            for name, text in files.items():
                archive.writestr(name, text)
        with self.assertRaisesRegex(ValueError, "pickled object"):
            StudyRecord.load(self.path)

    def test_other_files(self):
        self.path.write_text("not an archive", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "not a record"):
            StudyRecord.load(self.path)
        with zipfile.ZipFile(self.path, "w") as archive:
            archive.writestr("a.txt", "a")
        with self.assertRaisesRegex(ValueError, "not a record"):
            StudyRecord.load(self.path)
        content = {"format": 99, "versions": {"tatc": "9.0"}}
        with zipfile.ZipFile(self.path, "w") as archive:
            archive.writestr("record.json", json.dumps(content))
            archive.writestr("definition.json", "{}")
        with self.assertRaisesRegex(ValueError, r"later version of TAT-C \(9.0\)"):
            StudyRecord.load(self.path)

    def test_no_warnings(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            study = make_study()
            record_study(study, CRITERIA, study.run()).save(self.path)
            StudyRecord.load(self.path)


class TestPaths(unittest.TestCase):
    """The paths of values within others."""

    def test_parents(self):
        self.assertEqual(_parents_of("a.b[0].c"), ["a.b[0]", "a.b", "a"])
        self.assertEqual(_parents_of("a['x.y'].b"), ["a['x.y']", "a"])
        self.assertEqual(_parents_of("a"), [])


if __name__ == "__main__":
    unittest.main()
