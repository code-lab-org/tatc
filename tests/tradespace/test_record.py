"""
Unit tests for tatc.tradespace.record and tatc.tradespace.inventory.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=missing-function-docstring, protected-access

import contextlib
import csv
import dataclasses
import functools
import importlib
import importlib.util
import io
import json
import sys
import tempfile
import types
import unittest
import warnings
import zipfile
from datetime import datetime, timedelta, timezone
from enum import Enum
from pathlib import Path
from typing import NamedTuple
from unittest import mock

import numpy as np
import pandas as pd
import shapely
from pydantic import BaseModel, Field

from tatc import __version__, catalog
from tatc.schemas import Agility, Instrument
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
    Mean,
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
    Utility,
    build_constellation,
    planes_space,
    record_study,
    summarize,
)
from tatc.tradespace._fields import arguments_in
from tatc.tradespace._functions import class_source_of
from tatc.tradespace._markdown import _escape
from tatc.tradespace._texts import units_in
from tatc.tradespace.archives import read_frame, write_frame
from tatc.tradespace.inventory import Inventory
from tatc.tradespace.record import _parents_of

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


@dataclasses.dataclass(frozen=True)
class Scorer:
    """Scores a design."""

    weight: float

    def __call__(self, n):
        return {"score": n * self.weight * SCALE}


class Base:
    """A base."""

    START = 4

    @property
    def start(self):
        return self.START + scaled(0)


class Model(Base):
    """A model."""

    RATE = 9

    def run(self, n):
        assert UNUSED
        return n * self.RATE + self.start


class Slots:
    """An object without a dictionary."""

    __slots__ = ("rate", "_hidden")

    def __init__(self, rate):
        self.rate = rate


@dataclasses.dataclass
class Options:
    """Options."""

    values: list = dataclasses.field(default_factory=lambda: [7, 8])


class Filters(BaseModel):
    """Filters."""

    values: list = Field(default_factory=lambda: [9])


class Layout(NamedTuple):
    """A layout."""

    planes: int
    spares: int = 7


class Band(Enum):
    """A band."""

    LOW = 1
    HIGH = 2


class Filter(BaseModel):
    """A filter."""

    width: float = 1.5

    def scaled(self):
        return self.width * SCALE


class OwnSizing(SpacecraftSizing):
    """A sizing with a default of the study's own."""

    specific_impulse: float = 230


SIZING = SpacecraftSizing(payload_mass_fraction=0.3)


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
        self.assertFalse(values["LINK.margin"]["default"])  # (the study's own)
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

    def test_same_names_of_functions_of_the_same_name(self):
        def below(limit):
            return lambda d: d.n - limit

        inventory = Inventory()
        for limit in (5, 6, 7, 8, 7):
            inventory.add_function(below(limit), "constraint")
        self.assertEqual(
            [(row["name"], row["value"]) for row in inventory.assumptions],
            [
                ("limit", 5),
                ("<lambda>: limit", 6),
                ("<lambda>: limit (2)", 7),
                ("<lambda>: limit (3)", 8),
            ],
        )

    def test_defaults_that_partial_functions_replace(self):
        def values_of(*functions):
            inventory = Inventory()
            for function in functions:
                inventory.add_function(function, "evaluate")
            return [
                row["value"]
                for row in inventory.assumptions
                if row["name"] == "evaluate.offset"
            ]

        self.assertEqual(values_of(functools.partial(evaluate, offset=2)), [2])
        self.assertEqual(values_of(functools.partial(evaluate, 1, 2)), [])
        self.assertEqual(values_of(functools.partial(evaluate, 1)), [0.5])
        # (the function is also called without it)
        both = functools.partial(evaluate, offset=2), evaluate
        self.assertEqual(values_of(*both), [2, 0.5])

    def test_decorated_functions(self):
        def tripled(function):
            @functools.wraps(function)
            def wrapper(*args):
                return function(*args) * 3

            return wrapper

        @tripled
        def score(n):
            return n

        @contextlib.contextmanager
        def opened(n):
            yield n * SCALE

        inventory = Inventory()
        inventory.add_function(score, "evaluate")
        inventory.add_function(opened, "open")
        codes = {row["role"]: row["code"] for row in inventory.functions}
        self.assertIn("function(*args) * 3", codes["evaluate"])
        self.assertIn("def score(n):", codes["used by " + "score"])
        # (the wrapper of a decorator of an installed module is not the study's)
        self.assertIn("yield n * SCALE", codes["open"])
        self.assertEqual([r["name"] for r in inventory.assumptions], ["SCALE"])

    def test_labelled_distributions(self):
        def grow(rng):
            return rng.lognormal(0, SCALE)

        inventory = Inventory()
        inventory.add_space(
            DesignSpace(
                growth=Uncertain(grow, 1.0, "lognormal growth"),
                phase=Uncertain.uniform(0, 360),
            )
        )
        self.assertEqual(
            [row["distribution"] for row in inventory.uncertainties],
            ["lognormal growth", "uniform(0, 360)"],
        )
        (row,) = inventory.functions
        self.assertEqual((row["name"], row["role"]), ("grow", "distribution of growth"))
        self.assertEqual([r["name"] for r in inventory.assumptions], ["SCALE"])

    def test_callable_dataclasses(self):
        record = record_study(Study(SPACE, build, Scorer(5.0)))
        functions = {row.role: row for row in record.functions.itertuples()}
        self.assertEqual(functions["evaluate"].name, "Scorer")
        self.assertIn("self.weight * SCALE", functions["evaluate"].code)
        self.assertTrue(functions["evaluate"].code.startswith("@dataclasses"))
        values = by_name(record.assumptions).value
        self.assertEqual((values["evaluate.weight"], values["SCALE"]), (5.0, 2.5))

    def test_own_classes(self):
        def score(n):
            return Model().run(n)

        inventory = Inventory()
        inventory.add_function(score, "evaluate")
        functions = {row["name"]: row for row in inventory.functions}
        self.assertEqual(set(functions), {"score", "Model", "Base", "scaled"})
        self.assertEqual(functions["Model"]["role"], "used by score")
        self.assertEqual(functions["Model"]["description"], "A model")
        self.assertTrue(functions["Model"]["code"].startswith("class Model(Base):"))
        self.assertTrue(functions["Model"]["code"].endswith("self.start"))
        values = {row["name"]: row["value"] for row in inventory.assumptions}
        self.assertEqual(
            values, {"Model.RATE": 9, "Base.START": 4, "SCALE": 2.5, "UNUSED": UNUSED}
        )

    def test_own_classes_of_values(self):
        def score(n):
            return Link(n).margin

        inventory = Inventory()
        inventory.add("model", Model(), "study")
        inventory.add("link", LINK, "study")
        roles = {row["name"]: row["role"] for row in inventory.functions}
        self.assertEqual(roles["Model"], "class of model")
        self.assertNotIn("Link", roles)  # (which its fields describe)
        inventory.add_function(score, "evaluate")
        roles = {row["name"]: row["role"] for row in inventory.functions}
        self.assertEqual(roles["Link"], "used by score")
        values = {row["name"]: row["value"] for row in inventory.assumptions}
        self.assertEqual(values["Link.margin"], 3.0)

    def test_kinds_of_own_classes(self):
        def score(n):
            return Layout(n).planes * Band.LOW.value * Filter().width

        inventory = Inventory()
        inventory.add_function(score, "evaluate")
        values = {row["name"]: row["value"] for row in inventory.assumptions}
        self.assertEqual(
            values,
            {
                "Layout.spares": 7,
                "Band.LOW": 1,
                "Band.HIGH": 2,
                "Filter.width": 1.5,
                "SCALE": 2.5,
            },
        )

    def test_imports_of_functions(self):
        # pylint: disable=import-outside-toplevel, import-error
        def score(n):
            import record_helpers
            import record_package.gains as gains
            import record_package.losses
            from record_helpers import RATE, shifted as moved
            from record_package import gains as others
            from tatc.constants import EARTH_MEAN_RADIUS

            def inner():
                return moved(n) * RATE * others.LOW

            return (
                inner()
                + record_helpers.scaled(n)
                + gains.HIGH
                + record_package.losses.LOSS
                + EARTH_MEAN_RADIUS
            )

        with tempfile.TemporaryDirectory() as folder:
            package = Path(folder) / "record_package"
            package.mkdir()
            for path, text in (
                (
                    Path(folder) / "record_helpers.py",
                    "RATE = 3\nSHIFT = 4\nFACTOR = 5\nUNUSED = 6\n\n"
                    "def shifted(n):\n    return n + SHIFT\n\n"
                    "def scaled(n):\n    return n * FACTOR\n",
                ),
                (package / "__init__.py", ""),
                (package / "gains.py", "LOW = 7\nHIGH = 8\nUNUSED = 9\n"),
                (package / "losses.py", "LOSS = 10\nUNUSED = 11\n"),
            ):
                path.write_text(text, encoding="utf-8")
            with mock.patch.object(sys, "path", [folder, *sys.path]):
                self.addCleanup(
                    lambda: [
                        sys.modules.pop(name)
                        for name in list(sys.modules)
                        if name.startswith(("record_helpers", "record_package"))
                    ]
                )
                inventory = Inventory()
                inventory.add_function(score, "evaluate")
        values = {row["name"]: row["value"] for row in inventory.assumptions}
        radius = values.pop("EARTH_MEAN_RADIUS")
        self.assertGreater(radius, 6e6)
        self.assertEqual(
            values,
            {
                "RATE": 3,
                "SHIFT": 4,
                "FACTOR": 5,
                "others.LOW": 7,
                "gains.HIGH": 8,
                "record_package.losses.LOSS": 10,
            },
        )
        functions = {row["name"]: row for row in inventory.functions}
        self.assertEqual(set(functions), {"score", "shifted", "scaled"})
        self.assertIn("return n + SHIFT", functions["shifted"]["code"])

    def test_submodules_that_are_not_loaded(self):
        def score(n):
            # pylint: disable-next=import-outside-toplevel, import-error
            from record_other import helpers

            return helpers.scaled(n)

        with tempfile.TemporaryDirectory() as folder:
            package = Path(folder) / "record_other"
            package.mkdir()
            (package / "__init__.py").write_text("", encoding="utf-8")
            (package / "helpers.py").write_text(
                "FACTOR = 42.5\n\ndef scaled(n):\n    return n * FACTOR\n",
                encoding="utf-8",
            )
            with mock.patch.object(sys, "path", [folder, *sys.path]):
                with mock.patch.dict(sys.modules):
                    inventory = Inventory()
                    inventory.add_function(score, "evaluate")
        self.assertEqual(
            [(row["name"], row["value"]) for row in inventory.assumptions],
            [("FACTOR", 42.5)],
        )

    def test_objects_in_two_places(self):
        def score(n, up, down):
            return n * up.rate * down.rate

        pair = functools.partial(score, up=LINK, down=LINK)
        sources = {"evaluate.down": "Memo"}
        record = record_study(Study(SPACE, build, pair), sources=sources)
        values = by_name(record.assumptions)
        self.assertEqual(values.value["evaluate.up.rate"], 1e6)
        self.assertEqual(values.value["evaluate.down"], "same as evaluate.up")
        self.assertEqual(values.source["evaluate.down"], "Memo")

    def test_globals_with_names_of_the_study(self):
        limit, score, unique = 3, 4, 5
        plan = Link(6.0)

        def evaluate_with(n):
            return {"score": n * limit * score * unique * plan.rate}

        space = DesignSpace(n=Integer(1, 2), limit=Real(1, 5, step=1))
        study = Study(space, build, evaluate_with)
        notes = {"limit": "km", "score": "points"}
        record = record_study(study, {"score": "max"}, units=notes)
        values = by_name(record.assumptions)
        self.assertEqual(
            dict(values.value),
            {
                "evaluate_with: limit": 3,
                "evaluate_with: score": 4,
                "unique": 5,
                "plan.rate": 6.0,
                "plan.margin": 3.0,
            },
        )
        self.assertEqual(values.units["evaluate_with: limit"], "")
        self.assertEqual(by_name(record.decisions).units["limit"], "km")
        self.assertEqual(by_name(record.metrics).units["score"], "points")

    def test_values_by_their_text(self):
        inventory = Inventory()
        for name, value in {
            "range": range(1, 5),
            "bytes": b"ab",
            "complex": 1 + 2j,
            "zone": timezone.utc,
            "slots": Slots(4),
            "object": object(),
            "list": [],
            "map": {},
            "nothing": None,
            "within": {"empty": (), "none": None},
            "array": np.array([0.1234567891, *range(20)]),
        }.items():
            inventory.add(name, value, "functions")
        self.assertEqual(
            {row["name"]: row["value"] for row in inventory.assumptions},
            {
                "range": "range(1, 5)",
                "bytes": "b'ab'",
                "complex": "(1+2j)",
                "zone": "datetime.timezone.utc",
                "slots.rate": 4,
                "object": "object",
                "list": "empty",
                "map": "empty",
                "nothing": "none",
                "within['empty']": "empty",
                "within['none']": "none",
                "array": "21 values from 0 to 19",
            },
        )

    def test_modules_of_the_same_package(self):
        with tempfile.TemporaryDirectory() as folder:
            package = Path(folder) / "record_relative"
            package.mkdir()
            for name, text in (
                ("__init__", ""),
                ("rates", "RATE = 6.5\nUNUSED = 1\n"),
                (
                    "scores",
                    "def score(n):\n    from . import rates\n\n"
                    "    return n * rates.RATE\n",
                ),
            ):
                (package / f"{name}.py").write_text(text, encoding="utf-8")
            with mock.patch.object(sys, "path", [folder, *sys.path]):
                with mock.patch.dict(sys.modules):
                    scores = importlib.import_module("record_relative.scores")
                    inventory = Inventory()
                    inventory.add_function(scores.score, "evaluate")
        self.assertEqual(
            [(row["name"], row["value"]) for row in inventory.assumptions],
            [("rates.RATE", 6.5)],
        )

    def test_values_of_options(self):
        def doubled(n):
            return n * 2

        imagers = [
            Instrument(
                name="imager", field_of_regard=60, min_access_time=timedelta(seconds=t)
            )
            for t in (1, 2)
        ]
        inventory = Inventory()
        inventory.add_space(
            DesignSpace(
                rule=Categorical([scaled, doubled]),
                imager=Categorical(imagers),
                unsure=Uncertain.choice([LINK, None, "a"]),
            )
        )
        self.assertEqual(
            [row["name"] for row in inventory.functions], ["scaled", "doubled"]
        )
        values = {row["name"]: row["value"] for row in inventory.assumptions}
        self.assertEqual(values["SCALE"], SCALE)
        self.assertEqual(values["unsure.options[0].rate"], LINK.rate)
        times = [values[f"imager.options[{i}].min_access_time"] for i in (0, 1)]
        self.assertNotEqual(*times)

    def test_defaults_that_own_classes_inherit(self):
        def score(n):
            return OwnSizing(payload_mass_fraction=0.3).specific_impulse * n

        rows = by_name(record_study(Study(SPACE, build, score)).assumptions)
        self.assertFalse(rows.default["OwnSizing.specific_impulse"])
        self.assertTrue(rows.default["OwnSizing.drag_coefficient"])
        self.assertTrue(rows.description["OwnSizing.drag_coefficient"])

    def test_options_that_are_objects(self):
        inventory = Inventory()
        entry = catalog.get_entry("viirs")
        inventory.add_space(
            DesignSpace(option=Categorical([entry, LINK, scaled, None, 1.5]))
        )
        self.assertEqual(
            inventory.decisions[0]["values"],
            f"catalog entry viirs, {LINK!r}, scaled, none, 1.5",
        )

    def test_defaults_by_factories(self):
        def score(n):
            return Options().values[0] * Filters().values[0] * n

        inventory = Inventory()
        inventory.add_function(score, "evaluate")
        self.assertEqual(
            {row["name"]: row["value"] for row in inventory.assumptions},
            {"Options.values": "7, 8", "Filters.values": "9"},
        )

    def test_classes_of_notebooks(self):
        cells = [
            "",
            "@dataclass\nclass Rate:\n    low: int = 1\n",
            "class Rate(:",
            "import dataclasses\n\n"
            "@dataclasses.dataclass\nclass Rate:\n    low: int = 2\n\nx = 1",
            "print(Rate)",
        ]
        names = {"__name__": "__main__", "_ih": cells}
        exec(cells[3], names)  # pylint: disable=exec-used
        notebook = types.ModuleType("__main__")
        vars(notebook).update(names)
        kind = names["Rate"]
        with mock.patch.dict(sys.modules, {"__main__": notebook}):
            self.assertEqual(
                class_source_of(kind),
                "@dataclasses.dataclass\nclass Rate:\n    low: int = 2",
            )
            notebook.Rate = None  # (the cells may define another)
            self.assertEqual(class_source_of(kind), "")

    def test_classes_as_functions(self):
        record = record_study(Study(SPACE, Link, len))
        functions = {row.role: row for row in record.functions.itertuples()}
        self.assertEqual(functions["build"].name, "Link")
        self.assertIn("rate: float", functions["build"].code)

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
        inventory.add("given", SIZING, "study", default=True)
        inventory.add("sizing", OwnSizing(payload_mass_fraction=0.3), "study")
        inventory.add("radio", Radio(1.0), "study")
        defaults = {row["name"]: row["default"] for row in inventory.assumptions}
        self.assertTrue(defaults["given.payload_mass_fraction"])
        self.assertFalse(defaults["sizing.payload_mass_fraction"])
        self.assertTrue(defaults["sizing.drag_coefficient"])  # (inherited)
        self.assertFalse(defaults["sizing.specific_impulse"])  # (its own)
        # those of the study's own classes are not of TAT-C
        self.assertFalse(defaults["radio.power"])
        self.assertFalse(defaults["radio.link.rate"])

    def test_units(self):
        self.assertEqual(
            units_in("The width (see `a`), of the beam (degrees)."), "degrees"
        )
        self.assertEqual(units_in("The mass (kg, at launch)."), "kg")
        self.assertEqual(units_in("The share (see `a`)."), "")
        for text, units in (
            ("meters above the mean radius", "meters"),
            ("degrees per second", "degrees per second"),
            ("degrees per second squared", "degrees per second squared"),
            ("degrees per second about an axis", "degrees per second"),
            ("meters per second", "meters per second"),
            ("meters per hour", ""),
            ("seconds squared", ""),
        ):
            with self.subTest(text=text):
                self.assertEqual(units_in(f"A value ({text})."), units)
        inventory = Inventory()
        inventory.add("agility", Agility(max_rate=1, max_acceleration=2), "study")
        found = {row["name"]: row["units"] for row in inventory.assumptions}
        self.assertEqual(found["agility.max_rate"], "degrees per second")
        self.assertEqual(
            found["agility.max_acceleration"], "degrees per second squared"
        )
        self.assertEqual(
            arguments_in(Link)["margin"], "The margin (dB), over two lines."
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
        baseline = make_study(scenarios={"baseline": {}, "low": {"limit": 1.0}})
        self.assertEqual(
            record_study(baseline).scenarios.to_numpy().tolist(),
            [["baseline", "", "no overrides", ""], ["low", "limit", 1.0, ""]],
        )
        self.assertEqual(record.settings["judged_across"], "scenario, by the worst")
        with self.assertRaisesRegex(ValueError, "scenarios that the study does not"):
            record_study(self.study, None, results)
        grouped = Criteria({"score": "max"}, by="scenario")
        text = record_study(study, grouped, results).to_markdown()
        self.assertIn(
            "2 of the 8 designs judged are efficient in one or more of their groups.",
            text,
        )
        self.assertIn("| scenario | design |", text)
        self.assertNotIn("A design meets a requirement", text)  # (there is none)

    def test_functions_of_scenarios(self):
        def halved(n):
            return n / 2

        study = Study(
            SPACE.extend(rule=scaled),
            build,
            evaluate,
            scenarios={"half": {"rule": halved, "limit": 3}},
        )
        record = record_study(study)
        roles = by_name(record.functions)["role"]
        self.assertEqual(roles["halved"], "scenarios['half'].rule")
        self.assertNotIn("scenarios['half'].limit", set(record.assumptions.name))

    def test_tables_indexed_by_design(self):
        study = make_study()
        results = study.run()
        summary = summarize(results, CRITERIA)
        expected = record_study(study, CRITERIA, results, summary=summary)
        record = record_study(
            study,
            CRITERIA,
            results.set_index(["design", "replicate"]),
            summary=summary.set_index("design"),
        )
        pd.testing.assert_frame_equal(record.summary, expected.summary)
        pd.testing.assert_frame_equal(record.results, expected.results)
        # (recorded at the same time, as a minute may pass between the two)
        expected = dataclasses.replace(expected, created=record.created)
        self.assertEqual(record.to_markdown(), expected.to_markdown())

    def test_units_of_items_of_repetitions(self):
        space = DesignSpace(layers=Repeat(DesignSpace(alt=Integer(1, 2)), count=2))
        study = Study(space, lambda d: d, lambda d: {"m": 1.0})
        record = record_study(
            study,
            Criteria({"m": "max", "layers[0].alt": "min"}),
            study.run(),
            units={"layers[*].alt": "km"},
        )
        self.assertEqual(by_name(record.objectives).units["layers[0].alt"], "km")
        text = record.to_markdown()
        self.assertIn("layers[0].alt (km)", text)
        self.assertIn("layers[1].alt (km)", text)

    def test_designs_in_groups_count_once(self):
        def score(n, limit):
            return {"score": n * limit}

        space = DesignSpace(n=Integer(1, 3), limit=1.0)
        study = Study(
            space,
            lambda d: (d.n, d.limit),
            lambda values: score(*values),
            scenarios={"low": {"limit": 1.0}, "high": {"limit": 2.0}},
        )
        criteria = Criteria(
            {"score": "max"}, by="scenario", requirements=[Requirement("score", ">", 1)]
        )
        record = record_study(study, criteria, study.run())
        (row,) = record.requirements.itertuples()
        # (a design of one satellite does not in the scenario of the low limit)
        self.assertEqual((row.designs_meeting, row.designs_judged), (2, 3))
        text = record.to_markdown()
        self.assertIn("1 of the 3 designs judged are efficient in one or more", text)
        self.assertIn("A design meets a requirement if it does in each", text)

    def test_utility_has_no_units(self):
        utility = Utility({"score": lambda value: value}, {"score": 1.0})
        criteria = Criteria({Mean(utility): "max", Mean("score"): "max"})
        record = record_study(
            self.study, criteria, self.results, units={"score": "points"}
        )
        units = by_name(record.objectives).units
        self.assertEqual((units["utility"], units["score"]), ("", "points"))

    def test_version_of_the_code(self):
        with mock.patch("importlib.metadata.version", return_value="0.1"):
            versions = record_study(self.study).versions
        self.assertEqual(versions["tatc"], __version__)
        self.assertEqual(versions["numpy"], "0.1")

    def test_study_of_own_class(self):
        class Trade(Study):
            """A trade."""

            def __init__(self, space, factor):
                super().__init__(space, build, self.score)
                self.factor = factor

            def score(self, n):
                return {"score": n * self.factor * SCALE}

        study = Trade(SPACE, 3)
        record = record_study(study, {"score": "max"}, study.run())
        values = by_name(record.assumptions).value
        self.assertEqual((values["factor"], values["SCALE"]), (3, 2.5))
        self.assertEqual(
            dict(zip(record.functions.role, record.functions.name))["evaluate"],
            "Trade.score",
        )
        self.assertIn("Trade", set(record.functions.name))
        self.assertNotIn("evaluate.replicates", values.index)
        with self.assertRaisesRegex(TypeError, "to replace"):
            study.replace(seed=1)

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
        study = ObservationStudy(
            space,
            satellites,
            study.observations,
            len,
            plan=plan,
            phases=[Requirement("a", ">=", 5, id="R-9", source="Charter 3")],
        )
        values = by_name(record_study(study).assumptions).value
        self.assertEqual(values["phases[0].id"], "R-9")
        self.assertEqual(values["phases[0].source"], "Charter 3")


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

    def test_found_by_names(self):
        numbers = {"viirs": 2, "gmi": 1}
        nested = [("atms", 1)]

        def of_choice(d):
            return catalog.get_entry(d.instrument.choice)

        def of_option(d):
            return catalog.get_entry(d.instrument)

        def of_keys(_):
            return [catalog.get_entry(name) for name in numbers]

        def of_items(_):
            return [catalog.get_entry(name) for name, _ in nested]

        choice = DesignSpace(
            instrument=Choice(viirs=DesignSpace(), gmi=DesignSpace()),
        )
        entries = Categorical([catalog.get_entry("viirs"), catalog.get_entry("gmi")])
        fixed = DesignSpace(instrument="gmi")
        scenarios = {"other": {"instrument": "viirs"}}
        both = {"viirs", "gmi"}
        for name, study, expected in (
            ("branches", Study(choice, of_choice, len), both),
            ("keys", Study(SPACE, of_keys, len), both),
            ("items", Study(SPACE, of_items, len), {"atms"}),
            ("scenarios", Study(fixed, of_option, len, scenarios=scenarios), both),
            ("entries", Study(DesignSpace(instrument=entries), len, len), both),
        ):
            with self.subTest(name=name):
                self.assertEqual(set(record_study(study).catalog["id"]), expected)

    def test_instrument_and_system_of_a_name(self):
        entry, system = catalog.get_entry("tropics"), catalog.get_system("tropics")
        for kind, found in (("instrument", entry), ("system", system)):
            for configuration in found.configurations:
                with self.subTest(configuration=configuration):
                    given = {"tropics": configuration}
                    rows = record_study(make_study(), catalog=given).catalog
                    self.assertEqual(set(rows.kind), {kind})
                    self.assertEqual(set(rows.configuration), {configuration})
        rows = record_study(make_study(), catalog=["tropics"]).catalog
        self.assertEqual(set(rows.kind), {"instrument", "system"})
        with self.assertRaisesRegex(KeyError, "no configuration 'plan' of 'tropics'"):
            record_study(make_study(), catalog={"tropics": "plan"})

        def of_both(_):
            return entry, system

        rows = record_study(Study(SPACE, of_both, len)).catalog
        self.assertEqual(set(rows.kind), {"instrument", "system"})

    def test_configurations_are_inferred_with_the_default(self):
        def score(_):
            return {"cost": len(catalog.get_entry("abi").id), "pixels": 1}

        study = Study(SPACE, build, score)
        rows = record_study(study).catalog
        self.assertEqual(set(rows.configuration), {"full_disk", "pixels"})
        self.assertEqual(set(rows.basis), {"inferred"})
        rows = record_study(study, catalog=["abi"]).catalog
        self.assertEqual(set(rows.configuration), {"full_disk"})
        self.assertEqual(set(rows.basis), {"given"})

    def test_configurations_by_variants_and_platforms(self):
        def of_variant(d):
            return catalog.get_entry("atms").build(d.n, configuration="beams")

        def of_platform(d):
            return catalog.get_entry("atms").build(d.n, platform="NOAA-21")

        def of_both(d):
            return catalog.get_entry("atms").build(
                d.n, configuration="beams", platform="noaa-21"
            )

        atms = catalog.get_entry("atms")
        for build_of, given in (
            (of_variant, {"configuration": "beams"}),
            (of_platform, {"platform": "noaa-21"}),
            (of_both, {"configuration": "beams", "platform": "noaa-21"}),
        ):
            with self.subTest(name=build_of.__name__):
                rows = record_study(Study(SPACE, build_of, len)).catalog
                self.assertIn(
                    atms.select_configuration(**given), set(rows.configuration)
                )
                self.assertIn(atms.default_configuration, set(rows.configuration))

    def test_options_of_uncertain_values(self):
        def build_of(d):
            return catalog.get_entry(d.instrument)

        space = DesignSpace(instrument=Uncertain.choice(["viirs", "gmi"]))
        rows = record_study(Study(space, build_of, len)).catalog
        self.assertEqual(set(rows["id"]), {"viirs", "gmi"})

    def test_several_configurations_given(self):
        study = make_study()
        beams, swath = "beams_suomi_npp", "swath_noaa_20"
        for given, expected in (
            ({"atms": swath, "ATMS": beams}, {swath, beams}),
            ([f"atms:{swath}", f"atms:{beams}"], {swath, beams}),
            ([f"atms:{swath}"], {swath}),
        ):
            with self.subTest(given=given):
                rows = record_study(study, catalog=given).catalog
                self.assertEqual(set(rows.configuration), expected)
                self.assertEqual(set(rows.basis), {"given"})
        with self.assertRaisesRegex(KeyError, "no configuration 'zone' of 'viirs'"):
            record_study(study, catalog=["viirs:zone"])
        with self.assertRaisesRegex(ValueError, "two configurations"):
            record_study(study, catalog={f"atms:{swath}": beams})

    def test_kinds_of_lookups(self):
        def of_system(_):
            return catalog.get_system("landsat")

        def with_payload(_):
            return catalog.get_system("jpss").build(START, payload="viirs")

        def of_instrument(_):
            return catalog.get_entry("landsat")

        for build_of, expected in (
            (of_system, {("system", "landsat")}),
            (with_payload, {("system", "jpss"), ("instrument", "viirs")}),
            (of_instrument, {("instrument", "oli")}),
        ):
            with self.subTest(name=build_of.__name__):
                rows = record_study(Study(SPACE, build_of, len)).catalog
                self.assertEqual(set(zip(rows.kind, rows["id"])), expected)

    def test_payloads_of_constellations(self):
        def build_with(d):
            return build_constellation(d.layout, d.payload, epoch=START)

        layout = planes_space(planes=1, altitude=500e3, inclination=60)
        payloads = Categorical(["atms:swath_noaa_20", ("gmi", "cris:swath")])
        space = DesignSpace(layout=layout, payload=payloads)
        rows = record_study(Study(space, build_with, len)).catalog
        found = set(zip(rows["id"], rows.configuration))
        cris = catalog.get_entry("cris").select_configuration("swath")
        default = catalog.get_entry("gmi").default_configuration
        self.assertEqual(
            found, {("atms", "swath_noaa_20"), ("gmi", default), ("cris", cris)}
        )
        # (also of the function itself, with some arguments)
        partial = functools.partial(build_constellation, payload="viirs")
        rows = record_study(Study(space, partial, len)).catalog
        self.assertIn("viirs", set(rows["id"]))

    def test_values_of_each_spacecraft(self):
        rows = record_study(make_study(), catalog=["landsat"]).catalog
        values = list(rows[rows.kind == "system"].value)
        self.assertIn("landsat-8 launch_mass", values)
        self.assertIn("landsat-9 launch_mass", values)
        self.assertNotIn("launch_mass", values)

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
        cls.study = Study(SPACE.extend(sizing=SIZING), build, evaluate, replicates=2)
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

    def test_numbers_in_full(self):
        speed = 299792.458

        def score(n):
            return {"score": n * speed}

        space = DesignSpace(n=Integer(1, 2), limit=1234567.5)
        study = Study(space, build, score, scenarios={"other": {"limit": 7654321.25}})
        criteria = Criteria(
            {"score": "min"}, requirements=[Requirement("score", "<=", 1234568.25)]
        )
        record = record_study(study, criteria, study.run())
        self.assertEqual(record.requirements.requirement[0], "score <= 1234568.25")
        text = record.to_markdown()
        for number in (r"| score \<= 1234568.25 |", "| 299792.458 |", "| 1234567.5 |"):
            self.assertIn(number, text)
        self.assertIn("| other | limit | 7654321.25 |", text)
        section = text.partition("## Efficient designs")[2].partition("## ")[0]
        self.assertIn("| 299792 |", section)  # (a statistic, to six digits)

    def test_efficient_designs(self):
        text = self.record.to_markdown()
        front = self.record.summary[self.record.summary.pareto]
        section = text.partition("## Efficient designs")[2].partition("## ")[0]
        self.assertIn(f"{len(front)} of the 8 designs judged are", section)
        rows = [line for line in section.splitlines() if line.startswith("| ")]
        self.assertEqual(len(rows), len(front) + 2)

    def test_no_efficient_designs(self):
        criteria = Criteria(
            {"score": "max"}, requirements=[Requirement("score", ">=", 1e9)]
        )
        text = record_study(self.study, criteria, self.study.run()).to_markdown()
        section = text.partition("## Efficient designs")[2].partition("## ")[0]
        self.assertEqual(
            section.strip(),
            "0 of the 8 designs judged are efficient and meet the requirements.",
        )

    def test_options(self):
        text = self.record.to_markdown(defaults=False, functions=False)
        self.assertIn("LINK.margin", text)  # (a default of the study's own)
        self.assertIn("sizing.payload_mass_fraction", text)
        self.assertNotIn("sizing.drag_coefficient", text)
        self.assertRegex(text, r"\d+ other values are defaults of TAT-C, not listed\.")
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

    def test_indexes(self):
        frame = pd.DataFrame(
            {"s": ["a", "b"], "d": [1, 2], "x": [0.1, 0.2], "t": [START, START]}
        )
        for indexed in (
            frame.set_index(["s", "d"]),
            frame.set_index("t"),
            frame.set_axis([5, 3]),
            frame.set_axis(pd.MultiIndex.from_arrays([[1, 2], ["a", "b"]])),
            frame.rename_axis("x"),
        ):
            with self.subTest(index=indexed.index.names):
                text, columns = write_frame(indexed)
                read = read_frame(text, json.loads(json.dumps(columns)))
                pd.testing.assert_frame_equal(read, indexed, check_index_type=False)

    def test_types_that_cannot_be_made(self):
        series = [
            pd.Series([True, None], dtype="boolean"),
            pd.Series([2**60, None], dtype="Int64"),
            pd.Series([2**63, None], dtype="UInt64"),
            pd.Series([0.1, None], dtype="float64"),
            pd.Series([pd.Timestamp("2026-01-01T00:00:00.5"), None]),
            pd.Series([pd.Timestamp("2026-01-01", tz="UTC"), None]),
            pd.Series([pd.Timedelta("1h1us"), None]),
        ]
        for values in series:
            with self.subTest(dtype=values.dtype):
                text, columns = write_frame(values.to_frame("a"))
                columns["columns"][0]["type"] += "[unknown]"
                read = read_frame(text, columns)["a"]
                self.assertEqual(read.dtype.kind, values.dtype.kind)
                self.assertEqual(read[0], values[0])
                self.assertTrue(pd.isna(read[1]))

    def test_sparse_columns(self):
        for values in ([1.5, np.nan], [0, 3], [True, False]):
            with self.subTest(values=values):
                sparse = pd.Series(pd.arrays.SparseArray(values))
                read = read_frame(*write_frame(sparse.to_frame("a")))["a"]
                np.testing.assert_array_equal(read.to_numpy(), values)

    @unittest.skipUnless(importlib.util.find_spec("pyarrow"), "needs pyarrow")
    def test_arrow_columns(self):
        time = pd.Timestamp("2026-01-01T00:00:00.5")
        for dtype, value in (
            ("double[pyarrow]", 1.5),
            ("int64[pyarrow]", 2**60),
            ("bool[pyarrow]", True),
            ("timestamp[ns][pyarrow]", time),
            ("duration[ns][pyarrow]", pd.Timedelta("1h1us")),
            ("string", "007"),  # (its storage is that of pandas by default)
        ):
            with self.subTest(dtype=dtype):
                frame = pd.DataFrame({"a": pd.array([value, None], dtype=dtype)})
                read = read_frame(*write_frame(frame))
                pd.testing.assert_frame_equal(read, frame)
        aware = pd.Series([time.tz_localize("UTC"), None])
        arrow = aware.convert_dtypes(dtype_backend="pyarrow")
        read = read_frame(*write_frame(arrow.to_frame("a")))["a"]
        self.assertEqual(read[0], aware[0])

    def test_objects_without_pickles(self):
        frame = pd.DataFrame({"a": pd.Series([Link(1.0), {"$pickle": 1}])})
        text, columns = write_frame(frame)
        read = read_frame(text, columns)
        self.assertEqual(read["a"].tolist(), [repr(Link(1.0)), {"$pickle": 1}])

    def test_objects_that_cannot_be_pickled(self):
        class Local:
            """A class that pickle does not find."""

            def __repr__(self):
                return "Local()"

        study = Study(SPACE, build, lambda n: {"score": n, "object": Local()})
        record_study(study, {"score": "max"}, study.run()).save(self.path)
        loaded = StudyRecord.load(self.path)
        self.assertEqual(set(loaded.results["object"].dropna()), {"Local()"})

    def test_numpy_settings(self):
        study = make_study().replace(
            replicates=np.int64(2),
            seed=np.int64(3),
            common_random_numbers=np.bool_(True),
        )
        record = record_study(study)
        record.save(self.path)
        self.assertEqual(StudyRecord.load(self.path).settings, record.settings)
        self.assertEqual(
            (record.settings["replicates"], record.settings["seed"]), (2, 3)
        )

    def test_failed_save_keeps_the_file(self):
        study = make_study()
        results = study.run()
        record_study(study, CRITERIA, results, title="Kept").save(self.path)
        # (of objects, as text of pandas may refuse the character)
        error = pd.Series("\udc80", results.index, dtype=object)
        bad = record_study(study, CRITERIA, results.assign(error=error))
        with self.assertRaises(UnicodeEncodeError):
            bad.save(self.path)
        self.assertEqual(StudyRecord.load(self.path).title, "Kept")
        self.assertEqual(list(self.path.parent.iterdir()), [self.path])
        record_study(study, title="Next").save(self.path)
        self.assertEqual(StudyRecord.load(self.path).title, "Next")

    def test_returns_in_text(self):
        # (which `csv` of Python 3.10 quotes only if they are of its terminator)
        frame = pd.DataFrame({"a": ["x\ry", "x\ny", "x\r\ny", "z"], "b": [0, 1, 2, 3]})
        text, columns = write_frame(frame)
        self.assertIn('"x\ry",0\r\n', text)
        pd.testing.assert_frame_equal(read_frame(text, columns), frame)

    def test_arrays_in_full(self):
        times = np.array(["2026-01-01T00:00:01", "NaT"], dtype="datetime64[ns]")
        arrays = [
            np.linspace(0, 1 / 3, 2000),
            np.array([[1.5, np.nan], [np.inf, 0.1]], dtype=np.float32),
            np.arange(6).reshape(1, 2, 3),
            np.array([True, False]),
            np.array(["a", "bcd"]),
            times,
            times - times[0],
            np.array([1, "a", None], dtype=object),
            np.array(2.5),
            np.empty((0, 2)),
        ]
        frame = pd.DataFrame(
            {"a": pd.Series([*arrays, {"b": arrays[0]}], dtype=object)}
        )
        text, columns = write_frame(frame)
        *read, within = read_frame(text, json.loads(json.dumps(columns)))["a"]
        for before, after in zip(arrays, read):
            with self.subTest(dtype=before.dtype, shape=before.shape):
                self.assertEqual(
                    (after.dtype, after.shape), (before.dtype, before.shape)
                )
                np.testing.assert_array_equal(after, before)
        np.testing.assert_array_equal(within["b"], arrays[0])

    def test_other_data_in_full(self):
        series = pd.Series(np.arange(500.0))
        point = shapely.Point(1 / 3, 2 / 3).buffer(1)
        values = [series, series.to_frame("x"), point, Link(np.arange(2000))]
        frame = pd.DataFrame({"a": pd.Series(values, dtype=object)})
        read = read_frame(*write_frame(frame))["a"].tolist()
        self.assertEqual(len(read[0].splitlines()), 501)
        self.assertEqual(len(read[1].splitlines()), 501)
        self.assertTrue(shapely.from_wkt(read[2]).equals(point))
        self.assertIn("1234", read[3])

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
        self.assertEqual(_parents_of("a['[0, 10)'].b"), ["a['[0, 10)']", "a"])
        self.assertEqual(_parents_of("""a["it's ]"][1]"""), ["""a["it's ]"]""", "a"])
        self.assertEqual(_parents_of(r"a['\\'].b"), [r"a['\\']", "a"])

    def test_sources_of_mappings_by_intervals(self):
        rates = {"[0, 10)": 1.0, "[10, 20)": 2.0}
        study = Study(SPACE, build, lambda n: {"score": n * rates["[0, 10)"]})
        record = record_study(study, sources={"rates": "Memo"})
        self.assertEqual(list(record.assumptions.source)[-2:], ["Memo", "Memo"])


if __name__ == "__main__":
    unittest.main()
