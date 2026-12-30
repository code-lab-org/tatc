"""
Unit tests for persistent stores of results.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

# pylint: disable=protected-access

import functools
import importlib.util
import json
import logging
import math
import re
import sqlite3
import sys
import tempfile
import threading
import unittest
from unittest import mock
from types import SimpleNamespace
import warnings
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from datetime import date, datetime, time, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from tatc.tradespace import (
    DesignSpace,
    Integer,
    ResultStore,
    SatelliteCache,
    Study,
    Uncertain,
)
from tatc.tradespace.fingerprint import (
    _modules,
    compare_definitions,
    get_fingerprint,
)
from tatc.tradespace.store import _Buffer

from .common import Calls

HAS_JOBLIB = importlib.util.find_spec("joblib") is not None


class _Interrupt(Exception):
    """An interruption of a study."""


def _stop_at_four(d):
    if d.a == 4:
        raise ValueError("stop")
    return {"value": d.a}


class TestResultStore(unittest.TestCase):
    """
    Unit tests for stores of results.
    """

    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.path = Path(self.directory.name) / "results.sqlite"
        self.space = DesignSpace(a=Integer(1, 4), noise=Uncertain.uniform(0, 1))
        self.calls = Calls()
        self.calls.fail_at = None

    def tearDown(self):
        self.directory.cleanup()

    def _study(self, store, **kwargs):
        calls = self.calls  # (not the test, whose state changes)

        def evaluate(d):
            if calls.fail_at is not None and len(calls) == calls.fail_at:
                raise _Interrupt()
            calls.append((d.a, d.noise))
            return {"value": d.a + d.noise}

        return Study(
            self.space, lambda d: d, evaluate, replicates=3, store=store, **kwargs
        )

    def test_store_and_get(self):
        """Records are stored and retrieved by design and replicate."""
        store = ResultStore(self.path, namespace="x")
        store._put([("d1", 0, [{"value": 1}]), ("d1", 1, [{"value": 2}])])
        self.assertEqual(len(store), 2)
        self.assertEqual(
            store._get([("d1", 1), ("d2", 0)]), {("d1", 1): [{"value": 2}]}
        )
        # records of another context are separate
        store._put([("d1", 1, [{"value": 3}])], context="c")
        self.assertEqual(store._get([("d1", 1)], "c"), {("d1", 1): [{"value": 3}]})
        self.assertEqual(store._get([("d1", 1)])[("d1", 1)], [{"value": 2}])
        self.assertEqual(store._contexts(), {"": 2, "c": 1})
        other = ResultStore(self.path, namespace="y")
        self.assertEqual(len(other), 0)
        store.clear()
        self.assertEqual(len(store), 0)
        # a store without a namespace has its own records
        self.assertEqual(len(ResultStore(self.path)), 0)
        # the namespace is a keyword
        with self.assertRaises(TypeError):
            ResultStore(self.path, "x")  # pylint: disable=too-many-function-args
        self.assertIn("namespace='y'", repr(other))

    def test_resume(self):
        """An interrupted study resumes, evaluating only what is not stored."""
        store = ResultStore(self.path, namespace="study")
        self.calls.fail_at = 5
        with self.assertRaises(_Interrupt):
            self._study(store).run()
        self.assertEqual(len(store), 5)
        self.calls.fail_at = None
        resumed = self._study(store).run()
        self.assertEqual(len(self.calls), 12)  # 5 before, 7 after
        complete = self._study(None).run()
        columns = [c for c in complete.columns if c != "seconds"]
        pd.testing.assert_frame_equal(resumed[columns], complete[columns])
        # a later run takes every evaluation from the store
        self.calls.clear()
        self._study(store).run()
        self.assertEqual(self.calls, [])

    def test_more_replicates(self):
        """Extending a study evaluates only the new replicates."""
        store = ResultStore(self.path, namespace="study")
        self._study(store).run()
        self.calls.clear()
        results = self._study(store).run(replicate_indices=range(5))
        self.assertEqual(len(self.calls), 4 * 2)
        self.assertEqual(len(results), 4 * 5)

    @unittest.skipUnless(HAS_JOBLIB, "requires joblib")
    def test_parallel(self):
        """Parallel studies store their evaluations as chunks complete."""
        store = ResultStore(self.path, namespace="study")
        study = Study(
            self.space,
            lambda d: d,
            lambda d: {"value": d.a + d.noise},
            replicates=3,
            store=store,
            n_jobs=2,
        )
        results = study.run()
        self.assertEqual(len(store), 12)
        again = study.run()
        pd.testing.assert_frame_equal(results, again)

    def test_other_definitions(self):
        """Records of studies of other definitions are not reused, and studies
        of other values share a store's namespace without a warning."""
        store = ResultStore(self.path, namespace="study")
        self._study(store).run()
        self.calls.clear()
        self._study(store).run()
        self.assertEqual(self.calls, [])
        # another seed draws other uncertain values
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            reseeded = self._study(store, seed=1).run()
        self.assertEqual(len(self.calls), 12)
        self.assertNotEqual(
            reseeded.noise.tolist(), self._study(None).run().noise.tolist()
        )
        # another fixed value of the design space
        self.calls.clear()
        self.space = DesignSpace(a=Integer(1, 4), b=2.0, noise=Uncertain.uniform(0, 1))
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self._study(store).run()
        self.assertEqual(len(self.calls), 12)
        # another value that the evaluation closes over
        self.calls.clear()
        calls = self.calls

        def study(offset):
            return Study(
                self.space,
                lambda d: d,
                lambda d, offset=offset: calls.append(1) or {"value": offset},
                store=ResultStore(self.path, namespace="closure"),
            )

        study(0.0).run()
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            study(1.0).run()
        self.assertEqual(len(self.calls), 8)

    def test_other_code(self):
        """A study warns of records of the same study with other code."""
        store = ResultStore(self.path, namespace="code")

        def study(evaluate):
            return Study(self.space, lambda d: d, evaluate, replicates=2, store=store)

        study(lambda d: {"value": d.a + d.a}).run()
        with self.assertWarnsRegex(UserWarning, "other code.*evaluate.code"):
            edited = study(lambda d: {"value": d.a * d.a}).run()
        self.assertEqual(list(edited.value[:2]), [1, 1])
        # other studies share the namespace: of other settings, and of other
        # constants (such as the numbers of a constraint), without a warning
        other = study(lambda d: {"value": d.a * d.a}).replace(seed=1)
        other.run()
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            constant = study(lambda d: {"value": d.a * d.a + 10})
            constant.run()
        # pruning removes the study's evaluations with other code, only
        current = study(lambda d: {"value": d.a * d.a})
        self.assertEqual(current.prune(), 8)
        self.assertEqual(
            store._contexts(),
            {current.fingerprint: 8, other.fingerprint: 8, constant.fingerprint: 8},
        )
        self.assertEqual(current.prune(), 0)
        self.assertEqual(constant.prune(), 0)

    def test_warning_location(self):
        """The warning of evaluations with other code points at the run."""
        store = ResultStore(self.path, namespace="where")

        def study(evaluate):
            return Study(self.space, lambda d: d, evaluate, store=store)

        study(lambda d: {"value": d.a + 1}).run()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            study(lambda d: {"value": d.a * 1}).run()
        (warning,) = [w for w in caught if "other code" in str(w.message)]
        self.assertEqual(Path(warning.filename).resolve(), Path(__file__).resolve())

    def test_prune_definitions(self):
        """Definitions kept without evaluations (of a study whose evaluations
        all failed) are of the study's contexts, which pruning removes."""
        store = ResultStore(self.path, namespace="failed")

        def study(evaluate, **kwargs):
            return Study(self.space, lambda d: d, evaluate, store=store, **kwargs)

        broken = study(lambda d: {"value": d.a / 0}, errors="record")
        with self.assertWarnsRegex(UserWarning, "none of the 4 designs"):
            broken.run()
        self.assertEqual(store._contexts(), {broken.fingerprint: 0})
        self.assertEqual(len(store), 0)
        # the same study with other code (of the same constants)
        fixed = study(lambda d: {"value": d.a * 0})
        with warnings.catch_warnings():
            warnings.simplefilter("error")  # no evaluations to warn of
            fixed.run()
        self.assertEqual(fixed.prune(), 0)
        self.assertEqual(store._contexts(), {fixed.fingerprint: 4})
        self.assertIsNone(store._definition(broken.fingerprint))

    def test_records_as_json(self):
        """Records are kept as JSON, and read as they were written."""
        record = {
            "float": 1.5,
            "nan": float("nan"),
            "infinite": -math.inf,
            "numpy": np.float64(2.5),
            "integer": np.int64(3),
            "flag": np.bool_(True),
            "none": None,
            "when": datetime(2026, 1, 1, 12, tzinfo=timezone.utc),
            "naive": datetime(2026, 1, 1, 12, 30),
            "day": date(2026, 1, 2),
            "time": time(13, 30),
            "duration": timedelta(days=1, microseconds=5),
            "pair": (1, "a"),
            "list": [1, (2, 3)],
            "nested": {"a": {"b": 1}},
            "keys": {1: "a", ("x", 2): "b"},
            "tagged": {"$float": "x"},
            "array": np.arange(3),
        }
        store = ResultStore(self.path, namespace="x")
        store._put([("d1", 0, [record])])
        read = store._get([("d1", 0)])[("d1", 0)][0]
        self.assertEqual(set(read), set(record))
        self.assertTrue(math.isnan(read.pop("nan")))
        np.testing.assert_array_equal(read.pop("array"), record["array"])
        for key, value in read.items():
            # numpy scalars are read as Python's
            written = record[key]
            written = written.item() if isinstance(written, np.generic) else written
            self.assertEqual(value, written, key)
            self.assertIs(type(value), type(written), key)
        # the records are JSON, which SQLite reads
        with closing(sqlite3.connect(self.path)) as connection:
            text, value = connection.execute(
                "SELECT records, json_extract(records, '$[0].float') FROM results"
            ).fetchone()
        self.assertEqual(json.loads(text)[0]["integer"], 3)
        self.assertEqual(value, 1.5)

    def test_definitions(self):
        """A store keeps the definitions of studies, which explain changes."""
        store = ResultStore(self.path, namespace="study")
        study = self._study(store)
        study.run()
        self.assertEqual(store._definition(study.fingerprint), study.definition)
        self.assertIsNone(store._definition("other"))
        reseeded = self._study(store, seed=1)
        reseeded.run()
        self.assertEqual(
            compare_definitions(study.definition, reseeded.definition),
            ["seed: 0 -> 1"],
        )
        # contexts in the order they were defined, the latest last
        self.assertEqual(
            list(store._contexts()), [study.fingerprint, reseeded.fingerprint]
        )
        # the records of a context are removed
        self.assertEqual(store._remove(study.fingerprint), 12)
        self.assertEqual(store._contexts(), {reseeded.fingerprint: 12})
        self.assertIsNone(store._definition(study.fingerprint))
        store.clear()
        self.assertIsNone(store._definition(reseeded.fingerprint))

    def test_source_removed_by_a_run(self):
        """A run gives its results although the source of TAT-C is no longer
        there as it ends (such as after a change of branches)."""
        study = self._study(ResultStore(self.path, namespace="study"))
        study.fingerprint  # pylint: disable=pointless-statement
        original = _modules.hash_file

        def hash_file(path):
            if self.calls:
                raise FileNotFoundError(path)
            return original(path)

        with mock.patch("tatc.tradespace.fingerprint._definition.hash_file", hash_file):
            self.assertEqual(len(study.run()), 12)

    def test_former_definitions(self):
        """Evaluations of an earlier version of TAT-C, whose definitions have
        another format, are not reused, with a warning."""
        store = ResultStore(self.path, namespace="study")
        store._define("former", {"python": "cpython 3.14", "values": {}, "modules": {}})
        store._put([("d1", 0, [{"value": 1}])], context="former")
        with self.assertWarnsRegex(UserWarning, "has 1 .* of an earlier version"):
            self._study(store).run()
        self.assertEqual(self._study(store).prune(), 0)
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self._study(store).run()  # (whose evaluations are stored)

    def test_parallel_interruption(self):
        """Workers store each evaluation as it completes, before an error."""
        store = ResultStore(self.path, namespace="interrupted")
        # an executor that waits for the chunks in progress as it shuts down
        with ThreadPoolExecutor(2) as executor:
            study = Study(
                DesignSpace(a=Integer(1, 8)),
                lambda d: d,
                _stop_at_four,
                store=store,
                executor=executor,
                chunks_per_job=1,
            )
            with self.assertRaises(ValueError):
                study.run()
        # the designs evaluated before the error in its chunk (1 to 4) are kept
        designs = study.space.enumerate()
        stored = store._get(((d.key, 0) for d in designs), study.fingerprint)
        values = sorted(records[0]["value"] for records in stored.values())
        self.assertEqual(values[:3], [1, 2, 3])
        self.assertNotIn(4, values)

    def test_variants(self):
        """Variants of replicates are kept apart from plain replicates."""
        store = ResultStore(self.path, namespace="x")
        store._put([("d1", 0, [{"value": 1}])])
        store._put([("d1", 0, [{"value": 2}])], variant='{"u": 5}')
        self.assertEqual(store._get([("d1", 0)]), {("d1", 0): [{"value": 1}]})
        self.assertEqual(
            store._get([("d1", 0)], variant='{"u": 5}'), {("d1", 0): [{"value": 2}]}
        )
        self.assertEqual(store._get([("d1", 0)], variant='{"u": 6}'), {})
        self.assertEqual(len(store), 2)

    def test_shifted_runs(self):
        """Shifted replicates are stored and reused apart from plain ones."""
        store = ResultStore(self.path, namespace="study")
        plain = self._study(store).run()
        shifted = self._study(store).run(shift={"noise": 3})
        self.assertEqual(len(self.calls), 2 * 4 * 3)
        self.assertEqual(list(shifted.replicate), list(plain.replicate))
        later = self._study(store).run(replicate_indices=range(3, 6))
        np.testing.assert_array_equal(shifted.noise, later.noise)
        self.calls.clear()
        again = self._study(store).run(shift={"noise": 3})
        self.assertEqual(self.calls, [])
        pd.testing.assert_frame_equal(
            again.drop(columns="seconds"), shifted.drop(columns="seconds")
        )
        unshifted = self._study(store).run(shift={"noise": 0})
        self.assertEqual(self.calls, [])
        pd.testing.assert_frame_equal(
            unshifted.drop(columns="seconds"), plain.drop(columns="seconds")
        )
        with self.assertRaises(ValueError):
            self._study(store).run(shift={"other": 1})

    def test_table_without_variants(self):
        """Evaluations stored before replicates had variants are plain."""
        with closing(sqlite3.connect(self.path)) as connection:
            with connection:
                connection.execute(
                    "CREATE TABLE results (namespace TEXT, context TEXT, design TEXT, "
                    + "replicate INTEGER, records TEXT, "
                    + "PRIMARY KEY (namespace, context, design, replicate))"
                )
                connection.execute(
                    "INSERT INTO results VALUES ('x', '', 'd1', 0, '[{\"value\": 1}]')"
                )
        store = ResultStore(self.path, namespace="x")
        self.assertEqual(store._get([("d1", 0)]), {("d1", 0): [{"value": 1}]})
        store._put([("d1", 0, [{"value": 2}])], variant="v")
        self.assertEqual(len(store), 2)
        self.assertEqual(len(ResultStore(self.path, namespace="x")), 2)

    def test_earlier_format(self):
        """Files with evaluations of an earlier format are read as empty."""
        with closing(sqlite3.connect(self.path)) as connection:
            with connection:
                connection.execute(
                    "CREATE TABLE evaluations (namespace TEXT, context TEXT, "
                    + "design TEXT, replicate INTEGER, records BLOB)"
                )
                connection.execute(
                    "INSERT INTO evaluations VALUES ('x', '', 'd1', 0, x'00')"
                )
        store = ResultStore(self.path, namespace="x")
        self.assertEqual(len(store), 0)
        store._put([("d1", 0, [{"value": 1}])])
        self.assertEqual(store._get([("d1", 0)]), {("d1", 0): [{"value": 1}]})

    def test_values_of_numpy(self):
        """Metrics that are numpy's scalars are stored as Python's."""
        store = ResultStore(self.path, namespace="numpy")
        metrics = {
            "count": np.int64(3),
            "share": np.float32(0.5),
            "met": np.bool_(True),
        }
        space = DesignSpace(a=Integer(1, 2))
        first = Study(space, lambda d: d, lambda d: dict(metrics), store=store).run()
        again = Study(space, lambda d: d, lambda d: dict(metrics), store=store).run()
        pd.testing.assert_frame_equal(first, again, check_dtype=False)
        self.assertEqual(again["count"].tolist(), [3, 3])


class TestBufferedStore(unittest.TestCase):
    """
    Unit tests for evaluations added to a store together.
    """

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.store = ResultStore(Path(folder.name) / "results.sqlite", namespace="x")
        self.space = DesignSpace(n=Integer(0, 49))

    def test_quick_evaluations(self):
        """Quick evaluations are added to the store together."""
        writes = []

        class Counted(ResultStore):
            """A store that counts its writes."""

            def _put(self, items, *args, **kwargs):
                items = list(items)
                writes.append(len(items))
                super()._put(items, *args, **kwargs)

        store = Counted(self.store.path, namespace="x")
        Study(self.space, lambda d: d, lambda d: {"m": d.n}, store=store).run()
        self.assertEqual(sum(writes), 50)
        self.assertLess(len(writes), 50)
        self.assertEqual(len(self.store), 50)

    def test_slow_evaluations(self):
        """An evaluation that takes longer than evaluations wait is added as
        it completes."""
        with mock.patch("tatc.tradespace.store._FLUSH_SECONDS", 0.0):
            with _Buffer(self.store, "") as buffer:
                for n in range(3):
                    buffer.put("d", n, [{"m": n}], "")
                    self.assertEqual(len(self.store), n + 1)

    def test_interruption(self):
        """Evaluations completed before an interruption are kept."""

        def evaluate(design):
            if design.n == 20:
                raise KeyboardInterrupt
            return {"m": design.n}

        study = Study(self.space, lambda d: d, evaluate, store=self.store)
        with self.assertRaises(KeyboardInterrupt):
            study.run()
        self.assertEqual(len(self.store), 20)

    def test_many_replicates(self):
        """Evaluations of designs with many replicates are read once each."""
        items = [(f"d{i}", r, [{"m": i * r}]) for i in range(3) for r in range(700)]
        self.store._put(items)
        keys = [(design, r) for design, r, _ in items if r % 2]
        found = self.store._get(keys)
        self.assertEqual(set(found), set(keys))
        self.assertEqual(found["d2", 699], [{"m": 1398}])
        self.assertEqual(self.store._get([]), {})

    def test_numpy_times(self):
        """Times of numpy are stored exactly, whatever their unit."""
        for value in (
            np.datetime64("2026-01-01T00:00:00.000000001", "ns"),
            np.datetime64("2026-01-01", "s"),
            np.timedelta64(5, "ns"),
        ):
            self.store._put([("d", 0, [{"t": value}])])
            stored = self.store._get([("d", 0)])["d", 0][0]["t"]
            self.assertEqual(stored, value)
            self.assertEqual(stored.dtype, value.dtype)


class _Model:
    """A model of the study's own, with parameters of any type."""

    def __init__(self, parameters):
        self.parameters = parameters


class _Cached:
    """A model of the study's own that is given what it would compute."""

    def __init__(self, parameter):
        self.parameters = (parameter,)

    @functools.cached_property
    def parameters(self):
        """The parameters."""
        return (0.0,)


class _Fingerprinted(_Model):
    """A model that describes itself."""

    def __fingerprint__(self):
        return self.parameters


class TestUnseenState(unittest.TestCase):
    """
    Unit tests for the warning of state that the fingerprint does not see.
    """

    def _messages(self, value, namespace="", results=ResultStore):
        """Gets the warnings of a study whose function refers to a value."""
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "results"
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                if results is ResultStore:
                    study = Study(
                        DesignSpace(a=Integer(1, 2)),
                        lambda d: d,
                        lambda d: {"value": 0 if value is None else d.a},
                        store=ResultStore(path, namespace=namespace),
                    )
                    study.run()
                else:
                    SatelliteCache(
                        lambda satellite: value, directory=path, namespace=namespace
                    )
        return [str(w.message) for w in caught if "does not see" in str(w.message)]

    def test_unseen(self):
        """What a fingerprint cannot describe is warned of."""
        for value, name in (
            (_Model(threading.Lock()), r"value.parameters \(_thread.lock\)"),
            ([(i for i in ())], r"value\[0\] \(builtins.generator\)"),
            (_Cached(1.0), r"value.parameters \(a cached property\)"),
        ):
            for results in (ResultStore, SatelliteCache):
                (message,) = self._messages(value, results=results)
                self.assertRegex(message, name)
                # a namespace identifies it
                self.assertEqual(self._messages(value, "a", results), [])

    def _scenarios(self, namespace="", **values):
        """Runs a study with a store twice, with a scenario of each value,
        returning the results of the last run and the warnings."""
        with tempfile.TemporaryDirectory() as directory:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                for _ in range(2):
                    study = Study(
                        DesignSpace(a=Integer(1, 1), m=0),
                        lambda d: d,
                        _evaluate_parameters,
                        store=ResultStore(Path(directory) / "a", namespace=namespace),
                        scenarios={
                            name: {"m": value} for name, value in values.items()
                        },
                    )
                    results = study.run()
        unseen = [str(w.message) for w in caught if "does not see" in str(w.message)]
        return dict(zip(results["scenario"], results["value"])), unseen

    def test_unseen_of_scenarios(self):
        """Scenarios that a store cannot tell apart raise an error, and what is
        not seen of the values of others is warned of."""
        for namespace in ("", "a"):
            with self.assertRaisesRegex(ValueError, "'low' and 'high' apart"):
                self._scenarios(namespace, low=_Cached(1.0), high=_Cached(2.0))
        same = _Cached(1.0)
        values, unseen = self._scenarios(low=same, high=same)
        self.assertEqual(values, {"low": 1.0, "high": 1.0})
        self.assertRegex(unseen[0], r"m.parameters \(a cached property\)")
        self.assertEqual(self._scenarios("a", low=same)[1], [])
        # what a description sees, also of equal values
        for last in (1.0, 2.0):
            for kind in (tuple, list):
                values, unseen = self._scenarios(
                    low=_Model(kind([1.0])), high=_Model(kind([last]))
                )
                self.assertEqual(values, {"low": 1.0, "high": last})
                self.assertEqual(unseen, [])

    def test_seen(self):
        """Values that a fingerprint describes are not warned of."""
        for value in (
            _Model({"a": {1.0}}),
            _Fingerprinted([threading.Lock]),
            pd.DataFrame({"a": [1.0]}),
            np.random.default_rng(0),
            SimpleNamespace(a=1),
            np.sqrt,
            logging.getLogger("a"),
            list[int],
            re.compile("a"),
        ):
            self.assertEqual(self._messages(value), [])

    def test_changed_by_a_run(self):
        """A run that changes the state of a value that its functions refer to is
        warned of once, by its path."""

        def run(cache, keep):
            def evaluate(d):
                if keep:
                    cache.parameters[d.a] = d.a
                return {"value": d.a}

            with tempfile.TemporaryDirectory() as directory:
                store = ResultStore(Path(directory) / "a", namespace="a")
                study = Study(
                    DesignSpace(a=Integer(1, 2)), lambda d: d, evaluate, store=store
                )
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    study.run()
                    study.run()
            return [str(w.message) for w in caught]

        (message,) = run(_Model({}), True)
        self.assertIn("evaluate.closure.cache.parameters", message)
        self.assertIn("__fingerprint__", message)
        self.assertEqual(run(_Model({}), False), [])
        # (a cache that describes itself alike)
        described = type("_D", (_Model,), {"__fingerprint__": lambda self: "cache"})
        self.assertEqual(run(described({}), True), [])

    def test_same_study_after_a_change(self):
        """A study whose run changes the state of its functions is the same study
        after it: it reuses the evaluations, prunes those of other code, and is
        recorded with the definition by which the store keeps them."""
        kept, calls = {}, Calls()

        def evaluate(d):
            kept[d.a] = d.a
            calls.append(d.a)
            return {"value": d.a}

        with tempfile.TemporaryDirectory() as directory:
            store = ResultStore(Path(directory) / "a", namespace="a")
            study = Study(DesignSpace(a=Integer(1, 3)), len, evaluate, store=store)
            study = study.replace(build=lambda d: d)
            before = study.fingerprint
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                study.run(study.space.enumerate()[:1])
                self.assertEqual(study.fingerprint, before)
                # (which changes them again)
                study.run()
                study.replace(replicates=1).run()
            self.assertEqual(calls, [1, 2, 3])
            self.assertEqual(study.fingerprint, before)
            self.assertEqual(study.replace(seed=5).definition["values"]["seed"], 5)
            stale = {**study.definition, "code": {"evaluate": "other"}}
            # pylint: disable=protected-access
            store._put([("design", 0, [{"value": 1}])], "other")
            store._define("other", stale)
            self.assertEqual(study.prune(), 1)
            # (another change is not of its run)
            kept[7] = 7
            self.assertNotEqual(study.fingerprint, before)

    def test_constants_of_code(self):
        """Functions that differ in a slice or a complex number, which are
        constants of their code, have different fingerprints."""
        for first, second in (
            (lambda x: x[0:2], lambda x: x[0:3]),
            (lambda x: x[1:], lambda x: x[2:]),
            (lambda x: x * 1j, lambda x: x * 2j),
        ):
            self.assertNotEqual(get_fingerprint(first), get_fingerprint(second))
        for first, second in ((slice(0, 2), slice(0, 3)), (range(2), range(3))):
            self.assertNotEqual(get_fingerprint(first), get_fingerprint(second))
            self.assertEqual(self._messages(first), [])


def _evaluate_parameters(d):
    return {"value": sum(d.m.parameters)}


def _evaluate_part(d):
    return {"value": d.a + d.noise, "time": timedelta(seconds=d.a)}


class TestMerge(unittest.TestCase):
    """
    Unit tests for merging stores, and for reading them without their studies.
    """

    def setUp(self):
        # pylint: disable-next=consider-using-with
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.space = DesignSpace(a=Integer(1, 4), noise=Uncertain.uniform(0, 1))

    def _study(self, name, evaluate=_evaluate_part, **kwargs):
        store = ResultStore(self.directory / name)
        return Study(
            self.space, lambda d: d, evaluate, replicates=2, store=store, **kwargs
        )

    def _designs(self, *values):
        return [d for d in self.space.enumerate() if d.a in values]

    def test_merge(self):
        """A study evaluates nothing that the merged stores of its parts have."""
        everything = self._study("all.sqlite").run()
        for name, values in {"1": (1, 2), "2": (3,), "3": (2, 4)}.items():
            self._study(f"{name}.sqlite").run(self._designs(*values))
        merged = self._study("merged.sqlite")
        added = merged.store.merge(
            self.directory / "1.sqlite", str(self.directory / "2.sqlite")
        )
        self.assertEqual(added, 6)
        # (design 2 is in the first store already)
        self.assertEqual(
            merged.store.merge(ResultStore(self.directory / "3.sqlite")), 2
        )
        self.assertEqual(merged.store.merge(self.directory / "3.sqlite"), 0)
        self.assertEqual(len(merged.store), 8)
        with mock.patch.object(ResultStore, "_put") as put:
            results = merged.run()
        put.assert_not_called()
        pd.testing.assert_frame_equal(
            results.drop(columns="seconds"), everything.drop(columns="seconds")
        )
        # the merged stores are as they were
        self.assertEqual(len(ResultStore(self.directory / "1.sqlite")), 4)

    def test_merge_keeps_existing(self):
        """An evaluation of both stores remains that of this one."""
        ours, theirs = (ResultStore(self.directory / name) for name in ("a", "b"))
        ours._put([("d", 0, [{"value": 1}])])
        theirs._put([("d", 0, [{"value": 2}]), ("d", 1, [{"value": 3}])])
        self.assertEqual(ours.merge(theirs), 1)
        self.assertEqual(
            ours._get([("d", 0), ("d", 1)]),
            {("d", 0): [{"value": 1}], ("d", 1): [{"value": 3}]},
        )

    def test_merge_namespaces(self):
        """Only the evaluations of the namespace are merged."""
        path = self.directory / "b"
        ResultStore(path, namespace="x")._put([("d", 0, [{"value": 1}])])
        ResultStore(path, namespace="y")._put([("d", 0, [{"value": 2}])])
        store = ResultStore(self.directory / "a", namespace="x")
        with self.assertRaisesRegex(ValueError, "namespace 'y', not 'x'"):
            store.merge(ResultStore(path, namespace="y"))
        self.assertEqual(store.merge(path), 1)
        self.assertEqual(len(ResultStore(store.path, namespace="y")), 0)
        with self.assertWarnsRegex(UserWarning, "no evaluations of namespace 'z'"):
            ResultStore(self.directory / "c", namespace="z").merge(path)

    def test_merge_errors(self):
        """Nothing is merged if any of the stores cannot be."""
        store = ResultStore(self.directory / "a")
        other = ResultStore(self.directory / "b")
        other._put([("d", 0, [{"value": 1}])])
        with self.assertRaisesRegex(FileNotFoundError, "no store.*missing"):
            store.merge(other, self.directory / "missing")
        self.assertFalse((self.directory / "missing").exists())
        with self.assertRaisesRegex(ValueError, "into itself"):
            store.merge(other, store.path)
        self.assertEqual(len(store), 0)

    def test_studies(self):
        """The studies of a store are listed in the order they first ran."""
        store = ResultStore(self.directory / "a")
        self.assertEqual(len(store.studies()), 0)
        first = self._study("a")
        first.run(self._designs(1, 2, 3))
        second = self._study("a", evaluate=lambda d: {"value": d.a})
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # (its code differs)
            second.run(self._designs(1))
        studies = store.studies()
        self.assertEqual(
            list(studies["fingerprint"]), [first.fingerprint, second.fingerprint]
        )
        self.assertEqual(list(studies["designs"]), [3, 1])
        self.assertEqual(list(studies["evaluations"]), [6, 2])
        age = datetime.now(timezone.utc) - studies["defined"]
        self.assertTrue((age.abs() < timedelta(minutes=10)).all())
        self.assertTrue(studies["python"].str.match(r"\w+ \d+\.\d+").all())
        # the definitions of studies are merged, too
        merged = ResultStore(self.directory / "b")
        merged.merge(store)
        pd.testing.assert_frame_equal(merged.studies(), studies)

    def test_results(self):
        """The results of a store are those of the run of its study."""
        study = self._study("a")
        with self.assertRaisesRegex(ValueError, "no studies"):
            study.store.results()
        results = study.run()
        stored = study.store.results()
        pd.testing.assert_frame_equal(stored, results[list(stored)])
        self.assertEqual(list(stored), list(results))
        self.assertIn("time", stored)
        pd.testing.assert_frame_equal(study.store.results(study.fingerprint), stored)
        with self.assertRaisesRegex(KeyError, "no study 'other'"):
            study.store.results("other")
        study.store._put([("d", 0, [{"value": 1}])], context="other")
        with self.assertRaisesRegex(ValueError, "2 studies: give the fingerprint"):
            study.store.results()
        self.assertEqual(study.store.results("other")["value"].tolist(), [1])

    def test_results_without_code(self):
        """Values of types that only the study's code defines are missing."""
        path = self.directory / "helpers_of_study.py"
        path.write_text(
            "from enum import Enum\n\nclass Mode(Enum):\n    FAST = 1\n"
            + "    SLOW = 2\n",
            encoding="utf-8",
        )
        sys.path.insert(0, str(self.directory))
        self.addCleanup(sys.modules.pop, "helpers_of_study", None)
        try:
            mode, slow = importlib.import_module("helpers_of_study").Mode
        finally:
            sys.path.remove(str(self.directory))
        store = ResultStore(self.directory / "a")
        store._put(
            [
                ("d", 0, [{"value": 1.5, "mode": mode, "modes": (mode, 2)}]),
                ("d", 1, [{"value": 2.5, "mode": "slow", "modes": {1: mode}}]),
            ]
        )
        by_mode = {mode: 1, slow: 2, (slow, 3): {mode: slow}, "x": 4}
        store._put([("d", 0, [{"value": by_mode}])], context="keys")
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            self.assertIs(store.results("")["mode"][0], mode)
            self.assertEqual(store.results("keys")["value"][0], by_mode)
        del sys.modules["helpers_of_study"]
        with self.assertWarnsRegex(UserWarning, "3 values.*helpers_of_study"):
            results = store.results("")
        # (the entries of a mapping remain apart, whatever its keys)
        with self.assertWarnsRegex(UserWarning, "5 values"):
            value = store.results("keys")["value"][0]
        first, second = "<unreadable 1>", "<unreadable 2>"
        self.assertEqual(
            value, {first: 1, second: 2, (second, 3): {first: None}, "x": 4}
        )
        self.assertEqual(list(results["value"]), [1.5, 2.5])
        self.assertEqual(list(results["mode"].isna()), [True, False])
        self.assertEqual(list(results["modes"]), [(None, 2), {1: None}])
        # (a study, which has its code, still reads its values exactly)
        with self.assertRaises(ModuleNotFoundError):
            store._get([("d", 0)])

    def test_results_of_scenarios(self):
        """Scenarios are told apart, and evaluations of drawn shifts left out."""
        study = self._study("a", scenarios={"base": {}, "loud": {"noise": 5.0}})
        results = study.run()
        study.run(self._designs(1), shift={"noise": 7})
        stored = study.store.results()
        self.assertEqual(len(stored), len(results))
        self.assertEqual(list(stored)[:3], ["design", "replicate", "scenario"])
        self.assertEqual(stored["scenario"].nunique(), 2)
        keys = ["design", "replicate", "value"]
        pd.testing.assert_frame_equal(
            stored[keys].sort_values(keys, ignore_index=True),
            results[keys].sort_values(keys, ignore_index=True),
        )
        loud = stored[stored["scenario"] != ""]
        self.assertTrue((loud["value"] >= 6).all())
