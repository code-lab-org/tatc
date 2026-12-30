"""
Unit tests for caches of analyses by satellite.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib.util
import pickle
import shutil
import tempfile
import unittest
import warnings
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from tatc.schemas import Instrument, Satellite, SunSynchronousOrbit
from tatc.tradespace import (
    DesignSpace,
    Integer,
    SatelliteCache,
    Study,
)
from tatc.tradespace.missions.cache import get_satellite_key
from tatc.tradespace.fingerprint import get_fingerprint

from ..common import Calls

HAS_JOBLIB = importlib.util.find_spec("joblib") is not None

EPOCH = datetime(2026, 1, 1, tzinfo=timezone.utc)


def _satellite(name: str, anomaly: float = 0, altitude: float = 700e3) -> Satellite:
    return Satellite(
        name=name,
        orbit=SunSynchronousOrbit(
            altitude=altitude,
            equator_crossing_time="13:30",
            epoch=EPOCH,
            true_anomaly=anomaly,
        ),
        instruments=[Instrument(name="imager", field_of_regard=100)],
    )


def _name(satellite: Satellite) -> str:
    return satellite.name


def _frame(satellite: Satellite) -> pd.DataFrame:
    return pd.DataFrame({"satellite": [satellite.name] * 2})


class TestSatelliteKey(unittest.TestCase):
    """
    Unit tests for satellite keys.
    """

    def test_content_is_keyed(self):
        """Satellites with other orbits or instruments have other keys."""
        base = _satellite("a")
        self.assertNotEqual(
            get_satellite_key(base), get_satellite_key(_satellite("a", anomaly=90))
        )
        other = base.model_copy(
            update={"instruments": [Instrument(name="imager", field_of_regard=90)]}
        )
        self.assertNotEqual(get_satellite_key(base), get_satellite_key(other))


class TestSatelliteCache(unittest.TestCase):
    """
    Unit tests for caches of analyses by satellite.
    """

    def setUp(self):
        self.calls = calls = Calls()

        def analysis(satellite):
            calls.append(satellite.name)
            return pd.DataFrame(
                {"satellite": [satellite.name] * 2, "value": [1.0, 2.0]}
            )

        self.analysis = analysis

    def test_hits_and_relabeling(self):
        """Results are computed once per content and relabeled with the name."""
        cache = SatelliteCache(self.analysis)
        first = cache([_satellite("a"), _satellite("b", anomaly=90)])
        second = cache([_satellite("c"), _satellite("d", anomaly=90)])
        self.assertEqual(self.calls, ["a", "b"])
        self.assertEqual((cache.hits, cache.misses), (2, 2))
        self.assertEqual(list(first.satellite), ["a", "a", "b", "b"])
        self.assertEqual(list(second.satellite), ["c", "c", "d", "d"])
        # the cached result is not changed by relabeling
        self.assertEqual(list(cache([_satellite("a")]).satellite), ["a", "a"])

    def test_disk_cache(self):
        """Results on disk are shared by caches of the same namespace."""
        with tempfile.TemporaryDirectory() as directory:
            SatelliteCache(self.analysis, directory=directory, namespace="x")(
                _satellite("a")
            )
            again = SatelliteCache(self.analysis, directory=directory, namespace="x")
            self.assertEqual(list(again(_satellite("b")).satellite), ["b", "b"])
            self.assertEqual((again.hits, again.misses), (1, 0))
            other = SatelliteCache(self.analysis, directory=directory, namespace="y")
            other(_satellite("c"))
            self.assertEqual(other.misses, 1)
        self.assertEqual(self.calls, ["a", "c"])

    def test_disk_cache_of_other_functions(self):
        """Results on disk are not shared by functions of other definitions."""

        def make(rows):
            # the same function, edited to give other rows
            namespace = {"pd": pd}
            names = ", ".join(["satellite.name"] * rows)
            exec(  # pylint: disable=exec-used
                "def analysis(satellite):\n"
                + f"    return pd.DataFrame({{'satellite': [{names}]}})",
                namespace,
            )
            return SatelliteCache(
                namespace["analysis"], directory=directory, namespace="x"
            )

        with tempfile.TemporaryDirectory() as directory:
            for rows in (1, 1):
                self.assertEqual(len(make(rows)(_satellite("a"))), rows)
            # a namespace with results only of the function with other code warns
            with self.assertWarnsRegex(
                UserWarning, r"1 results.*with other code.*function.(code|constants)"
            ) as context:
                cache = make(2)
            # at the call that makes the cache
            self.assertEqual(Path(context.filename).resolve(), Path(__file__).resolve())
            # once, of the caches of the definition (such as of parallel workers)
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                make(2)
            self.assertEqual(caught, [])
            self.assertEqual(len(cache(_satellite("a"))), 2)
            namespaces = list(Path(directory).iterdir())
            self.assertEqual(len(namespaces), 1)
            self.assertEqual((namespaces[0] / "namespace.txt").read_text(), "x")
            folders = [p for p in namespaces[0].iterdir() if p.is_dir()]
            self.assertEqual(len(folders), 2)
            self.assertTrue(all((p / "definition.json").exists() for p in folders))
            # results of other definitions are removed, and their definitions
            # (also those without results)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                make(3)
            self.assertEqual(cache.prune(), 1)
            self.assertEqual(len([p for p in namespaces[0].iterdir() if p.is_dir()]), 1)
            self.assertEqual(SatelliteCache(_name).prune(), 0)  # in memory

    def test_former_definitions(self):
        """Results of an earlier version of TAT-C, whose definitions have another
        format, are not reused, with a warning, once."""
        with tempfile.TemporaryDirectory() as directory:
            cache = SatelliteCache(_name, directory=directory, namespace="x")
            former = cache.folder.parent / "former"
            former.mkdir()
            (former / "definition.json").write_text('{"values": {}}')
            (former / "a.pkl").write_bytes(b"")
            with self.assertWarnsRegex(UserWarning, "has 1 .* of an earlier version"):
                SatelliteCache(_name, directory=directory, namespace="x")
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                cache = SatelliteCache(_name, directory=directory, namespace="x")
            cache(_satellite("a"))
            # (as the warning says, which leaves the cache as it is)
            self.assertEqual(cache.prune(), 1)
            self.assertFalse(former.exists())
            again = SatelliteCache(_name, directory=directory, namespace="x")
            again(_satellite("a"))
            self.assertEqual((again.hits, again.misses), (1, 0))

    def test_removed_folder(self):
        """A cache makes its folder again if it is removed."""
        with tempfile.TemporaryDirectory() as directory:
            cache = SatelliteCache(_name, directory=directory, namespace="x", context=1)
            files = sorted(Path(directory).rglob("*.*"))
            shutil.rmtree(cache.folder.parent)
            self.assertEqual(cache(_satellite("a")), ["a"])
            self.assertTrue(set(files) < set(Path(directory).rglob("*.*")))

    def test_fingerprint(self):
        """A cache is described by its function and namespace, not by its
        counts of hits and misses, nor the results it holds."""

        def make(offset, namespace=""):
            return SatelliteCache(lambda satellite: offset, namespace=namespace)

        cache = make(0.0)
        before = get_fingerprint(cache)
        cache(_satellite("a"))
        cache(_satellite("b"))
        self.assertEqual((cache.hits, cache.misses), (1, 1))
        self.assertEqual(get_fingerprint(cache), before)
        self.assertEqual(get_fingerprint(make(0.0)), before)
        self.assertNotEqual(get_fingerprint(make(1.0)), before)
        self.assertNotEqual(get_fingerprint(make(0.0, "other")), before)

    def test_disk_cache_of_other_data(self):
        """Results on disk are keyed by the data the function closes over."""

        def make(frame):
            return SatelliteCache(
                lambda satellite: frame.assign(satellite=satellite.name),
                directory=directory,
            )

        with tempfile.TemporaryDirectory() as directory:
            make(pd.DataFrame({"value": [1.0]}))(_satellite("a"))
            same = make(pd.DataFrame({"value": [1.0]}))
            same(_satellite("b"))
            self.assertEqual((same.hits, same.misses), (1, 0))
            # results of other data are not reused, without a warning (as
            # they are not of the same function with other code)
            with warnings.catch_warnings():
                warnings.simplefilter("error")
                other = make(pd.DataFrame({"value": [2.0]}))
            self.assertEqual(list(other(_satellite("c")).value), [2.0])
            self.assertEqual(other.misses, 1)

    def test_contexts(self):
        """A cache on disk keeps the context of its namespace beside its
        results, by which the namespaces of a directory are found."""
        with tempfile.TemporaryDirectory() as directory:
            for namespace, context in (
                ("x", (3, EPOCH)),
                ("y", None),
                ("z", {"seed": 1}),
            ):
                SatelliteCache(
                    self.analysis,
                    directory=directory,
                    namespace=namespace,
                    context=context,
                )
            # pylint: disable-next=protected-access
            contexts = SatelliteCache._contexts(directory)
            self.assertEqual(contexts, {"x": (3, EPOCH), "y": None, "z": {"seed": 1}})
            # a context that cannot be read is none
            for path in Path(directory).rglob("context.json"):
                path.write_text("{")
            found = SatelliteCache._contexts(
                directory
            )  # pylint: disable=protected-access
            self.assertEqual(set(found.values()), {None})
        found = SatelliteCache._contexts(directory)  # pylint: disable=protected-access
        self.assertEqual(found, {})  # removed
        with self.assertRaises(TypeError):
            SatelliteCache(  # pylint: disable=too-many-function-args
                self.analysis, directory
            )

    def test_unreadable_file(self):
        """A result that cannot be read from disk is computed again and replaced."""
        with tempfile.TemporaryDirectory() as directory:
            cache = SatelliteCache(self.analysis, directory=directory, namespace="x")
            cache(_satellite("a"))
            for path in Path(directory).rglob("*.pkl"):
                path.write_bytes(b"not a pickle")
            again = SatelliteCache(self.analysis, directory=directory, namespace="x")
            self.assertEqual(list(again(_satellite("b")).satellite), ["b", "b"])
            self.assertEqual(again.misses, 1)
            # the file is replaced
            third = SatelliteCache(self.analysis, directory=directory, namespace="x")
            third(_satellite("c"))
            self.assertEqual((third.hits, third.misses), (1, 0))

    @unittest.skipUnless(HAS_JOBLIB, "requires joblib")
    def test_disk_cache_in_parallel(self):
        """Workers of a study share a cache on disk, storing each result once."""
        satellites = [_satellite(f"s{i}", anomaly=30 * (i % 4)) for i in range(40)]
        with tempfile.TemporaryDirectory() as directory:
            cache = SatelliteCache(_frame, directory=directory, namespace="parallel")
            study = Study(
                DesignSpace(i=Integer(0, 39)),
                lambda d: satellites[d.i],
                lambda satellite: {"rows": len(cache(satellite))},
                n_jobs=4,
                chunks_per_job=5,
            )
            results = study.run()
            self.assertTrue((results.rows == 2).all())
            files = sorted(p.suffix for p in Path(directory).rglob("*.*"))
            self.assertEqual(files, [".json"] + [".pkl"] * 4 + [".txt"])

    def test_pickled_cache_is_empty(self):
        """Copies of a cache (as sent to workers) start without results."""
        cache = SatelliteCache(_name)
        cache(_satellite("a"))
        copy = pickle.loads(pickle.dumps(cache))
        self.assertEqual(copy._memory, {})  # pylint: disable=protected-access
        cache.clear_memory()
        self.assertEqual((cache.hits, cache.misses), (0, 0))

    def test_no_satellites(self):
        """No satellites give an empty frame."""
        result = SatelliteCache(self.analysis)([])
        self.assertIsInstance(result, pd.DataFrame)
        self.assertEqual(len(result), 0)

    def test_non_frame_results(self):
        """Results that are not data frames are listed."""
        cache = SatelliteCache(lambda satellite: satellite.name)
        self.assertEqual(cache([_satellite("a"), _satellite("b")]), ["a", "a"])
