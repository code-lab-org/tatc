"""
Caches of analyses by satellite, which designs of a trade study share.

Most analyses of a constellation (such as `tatc.analysis.collect_observations`
or `tatc.analysis.collect_feature_observations`) compute the result of each
satellite independently of the others, then combine them. Designs in a
trade study often share satellites (the same orbit and instruments, if not
the same name), so caching the result of each satellite avoids computing it
again for every design that flies it.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import json
import os
import pickle
import shutil
import tempfile
import time
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import Any

import pandas as pd

from ...analysis._platforms import get_platform_kind
from ...schemas import AllPlatforms, Satellite
from ..fingerprint import Definition
from ..fingerprint._definition import find_stale, is_former, warn_others
from ..fingerprint._values import Description, describe_all
from ..hashing import canonical, digest
from ..memory import Forgetful
from ..store import _decode, _encode


def _write(path: Path, data: bytes, replace: bool = False) -> None:
    """
    Writes a file (if it does not exist, or to `replace` it) through a
    temporary file that is renamed, so that a parallel worker never reads a
    partial file.
    """
    if path.exists() and not replace:
        return
    descriptor, temporary = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    with os.fdopen(descriptor, "wb") as file:
        file.write(data)
    try:
        os.replace(temporary, path)
    except PermissionError:
        # on Windows, another worker is replacing or reading the file, which
        # then holds the same content
        os.remove(temporary)
        if not path.exists():
            raise


def _read_definition(folder: Path) -> dict | None:
    """Reads the definition of the results of a folder (`None` if unreadable)."""
    try:
        return json.loads((folder / "definition.json").read_text())
    except (OSError, ValueError):
        return None


def _count_results(folder: Path) -> int:
    """Gets the number of the results of a folder."""
    return sum(1 for _ in folder.glob("*.pkl"))


def _platform_column(platform: Any) -> str:
    """
    Gets the column that names a platform in the results of analyses (such
    as `satellite`, see `tatc.analysis._platforms.PLATFORM_KINDS`).
    """
    kind = get_platform_kind(platform)
    return "satellite" if kind is None else kind.column


def get_satellite_key(satellite: AllPlatforms) -> str:
    """
    Gets a key of a satellite's content (or of another platform's, such as
    an aircraft's): its type and every field but its name (such as a
    satellite's orbit, instruments, and attitude), so that platforms that
    differ only in their names share a key.

    Args:
        satellite (AllPlatforms): The satellite (or other platform).

    Returns:
        str: the key
    """
    data = satellite.model_dump(mode="json", exclude={"name"})
    return digest(canonical({"type": type(satellite).__name__, **data}))


class SatelliteCache(Forgetful):
    """
    A cache of an analysis of single satellites (or other platforms, such as
    aircraft, fixed surface platforms, and radar stations), keyed by their
    content (see `get_satellite_key`), in memory and optionally on disk.

    The function computes the result of one satellite, with every other
    argument fixed (for example, by a closure over the targets and the
    analysis period): the cache assumes that its result depends on nothing
    else. A result that is a data frame with the column that names a
    platform of its kind (such as `satellite`) is relabeled with the name of
    the platform it is retrieved for.

    A cache on disk (`directory`) persists between sessions and is shared by
    the parallel workers of a trade study (see `Study`), each of which
    otherwise has its own cache in memory. Results in the directory are keyed
    by the fingerprint of the function (its code, the values it closes over
    or refers to, such as data frames of targets, by their content, and the
    source of the modules of TAT-C it depends on, see `get_definition`), by
    a `namespace`, which must identify what the fingerprint cannot see (data
    the function reads, such as from files, and the code of other modules it
    calls, other than TAT-C's: change it whenever these change), and by the
    satellite, in a folder of each namespace (by a hash of it, with the
    namespace in `namespace.txt`, and a `context` that describes it in
    `context.json`), and in it a folder of each fingerprint (with the
    definition in `definition.json`).

    A cache warns if its namespace has results only of the same function
    with other code (of the function, of TAT-C, or of Python: the same values
    but for code, as a study warns of its store, see `Study`), which it does
    not reuse, with the differences from the latest (see
    `compare_definitions`), and removes them with `prune` (see
    `Observations.prune` for the caches of the observations of a study). A
    result that cannot be read (such as one written with other versions of
    the libraries of its data) is computed again.

    Args:
        function (Callable): The analysis of one satellite.
        directory (str | os.PathLike | None): A directory in which to store
            results, or `None` to keep them in memory only.
        namespace (str): An identifier of the analysis (of what the
            fingerprint of the function cannot see).
        context (Any): A description of the namespace, such as the values
            from which it is made (as of the caches of `Observations`, which
            find their namespaces by it), kept on disk beside its results:
            JSON data, or values that `ResultStore` encodes (such as tuples
            and datetimes), or `None` for none.
    """

    _forgotten = ("_memory", "_unreadable")  # (copies sent to parallel workers)

    def __init__(
        self,
        function: Callable[[Satellite], Any],
        *,
        directory: str | os.PathLike | None = None,
        namespace: str = "",
        context: Any = None,
    ):
        self.function = function
        self.directory = None if directory is None else Path(directory)
        self.namespace = namespace
        self.fingerprint = ""
        """str: The fingerprint of the function, which keys results on disk."""
        self.hits = 0
        """int: The number of results retrieved from the cache."""
        self.misses = 0
        """int: The number of results computed."""
        self._memory: dict[str, Any] = {}
        self._unreadable: set[str] = set()
        self._folder: Path | None = None
        self._definition: dict | None = None
        self._context = context
        if self.directory is not None:
            definition = Definition(self._describe())
            if not namespace:
                definition.warn_unseen("the cache", "results")
            self.fingerprint = definition.fingerprint
            space = digest(namespace, 16)
            self._folder = self.directory / space / self.fingerprint
            self._definition = definition.data
            self._make_folder()
            self._warn_other_definitions()

    def _describe(self) -> Description:
        """Describes what gives the results of the cache: its function."""
        return describe_all({"function": self.function})

    def _make_folder(self) -> None:
        """Makes the folder of the results, with what identifies them."""
        self._folder.mkdir(parents=True, exist_ok=True)
        _write(self._folder.parent / "namespace.txt", self.namespace.encode())
        if self._context is not None:
            data = json.dumps(_encode(self._context)).encode()
            _write(self._folder.parent / "context.json", data)
        text = canonical(self._definition)
        _write(self._folder / "definition.json", text.encode())

    @staticmethod
    def _contexts(directory: str | os.PathLike) -> dict[str, Any]:
        """
        Gets the namespaces of the results in a directory (of the caches that
        share it) and their contexts (`None` if one has none, or if it cannot
        be read), such as to find the caches of a set of observations (see
        `Observations.prune`).
        """
        directory = Path(directory)
        if not directory.is_dir():
            return {}
        contexts = {}
        for folder in directory.iterdir():
            try:
                namespace = (folder / "namespace.txt").read_text(encoding="utf-8")
            except OSError:
                continue
            try:
                context = _decode(json.loads((folder / "context.json").read_text()))
            except Exception:  # pylint: disable=broad-exception-caught
                # none, or unreadable (such as pickled by other libraries)
                context = None
            contexts[namespace] = context
        return contexts

    @property
    def folder(self) -> Path | None:
        """pathlib.Path | None: The folder of the results of the function's
        definition on disk (in the folder of its namespace), if any."""
        return self._folder

    def __fingerprint__(self) -> dict:
        """
        Gets what identifies the cache in a definition (see
        `tatc.tradespace.fingerprint`), such as of a cache that a function of
        a study refers to: its function and namespace, which identify its
        results (not its directory, nor its counts of hits and misses, nor
        the results it holds).

        Returns:
            dict: the function and namespace
        """
        return {"function": self.function, "namespace": self.namespace}

    def _others(self) -> dict[Path, dict | None]:
        """Gets the folders of the other definitions of the namespace, the
        latest first, and these."""
        folders = [
            folder
            for folder in self._folder.parent.iterdir()
            if folder.is_dir() and folder != self._folder
        ]
        folders.sort(key=lambda folder: folder.stat().st_mtime, reverse=True)
        return {folder: _read_definition(folder) for folder in folders}

    def _warn_other_definitions(self) -> None:
        """
        Warns if the namespace has results only of the function with other
        code (see `warn_others`), with the differences from the latest, once (of
        the caches of the definition, such as those of parallel workers).
        """
        if next(self._folder.glob("*.pkl"), None) is not None:
            return

        def first() -> bool:
            # the first cache of the definition to warn marks its folder
            try:
                with open(self._folder / "warned", "x", encoding="utf-8"):
                    return True
            except FileExistsError:
                return False

        remedy = "prune removes them: Observations.prune for the observations of "
        remedy += "a study"
        warn_others(
            self._definition,
            self._others(),
            _count_results,
            keeper=f"the cache in {self.directory}",
            results=f"results of namespace {self.namespace!r}",
            by="its function",
            prune=remedy,
            clear=remedy,
            once=first,
        )

    def prune(self) -> int:
        """
        Removes the results on disk of the namespace by the function with
        other code (the same values but for code, of which the cache warns,
        see `SatelliteCache`), and not those of other functions (such as of
        other targets) that share the namespace. It also removes those of an
        earlier version of TAT-C whose definitions have another format, which no
        cache reuses.

        Returns:
            int: the number of results removed
        """
        if self._folder is None:
            return 0
        # (including the folders of definitions without results)
        others = self._others()
        stale = find_stale(self._definition, others, _count_results)
        former = (folder for folder, other in others.items() if is_former(other))
        stale.update({folder: _count_results(folder) for folder in former})
        for folder in stale:
            shutil.rmtree(folder, ignore_errors=True)
        return sum(stale.values())

    def _path(self, key: str) -> Path:
        return self._folder / f"{key}.pkl"

    def _load(self, key: str) -> Any:
        if key in self._memory:
            return self._memory[key]
        if self._folder is not None:
            path = self._path(key)
            for attempt in range(5):
                if not path.exists():
                    break
                try:
                    with open(path, "rb") as file:
                        result = pickle.load(file)
                except (OSError, EOFError, pickle.UnpicklingError):
                    # on Windows, another worker may be replacing the file:
                    # try again, then compute the result instead
                    time.sleep(0.02 * (attempt + 1))
                    continue
                except Exception:  # pylint: disable=broad-exception-caught
                    # written with other versions of the libraries of its data
                    break
                self._memory[key] = result
                return result
            if path.exists():
                self._unreadable.add(key)
        raise KeyError(key)

    def _store(self, key: str, result: Any) -> None:
        self._memory[key] = result
        if self._folder is None:
            return
        path = self._path(key)
        if path.exists() and key not in self._unreadable:
            # another worker stored the (same) result
            return
        self._unreadable.discard(key)
        if not self._folder.is_dir():  # (removed since)
            self._make_folder()
        _write(path, pickle.dumps(result), replace=True)

    def _get(self, satellite: Satellite) -> Any:
        """
        Gets the result of a satellite, computing it if it is not cached.
        """
        key = get_satellite_key(satellite)
        try:
            result = self._load(key)
            self.hits += 1
        except KeyError:
            result = self.function(satellite)
            self.misses += 1
            self._store(key, result)
        column = _platform_column(satellite)
        if isinstance(result, pd.DataFrame) and column in result.columns:
            if len(result) > 0 and (result[column] != satellite.name).any():
                result = result.copy()
                result[column] = satellite.name
        return result

    def __call__(self, satellites: Satellite | Iterable[Satellite]) -> Any:
        """
        Gets the results of satellites (or of a satellite), each computed if
        it is not cached: concatenated if they are data frames (or the list
        of results otherwise), or an empty data frame if there are no
        satellites.

        Args:
            satellites (Satellite | Iterable[Satellite]): The satellites (or
                other platforms).

        Returns:
            Any: the concatenated data frame, or the list of results
        """
        if get_platform_kind(satellites) is not None:
            satellites = [satellites]
        results = [self._get(satellite) for satellite in satellites]
        if not results:
            # no satellites (such as if all fail): an empty frame
            return pd.DataFrame()
        if all(isinstance(result, pd.DataFrame) for result in results):
            non_empty = [result for result in results if len(result) > 0]
            if not non_empty:
                return results[0]
            return pd.concat(non_empty, ignore_index=True)
        return results

    def get_many(
        self,
        items: Iterable[Any],
        compute: Callable[[list[Any]], list[Any]],
        keys: Iterable[str] | None = None,
    ) -> list[Any]:
        """
        Gets the results of items (satellites, or other models keyed by their
        content, see `get_satellite_key`), computing those not cached
        together with `compute` (which gives the result of each, as the
        function would), such as when computing several at once is faster
        than one at a time. The results are not relabeled.

        Args:
            items (Iterable[Any]): The items.
            compute (Callable): A function of a list of items that gives
                the list of their results.
            keys (Iterable[str] | None): The key of each item, if computed
                already (which must identify its content, as
                `get_satellite_key` does), or `None` to compute them.

        Returns:
            list: the result of each item
        """
        items = list(items)
        keys = (
            [get_satellite_key(item) for item in items] if keys is None else list(keys)
        )
        results: dict[str, Any] = {}
        missing: dict[str, Any] = {}
        for key, item in zip(keys, items):
            if key in results or key in missing:
                continue
            try:
                results[key] = self._load(key)
                self.hits += 1
            except KeyError:
                missing[key] = item
        if missing:
            for key, result in zip(missing, compute(list(missing.values()))):
                self.misses += 1
                self._store(key, result)
                results[key] = result
        return [results[key] for key in keys]

    def clear_memory(self) -> None:
        """
        Clears the cache in memory and its statistics (not the results on
        disk, which `prune` removes of other definitions).
        """
        self._memory.clear()
        self.hits = self.misses = 0

    def __repr__(self) -> str:
        return (
            f"SatelliteCache({len(self._memory)} results, "
            + f"{self.hits} hits, {self.misses} misses)"
        )
