"""
Persistent stores of the results of trade studies, so that a study that is
interrupted resumes where it stopped, and a study that is extended (with
more designs or replicates) evaluates only what is new.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import base64
import json
import math
import os
import pickle
import sqlite3
from collections.abc import Callable, Iterable
from contextlib import closing
from datetime import date, datetime, time, timedelta, timezone
from pathlib import Path
from time import monotonic
from typing import Any

import numpy as np
import pandas as pd

from .._core.warnings import warn as _warn
from .hashing import canonical

_RESULTS_TABLE = (
    "CREATE TABLE IF NOT EXISTS results (namespace TEXT, context TEXT, "
    + "design TEXT, replicate INTEGER, variant TEXT, records TEXT, "
    + "PRIMARY KEY (namespace, context, design, replicate, variant))"
)
"""The table of the records of evaluations."""

_FLUSH_SECONDS = 1.0
"""The seconds for which evaluations wait to be added to a store together (see
`_Buffer`)."""

_JSON = (bool, int, str)
"""Types whose values are kept as they are in JSON (exactly these types)."""


def _pickled(value: Any) -> Any:
    """Encodes a value that JSON cannot hold, pickled."""
    return {"$pickle": base64.b64encode(pickle.dumps(value)).decode("ascii")}


def _encode(value: Any, other: Callable[[Any], Any] = _pickled) -> Any:
    """
    Encodes a value as JSON data: plain values as they are, and others
    tagged (as `{"$tag": data}`), so that they are decoded exactly (numpy
    scalars as Python's), or by `other` if JSON cannot hold them (pickled).
    """
    # pylint: disable=too-many-return-statements
    kind = type(value)
    if value is None or kind in _JSON:
        return value
    if kind is float:
        return value if math.isfinite(value) else {"$float": repr(value)}
    if isinstance(value, np.generic):
        # (numpy gives the integers of its times of nanoseconds, not times)
        times = isinstance(value, (np.datetime64, np.timedelta64))
        item = value if times else value.item()
        if type(item) in (*_JSON, float):
            return _encode(item, other)
    elif kind is list:
        return [_encode(item, other) for item in value]
    elif kind is tuple:
        return {"$tuple": [_encode(item, other) for item in value]}
    elif kind is dict:
        if all(type(key) is str and not key.startswith("$") for key in value):
            return {key: _encode(item, other) for key, item in value.items()}
        pairs = [[_encode(k, other), _encode(v, other)] for k, v in value.items()]
        return {"$dict": pairs}
    elif kind is datetime and value.tzinfo in (None, timezone.utc):
        return {"$datetime": value.isoformat()}
    elif kind is date:
        return {"$date": value.isoformat()}
    elif kind is time and value.tzinfo is None:
        return {"$time": value.isoformat()}
    elif kind is timedelta:
        return {"$timedelta": [value.days, value.seconds, value.microseconds]}
    return other(value)


def _decode_array(parts: Any) -> np.ndarray:
    """Decodes an array from its type, shape, and items (see
    `tatc.tradespace.archives`, as a store pickles its arrays)."""
    dtype, shape, items = parts
    array = np.empty(len(items), dtype=dtype)
    for i, item in enumerate(items):
        array[i] = _decode(item)
    return array.reshape(shape)


def _unpickle(text: str) -> Any:
    """Decodes a pickled value (see `_encode`)."""
    return pickle.loads(base64.b64decode(text))


_DECODERS: dict[str, Callable[[Any], Any]] = {
    "$float": float,
    "$datetime": datetime.fromisoformat,
    "$date": date.fromisoformat,
    "$time": time.fromisoformat,
    "$timedelta": lambda parts: timedelta(*parts),
    "$array": _decode_array,
}


def _decode(
    value: Any,
    unpickle: Callable[[str], Any] = _unpickle,
    unpickle_key: Callable[[str], Any] = _unpickle,
) -> Any:
    """Decodes a value from JSON data (see `_encode`), and pickled values
    within it by a function, or by another if within the keys of mappings."""
    # pylint: disable=too-many-return-statements
    if isinstance(value, list):
        return [_decode(item, unpickle, unpickle_key) for item in value]
    if isinstance(value, dict):
        if len(value) == 1:
            tag, data = next(iter(value.items()))
            if tag == "$pickle":
                return unpickle(data)
            if tag == "$tuple":
                return tuple(_decode(data, unpickle, unpickle_key))
            if tag == "$dict":
                return {
                    _decode(key, unpickle_key, unpickle_key): _decode(
                        item, unpickle, unpickle_key
                    )
                    for key, item in data
                }
            if tag in _DECODERS:
                return _DECODERS[tag](data)
        return {
            key: _decode(item, unpickle, unpickle_key) for key, item in value.items()
        }
    return value


class ResultStore:
    """
    A store of the records of the evaluations of a study (see `Study.run`),
    by the key of each design, its replicate, and the variant of the
    replicate, in a SQLite database file. The variant of a plain replicate
    is `""`; that of a replicate whose parameters are drawn as in other
    replicates (see `Study.run`), or that is evaluated in a scenario (see
    `Study`), names the shift and a hash of the overrides of the scenario
    (by their content, not the scenario's name), so that the evaluations of
    a scenario are those of any scenario of the same overrides, and a
    scenario without overrides shares the evaluations of plain replicates.

    Records are also keyed by a `context`: a study gives its fingerprint,
    which changes with its definition (see `Study.fingerprint` for what it
    describes), so that records computed with other definitions are not
    reused. The store keeps the definition of each context,
    from which a study explains why it does not reuse records (see
    `compare_definitions`). What a fingerprint cannot describe (such as data
    that the functions read from files, and the code of modules other than
    TAT-C's that they call) a `namespace` identifies, which must change
    whenever it does. Studies of other definitions (such as variants of a
    study) may share a namespace, as their fingerprints keep their records
    apart, and several namespaces may share a file.

    Records are kept as JSON (in the column `records` of the table `results`,
    a list of records per evaluation), which other tools can read: numbers
    (numpy's as Python's), strings, and booleans as they are, and other
    values (such as infinite numbers, dates and times, and tuples) tagged,
    as `{"$tag": data}`, so that they are read exactly as they were written
    (or pickled, as `{"$pickle": data}`, if JSON cannot hold them).

    A study reads and writes the store (see `Study.run`), and removes the
    records of its definitions with other code (see `Study.prune`); `len`
    counts the records of the namespace, and `clear` removes them::

        study = Study(space, build, evaluate, store=ResultStore("results.sqlite"))

    The parts of a study may be evaluated on several computers, each with a
    store of its own, such as in the jobs of a cluster (which should not share
    a file, as databases on network drives may be damaged), and then merged
    (see `merge`)::

        store = ResultStore("results.sqlite")
        store.merge("job-1.sqlite", "job-2.sqlite")
        results = study.run()  # which evaluates only what no job did

    `studies` lists the studies whose evaluations the store has, and `results`
    gives those of one without its code.

    Open only stores that you trust: reading a pickled value may run code.

    Args:
        path (str | os.PathLike): The database file (created if needed).
        namespace (str): An identifier of what the fingerprints of the
            studies cannot see (such as data they read from files), if any.
    """

    def __init__(self, path: str | os.PathLike, *, namespace: str = ""):
        self.path, self.namespace = Path(path), namespace
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with closing(self._connect()) as connection:
            connection.isolation_level = None
            connection.execute("BEGIN IMMEDIATE")
            try:
                columns = {
                    row[1] for row in connection.execute("PRAGMA table_info(results)")
                }
                if columns and "variant" not in columns:
                    # evaluations stored before replicates had variants are of
                    # plain replicates
                    connection.execute("ALTER TABLE results RENAME TO _invariant")
                    connection.execute(_RESULTS_TABLE)
                    connection.execute(
                        "INSERT INTO results SELECT namespace, context, design, "
                        + "replicate, '', records FROM _invariant"
                    )
                    connection.execute("DROP TABLE _invariant")
                connection.execute(_RESULTS_TABLE)
                connection.execute(
                    "CREATE TABLE IF NOT EXISTS definitions (namespace TEXT, "
                    + "context TEXT, definition TEXT, defined TEXT, "
                    + "PRIMARY KEY (namespace, context))"
                )
                connection.execute("COMMIT")
            except BaseException:
                connection.execute("ROLLBACK")
                raise

    def _connect(self) -> sqlite3.Connection:
        return sqlite3.connect(self.path, timeout=60)

    def _get(
        self, keys: Iterable[tuple[str, int]], context: str = "", variant: str = ""
    ) -> dict[tuple[str, int], list[dict]]:
        """
        Gets the stored records of evaluations.

        Args:
            keys (Iterable[tuple[str, int]]): The evaluations: the key of a
                design and its replicate.
            context (str): The context of the evaluations (such as the
                fingerprint of a study).
            variant (str): The variant of the replicates (`""` for plain
                replicates).

        Returns:
            dict: the records of each stored evaluation (others are omitted)
        """
        wanted = set(keys)
        found: dict[tuple[str, int], list[dict]] = {}
        if not wanted:
            return found
        # each design once, whatever its number of replicates
        designs = sorted({design for design, _ in wanted})
        replicates = [replicate for _, replicate in wanted]
        with closing(self._connect()) as connection:
            for start in range(0, len(designs), 500):
                part = designs[start : start + 500]
                marks = ",".join("?" * len(part))
                rows = connection.execute(
                    "SELECT design, replicate, records FROM results WHERE "
                    + "namespace = ? AND context = ? AND variant = ? "
                    + f"AND design IN ({marks}) AND replicate BETWEEN ? AND ?",
                    [
                        self.namespace,
                        context,
                        variant,
                        *part,
                        int(min(replicates)),
                        int(max(replicates)),
                    ],
                )
                for design, replicate, text in rows:
                    if (design, replicate) in wanted:
                        found[design, replicate] = _decode(json.loads(text))
        return found

    def _put(
        self,
        items: Iterable[tuple[str, int, list[dict]]],
        context: str = "",
        variant: str = "",
    ) -> None:
        """
        Stores the records of evaluations, replacing any stored before.

        Args:
            items (Iterable[tuple[str, int, list[dict]]]): The evaluations: the
                key of a design, its replicate, and its records.
            context (str): The context of the evaluations (such as the
                fingerprint of a study).
            variant (str): The variant of the replicates (`""` for plain
                replicates).
        """
        rows = [
            (
                self.namespace,
                context,
                design,
                int(replicate),
                variant,
                json.dumps(_encode(records), allow_nan=False),
            )
            for design, replicate, records in items
        ]
        if rows:
            with closing(self._connect()) as connection:
                with connection:
                    connection.executemany(
                        "INSERT OR REPLACE INTO results VALUES (?, ?, ?, ?, ?, ?)",
                        rows,
                    )

    def _define(self, context: str, definition: dict) -> None:
        """
        Keeps the definition of a context (such as that of a study, see
        `Study.definition`), if it is not kept already.

        Args:
            context (str): The context (such as the fingerprint of a study).
            definition (dict): Its definition (see `get_definition`).
        """
        defined = datetime.now(timezone.utc).isoformat(timespec="seconds")
        with closing(self._connect()) as connection:
            with connection:
                connection.execute(
                    "INSERT OR IGNORE INTO definitions VALUES (?, ?, ?, ?)",
                    [
                        self.namespace,
                        context,
                        canonical(definition),
                        defined,
                    ],
                )

    def _definition(self, context: str) -> dict | None:
        """
        Gets the definition of a context (see `_define`).

        Args:
            context (str): The context.

        Returns:
            dict | None: the definition, or `None` if it is not kept
        """
        with closing(self._connect()) as connection:
            row = connection.execute(
                "SELECT definition FROM definitions WHERE namespace = ? AND context = ?",
                [self.namespace, context],
            ).fetchone()
        return None if row is None else json.loads(row[0])

    def _contexts(self) -> dict[str, int]:
        """
        Gets the contexts of the namespace: those of its stored evaluations
        and of its kept definitions (see `_define`, such as of a study whose
        evaluations all failed), in the order they were defined (those not
        defined first).

        Returns:
            dict[str, int]: the number of evaluations of each context (0 for
                a definition without evaluations)
        """
        with closing(self._connect()) as connection:
            rows = connection.execute(
                "SELECT c.context, COALESCE(r.evaluations, 0) FROM "
                + "(SELECT context FROM results WHERE namespace = ? UNION "
                + "SELECT context FROM definitions WHERE namespace = ?) AS c "
                + "LEFT JOIN (SELECT context, COUNT(*) AS evaluations FROM results "
                + "WHERE namespace = ? GROUP BY context) AS r ON r.context = c.context "
                + "LEFT JOIN definitions AS d ON d.namespace = ? "
                + "AND d.context = c.context "
                + "ORDER BY d.defined, d.rowid, c.context",
                [self.namespace] * 4,
            ).fetchall()
        return dict(rows)

    def __len__(self) -> int:
        return sum(self._contexts().values())

    def _remove(self, contexts: str | Iterable[str]) -> int:
        """
        Removes the stored records (and definitions) of contexts of the
        namespace, such as those of earlier definitions of a study (see
        `Study.prune`, which removes those of the study with other code,
        also of definitions without records, and not those of other studies
        that share the namespace).

        Args:
            contexts (str | Iterable[str]): The contexts.

        Returns:
            int: the number of evaluations removed
        """
        contexts = [contexts] if isinstance(contexts, str) else list(contexts)
        removed = 0
        with closing(self._connect()) as connection:
            with connection:
                for context in contexts:
                    removed += connection.execute(
                        "DELETE FROM results WHERE namespace = ? AND context = ?",
                        [self.namespace, context],
                    ).rowcount
                    connection.execute(
                        "DELETE FROM definitions WHERE namespace = ? AND context = ?",
                        [self.namespace, context],
                    )
        return removed

    def clear(self) -> None:
        """
        Removes the stored records (and definitions) of the namespace (of
        every context).
        """
        with closing(self._connect()) as connection:
            with connection:
                for table in ("results", "definitions"):
                    connection.execute(
                        f"DELETE FROM {table} WHERE namespace = ?", [self.namespace]
                    )

    def merge(self, *others: ResultStore | str | os.PathLike) -> int:
        """
        Adds the evaluations of other stores of the same namespace, such as
        those of parts of a study that ran on other computers. An evaluation
        that this store has already is kept as it is. A study reuses the
        evaluations of the same definition only (see `Study.fingerprint`),
        so the computers need the same versions of Python and of TAT-C, and
        the same code of the study (whose files may differ in their line
        endings, as those of a checkout by git on Windows do).

        Args:
            *others (ResultStore | str | os.PathLike): The other stores, or
                the paths of their files.

        Returns:
            int: the number of evaluations added

        Raises:
            FileNotFoundError: if there is no file of a path.
            ValueError: if a store has another namespace, or is this one.
        """
        stores = [self._as_other(other) for other in others]  # checks them all
        added = 0
        for other in stores:
            # pylint: disable-next=protected-access
            if not other._contexts():
                _warn(
                    f"no evaluations of namespace {self.namespace!r} to merge "
                    + f"from {str(other.path)!r}"
                )
            with closing(self._connect()) as connection:
                connection.execute("ATTACH DATABASE ? AS other", [str(other.path)])
                with connection:
                    added += connection.execute(
                        "INSERT OR IGNORE INTO main.results SELECT * FROM "
                        + "other.results WHERE namespace = ? ORDER BY rowid",
                        [self.namespace],
                    ).rowcount
                    connection.execute(
                        "INSERT OR IGNORE INTO main.definitions SELECT * FROM "
                        + "other.definitions WHERE namespace = ? ORDER BY rowid",
                        [self.namespace],
                    )
        return added

    def _as_other(self, other: ResultStore | str | os.PathLike) -> ResultStore:
        """
        Gets another store to merge (see `merge`), of this store's namespace
        if given by its path.
        """
        if not isinstance(other, ResultStore):
            if not Path(other).is_file():  # (which opening would create)
                raise FileNotFoundError(f"no store {os.fspath(other)!r}")
            other = ResultStore(other, namespace=self.namespace)
        if other.namespace != self.namespace:
            raise ValueError(
                f"the store {str(other.path)!r} has namespace {other.namespace!r}, "
                + f"not {self.namespace!r}, by which its evaluations differ"
            )
        if os.path.samefile(self.path, other.path):
            raise ValueError("a store cannot be merged into itself")
        return other

    def studies(self) -> pd.DataFrame:
        """
        Lists the studies (of the namespace) whose evaluations the store has:
        a row for each definition of a study, as a study changes (such as its
        code, or the versions of TAT-C and of Python).

        Returns:
            pandas.DataFrame: the `fingerprint` of each study (see
                `Study.fingerprint`), when it first ran with the store
                (`defined`, missing if not known), the version of `python`,
                and the numbers of its `designs` and `evaluations` (of
                replicates and scenarios), in the order they first ran
        """
        with closing(self._connect()) as connection:
            counts = dict(
                connection.execute(
                    "SELECT context, COUNT(DISTINCT design) FROM results "
                    + "WHERE namespace = ? GROUP BY context",
                    [self.namespace],
                ).fetchall()
            )
            defined = dict(
                connection.execute(
                    "SELECT context, defined FROM definitions WHERE namespace = ?",
                    [self.namespace],
                ).fetchall()
            )
        contexts = self._contexts()
        return pd.DataFrame(
            {
                "fingerprint": list(contexts),
                "defined": pd.to_datetime(
                    [defined.get(context) for context in contexts], utc=True
                ),
                "python": [
                    (self._definition(context) or {}).get("python")
                    for context in contexts
                ],
                "designs": [counts.get(context, 0) for context in contexts],
                "evaluations": list(contexts.values()),
            }
        )

    def results(self, fingerprint: str | None = None) -> pd.DataFrame:
        """
        Gets the evaluations of a study that the store has, without the code
        of the study, such as to look at those of an earlier version of it. Of
        a study at hand, `Study.run` gives them in the order of its designs,
        with their descriptions and the names of its scenarios.

        Args:
            fingerprint (str | None): The fingerprint of the study (see
                `studies`), or `None` for the only study of the store.

        Returns:
            pandas.DataFrame: the results, as of `Study.run`: a row for each
                record of an evaluation, by design (in the order they were
                stored) and replicate. As a store knows scenarios by their
                values, the `scenario` of an evaluation in one is a hash of
                them (`""` of one without any). Evaluations with parameters
                drawn as in other replicates (see the `shift` of `Study.run`)
                are left out. A value that cannot be read, as its type is
                defined by code that is not at hand (such as an enumeration
                of the study), is missing, with a warning. Such a key of a
                mapping is text (`"<unreadable 1>"`), numbered to tell it from
                others.

        Raises:
            KeyError: if the store has no study of the fingerprint.
            ValueError: if no fingerprint is given and the store has several
                studies, or none.
        """
        contexts = self._contexts()
        if fingerprint is None:
            if len(contexts) != 1:
                raise ValueError(
                    f"the store has {len(contexts)} studies: give the fingerprint "
                    + f"of one of {list(contexts)}"
                    if contexts
                    else "the store has no studies"
                )
            fingerprint = next(iter(contexts))
        elif fingerprint not in contexts:
            raise KeyError(f"no study {fingerprint!r}: the store has {list(contexts)}")
        with closing(self._connect()) as connection:
            rows = connection.execute(
                "SELECT design, replicate, variant, records FROM results "
                + "WHERE namespace = ? AND context = ? ORDER BY rowid",
                [self.namespace, fingerprint],
            ).fetchall()
        variants = {row[2]: json.loads(row[2] or "{}") for row in rows}
        rows = [row for row in rows if "shift" not in variants[row[2]]]
        order = {
            design: i for i, design in enumerate(dict.fromkeys(r[0] for r in rows))
        }
        scenarios = {row[2]: variants[row[2]].get("scenario", "") for row in rows}
        rows.sort(key=lambda row: (order[row[0]], scenarios[row[2]], row[1]))
        errors: list[Exception] = []

        def unpickle(text: str) -> Any:
            try:
                return _unpickle(text)
            except Exception as error:  # pylint: disable=broad-exception-caught
                errors.append(error)
                return None

        unreadable: dict[str, str] = {}

        def unpickle_key(text: str) -> Any:
            count = len(errors)
            key = unpickle(text)
            if len(errors) == count:
                return key
            return unreadable.setdefault(text, f"<unreadable {len(unreadable) + 1}>")

        records = []
        for _, _, variant, text in rows:
            for record in _decode(json.loads(text), unpickle, unpickle_key):
                items = list(record.items())
                if any(scenarios.values()):
                    # after the design and its replicate, as of `Study.run`
                    items.insert(2, ("scenario", scenarios[variant]))
                records.append(dict(items))
        if errors:
            _warn(
                f"{len(errors)} values cannot be read without the code that defines "
                + f"their types, and are missing ({type(errors[0]).__name__}: {errors[0]})"
            )
        if not records:
            return pd.DataFrame(columns=["design", "replicate"])
        return pd.DataFrame.from_records(records)

    def __repr__(self) -> str:
        return (
            f"ResultStore({str(self.path)!r}, namespace={self.namespace!r}: "
            + f"{len(self)} evaluations)"
        )


class _Buffer:
    """
    The records of evaluations on their way to a store (or none), in a
    context: added together, at most every `_FLUSH_SECONDS` (each costs a
    transaction, which takes longer than a quick evaluation), and as the
    buffer (a context manager) exits, also by an error or an interruption.

    Args:
        store (ResultStore | None): The store.
        context (str): The context of the evaluations.
    """

    def __init__(self, store: ResultStore | None, context: str):
        self.store, self.context = store, context
        self.waiting: dict[str, list[tuple[str, int, list[dict]]]] = {}
        self.flushed = monotonic()

    def __enter__(self) -> _Buffer:
        return self

    def __exit__(self, *_: Any) -> None:
        self.flush()

    def put(self, design: str, replicate: int, records: list[dict], variant: str):
        """Adds the records of an evaluation (as a variant of its replicate)."""
        if self.store is None:
            return
        self.waiting.setdefault(variant, []).append((design, replicate, records))
        if monotonic() - self.flushed >= _FLUSH_SECONDS:
            self.flush()

    def flush(self) -> None:
        """Adds the evaluations that wait to the store."""
        waiting, self.waiting = self.waiting, {}
        for variant, items in waiting.items():
            # pylint: disable-next=protected-access
            self.store._put(items, self.context, variant)
        self.flushed = monotonic()
