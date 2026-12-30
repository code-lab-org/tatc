"""
Definitions of studies: the descriptions of their values, and the hashes of
the code that they depend on, by which stored results are found, compared, and
told to be stale (see `tatc.tradespace.fingerprint`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
import json
import sys
from collections.abc import Callable, Mapping
from typing import Any

from ..._core.warnings import warn as _warn
from ..hashing import canonical, digest
from ..sources import ROOT
from ._modules import get_dependencies, get_module_files, hash_file
from ._values import describe_all

_DESCRIBERS = ("tatc.tradespace.fingerprint", "tatc.tradespace.sources")
"""The modules that describe studies, which change their results only by the
descriptions that they give, and so are not among those they depend on."""

_SHORT = 40
"""The longest value shown in a difference between definitions."""

_REMEDY = (
    "give the class a method __fingerprint__ (which returns what identifies its "
    "objects)"
)


class Definition:
    """
    The definition of values, such as those of a study.

    Args:
        values (Mapping[str, Any]): The values, by name.

    Attributes:
        data (dict): The definition, as plain data (see `get_definition`).
        unseen (tuple[str, ...]): The paths (and types) of the values that it
            does not see, as they cannot be described (such as connections).
    """

    def __init__(self, values: Mapping[str, Any]):
        describer, described = describe_all(values)
        modules, resources = get_dependencies(describer.modules)
        files = get_module_files()
        self.data: dict[str, Any] = {
            "python": f"{sys.implementation.name} "
            + f"{sys.version_info[0]}.{sys.version_info[1]}",
            "values": described,
            "code": describer.code,
            "modules": {
                module: hash_file(files[module])
                for module in modules
                if not module.startswith(_DESCRIBERS)
            },
            "resources": {path: hash_file(ROOT / path) for path in resources},
        }
        self.unseen = tuple(describer.unseen)

    @functools.cached_property
    def fingerprint(self) -> str:
        """str: The fingerprint: a hash of the definition."""
        return get_fingerprint_of(self.data)

    def warn_unseen(self, keeper: str, results: str) -> None:
        """
        Warns of what the definition does not see, if anything, as results are
        reused although it changes.

        Args:
            keeper (str): What keeps the results (such as `"the store"`).
            results (str): The results that it keeps (such as `"evaluations"`).
        """
        warn_unseen(self.unseen, keeper, results)


def get_fingerprint_of(definition: dict) -> str:
    """Gets the fingerprint of a definition, as plain data."""
    return digest(canonical(definition), 16)


def warn_unseen(unseen: tuple[str, ...], keeper: str, results: str) -> None:
    """Warns of values that definitions do not see (see
    `Definition.warn_unseen`), if any."""
    if unseen:
        _warn(
            "the functions refer to values that their fingerprint does not see: "
            + f"{_list(unseen)}. If these change, {keeper} gives the {results} of "
            + f"their former values: {_REMEDY}, or {keeper} a namespace that "
            + "changes with them"
        )


def warn_changed(before: Definition, values: Mapping[str, Any]) -> None:
    """
    Warns of what a study changed of its values as it ran, if anything, by which
    a store does not find the evaluations of the run again in the same session.
    It neither reads the source of TAT-C again nor raises errors, as the results
    of the run are not returned yet.
    """
    try:
        describer, described = describe_all(values)
    except Exception:  # pylint: disable=broad-exception-caught
        return
    changes = compare_definitions(
        {name: before.data[name] for name in ("values", "code")},
        {"values": described, "code": describer.code},
    )
    if changes:
        _warn(
            "the study changed values that its functions refer to as it ran: "
            + "; ".join(changes)
            + ". Until the session restarts, the store does not reuse the "
            + f"evaluations of this run. If these do not change results, {_REMEDY}"
        )


def _list(names: tuple[str, ...], limit: int = 5) -> str:
    listed = ", ".join(names[:limit])
    more = len(names) - limit
    return f"{listed}, and {more} more" if more > 0 else listed


# comparisons


def compare_definitions(before: dict, after: dict, limit: int = 5) -> list[str]:
    """
    Compares definitions (see `get_definition`), as to explain why results
    of one are not reused by the other: the version of Python, the values
    that differ (by their path in the description, such as
    `evaluate.closure.offset: 0.0 -> 1.0`), the functions whose code differs
    (such as `evaluate.code`), and the modules of TAT-C (and resource files)
    whose source differs, or that only one depends on.

    Args:
        before (dict): A definition.
        after (dict): Another definition.
        limit (int): The most differences listed (and a count of others).

    Returns:
        list[str]: the differences (none if the definitions are the same)
    """
    found = []
    if before.get("python") != after.get("python"):
        found.append(f"python: {before.get('python')} -> {after.get('python')}")
    if is_former(before) != is_former(after):
        return found + ["the format of definitions (of another version of TAT-C)"]
    found += _compare_values(before.get("values", {}), after.get("values", {}), "")
    # (functions that only one has are among the differences of the values)
    old, new = before.get("code", {}), after.get("code", {})
    found += [f"{path}.code" for path in sorted(old) if old[path] != new.get(path)]
    for kind, label in (("modules", "module"), ("resources", "resource")):
        old, new = before.get(kind, {}), after.get(kind, {})
        for name in sorted(set(old) | set(new)):
            if name not in old:
                found.append(f"{label} {name} (added)")
            elif name not in new:
                found.append(f"{label} {name} (removed)")
            elif old[name] != new[name]:
                found.append(f"{label} {name}")
    if len(found) > limit:
        return found[:limit] + [f"{len(found) - limit} more"]
    return found


def _compare_values(before: Any, after: Any, path: str) -> list[str]:
    """
    Gets the differences between descriptions, by the path to each value
    that differs (and the values, if they are short).
    """
    if before == after:
        return []
    if isinstance(before, dict) and isinstance(after, dict):
        found = []
        for key in sorted(set(before) | set(after), key=str):
            inner = f"{path}.{key}" if path else str(key)
            if key not in before:
                found.append(f"{inner} (added)")
            elif key not in after:
                found.append(f"{inner} (removed)")
            else:
                found.extend(_compare_values(before[key], after[key], inner))
        return found
    if (
        isinstance(before, list)
        and isinstance(after, list)
        and len(before) == len(after)
    ):
        found = []
        for i, (old, new) in enumerate(zip(before, after)):
            found.extend(_compare_values(old, new, f"{path}[{i}]"))
        return found
    path = path or "values"
    texts = [_show(before), _show(after)]
    if any(isinstance(v, (dict, list)) for v in (before, after)) or (
        max(map(len, texts)) > _SHORT
    ):
        return [path]
    return [f"{path}: {texts[0]} -> {texts[1]}"]


def _show(value: Any) -> str:
    return value if isinstance(value, str) else json.dumps(value, default=str)


# stale results


def is_former(definition: dict | None) -> bool:
    """Whether a definition is of the format of a former version of TAT-C,
    which describes values otherwise."""
    return definition is not None and "code" not in definition


def find_stale(
    definition: dict,
    others: Mapping[Any, dict | None],
    count: Callable[[Any], int],
) -> dict[Any, int]:
    """
    Gets the results of the same study (or function) as a definition with
    other code (of its functions, of TAT-C, or of Python), which are not
    reused: the keys of the other definitions (such as the contexts of a
    store, or the folders of a cache) that have the same values but other
    code, in their order, with their numbers of results (by `count`, a
    function of a key, 0 for a definition kept without results). The results
    of other studies (such as variants of other settings, or whose functions
    have other literals) are not stale, as studies share stores and caches
    freely, and definitions that are `None` (unknown) are of no study.
    """
    return {
        key: count(key)
        for key, other in others.items()
        if other is not None
        and not is_former(other)
        and other["values"] == definition["values"]
    }


def warn_others(
    definition: dict,
    others: Mapping[Any, dict | None],
    count: Callable[[Any], int],
    *,
    keeper: str,
    results: str,
    by: str,
    prune: str,
    clear: str,
    once: Callable[[], bool] = lambda: True,
) -> None:
    """
    Warns (at the user's call) of results that are not reused: those of the
    same study (or function) as a definition with other code (see
    `find_stale`), with the differences of the latest of their definitions (see
    `compare_definitions`), or else those of a former version of TAT-C, whose
    definitions do not say whether they are (see `is_former`).

    Args:
        definition (dict): The definition (see `get_definition`).
        others (Mapping[Any, dict | None]): The other definitions, by key, the
            latest first (see `find_stale`).
        count (Callable[[Any], int]): Gives the number of results of a key.
        keeper (str): What keeps the results (such as `"the store"`).
        results (str): The results that it keeps (such as `"evaluations"`).
        by (str): What they are of (such as `"this study"`).
        prune (str): How to remove those with other code.
        clear (str): How to remove those of a former version.
        once (Callable[[], bool]): A function called before warning that gives
            whether to warn (such as only for the first of the parallel workers
            of a study).
    """
    stale = find_stale(definition, others, count)
    latest = next((key for key, number in stale.items() if number), None)
    former = sum(count(key) for key, other in others.items() if is_former(other))
    if latest is not None and once():
        _warn(
            f"{keeper} has {sum(stale.values())} {results} by {by} with other code, "
            + f"which are not reused ({prune}); the latest differs in: "
            + "; ".join(compare_definitions(others[latest], definition))
        )
    elif latest is None and former and once():
        _warn(
            f"{keeper} has {former} {results} of an earlier version of TAT-C, which "
            + f"described studies otherwise, and are not reused ({clear})"
        )
