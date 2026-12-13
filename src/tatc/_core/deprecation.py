"""
Deprecation of the names, paths, arguments, and inputs that TAT-C will remove:
each is warned of by `deprecate`, which names the release that removes them
(`REMOVAL`), so that the release finds them all by its calls.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from .warnings import warn

REMOVAL = "4.0"
"""The release of TAT-C that removes what is deprecated."""


def deprecate(old: str, instead: str | None = None, change: str = "be removed") -> None:
    """
    Warns (with a `DeprecationWarning` that refers to the code that called
    TAT-C) that something is deprecated and will be removed (or changed) in
    `REMOVAL`.

    Args:
        old (str): What is deprecated (such as a name or an argument).
        instead (str | None): What to do instead, if anything.
        change (str): What will happen to it in `REMOVAL`.
    """
    message = f"{old} is deprecated and will {change} in TAT-C {REMOVAL}"
    warn(message if instead is None else f"{message}: {instead}", DeprecationWarning)
