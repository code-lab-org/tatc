"""
Fingerprints of the definitions of trade studies (design spaces, functions,
and settings), which key persistent results so that results computed with
other definitions are not reused.

A definition (see `get_definition`) describes the values that it is given (such
as the design space and functions of a study), and all that these refer to, as
they are in memory:

- *Values*, by their content: numbers, text, dates, containers, arrays, data
  frames, and geometries. Pydantic models (such as satellites) and dataclasses
  (such as cost models) are described by their fields, and any other object by
  its class and its state (what it gives to be copied, see
  `object.__reduce_ex__`), such as a path, a distribution, or a random
  generator.
- *Functions of the study's own* (of a notebook, or a module that is not
  installed), by their code, the values that they close over, their defaults,
  and the globals that they refer to, each described in the same way. Neither
  docstrings, comments, nor the numbers of lines change a definition.
- *Classes of the study's own*, by their bases and members, and, if pydantic
  validates them, the schema that it makes of them (with the types, defaults,
  constraints, and validators of fields).
- *TAT-C*, by the source of the modules that define what the values refer to,
  the modules that these import, and so on, with the resource files that they
  name (such as the instrument catalog). A name imported from a package depends
  on the module that defines it, not on every module of the package. Results
  are then reused after changes to TAT-C that cannot change them.
- *Installed modules*, by the names of their functions and classes.

What a definition does not see must be identified by a namespace (see
`ResultStore` and `SatelliteCache`):

- data that functions read, such as from files;
- the code and versions of installed modules other than TAT-C, but an upgrade of
  pydantic may change the description of a study's own pydantic classes; and
- objects that cannot be copied (such as connections and locks), or that raise an
  error as they are described, and objects of installed classes that lead to more
  than 10,000 others, the content of xarray data larger than 1 GiB, and the
  variables of the environment: these are described by their type (or name), and a
  store or a cache without a namespace warns of them. The state of the generators
  of `random` and `numpy.random` that a session shares is left out without a
  warning.

All of the state of an object is described, so that results are not reused after
it is edited. If a study changes it as it runs (such as an object that counts its
calls), later runs of the study reuse its evaluations, unless something else
changes, but another study with the same functions does not until the session
restarts, of which it warns. Parallel workers use the definitions of the session
that runs the study, rather than making their own from their copies. Such an object may say what identifies it by a method `__fingerprint__()`, whose
value is described in its place, as designs and caches of satellites do, and a
field of a dataclass may be left out by `metadata={"fingerprint": False}`. Cached
properties are left out, as they follow from the state of an object (those of
the study's own classes are noted once they have a value, as they may be given
one).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from typing import Any

from ._definition import Definition, compare_definitions, get_fingerprint_of
from ._values import describe_all

__all__ = [
    "Definition",
    "compare_definitions",
    "describe",
    "get_definition",
    "get_fingerprint",
    "get_fingerprint_of",
]


def describe(value: Any) -> Any:
    """
    Describes a value as plain data, as a definition describes the values it
    is given (see the module and `get_definition`).

    Args:
        value (Any): The value.

    Returns:
        Any: the description, as plain data (with the hashes of the code that
            the value refers to, if any)
    """
    described = describe_all({"value": value})
    if described.code:
        return {**described.values, "code": described.code}
    return described.values["value"]


def get_definition(*values: Any, **named: Any) -> dict:
    """
    Gets the definition of values (such as a design space and the functions
    of a study) that their fingerprint hashes (see `get_fingerprint`).

    Args:
        *values (Any): The values, described by their positions.
        **named (Any): The values, described by their names.

    Returns:
        dict: the definition, as plain data, which `compare_definitions`
            compares: the version of `python` (to which compiled code is
            tied), the descriptions of the `values` (see the module), hashes
            of the `code` that they refer to, by the paths of its functions
            within the values, and hashes of the source of the `modules` of
            TAT-C and of the `resources` that they depend on
    """
    named = {**{str(i): value for i, value in enumerate(values)}, **named}
    return Definition(named).data


def get_fingerprint(*values: Any, **named: Any) -> str:
    """
    Gets a fingerprint of values (such as a design space and the functions
    of a study): a hash of their definition (see `get_definition`), which
    changes if they do, or if the source of TAT-C that they depend on does.

    Args:
        *values (Any): The values, described by their positions.
        **named (Any): The values, described by their names.

    Returns:
        str: the fingerprint
    """
    return get_fingerprint_of(get_definition(*values, **named))
