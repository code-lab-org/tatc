"""
Modules of TAT-C that moved to subpackages, which their former paths import
(with a `DeprecationWarning`) until those paths are removed in TAT-C 4.0.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import importlib
import importlib.abc
import importlib.machinery
import sys
from types import ModuleType
from typing import Any

from .deprecation import deprecate

_MISSIONS = [
    "cache",
    "cashflows",
    "constellations",
    "cost",
    "deployment",
    "events",
    "expectations",
    "failures",
    "histories",
    "mission",
    "observations",
    "plans",
    "simulation",
    "staging",
    "stations",
]

_COMMUNICATIONS = [
    "broadband",
    "capacity",
    "commanding",
    "contact_scheduling",
    "data_flow",
    "latency_sampling",
    "link_sampling",
]

MOVED = {
    **{f"tatc.tradespace.{m}": f"tatc.tradespace.missions.{m}" for m in _MISSIONS},
    **{
        f"tatc.analysis.{m}": f"tatc.analysis.communications.{m}"
        for m in _COMMUNICATIONS
    },
    "tatc.utils.cache": "tatc._core.cache",
}
"""The current path of each moved module, by its former path."""


def _warn_moved(name: str) -> None:
    """
    Warns that the former path of a moved module is deprecated.
    """
    current = MOVED[name]
    deprecate(
        f"the module {name}",
        (
            "it is internal to TAT-C, with no public replacement"
            if current.startswith("tatc._core.")
            else f"import {current} (or the names of its package) instead"
        ),
    )


class _MovedModuleFinder(importlib.abc.MetaPathFinder, importlib.abc.Loader):
    """
    Finds the former path of a moved module, which it loads as the module of
    its current path (the same module object, so that its names, and objects
    pickled from it, are the same by either path).
    """

    def __init__(self) -> None:
        self._specs: dict[str, importlib.machinery.ModuleSpec] = {}

    def find_spec(
        self,
        fullname: str,
        _path: Any = None,
        _target: ModuleType | None = None,
    ) -> importlib.machinery.ModuleSpec | None:
        """
        Finds the spec of a module by name: of the former path of a moved
        module, or `None` for any other module.
        """
        if fullname not in MOVED:
            return None
        return importlib.machinery.ModuleSpec(fullname, self)

    def create_module(self, spec: importlib.machinery.ModuleSpec) -> ModuleType:
        """
        Creates the module of the former path of a moved module: the module of
        its current path, imported (with a `DeprecationWarning`).
        """
        _warn_moved(spec.name)
        module = importlib.import_module(MOVED[spec.name])
        # the import system replaces the spec of the module with that of its
        # former path, which executing it restores
        self._specs[spec.name] = module.__spec__
        return module

    def exec_module(self, module: ModuleType) -> None:
        """
        Executes nothing (the module of the current path is already executed)
        but restores the module's spec.
        """
        for name, spec in list(self._specs.items()):
            if spec.name == module.__name__:
                module.__spec__ = self._specs.pop(name)


def install() -> None:
    """
    Installs the finder of moved modules (once), after the finders of the
    import system, so that it finds only paths that no module has.
    """
    if not any(isinstance(finder, _MovedModuleFinder) for finder in sys.meta_path):
        sys.meta_path.append(_MovedModuleFinder())


def get_moved_module(package: str, name: str) -> ModuleType:
    """
    Gets a moved module as an attribute of the package of its former path
    (with a `DeprecationWarning`), raising an `AttributeError` for other
    names (of a package that has no attribute of the name).

    Args:
        package (str): The name of the package.
        name (str): The name of the attribute.

    Returns:
        types.ModuleType: the module
    """
    former = f"{package}.{name}"
    if former not in MOVED:
        raise AttributeError(f"module {package!r} has no attribute {name!r}")
    _warn_moved(former)
    module = importlib.import_module(MOVED[former])
    # an attribute of the package from now on, as if imported by its former path
    setattr(sys.modules[package], name, module)
    return module
