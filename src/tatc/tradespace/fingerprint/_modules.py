"""
The modules of TAT-C that the values of a study depend on, by their source:
those that they import in turn (found without importing them), and the
resource files that these name.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import ast
import functools
from collections.abc import Iterable
from pathlib import Path

from ..hashing import digest
from ..sources import ROOT, TATC, is_tatc_module

_RESOURCES = "resources"
"""The directory of the package's resource files (data, not modules)."""


@functools.lru_cache(maxsize=1)
def get_module_files() -> dict[str, Path]:
    """
    Gets the source files of the modules of the package, by module name
    (packages by their `__init__.py`).
    """
    found = {}
    for path in sorted(ROOT.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        parts = path.relative_to(ROOT).with_suffix("").parts
        if parts[-1] == "__init__":
            parts = parts[:-1]
        found[".".join((TATC, *parts))] = path
    return found


def _is_init_module(module: str) -> bool:
    """Whether a module of TAT-C is a package (an `__init__.py`)."""
    path = get_module_files().get(module)
    return path is not None and path.name == "__init__.py"


@functools.lru_cache(maxsize=None)
def _tree(module: str) -> ast.Module:
    """Gets the syntax tree of a module of the package."""
    return ast.parse(get_module_files()[module].read_bytes())


def _absolute(module: str, node: ast.ImportFrom) -> str:
    """Gets the absolute name of the module of an import from a module."""
    if node.level == 0:
        return node.module or ""
    package = module if _is_init_module(module) else module.rpartition(".")[0]
    parts = package.split(".")
    parts = parts[: len(parts) - (node.level - 1)]
    return ".".join(parts + ([node.module] if node.module else []))


def _is_constant_node(node: ast.AST) -> bool:
    """Whether an expression is a constant (or a tuple or list of them)."""
    if isinstance(node, ast.Constant):
        return True
    return isinstance(node, (ast.Tuple, ast.List)) and all(
        _is_constant_node(item) for item in node.elts
    )


def _assigned(node: ast.stmt) -> tuple[list[str], ast.AST | None]:
    """Gets the names a statement assigns, and the value it assigns them."""
    if isinstance(node, ast.Assign):
        return [t.id for t in node.targets if isinstance(t, ast.Name)], node.value
    if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
        return [node.target.id], node.value
    return [], None


@functools.lru_cache(maxsize=None)
def _resolve_import(module: str, name: str) -> frozenset[tuple[str, str]]:
    """
    Gets what a name imported from a module of the package depends on: a
    submodule of that name, or (from a package) the module that defines it,
    following the package's imports. Items are `("module", m)`, for a module
    and those it imports, or `("file", m)`, for the source of a module only
    (a package through which a name is imported, or that defines it as a
    constant).
    """
    files = get_module_files()
    if f"{module}.{name}" in files:
        return frozenset({("module", f"{module}.{name}")})
    if module not in files:
        return frozenset()
    if not _is_init_module(module):
        return frozenset({("module", module)})
    for node in _tree(module).body:
        if isinstance(node, ast.ImportFrom):
            for alias in node.names:
                if (alias.asname or alias.name) == name:
                    source = _absolute(module, node)
                    if not is_tatc_module(source) or source == module:
                        return frozenset({("file", module)})
                    found = _resolve_import(source, alias.name)
                    return frozenset({("file", module)}) | found
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.asname == name and is_tatc_module(alias.name):
                    return frozenset({("file", module), ("module", alias.name)})
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            if node.name == name:
                return frozenset({("module", module)})
        else:
            names, value = _assigned(node)
            if name in names:
                if value is not None and _is_constant_node(value):
                    return frozenset({("file", module)})
                return frozenset({("module", module)})
    return frozenset({("module", module)})


@functools.lru_cache(maxsize=None)
def _imports(module: str) -> frozenset[tuple[str, str]]:
    """
    Gets what the imports of a module of the package (anywhere in its code)
    depend on (see `_resolve_import`).
    """
    found: set[tuple[str, str]] = set()
    for node in ast.walk(_tree(module)):
        if isinstance(node, ast.Import):
            found.update(
                ("module", alias.name)
                for alias in node.names
                if is_tatc_module(alias.name)
            )
        elif isinstance(node, ast.ImportFrom):
            source = _absolute(module, node)
            if not is_tatc_module(source):
                continue
            for alias in node.names:
                if alias.name == "*":
                    found.add(("module", source))
                else:
                    found.update(_resolve_import(source, alias.name))
    return frozenset(found)


@functools.lru_cache(maxsize=None)
def _resources_of(module: str) -> frozenset[str]:
    """
    Gets the resource files a module of the package names: if it refers to
    the directory of resources, those whose names, or the names of whose
    directories (within it), are strings of its code.
    """
    strings = {
        node.value
        for node in ast.walk(_tree(module))
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    }
    if _RESOURCES not in strings:
        return frozenset()
    directory = ROOT / _RESOURCES
    found = set()
    for path in directory.rglob("*"):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        folders = path.relative_to(directory).parts[:-1]
        if path.name in strings or any(folder in strings for folder in folders):
            found.add(path.relative_to(ROOT).as_posix())
    return frozenset(found)


def get_dependencies(modules: Iterable[str]) -> tuple[list[str], list[str]]:
    """
    Gets the modules of TAT-C (and resource files) that modules depend on:
    the modules and the modules of TAT-C they import (anywhere in their
    code), and so on, where a name imported from a package depends on the
    module that defines it (and the source of the package's `__init__.py`),
    not on every module of the package, and the resource files that these
    modules name.

    Args:
        modules (Iterable[str]): The names of the modules (others than of
            TAT-C are ignored).

    Returns:
        tuple[list[str], list[str]]: the names of the modules, and the paths
            of the resource files (within the package)
    """
    files = get_module_files()
    whole: set[str] = set()
    sources: set[str] = set()
    pending = [module for module in modules if is_tatc_module(module)]
    while pending:
        module = pending.pop()
        if module in whole or module not in files:
            continue
        whole.add(module)
        for kind, other in _imports(module):
            if kind == "module":
                pending.append(other)
            else:
                sources.add(other)
    resources = set().union(*(_resources_of(module) for module in whole))
    # the trees are no longer needed: what they give is kept
    _tree.cache_clear()
    return sorted(whole | sources), sorted(resources)


@functools.lru_cache(maxsize=None)
def _hash_content(path: Path, modified: int, size: int) -> str:
    del modified, size  # keys of the cache, so that a changed file is hashed again
    # with the same line endings on any computer, as git may convert those of
    # its checkouts (which in a file that is not of text changes nothing else)
    return digest(path.read_bytes().replace(b"\r\n", b"\n"), 16)


def hash_file(path: Path) -> str:
    """Gets a hash of the content of a file, whatever its line endings
    (computed again if it changes)."""
    status = path.stat()
    return _hash_content(path, status.st_mtime_ns, status.st_size)
