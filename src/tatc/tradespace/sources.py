"""
The code that the values of a study depend on (see `fingerprint`): the names
that a function refers to and imports, the modules of the study's own
(rather than installed ones), and the modules of TAT-C (by their source, and
those that they import in turn, found without importing them).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import ast
import dis
import functools
import importlib
import importlib.util
import sys
import sysconfig
import types
from collections.abc import Iterable
from importlib.machinery import ModuleSpec
from pathlib import Path
from typing import Any

from .hashing import digest

_TATC = "tatc"
"""The name of the package (TAT-C) whose modules a definition describes by
source."""

_ROOT = Path(__file__).resolve().parents[1]
"""The directory of the package."""

_RESOURCES = "resources"
"""The directory of the package's resource files (data, not modules)."""


def _is_tatc_module(module: Any) -> bool:
    """Whether a module name is of TAT-C (or is TAT-C's package)."""
    return isinstance(module, str) and (
        module == _TATC or module.startswith(_TATC + ".")
    )


@functools.lru_cache(maxsize=1)
def _installed_directories() -> tuple[Path, ...]:
    """Gets the directories of installed modules (and the standard library)."""
    paths = sysconfig.get_paths()
    names = ("stdlib", "platstdlib", "purelib", "platlib")
    found = {Path(paths[name]).resolve() for name in names if name in paths}
    found.add(Path(sys.base_prefix).resolve())
    return tuple(sorted(found))


def _is_own_module(module: Any) -> bool:
    """
    Whether a module is of the study's own: neither of TAT-C nor installed
    (such as `__main__`, or a module next to a notebook), so that its
    functions are described by their code (see the module).
    """
    if not isinstance(module, str) or _is_tatc_module(module):
        return False
    if module == "__main__":
        return True
    # (without a file, built in, or not loaded)
    return _is_own_file(getattr(sys.modules.get(module), "__file__", None))


def _is_own_file(file: str | None) -> bool:
    """Whether a file (if any) is of the study's own (see `_is_own_module`)."""
    if file is None:
        return False
    path = Path(file).resolve()
    return not any(path.is_relative_to(d) for d in _installed_directories())


def _import(module: str) -> types.ModuleType | None:
    """
    Imports a module that a function of a study imports (as the function
    would), if it is of TAT-C or of the study's own (see `_is_own_module`):
    `None` if it is not, or if it cannot be imported.
    """
    top = module.partition(".")[0]
    if top != _TATC and top not in sys.modules:
        try:
            spec = importlib.util.find_spec(top)
        except (ImportError, ValueError):
            return None
        if spec is None or not (spec.has_location and _is_own_file(spec.origin)):
            return None
    elif top != _TATC and not _is_own_module(top):
        return None
    try:
        return importlib.import_module(module)
    except Exception:  # pylint: disable=broad-exception-caught
        return None  # as the function finds when it is called


def _find_submodule(package: types.ModuleType, name: str) -> ModuleSpec | None:
    """
    Finds a submodule of a (loaded) package without loading it, as its code
    may depend on what a function does before it imports it, or change what
    is being described: `None` if there is none.
    """
    try:
        return importlib.util.find_spec(f"{package.__name__}.{name}")
    except (ImportError, ValueError):  # such as of a module, not a package
        return None


_GLOBAL_LOADS = ("LOAD_GLOBAL", "LOAD_NAME")
"""The instructions that load a global (rather than an attribute, whose names
code also lists)."""

_LOCAL_LOADS = ("LOAD_FAST", "LOAD_DEREF")
"""The beginnings of the names of the instructions that load a variable of a
function, or of one around it."""

_ATTRIBUTE_LOADS = ("LOAD_ATTR", "LOAD_METHOD")
"""The instructions that load an attribute of the value loaded before."""


def _global_names(code: types.CodeType) -> dict[str, set[tuple[str, ...]]]:
    """
    Gets the global names a code (and its nested code) loads (not the names of
    attributes, such as `values` of `design.values`, which may be the names
    of unrelated globals), each with the chains of attributes that it loads
    of the global (such as `("score",)` of `helpers.score`).
    """
    return _loaded_names(code, _GLOBAL_LOADS)


def _loaded_names(
    code: types.CodeType, loads: tuple[str, ...]
) -> dict[str, set[tuple[str, ...]]]:
    """
    Gets the names that a code (and its nested code) loads by instructions
    whose names begin with any of `loads`, each with the chains of attributes
    that it loads of it (see `_global_names`).
    """
    found: dict[str, set[tuple[str, ...]]] = {}
    instructions = list(dis.get_instructions(code))
    for i, instruction in enumerate(instructions):
        # (from Python 3.13, an instruction may store or load a variable, and then
        # load another)
        name = instruction.argval
        if instruction.opname == "STORE_FAST_LOAD_FAST":
            if "LOAD_FAST" not in loads:
                continue
        elif not instruction.opname.startswith(loads):
            continue
        if isinstance(name, tuple):
            for other in name[:-1]:
                found.setdefault(other, set())
            name = name[-1]
        chain = []
        for following in instructions[i + 1 :]:
            if following.opname not in _ATTRIBUTE_LOADS:
                break
            chain.append(following.argval)
        chains = found.setdefault(name, set())
        if chain:
            chains.add(tuple(chain))
    for constant in code.co_consts:
        if isinstance(constant, types.CodeType):
            for name, chains in _loaded_names(constant, loads).items():
                found.setdefault(name, set()).update(chains)
    return found


def _imported_names(code: types.CodeType) -> list[tuple[str, int, tuple[str, ...]]]:
    """
    Gets the imports of a code (and its nested code): the module, the level
    (of a relative import), and the names imported from it (none if it is
    imported whole).
    """
    found = []
    instructions = [
        instruction
        for instruction in dis.get_instructions(code)
        if instruction.opname != "EXTENDED_ARG"
    ]
    for i, instruction in enumerate(instructions):
        if instruction.opname == "IMPORT_NAME" and i >= 2:
            # the level and the names are loaded before the import
            level, names = instructions[i - 2].argval, instructions[i - 1].argval
            found.append((instruction.argval, level, tuple(names or ())))
    for constant in code.co_consts:
        if isinstance(constant, types.CodeType):
            found.extend(_imported_names(constant))
    return found


def _import_bindings(
    code: types.CodeType,
) -> list[tuple[str, int, str | None, str]]:
    """
    Gets the variables to which a code (and its nested code) binds what it
    imports: the module, the level (of a relative import), the name imported
    from it (or `""` for the module itself, or `None` for the package that it
    is within, as of `import a.b`), and the variable.
    """
    found = []
    instructions = [
        instruction
        for instruction in dis.get_instructions(code)
        if instruction.opname != "EXTENDED_ARG"
    ]
    module: str | None = None  # (`""` is that of `from . import a`)
    level, names, attribute = 0, None, ""
    for i, instruction in enumerate(instructions):
        if instruction.opname == "IMPORT_NAME" and i >= 2:
            module, attribute = instruction.argval, ""
            level, names = instructions[i - 2].argval, instructions[i - 1].argval
        elif instruction.opname == "IMPORT_FROM":
            attribute = instruction.argval
        elif instruction.opname.startswith("STORE_") and module is not None:
            variable = instruction.argval
            if isinstance(variable, tuple):  # (see `_loaded_names`)
                variable = variable[0]
            if names:
                found.append((module, level, attribute, variable))
            else:  # `import a.b as c` binds the module, and `import a.b` binds `a`
                whole = attribute or "." not in (module or "")
                found.append((module, level, "" if whole else None, variable))
                module = None
        elif instruction.opname == "POP_TOP" and names:
            module = None
    for constant in code.co_consts:
        if isinstance(constant, types.CodeType):
            found.extend(_import_bindings(constant))
    return found


def _local_imports(function: types.FunctionType) -> list[tuple[str, Any]]:
    """
    Gets what a function imports itself (rather than its module), by the
    variables to which it binds them, but what cannot be imported, and what
    is of installed modules that are not loaded.
    """
    found = []
    for module, level, name, variable in _import_bindings(function.__code__):
        if level:
            try:
                module = importlib.util.resolve_name(
                    "." * level + module, function.__globals__.get("__package__")
                )
            except ImportError:
                continue
        value: Any = _import(module) or sys.modules.get(module)
        if value is None:
            continue
        if name is None:
            value = sys.modules[module.partition(".")[0]]
        elif name and hasattr(value, name):
            value = getattr(value, name)
        elif name:  # a submodule that is not loaded yet
            submodule = f"{module}.{name}"
            value = _import(submodule) or sys.modules.get(submodule)
            if value is None:
                continue
        found.append((variable, value))
    return found


@functools.lru_cache(maxsize=1)
def _module_files() -> dict[str, Path]:
    """
    Gets the source files of the modules of the package, by module name
    (packages by their `__init__.py`).
    """
    found = {}
    for path in sorted(_ROOT.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        parts = path.relative_to(_ROOT).with_suffix("").parts
        if parts[-1] == "__init__":
            parts = parts[:-1]
        found[".".join((_TATC, *parts))] = path
    return found


def _is_init_module(module: str) -> bool:
    """Whether a module of TAT-C is a package (an `__init__.py`)."""
    path = _module_files().get(module)
    return path is not None and path.name == "__init__.py"


@functools.lru_cache(maxsize=None)
def _tree(module: str) -> ast.Module:
    """Gets the syntax tree of a module of the package."""
    return ast.parse(_module_files()[module].read_bytes())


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
    files = _module_files()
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
                    if not _is_tatc_module(source) or source == module:
                        return frozenset({("file", module)})
                    found = _resolve_import(source, alias.name)
                    return frozenset({("file", module)}) | found
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.asname == name and _is_tatc_module(alias.name):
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
                if _is_tatc_module(alias.name)
            )
        elif isinstance(node, ast.ImportFrom):
            source = _absolute(module, node)
            if not _is_tatc_module(source):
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
    directory = _ROOT / _RESOURCES
    found = set()
    for path in directory.rglob("*"):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        folders = path.relative_to(directory).parts[:-1]
        if path.name in strings or any(folder in strings for folder in folders):
            found.add(path.relative_to(_ROOT).as_posix())
    return frozenset(found)


def _get_dependencies(modules: Iterable[str]) -> tuple[list[str], list[str]]:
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
    files = _module_files()
    whole: set[str] = set()
    sources: set[str] = set()
    pending = [module for module in modules if _is_tatc_module(module)]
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
def _hash_file(path: Path, modified: int, size: int) -> str:
    del modified, size  # keys of the cache, so that a changed file is hashed again
    # with the same line endings on any computer, as git may convert those of
    # its checkouts (which in a file that is not of text changes nothing else)
    return digest(path.read_bytes().replace(b"\r\n", b"\n"), 16)


def _hash(path: Path) -> str:
    """Gets a hash of the content of a file, whatever its line endings
    (computed again if it changes)."""
    status = path.stat()
    return _hash_file(path, status.st_mtime_ns, status.st_size)
