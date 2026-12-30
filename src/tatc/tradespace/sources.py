"""
What the functions of a study refer to: the names that their code loads and
imports, the values that they close over, and which modules and classes are of
the study's own, rather than of TAT-C or installed. The fingerprints of studies
(see `fingerprint`) and their records (see `inventory`) both read them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import dis
import functools
import importlib
import importlib.util
import sys
import sysconfig
import types
from importlib.machinery import ModuleSpec
from pathlib import Path
from typing import Any, get_origin

TATC = "tatc"
"""The name of the package (TAT-C), whose modules definitions describe by their
source."""

ROOT = Path(__file__).resolve().parents[1]
"""The directory of the package."""

ANNOTATE = ("__annotate__", "__annotate_func__")
"""The functions of classes that compute annotations (from Python 3.14), which
close over what differs in every process."""


def is_tatc_module(module: Any) -> bool:
    """Whether a module name is of TAT-C (or is TAT-C's package)."""
    return isinstance(module, str) and (module == TATC or module.startswith(TATC + "."))


@functools.lru_cache(maxsize=1)
def _installed_directories() -> tuple[Path, ...]:
    """Gets the directories of installed modules (and the standard library)."""
    paths = sysconfig.get_paths()
    names = ("stdlib", "platstdlib", "purelib", "platlib")
    found = {Path(paths[name]).resolve() for name in names if name in paths}
    found.add(Path(sys.base_prefix).resolve())
    return tuple(sorted(found))


def is_own_module(module: Any) -> bool:
    """
    Whether a module is of the study's own: neither of TAT-C nor installed
    (such as `__main__`, or a module next to a notebook), so that its
    functions are described by their code (see the module).
    """
    if not isinstance(module, str) or is_tatc_module(module):
        return False
    if module == "__main__":
        return True
    # (without a file, built in, or not loaded)
    return is_own_file(getattr(sys.modules.get(module), "__file__", None))


@functools.lru_cache(maxsize=None)
def is_own_file(file: str | None) -> bool:
    """Whether a file (if any) is of the study's own (see `is_own_module`)."""
    if file is None:
        return False
    path = Path(file).resolve()
    return not any(path.is_relative_to(d) for d in _installed_directories())


def is_own_class(value: Any) -> bool:
    """Whether a value is a class of the study's own (see `is_own_module`), not
    a type with arguments (such as `list[float]`, a class to Python 3.10)."""
    return (
        isinstance(value, type)
        and get_origin(value) is None
        and is_own_module(value.__module__)
    )


def has_fingerprint(value: Any) -> bool:
    """Whether a value is an object that describes itself (by a method
    `__fingerprint__`, see `fingerprint`), not a class."""
    return callable(getattr(type(value), "__fingerprint__", None))


def get_wrapped(value: Any) -> types.FunctionType | None:
    """
    Gets the function that a decorator wraps (such as `functools.lru_cache`,
    or another of `functools.wraps`), if a value is such a wrapper.
    """
    if isinstance(value, (types.FunctionType, type)) or not callable(value):
        return None
    function = getattr(value, "__wrapped__", None)
    return function if isinstance(function, types.FunctionType) else None


def get_closure(function: Any) -> dict[str, Any]:
    """Gets the values that a function closes over, by name (but those that
    are not assigned yet)."""
    found = {}
    if isinstance(function, types.FunctionType):
        cells = function.__closure__ or ()
        for name, cell in zip(function.__code__.co_freevars, cells):
            try:
                found[name] = cell.cell_contents
            except ValueError:  # an empty cell
                continue
    return found


def get_attribute(module: types.ModuleType, chain: tuple[str, ...]) -> tuple[str, Any]:
    """
    Gets the value that a chain of attributes of a module reaches, through
    its submodules (stopping at the first value that is not a module), and
    the path to it, or `("", None)` if there is none.
    """
    value: Any = module
    path = []
    for name in chain:
        if not isinstance(value, types.ModuleType):
            break
        if not hasattr(value, name):
            return "", None
        value = getattr(value, name)
        path.append(name)
    return ".".join(path), value


def load_module(module: str) -> types.ModuleType | None:
    """
    Imports a module that a function of a study imports (as the function
    would), if it is of TAT-C or of the study's own (see `is_own_module`):
    `None` if it is not, or if it cannot be imported.
    """
    top = module.partition(".")[0]
    if top != TATC and top not in sys.modules:
        try:
            spec = importlib.util.find_spec(top)
        except (ImportError, ValueError):
            return None
        if spec is None or not (spec.has_location and is_own_file(spec.origin)):
            return None
    elif top != TATC and not is_own_module(top):
        return None
    try:
        return importlib.import_module(module)
    except Exception:  # pylint: disable=broad-exception-caught
        return None  # as the function finds when it is called


def find_submodule(package: types.ModuleType, name: str) -> ModuleSpec | None:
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

LOCAL_LOADS = ("LOAD_FAST", "LOAD_DEREF")
"""The beginnings of the names of the instructions that load a variable of a
function, or of one around it."""

_ATTRIBUTE_LOADS = ("LOAD_ATTR", "LOAD_METHOD")
"""The instructions that load an attribute of the value loaded before."""


def get_global_names(code: types.CodeType) -> dict[str, set[tuple[str, ...]]]:
    """
    Gets the global names a code (and its nested code) loads (not the names of
    attributes, such as `values` of `design.values`, which may be the names
    of unrelated globals), each with the chains of attributes that it loads
    of the global (such as `("score",)` of `helpers.score`).
    """
    return get_loaded_names(code, _GLOBAL_LOADS)


def get_loaded_names(
    code: types.CodeType, loads: tuple[str, ...]
) -> dict[str, set[tuple[str, ...]]]:
    """
    Gets the names that a code (and its nested code) loads by instructions
    whose names begin with any of `loads`, each with the chains of attributes
    that it loads of it (see `get_global_names`).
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
            for name, chains in get_loaded_names(constant, loads).items():
                found.setdefault(name, set()).update(chains)
    return found


def get_imported_names(code: types.CodeType) -> list[tuple[str, int, tuple[str, ...]]]:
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
            found.extend(get_imported_names(constant))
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
            if isinstance(variable, tuple):  # (see `get_loaded_names`)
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


def get_local_imports(function: types.FunctionType) -> list[tuple[str, Any]]:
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
        value: Any = load_module(module) or sys.modules.get(module)
        if value is None:
            continue
        if name is None:
            value = sys.modules[module.partition(".")[0]]
        elif name and hasattr(value, name):
            value = getattr(value, name)
        elif name:  # a submodule that is not loaded yet
            submodule = f"{module}.{name}"
            value = load_module(submodule) or sys.modules.get(submodule)
            if value is None:
                continue
        found.append((variable, value))
    return found
