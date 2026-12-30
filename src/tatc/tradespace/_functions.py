"""
Functions and classes as the inventory of a study reads them (see
`tatc.tradespace.inventory`): which are functions, and of the study's own,
their source, and what they define, close over, and are given.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import ast
import dataclasses
import functools
import inspect
import sys
import textwrap
import types
from collections.abc import Iterator
from pathlib import Path
from typing import Any

from pydantic import BaseModel

from .fingerprint import _has_contents, _wrapped
from .nodes import Node
from .sources import _ROOT, _is_own_file, _is_own_module
from .statistics import Statistic


def is_function(value: Any) -> bool:
    """
    Whether a value is a function (or a partial function or method), or an
    object that is called as one, rather than a value with fields.
    """
    if isinstance(
        value,
        (
            types.FunctionType,
            types.BuiltinFunctionType,
            types.MethodType,
            functools.partial,
        ),
    ):
        return True
    if isinstance(value, type) or not callable(value):
        return False
    return _wrapped(value) is not None or (
        not isinstance(value, (BaseModel, Node, Statistic))
        and not dataclasses.is_dataclass(value)
        and isinstance(getattr(type(value), "__call__", None), types.FunctionType)
    )


def is_own_function(function: Any) -> bool:
    """
    Whether a function is of the study's own (see `_is_own_module`), or gives
    arguments of the study's own to another (a partial function).
    """
    function = _wrapped(function) or function
    if isinstance(function, functools.partial):
        return True
    if isinstance(function, types.MethodType) and not isinstance(
        function.__self__, type
    ):
        return _is_own_module(type(function.__self__).__module__)
    if isinstance(
        function, (types.FunctionType, types.MethodType, types.BuiltinFunctionType)
    ):
        return _is_own_module(function.__module__)
    return _is_own_module(type(function).__module__)


def is_own_code(function: types.FunctionType) -> bool:
    """
    Whether the code of a function is of the study's own (see
    `_is_own_module`), rather than that of a decorator of an installed module,
    whose wrappers have the names of the modules of what they wrap.
    """
    file = function.__code__.co_filename
    return (
        _is_own_module(function.__module__)
        and _is_own_file(file)
        and not Path(file).resolve().is_relative_to(_ROOT)
    )


def is_wrapper_of_installed(function: Any) -> bool:
    """
    Whether a function is that of a decorator of an installed module that
    wraps one of the study's own, which is listed in its place.
    """
    return (
        isinstance(function, types.FunctionType)
        and _is_own_module(function.__module__)
        and not is_own_code(function)
        and isinstance(getattr(function, "__wrapped__", None), types.FunctionType)
    )


def source_of(function: types.FunctionType) -> str:
    """
    Gets the source of a function (of a lambda, the lines of its statement),
    or `""` if there is none (such as of a function that is not in a file).
    """
    try:
        # (by its code: `inspect` gives that of the function that it wraps, if any)
        return textwrap.dedent(inspect.getsource(function.__code__)).rstrip()
    except (OSError, TypeError, SyntaxError, IndentationError):
        return ""


def class_source_of(kind: type) -> str:
    """
    Gets the source of a class, or `""` if there is none. It is found by the
    methods of the class, if it has some, or else in the cells of a notebook,
    as `inspect` finds none of the classes of notebooks.
    """
    try:
        for method in methods_of(kind):
            lines, _ = inspect.findsource(method.__code__)
            line = method.__code__.co_firstlineno
            if text := _find_class("".join(lines), kind.__name__, line):
                return text
        if kind.__module__ == "__main__" and (text := _cell_source_of(kind)):
            return text
        return textwrap.dedent(inspect.getsource(kind)).rstrip()
    except (OSError, TypeError, SyntaxError, IndentationError):
        return ""


def _find_class(source: str, name: str, line: int | None = None) -> str:
    """
    Gets the source of the last class of a name in the source of a module (or
    the innermost of those around a line), or `""` if there is none.
    """
    found = [
        node
        for node in ast.walk(ast.parse(source))
        if isinstance(node, ast.ClassDef)
        and node.name == name
        and (line is None or node.lineno <= line <= (node.end_lineno or 0))
    ]
    if not found:
        return ""
    node = max(found, key=lambda node: node.lineno)
    first = min([node.lineno, *(d.lineno for d in node.decorator_list)])
    # (not by `splitlines`, which also splits at other characters than Python)
    lines = source.split("\n")[first - 1 : node.end_lineno]
    return textwrap.dedent("\n".join(lines)).rstrip()


def _cell_source_of(kind: type) -> str:
    """
    Gets the source of a class of a notebook from the last cell run that
    defines it (of which IPython keeps the source, as `_ih`), or `""` if there
    is none, or if the notebook has since given its name to another value.
    """
    names = vars(sys.modules["__main__"])
    if names.get(kind.__qualname__) is not kind:  # (or it is within another)
        return ""
    for cell in reversed(names.get("_ih") or []):
        try:
            if text := _find_class(cell, kind.__name__):
                return text
        except SyntaxError:  # of a cell that did not run
            continue
    return ""


_ANNOTATE = ("__annotate__", "__annotate_func__")
"""The functions of classes that compute annotations (from Python 3.14)."""


def methods_of(kind: type) -> Iterator[types.FunctionType]:
    """
    Gets the methods of the study's own that a class defines (and the
    functions of its properties), but those that are generated, such as the
    `__init__` of a dataclass.
    """
    for name, member in vars(kind).items():
        if isinstance(member, property):
            functions = [member.fget, member.fset, member.fdel]
        elif isinstance(member, functools.cached_property):
            functions = [member.func]
        else:
            if isinstance(member, (staticmethod, classmethod)):
                member = member.__func__
            functions = [_wrapped(member) or member]
        for function in functions:
            if not isinstance(function, types.FunctionType) or name in _ANNOTATE:
                continue
            generated = function.__code__.co_filename == "<string>" and (
                name.startswith("__") and name != "__call__"
            )
            if is_own_code(function) and not generated:
                yield function


def given_by(function: functools.partial) -> frozenset[str]:
    """Gets the names of the parameters that a partial function gives."""
    try:
        signature = inspect.signature(function.func)
        given = signature.bind_partial(*function.args, **function.keywords)
        return frozenset({*given.arguments, *function.keywords})
    except (TypeError, ValueError):  # such as of built-in functions
        return frozenset(function.keywords)


def closed_over(function: Any) -> dict[str, Any]:
    """Gets the values that a function closes over, by name."""
    if not isinstance(function, types.FunctionType):
        return {}
    cells = zip(function.__code__.co_freevars, function.__closure__ or ())
    return {name: cell.cell_contents for name, cell in cells if _has_contents(cell)}


def strings_in(code: types.CodeType) -> set[str]:
    """Gets the text in a code (and in its nested code)."""
    found = set()
    for constant in code.co_consts:
        if isinstance(constant, str):
            found.add(constant)
        elif isinstance(constant, tuple):
            found.update(item for item in constant if isinstance(item, str))
        elif isinstance(constant, types.CodeType):
            found |= strings_in(constant)
    return found
