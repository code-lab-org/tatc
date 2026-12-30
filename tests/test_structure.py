"""
Unit tests for the structure of the library: each package imports only the
packages below it, the internal core imports nothing else of the library,
and private names stay within their package, or their internal module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import ast
import subprocess
import sys
import unittest
from pathlib import Path

import tatc

PACKAGE = Path(tatc.__file__).parent

RANKS = {
    "constants": 0,
    "config": 0,
    "resources": 0,
    "_core": 1,
    "utils": 2,
    "schemas": 3,
    "analysis": 4,
    "generation": 4,
    "preprocess": 4,
    "sizing": 4,
    "catalog": 5,
    "export": 6,
    "visualization": 6,
    "tradespace": 7,
    "": 8,
}
"""
The rank of each package of the library (by its name; the root package by
an empty name): a package imports only packages of lower rank (or itself).
"""

UPWARD = {
    ("tatc.analysis.ro_sampling", "tatc.catalog.loader"): (
        "a cataloged radio occultation constellation is loaded when it is named"
    ),
    ("tatc.schemas.architecture", "tatc.analysis.architecture"): (
        "Architecture.evaluate is a shortcut to analysis.evaluate_architecture"
    ),
    ("tatc.utils.link_budget", "tatc.schemas.communication"): (
        "get_link_modes, moved to tatc.schemas, is imported by its former path "
        "(deprecated until TAT-C 4.0)"
    ),
}
"""
The imports of a package of higher rank, each made when a function is called
(not when the module is imported), by importing and imported module.
"""

PRIVATE = {
    ("tatc.analysis._evaluation", "tatc.schemas.architecture", "_field_of"): (
        "the evaluation of an architecture reads which of its fields holds a member"
    ),
    (
        "tatc.analysis.limb_sampling",
        "tatc.schemas.instrument.sounder",
        "_default_scan_direction",
    ): "limb sampling applies the default scan direction of a limb sounder",
}
"""
The private names imported from another package, by importing module,
imported module and name.
"""


def _get_module_name(path: Path) -> tuple[str, bool]:
    """
    Gets the name of a module of the library from its path, and whether it
    is a package.
    """
    parts = list(path.relative_to(PACKAGE.parent).with_suffix("").parts)
    is_package = parts[-1] == "__init__"
    if is_package:
        parts.pop()
    return ".".join(parts), is_package


def _is_type_checking(node: ast.If) -> bool:
    """
    Gets whether a condition is `TYPE_CHECKING`, whose imports are not made
    at run time.
    """
    test = node.test
    return (isinstance(test, ast.Name) and test.id == "TYPE_CHECKING") or (
        isinstance(test, ast.Attribute) and test.attr == "TYPE_CHECKING"
    )


def _get_imports(path: Path) -> list[tuple[str, str | None, int, bool]]:
    """
    Gets the imports of the library made at run time by a module: the imported
    module, the imported name (`None` for an import of the module itself), the
    line, and whether the import is made when a function is called.
    """
    module, is_package = _get_module_name(path)
    imports = []

    def visit(node: ast.AST, deferred: bool) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, ast.expr):
                continue  # expressions hold no statements
            if isinstance(child, ast.If) and _is_type_checking(child):
                for other in child.orelse:
                    visit_statement(other, deferred)
            else:
                visit_statement(child, deferred)

    def visit_statement(node: ast.AST, deferred: bool) -> None:
        if isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.split(".")[0] == "tatc":
                    imports.append((alias.name, None, node.lineno, deferred))
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = module.split(".")
                if not is_package:
                    base = base[:-1]
                base = base[: len(base) - node.level + 1]
                target = ".".join(base + ([node.module] if node.module else []))
            else:
                target = node.module or ""
            if target.split(".")[0] == "tatc":
                for alias in node.names:
                    imports.append((target, alias.name, node.lineno, deferred))
        else:
            visit(
                node,
                deferred or isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)),
            )

    visit(ast.parse(path.read_text(encoding="utf-8")), False)
    return imports


def _get_package(module: str) -> str:
    """
    Gets the package of the library (by its name) holding a module: the root
    package by an empty name.
    """
    parts = module.split(".")
    return parts[1] if len(parts) > 1 else ""


def _resolve(target: str, name: str | None) -> str:
    """
    Gets the module imported by an import of a name from a module: the named
    module if it is a submodule (or a folder of data), else the module.
    """
    if name is not None:
        path = PACKAGE.parent.joinpath(*f"{target}.{name}".split("."))
        if path.with_suffix(".py").exists() or path.is_dir():
            return f"{target}.{name}"
    return target


class TestStructure(unittest.TestCase):
    """
    Unit tests for the structure of the library.
    """

    @classmethod
    def setUpClass(cls):
        cls.modules = {
            _get_module_name(path)[0]: _get_imports(path)
            for path in sorted(PACKAGE.rglob("*.py"))
        }

    def test_packages_imported_when_used(self):
        """Importing TAT-C imports its packages only when they are used."""
        code = (
            "import sys, tatc; "
            "print(sorted(m for m in sys.modules if m.count('.') == 1 "
            "and m.startswith('tatc.') and not m.startswith('tatc._'))); "
            "tatc.analysis; print('tatc.analysis' in sys.modules)"
        )
        lines = subprocess.run(
            [sys.executable, "-c", code], capture_output=True, text=True, check=True
        ).stdout.splitlines()
        self.assertEqual(lines, ["['tatc.resources']", "True"])
        for name in tatc.__all__:
            with self.subTest(package=name):
                self.assertEqual(getattr(tatc, name).__name__, f"tatc.{name}")
                self.assertIn(name, dir(tatc))
        with self.assertRaises(AttributeError):
            getattr(tatc, "nothing")

    def test_every_package_exported(self):
        """The root package gives every public package of the library."""
        packages = {_get_package(module) for module in self.modules}
        public = {name for name in packages if name and not name.startswith("_")}
        self.assertEqual(public | {"resources"}, set(tatc.__all__))

    def test_every_package_ranked(self):
        """
        Tests that every package of the library has a rank.
        """
        self.assertLessEqual({_get_package(m) for m in self.modules}, set(RANKS))

    def test_packages_import_lower_ranks(self):
        """
        Tests that each package imports only packages of lower rank, except
        for the imports listed (made when a function is called).
        """
        upward = set()
        for module, imports in self.modules.items():
            for target, name, line, deferred in imports:
                if (target, name) == ("tatc", "__version__"):
                    continue  # set before the root package imports any other
                imported = _resolve(target, name)
                source, other = _get_package(module), _get_package(imported)
                if source == other or RANKS[other] < RANKS[source]:
                    continue
                with self.subTest(module=module, line=line, imported=imported):
                    self.assertIn((module, imported), UPWARD)
                    self.assertTrue(deferred, "an upward import is made on call")
                upward.add((module, imported))
        self.assertEqual(upward, set(UPWARD), "the list has no stale entries")

    def test_no_import_cycles(self):
        """
        Tests that modules import each other without cycles when they are
        imported (imports made when a function is called may form cycles).
        """
        imported = {
            module: sorted(
                {
                    _resolve(target, name)
                    for target, name, _, deferred in imports
                    if not deferred and (target, name) != ("tatc", "__version__")
                }
            )
            for module, imports in self.modules.items()
        }
        done: set[str] = set()

        def visit(module: str, path: list[str]) -> None:
            if module in path:
                cycle = path[path.index(module) :] + [module]
                self.fail(f"import cycle: {' -> '.join(cycle)}")
            if module not in done:
                for other in imported.get(module, ()):
                    visit(other, path + [module])
                done.add(module)

        for module in imported:
            visit(module, [])

    def test_core_imports_nothing_above(self):
        """
        Tests that the internal core imports only constants, configuration,
        and itself, of the library.
        """
        for module, imports in self.modules.items():
            if _get_package(module) != "_core":
                continue
            for target, name, line, _ in imports:
                with self.subTest(module=module, line=line):
                    self.assertIn(
                        _get_package(_resolve(target, name)),
                        {"_core", "constants", "config"},
                    )

    def test_private_names_stay_in_package(self):
        """
        Tests that no package imports a private name of another package
        (internal modules, whose names begin with an underscore, share their
        public names with the library), except for the names listed.
        """
        private = set()
        for module, imports in self.modules.items():
            for target, name, line, _ in imports:
                if name is None or not name.startswith("_") or name.startswith("__"):
                    continue
                if _get_package(module) == _get_package(target):
                    continue
                with self.subTest(module=module, line=line, name=name):
                    self.assertIn((module, target, name), PRIVATE)
                private.add((module, target, name))
        self.assertEqual(private, set(PRIVATE), "the list has no stale entries")

    def test_private_names_stay_in_internal_module(self):
        """
        Tests that no module imports a private name of an internal module
        (whose name, or that of its package, begins with an underscore): the
        names that it shares have no underscore.
        """
        for module, imports in self.modules.items():
            for target, name, line, _ in imports:
                if name is None or not name.startswith("_"):
                    continue
                if _resolve(target, name) != target:
                    continue  # the name of a module
                with self.subTest(module=module, line=line, name=name):
                    self.assertFalse(
                        any(part.startswith("_") for part in target.split("."))
                    )


if __name__ == "__main__":
    unittest.main()
