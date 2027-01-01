"""
Unit tests for the structure of the trade space module: the general modules
of trade studies do not depend on those of constellations and missions (in
`tatc.tradespace.missions`), and the modules import each other without
cycles.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import ast
import unittest
from pathlib import Path

import tatc.tradespace

PACKAGE = Path(tatc.tradespace.__file__).parent

MISSIONS = "missions"
"""The subpackage of constellations and their missions."""

SEPARATE = ("spares", "responses")
"""The subpackages of missions on which its other modules do not depend: the plans of
spares, and the responses to events."""


def _get_name(path: Path) -> str:
    """
    Gets the name of a module of the package, relative to the package (such
    as `study` or `missions.cost`).
    """
    return ".".join(path.relative_to(PACKAGE).with_suffix("").parts)


def _imports(path: Path) -> set[str]:
    """
    Gets the modules of the package (by their names relative to the package)
    that a module imports when it runs (at the top or within functions, not
    only for type checking).
    """
    name = _get_name(path)
    base = name.split(".")[:-1]  # the subpackage of the module
    found: set[str] = set()

    def visit(node: ast.AST) -> None:
        if (
            isinstance(node, ast.If)
            and getattr(node.test, "id", None) == "TYPE_CHECKING"
        ):
            return
        if isinstance(node, ast.ImportFrom) and 0 < node.level <= len(base) + 1:
            parent = base[: len(base) - node.level + 1]
            module = parent + (node.module.split(".") if node.module else [])
            for alias in node.names:
                submodule = ".".join(module + [alias.name])
                if (PACKAGE / Path(*submodule.split("."))).with_suffix(".py").exists():
                    found.add(submodule)
                elif module:
                    found.add(".".join(module))
        for child in ast.iter_child_nodes(node):
            visit(child)

    visit(ast.parse(path.read_text(encoding="utf-8")))
    return found


class TestLayering(unittest.TestCase):
    """
    Unit tests for the dependencies between the modules of trade studies.
    """

    def setUp(self):
        self.modules = {
            _get_name(path): _imports(path)
            for path in PACKAGE.rglob("*.py")
            if path.stem != "__init__"
        }

    def test_general_modules(self):
        """General modules do not import those of constellations and missions."""
        general = [m for m in self.modules if not m.startswith(f"{MISSIONS}.")]
        self.assertIn("study", general)
        for module in sorted(general):
            with self.subTest(module=module):
                self.assertFalse(
                    {m for m in self.modules[module] if m.split(".")[0] == MISSIONS}
                )

    def test_mission_modules(self):
        """The subpackage of missions holds the modules of missions."""
        self.assertIn(f"{MISSIONS}.mission", self.modules)
        # their imports of the general modules resolve to them
        self.assertIn("study", self.modules[f"{MISSIONS}.observations"])

    def test_separate_packages(self):
        """Plans of spares and responses to events are on top of the other modules."""
        for package in SEPARATE:
            prefix = f"{MISSIONS}.{package}."
            self.assertTrue([m for m in self.modules if m.startswith(prefix)])
            for module, imported in sorted(self.modules.items()):
                if not module.startswith(prefix):
                    with self.subTest(package=package, module=module):
                        self.assertFalse({m for m in imported if m.startswith(prefix)})

    def test_no_cycles(self):
        """Modules import each other without cycles."""
        state: dict[str, str] = {}

        def visit(module: str, path: list[str]) -> None:
            if state.get(module) == "done":
                return
            if state.get(module) == "visiting":
                self.fail(f"import cycle: {' -> '.join(path + [module])}")
            state[module] = "visiting"
            for imported in sorted(self.modules.get(module, ())):
                visit(imported, path + [module])
            state[module] = "done"

        for module in sorted(self.modules):
            visit(module, [])
