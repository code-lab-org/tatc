"""
Unit tests for the documentation: its code runs, and the names it gives exist.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import ast
import contextlib
import importlib
import inspect
import io
import re
import textwrap
import unittest
from pathlib import Path

import tatc

# the README and the guide are only in a checkout of the repository, not where the
# tests run against an installed package (such as the conda-forge build)
ROOT = Path(__file__).resolve().parents[1]
README = ROOT / "README.md"
PROJECT = ROOT / "pyproject.toml"
GUIDE = sorted((ROOT / "docs" / "guide").glob("*.rst"))
SOURCE = Path(tatc.__file__).parent


def get_examples():
    """
    Gets the code of the example of each public function and class whose
    docstring has one, by its module and name.
    """
    examples = {}
    for path in sorted(SOURCE.rglob("*.py")):
        module = ".".join(path.relative_to(SOURCE.parent).with_suffix("").parts)
        for node in ast.parse(path.read_text(encoding="utf-8")).body:
            if not isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                continue
            _, _, example = (ast.get_docstring(node) or "").partition("\nExample:\n")
            if example:
                code = textwrap.dedent(example).split("::\n", 1)[1]
                examples[module, node.name] = textwrap.dedent(code)
    return examples


def has_name(name):
    """
    Gets whether a module, or an attribute (or field) in one, has a full name.
    """
    parts = name.split(".")
    for i in range(len(parts), 0, -1):
        try:
            value = importlib.import_module(".".join(parts[:i]))
        except ImportError:
            continue
        for part in parts[i:]:
            if part in getattr(value, "__annotations__", {}) or part in getattr(
                value, "model_fields", {}
            ):
                return True
            if not hasattr(value, part):
                return False
            value = getattr(value, part)
        return True
    return False


class TestDocumentation(unittest.TestCase):
    """
    Unit tests for the documentation.
    """

    @unittest.skipUnless(README.exists(), "requires the README")
    def test_quickstart(self):
        """The quickstart of the README prints the output that it shows."""
        text = README.read_text(encoding="utf-8")
        text = text.split("<!-- quickstart -->")[1].split("<!-- end quickstart -->")[0]
        code = re.search(r"```python\n(.*?)```", text, re.DOTALL)[1]
        shown = re.search(r"```text\n(.*?)```", text, re.DOTALL)[1]
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            exec(code, {})  # pylint: disable=exec-used

        def get_words(printed):
            # to the minute, as the last digits may depend on the platform
            return re.sub(r"(\d+:\d+):[\d.]+", r"\1", printed).split()

        self.assertEqual(get_words(output.getvalue()), get_words(shown))

    @unittest.skipUnless(GUIDE, "requires the user guide")
    def test_guide_code(self):
        """The code of each page of the user guide runs, in order."""
        for page in GUIDE:
            blocks = re.findall(
                r"^\.\. code-block:: python\n\n((?:   .*\n|\n)+)",
                page.read_text(encoding="utf-8"),
                re.MULTILINE,
            )
            with self.subTest(page=page.name):
                exec(
                    "\n".join(map(textwrap.dedent, blocks)), {}
                )  # pylint: disable=exec-used

    @unittest.skipUnless(GUIDE, "requires the user guide")
    def test_guide_names(self):
        """The functions and classes that the user guide names exist."""
        for page in GUIDE:
            text = page.read_text(encoding="utf-8")
            for name in re.findall(r":py:obj:`~([\w.]+)`", text):
                module, _, attribute = name.rpartition(".")
                with self.subTest(page=page.name, name=name):
                    self.assertTrue(hasattr(importlib.import_module(module), attribute))

    def test_docstring_names(self):
        """The full names of TAT-C in docstrings, which link, exist."""
        names = set()
        for path in SOURCE.rglob("*.py"):
            for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
                if isinstance(
                    node, (ast.Module, ast.ClassDef, ast.FunctionDef)
                ) and ast.get_docstring(node):
                    text = " ".join(ast.get_docstring(node).split())
                    names.update(re.findall(r"`(tatc(?:\.\w+)+)(?:\(\))?`", text))
        self.assertGreater(len(names), 50)
        for name in sorted(names):
            with self.subTest(name=name):
                self.assertTrue(has_name(name))

    def test_install_commands(self):
        """
        The commands that install optional dependencies name ones that exist,
        in quotes (as the default shell of macOS takes brackets for a pattern).
        """
        if not PROJECT.exists():
            self.skipTest("not in a checkout of the repository")
        text = PROJECT.read_text(encoding="utf-8")
        text = text.partition("[project.optional-dependencies]\n")[2]
        extras = set(re.findall(r"^(\w+) = \[", text.partition("\n[")[0], re.M))
        pages = [README, *SOURCE.rglob("*.py")]
        for kind in ("*.rst", "*.ipynb"):
            pages += (ROOT / "docs").rglob(kind)
        found = set()
        for path in pages:
            if not path.exists() or {"_build", ".ipynb_checkpoints"} & {*path.parts}:
                continue
            text = path.read_text(encoding="utf-8").replace('\\"', '"')
            command = r'install\s+(?:-\S+\s+)*("?)tatc\[([a-z,]+)\]'
            for quote, name in re.findall(command, text):
                with self.subTest(path=path.name, name=name):
                    self.assertEqual(quote, '"')
                    self.assertLessEqual(set(name.split(",")), extras)
                    found.add(name)
        self.assertGreater(len(found), 3)

    def test_docstring_examples(self):
        """
        The example of each docstring runs. Those of the analysis functions
        may use the inputs and results of the examples they refer to.
        """
        examples = get_examples()
        self.assertGreater(len(examples), 30)
        shared = {}
        collect = [
            ("tatc.analysis.point_sampling", "collect_observations"),
            (
                "tatc.analysis.communications.latency_sampling",
                "collect_downlinks",
            ),
        ]
        for key in collect + [key for key in examples if key not in collect]:
            module, name = key
            values = dict(shared) if module.startswith("tatc.analysis") else {}
            with self.subTest(module=module, name=name):
                with contextlib.redirect_stdout(io.StringIO()):
                    exec(examples[key], values)  # pylint: disable=exec-used
                results = [v for k, v in values.items() if k not in shared]
                for value in results:
                    if hasattr(value, "columns"):
                        self.assertGreater(len(value), 0)
            if key in collect:
                shared = values


if __name__ == "__main__":
    unittest.main()
