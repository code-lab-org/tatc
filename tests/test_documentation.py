"""
Unit tests for the documentation: its code runs, and the names it gives exist.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import contextlib
import importlib
import io
import re
import textwrap
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GUIDE = sorted((ROOT / "docs" / "guide").glob("*.rst"))


class TestDocumentation(unittest.TestCase):
    """
    Unit tests for the documentation.
    """

    def test_quickstart(self):
        """The quickstart of the README prints the output that it shows."""
        text = (ROOT / "README.md").read_text(encoding="utf-8")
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

    def test_guide_names(self):
        """The functions and classes that the user guide names exist."""
        for page in GUIDE:
            text = page.read_text(encoding="utf-8")
            for name in re.findall(r":py:obj:`~([\w.]+)`", text):
                module, _, attribute = name.rpartition(".")
                with self.subTest(page=page.name, name=name):
                    self.assertTrue(hasattr(importlib.import_module(module), attribute))


if __name__ == "__main__":
    unittest.main()
