"""
Unit tests for deprecations: each is warned of by `deprecate` (which names
the release that removes it), and each is listed here, so that the release
finds them all.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import ast
import os
import pathlib
import unittest
import warnings

import tatc
from tatc._core.deprecation import REMOVAL, deprecate

SOURCE = pathlib.Path(tatc.__file__).parent

DEPRECATED = {
    ("tatc._core.moved", "_warn_moved"): "the former paths of moved modules",
    ("tatc._core.time", "as_aware"): (
        "naive datetimes (as UTC) in sizing, active windows, latency summaries "
        "and animations"
    ),
    ("tatc.analysis._tracks", "_get_platform_altaz"): "sat_altaz",
    ("tatc.analysis.point_sampling", "collect_multi_observations"): (
        "collect_multi_observations"
    ),
    ("tatc.analysis.region_sampling", "collect_multi_region_observations"): (
        "collect_multi_region_observations"
    ),
    ("tatc.analysis.surface_track", "_warn_renamed"): (
        "collect_platform_track and compute_platform_track"
    ),
    ("tatc.schemas.architecture", "_rename_stations"): (
        "the stations of an architecture"
    ),
    ("tatc.tradespace.missions.failures", "_renamed"): (
        "the former names of the distributions of lives"
    ),
    ("tatc.utils.footprints", "buffer_target"): "buffer_target",
    ("tatc.utils.link_budget", "__getattr__"): (
        "get_link_modes imported from tatc.utils"
    ),
    ("tatc.utils.projection", "__getattr__"): (
        "the functions of footprints imported from tatc.utils.projection"
    ),
}
"""What is deprecated, by the module and function that warns of it."""


def _parse_mentions(name: str) -> dict[pathlib.Path, ast.Module]:
    """The syntax trees of the modules of the package whose text has a name."""
    texts = {path: path.read_text(encoding="utf-8") for path in SOURCE.rglob("*.py")}
    return {path: ast.parse(text) for path, text in texts.items() if name in text}


def _find_calls(name: str) -> set[tuple[str, str]]:
    """The module and function of each call of a name in the package."""
    found = set()
    for path, tree in _parse_mentions(name).items():
        module = ".".join(("tatc", *path.relative_to(SOURCE).with_suffix("").parts))
        for function in ast.walk(tree):
            if not isinstance(function, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            for node in ast.walk(function):
                if (
                    isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Name)
                    and node.func.id == name
                ):
                    found.add((module, function.name))
    return found


class TestDeprecation(unittest.TestCase):
    """
    Unit tests for deprecations.
    """

    def test_message(self):
        """A deprecation names its removal and refers to the caller."""
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            deprecate("old", "use new")
        self.assertEqual(len(caught), 1)
        self.assertIs(caught[0].category, DeprecationWarning)
        self.assertEqual(
            str(caught[0].message),
            f"old is deprecated and will be removed in TAT-C {REMOVAL}: use new",
        )
        self.assertEqual(
            os.path.normcase(caught[0].filename), os.path.normcase(__file__)
        )
        with self.assertWarnsRegex(
            DeprecationWarning, f"will change in TAT-C {REMOVAL}$"
        ):
            deprecate("old", change="change")

    def test_listed(self):
        """Every deprecation is listed, and every listed one still warns."""
        self.assertEqual(_find_calls("deprecate"), set(DEPRECATED))

    def test_only_by_deprecate(self):
        """No other code warns with a `DeprecationWarning`."""
        found = []
        for path, tree in _parse_mentions("DeprecationWarning").items():
            if path == SOURCE / "_core" / "deprecation.py":
                continue
            for node in ast.walk(tree):
                if isinstance(node, ast.Name) and node.id == "DeprecationWarning":
                    found.append(f"{path.relative_to(SOURCE)}:{node.lineno}")
        self.assertEqual(found, [])

    def test_removed_by_release(self):
        """The release that removes the deprecations has removed them."""
        major = int(tatc.__version__.split(".")[0])
        if major >= int(REMOVAL.split(".", maxsplit=1)[0]):
            self.assertEqual(DEPRECATED, {}, "remove the deprecations")


if __name__ == "__main__":
    unittest.main()
