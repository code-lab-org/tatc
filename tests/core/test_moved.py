"""
Unit tests for the former paths of moved modules and functions, which import
them with a `DeprecationWarning`.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import importlib
import importlib.util
import os
import pickle
import sys
import unittest
import warnings

import tatc
from tatc._core.moved import MOVED
from tatc.tradespace.missions import cost


class TestMoved(unittest.TestCase):
    """
    Unit tests for the former paths of moved modules and functions.
    """

    def test_moved_modules_exist(self):
        """Every moved module imports by its current path, not its former one."""
        for former, current in MOVED.items():
            with self.subTest(module=former):
                self.assertEqual(importlib.import_module(current).__name__, current)
                self.assertTrue(
                    importlib.util.find_spec(current).origin.endswith(".py")
                )

    def test_former_path_imports_module(self):
        """The former path of a module imports it, with a warning at the caller."""
        sys.modules.pop("tatc.tradespace.cost", None)
        vars(tatc.tradespace).pop("cost", None)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            import tatc.tradespace.cost as former  # pylint: disable=import-outside-toplevel

        self.assertIs(former, cost)
        self.assertEqual(cost.__spec__.name, "tatc.tradespace.missions.cost")
        self.assertTrue(cost.__spec__.origin.endswith("cost.py"))
        self.assertEqual(len(caught), 1)
        self.assertIs(caught[0].category, DeprecationWarning)
        self.assertEqual(
            os.path.normcase(caught[0].filename), os.path.normcase(__file__)
        )
        self.assertIn("tatc.tradespace.missions.cost", str(caught[0].message))

    def test_former_attribute_of_package(self):
        """A moved module is an attribute of the package of its former path."""
        vars(tatc.analysis).pop("latency_sampling", None)
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            module = tatc.analysis.latency_sampling
            again = tatc.analysis.latency_sampling
        self.assertIs(module, again)
        self.assertEqual(
            module.__name__, "tatc.analysis.communications.latency_sampling"
        )
        self.assertEqual(len(caught), 1)
        with self.assertRaises(AttributeError):
            tatc.analysis.nothing  # pylint: disable=pointless-statement

    def test_former_pickles_load(self):
        """Objects pickled from a former path load as those of the current one."""
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", DeprecationWarning)
            loaded = pickle.loads(b"ctatc.tradespace.cost\nCostModel\n.")
        self.assertIs(loaded, cost.CostModel)

    def test_moved_functions_of_projection(self):
        """The functions moved from the projection module warn."""
        from tatc.utils import (  # pylint: disable=import-outside-toplevel
            footprints,
            projection,
        )

        with self.assertWarns(DeprecationWarning):
            function = projection.compute_footprint
        self.assertIs(function, footprints.compute_footprint)
        with self.assertRaises(AttributeError):
            projection.nothing  # pylint: disable=pointless-statement

    def test_internal_module(self):
        """
        The warning of a module that moved into TAT-C's internals does not
        advise importing them.
        """
        sys.modules.pop("tatc.utils.cache", None)
        vars(tatc.utils).pop("cache", None)
        with self.assertWarnsRegex(DeprecationWarning, "internal") as caught:
            importlib.import_module("tatc.utils.cache")
        self.assertNotIn("_core", str(caught.warning))


if __name__ == "__main__":
    unittest.main()
