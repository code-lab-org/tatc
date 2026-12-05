"""
Unit tests for the SpaceSystem schema.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

from pydantic import ValidationError

from tatc.schemas.space.base import SpaceSystem


class TestSpaceSystem(unittest.TestCase):
    """
    Unit tests for the SpaceSystem schema.
    """

    def test_instruments_default_independent_across_instances(self):
        """
        Test that the default instruments list is not shared (aliased)
        across separate SpaceSystem instances, since Field(default=[...])
        uses a mutable list/model as its default value: mutating one
        instance's default instruments must not affect another's.
        """
        first = SpaceSystem(name="First")
        second = SpaceSystem(name="Second")
        self.assertIsNot(first.instruments, second.instruments)
        self.assertIsNot(first.instruments[0], second.instruments[0])
        first.instruments[0].name = "Renamed"
        self.assertEqual(second.instruments[0].name, "Default")

    def test_instruments_empty_list_invalid(self):
        """
        Test that an empty instruments list is rejected (min_length=1): a
        space system must carry at least one instrument.
        """
        with self.assertRaises(ValidationError):
            SpaceSystem(name="Test System", instruments=[])


if __name__ == "__main__":
    unittest.main()
