"""
Unit tests for reading files of element sets.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import pathlib
import tempfile
import unittest

from tatc.schemas import GeneralPerturbationsOrbit
from tatc.utils import read_element_sets
from tatc.utils.element_sets import _parse_catalog_number

FM1_LATE = [
    "1 44349U 19036L   26133.63952034  .00001774  00000+0  12691-3 0  9990",
    "2 44349  23.9973 265.2775 0000995 115.5361 244.5242 14.96359077379472",
]
FM1_EARLY = [
    "1 44349U 19036L   26133.43946791  .00001791  00000+0  12841-3 0  9997",
    "2 44349  23.9973 266.6258 0001005 114.4280 245.6325 14.96358639379448",
]
FM2 = [
    "1 44351U 19036N   26133.01739227  .00001808  00000+0  12991-3 0  9993",
    "2 44351  23.9988  25.8870 0000766 129.8456 230.2112 14.96347867378310",
]


class TestReadElementSets(unittest.TestCase):
    """
    Unit tests for `read_element_sets`.
    """

    def setUp(self):
        # pylint: disable-next=consider-using-with
        self.folder = tempfile.TemporaryDirectory()
        self.addCleanup(self.folder.cleanup)

    def _write(self, name: str, lines: list[str]) -> pathlib.Path:
        path = pathlib.Path(self.folder.name) / name
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return path

    def test_sets_by_catalog_number(self):
        """
        Test that the element sets of each satellite are in order of epoch,
        with those of the same epoch read once, from files with and without
        name lines, and build an orbit that switches between them.
        """
        named = self._write(
            "named.3le",
            [
                "0 FORMOSAT 7-1",
                *FM1_LATE,
                "0 FORMOSAT 7-2",
                *FM2,
                "0 FORMOSAT 7-1",
                *FM1_EARLY,
            ],
        )
        unnamed = self._write("unnamed.tle", [*FM1_LATE, "", *FM2])
        sets = read_element_sets(named, unnamed)
        self.assertEqual(list(sets), [44349, 44351])
        self.assertEqual(sets[44349], FM1_EARLY + FM1_LATE)
        self.assertEqual(sets[44351], FM2)
        orbit = GeneralPerturbationsOrbit.from_tle(sets[44349])
        self.assertEqual(len(orbit.elements), 2)
        self.assertEqual(read_element_sets(), {})

    def test_byte_order_mark(self):
        """
        Test that the first element set of a file with a byte order mark is read.
        """
        path = pathlib.Path(self.folder.name) / "bom.tle"
        path.write_text("\n".join([*FM1_LATE, *FM2]) + "\n", encoding="utf-8-sig")
        self.assertEqual(list(read_element_sets(path)), [44349, 44351])

    def test_bad_files(self):
        """
        Test that a first line without its second line raises.
        """
        with self.assertRaisesRegex(ValueError, "second line"):
            read_element_sets(self._write("bad.tle", [FM1_LATE[0], FM2[1]]))
        with self.assertRaisesRegex(ValueError, "second line"):
            read_element_sets(self._write("cut.tle", [FM1_LATE[0]]))
        with self.assertRaisesRegex(ValueError, "stray.tle, line 3: .* no first line"):
            read_element_sets(self._write("stray.tle", [*FM1_LATE, FM2[1]]))

    def test_alpha5_catalog_numbers(self):
        """
        Test that catalog numbers from 100000 are read in the Alpha-5 format.
        """
        self.assertEqual(_parse_catalog_number("44349"), 44349)
        self.assertEqual(_parse_catalog_number(" 1234"), 1234)
        self.assertEqual(_parse_catalog_number("A0001"), 100001)
        self.assertEqual(_parse_catalog_number("J0000"), 180000)
        self.assertEqual(_parse_catalog_number("Z9999"), 339999)


if __name__ == "__main__":
    unittest.main()
