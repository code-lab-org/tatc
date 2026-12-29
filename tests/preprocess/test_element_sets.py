"""
Unit tests for the tatc.preprocess.element_sets module.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

from tatc.preprocess import satellites_from_element_sets
from tatc.schemas import GeneralPerturbationsOrbit, Instrument
from tatc.utils import read_element_sets

ICEYE = (
    "1 43800U 18099AU  25239.26220130  .00006739  00000+0  38626-3 0  9991",
    "2 43800  97.4805 293.4821 0010087 235.5908 124.4370 15.12871731368304",
)
CAPELLA = (
    "1 59444U 24066C   25239.03278444  .00014939  00000+0  11404-2 0  9994",
    "2 59444  45.6078 357.2866 0006537 218.3037 141.7381 15.01931525 68078",
)
ISS = (
    "1 25544U 98067A   08264.51782528 -.00002182  00000-0 -11606-4 0  2927",
    "2 25544  51.6416 247.4627 0006703 130.5360 325.0288 15.72125391563537",
)
TEXT = "\n".join(
    ["ICEYE-X2", *ICEYE, "CAPELLA-14 (ACADIA-4)", *CAPELLA, "0 ISS (ZARYA)", *ISS]
)


class TestSatellitesFromElementSets(unittest.TestCase):
    """
    Unit tests for satellites from element sets.
    """

    def test_names(self):
        """Element sets are selected by names, ignoring case, or catalog numbers."""
        satellites = satellites_from_element_sets(TEXT)
        self.assertEqual(
            [s.name for s in satellites],
            ["ICEYE-X2", "CAPELLA-14 (ACADIA-4)", "ISS (ZARYA)"],
        )
        capella = satellites_from_element_sets(TEXT, names="capella")
        self.assertEqual([s.name for s in capella], ["CAPELLA-14 (ACADIA-4)"])
        self.assertEqual(capella[0].orbit.get_catalog_number(), 59444)
        either = satellites_from_element_sets(
            TEXT, names="^ICEYE", catalog_numbers=[25544]
        )
        self.assertEqual([s.name for s in either], ["ICEYE-X2", "ISS (ZARYA)"])
        with self.assertRaisesRegex(ValueError, r"names \['FLOCK'\]"):
            satellites_from_element_sets(TEXT, names=["ICEYE", "FLOCK"])
        with self.assertRaisesRegex(ValueError, r"catalog numbers \[1\]"):
            satellites_from_element_sets(TEXT, catalog_numbers=1)
        # (a NumPy integer is one catalog number)
        iss = satellites_from_element_sets(TEXT, catalog_numbers=np.int64(25544))
        self.assertEqual([s.name for s in iss], ["ISS (ZARYA)"])

    def test_sources(self):
        """Element sets are read from paths, lines, and sets without names."""
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "sets.tle"
            path.write_text(TEXT, encoding="utf-8")
            self.assertEqual(len(satellites_from_element_sets(path)), 3)
            self.assertEqual(len(satellites_from_element_sets(str(path))), 3)
        unnamed = satellites_from_element_sets([*ICEYE, *CAPELLA])
        self.assertEqual([s.name for s in unnamed], ["43800", "59444"])
        with self.assertRaisesRegex(ValueError, "line 1: .* second line"):
            satellites_from_element_sets("\n".join([ICEYE[0], CAPELLA[0], CAPELLA[1]]))
        with self.assertRaisesRegex(ValueError, "line 3: .* no first line"):
            satellites_from_element_sets("\n".join([*ICEYE, CAPELLA[1]]))
        # (a byte order mark is not part of the first line)
        self.assertEqual(len(satellites_from_element_sets("\ufeff" + TEXT)), 3)

    def test_marked_lines(self):
        """A byte order mark is not part of the first of the lines given."""
        satellites = satellites_from_element_sets(["\ufeff" + ISS[0], ISS[1]])
        self.assertEqual([s.name for s in satellites], ["25544"])

    def test_empty_selection(self):
        """An empty selection selects no satellites, rather than all of them."""
        self.assertEqual(satellites_from_element_sets(TEXT, names=[]), [])
        self.assertEqual(satellites_from_element_sets(TEXT, catalog_numbers=[]), [])

    def test_same_as_lines(self):
        """The sets are read as `read_element_sets` reads them: by catalog
        number, in order of epoch, the last read of those of an epoch."""
        later = (
            "1 43800U 18099AU  25240.26220130  .00006739  00000+0  38626-3 0  9993",
            ICEYE[1],
        )
        text = "\n".join([*later, "ICEYE-X2", *ICEYE, "AGAIN", *ICEYE])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "sets.tle"
            path.write_text(text, encoding="utf-8")
            lines = read_element_sets(path)
            satellites = satellites_from_element_sets(path)
        self.assertEqual(lines, {43800: [*ICEYE, *later]})
        self.assertEqual(len(satellites), 1)
        self.assertEqual(satellites[0].name, "AGAIN")
        self.assertEqual(
            [element.to_tle() for element in satellites[0].orbit.elements],
            [
                tuple(
                    GeneralPerturbationsOrbit.from_tle(lines[43800][i : i + 2])
                    .elements[0]
                    .to_tle()
                )
                for i in (0, 2)
            ],
        )

    def test_other_texts(self):
        """Texts that are not of element sets (as of a failed download) are
        rejected, rather than read as of no satellites, unless empty."""
        for text in (
            "<html><body>503 Service Unavailable</body></html>\n",
            "<?xml version='1.0'?>\n<ndm><omm></omm></ndm>\n",
            "No GP data found\n",
        ):
            with self.assertRaisesRegex(ValueError, "no two-line element sets"):
                satellites_from_element_sets(text)
        with self.assertRaisesRegex(ValueError, "NORAD_CAT_ID"):
            satellites_from_element_sets('{"error": "You must be logged in"}')
        for text in ("\n", "[]"):
            self.assertEqual(satellites_from_element_sets(text), [])
        corrupted = "\n".join([ICEYE[0], ICEYE[1].replace("97.4805", "91.4805")])
        with self.assertRaisesRegex(ValueError, "checksum"):
            satellites_from_element_sets(corrupted)

    def test_omm(self):
        """Orbit mean-elements messages are read as JSON and CSV."""
        satellites = satellites_from_element_sets(TEXT)
        messages = [s.orbit.elements[0].to_omm_dict() for s in satellites]
        from_json = satellites_from_element_sets(json.dumps(messages), names="ISS")
        self.assertEqual(from_json[0].name, "ISS (ZARYA)")
        self.assertEqual(
            from_json[0].orbit.get_epoch(), satellites[2].orbit.get_epoch()
        )
        header = list(messages[0])
        rows = [",".join(header)] + [
            ",".join(f'"{m[key]}"' for key in header) for m in messages
        ]
        from_csv = satellites_from_element_sets(
            "\n".join(rows), catalog_numbers=[43800]
        )
        self.assertEqual(from_csv[0].name, "ICEYE-X2")

    def test_histories(self):
        """The sets of a satellite are the elements of its orbit, named by the
        latest, and a name of several satellites takes their catalog numbers."""
        later = (
            "1 43800U 18099AU  25240.26220130  .00006739  00000+0  38626-3 0  9993",
            ICEYE[1],
        )
        history = "\n".join(["ICEYE-X2", *ICEYE, "ICEYE-X2 (RENAMED)", *later])
        satellites = satellites_from_element_sets(history)
        self.assertEqual(len(satellites), 1)
        self.assertEqual(satellites[0].name, "ICEYE-X2 (RENAMED)")
        self.assertEqual(len(satellites[0].orbit.elements), 2)
        twins = "\n".join(["SAT", *ICEYE, "SAT", *CAPELLA])
        self.assertEqual(
            [s.name for s in satellites_from_element_sets(twins)],
            ["SAT (43800)", "SAT (59444)"],
        )

    def test_options(self):
        """Satellites carry the instruments given, and may ignore drag."""
        instrument = Instrument(name="camera", field_of_regard=30)
        satellites = satellites_from_element_sets(
            TEXT, names="ICEYE", instruments=[instrument], remove_drag=True
        )
        self.assertEqual(satellites[0].instruments[0].name, "camera")
        self.assertTrue(satellites[0].orbit.remove_drag)

    def test_one_message(self):
        """An element set may be one message, rather than a list of messages."""
        (elements,) = satellites_from_element_sets(TEXT, catalog_numbers=43800)[
            0
        ].orbit.elements
        message = elements.to_omm_dict()
        for given in (message, [message]):
            (satellite,) = satellites_from_element_sets(json.dumps(given, default=str))
            self.assertEqual(satellite.orbit.elements[0].norad_cat_id, 43800)


if __name__ == "__main__":
    unittest.main()
