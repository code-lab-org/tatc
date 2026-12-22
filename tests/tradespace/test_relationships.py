"""
Unit tests for cost-estimating relationships.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np

from tatc.tradespace import CostRelationship, Infeasible, escalate

INDEX = {2010: 0.8, 2015: 0.9, 2020: 1.0}


class TestEscalate(unittest.TestCase):
    """
    Unit tests for the escalation of amounts between years.
    """

    def test_rate(self):
        """Amounts grow at a rate a year."""
        self.assertAlmostEqual(escalate(100, 2020, 2023, 0.02), 100 * 1.02**3)
        self.assertAlmostEqual(escalate(100, 2023, 2020, 0.02), 100 / 1.02**3)
        with self.assertRaises(ValueError):
            escalate(100, 2020, 2023, -1)

    def test_index(self):
        """Amounts scale by the ratio of an index of the years."""
        self.assertAlmostEqual(escalate(100, 2010, 2020, INDEX), 125)
        np.testing.assert_allclose(
            escalate(np.array([8, 16]), 2020, 2010, INDEX), [6.4, 12.8]
        )
        with self.assertRaises(ValueError):
            escalate(100, 2010, 2025, INDEX)


class TestCostRelationship(unittest.TestCase):
    """
    Unit tests for cost-estimating relationships.
    """

    def test_one_parameter(self):
        """A power law of one parameter, of numbers or arrays."""
        cer = CostRelationship(2.0, 0.5, constant=1.0, ranges=(10, 1000))
        self.assertAlmostEqual(cer(100), 1 + 2 * 10)
        np.testing.assert_allclose(cer(np.array([16, 400])), [9, 41])
        self.assertTrue(cer.within(10))
        np.testing.assert_array_equal(cer.within(np.array([5, 50])), [False, True])
        self.assertIsNone(cer.parameters)

    def test_several_parameters(self):
        """A product of powers of several parameters, by name, relative to
        references."""
        cer = CostRelationship(
            3.0,
            {"mass": 0.7, "power": 0.2},
            ranges={"mass": (10, 500)},
            references={"mass": 100.0},
        )
        self.assertEqual(cer.parameters, ("mass", "power"))
        self.assertAlmostEqual(cer(mass=200, power=50), 3 * 2**0.7 * 50**0.2)
        # (a parameter without a range has any value)
        self.assertTrue(cer.within(mass=200, power=1e9))
        with self.assertRaises(TypeError):
            cer(200, power=50)
        with self.assertRaises(TypeError):
            cer(mass=200)

    def test_ranges(self):
        """Designs outside the ranges are infeasible, unless extrapolated."""
        cer = CostRelationship(1.0, 1.0, ranges=(10, 100))
        with self.assertRaises(Infeasible):
            cer(200)
        with self.assertRaises(Infeasible):
            cer(np.array([50, 200]))
        extrapolated = CostRelationship(1.0, 1.0, ranges=(10, 100), extrapolate=True)
        self.assertEqual(extrapolated(200), 200)

    def test_years(self):
        """Amounts of the year of the relationship escalate to another."""
        cer = CostRelationship(10.0, 1.0, year=2010, index=INDEX)
        self.assertAlmostEqual(cer(2), 20)
        self.assertAlmostEqual(cer(2, year=2020), 25)
        self.assertAlmostEqual(cer(2, year=2010), 20)
        rated = CostRelationship(10.0, 1.0, year=2020, index=0.03)
        self.assertAlmostEqual(rated(1, year=2022), 10 * 1.03**2)
        with self.assertRaises(ValueError):
            CostRelationship(10.0)(2, year=2020)

    def test_scaled(self):
        """A scaled relationship scales its constant and coefficient."""
        cer = CostRelationship(2.0, 0.5, constant=1.0, ranges=(10, 1000), year=2015)
        scaled = cer.scaled(1.5)
        self.assertAlmostEqual(scaled(100), 1.5 * cer(100))
        self.assertEqual((scaled.ranges, scaled.year), (cer.ranges, cer.year))

    def test_invalid(self):
        """Ranges and references match the parameters."""
        with self.assertRaises(ValueError):
            CostRelationship(1.0, 1.0, ranges={"mass": (1, 2)})
        with self.assertRaises(ValueError):
            CostRelationship(1.0, {"mass": 1.0}, ranges=(1, 2))
        with self.assertRaises(ValueError):
            CostRelationship(1.0, {"mass": 1.0}, references={"power": 2.0})
        with self.assertRaises(ValueError):
            CostRelationship(1.0, 1.0, ranges=(2, 1))

    def test_reference_of_one_parameter(self):
        """A reference of one parameter gives the cost there as the coefficient."""
        cer = CostRelationship(5.0, 0.7, references=200.0)
        self.assertAlmostEqual(cer(200), 5.0)
        self.assertAlmostEqual(cer(400), 5.0 * 2**0.7)


if __name__ == "__main__":
    unittest.main()
