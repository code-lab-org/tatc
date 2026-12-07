"""
Unit tests for the numerical functions of floats or arrays in tatc.utils.

@author Paul T. Grogan <paul.grogan@asu.edu>
"""

import unittest

import numpy as np

from tatc.utils import (
    altitude_to_pressure,
    compute_ground_surface_velocity,
    compute_min_elevation_angle,
    compute_radar_slant_range,
    mean_anomaly_to_true_anomaly,
    pressure_to_altitude,
    semimajor_axis_to_mean_motion,
)


class TestBroadcastFloats(unittest.TestCase):
    """
    Unit tests for the numerical functions decorated by `broadcast_floats`.
    """

    def test_scalar_inputs_return_floats(self):
        """
        Test that scalar inputs (also integers) return Python floats.
        """
        for value in [
            semimajor_axis_to_mean_motion(7000000),
            compute_min_elevation_angle(700e3, 100),
            altitude_to_pressure(np.float64(5000)),
        ]:
            with self.subTest(value=value):
                self.assertIs(type(value), float)

    def test_array_inputs_match_scalar_inputs(self):
        """
        Test that each element of the result of array inputs (lists or
        arrays, broadcast together) matches the result of its scalar inputs,
        including branches (the horizon, a layer of the atmosphere, a missing
        solution, and an eccentric orbit).
        """
        cases = [
            (compute_min_elevation_angle, ([500e3, 700e3], [100, 170])),
            (altitude_to_pressure, ([-100, 5000, 15000, 30000, 60000, 1e6],)),
            (pressure_to_altitude, ([2e5, 90000, 5000, 100, 1, 0.01],)),
            (compute_radar_slant_range, (1, [5000, -100], 0)),
            (mean_anomaly_to_true_anomaly, ([123, 10, 359, -400], [0.01, 0.9, 0.5, 0])),
            (compute_ground_surface_velocity, (700e3, 0, 98, np.linspace(-80, 80, 5))),
        ]
        for function, args in cases:
            with self.subTest(function=function.__name__):
                result = function(*args)
                arrays = np.broadcast_arrays(
                    *(np.asarray(a, dtype=float) for a in args)
                )
                self.assertEqual(np.shape(result), arrays[0].shape)
                expected = [
                    function(*(float(a[i]) for a in arrays))
                    for i in range(len(arrays[0]))
                ]
                np.testing.assert_allclose(result, expected, rtol=1e-12)

    def test_keyword_arguments(self):
        """
        Test that keyword arguments are converted to floats as well.
        """
        self.assertEqual(
            compute_ground_surface_velocity(700000, latitude=np.array([10]))[0],
            compute_ground_surface_velocity(700e3, 0, 0, 10.0),
        )


if __name__ == "__main__":
    unittest.main()
