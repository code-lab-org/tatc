"""
Methods for angles.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import numpy as np


def wrap_degrees(angle: float) -> float:
    """
    Wraps an angle to [0, 360) degrees. Unlike the remainder alone, which
    rounds to 360 for a tiny negative angle (as from the rounding of a
    difference of angles), the result is always less than 360.

    Args:
        angle (float): The angle (degrees).

    Returns:
        float: the angle, wrapped (degrees)
    """
    wrapped = float(np.mod(angle, 360))
    return 0.0 if wrapped >= 360 else wrapped
