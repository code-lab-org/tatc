"""
Helpers for numerical functions of floats or arrays.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import functools
from collections.abc import Callable
from typing import ParamSpec

import numpy as np

_P = ParamSpec("_P")


def broadcast_floats(
    function: Callable[_P, float | np.ndarray],
) -> Callable[_P, float | np.ndarray]:
    """
    Decorates a numerical function of floats so that its arguments may be
    floats or arrays, broadcast together: the arguments it is given are
    converted to float arrays (so that integers do not overflow), and its
    result is a float if it is a scalar, or otherwise an array.

    Args:
        function (Callable): The function, of floats or arrays.

    Returns:
        Callable: the decorated function
    """

    @functools.wraps(function)
    def wrapper(*args: _P.args, **kwargs: _P.kwargs) -> float | np.ndarray:
        result = function(
            *(np.asarray(arg, dtype=float) for arg in args),  # type: ignore[arg-type]
            **{
                key: np.asarray(value, dtype=float) for key, value in kwargs.items()
            },  # type: ignore[arg-type]
        )
        return float(result) if np.ndim(result) == 0 else result

    return wrapper
