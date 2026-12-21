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


def to_float(value: float | np.ndarray) -> float | np.ndarray:
    """
    Gets a scalar (such as an array without dimensions) as a float, or an
    array unchanged: the result of a numerical function of floats or arrays.
    """
    return float(value) if np.ndim(value) == 0 else value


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
        return to_float(result)

    return wrapper
