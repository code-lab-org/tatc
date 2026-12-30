"""
Operations on arrays of the parts of items: the samples, cells, or periods of
each of several items, computed for all of them at once.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt


def expand_counts(counts: npt.NDArray) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Expands items into their parts, one item after another.

    Args:
        counts (numpy.typing.NDArray): The number of parts of each item (an
            item may have none).

    Returns:
        tuple[numpy.typing.NDArray, numpy.typing.NDArray]: the index of the
            item of each part, and the position (from 0) of each part within
            its item: `[0, 0, 2]` and `[0, 1, 0]` for the counts `[2, 0, 1]`
    """
    items = np.repeat(np.arange(len(counts)), counts)
    first = np.cumsum(counts) - counts
    return items, np.arange(len(items)) - first[items]


def merge_periods(
    starts: npt.NDArray, ends: npt.NDArray
) -> tuple[npt.NDArray, npt.NDArray]:
    """
    Merges periods that overlap or meet, and gets the starts and ends of the
    merged periods, in order.
    """
    if len(starts) == 0:
        return starts, ends
    order = np.argsort(starts, kind="stable")
    starts, ends = starts[order], np.maximum.accumulate(ends[order])
    first = np.r_[True, starts[1:] > ends[:-1]]
    return starts[first], ends[np.r_[first[1:], True]]
