"""
Means of fields over the footprints of samples or inside regions (see
`tatc.analysis.sample_field` and `tatc.analysis.sample_dataset`): the
application of the weights of the cells of a grid (see
`tatc.analysis._sample_weights`) to the variables and levels of fields at each
time step.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from itertools import product
from typing import Any

import numpy as np

from ..utils._grids import FieldGrid
from ._sample_weights import SampleWeights

_TOLERANCE = 1e-9
"""The tolerance of the least share of a sample on cells with values, for
rounding (as of one of two equal cells)."""

_BLOCK = 20_000_000
"""The most values of a field to read at once (over the levels of a block)."""


@dataclass(frozen=True)
class TimeSteps:
    """
    The time steps of a field at which to sample each observation (see
    `tatc.analysis._fields.get_time_steps`).

    Attributes:
        first (numpy.ndarray): The first step of each.
        following (numpy.ndarray): The next step of each.
        fraction (numpy.ndarray): The fraction toward the next step.
        outside (numpy.ndarray): Whether each is outside the field's period.
    """

    first: np.ndarray
    following: np.ndarray
    fraction: np.ndarray
    outside: np.ndarray


class FieldSlices:
    """
    The values of a field at its time steps, in blocks of its other dimensions
    (such as its levels) besides those of its grid, read as needed.

    Args:
        field (xarray.DataArray): The field.
        grid (FieldGrid): Its grid.
        time_dim (str): Its time dimension, if it has it (else its values are
            of any time).
    """

    def __init__(self, field: Any, grid: FieldGrid, time_dim: str):
        self.time_dim = time_dim
        self.has_time = time_dim in field.dims
        self.dims = tuple(
            dim for dim in field.dims if dim != time_dim and dim not in grid.dims
        )
        self.shape = tuple(field.sizes[dim] for dim in self.dims)
        times = (time_dim,) if self.has_time else ()
        self.field = field.transpose(*times, *self.dims, *grid.dims)
        self.cells = int(np.prod(grid.shape))

    def get_blocks(self) -> Iterator[tuple]:
        """
        Gets the blocks: the index of each along the other dimensions.
        """
        if not self.dims:
            yield ()
            return
        size = max(1, _BLOCK // max(self.cells, 1))
        for index in product(*(range(count) for count in self.shape[:-1])):
            for first in range(0, self.shape[-1], size):
                yield (*index, slice(first, first + size))

    def read(self, step: int, block: tuple, cells: np.ndarray) -> np.ndarray:
        """
        Reads the values of a block at a time step, with shape (cells, levels).
        """
        time = (int(step),) if self.has_time else ()
        values = self.field[(*time, *block)].to_numpy()
        return values.reshape(-1, self.cells)[:, cells].T.astype(float, order="C")


def _weigh_block(
    matrix: Any, fraction: np.ndarray, values: Sequence[np.ndarray]
) -> tuple[np.ndarray, np.ndarray]:
    """
    Gets the sums, with shape (samples, levels), of the values of cells
    weighted by a matrix (samples, cells), and of the weights of the cells
    with values, at one time step or interpolated by a fraction between two.
    A cell needs a value at each step that a sample takes.
    """
    known = [np.isfinite(value) for value in values]
    shape = (matrix.shape[0], values[0].shape[1])
    total, weight = np.zeros(shape), np.zeros(shape)
    for rows, among in (
        (fraction == 0, (0,)),
        ((fraction > 0) & (fraction < 1), (0, 1)),
        (fraction == 1, (1,)),
    ):
        if not rows.any():
            continue
        part = matrix if rows.all() else matrix[np.flatnonzero(rows)]
        valid = np.logical_and.reduce([known[k] for k in among])
        whole = valid.all()
        weight[rows] = (
            part.sum(axis=1)[:, None] if whole else part @ valid.astype(float)
        )
        for k in among:
            share = fraction[rows] if k else 1 - fraction[rows]
            value = values[k] if whole else np.where(valid, values[k], 0.0)
            total[rows] += share[:, None] * (part @ value)
    return total, weight


def compute_weighted_means(
    weights: SampleWeights,
    fields: Sequence[FieldSlices],
    steps: TimeSteps,
    min_valid_fraction: float,
) -> list[tuple[np.ndarray, np.ndarray]]:
    """
    Computes the mean of each field over the footprint or region of each
    sample (see `tatc.analysis.sample_field`), at each of the field's levels:
    of its cells, weighted by the footprint (or inside the region) and by
    their areas, at the nearest time step or interpolated linearly between
    two (or the value of its nearest cell, if no cell has weight). The weights
    of a sample are computed once, for all fields and levels, and the values
    of one time step (or two) are read at once.

    Args:
        weights (SampleWeights): The weights of the cells of the samples.
        fields (Sequence[FieldSlices]): The fields, on the same grid.
        steps (TimeSteps): The time steps of the samples.
        min_valid_fraction (float): The least share for a sample to have a
            value.

    Returns:
        list[tuple[numpy.ndarray, numpy.ndarray]]: the means of each field,
            and the share of each sample's weight on cells with values (the
            share of the weight of its cells on those with values, times the
            share of the sample within the extent of the grid, see
            `SampleWeights.get_share_inside`), with shape (samples, levels, ...)
    """
    count = len(weights.nearest)
    results = [
        (np.full((count, *f.shape), np.nan), np.zeros((count, *f.shape)))
        for f in fields
    ]
    # (fields without a time have values for samples outside the period)
    sampled = ~steps.outside | (not all(field.has_time for field in fields))
    inside = np.ones(count)
    rows = np.flatnonzero(weights.is_weighted() & sampled)
    inside[rows] = weights.get_share_inside(rows)
    unsized = weights.is_unsized()
    for first in np.unique(steps.first[sampled]):
        group = np.flatnonzero((steps.first == first) & sampled)
        for chunk, alone, cells, matrix in weights.get_matrices(group):
            taken = steps.first[chunk[0]], steps.following[chunk[0]]
            # the nearest cell, of a sample without others, may be outside
            beyond = alone & weights.outside[chunk]
            for field, (means, shares) in zip(fields, results):
                fraction = steps.fraction[chunk] * field.has_time
                known = ~beyond & ~(steps.outside[chunk] & field.has_time)
                for block in field.get_blocks():
                    values = [field.read(taken[0], block, cells)]
                    if np.any(fraction > 0):
                        values.append(field.read(taken[1], block, cells))
                    total, weight = _weigh_block(matrix, fraction, values)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        mean = total / weight
                        share = weight / matrix.sum(axis=1)[:, None]
                        share *= inside[chunk][:, None]
                    mean[~known] = np.nan
                    share[~known] = 0.0
                    # footprints without sizes: of an unknown share
                    share[known & unsized[chunk]] = np.nan
                    with np.errstate(invalid="ignore"):
                        mean[share < min_valid_fraction - _TOLERANCE] = np.nan
                    shape = means[(chunk, *block)].shape
                    means[(chunk, *block)] = mean.reshape(shape)
                    shares[(chunk, *block)] = share.reshape(shape)
    return results
