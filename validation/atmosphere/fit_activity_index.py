"""
Fits the coefficients of `tatc.utils.compute_activity_index`, which reduces
measured solar and geomagnetic indices to the one index of activity of
TAT-C's table of thermospheric densities (`build_density_table.py`), to the
NRLMSIS 2.1 empirical model (Emmert et al., 2022,
https://doi.org/10.1029/2022SW003219) as implemented by pymsis.

On a grid of the 81-day mean of F10.7 (65 to 300), the daily F10.7 less its
mean (-30 to +80), and the daily Ap (0 to 300), it computes NRLMSIS's mass
density at heights of 200, 300, 400, and 500 km above the mean radius,
averaged as the table is (over the sphere by area, local times, and seasons),
and the index of the table that gives each density (its equivalent index). It
fits the equivalent indices, averaged over the heights, by a quadratic
function of an effective flux of the form of Jacchia's (1971) exospheric
temperature, `F_mean + a (F - F_mean) + b (ap + 100 (1 - exp(-k ap)))` (the
form of `compute_activity_index`, whose `_INDEX_COEFFICIENTS` and
`_INDEX_FLUX_RANGE` are the coefficients and range of effective fluxes it
reports), and
reports the errors of the fit, and those of the densities of measured indices
(CelesTrak's space weather file, every 30 days from 1999 to 2024) with the
fitted index and with Jacchia's temperature interpolated between the
reference levels.

Usage:

    python validation/atmosphere/fit_activity_index.py SW-All.csv

where `SW-All.csv` is CelesTrak's space weather file
(https://celestrak.org/SpaceData/SW-All.csv). Requires `pymsis` (`pip
install tatc[validation]`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

import itertools
import sys

import numpy as np
from build_density_table import compute_global_mean
from scipy.optimize import brentq, least_squares

from tatc.utils import interpolate_density, read_space_weather
from tatc.utils.atmosphere import _compute_activity_index, _get_effective_flux

HEIGHTS = np.array([200e3, 300e3, 400e3, 500e3])  # m above the mean radius
MEAN_FLUXES = (65, 80, 100, 125, 150, 175, 200, 250, 300)
DAILY_OFFSETS = (-30, 0, 30, 80)
AP_VALUES = (0, 4, 7, 15, 30, 60, 120, 200, 300)


def compute_mean_densities(f107, f107_mean, ap):
    """
    Computes NRLMSIS's density (kg/m^3) at each height, averaged as the
    table is (see `build_density_table.compute_global_mean`).
    """
    return compute_global_mean(f107, ap, f107_mean, HEIGHTS)


def get_equivalent_index(height, density):
    """
    Gets the index of activity at which TAT-C's table gives a density at a
    height.
    """
    return brentq(
        lambda index: np.log(interpolate_density(height, index) / density), -3, 6
    )


def get_index(coefficients, f107, f107_mean, ap):
    """
    Gets the fitted index of activity: `compute_activity_index` with
    coefficients, without its linear extrapolation beyond the fit's range.
    """
    return _compute_activity_index(f107, f107_mean, ap, coefficients, flux_range=None)


def get_jacchia_index(f107, f107_mean, ap):
    """
    Gets the index of Jacchia's (1971) exospheric temperature interpolated
    linearly between those of the reference levels, for comparison.
    """

    def temperature(f107, f107_mean, ap):
        return (
            379
            + 3.24 * f107_mean
            + 1.3 * (f107 - f107_mean)
            + ap
            + 100 * (1 - np.exp(-0.08 * ap))
        )

    low, moderate, high = (
        temperature(flux, flux, index)
        for flux, index in ((65, 0), (140, 15), (250, 45))
    )
    value = temperature(f107, f107_mean, ap)
    return np.where(
        value > moderate,
        0.5 + 0.5 * (value - moderate) / (high - moderate),
        0.5 * (value - low) / (moderate - low),
    )


def report_density_errors(label, indices, densities):
    """
    Prints the bias and rms of the logarithms of the table's densities at
    indices relative to NRLMSIS's (rows of heights).
    """
    for k, height in enumerate(HEIGHTS):
        error = np.log(interpolate_density(height, indices) / densities[:, k])
        print(
            f"{label} at {height / 1e3:.0f} km: bias {error.mean():+.3f}, "
            + f"rms {np.sqrt(np.mean(error**2)):.3f}"
        )


def main():
    """
    Fits the coefficients and reports their errors.
    """
    grid = [
        (mean + offset, mean, ap)
        for mean, offset, ap in itertools.product(MEAN_FLUXES, DAILY_OFFSETS, AP_VALUES)
        if mean + offset >= 60
    ]
    f107, f107_mean, ap = (np.array(values, dtype=float) for values in zip(*grid))
    equivalent = np.array(
        [
            [
                get_equivalent_index(height, density)
                for height, density in zip(HEIGHTS, compute_mean_densities(*point))
            ]
            for point in grid
        ]
    )
    print(
        "spread of equivalent indices over heights: mean std "
        + f"{equivalent.std(axis=1).mean():.3f}, max {equivalent.std(axis=1).max():.3f}"
    )
    target = equivalent.mean(axis=1)
    fit = least_squares(
        lambda c: get_index(c, f107, f107_mean, ap) - target,
        [0.3, 0.2, 0.08, 0.5, 0.5, 0.0],
    )
    residual = fit.fun
    print(
        "coefficients (daily, geomagnetic, rate, constant, linear, quadratic): "
        + ", ".join(f"{value:.4g}" for value in fit.x)
    )
    print(
        f"grid: rms {np.sqrt(np.mean(residual**2)):.4f}, "
        + f"max {np.abs(residual).max():.4f} (Jacchia rms "
        + f"{np.sqrt(np.mean((get_jacchia_index(f107, f107_mean, ap) - target) ** 2)):.4f})"
    )
    reference = get_index(
        fit.x,
        np.array([65, 140, 250.0]),
        np.array([65, 140, 250.0]),
        np.array([0, 15, 45.0]),
    )
    flux = _get_effective_flux(f107, f107_mean, ap, *fit.x[:3])
    print(f"effective fluxes of the grid: {flux.min():.1f} to {flux.max():.1f} sfu")
    print("reference levels:", ", ".join(f"{value:.3f}" for value in reference))

    if len(sys.argv) > 1:
        weather = read_space_weather(sys.argv[1])
        days = weather.loc["1999-01-01":"2024-12-31"].iloc[::30]
        densities = np.array(
            [
                compute_mean_densities(row.f107_previous, row.f107_mean, row.ap)
                for row in days.itertuples()
            ]
        )
        args = (days.f107_previous.values, days.f107_mean.values, days.ap.values)
        report_density_errors("fitted", get_index(fit.x, *args), densities)
        report_density_errors("Jacchia", get_jacchia_index(*args), densities)


if __name__ == "__main__":
    main()
