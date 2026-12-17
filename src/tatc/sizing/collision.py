"""
Collision risk of spacecraft with orbital debris: the flux of debris in
cells of altitude and inclination (such as ESA's MASTER model gives), the
probability of a collision over a duration (the kinetic gas model of
Klinkrad, "Space Debris: Models and Risk Analysis", 2006), and the fragments
of a catastrophic collision (NASA's standard breakup model, Johnson et al.,
"NASA's new breakup model of EVOLVE 4.0", 2001), whose product is the
emission potential of Mackintosh, Smith, and McGrath ("Collision risk from
performance requirements in Earth observation mission design", 2026).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
from pydantic import BaseModel, ConfigDict, Field, model_validator

from ..constants import EARTH_MEAN_RADIUS
from ..schemas.orbit import AllOrbits

FRAGMENT_LENGTH = 0.1
"""float: The least characteristic length (meters) of the fragments of a
collision that `compute_fragment_count` counts by default: 10 cm, the size of
objects tracked in low Earth orbit (as Maury et al., 2019, and Mackintosh et
al., 2026, count them)."""

_ORBIT_SAMPLES = 1440
"""The samples of the eccentric anomaly of an eccentric orbit over which to
average the flux of debris."""


class DebrisFlux(BaseModel):
    """
    The flux of orbital debris (objects per square meter per year) that a
    spacecraft meets in each cell of altitude and inclination of its orbit,
    such as ESA's MASTER model gives for debris larger than a size in a
    reference year. Cells are given by their edges, and each includes its
    upper edges (and the first, its lower ones): a table of fluxes in bands
    of 50 km labeled by their upper altitudes gives the band from 250 km to
    300 km at 300 km.
    """

    model_config = ConfigDict(frozen=True, extra="forbid")

    altitudes: list[float] = Field(
        ...,
        min_length=2,
        description="The edges of the cells of altitude (meters above the mean "
        + "radius), ascending.",
    )
    inclinations: list[float] = Field(
        ...,
        min_length=2,
        description="The edges of the cells of inclination (degrees), ascending.",
    )
    flux: list[list[float]] = Field(
        ...,
        description="The flux (per square meter per year) of each cell, by "
        + "inclination (rows) and altitude (columns).",
    )
    size: float | None = Field(
        None, gt=0, description="The least diameter (meters) of the debris."
    )
    source: str | None = Field(
        None,
        description="The source of the fluxes, such as the model and its "
        + "reference year.",
    )

    @model_validator(mode="after")
    def _check_table(self) -> DebrisFlux:
        for name in ("altitudes", "inclinations"):
            if np.any(np.diff(getattr(self, name)) <= 0):
                raise ValueError(f"the edges of the {name} must ascend")
        shape = (len(self.inclinations) - 1, len(self.altitudes) - 1)
        if any(len(row) != shape[1] for row in self.flux) or len(self.flux) != shape[0]:
            raise ValueError(
                f"the flux must have {shape[0]} rows (inclinations) of "
                + f"{shape[1]} cells (altitudes)"
            )
        if np.any(~np.isfinite(self.flux)) or np.any(np.less(self.flux, 0)):
            raise ValueError("the flux must be finite and not negative")
        return self

    def get_flux(
        self, altitude: npt.ArrayLike, inclination: npt.ArrayLike
    ) -> float | npt.NDArray:
        """
        Gets the flux of debris of the cells that contain altitudes and
        inclinations.

        Args:
            altitude (numpy.typing.ArrayLike): The altitudes (meters above
                the mean radius).
            inclination (numpy.typing.ArrayLike): The inclinations (degrees).

        Returns:
            float | numpy.typing.NDArray: The flux (per square meter per
                year) of each cell, of their broadcast shape.

        Raises:
            ValueError: If an altitude or inclination is outside the table.
        """
        rows = _get_cells(self.inclinations, inclination, "inclination")
        columns = _get_cells(self.altitudes, altitude, "altitude")
        flux = np.asarray(self.flux)[rows, columns]
        return float(flux) if np.ndim(flux) == 0 else flux

    def get_orbit_flux(self, orbit: AllOrbits) -> float:
        """
        Gets the flux of debris of an orbit: that of the cell of its altitude
        and inclination, averaged over time for an eccentric orbit, whose
        altitude varies (altitudes above the mean radius).

        Args:
            orbit (tatc.schemas.orbit.AllOrbits): The orbit.

        Returns:
            float: The flux (per square meter per year).

        Raises:
            ValueError: If the orbit's altitudes or inclination are outside
                the table.
        """
        semimajor_axis = orbit.get_semimajor_axis()
        eccentricity = orbit.get_eccentricity()
        inclination = orbit.get_inclination()
        if eccentricity == 0:
            return float(self.get_flux(semimajor_axis - EARTH_MEAN_RADIUS, inclination))
        # uniform in eccentric anomaly, weighted by the time spent there
        anomaly = (np.arange(_ORBIT_SAMPLES) + 0.5) * 2 * np.pi / _ORBIT_SAMPLES
        weights = 1 - eccentricity * np.cos(anomaly)
        altitudes = semimajor_axis * weights - EARTH_MEAN_RADIUS
        flux = self.get_flux(altitudes, inclination)
        return float(np.sum(flux * weights) / np.sum(weights))


def _get_cells(edges: list[float], values: npt.ArrayLike, name: str) -> npt.NDArray:
    """
    Gets the indices of the cells of edges that contain values, each cell
    including its upper edge (and the first, its lower one).
    """
    values = np.asarray(values, dtype=float)
    if (
        np.any(values < edges[0])
        or np.any(values > edges[-1])
        or np.any(np.isnan(values))
    ):
        raise ValueError(
            f"the {name} must be within the table's cells, from {edges[0]:.6g} "
            + f"to {edges[-1]:.6g}"
        )
    return np.maximum(np.searchsorted(edges, values, side="left") - 1, 0)


def compute_collision_probability(
    flux: npt.ArrayLike,
    area: npt.ArrayLike,
    duration: npt.ArrayLike,
    count: npt.ArrayLike = 1,
) -> float | npt.NDArray:
    """
    Computes the probability of at least one collision with debris of
    spacecraft over a duration: `1 - exp(-count * flux * area * duration)`,
    for collisions that arrive as a Poisson process at the mean rate of the
    flux through the spacecraft's area (Klinkrad, 2006, eqs. 10 and 11 of
    Mackintosh et al., 2026).

    Args:
        flux (numpy.typing.ArrayLike): The flux of debris (per square meter
            per year, see `DebrisFlux`).
        area (numpy.typing.ArrayLike): The mean area (square meters) that
            each spacecraft exposes to the debris.
        duration (numpy.typing.ArrayLike): The duration (years).
        count (numpy.typing.ArrayLike): The number of spacecraft, in the
            same flux.

    Returns:
        float | numpy.typing.NDArray: The probability, of the broadcast
            shape of the arguments.

    Raises:
        ValueError: If an argument is negative.
    """
    arguments = [
        np.asarray(value, dtype=float) for value in (flux, area, duration, count)
    ]
    if any(np.any(value < 0) for value in arguments):
        raise ValueError("the flux, area, duration, and count must not be negative")
    probability = -np.expm1(-np.prod(np.broadcast_arrays(*arguments), axis=0))
    return float(probability) if np.ndim(probability) == 0 else probability


def compute_fragment_count(
    mass: npt.ArrayLike, length: float = FRAGMENT_LENGTH
) -> float | npt.NDArray:
    """
    Computes the number of fragments larger than a characteristic length of
    a catastrophic collision, by NASA's standard breakup model: `0.1 *
    mass**0.75 * length**-1.71` (Johnson et al., 2001, eq. 4, for the masses
    in kilograms of both objects and the length in meters; with the
    spacecraft's mass alone, for debris much lighter than it, as eq. 12 of
    Mackintosh et al., 2026).

    Args:
        mass (numpy.typing.ArrayLike): The mass (kg) of the colliding objects.
        length (float): The least characteristic length (meters) of the
            fragments, by default 10 cm (see `FRAGMENT_LENGTH`).

    Returns:
        float | numpy.typing.NDArray: The number of fragments, of the shape
            of the masses.

    Raises:
        ValueError: If a mass is negative or the length is not positive.
    """
    mass = np.asarray(mass, dtype=float)
    if np.any(mass < 0):
        raise ValueError("the mass must not be negative")
    if length <= 0:
        raise ValueError("the characteristic length must be positive")
    fragments = 0.1 * mass**0.75 * length**-1.71
    return float(fragments) if np.ndim(fragments) == 0 else fragments
