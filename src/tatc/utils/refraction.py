"""
Refractivity of the atmosphere at microwave frequencies, by which signals bend
(such as those of radio occultations).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from typing import Any

REFERENCE_REFRACTIVITY = 315.0
"""The refractivity (N-units) at sea level of the global reference atmosphere of
Recommendation ITU-R P.453."""

REFERENCE_REFRACTIVITY_SCALE_HEIGHT = 7350.0
"""The height (meters) over which the refractivity of the global reference
atmosphere of Recommendation ITU-R P.453 falls by a factor of e."""

_VAPOR_RATIO = 0.622
"""The ratio of the molar masses of water vapor and dry air."""


def compute_refractivity(
    pressure: Any, temperature: Any, specific_humidity: Any = 0
) -> Any:
    """
    Computes the refractivity of the air at microwave frequencies (the
    refractive index, less 1, in parts per million), by the formula of Smith
    and Weintraub (1953) of its pressure `p`, temperature `T`, and partial
    pressure of water vapor `e` (in hPa and K): `77.6 p / T + 3.73e5 e / T^2`.

    Args:
        pressure (Any): The pressure of the air (Pa): a number, an array, or
            the variable of a dataset (such as a nature run), as are the
            others.
        temperature (Any): The temperature (K).
        specific_humidity (Any): The mass of water vapor in a mass of moist
            air (kg/kg), or 0 (default) for dry air.

    Returns:
        Any: The refractivity (N-units).
    """
    vapor_pressure = (
        pressure
        * specific_humidity
        / (_VAPOR_RATIO + (1 - _VAPOR_RATIO) * specific_humidity)
    )
    return 0.776 * pressure / temperature + 3.73e3 * vapor_pressure / temperature**2
