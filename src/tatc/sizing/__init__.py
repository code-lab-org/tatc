"""
Sizing of spacecraft for pre-Phase A studies: the velocity budgets of their
orbits (raising, holding against drag, and disposal), the propellant of those
budgets, the mass and power of spacecraft sized from their payloads, the
power of electric thrusters, and solar arrays and batteries.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from .budget import (
    DeltaVBudget,
    DisposalRule,
    compute_budget_propellant_mass,
    compute_delta_v_budget,
    compute_disposal_delta_v,
    compute_propellant_mass,
    compute_transfer_delta_v,
)
from .power import (
    SOLAR_IRRADIANCE,
    PowerSystem,
    SizedPowerSystem,
    compute_eclipse_fraction,
    compute_flow_aligned_orientation,
    compute_longest_eclipse_fraction,
    size_power_system,
)
from .spacecraft import (
    LIFETIME_HORIZON,
    OrbitError,
    SizedSpacecraft,
    SpacecraftSizing,
    size_spacecraft,
)

__all__ = [
    "DeltaVBudget",
    "DisposalRule",
    "compute_budget_propellant_mass",
    "compute_delta_v_budget",
    "compute_disposal_delta_v",
    "compute_propellant_mass",
    "compute_transfer_delta_v",
    "SOLAR_IRRADIANCE",
    "PowerSystem",
    "SizedPowerSystem",
    "compute_eclipse_fraction",
    "compute_flow_aligned_orientation",
    "compute_longest_eclipse_fraction",
    "size_power_system",
    "LIFETIME_HORIZON",
    "OrbitError",
    "SizedSpacecraft",
    "SpacecraftSizing",
    "size_spacecraft",
]
