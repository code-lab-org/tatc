"""
Sizing of spacecraft for pre-Phase A studies: the velocity budgets of their
orbits (raising, holding against drag, station-keeping, and disposal), the propellant of those
budgets, the mass and power of spacecraft sized from their payloads, the
power of electric thrusters, solar arrays and batteries, the risk of
collision with orbital debris, and the transfers of satellites between orbits and along them.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from .budget import (
    DeltaVBudget,
    DisposalRule,
    compute_budget_propellant_mass,
    compute_delta_v_budget,
    compute_disposal_delta_v,
    compute_graveyard_raise,
    compute_injection_delta_v,
    compute_propellant_mass,
    compute_transfer_delta_v,
)
from .collision import (
    FRAGMENT_LENGTH,
    DebrisFlux,
    compute_collision_probability,
    compute_fragment_count,
)
from .eclipses import (
    compute_beta_angle_range,
    compute_eclipse_fraction,
    compute_longest_eclipse_fraction,
)
from .loads import DutyCycles, LoadItem, PowerBudget
from .orbits import LIFETIME_HORIZON, MAX_ECCENTRICITY, OrbitError
from .phasing import compute_drag_phasing_time
from .plane_changes import plan_plane_change
from .power import (
    SOLAR_IRRADIANCE,
    ArrayOrientation,
    PowerSystem,
    SizedPowerSystem,
    compute_orientation_factor,
    size_power_system,
)
from .spacecraft import (
    MassBudget,
    SizedSpacecraft,
    SpacecraftSizing,
    size_spacecraft,
)
from .station_keeping import (
    GEOSYNCHRONOUS_ALTITUDE,
    StationKeeping,
    StationKeepingBudget,
    compute_station_keeping,
)
from .transfers import (
    OrbitManeuver,
    OrbitTransfer,
    get_argument_of_latitude,
    get_mean_elements,
    plan_launch_transfers,
    plan_transfer,
    plan_transfer_to,
)

__all__ = [
    "DeltaVBudget",
    "DisposalRule",
    "compute_budget_propellant_mass",
    "compute_delta_v_budget",
    "compute_disposal_delta_v",
    "compute_graveyard_raise",
    "compute_injection_delta_v",
    "compute_propellant_mass",
    "compute_transfer_delta_v",
    "FRAGMENT_LENGTH",
    "DebrisFlux",
    "compute_collision_probability",
    "compute_fragment_count",
    "SOLAR_IRRADIANCE",
    "ArrayOrientation",
    "DutyCycles",
    "LoadItem",
    "PowerBudget",
    "PowerSystem",
    "SizedPowerSystem",
    "compute_beta_angle_range",
    "compute_eclipse_fraction",
    "compute_longest_eclipse_fraction",
    "compute_orientation_factor",
    "size_power_system",
    "LIFETIME_HORIZON",
    "MAX_ECCENTRICITY",
    "OrbitError",
    "compute_drag_phasing_time",
    "MassBudget",
    "SizedSpacecraft",
    "SpacecraftSizing",
    "size_spacecraft",
    "GEOSYNCHRONOUS_ALTITUDE",
    "StationKeeping",
    "StationKeepingBudget",
    "compute_station_keeping",
    "OrbitManeuver",
    "OrbitTransfer",
    "get_argument_of_latitude",
    "get_mean_elements",
    "plan_launch_transfers",
    "plan_plane_change",
    "plan_transfer",
    "plan_transfer_to",
]
