"""
Defines analysis functions.
"""

from typing import Any

from .._core.moved import MOVED as _MOVED
from .._core.moved import get_moved_module as _get_moved_module
from .airborne_track import collect_airborne_ground_track, compute_airborne_ground_track
from .architecture import (
    ArchitectureEvaluation,
    collect_platform_observations,
    evaluate_architecture,
)
from .communications.broadband import (
    AttenuationTable,
    CoverageSelection,
    compute_earth_fixed_positions,
    compute_network_throughput,
    compute_satellite_demand,
    compute_station_geometry,
    compute_station_link_rates,
    correlate_rain,
    count_satellites_in_view,
    get_grid_links,
    sample_exceedances,
    select_covering_sites,
)
from .communications.capacity import (
    SatelliteCapacity,
    compute_beam_gain,
    compute_coverage_solid_angle,
    compute_satellite_capacity,
)
from .constellation_patterns import (
    ConstellationPattern,
    compute_access_profiles,
    compute_coverage_timeline,
    design_constellation_pattern,
)
from .coincidence import find_coincident_ground_track, find_coincident_observations
from .coverage_metrics import (
    aggregate_observations,
    count_observations,
    grid_observations,
    reduce_observations,
    summarize_coverage,
)
from .communications._observation_data import compute_observation_volumes
from .communications.data_flow import (
    DataFlowResult,
    analyze_data_flow,
    compute_data_flow,
    compute_generation,
    find_data_flow_downlinks,
    is_data_flow_modeled,
)
from .dop_sampling import DopMethod, compute_dop
from .energy import EnergyBalance, compute_energy_balance
from .feature_sampling import (
    collect_feature_observations,
    summarize_lineage_observations,
)
from .field_sampling import (
    sample_climatology,
    sample_dataset,
    sample_field,
    sample_profiles,
)
from .footprints import (
    collect_footprint_observations,
    collect_footprints,
    dissolve_footprints,
)
from .ground_track import (
    collect_ground_pixels,
    collect_ground_track,
    compute_ground_track,
)
from .communications.crosslinks import collect_crosslinks
from .communications.latency_sampling import (
    collect_contact_gaps,
    collect_downlinks,
    collect_relay_contacts,
    compute_latencies,
    grid_latencies,
    reduce_latencies,
    summarize_contacts,
)
from .communications.link_sampling import (
    compute_link_rates,
    get_generation_rate,
    sample_link_geometry,
)
from .limb_sampling import (
    ScanDirection,
    collect_limb_observations,
    collect_limb_soundings,
)
from .matchups import pair_observations
from .observation_quality import (
    compute_observation_quality,
    estimate_correlation_time,
    simulate_clear_sky,
    simulate_observation_errors,
)
from .orbit_track import OrbitCoordinate, OrbitOutput, collect_orbit_track
from .point_sampling import (
    collect_multi_observations,
    collect_observations,
    compute_access_periods,
)
from .radar_track import collect_radar_track, compute_radar_track
from .region_sampling import (
    collect_multi_region_observations,
    collect_region_observations,
    compute_region_access_periods,
)
from .reflectometry import collect_reflections
from .refraction import refract_occultations
from .ro_sampling import collect_occultations, collect_ro_observations
from .sample_sizes import compute_sample_sizes
from .sounding_targets import collect_sounding_observations
from .space_sampling import collect_space_observations
from .communications.commanding import compute_command_times
from .communications.contact_scheduling import schedule_contacts
from .replanning import select_committed_images
from .repeat_ground_tracks import find_repeat_ground_tracks
from .response import (
    compute_event_responses,
    compute_response_statistics,
    estimate_onset_density,
    select_captures,
)
from .tasking import (
    TaskingPlan,
    collect_imaging_opportunities,
    compute_tasking_metrics,
    schedule_tasks,
)
from .binned_means import compare_binned_means, summarize_binned_means
from .sufficiency import (
    compare_sampled_means,
    compute_local_time_coverage,
    compute_local_time_trajectories,
    compute_revisit_statistics,
    estimate_sampling_error,
    sampling_error_variance,
)
from .surface_track import (
    collect_platform_track,
    collect_surface_track,
    compute_platform_track,
    compute_surface_track,
)

__all__ = [
    "AttenuationTable",
    "ConstellationPattern",
    "CoverageSelection",
    "compute_earth_fixed_positions",
    "compute_network_throughput",
    "compute_satellite_demand",
    "compute_station_geometry",
    "compute_station_link_rates",
    "correlate_rain",
    "count_satellites_in_view",
    "get_grid_links",
    "refract_occultations",
    "sample_exceedances",
    "select_covering_sites",
    "SatelliteCapacity",
    "compute_beam_gain",
    "compute_coverage_solid_angle",
    "compute_satellite_capacity",
    "DataFlowResult",
    "analyze_data_flow",
    "compute_observation_volumes",
    "EnergyBalance",
    "compute_energy_balance",
    "compute_data_flow",
    "compute_generation",
    "find_data_flow_downlinks",
    "is_data_flow_modeled",
    "compute_link_rates",
    "get_generation_rate",
    "sample_link_geometry",
    "ArchitectureEvaluation",
    "DopMethod",
    "OrbitCoordinate",
    "OrbitOutput",
    "ScanDirection",
    "aggregate_observations",
    "collect_airborne_ground_track",
    "collect_downlinks",
    "collect_feature_observations",
    "collect_footprint_observations",
    "collect_footprints",
    "collect_ground_pixels",
    "collect_ground_track",
    "collect_limb_observations",
    "collect_limb_soundings",
    "collect_multi_observations",
    "collect_multi_region_observations",
    "collect_observations",
    "collect_orbit_track",
    "collect_platform_observations",
    "collect_platform_track",
    "collect_radar_track",
    "collect_reflections",
    "collect_region_observations",
    "collect_crosslinks",
    "collect_relay_contacts",
    "collect_occultations",
    "collect_ro_observations",
    "collect_sounding_observations",
    "collect_space_observations",
    "collect_surface_track",
    "compare_binned_means",
    "compare_sampled_means",
    "compute_access_periods",
    "compute_access_profiles",
    "compute_coverage_timeline",
    "compute_airborne_ground_track",
    "compute_dop",
    "compute_ground_track",
    "compute_latencies",
    "compute_local_time_coverage",
    "compute_local_time_trajectories",
    "compute_observation_quality",
    "compute_platform_track",
    "compute_radar_track",
    "compute_region_access_periods",
    "compute_revisit_statistics",
    "compute_command_times",
    "compute_event_responses",
    "compute_response_statistics",
    "estimate_onset_density",
    "select_captures",
    "select_committed_images",
    "collect_imaging_opportunities",
    "schedule_tasks",
    "compute_tasking_metrics",
    "TaskingPlan",
    "compute_sample_sizes",
    "compute_surface_track",
    "count_observations",
    "design_constellation_pattern",
    "dissolve_footprints",
    "estimate_correlation_time",
    "estimate_sampling_error",
    "evaluate_architecture",
    "find_coincident_ground_track",
    "find_coincident_observations",
    "find_repeat_ground_tracks",
    "grid_latencies",
    "grid_observations",
    "pair_observations",
    "reduce_latencies",
    "summarize_binned_means",
    "summarize_contacts",
    "summarize_coverage",
    "summarize_lineage_observations",
    "schedule_contacts",
    "collect_contact_gaps",
    "reduce_observations",
    "sample_climatology",
    "sample_dataset",
    "sample_field",
    "sample_profiles",
    "sampling_error_variance",
    "simulate_clear_sky",
    "simulate_observation_errors",
]


def __getattr__(name: str) -> Any:
    # the former modules of communications (deprecated)
    if f"{__name__}.{name}" in _MOVED:
        return _get_moved_module(__name__, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
