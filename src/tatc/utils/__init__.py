"""
Utility functions for the TATC library.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from typing import Any

from .._core.moved import (
    MOVED as _MOVED,
    get_moved_module as _get_moved_module,
)
from .atmosphere import (
    MAX_DENSITY_ALTITUDE,
    MIN_DENSITY_ALTITUDE,
    SOLAR_ACTIVITY_LEVELS,
    SolarActivity,
    SolarCycle,
    altitude_to_pressure,
    compute_atmospheric_density,
    get_solar_activity,
    get_years_between,
    interpolate_density,
    pressure_to_altitude,
)
from .element_sets import read_element_sets
from .ellipsoid import (
    compute_ellipsoid_intersection,
    compute_tangent_point,
    geodetic_to_rectangular,
    rectangular_to_geodetic,
)
from .formatting import zero_pad
from .decay import (
    DEFAULT_DRAG_COEFFICIENT,
    compute_decay_rates,
    compute_drag_acceleration,
    compute_drag_delta_v,
    compute_orbit_decay,
    compute_orbit_lifetime,
)
from .geoid import compute_geoid_height
from .geometry import (
    geodesic_destination,
    geodesic_distance,
    get_planar_bounds,
    hash_geometry,
    normalize_geometry,
    project_polygon_to_elevation,
    split_polygon,
)
from .glint import (
    compute_glint_angle,
    compute_specular_point,
    compute_subsolar_latitude,
)
from . import link_budget as _link_budget
from .link_budget import (
    BandDefaults,
    compute_antenna_gain,
    compute_atmospheric_loss,
    combine_carrier_ratios,
    compute_carrier_to_noise_and_interference_density,
    compute_carrier_to_noise_density,
    compute_free_space_path_loss,
    compute_link_rate,
    compute_mode_rate,
    compute_shannon_rate,
    compute_sky_noise_temperature,
    get_band,
    get_eirp,
    get_frequency,
    get_g_over_t,
)
from .observation import (
    compute_along_track_field_of_view,
    compute_coverage_area,
    compute_earth_central_angle,
    compute_min_altitude,
    compute_nadir_angle,
    compute_slant_range,
    compute_field_of_regard,
    compute_local_incidence_angle,
    compute_max_access_time,
    compute_max_transit_time,
    compute_min_along_track_distance,
    compute_min_elevation_angle,
    field_of_regard_to_swath_width,
    swath_width_to_field_of_regard,
    swath_width_to_field_of_view,
)
from .orbital import (
    compute_apoapsis_radius,
    compute_hohmann_delta_v,
    compute_argument_of_latitude,
    compute_ascending_argument_of_latitude,
    compute_ground_inertial_velocity,
    compute_ground_surface_velocity,
    compute_j2_aop_rate,
    compute_j2_mean_motion_rate,
    compute_j2_raan_rate,
    compute_orbit_inertial_velocity,
    compute_vnb_frame,
    mean_anomaly_to_true_anomaly,
    mean_motion_to_orbit_period,
    mean_motion_to_semimajor_axis,
    semimajor_axis_to_mean_motion,
    semimajor_axis_to_orbit_period,
    true_anomaly_to_mean_anomaly,
)
from .projection import (
    NadirReference,
    VelocityFrame,
    ViewGeometry,
    compute_cone_and_azimuth,
    compute_ground_advance,
    compute_ground_sample_azimuth,
    compute_ground_sample_size,
    compute_incidence_angle,
    compute_view_angles,
    compute_view_tangents,
)
from .footprints import (
    buffer_footprint,
    buffer_target,
    compute_footprint,
    compute_limb,
    compute_projected_ray_position,
    compute_static_track,
    compute_swept_footprints,
)
from .propagation import align_element_switches
from .radar import (
    compute_radar_beam_height,
    compute_radar_footprint,
    compute_radar_footprint_profile,
    compute_radar_ground_range,
    compute_radar_ground_range_bounds,
    compute_radar_slant_range,
    compute_terrain_elevation_angle,
)
from .surface import compute_number_samples
from .time import to_datetime64_ns

__all__ = [
    "BandDefaults",
    "compute_antenna_gain",
    "compute_atmospheric_loss",
    "combine_carrier_ratios",
    "compute_carrier_to_noise_and_interference_density",
    "compute_carrier_to_noise_density",
    "compute_free_space_path_loss",
    "compute_link_rate",
    "compute_mode_rate",
    "compute_shannon_rate",
    "compute_sky_noise_temperature",
    "get_band",
    "get_eirp",
    "get_frequency",
    "get_g_over_t",
    "compute_geoid_height",
    "DEFAULT_DRAG_COEFFICIENT",
    "compute_decay_rates",
    "compute_drag_acceleration",
    "compute_drag_delta_v",
    "compute_orbit_decay",
    "compute_orbit_lifetime",
    "compute_along_track_field_of_view",
    "compute_coverage_area",
    "compute_earth_central_angle",
    "compute_min_altitude",
    "compute_nadir_angle",
    "compute_slant_range",
    "NadirReference",
    "VelocityFrame",
    "ViewGeometry",
    "align_element_switches",
    "read_element_sets",
    "MAX_DENSITY_ALTITUDE",
    "MIN_DENSITY_ALTITUDE",
    "SOLAR_ACTIVITY_LEVELS",
    "SolarActivity",
    "SolarCycle",
    "altitude_to_pressure",
    "compute_atmospheric_density",
    "get_solar_activity",
    "get_years_between",
    "interpolate_density",
    "buffer_footprint",
    "buffer_target",
    "compute_apoapsis_radius",
    "compute_hohmann_delta_v",
    "compute_argument_of_latitude",
    "compute_ascending_argument_of_latitude",
    "compute_cone_and_azimuth",
    "compute_field_of_regard",
    "compute_footprint",
    "compute_glint_angle",
    "compute_ground_inertial_velocity",
    "compute_ground_surface_velocity",
    "compute_j2_aop_rate",
    "compute_j2_mean_motion_rate",
    "compute_j2_raan_rate",
    "compute_limb",
    "compute_local_incidence_angle",
    "compute_max_access_time",
    "compute_max_transit_time",
    "compute_min_along_track_distance",
    "compute_min_elevation_angle",
    "compute_number_samples",
    "compute_orbit_inertial_velocity",
    "compute_projected_ray_position",
    "compute_radar_beam_height",
    "compute_radar_footprint",
    "compute_radar_footprint_profile",
    "compute_radar_ground_range",
    "compute_radar_ground_range_bounds",
    "compute_radar_slant_range",
    "compute_specular_point",
    "compute_subsolar_latitude",
    "compute_static_track",
    "compute_swept_footprints",
    "compute_terrain_elevation_angle",
    "compute_ground_advance",
    "compute_ground_sample_azimuth",
    "compute_ground_sample_size",
    "compute_incidence_angle",
    "compute_view_angles",
    "compute_view_tangents",
    "field_of_regard_to_swath_width",
    "geodesic_destination",
    "geodesic_distance",
    "get_planar_bounds",
    "hash_geometry",
    "mean_anomaly_to_true_anomaly",
    "mean_motion_to_orbit_period",
    "mean_motion_to_semimajor_axis",
    "normalize_geometry",
    "pressure_to_altitude",
    "project_polygon_to_elevation",
    "semimajor_axis_to_mean_motion",
    "semimajor_axis_to_orbit_period",
    "split_polygon",
    "swath_width_to_field_of_regard",
    "swath_width_to_field_of_view",
    "to_datetime64_ns",
    "true_anomaly_to_mean_anomaly",
    "zero_pad",
    "compute_ellipsoid_intersection",
    "compute_tangent_point",
    "geodetic_to_rectangular",
    "rectangular_to_geodetic",
    "compute_vnb_frame",
]


def __getattr__(name: str) -> Any:
    # the former modules of utilities (deprecated)
    if f"{__name__}.{name}" in _MOVED:
        return _get_moved_module(__name__, name)
    # get_link_modes, which moved to tatc.schemas (deprecated)
    if name == "get_link_modes":
        return _link_budget.get_link_modes
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
