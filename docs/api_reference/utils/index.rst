=================
Utility Functions
=================

.. api-summary::

Orbits
------

Conversions of orbital elements, velocities, and the precession of orbits.

.. autofunction:: tatc.utils.mean_anomaly_to_true_anomaly

.. autofunction:: tatc.utils.true_anomaly_to_mean_anomaly

.. autofunction:: tatc.utils.semimajor_axis_to_orbit_period

.. autofunction:: tatc.utils.semimajor_axis_to_mean_motion

.. autofunction:: tatc.utils.mean_motion_to_orbit_period

.. autofunction:: tatc.utils.mean_motion_to_semimajor_axis

.. autofunction:: tatc.utils.compute_apoapsis_radius

.. autofunction:: tatc.utils.compute_orbit_inertial_velocity

.. autofunction:: tatc.utils.compute_ground_inertial_velocity

.. autofunction:: tatc.utils.compute_ground_surface_velocity

.. autofunction:: tatc.utils.compute_vnb_frame

.. autofunction:: tatc.utils.compute_argument_of_latitude

.. autofunction:: tatc.utils.compute_ascending_argument_of_latitude

.. autofunction:: tatc.utils.compute_j2_raan_rate

.. autofunction:: tatc.utils.compute_j2_aop_rate

.. autofunction:: tatc.utils.compute_j2_mean_motion_rate

.. autofunction:: tatc.utils.compute_hohmann_delta_v

Element Sets
------------

Files of element sets, and the orbits between them.

.. autofunction:: tatc.utils.read_element_sets

.. autofunction:: tatc.utils.align_element_switches

Observation Geometry
--------------------

Angles, ranges, and areas of views, and the times and rates of access.

.. autofunction:: tatc.utils.swath_width_to_field_of_regard

.. autofunction:: tatc.utils.swath_width_to_field_of_view

.. autofunction:: tatc.utils.field_of_regard_to_swath_width

.. autofunction:: tatc.utils.compute_field_of_regard

.. autofunction:: tatc.utils.compute_min_elevation_angle

.. autofunction:: tatc.utils.compute_nadir_angle

.. autofunction:: tatc.utils.compute_earth_central_angle

.. autofunction:: tatc.utils.compute_slant_range

.. autofunction:: tatc.utils.compute_coverage_area

.. autofunction:: tatc.utils.compute_min_altitude

.. autofunction:: tatc.utils.compute_local_incidence_angle

.. autofunction:: tatc.utils.compute_max_access_time

.. autofunction:: tatc.utils.compute_max_transit_time

.. autofunction:: tatc.utils.compute_min_along_track_distance

.. autofunction:: tatc.utils.compute_along_track_field_of_view

.. autofunction:: tatc.utils.estimate_visits_per_day

Views and Ground Samples
------------------------

The orientation of views, and the angles and samples at which they meet the ground.

.. autoclass:: tatc.utils.VelocityFrame
  :members:

.. autoclass:: tatc.utils.NadirReference
  :members:

.. autoclass:: tatc.utils.ViewGeometry
  :members:

.. autofunction:: tatc.utils.compute_view_tangents

.. autofunction:: tatc.utils.compute_view_angles

.. autofunction:: tatc.utils.compute_cone_and_azimuth

.. autofunction:: tatc.utils.compute_incidence_angle

.. autofunction:: tatc.utils.compute_ground_sample_size

.. autofunction:: tatc.utils.compute_ground_sample_azimuth

.. autofunction:: tatc.utils.compute_ground_advance

Footprints
----------

The areas of the ground that views cover.

.. autofunction:: tatc.utils.compute_footprint

.. autofunction:: tatc.utils.compute_swept_footprints

.. autofunction:: tatc.utils.compute_limb

.. autofunction:: tatc.utils.compute_projected_ray_position

.. autofunction:: tatc.utils.compute_static_track

.. autofunction:: tatc.utils.buffer_footprint

.. autofunction:: tatc.utils.buffer_target

Sun and Glint
-------------

.. autofunction:: tatc.utils.compute_specular_point

.. autofunction:: tatc.utils.compute_glint_angle

.. autofunction:: tatc.utils.compute_subsolar_latitude

Ellipsoid and Geoid
-------------------

Positions on the WGS 84 ellipsoid, and heights above it.

.. autofunction:: tatc.utils.geodetic_to_rectangular

.. autofunction:: tatc.utils.rectangular_to_geodetic

.. autofunction:: tatc.utils.compute_ellipsoid_intersection

.. autofunction:: tatc.utils.compute_tangent_point

.. autofunction:: tatc.utils.compute_reflection_point

.. autofunction:: tatc.utils.compute_geoid_height

Geometries
----------

Points and polygons in longitude and latitude.

.. autofunction:: tatc.utils.split_polygon

.. autofunction:: tatc.utils.normalize_geometry

.. autofunction:: tatc.utils.project_polygon_to_elevation

.. autofunction:: tatc.utils.hash_geometry

.. autofunction:: tatc.utils.geodesic_distance

.. autofunction:: tatc.utils.geodesic_destination

.. autofunction:: tatc.utils.get_planar_bounds

.. autofunction:: tatc.utils.compute_number_samples

.. autofunction:: tatc.utils.compute_cell_areas

Atmosphere and Solar Activity
-----------------------------

The pressure and refractivity of the lower atmosphere, and the density of the thermosphere with the activity of the Sun.

.. autofunction:: tatc.utils.altitude_to_pressure

.. autofunction:: tatc.utils.pressure_to_altitude

.. autofunction:: tatc.utils.compute_refractivity

.. autofunction:: tatc.utils.compute_atmospheric_density

.. autofunction:: tatc.utils.interpolate_density

.. autodata:: tatc.utils.atmosphere.SolarActivity

.. autopydantic_model:: tatc.utils.SolarCycle
   :members:

.. autopydantic_model:: tatc.utils.SolarActivityHistory
   :members:

.. autofunction:: tatc.utils.read_space_weather

.. autofunction:: tatc.utils.compute_activity_index

.. autofunction:: tatc.utils.get_solar_activity

.. autofunction:: tatc.utils.get_years_between

.. autodata:: tatc.utils.atmosphere.SOLAR_ACTIVITY_LEVELS
   :no-value:

.. autodata:: tatc.utils.atmosphere.MIN_DENSITY_ALTITUDE

.. autodata:: tatc.utils.atmosphere.MAX_DENSITY_ALTITUDE

Drag and Orbit Decay
--------------------

.. autofunction:: tatc.utils.compute_orbit_lifetime

.. autofunction:: tatc.utils.compute_orbit_decay

.. autofunction:: tatc.utils.compute_decay_rates

.. autofunction:: tatc.utils.compute_drag_acceleration

.. autofunction:: tatc.utils.compute_drag_delta_v

.. autodata:: tatc.utils.decay.DEFAULT_DRAG_COEFFICIENT

Weather Radar
-------------

The beams of ground radars, and the areas they cover.

.. autofunction:: tatc.utils.compute_radar_beam_height

.. autofunction:: tatc.utils.compute_radar_ground_range

.. autofunction:: tatc.utils.compute_radar_slant_range

.. autofunction:: tatc.utils.compute_radar_ground_range_bounds

.. autofunction:: tatc.utils.compute_terrain_elevation_angle

.. autofunction:: tatc.utils.compute_radar_footprint

.. autofunction:: tatc.utils.compute_radar_footprint_profile

Link Budgets
------------

.. autofunction:: tatc.utils.compute_link_rate

.. autofunction:: tatc.utils.compute_free_space_path_loss

.. autofunction:: tatc.utils.compute_antenna_gain

.. autofunction:: tatc.utils.compute_atmospheric_loss

.. autofunction:: tatc.utils.compute_sky_noise_temperature

.. autofunction:: tatc.utils.compute_carrier_to_noise_density

.. autofunction:: tatc.utils.combine_carrier_ratios

.. autofunction:: tatc.utils.compute_carrier_to_noise_and_interference_density

.. autofunction:: tatc.utils.compute_mode_rate

.. autofunction:: tatc.utils.compute_shannon_rate

.. autofunction:: tatc.utils.get_band

.. autofunction:: tatc.utils.get_eirp

.. autofunction:: tatc.utils.get_frequency

.. autofunction:: tatc.utils.get_g_over_t

.. autoclass:: tatc.utils.BandDefaults

Times and Formatting
--------------------

.. autofunction:: tatc.utils.to_datetime64_ns

.. autofunction:: tatc.utils.zero_pad
