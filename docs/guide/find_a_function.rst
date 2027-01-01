=======================
What Do You Want to Do?
=======================

Find the functions that answer a question, and a notebook that uses them. Each
function's documentation also names the notebooks that use it, and each notebook
ends with the functions it uses. For the inputs that most of them share, read
:doc:`concepts`.

.. contents::
   :local:

Observations and Coverage
=========================

.. list-table::
   :header-rows: 1
   :widths: 34 38 28

   * - Question
     - Start with
     - See
   * - When does a satellite observe a place?
     - :py:obj:`~tatc.analysis.collect_observations`, :py:obj:`~tatc.analysis.collect_region_observations`
     - :doc:`/examples/getting_started/CollectObservations`
   * - How often is it observed?
     - :py:obj:`~tatc.analysis.aggregate_observations`, :py:obj:`~tatc.analysis.reduce_observations`, :py:obj:`~tatc.analysis.compute_revisit_statistics`
     - :doc:`/examples/getting_started/CollectObservations`, :doc:`/validation/coverage/ValidateRevisitSentinel2`
   * - Which design covers its targets best?
     - :py:obj:`~tatc.analysis.summarize_coverage`
     - :doc:`/examples/getting_started/ComputeCoverage`
   * - How does coverage vary over a region or the Earth?
     - :py:obj:`~tatc.generation.generate_points_fibonacci_lattice`, :py:obj:`~tatc.generation.generate_cells_uniform_spacing`, :py:obj:`~tatc.analysis.grid_observations`, :py:obj:`~tatc.visualization.plot_statistic_map`
     - :doc:`/examples/getting_started/ComputeCoverage`, :doc:`/examples/getting_started/VisualizeResults`
   * - What ground does an instrument see?
     - :py:obj:`~tatc.analysis.collect_orbit_track`, :py:obj:`~tatc.analysis.collect_ground_track`, :py:obj:`~tatc.analysis.compute_ground_track`
     - :doc:`/examples/getting_started/CollectOrbitGroundTrack`
   * - How large are its pixels, and how good are its observations?
     - :py:obj:`~tatc.analysis.collect_ground_pixels`, :py:obj:`~tatc.analysis.compute_sample_sizes`, :py:obj:`~tatc.analysis.compute_observation_quality`
     - :doc:`/examples/osse/VisualizeSensingGeometry`, :doc:`/validation/instruments/ValidateSampleSizes`
   * - When do two satellites see the same place at nearly the same time?
     - :py:obj:`~tatc.analysis.find_coincident_observations`, :py:obj:`~tatc.analysis.find_coincident_ground_track`
     - :doc:`/examples/coverage/FindCoincidentObservations`, :doc:`/validation/coverage/ValidateCoincidenceGMIAMSR2`
   * - How do observations compare with those of a reference, or with other measurements, nearby in time and space?
     - :py:obj:`~tatc.analysis.pair_observations`
     - :doc:`/examples/coverage/FindCoincidentObservations`, :doc:`/validation/coverage/ValidateCoincidenceGMIAMSR2`
   * - When are storms, or other moving features, observed?
     - :py:obj:`~tatc.preprocess.find_features`, :py:obj:`~tatc.analysis.collect_feature_observations`, :py:obj:`~tatc.analysis.summarize_lineage_observations`
     - :doc:`/examples/osse/RunOSSEHurricane`, :doc:`/examples/osse/TrackStormLineages`
   * - What do satellites, aircraft, and radars observe together?
     - :py:obj:`~tatc.analysis.collect_footprints`, :py:obj:`~tatc.analysis.collect_footprint_observations`
     - :doc:`/examples/coverage/CombineObservingPlatforms`
   * - Is the sampling sufficient for a mean or a daily cycle?
     - :py:obj:`~tatc.analysis.estimate_sampling_error`, :py:obj:`~tatc.analysis.compute_local_time_coverage`
     - :doc:`/examples/coverage/AssessSamplingSufficiency`, :doc:`/validation/coverage/ValidateSamplingErrorIMERG`

Aircraft, Ground Instruments, and Views through the Atmosphere
==============================================================

.. list-table::
   :header-rows: 1
   :widths: 34 38 28

   * - Question
     - Start with
     - See
   * - What does an aircraft see along its flight?
     - :py:obj:`~tatc.schemas.Trajectory`, :py:obj:`~tatc.analysis.collect_airborne_ground_track`
     - :doc:`/examples/airborne/CollectAirborneGroundTrackP3B`
   * - What do weather radars or towers cover, behind terrain?
     - :py:obj:`~tatc.analysis.collect_radar_track`, :py:obj:`~tatc.analysis.collect_surface_track`, :py:obj:`~tatc.preprocess.compute_terrain_mask`
     - :doc:`/examples/ground_systems/CollectRadarTrack`, :doc:`/examples/ground_systems/CollectSurfaceTrack`
   * - Where are radio occultations?
     - :py:obj:`~tatc.schemas.OccultationReceiver`, :py:obj:`~tatc.analysis.collect_occultations`
     - :doc:`/examples/limb_and_space/CollectRO`, :doc:`/validation/limb_and_space/ValidateROCOSMIC2`
   * - What heights do the bent signals of occultations sample?
     - :py:obj:`~tatc.analysis.refract_occultations`, :py:obj:`~tatc.utils.compute_refractivity`
     - :doc:`/examples/limb_and_space/CollectRO`, :doc:`/validation/limb_and_space/ValidateROCOSMIC2`
   * - Where does a limb sounder look?
     - :py:obj:`~tatc.schemas.LimbSounder`, :py:obj:`~tatc.analysis.collect_limb_soundings`
     - :doc:`/examples/limb_and_space/CollectLimb`, :doc:`/validation/limb_and_space/ValidateLimbMLS`
   * - Where are GNSS signals reflected by the surface?
     - :py:obj:`~tatc.schemas.ReflectometryReceiver`, :py:obj:`~tatc.analysis.collect_reflections`
     - :doc:`/validation/limb_and_space/ValidateReflectionsCYGNSS`
   * - When can one satellite see another?
     - :py:obj:`~tatc.analysis.collect_space_observations`
     - :doc:`/examples/limb_and_space/CollectSpace`
   * - How precise is positioning with a navigation constellation?
     - :py:obj:`~tatc.analysis.compute_dop`
     - :doc:`/examples/ground_systems/ComputeDOP`

Data Delivery and Response
==========================

.. list-table::
   :header-rows: 1
   :widths: 34 38 28

   * - Question
     - Start with
     - See
   * - How soon do observations reach the ground?
     - :py:obj:`~tatc.analysis.collect_downlinks`, :py:obj:`~tatc.analysis.compute_latencies`, :py:obj:`~tatc.analysis.reduce_latencies`
     - :doc:`/examples/getting_started/ComputeLatency`, :doc:`/validation/ground_systems/ValidateLatencyNOAA20`
   * - What if links, storage, or antennas are limited?
     - :py:obj:`~tatc.analysis.compute_data_flow`, :py:obj:`~tatc.analysis.analyze_data_flow`
     - :doc:`/examples/ground_systems/ComputeDataFlow`
   * - What do relays or crosslinks add?
     - :py:obj:`~tatc.analysis.collect_relay_contacts`, :py:obj:`~tatc.analysis.collect_crosslinks`
     - :doc:`/examples/getting_started/EvaluateArchitecture`, :doc:`/validation/trade_studies/ValidateLatencyCrosslinks`
   * - Which ground stations should I use?
     - :py:obj:`~tatc.tradespace.select_ground_stations`, :py:obj:`~tatc.analysis.summarize_contacts`
     - :doc:`/validation/trade_studies/ValidateStationSelectionGSaaS`
   * - How quickly is an event seen?
     - :py:obj:`~tatc.analysis.compute_event_responses`, :py:obj:`~tatc.analysis.compute_response_statistics`
     - :doc:`/examples/response/RespondToEvents`
   * - Which images can an agile satellite take?
     - :py:obj:`~tatc.schemas.Agility`, :py:obj:`~tatc.schemas.PointingLimits`, :py:obj:`~tatc.analysis.collect_imaging_opportunities`, :py:obj:`~tatc.analysis.schedule_tasks`
     - :doc:`/examples/response/RespondToEvents`, :doc:`/validation/trade_studies/ValidateGeometryEOSBench`
   * - How do I replan as conditions change?
     - :py:obj:`~tatc.analysis.select_committed_images`, :py:obj:`~tatc.analysis.schedule_tasks` (with ``committed`` and ``replan_time``)
     - :doc:`/examples/response/ReplanTasks`
   * - Can a satellite store, downlink, and power its plan of images?
     - :py:obj:`~tatc.analysis.compute_data_flow` (with ``DataFlow(generation="observations")``), :py:obj:`~tatc.analysis.schedule_tasks` (with ``downlinks``, ``supply``, and ``loads``), :py:obj:`~tatc.analysis.compute_energy_balance`
     - :doc:`/examples/response/CheckPlanResources`
   * - How do I save a plan, or return results from a service?
     - :py:obj:`~tatc.export.to_dict`, :py:obj:`~tatc.export.from_dict`
     - :doc:`/examples/response/CheckPlanResources`
   * - What throughput does a broadband constellation give?
     - :py:obj:`~tatc.analysis.compute_satellite_capacity`, :py:obj:`~tatc.analysis.compute_network_throughput`
     - :doc:`/validation/trade_studies/ValidateThroughputMegaConstellations`

Simulated Observations (OSSEs)
==============================

.. list-table::
   :header-rows: 1
   :widths: 34 38 28

   * - Question
     - Start with
     - See
   * - What would an instrument measure in a nature run?
     - :py:obj:`~tatc.analysis.sample_field`, :py:obj:`~tatc.analysis.sample_dataset`, :py:obj:`~tatc.analysis.sample_profiles`, :py:obj:`~tatc.analysis.simulate_observation_errors`
     - :doc:`/examples/osse/SimulateObservations`
   * - Will clouds block the view?
     - :py:obj:`~tatc.preprocess.build_climatology`, :py:obj:`~tatc.analysis.sample_climatology`, :py:obj:`~tatc.analysis.simulate_clear_sky`
     - :doc:`/validation/trade_studies/ValidateCloudFreeRevisitSentinel2`
   * - How do I give observations to a data assimilation system?
     - :py:obj:`~tatc.export.to_ioda`, :py:obj:`~tatc.export.to_cf_netcdf`
     - :doc:`/examples/osse/SimulateObservations`

Mission Design and Trade Studies
================================

.. list-table::
   :header-rows: 1
   :widths: 34 38 28

   * - Question
     - Start with
     - See
   * - What is one member of an architecture worth?
     - :py:obj:`~tatc.schemas.Architecture`, :py:obj:`~tatc.analysis.evaluate_architecture`
     - :doc:`/examples/getting_started/EvaluateArchitecture`
   * - Which designs are best, and why?
     - :py:obj:`~tatc.tradespace.DesignSpace`, :py:obj:`~tatc.tradespace.Study`, :py:obj:`~tatc.tradespace.Criteria`, :py:obj:`~tatc.tradespace.summarize`, :py:obj:`~tatc.tradespace.sensitivity`
     - :doc:`/examples/tradespace/EvaluateTradeSpace`, :doc:`/examples/tradespace/ExplainTradeSpace`
   * - How do I search a space too large to enumerate?
     - :py:obj:`~tatc.tradespace.screen`, :py:obj:`~tatc.tradespace.optimize_optuna`, :py:obj:`~tatc.tradespace.optimize_pymoo` (from `initial` designs)
     - :doc:`/examples/tradespace/SearchTradeSpace`
   * - How do I record a study, for a review or to keep?
     - :py:obj:`~tatc.tradespace.record_study`, :py:obj:`~tatc.tradespace.StudyRecord`
     - :doc:`/examples/tradespace/TradeCostAndUtility`
   * - What does a mission cost?
     - :py:obj:`~tatc.tradespace.CostModel`, :py:obj:`~tatc.tradespace.DeploymentSchedule`
     - :doc:`/examples/tradespace/TradeCostAndUtility`
   * - What if satellites fail, or are deployed in stages?
     - :py:obj:`~tatc.tradespace.FailureModel`, :py:obj:`~tatc.tradespace.MissionPlan`, :py:obj:`~tatc.tradespace.Stage`
     - :doc:`/examples/tradespace/PlanForFailures`, :doc:`/examples/tradespace/PlanDeployment`
   * - What if launches are late or stand down after a failure, or satellites are launched only on need?
     - :py:obj:`~tatc.tradespace.FailureModel` (its `launch_delay_years` and `stand_down_years`), :py:obj:`~tatc.tradespace.ExponentialDelay`, :py:obj:`~tatc.tradespace.Stage` (its `on_failure`)
     - :doc:`/validation/trade_studies/ValidateLaunchOnNeedGPS`
   * - What if satellites run out of propellant, or lose an instrument?
     - :py:obj:`~tatc.tradespace.PropellantSupply`, :py:obj:`~tatc.tradespace.FailureModel` (its `instruments`), :py:obj:`~tatc.tradespace.RestorationPolicy` (its `critical_instruments` and `anticipation_years`)
     - :doc:`/validation/trade_studies/ValidateSatelliteLives`
   * - Is it worth repairing and refueling satellites in orbit, and how many servicers does it take?
     - :py:obj:`~tatc.tradespace.ServicingPolicy`, :py:obj:`~tatc.tradespace.RestorationPolicy` (its `servicing`), :py:obj:`~tatc.tradespace.evaluate_spares`, :py:obj:`~tatc.tradespace.simulate_spares` (their `servicing`)
     - :doc:`/validation/trade_studies/ValidateServicing`
   * - When should failed satellites be replaced, given how many are left and how long the mission lasts?
     - :py:obj:`~tatc.tradespace.ReplenishmentModel`, :py:obj:`~tatc.tradespace.OrderPolicy`, :py:obj:`~tatc.tradespace.RestorationPolicy` (its `resupply`)
     - :doc:`/validation/trade_studies/ValidateAdaptiveOrders`
   * - Should spares wait on the ground or in orbit, and how many?
     - :py:obj:`~tatc.tradespace.ReplenishmentModel` (its `max_ground`, `max_spares`, and `spare_failure_rate`), :py:obj:`~tatc.tradespace.PlaneOrder`, :py:obj:`~tatc.tradespace.FailureModel` (its `spare_aging`)
     - :doc:`/validation/trade_studies/ValidateAdaptiveOrders`
   * - What do orbit planes save if they share the spares on the ground?
     - :py:obj:`~tatc.tradespace.SharedStockModel`, :py:obj:`~tatc.tradespace.OrderPolicy` (its `shared_ground`)
     - :doc:`/validation/trade_studies/ValidateSharedSpares`
   * - What do several constellations save if they share launches of spares, and what do they see then?
     - :py:obj:`~tatc.tradespace.JointSupplyChain`, :py:obj:`~tatc.tradespace.JointSparesPolicy`, :py:obj:`~tatc.tradespace.JointResupply`, :py:obj:`~tatc.tradespace.evaluate_joint_spares`, :py:obj:`~tatc.tradespace.simulate_joint_spares`
     - :doc:`/validation/trade_studies/ValidateJointSpares`
   * - How many spares should each plane have, from where, and what does the constellation see with them?
     - :py:obj:`~tatc.tradespace.SparesPolicy`, :py:obj:`~tatc.tradespace.RestorationPolicy` (its `resupply`), :py:obj:`~tatc.tradespace.evaluate_spares`, :py:obj:`~tatc.tradespace.simulate_spares`, :py:obj:`~tatc.tradespace.SupplyChain` (its `spare_failure_rate`)
     - :doc:`/validation/trade_studies/ValidateSparesCoverage`, :doc:`/validation/trade_studies/ValidateSparesMultiEchelon`
   * - How does what a constellation achieves change as its planes drift and seasons pass?
     - :py:obj:`~tatc.tradespace.MissionPlan` (its `window_years`), :py:obj:`~tatc.tradespace.missions.mission.MissionWindows`
     - :doc:`/examples/tradespace/PlanDeployment`
   * - How large a spacecraft, and how much propellant?
     - :py:obj:`~tatc.sizing.size_spacecraft`, :py:obj:`~tatc.sizing.compute_delta_v_budget`, :py:obj:`~tatc.sizing.compute_station_keeping`
     - :doc:`/examples/sizing/SizeSpacecraft`
   * - How long, and how much propellant, to move a satellite to another plane, altitude, or position?
     - :py:obj:`~tatc.sizing.plan_transfer`, :py:obj:`~tatc.sizing.plan_transfer_to`, :py:obj:`~tatc.sizing.OrbitTransfer`
     - :doc:`/validation/orbits/ValidateDeploymentCOSMIC`
   * - When do satellites launched together reach their planes, and what do they observe on the way?
     - :py:obj:`~tatc.tradespace.MissionTransfers`, :py:obj:`~tatc.sizing.plan_launch_transfers`
     - :doc:`/validation/orbits/ValidateDeploymentCOSMIC`
   * - Should the satellites left in a plane spread out after one fails, and how long does it take?
     - :py:obj:`~tatc.tradespace.RestorationPolicy` (its `respacings`), :py:obj:`~tatc.tradespace.MissionTransfers` (its `delta_v`), :py:obj:`~tatc.sizing.compute_drag_phasing_time`
     - :doc:`/validation/orbits/ValidatePhasingFlock`
   * - Which satellites should maneuver to see more of a storm or a fire, when, and for how much propellant?
     - :py:obj:`~tatc.tradespace.ManeuverPlanner`, :py:obj:`~tatc.tradespace.ManeuverPlan`
     - :doc:`/validation/coverage/ValidateManeuversStorms`
   * - How soon can a satellite in orbit, or one launched on demand, pass over a place?
     - :py:obj:`~tatc.sizing.find_flyovers`, :py:obj:`~tatc.sizing.plan_launch`
     - :doc:`/validation/orbits/ValidateFlyoversLaunches`
   * - Should events be met with more satellites, maneuvers, or launches on demand?
     - :py:obj:`~tatc.tradespace.compare_responses`, :py:obj:`~tatc.tradespace.ResponseOption`
     - :doc:`/examples/response/CompareResponses`
   * - How much mass and power with margins, and with loads by activity?
     - :py:obj:`~tatc.sizing.SpacecraftSizing`, :py:obj:`~tatc.sizing.MassBudget`, :py:obj:`~tatc.sizing.PowerBudget`
     - :doc:`/examples/sizing/SizeSpacecraft`
   * - How long does an orbit last?
     - :py:obj:`~tatc.utils.compute_orbit_lifetime`, :py:obj:`~tatc.utils.SolarCycle`
     - :doc:`/examples/sizing/PlanForSolarActivity`, :doc:`/validation/orbits/ValidateLifetimeDecay`
   * - Which altitudes repeat their ground track, and with how many satellites?
     - :py:obj:`~tatc.analysis.find_repeat_ground_tracks`, :py:obj:`~tatc.schemas.RepeatGroundTrackOrbit`, :py:obj:`~tatc.tradespace.repeat_track_space`
     - :doc:`/examples/coverage/ChooseRepeatGroundTrack`, :doc:`/validation/orbits/ValidateOrbitGeneration`
   * - What is the smallest constellation that covers a region?
     - :py:obj:`~tatc.analysis.design_constellation_pattern`
     - :doc:`/validation/trade_studies/ValidateConstellationPatternsAPC`

Existing Missions as a Starting Point
=====================================

.. list-table::
   :header-rows: 1
   :widths: 34 38 28

   * - Question
     - Start with
     - See
   * - Is there a model of a real instrument?
     - :py:obj:`~tatc.catalog.list_entries`, :py:obj:`~tatc.catalog.get_entry`
     - :doc:`/examples/getting_started/UseInstrumentCatalog`
   * - Is there a model of a real satellite program or network?
     - :py:obj:`~tatc.catalog.list_systems`, :py:obj:`~tatc.catalog.get_system`
     - :doc:`/examples/getting_started/UseSystemCatalog`
   * - How do I use a satellite's published orbit?
     - :py:obj:`~tatc.schemas.GeneralPerturbationsOrbit`, :py:obj:`~tatc.preprocess.satellites_from_element_sets`
     - :doc:`/examples/getting_started/CollectObservations`
