===========================
Constellations and Missions
===========================

The parts of observation studies (see `ObservationStudy`): the layouts of
constellations, their deployment, the failures of their satellites, the
phases and histories of their missions, their costs, and their cash flows
(income and net present value) in the scenarios of uncertain processes
in time. Studies use them
through a `MissionPlan` and `Failures`; the rest are for analyses of their
own. Their modules are in the subpackage `tatc.tradespace.missions` (their
former paths, such as `tatc.tradespace.cost`, are deprecated), with the plans of
spares in its package `spares` and the responses to events in its package
`responses`.

.. api-summary::

Constellations
==============

.. automodule:: tatc.tradespace.missions.constellations
   :no-members:

.. autoclass:: tatc.tradespace.missions.constellations.Layout
   :members: planes, orbits, names, describe, satellites, build

.. autoclass:: tatc.tradespace.missions.constellations.Plane

.. autofunction:: tatc.tradespace.layout_of

.. autoclass:: tatc.tradespace.missions.constellations.WalkerLayout

.. autoclass:: tatc.tradespace.missions.constellations.SSOPlanesLayout

.. autoclass:: tatc.tradespace.missions.constellations.PlanesLayout

.. autoclass:: tatc.tradespace.missions.constellations.SOCLayout

.. autoclass:: tatc.tradespace.missions.constellations.MOGLayout

.. autoclass:: tatc.tradespace.missions.constellations.RepeatTrackLayout
   :members: delays

.. autoclass:: tatc.tradespace.missions.constellations.Layouts

.. autofunction:: tatc.tradespace.missions.constellations.plane_sizes

.. autofunction:: tatc.tradespace.missions.constellations.hours_to_time

.. autofunction:: tatc.tradespace.missions.constellations.remove_failures

Deployment
==========

.. automodule:: tatc.tradespace.missions.deployment
   :no-members:

.. autoclass:: tatc.tradespace.DeploymentSchedule
   :members: plan, launches_of

.. autoclass:: tatc.tradespace.Stage

.. autoclass:: tatc.tradespace.missions.deployment.Deployment
   :members: simulate, simulate_many, planned, planned_scenarios, decisions, scenario_count, phases, begin, end, deployed, units, stages, policy, capability, transfers, spacing

.. automodule:: tatc.tradespace.missions.events
   :no-members:

.. autoclass:: tatc.tradespace.missions.events.PlannedPlane

.. autoclass:: tatc.tradespace.missions.events.Launch
   :members: transfers, arrivals

.. autofunction:: tatc.tradespace.missions.events.count_launches

.. autoclass:: tatc.tradespace.missions.events.Production

.. autoclass:: tatc.tradespace.missions.mission.Decision
   :members: time, since_launch, stage, satellites_operating, history, stages_deployed, capability, scenario, value

.. automodule:: tatc.tradespace.missions.transfers
   :no-members:

.. autoclass:: tatc.tradespace.MissionTransfers
   :members: size

.. autoclass:: tatc.tradespace.missions.transfers.TransferPlanner
   :members: launch, restore, move, spare, shift

.. automodule:: tatc.tradespace.missions.respacing
   :no-members:

.. autoclass:: tatc.tradespace.missions.respacing.PlaneSpacing
   :members: get_shifts, get_years

Uncertain Processes
===================

.. automodule:: tatc.tradespace.processes
   :no-members:

.. autoclass:: tatc.tradespace.GeometricBrownianMotion
   :members: from_growth

.. autoclass:: tatc.tradespace.OrnsteinUhlenbeck

.. autoclass:: tatc.tradespace.PoissonProcess

.. autoclass:: tatc.tradespace.LogisticGrowth
   :members: from_growth

.. autoclass:: tatc.tradespace.processes.Process
   :members: sample, expected

.. autoclass:: tatc.tradespace.Paths
   :members: values, grid, index, at, scenario, expected

.. autofunction:: tatc.tradespace.processes.get_times

.. autoclass:: tatc.tradespace.Threshold
   :members: met, decide, first
   :special-members: __call__

Staged Deployment Paths
=======================

.. automodule:: tatc.tradespace.missions.staging
   :no-members:

.. autofunction:: tatc.tradespace.expected_discounts

.. autoclass:: tatc.tradespace.PassageDiscounts
   :members: later

.. autoclass:: tatc.tradespace.ThresholdStaging
   :members: weights, expected_cost, search

.. autofunction:: tatc.tradespace.optimal_path

.. autoclass:: tatc.tradespace.StagedPath

.. autofunction:: tatc.tradespace.threshold_stages

.. autodata:: tatc.tradespace.missions.staging.Rule

Failures
========

.. automodule:: tatc.tradespace.missions.failures
   :no-members:

.. autoclass:: tatc.tradespace.FailureModel
   :members: life_of, launch_delay_of, production_delay_of, holds_launches,
      delays_production, loses_instruments, spare_aging_of, ages_spares, is_random

.. autoclass:: tatc.tradespace.missions.failures.Lifetime
   :members: survival, hazard, cumulative_hazard, sample, from_uniform, dimensions, stressed

.. autoclass:: tatc.tradespace.ExponentialLifetime

.. autoclass:: tatc.tradespace.WeibullLifetime

.. autoclass:: tatc.tradespace.BathtubLifetime

.. autoclass:: tatc.tradespace.PiecewiseLifetime

.. autoclass:: tatc.tradespace.RestorationPolicy
   :members: orbit_spares_of, ground_spares_of, resupply_of

Propellant
==========

.. automodule:: tatc.tradespace.missions.propellant
   :no-members:

.. autoclass:: tatc.tradespace.PropellantSupply
   :members: usable, until, factor, of_sizing, is_given

.. autoclass:: tatc.tradespace.DeltaVUse
   :members: total, until

Servicing
=========

.. automodule:: tatc.tradespace.missions.servicing
   :no-members:

.. autoclass:: tatc.tradespace.ServicingPolicy

.. autoclass:: tatc.tradespace.missions.servicing.Servicing

Orders That Adapt
=================

.. automodule:: tatc.tradespace.missions.ordering
   :no-members:

.. autoclass:: tatc.tradespace.OrderPolicy
   :members: decide

.. autoclass:: tatc.tradespace.OrderState
   :members: operating, position, supply

.. autoclass:: tatc.tradespace.PlaneOrder

.. autoclass:: tatc.tradespace.missions.ordering.PlaneStock

.. autoclass:: tatc.tradespace.ReorderRule
   :members: get_count

.. automodule:: tatc.tradespace.missions.spares.replenishment
   :no-members:

.. autoclass:: tatc.tradespace.ReplenishmentModel
   :members: optimize, optimize_reorder, evaluate, shortages

.. autoclass:: tatc.tradespace.OrderPlan
   :members: metrics, spares, ground_spares, policy

.. autoclass:: tatc.tradespace.OrderTable

.. autofunction:: tatc.tradespace.missions.spares.replenishment.solve_orders

.. automodule:: tatc.tradespace.missions.spares.stocking
   :no-members:

.. autoclass:: tatc.tradespace.StockTable

.. autofunction:: tatc.tradespace.missions.spares.stocking.solve_stocks

.. automodule:: tatc.tradespace.missions.spares.sharing
   :no-members:

.. autoclass:: tatc.tradespace.SharedStockModel
   :members: optimize, compute_bound

.. autoclass:: tatc.tradespace.SharedPlan
   :members: metrics, policy

.. autoclass:: tatc.tradespace.SharedTable

Delays
======

.. automodule:: tatc.tradespace.missions.delays
   :no-members:

.. autoclass:: tatc.tradespace.Delay
   :members: mean, from_uniform

.. autoclass:: tatc.tradespace.ExponentialDelay

.. autoclass:: tatc.tradespace.TriangularDelay

.. autoclass:: tatc.tradespace.RecordedDelay

Spares
======

.. automodule:: tatc.tradespace.missions.spares.evaluation
   :no-members:

.. autoclass:: tatc.tradespace.SupplyChain
   :members: plane_failures, failures

.. autoclass:: tatc.tradespace.SparesPolicy
   :members: launch_size, most_spares

.. autoclass:: tatc.tradespace.SparesCost
   :members: price_launch

.. autoclass:: tatc.tradespace.ParkingTransfers
   :members: drift, delta_v, flight, propellant, cycle

.. autofunction:: tatc.tradespace.get_parking_transfers

.. autofunction:: tatc.tradespace.evaluate_spares

.. autofunction:: tatc.tradespace.simulate_spares

.. autoclass:: tatc.tradespace.SparesMetrics
   :members: plane_stock, parking_stock, drifting_stock, plane_fill_rate,
      parking_fill_rate, total_fill_rate, lead_time, plane_shortage,
      availability, parking_outage, manufacturing, holding, launch,
      maneuvering, cost, metrics

.. autofunction:: tatc.tradespace.spares_space

Spares of Several Constellations
================================

.. automodule:: tatc.tradespace.missions.spares.joint
   :no-members:

.. autoclass:: tatc.tradespace.JointSupplyChain
   :members: get_chain

.. autoclass:: tatc.tradespace.JointSparesPolicy
   :members: get_policies, get_slots

.. autoclass:: tatc.tradespace.JointResupply
   :members: policy_of, level_of, slots_of

.. autofunction:: tatc.tradespace.evaluate_joint_spares

.. autofunction:: tatc.tradespace.simulate_joint_spares

.. autoclass:: tatc.tradespace.JointSparesMetrics
   :members: constellations, launches, launch_fill, cost, metrics

Missions
========

.. automodule:: tatc.tradespace.missions.mission
   :no-members:

.. autoclass:: tatc.tradespace.missions.mission.MissionHistory
   :members: phases, metrics, in_orbit, deployed, decided

.. autoclass:: tatc.tradespace.missions.mission.Phase
   :members: duration

.. autoclass:: tatc.tradespace.missions.mission.Failure

.. autoclass:: tatc.tradespace.missions.mission.Impairment

.. autoclass:: tatc.tradespace.missions.mission.Restoration

.. autoclass:: tatc.tradespace.missions.mission.Move

.. autoclass:: tatc.tradespace.missions.resupply.Resupply

.. autofunction:: tatc.tradespace.missions.mission.evaluate_phases

.. autofunction:: tatc.tradespace.missions.mission.summarize_phases

.. autoclass:: tatc.tradespace.missions.mission.PhaseCache
   :members: clear

.. autoclass:: tatc.tradespace.missions.mission.Capability
   :members: evaluate, names
   :special-members: __call__

.. autoclass:: tatc.tradespace.missions.mission.MissionWindows
   :members: count, bounds, index, shift

.. automodule:: tatc.tradespace.missions.histories
   :no-members:

.. autofunction:: tatc.tradespace.missions.histories.evaluate_histories

.. autofunction:: tatc.tradespace.missions.histories.summarize_histories

.. autofunction:: tatc.tradespace.summarize_scenarios

.. autofunction:: tatc.tradespace.missions.histories.allocate_histories

.. automodule:: tatc.tradespace.missions.expectations
   :no-members:

.. autofunction:: tatc.tradespace.missions.expectations.exact_expectations

.. autoexception:: tatc.tradespace.missions.expectations.ExactExpectationsError

.. autodata:: tatc.tradespace.missions.expectations.MAX_SETS
   :annotation:

Costs
=====

.. automodule:: tatc.tradespace.missions.cost
   :no-members:

.. autoclass:: tatc.tradespace.CostModel
   :members: estimate, satellite_cost_of, draw, score_names, discount, escalation

.. autoclass:: tatc.tradespace.SatelliteCost
   :members: production, blocks, total_development, total_first_unit

.. autoclass:: tatc.tradespace.Component
   :members: uncertain, factor

.. autoclass:: tatc.tradespace.Triangular
   :members: mean, std, ppf

.. autofunction:: tatc.tradespace.risk_space

.. autoclass:: tatc.tradespace.LaunchCost
   :members: price

.. autoclass:: tatc.tradespace.OperationsCost

.. autoclass:: tatc.tradespace.GroundCost
   :members: from_services

.. autofunction:: tatc.tradespace.lease_rate

.. autoclass:: tatc.tradespace.GroundServicePrices

.. autofunction:: tatc.tradespace.price_ground_services

.. autoclass:: tatc.tradespace.missions.cost.CostEstimate
   :members: total, present_value, annual, metrics

Ground Station Selection
------------------------

.. automodule:: tatc.tradespace.missions.stations
   :no-members:

.. autofunction:: tatc.tradespace.select_ground_stations

.. autoclass:: tatc.tradespace.StationSelection

Maneuvers for Events
--------------------

.. automodule:: tatc.tradespace.missions.responses.maneuvers
   :no-members:

.. autoclass:: tatc.tradespace.ManeuverPlanner
   :members: plan

.. autoclass:: tatc.tradespace.ManeuverPlan
   :members: delta_v

Responses to Events
-------------------

.. automodule:: tatc.tradespace.missions.responses.options
   :no-members:

.. autofunction:: tatc.tradespace.compare_responses

.. autoclass:: tatc.tradespace.ResponseOption

.. autoclass:: tatc.tradespace.ManeuverOnDemand

.. autoclass:: tatc.tradespace.LaunchOnDemand

.. autoclass:: tatc.tradespace.ResponseComparison
   :members: summarize, compute_annual_costs

Cost-Estimating Relationships
-----------------------------

.. automodule:: tatc.tradespace.relationships
   :no-members:

.. autoclass:: tatc.tradespace.CostRelationship
   :members: parameters, within, scaled, __call__

.. autofunction:: tatc.tradespace.escalate

Cash Flows
==========

.. automodule:: tatc.tradespace.missions.cashflows
   :no-members:

.. autoclass:: tatc.tradespace.Economics
   :members: estimate, scenarios, summary, scenario_count, discount, rate, years

.. autoclass:: tatc.tradespace.Revenue

.. autoclass:: tatc.tradespace.Payment

.. autoclass:: tatc.tradespace.Periods
   :members: start, end, duration, since_launch, operating, by_plane, plane, value, positions, satellites, metric

.. autoclass:: tatc.tradespace.CashFlows
   :members: npv, income_present, annual, metrics

.. autofunction:: tatc.tradespace.integrate
