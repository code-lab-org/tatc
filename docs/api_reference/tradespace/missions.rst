===========================
Constellations and Missions
===========================

The parts of observation studies (see `ObservationStudy`): the layouts of
constellations, their deployment, the failures of their satellites, the
phases and histories of their missions, their costs, and their cash flows
(income and net present value) in the scenarios of uncertain processes
in time. Studies use them
through a `MissionPlan` and `Failures`; the rest are for analyses of their
own.

Constellations
==============

.. automodule:: tatc.tradespace.constellations
   :no-members:

.. autoclass:: tatc.tradespace.constellations.Layout
   :members: planes, orbits, names, describe, satellites, build

.. autoclass:: tatc.tradespace.constellations.Plane

.. autofunction:: tatc.tradespace.layout_of

.. autoclass:: tatc.tradespace.constellations.WalkerLayout

.. autoclass:: tatc.tradespace.constellations.SSOPlanesLayout

.. autoclass:: tatc.tradespace.constellations.PlanesLayout

.. autoclass:: tatc.tradespace.constellations.SOCLayout

.. autoclass:: tatc.tradespace.constellations.MOGLayout

.. autoclass:: tatc.tradespace.constellations.Layouts

.. autofunction:: tatc.tradespace.constellations.plane_sizes

.. autofunction:: tatc.tradespace.constellations.hours_to_time

.. autofunction:: tatc.tradespace.constellations.remove_failures

Deployment
==========

.. automodule:: tatc.tradespace.deployment
   :no-members:

.. autoclass:: tatc.tradespace.DeploymentSchedule
   :members: plan, launches_of

.. autoclass:: tatc.tradespace.Stage

.. autoclass:: tatc.tradespace.deployment.Deployment
   :members: simulate, simulate_many, planned, planned_scenarios, decisions, scenario_count, phases, begin, end, deployed, units, stages, policy, capability

.. automodule:: tatc.tradespace.events
   :no-members:

.. autoclass:: tatc.tradespace.events.PlannedPlane

.. autoclass:: tatc.tradespace.events.Launch

.. autofunction:: tatc.tradespace.events.count_launches

.. autoclass:: tatc.tradespace.events.Production

.. autoclass:: tatc.tradespace.mission.Decision
   :members: time, since_launch, stage, satellites_operating, history, stages_deployed, capability, scenario, value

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

.. automodule:: tatc.tradespace.staging
   :no-members:

.. autofunction:: tatc.tradespace.expected_discounts

.. autoclass:: tatc.tradespace.PassageDiscounts
   :members: later

.. autoclass:: tatc.tradespace.ThresholdStaging
   :members: weights, expected_cost, search

.. autofunction:: tatc.tradespace.optimal_path

.. autoclass:: tatc.tradespace.StagedPath

.. autofunction:: tatc.tradespace.threshold_stages

.. autodata:: tatc.tradespace.staging.Rule

Failures
========

.. automodule:: tatc.tradespace.failures
   :no-members:

.. autoclass:: tatc.tradespace.FailureModel
   :members: life_of

.. autoclass:: tatc.tradespace.failures.Lifetime
   :members: survival, hazard, cumulative_hazard, sample, from_uniform, dimensions, stressed

.. autoclass:: tatc.tradespace.ExponentialLifetime

.. autoclass:: tatc.tradespace.WeibullLifetime

.. autoclass:: tatc.tradespace.BathtubLifetime

.. autoclass:: tatc.tradespace.PiecewiseLifetime

.. autoclass:: tatc.tradespace.RestorationPolicy
   :members: orbit_spares_of, ground_spares_of

Missions
========

.. automodule:: tatc.tradespace.mission
   :no-members:

.. autoclass:: tatc.tradespace.mission.MissionHistory
   :members: phases, metrics, in_orbit, deployed, decided

.. autoclass:: tatc.tradespace.mission.Phase
   :members: duration

.. autoclass:: tatc.tradespace.mission.Failure

.. autoclass:: tatc.tradespace.mission.Restoration

.. autoclass:: tatc.tradespace.mission.Move

.. autofunction:: tatc.tradespace.mission.evaluate_phases

.. autofunction:: tatc.tradespace.mission.summarize_phases

.. autoclass:: tatc.tradespace.mission.PhaseCache
   :members: clear

.. autoclass:: tatc.tradespace.mission.Capability
   :members: evaluate, names
   :special-members: __call__

.. automodule:: tatc.tradespace.histories
   :no-members:

.. autofunction:: tatc.tradespace.histories.evaluate_histories

.. autofunction:: tatc.tradespace.histories.summarize_histories

.. autofunction:: tatc.tradespace.summarize_scenarios

.. autofunction:: tatc.tradespace.histories.allocate_histories

.. automodule:: tatc.tradespace.expectations
   :no-members:

.. autofunction:: tatc.tradespace.expectations.exact_expectations

.. autoexception:: tatc.tradespace.expectations.ExactExpectationsError

.. autodata:: tatc.tradespace.expectations.MAX_SETS
   :annotation:

Costs
=====

.. automodule:: tatc.tradespace.cost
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

.. autoclass:: tatc.tradespace.OperationsCost

.. autoclass:: tatc.tradespace.GroundCost
   :members: from_services

.. autofunction:: tatc.tradespace.lease_rate

.. autoclass:: tatc.tradespace.GroundServicePrices

.. autofunction:: tatc.tradespace.price_ground_services

.. autoclass:: tatc.tradespace.cost.CostEstimate
   :members: total, present_value, annual, metrics

Ground Station Selection
------------------------

.. automodule:: tatc.tradespace.stations
   :no-members:

.. autofunction:: tatc.tradespace.select_ground_stations

.. autoclass:: tatc.tradespace.StationSelection

Cost-Estimating Relationships
-----------------------------

.. automodule:: tatc.tradespace.relationships
   :no-members:

.. autoclass:: tatc.tradespace.CostRelationship
   :members: parameters, within, scaled, __call__

.. autofunction:: tatc.tradespace.escalate

Cash Flows
==========

.. automodule:: tatc.tradespace.cashflows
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
