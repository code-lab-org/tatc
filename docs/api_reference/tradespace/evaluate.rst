=======
Studies
=======

.. api-summary::

Trade Studies
=============

.. autoclass:: tatc.tradespace.Study
   :members: run, realize, replace, prune, workers, definition, fingerprint

Observation Studies
===================

.. automodule:: tatc.tradespace.missions.observations
   :no-members:

.. autoclass:: tatc.tradespace.ObservationStudy
   :members: architecture_of, satellites_of, targets_of, observations_of, evaluation_of, mission_of, prune

.. autoclass:: tatc.tradespace.Observations
   :members: start_of, end_of, evaluate, prune, __call__

.. autoclass:: tatc.tradespace.Targets

.. autoclass:: tatc.tradespace.ResponseMetrics
   :members: __call__

The parts of observation studies read the values of designs by references
(see :doc:`define` for :py:data:`tatc.tradespace.references.Reference` and
:py:func:`tatc.tradespace.value_of`).

Missions of Designs
===================

.. automodule:: tatc.tradespace.missions.plans
   :no-members:

.. autoclass:: tatc.tradespace.MissionPlan
   :members: plan_mission

.. autodata:: tatc.tradespace.missions.plans.SIZING_COLUMNS

.. autoclass:: tatc.tradespace.Failures

.. autoclass:: tatc.tradespace.missions.mission.Mission
   :members: phases, estimate, histories, capability, requirements, sizing

Stores of Results
=================

.. autoclass:: tatc.tradespace.ResultStore
   :members: merge, studies, results, clear

Caches of Satellites
====================

.. automodule:: tatc.tradespace.missions.cache
   :no-members:

.. autoclass:: tatc.tradespace.SatelliteCache
   :members: __call__, prune, clear_memory, folder, fingerprint, hits, misses

.. autofunction:: tatc.tradespace.missions.cache.get_satellite_key

Fingerprints
============

.. automodule:: tatc.tradespace.fingerprint
   :no-members:

.. autofunction:: tatc.tradespace.fingerprint.get_fingerprint

.. autofunction:: tatc.tradespace.fingerprint.get_definition

.. autofunction:: tatc.tradespace.fingerprint.compare_definitions

.. autofunction:: tatc.tradespace.fingerprint.describe

.. autoclass:: tatc.tradespace.fingerprint.Definition
   :members: fingerprint, warn_unseen
