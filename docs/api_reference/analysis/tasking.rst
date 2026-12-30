Agile Tasking
=============

.. automodule:: tatc.analysis.tasking
   :no-members:

.. api-summary::

Imaging Opportunities
---------------------
.. autofunction:: tatc.analysis.collect_imaging_opportunities

.. autodata:: tatc.analysis.tasking.OPPORTUNITY_COLUMNS

Schedules
---------
.. autofunction:: tatc.analysis.schedule_tasks

.. autodata:: tatc.analysis.tasking.ORDERS

.. autodata:: tatc.analysis.tasking.PREFERENCES

.. autoclass:: tatc.analysis.TaskingPlan
   :members: observations, unscheduled, attitudes, satellites

Replanning
----------
.. autofunction:: tatc.analysis.select_committed_images

Metrics
-------
.. autofunction:: tatc.analysis.compute_tasking_metrics

.. autodata:: tatc.analysis.tasking.TASKING_METRICS

(See :class:`tatc.schemas.Agility` for the agility of satellites, and
:class:`tatc.schemas.PointingLimits` for the limits to their pointing.)
