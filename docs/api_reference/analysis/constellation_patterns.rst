Constellation Patterns
======================

.. automodule:: tatc.analysis.constellation_patterns
   :no-members:

.. api-summary::

Repeat Ground Tracks
--------------------
.. autofunction:: tatc.analysis.find_repeat_ground_tracks

Access Profiles and Coverage Timelines
--------------------------------------
.. autofunction:: tatc.analysis.compute_access_profiles

.. autofunction:: tatc.analysis.compute_coverage_timeline

Pattern Design
--------------
.. autofunction:: tatc.analysis.design_constellation_pattern

.. autoclass:: tatc.analysis.ConstellationPattern
   :members: patterns, optimal, lower_bound, number_satellites

(See :class:`tatc.schemas.CommonGroundTrackConstellation` for the
constellation of a pattern.)
