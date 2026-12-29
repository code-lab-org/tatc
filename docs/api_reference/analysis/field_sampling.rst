Simulated Observations
======================

.. automodule:: tatc.analysis.field_sampling
   :no-members:

Functions that simulate the observations of an observing system simulation
experiment (OSSE) at the level of sampling: the quality of observations, a
field of a nature run sampled at each observation (at its point, over its
footprint, inside its region, at a level, or by weights of levels), the
variables of a dataset at every level, profiles at heights, and observation errors of a size that the user gives. Forward
models (such as radiative transfer) and retrievals are outside their scope.
See :func:`tatc.preprocess.find_features` for the features of a nature run,
and :mod:`tatc.export` for files of data assimilation systems.

.. api-summary::

Observation Quality
-------------------
.. autofunction:: tatc.analysis.compute_observation_quality

Sample Fields
-------------
.. autofunction:: tatc.analysis.sample_field

.. autofunction:: tatc.analysis.sample_dataset

.. autofunction:: tatc.analysis.sample_profiles

Sample Climatologies
--------------------
Climatologies (such as of cloud fraction by month and local solar time, see
:func:`tatc.preprocess.build_climatology`) are sampled at the time of year and
place of each observation, as the chance that its sky is cloudy.

.. autofunction:: tatc.analysis.sample_climatology

Observation Errors
------------------
.. autofunction:: tatc.analysis.simulate_observation_errors

Clear Skies
-----------
Whether observations succeed (such as clear of clouds) from their chances,
with the persistence of the weather estimated from a series of a field.

.. autofunction:: tatc.analysis.simulate_clear_sky

.. autofunction:: tatc.analysis.estimate_correlation_time
