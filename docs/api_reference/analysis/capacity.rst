Capacity
========

The capacity of communications satellites: the throughput of a multibeam
user payload at the edge of its coverage, from the cells of its footprint,
the frequency reuse and carriers of its beams, and a link budget to a user
terminal, and the subscribers it serves, for constellations sized by
capacity rather than coverage.

.. automodule:: tatc.analysis.communications.capacity
   :no-members:

.. api-summary::

Compute Satellite Capacity
--------------------------
.. autofunction:: tatc.analysis.compute_satellite_capacity

.. autoclass:: tatc.analysis.SatelliteCapacity
  :members: carriers, throughput, subscribers

.. autofunction:: tatc.analysis.compute_beam_gain

.. autofunction:: tatc.analysis.compute_coverage_solid_angle
