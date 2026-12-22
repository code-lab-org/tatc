Broadband Throughput
====================

The throughput of broadband constellations: the satellites that points see,
the demand of each satellite from the population it serves, the rates of its
links to ground stations (with attenuations at an availability or sampled
as weather), the choice of stations, the inter-satellite links of a Walker
constellation, and the total throughput of the network at each time.

.. automodule:: tatc.analysis.communications.broadband
   :no-members:

.. api-summary::

Positions and Coverage
----------------------
.. autofunction:: tatc.analysis.compute_earth_fixed_positions

.. autofunction:: tatc.analysis.count_satellites_in_view

.. autofunction:: tatc.analysis.compute_station_geometry

Demand
------
.. autofunction:: tatc.analysis.compute_satellite_demand

Ground Stations
---------------
.. autofunction:: tatc.analysis.select_covering_sites

.. autoclass:: tatc.analysis.CoverageSelection

.. autofunction:: tatc.analysis.compute_station_link_rates

Weather
-------
.. autoclass:: tatc.analysis.AttenuationTable
   :members: from_function, subset, at_percentage, at_samples

.. autofunction:: tatc.analysis.sample_exceedances

.. autofunction:: tatc.analysis.correlate_rain

Network Throughput
------------------
.. autofunction:: tatc.analysis.get_grid_links

.. autofunction:: tatc.analysis.compute_network_throughput
