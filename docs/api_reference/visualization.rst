=============
Visualization
=============

.. automodule:: tatc.visualization
   :no-members:

Plots draw the results of analyses with matplotlib and cartopy, which require
the optional `visualization` dependencies (``pip install
"tatc[visualization]"``). The :doc:`../examples/getting_started/VisualizeResults`
example shows each plot. Each map layer draws on map axes (from
``create_map``, or new ones) and returns them, so that layers combine::

    from tatc.visualization import create_map, plot_map, plot_stations, plot_track

    ax = create_map(projection="robinson", center=(-110, 0), land=True)
    plot_map(ground_track, by="satellite", ax=ax, alpha=0.4)
    plot_map(region, name="Region", facecolor="none", edgecolor="k", ax=ax)
    plot_track(orbit_track, ax=ax)
    plot_stations(ground_stations, name="Ground stations", ax=ax)

Layers given a ``name`` (or colored by group) add entries to one legend.

.. api-summary::

Maps
----

.. autofunction:: tatc.visualization.create_map

.. autofunction:: tatc.visualization.get_projection

.. autofunction:: tatc.visualization.plot_map

.. autofunction:: tatc.visualization.plot_track

.. autofunction:: tatc.visualization.plot_stations

.. autofunction:: tatc.visualization.plot_azimuths

Gridded Layers
--------------

.. autofunction:: tatc.visualization.plot_field

.. autofunction:: tatc.visualization.plot_density

Distributions
-------------

.. autofunction:: tatc.visualization.plot_statistic_map

.. autofunction:: tatc.visualization.plot_cdf

.. autofunction:: tatc.visualization.plot_local_times

Animations
----------

.. autofunction:: tatc.visualization.animate_results

.. autofunction:: tatc.visualization.animate_map

.. autofunction:: tatc.visualization.show_animation

.. autofunction:: tatc.visualization.save_animation

Colors
------

.. autodata:: tatc.visualization.COLORS

.. autodata:: tatc.visualization.INK

.. autodata:: tatc.visualization.GRAY

.. autodata:: tatc.visualization.LAND

.. autodata:: tatc.visualization.MISSING

.. autodata:: tatc.visualization.WATER
