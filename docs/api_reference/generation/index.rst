====================
Generation Functions
====================

Generation functions create distributions of points or cells for spatial analysis.

Points
======

Fibonacci Lattice
-----------------

.. autofunction:: tatc.generation.generate_points_fibonacci_lattice

Equally Spaced
--------------

.. autofunction:: tatc.generation.generate_points_uniform_spacing

Equal Angular Distance
----------------------

.. autofunction:: tatc.generation.generate_points_uniform_angular_distance

Random
------

.. autofunction:: tatc.generation.generate_points_random

Weights for random points can be read from a GeoTIFF raster with
:func:`tatc.preprocess.read_raster_weights` (requires the optional
`preprocess` dependencies, ``pip install tatc[preprocess]``).

Rotated Lattice
---------------


Cells
=====

Equal Area
----------

.. autofunction:: tatc.generation.generate_cells_equal_area

.. autofunction:: tatc.generation.index_cells_equal_area

Equally Spaced
--------------

.. autofunction:: tatc.generation.generate_cells_uniform_spacing

Equal Angular Spacing
---------------------

.. autofunction:: tatc.generation.generate_cells_uniform_angular_spacing
