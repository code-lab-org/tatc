===================
TAT-C Documentation
===================

The Tradespace Analysis Toolkit for Constellations (TAT-C) is a Python library to
analyze and design Earth-observing missions, for studies before Phase A. Describe
satellites, aircraft, radars, and ground stations; compute what they observe and
how soon the data arrive; and search for better designs.

.. code-block:: console

   pip install tatc

:doc:`Installation <installation>` gives the steps for each platform and for a class,
and the optional dependencies, such as those for maps and notebooks.

.. _quickstart:

Quickstart
----------

.. include:: ../README.md
   :parser: myst_parser.sphinx_
   :start-after: <!-- quickstart -->
   :end-before: <!-- end quickstart -->

Where to Go Next
----------------

* **Learn the basics:** :doc:`examples/getting_started/index`, a series of
  notebooks with one satellite.
* **Answer a question:** :doc:`guide/find_a_function` lists the functions to use.
* **Understand inputs and results:** :doc:`guide/concepts` covers units, times,
  columns, orbits, instruments, and pointing.
* **Look up a function:** :doc:`api_reference/index`.
* **Judge the accuracy:** :doc:`validation/summary` compares results with the data
  of real missions, and lists what is not modeled.

What TAT-C Does
---------------

* **Observing systems:** :doc:`satellites, instruments, and constellations
  <api_reference/schemas/space>`, :doc:`aircraft <examples/airborne/index>`, and
  :doc:`radars and surface platforms <examples/ground_systems/index>`.
* **Real missions:** a :doc:`catalog of instruments <validation/catalog>` and
  :doc:`of systems <validation/systems>`, tested against their data.
* **Coverage and sampling:** :doc:`revisit, swaths, coincidence, and sampling
  error <examples/coverage/index>`, and :doc:`limb, occultation, and
  satellite-to-satellite views <examples/limb_and_space/index>`.
* **Data delivery:** :doc:`latency <examples/getting_started/ComputeLatency>`,
  :doc:`data flow <examples/ground_systems/ComputeDataFlow>`, and :doc:`response
  to events <examples/response/index>`.
* **Simulated observations:** :doc:`observing system simulation experiments
  <examples/osse/index>`.
* **Design:** :doc:`spacecraft sizing <examples/sizing/index>` and :doc:`trade
  studies <examples/tradespace/index>` of cost, risk, and performance.
* **Visualization:** :doc:`maps and animations
  <examples/getting_started/VisualizeResults>`.

.. toctree::
  :hidden:

  installation
  guide/index
  examples/index
  api_reference/index
  validation/index
  Change Log <changelog>
  development
  about
