========
Examples
========

The following provide examples of TAT-C use in a Jupyter notebook environment, grouped by topic. Start with the getting started examples, which introduce the analysis functions with one satellite.

.. toctree::
  :maxdepth: 2

  getting_started/index
  coverage/index
  limb_and_space/index
  ground_systems/index
  airborne/index
  osse/index
  response/index
  sizing/index
  tradespace/index

The examples require additional packages, which pip installs with TAT-C::

  pip install "tatc[examples]"

The observing system simulation experiments also require::

  pip install "tatc[osse]"

and the trade space tutorial requires::

  pip install "tatc[examples,tradespace]"

To run the notebooks on your computer, see :doc:`/installation`: it gives the steps
for each platform, and where to download the notebooks.
