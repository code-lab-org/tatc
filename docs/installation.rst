============
Installation
============

TAT-C runs on Windows, macOS, and Linux, with Python 3.10 to 3.15.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Computer
     - Python
   * - Windows, or Linux
     - 3.10 to 3.15
   * - Mac with Apple silicon
     - 3.10 to 3.15 (3.13 and later need macOS 14 or later)
   * - Mac with an Intel processor
     - 3.10 to 3.13, with the option ``--prefer-binary`` of pip (see
       :ref:`installation-problems`)

If you are installing Python for TAT-C, or choosing one version for a class,
Python 3.13 works on all of these.

Install with pip
================

The commands below make a folder for your work with an environment of its own,
so that TAT-C does not change the packages of your other projects. Run them in a
terminal: PowerShell on Windows, and Terminal on macOS.

On Windows:

.. code-block:: powershell

   mkdir tatc-work
   cd tatc-work
   py -m venv .venv
   .venv\Scripts\python -m pip install --prefer-binary "tatc[examples]" jupyterlab

On macOS or Linux:

.. code-block:: bash

   mkdir tatc-work
   cd tatc-work
   python3 -m venv .venv
   .venv/bin/python -m pip install --prefer-binary "tatc[examples]" jupyterlab

This installs what most of the :doc:`example notebooks <examples/index>` need, and
JupyterLab to run them. It takes about 1 GB of storage and a few minutes. Keep
the quotes: the default shell of macOS does not accept the brackets without them.

For a program of your own that draws no maps, TAT-C alone is enough:

.. code-block:: console

   pip install tatc

Check the installation
----------------------

This prints the version of TAT-C (on macOS and Linux, write ``.venv/bin/python``):

.. code-block:: powershell

   .venv\Scripts\python -c "import tatc; print(tatc.__version__)"

Then, start JupyterLab, and run the :ref:`quickstart` in a new notebook:

.. code-block:: powershell

   .venv\Scripts\python -m jupyter lab

Get the example notebooks
-------------------------

The notebooks are in the source code of TAT-C, not in the installed package. On
the page of the `releases <https://github.com/code-lab-org/tatc/releases>`_, download
the source code (zip) of the version that you installed, and open its folder
``docs/examples`` in JupyterLab. Start with ``getting_started``.

This site describes the latest source code, which may be ahead of the latest
release: notebooks of another version may use functions that yours does not have.

.. _optional-dependencies:

Optional Dependencies
=====================

Names in brackets add the packages that some functions need. Several may be given,
such as ``pip install "tatc[visualization,tradespace]"``.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - Name
     - For
   * - ``examples``
     - The example notebooks, except those of ``osse`` and ``tradespace`` (includes
       ``visualization``, ``preprocess``, and ``airborne``). It has the kernel that runs
       notebooks, but not JupyterLab.
   * - ``visualization``
     - Maps and plots of results with ``tatc.visualization`` (matplotlib and cartopy)
   * - ``preprocess``
     - Reading rasters, such as for terrain masks (rasterio)
   * - ``airborne``
     - Planning flights and modeling sensors with `HyPlan
       <https://github.com/ryanpavlick/hyplan>`_, whose outputs the airborne
       preprocessing functions read (these functions do not require HyPlan)
   * - ``osse``
     - Observing system simulation experiments (OSSEs): their notebooks,
       ``tatc.export`` to files, the features of nature runs, and sampling fields on
       curvilinear and unstructured grids (includes ``examples``). On Python 3.15, one
       of its packages (h5py) has no prebuilt version yet: use Python 3.14 or earlier.
   * - ``tradespace``
     - Parallel trade studies and searches with optimizers (joblib, Optuna, and pymoo),
       and their notebooks
   * - ``validation``
     - The validation notebooks and the scripts that validate the catalog (includes
       ``examples``)

Install with conda
==================

TAT-C is also on the conda-forge channel:

.. code-block:: console

   conda create -n tatc -c conda-forge python=3.13 tatc
   conda activate tatc

Conda does not have the optional dependencies by name. For maps and the getting
started notebooks, add their packages:

.. code-block:: console

   conda install -c conda-forge matplotlib cartopy joblib jupyterlab

For a Class
===========

* **Choose one version** of TAT-C for the term, and give students the command with it
  (``"tatc[examples]==X.Y.Z"``, with its number) and the notebooks of the same
  version. Results may change between versions.
* **Choose Python 3.13** if students have both Windows computers and Macs, of any age.
  Where a computer has several versions, make the environment with it: ``py -3.13 -m
  venv .venv`` on Windows, or ``python3.13 -m venv .venv`` on macOS and Linux.
* **Install before the first session**, as each computer downloads a few hundred
  megabytes.
* **Download the maps, too.** The first map of each scale downloads its coastlines.
  Where the network is slow or absent, download those of all scales beforehand (about
  100 MB), in the environment of TAT-C:

  .. code-block:: powershell

     .venv\Scripts\cartopy_feature_download physical cultural --no-warn

  (``.venv/bin/cartopy_feature_download`` on macOS and Linux).
* **For hosted notebooks**, install TAT-C in the first cell of each notebook, and
  restart the kernel if asked to:

  .. code-block:: ipython

     %pip install "tatc[examples]"

.. _installation-problems:

If Something Goes Wrong
=======================

"No matching distribution found for tatc"
  The version of Python is not one of those above (``python --version`` prints it).

"Failed building wheel for llvmlite", or for another package
  pip is compiling a package, as its latest version has no prebuilt one for your
  computer. Add ``--prefer-binary``, which takes the latest version that has. On a Mac
  with an Intel processor, use Python 3.13 or earlier, too, as numba and llvmlite
  have no prebuilt versions for it with later ones.

"zsh: no matches found: tatc[examples]"
  Put the name and its brackets in quotes: ``"tatc[examples]"``.

"No module named 'tatc'" in a notebook
  The notebook runs in another environment. Start JupyterLab from the environment in
  which TAT-C is installed, as above, or choose that environment as the notebook's
  kernel.

"No module named 'cartopy'", or another package
  Install the :ref:`optional dependencies <optional-dependencies>` that the notebook or
  function needs.

``URLError`` when a map is shown or saved
  The map could not download its coastlines: connect to the internet for the first map,
  or download them beforehand (see `For a Class`_).

Install from Source
===================

To change TAT-C itself, install an editable copy of its source code:

.. code-block:: console

   git clone https://github.com/code-lab-org/tatc.git
   cd tatc
   pip install -e ".[dev]"

The optional dependencies above are available, too, as are ``dev`` (unit testing,
coverage, and linting) and ``docs`` (generating documentation), such as ``pip install -e
".[dev,examples]"``. The :doc:`development` page describes the unit tests, the
documentation, and the code style.
