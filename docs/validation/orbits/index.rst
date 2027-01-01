======================
Orbits and Propagation
======================

These notebooks test the propagation of two-line element sets, maintained and drifting orbits, the orbit and constellation generators, including streets of coverage, transfers between orbits, phasing by differential drag, flyovers by maneuvers and launches on demand, and the decay of orbits by drag, against recorded orbits, the element sets of operational satellites, and the tracked decay of satellites to their reentries. The element sets they read are in the ``elements`` folder beside them. Their headline results are collected in the :doc:`../summary`.

.. toctree::
  :maxdepth: 1

  ValidateOrbitGeneration.ipynb
  ValidateMaintainedOrbitLandsat9.ipynb
  ValidateOrbitISS.ipynb
  ValidateLifetimeDecay.ipynb
  ValidateConstellationIridium.ipynb
  ValidateDeploymentCOSMIC.ipynb
  ValidatePhasingFlock.ipynb
  ValidateFlyoversLaunches.ipynb
