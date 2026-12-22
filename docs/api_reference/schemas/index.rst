==============
Object Schemas
==============

Object schemas describe the low-level data structures in models.
TAT-C uses pydantic to specify schemas in a format compatible with JavaScript Object Notation (JSON) serialization.
:doc:`/guide/concepts` explains how to choose an orbit and an instrument.

.. toctree::
  :maxdepth: 1

  surface
  air
  orbit
  space
  mission

.. api-summary:: orbit space surface air mission

Observing Platforms
-------------------

.. autodata:: tatc.schemas.AllPlatforms
  :annotation:
