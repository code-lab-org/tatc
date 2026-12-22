Catalog
=======

.. automodule:: tatc.catalog

The instrument entries and their results are listed in
:doc:`/validation/catalog`, and the systems in :doc:`/validation/systems`.

.. api-summary::

Entries
-------

.. autofunction:: tatc.catalog.get_entry

.. autofunction:: tatc.catalog.get_entry_ids

.. autofunction:: tatc.catalog.list_entries

.. autofunction:: tatc.catalog.build_payload

.. autopydantic_model:: tatc.catalog.InstrumentEntry

.. autoclass:: tatc.catalog.InstrumentPayload
   :members:

Systems
-------

.. autofunction:: tatc.catalog.get_system

.. autofunction:: tatc.catalog.get_system_ids

.. autofunction:: tatc.catalog.list_systems

.. autofunction:: tatc.catalog.get_spacecraft

.. autofunction:: tatc.catalog.get_spacecraft_system

.. autofunction:: tatc.catalog.get_transmitters

.. autopydantic_model:: tatc.catalog.SystemEntry

.. autopydantic_model:: tatc.catalog.SatelliteSystem

.. autopydantic_model:: tatc.catalog.RadarNetwork

.. autopydantic_model:: tatc.catalog.SurfaceNetwork

.. autopydantic_model:: tatc.catalog.GroundNetwork

.. autofunction:: tatc.catalog.system_schemas.parse_system

.. autofunction:: tatc.catalog.system_orbits.describe_orbit

.. autopydantic_model:: tatc.catalog.Spacecraft

.. autoclass:: tatc.catalog.SystemClass
   :members:

.. autoclass:: tatc.catalog.SystemGrade
   :members:

Validation Status
-----------------

See :doc:`/validation/standard`.

.. autoclass:: tatc.catalog.EntryValidation
   :members:

.. autoclass:: tatc.catalog.ConfigurationValidation
   :members:

.. autoclass:: tatc.catalog.GateResult
   :members:

.. autoclass:: tatc.catalog.Tier
   :members:

.. autoclass:: tatc.catalog.Grade
   :members:

.. autoclass:: tatc.catalog.InstrumentClass
   :members:

Schemas
-------

The schemas of the files of entries, which ``tatc.catalog.schemas`` gathers.

.. autopydantic_model:: tatc.catalog.entries.Configuration

.. autopydantic_model:: tatc.catalog.specifications.InstrumentSpecification

.. autopydantic_model:: tatc.catalog.specifications.Provenance

.. autopydantic_model:: tatc.catalog.tilt_schedules.TiltSchedule

.. autopydantic_model:: tatc.catalog.soundings.LimbScan

.. autopydantic_model:: tatc.catalog.soundings.ScanStart

.. autopydantic_model:: tatc.catalog.soundings.Occultation

.. autopydantic_model:: tatc.catalog.soundings.Reflection

The schemas of the files of systems, which ``tatc.catalog.system_schemas`` gathers.

.. autopydantic_model:: tatc.catalog.system_configurations.OrbitConfiguration

.. autopydantic_model:: tatc.catalog.system_configurations.RadarConfiguration

.. autopydantic_model:: tatc.catalog.system_configurations.SurfaceConfiguration

.. autopydantic_model:: tatc.catalog.system_orbits.SunSynchronousPlane

.. autopydantic_model:: tatc.catalog.system_orbits.InclinedPlane

.. autopydantic_model:: tatc.catalog.system_orbits.GeostationarySlot

.. autopydantic_model:: tatc.catalog.networks.StationTable

Records
-------

The schemas of the validation records of entries.

.. autopydantic_model:: tatc.catalog.records.ConfigurationRecord

.. autopydantic_model:: tatc.catalog.records.Transfer

.. autofunction:: tatc.catalog.records.get_period_days
.. autofunction:: tatc.catalog.records.format_period

Standard
--------

.. automodule:: tatc.catalog.standard
   :members: STANDARD_VERSION, COMPATIBLE_VERSIONS, MIN_HOLDOUT_GAP_DAYS, Gate, get_gates, get_required_grades, is_compatible, serves, evaluate_entry

Metrics
-------

.. automodule:: tatc.catalog.metrics
   :members:

System Standard
---------------

.. automodule:: tatc.catalog.system_standard
   :members: SYSTEM_STANDARD_VERSION, COMPATIBLE_SYSTEM_VERSIONS, get_system_gates, get_required_system_grades, serves_system, evaluate_system
