Space System Models
===================

.. api-summary::

Instrument
----------

.. autopydantic_model:: tatc.schemas.Instrument
  :members:

Pointed Instrument
------------------

.. autopydantic_model:: tatc.schemas.PointedInstrument
  :members:

Conical Instrument
------------------

.. autopydantic_model:: tatc.schemas.ConicalInstrument
  :members:

Limb Sounder
------------

.. autopydantic_model:: tatc.schemas.LimbSounder
  :members:

.. autopydantic_model:: tatc.schemas.ScanStart
  :members:

.. autoclass:: tatc.schemas.ScanDirection
  :members:

Radio Occultation Receiver
--------------------------

.. autopydantic_model:: tatc.schemas.OccultationReceiver
  :members:

.. autopydantic_model:: tatc.schemas.RecordingYield
  :members:

GNSS Reflectometry Receiver
---------------------------

.. autopydantic_model:: tatc.schemas.ReflectometryReceiver
  :members:

.. autopydantic_model:: tatc.schemas.ReceiverAntenna
  :members:

.. autopydantic_model:: tatc.schemas.GainPattern
  :members:

Performance and Resources
-------------------------

.. autopydantic_model:: tatc.schemas.InstrumentPerformance
  :members:

.. autopydantic_model:: tatc.schemas.InstrumentResources
  :members:

.. autopydantic_model:: tatc.schemas.SpacecraftResources
  :members:

.. autopydantic_model:: tatc.schemas.PowerLoads
  :members:

.. autopydantic_model:: tatc.schemas.PowerSupply
  :members:

Attitude
--------

.. autopydantic_model:: tatc.schemas.Attitude
  :members:

Target Attitude
---------------

.. autopydantic_model:: tatc.schemas.TargetAttitude
  :members:

Glint Attitude
--------------

.. autopydantic_model:: tatc.schemas.GlintAttitude
  :members:

Attitude Schedule
-----------------

.. autopydantic_model:: tatc.schemas.AttitudeSchedule
  :members:

.. autopydantic_model:: tatc.schemas.AttitudeSegment
  :members:

Agility
-------

.. autopydantic_model:: tatc.schemas.Agility
  :members:

Pointing Limits
---------------

.. autopydantic_model:: tatc.schemas.PointingLimits
  :members:

Satellite
---------

.. autopydantic_model:: tatc.schemas.Satellite
  :members:
  :inherited-members: BaseModel

Common Ground Track Constellation
---------------------------------

.. autopydantic_model:: tatc.schemas.CommonGroundTrackConstellation
  :members:
  :inherited-members: BaseModel

.. autofunction:: tatc.schemas.space.train.get_trailing_offsets

Train Constellation
-------------------

.. autopydantic_model:: tatc.schemas.TrainConstellation
  :members:
  :inherited-members: BaseModel

Walker Configuration
--------------------

.. autoclass:: tatc.schemas.WalkerConfiguration
  :members:
  :undoc-members:

Walker Distribution
-------------------

.. autoclass:: tatc.schemas.WalkerDistribution
  :members:
  :undoc-members:

Walker Constellation
--------------------

.. autopydantic_model:: tatc.schemas.WalkerConstellation
  :members:
  :inherited-members: BaseModel

MOG Constellation
-----------------

.. autopydantic_model:: tatc.schemas.MOGConstellation
  :members:
  :inherited-members: BaseModel

SOC Constellation
-----------------

.. autopydantic_model:: tatc.schemas.SOCConstellation
  :members:
  :inherited-members: BaseModel