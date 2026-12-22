Mission Models
==============

.. api-summary::

Architecture
------------

.. autopydantic_model:: tatc.schemas.Architecture
  :members:

Active Window
-------------

.. autopydantic_model:: tatc.schemas.ActiveWindow
  :members:

Relay
-----

.. autopydantic_model:: tatc.schemas.Relay

Crosslinks
----------

.. autopydantic_model:: tatc.schemas.Crosslinks
  :members: without_satellites

Communications
--------------

.. autopydantic_model:: tatc.schemas.SpacecraftCommunications

.. autopydantic_model:: tatc.schemas.StationCommunications

.. autopydantic_model:: tatc.schemas.RelayCommunications

.. autopydantic_model:: tatc.schemas.Transmitter
  :members:

.. autopydantic_model:: tatc.schemas.Receiver
  :members:

.. autopydantic_model:: tatc.schemas.MultibeamPayload
  :members: carriers_per_beam

.. autopydantic_model:: tatc.schemas.LinkMode

.. autofunction:: tatc.schemas.get_link_modes

.. autopydantic_model:: tatc.schemas.ShannonModem

.. autopydantic_model:: tatc.schemas.DataGeneration

.. autopydantic_model:: tatc.schemas.DataFlow
