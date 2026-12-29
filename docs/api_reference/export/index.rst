================
Export Functions
================

Export functions write the observations of an observing system simulation
experiment (OSSE) to the files of other tools, such as data assimilation
systems. They require the optional `osse` dependencies
(``pip install "tatc[osse]"``).

CF-netCDF Point Files
---------------------

.. autofunction:: tatc.export.to_cf_netcdf

IODA Files of JEDI
------------------

.. autofunction:: tatc.export.to_ioda

For example, the brightness temperatures of three channels of ATMS, each simulated in
its own column, make one variable by location and channel. A forward model of
JEDI also needs each view's angle from nadir (for a sensor that scans across track, its
``scan_angle``) and its position in the scan (here in a column that the user adds, as is
the identifier of the satellite):

.. code-block:: python

   to_ioda(
       observations,
       "atms_n20.nc4",
       variables={f"tb{n}_observed": "brightnessTemperature" for n in (18, 19, 20)},
       channels={f"tb{n}_observed": n for n in (18, 19, 20)},
       units={f"tb{n}_observed": "K" for n in (18, 19, 20)} | {"scan_angle": "degree"},
       metadata={
           "satellite_id": "satelliteIdentifier",
           "scan_angle": "sensorViewAngle",
           "scan_position": "sensorScanPosition",
       },
   )

The observations of stations are identified by text:

.. code-block:: python

   to_ioda(
       observations,
       "stations.nc4",
       variables={"temperature_observed": "airTemperature"},
       units={"temperature_observed": "K"},
       metadata={"station": "stationIdentification"},
   )
