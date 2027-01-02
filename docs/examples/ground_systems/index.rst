=============================
Ground Systems and Navigation
=============================

These notebooks analyze observing systems on the surface, navigation
constellations, and the ground systems that receive satellites' data:

#. :doc:`CollectRadarTrack`: the coverage of ground-based radars (NEXRAD,
   around Phoenix, Arizona), with masks of terrain blockage, and a comparison
   of radar bands.
#. :doc:`CollectSurfaceTrack`: the coverage of instruments on towers and
   tethered balloons.
#. :doc:`ComputeDOP`: the dilution of precision of a GPS-like constellation
   over a day, compared with STK.
#. :doc:`ComputeDataFlow`: the latency of a constellation's observations
   through the flow of its data, with link budgets, shared antennas of KSAT's
   stations, and a TDRS relay.
#. :doc:`MapNEONTowers`: the towers of NEON's terrestrial sites from the system
   catalog, their heights, and the footprints of their in-situ instruments.
#. :doc:`MapPhenoCamCameras`: the cameras of the PhenoCam Network from the
   system catalog, their orientations, and the footprints of their oblique
   views.
#. :doc:`MapSNOTELAndSCAN`: the SNOTEL and SCAN stations of the USDA Natural
   Resources Conservation Service from the system catalog, their elevations,
   and the footprints of their in-situ instruments.
#. :doc:`MapNDBCBuoys`: NOAA's NDBC weather buoys from the system catalog, the
   footprints of their in-situ instruments, and the passes of VIIRS over them.
#. :doc:`MapCOOPSWaterLevels`: NOAA's CO-OPS water level stations from the
   system catalog, their mean sea levels about the geoid, and the footprints of
   their in-situ instruments.
#. :doc:`MapTAOMoorings`: the moorings of the TAO array from the system
   catalog, their offsets from the nominal sites they are named by, and the
   share of the equatorial Pacific their in-situ instruments represent.
#. :doc:`MapRadiosondes`: the world's radiosonde stations from the system
   catalog, the local times of launches at 00 and 12 UTC, and the distances to
   the nearest station.
#. :doc:`MapStreamgageCameras`: the USGS streamgages and HIVIS cameras from
   the system catalog, the distances of the cameras from the streamgages, and
   the footprints of both around Milwaukee, Wisconsin.

The masks of terrain blockage that the radar and platform examples read are
beside them.

.. toctree::
  :hidden:

  CollectRadarTrack.ipynb
  CollectSurfaceTrack.ipynb
  ComputeDOP.ipynb
  ComputeDataFlow.ipynb
  MapNEONTowers.ipynb
  MapPhenoCamCameras.ipynb
  MapSNOTELAndSCAN.ipynb
  MapNDBCBuoys.ipynb
  MapCOOPSWaterLevels.ipynb
  MapTAOMoorings.ipynb
  MapRadiosondes.ipynb
  MapStreamgageCameras.ipynb
