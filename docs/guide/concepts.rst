========================
Concepts and Conventions
========================

What the inputs and results of the analyses have in common.

.. contents::
   :local:

Steps of an Analysis
====================

Most analyses take the same steps: describe the platforms, **collect** results
over a period, **aggregate** those of several satellites, and **reduce** them to
statistics.

.. code-block:: python

   from datetime import datetime, time, timedelta, timezone

   from tatc.analysis import (
       aggregate_observations,
       collect_observations,
       reduce_observations,
   )
   from tatc.generation import generate_points_fibonacci_lattice
   from tatc.schemas import Instrument, Satellite, SunSynchronousOrbit

   # describe the satellite: an orbit that carries instruments
   start = datetime(2026, 7, 1, tzinfo=timezone.utc)
   satellite = Satellite(
       name="Imager",
       orbit=SunSynchronousOrbit(
           mean_altitude=705e3, equator_crossing_time=time(10, 30), epoch=start
       ),
       instruments=[Instrument(name="Camera", field_of_regard=60)],
   )
   # choose the targets: points about 2,000 km apart
   points = generate_points_fibonacci_lattice(2000e3)

   # collect, aggregate, and reduce
   observations = collect_observations(
       points, satellite, start, start + timedelta(days=7)
   )
   periods = aggregate_observations(observations)
   statistics = reduce_observations(periods, targets=points)

* **Collect** functions give a row for each observation, footprint, or contact.
* :py:obj:`~tatc.analysis.aggregate_observations` merges observations of a target that overlap (by any
  satellite), and adds how long each lasts (``access``) and the time since the
  last (``revisit``), from the end of one to the start of the next.
* **Reduce** functions give a row for each target, such as its mean revisit.
  Give the ``targets`` to keep those that were never observed.
* To compare designs, :py:obj:`~tatc.analysis.summarize_coverage` gives one row for
  all targets, including those never observed. The mean of the targets' revisits
  leaves those out, so it can look best where coverage is worst.
* **Grid** functions, such as :py:obj:`~tatc.analysis.grid_observations`, summarize the targets in
  cells, and :doc:`tatc.visualization </api_reference/visualization>` plots
  these results.

Results are pandas or GeoPandas data frames, so you can filter, join, and save
them with those libraries.

Units and Coordinates
=====================

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Quantity
     - Convention
   * - Distances
     - Meters, including orbit altitudes, elevations, and swath widths. An
       altitude of 705 km is ``705e3``.
   * - Angles
     - Degrees, including fields of view and of regard, which are full angles
       from edge to edge.
   * - Positions
     - Longitude, then latitude, in shapely geometries: ``Point(-112.07,
       33.45)``. A TAT-C :py:obj:`~tatc.schemas.Point` names them instead.
   * - Elevations
     - Above the WGS 84 ellipsoid, not mean sea level. Add the geoid's height
       (:py:obj:`~tatc.utils.compute_geoid_height`) to a height above sea level.
   * - Geometries of results
     - WGS 84 longitude and latitude (EPSG:4326).
   * - Durations
     - ``timedelta`` objects in inputs, and ``timedelta64`` columns in results.
       Divide by ``timedelta(hours=1)`` for hours.

Edges of polygons are as drawn, straight in longitude and latitude. Draw a
region across the antimeridian with longitudes beyond 180 degrees, such as
``box(170, -10, 190, 10)``. The points generated for it have such longitudes
too, which a :py:obj:`~tatc.schemas.Point` keeps as given (up to 360 degrees east
or west).

Times
=====

Times need a time zone: ``datetime(2026, 7, 1, tzinfo=timezone.utc)``. Analyses
raise a ``ValueError`` for a time without one, rather than guess. Times in
results are in UTC.

The equator crossing time of a sun-synchronous orbit, and columns such as
``solar_time`` (hours), are in local solar time. Give a crossing time as a time or
its text, such as ``time(10, 30)`` or ``"10:30"``, not as a number of hours.

Columns of Results
==================

The functions share the names of their columns. The most common are:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Column
     - Meaning
   * - ``target_hash``
     - Identifies the target, by its geometry. Group or join by it.
   * - ``satellite``, ``instrument``, ``ground_station``
     - Names, as you gave them, so give each a distinct name.
   * - ``start``, ``end``
     - When an observation or contact starts and ends.
   * - ``epoch``
     - The time that represents an observation: its middle or, for pointed and
       conical instruments, when the view crosses the target.
   * - ``time``
     - The time of a position or footprint in a track.
   * - ``platform_alt``, ``platform_az``
     - Elevation angle and azimuth (degrees) of the satellite seen from the
       target. ``platform_alt`` is an angle, not the satellite's altitude.
   * - ``solar_alt``, ``solar_az``, ``solar_time``
     - Elevation angle and azimuth of the Sun, and the local solar time, at the
       target. :py:obj:`~tatc.analysis.collect_observations` adds them with ``omit_solar=False``.
   * - ``valid_obs``
     - Whether the instrument can observe at that time, such as in sunlight if it
       needs it.
   * - ``access``, ``revisit``, ``samples``
     - How long observations last, the time between them, and their number.
   * - ``latency``
     - Time from an observation to its delivery.

Choosing an Orbit
=================

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - If you have
     - Use
   * - A real satellite's two-line or OMM elements
     - :py:obj:`~tatc.schemas.GeneralPerturbationsOrbit`, such as its ``from_tle``
   * - An altitude and inclination
     - :py:obj:`~tatc.schemas.CircularOrbit`
   * - An altitude and a local time of day
     - :py:obj:`~tatc.schemas.SunSynchronousOrbit`
   * - A ground track that repeats
     - :py:obj:`~tatc.schemas.RepeatGroundTrackOrbit`
   * - A fixed longitude
     - :py:obj:`~tatc.schemas.GeosynchronousOrbit`
   * - An eccentric orbit
     - :py:obj:`~tatc.schemas.KeplerianOrbit`, :py:obj:`~tatc.schemas.MolniyaOrbit`, or :py:obj:`~tatc.schemas.TundraOrbit`
   * - A local time that drifts through the day
     - :py:obj:`~tatc.schemas.PrecessingOrbit`

Orbits are propagated with SGP4, which includes the Earth's oblateness. Set
the ``epoch`` near the period you analyze. For a real satellite over months, see
the *element set age* in the :ref:`modeling guidance <modeling-guidance>`.

Choosing an Instrument
======================

The **field of regard** is the full angle, centered on nadir, within which an
instrument *may* observe, including any pointing. The **field of view** is what
it sees at one time.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - If you need
     - Use
   * - When and how often places are in reach
     - :py:obj:`~tatc.schemas.Instrument`, which has only a field of regard. For one from a swath
       width, use :py:obj:`~tatc.utils.swath_width_to_field_of_regard`.
   * - Pushbrooms, cross-track scanners, side-looking radars, or pixels
     - :py:obj:`~tatc.schemas.PointedInstrument`
   * - Conical scanners, such as microwave imagers
     - :py:obj:`~tatc.schemas.ConicalInstrument`
   * - Limb sounders, radio occultation, or reflectometry
     - :py:obj:`~tatc.schemas.LimbSounder`, :py:obj:`~tatc.schemas.OccultationReceiver`, or :py:obj:`~tatc.schemas.ReflectometryReceiver`
   * - An instrument of a real mission
     - The :doc:`catalog </validation/catalog>`, whose entries have been tested
       against its data

A satellite can carry several instruments. Most functions analyze the first by
default (``instrument_index=0``); ``instrument_index=None`` analyzes them all.

Pointing and Reference Frames
=============================

The angles of instruments and of the spacecraft's :py:obj:`~tatc.schemas.Attitude` have the same signs:

* **roll** is positive to the *left* of the direction of motion;
* **pitch** is positive forward;
* **yaw** is positive turning the front to the left.

The direction of motion depends on the **velocity frame**. The default,
``earth_fixed``, follows the ground track, as spacecraft that steer in yaw
(Sentinel-2) and the images of synthetic aperture radars do. Spacecraft without
yaw steering (such as NOAA-20, Terra, and GPM) need ``inertial``:

.. code-block:: python

   from tatc.schemas import Attitude
   from tatc.utils import VelocityFrame

   attitude = Attitude(velocity_frame=VelocityFrame.INERTIAL)

This choice matters for wide swaths: the default misplaces the edges of ATMS's
swath by up to 90 km along track.

Constellations
==============

A constellation, such as a :py:obj:`~tatc.schemas.WalkerConstellation`, arranges copies of a satellite.
Expand it into its satellites for the analysis functions:

.. code-block:: python

   from tatc.schemas import WalkerConstellation

   constellation = WalkerConstellation(
       name="Imagers",
       orbit=satellite.orbit,
       instruments=satellite.instruments,
       number_satellites=4,
       number_planes=2,
   )
   observations = collect_observations(
       points, constellation.generate_members(), start, start + timedelta(days=1)
   )

:py:obj:`~tatc.schemas.TrainConstellation`, :py:obj:`~tatc.schemas.MOGConstellation`, :py:obj:`~tatc.schemas.SOCConstellation`, and
:py:obj:`~tatc.schemas.CommonGroundTrackConstellation` arrange them in other patterns. An
:py:obj:`~tatc.schemas.Architecture` holds satellites, aircraft, radars, and ground stations together.

Before You Rely on a Result
===========================

* The :ref:`modeling guidance <modeling-guidance>` lists the choices that matter
  most to accuracy.
* :ref:`not-modeled` lists what TAT-C leaves out, such as refraction and
  acquisition plans. TAT-C predicts what a system *can* observe, and real
  missions record less.
* The :doc:`validation summary </validation/summary>` gives the accuracy of each
  capability against the data of real missions.
