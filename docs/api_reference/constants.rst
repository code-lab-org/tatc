=========
Constants
=========

Constants of ``tatc.constants``, in SI units unless noted.

Earth's shape and gravity
=========================

WGS 84, with the zonal harmonic of EGM96.

.. autodata:: tatc.constants.EARTH_EQUATORIAL_RADIUS

   Equatorial radius (meters).

.. autodata:: tatc.constants.EARTH_POLAR_RADIUS

   Polar radius (meters).

.. autodata:: tatc.constants.EARTH_MEAN_RADIUS

   Mean radius (meters), of two equatorial radii and a polar one.

.. autodata:: tatc.constants.EARTH_FLATTENING

   Flattening of the ellipsoid.

.. autodata:: tatc.constants.EARTH_ECCENTRICITY

   Eccentricity of the ellipsoid.

.. autodata:: tatc.constants.EARTH_EQUATORIAL_CIRCUMFERENCE

   Circumference of the equator (meters).

.. autodata:: tatc.constants.EARTH_POLAR_CIRCUMFERENCE

   Circumference of a circle of the polar radius (meters).

.. autodata:: tatc.constants.EARTH_SURFACE_AREA

   Area of the ellipsoid (square meters).

.. autodata:: tatc.constants.EARTH_MU

   Gravitational parameter (m\ :sup:`3`/s\ :sup:`2`).

.. autodata:: tatc.constants.EARTH_J2

   Second zonal harmonic of gravity (unnormalized), which precesses orbits.

.. autodata:: tatc.constants.EARTH_J2_CRITICAL_INCLINATION

   Inclination (degrees) at which the argument of perigee of an orbit does not precess.

.. autodata:: tatc.constants.STANDARD_GRAVITY

   Standard acceleration of gravity (m/s\ :sup:`2`), the unit of specific impulse.

Time
====

.. autodata:: tatc.constants.EARTH_SOLAR_DAY_S

   Mean solar day (seconds).

.. autodata:: tatc.constants.EARTH_SIDEREAL_DAY_S

   Sidereal day (seconds).

.. autodata:: tatc.constants.EARTH_ROTATION_RATE

   Angular velocity of the Earth relative to inertial space (rad/s).

.. autodata:: tatc.constants.TROPICAL_YEAR_S

   Mean tropical year (seconds).

.. autodata:: tatc.constants.JULIAN_YEAR_S

   Julian year (seconds), the unit of years of lifetimes, cash flows, and spares.

Radar
=====

.. autodata:: tatc.constants.EFFECTIVE_EARTH_RADIUS_FACTOR

   Ratio of the effective radius of the Earth to its radius, for the refraction of radar beams in a standard atmosphere.
