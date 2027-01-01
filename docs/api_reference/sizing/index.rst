================
Sizing Functions
================

Sizing functions estimate what a spacecraft needs to keep its orbit for its
life: the delta-v to raise its orbit from a launch's injection, to hold it
against drag and the pull of the Moon and the Sun, and to dispose of it, and the propellant these take; and size
spacecraft from their payloads by assumptions a study states, checking that
their orbits last their lives and meet their disposal rules, with the
power of electric thrusters and the solar arrays and batteries that give
it, and assessing their risk of collision with orbital debris. The drag
of the thermosphere and the decay of orbits are utility functions (see
:func:`tatc.utils.compute_atmospheric_density` and
:func:`tatc.utils.compute_orbit_lifetime`).

.. api-summary::

Spacecraft
----------

.. autofunction:: tatc.sizing.size_spacecraft

.. autopydantic_model:: tatc.sizing.SpacecraftSizing

.. autopydantic_model:: tatc.sizing.SizedSpacecraft
   :members: feasible, emission_potential, power_margin

.. autopydantic_model:: tatc.sizing.MassBudget
   :members: estimate, predicted, dry, wet, to_frame

.. autodata:: tatc.sizing.orbits.LIFETIME_HORIZON

.. autoexception:: tatc.sizing.OrbitError

Power Systems
-------------

.. autofunction:: tatc.sizing.size_power_system

.. autopydantic_model:: tatc.sizing.PowerSystem
   :members: get_beta_angles, get_orientation_factor, get_array_power, get_area_per_power, get_worst_beta_angle, get_supply

.. autopydantic_model:: tatc.sizing.SizedPowerSystem
   :members: mass

.. autopydantic_model:: tatc.sizing.DutyCycles

.. autopydantic_model:: tatc.sizing.PowerBudget
   :members: peak, daylight, eclipse, to_frame

.. autopydantic_model:: tatc.sizing.LoadItem

.. autofunction:: tatc.sizing.compute_eclipse_fraction

.. autofunction:: tatc.sizing.compute_beta_angle_range

.. autofunction:: tatc.sizing.compute_longest_eclipse_fraction

.. autofunction:: tatc.sizing.compute_orientation_factor

.. autodata:: tatc.sizing.power.ArrayOrientation

.. autodata:: tatc.sizing.power.SOLAR_IRRADIANCE

Delta-v Budgets
---------------

.. autofunction:: tatc.sizing.compute_delta_v_budget

.. autopydantic_model:: tatc.sizing.DeltaVBudget

.. autofunction:: tatc.sizing.compute_disposal_delta_v

.. autofunction:: tatc.sizing.compute_graveyard_raise

.. autofunction:: tatc.sizing.compute_injection_delta_v

.. autofunction:: tatc.sizing.compute_transfer_delta_v

.. autopydantic_model:: tatc.sizing.DisposalRule

.. autodata:: tatc.sizing.orbits.MAX_ECCENTRICITY

Orbit Transfers
---------------

.. autofunction:: tatc.sizing.plan_transfer

.. autofunction:: tatc.sizing.plan_transfer_to

.. autofunction:: tatc.sizing.plan_launch_transfers

.. autofunction:: tatc.sizing.plan_plane_change

.. autofunction:: tatc.sizing.compute_drag_phasing_time

.. autofunction:: tatc.sizing.get_argument_of_latitude

.. autofunction:: tatc.sizing.get_mean_elements

.. autopydantic_model:: tatc.sizing.OrbitTransfer
   :members: delta_v, duration, to_frame

.. autopydantic_model:: tatc.sizing.OrbitManeuver

Flyovers and Launches on Demand
-------------------------------

.. autofunction:: tatc.sizing.find_flyovers

.. autoclass:: tatc.sizing.Flyover
   :members: get_transfer

.. autofunction:: tatc.sizing.plan_launch

.. autofunction:: tatc.sizing.compute_launch_orbit

.. autoclass:: tatc.sizing.LaunchPlan

Station-Keeping
---------------

.. autofunction:: tatc.sizing.compute_station_keeping

.. autopydantic_model:: tatc.sizing.StationKeeping

.. autopydantic_model:: tatc.sizing.StationKeepingBudget

.. autodata:: tatc.sizing.GEOSYNCHRONOUS_ALTITUDE

Propellant
----------

.. autofunction:: tatc.sizing.compute_propellant_mass

.. autofunction:: tatc.sizing.compute_budget_propellant_mass

Collision Risk
--------------

.. autopydantic_model:: tatc.sizing.DebrisFlux
   :members: get_flux, get_orbit_flux

.. autofunction:: tatc.sizing.compute_collision_probability

.. autofunction:: tatc.sizing.compute_fragment_count

.. autodata:: tatc.sizing.collision.FRAGMENT_LENGTH
