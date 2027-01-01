"""
The discrete-event simulation of missions (see `Deployment.simulate`): the
deployment of a constellation with the failures of its satellites and
launches, the restoration of failed satellites by its policy, and the
decisions of the rules of its stages, into the history of the mission (see
`MissionHistory`); and the samplers of many histories of a replicate,
independent or stratified (see `Deployment.simulate_many`).

`Simulation` has the events and the positions of the satellites, and a part (see `Part`)
for each other concern, which alone changes its state: the lives of satellites (`Lives`),
launches and their delays (`Launches`), restorations and spares ordered (`Bookings`), the
decisions of stages (`Stages`), moves along planes (`Respacer`), spares in orbit (`Spares`,
and `Storage` if they age), orders by reorder points (`Stocks`), and servicers
(`Servicers`).

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from ._draws import Sampler, Sampling, check_sampling
from ._simulation import Simulation

__all__ = ["Sampler", "Sampling", "Simulation", "check_sampling"]
