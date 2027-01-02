"""
The discrete-event simulation of a mission (see `Deployment.simulate`): the positions of
its satellites, as these fail and are restored by its policy. Its parts have a module
each: the lives of satellites, launches, orders, stages, spares, and servicers.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

import heapq
import itertools
import math
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np

from ..events import _TOLERANCE
from ..failures import FailureModel
from ..mission import Failure, Impairment, MissionHistory, Restoration
from ._bookings import Bookings
from ._draws import Draws
from ._launches import Launches
from ._lives import Lives
from ._respacer import Respacer
from ._servicers import Servicers
from ._spares import Spares
from ._stages import Stages
from ._state import Craft, Destination, Slot
from ._stocks import Stocks
from ._storage import StoredSpare

if TYPE_CHECKING:
    from ..deployment import Deployment


class Simulation:
    """
    A discrete-event simulation of a mission (see `Deployment.simulate`),
    with the policy of its deployment.

    Args:
        deployment (Deployment): The deployment.
        model (FailureModel): The failures of its satellites and launches.
        seed (int | Sequence[int] | None): The seed of the random numbers, or `None`
            without failures.
        uniforms (Callable | None): The uniform numbers of each draw, by its key and their
            number, or `None` for those of the seed (see `Draws`).
        stress (float): The factor by which failures of satellites are more frequent.
        launch_stress (float): The factor by which failures of launches are.
        scenario (int | None): The scenario of the processes that the rules of stages read.
        fixed (Sequence | None): The times at which the stages are deployed, if they were
            decided before (see `Stages`).
    """

    # pylint: disable=too-many-instance-attributes

    def __init__(  # pylint: disable=too-many-arguments
        self,
        deployment: Deployment,
        model: FailureModel,
        seed: int | Sequence[int] | None,
        uniforms: Callable[[tuple, int], np.ndarray] | None = None,
        stress: float = 1.0,
        launch_stress: float = 1.0,
        *,
        scenario: int | None = None,
        fixed: Sequence[float | None] | None = None,
    ):
        self.deployment, self.model = deployment, model
        self.policy = deployment.policy
        self.draws = Draws(seed, uniforms, stress, launch_stress)
        self.begin, self.end = deployment.begin, deployment.end
        self.history = MissionHistory(
            deployment, production=list(deployment.production)
        )
        self.events: list = []
        self.counter = itertools.count()
        self.slots = {
            (plane, position): Slot()
            for plane, (_, built, _) in enumerate(deployment.planes)
            for position in range(built)
        }
        # where launches and spares go
        count = len(deployment.planes)
        self.planes = [Destination(k, plane=k) for k in range(count)]
        self.parking = [
            Destination(count + k, parking=k) for k in range(len(deployment.parking))
        ]
        # the planes retired by reconfigurations, and the positions from which the
        # satellites of others were moved (see `Stage.reconfigure`)
        self.retired: set[int] = set()
        self.origins: dict[tuple[int, int], tuple[int, int]] = {}
        # the transfer of each satellite that operates on the way to its place (its
        # index in the history)
        self.drifting: dict[tuple[int, int], int] = {}
        # whether satellites that run out of propellant are replaced before, and when
        # the planned replacements of each position that are not there yet arrive, by
        # generation
        self.anticipates = (
            deployment.propellant is not None and self.policy.anticipation_years > 0
        )
        self.replaced: dict[tuple[int, int], dict[int, float]] = {}
        # the parts of the simulation: the orders of spares and the servicers only if the
        # policy has any
        self.lives = Lives(self)
        self.launches = Launches(self)
        self.bookings = Bookings(self)
        self.stages = Stages(self, scenario, fixed)
        self.spacing = Respacer(self)
        self.spares = Spares(self)
        self.stocks = None if self.policy.resupply is None else Stocks(self)
        self.services = None if self.policy.servicing is None else Servicers(self)

    def get_destination(self, plane: int, parking: int | None = None) -> Destination:
        """Gets the destination of a launch of a plane, or to a parking orbit if given."""
        return self.planes[plane] if parking is None else self.parking[parking]

    def schedule(
        self, time: float, event: Callable[..., None], *payload: Any, rank: int = 0
    ) -> None:
        """Schedules an event, which is called with its time and others: of those at the
        same time, in the order of their ranks (launches that are late fly before those
        booked for the time), and then in that in which they are scheduled."""
        heapq.heappush(self.events, ((time, rank, next(self.counter)), event, payload))

    def run(self) -> MissionHistory:
        """Runs the simulation, returning the history of the mission."""
        self.bookings.start()
        self.launches.plan(self.deployment.launches)
        self.stages.start()
        steps = 0
        while self.events and self.events[0][0][0] < self.end:
            (time, *_), event, payload = heapq.heappop(self.events)
            steps += 1
            if steps > 1_000_000:
                raise RuntimeError("the simulation does not progress")
            event(time, *payload)
        for (plane, position), slot in self.slots.items():
            if slot.up is not None:
                self.close(plane, position, self.end)
        self.spares.finish()
        if self.stocks is not None:
            self.stocks.finish()
        self.launches.finish()
        self.stages.finish()
        self.history.weight = self.draws.weight
        self.history.production.sort(key=lambda batch: batch.begin)
        self.history.launches.sort(key=lambda launch: (launch.time, launch.plane))
        return self.history

    # --- where satellites go, and those that are planned

    def expect_planned(
        self, time: float, key: tuple[tuple[int, int], int], arrival: float | None
    ) -> None:
        """A planned replacement (by its position and generation) arrives at another
        time than expected, or is lost (`None`), for which the satellite that it would
        replace may need another (see `_on_foresee`)."""
        place, generation = key
        planned = self.replaced.get(place, {})
        if not self.anticipates or planned.get(generation) == arrival:
            return
        if arrival is None:
            del planned[generation]
        else:
            self.replaced.setdefault(place, {})[generation] = arrival
        target = self.target(*place)
        if target is not None:
            self._foresee(time, *target)

    def target(self, plane: int, position: int) -> tuple[int, int] | None:
        """
        Gets the position of the layout that a satellite launched to a position
        of a plane fills: that one, or of a retired plane, that of the satellite
        moved from it (in turn, by several reconfigurations), if any (see
        `Stages`).
        """
        place: tuple[int, int] | None = (plane, position)
        while place is not None and place[0] in self.retired:
            place = self.history.moved_to.get(place)
        return place

    # --- satellites that fail, or are to

    def _on_fail(self, time: float, plane: int, position: int, generation: int) -> None:
        """A satellite fails, if it still operates there."""
        slot = self.slots[plane, position]
        if slot.generation != generation or slot.up is None:
            return  # a satellite replaced before it failed
        if time < slot.craft.ends - _TOLERANCE:
            return  # (refueled meanwhile)
        cause = slot.craft.cause
        if cause == "propellant":
            time = slot.craft.ends  # (see `expect`)
        # (before it leaves its place, or its way there)
        serviced = self._is_serviced(time, plane, position) and not slot.relieved
        self.close(plane, position, time)
        if serviced:
            slot.craft.paused = time
            known = time + self.policy.detection_years
            self.services.fail((plane, position), slot.craft, cause, known)
        if plane in self.retired:  # (which only those on their way to it outlast)
            self.lose(time, plane, position, None, cause)
        else:
            self.fail(time, plane, position, cause)

    def _on_impair(
        self, time: float, plane: int, position: int, generation: int, name: str
    ) -> None:
        """An instrument of a satellite fails, if it still operates there."""
        slot = self.slots[plane, position]
        if slot.generation != generation or slot.up is None:
            return
        if time <= slot.craft.ends:  # (not as it runs out, see `expect`)
            self._impair(time, plane, position, name)

    def _impair(self, time: float, plane: int, position: int, name: str) -> None:
        """A satellite operates without an instrument, and needs a replacement if it
        is critical (see `RestorationPolicy.critical_instruments`)."""
        slot = self.slots[plane, position]
        slot.lost.append(len(self.history.impairments))
        self.history.impairments.append(
            Impairment(time, self.end, plane, position, name)
        )
        critical = name in self.policy.critical_instruments
        if name not in slot.craft.known:
            slot.craft.known.add(name)
            self.history.instrument_failures += 1
            if critical:
                self.stages.alert(time)
        if critical and plane not in self.retired:
            slot.impaired = time if slot.impaired is None else slot.impaired
            after = self.policy.detection_years
            if not (
                self._is_serviced(time, plane, position)
                and not slot.relieved
                and self.services.impair((plane, position), slot.craft, time + after)
            ):
                self._wear(time, plane, position, after)

    def _on_foresee(
        self, time: float, plane: int, position: int, generation: int
    ) -> None:
        """A satellite is foreseen to run out of propellant, and needs to be refueled,
        or a replacement, unless a planned one is to arrive before (see
        `RestorationPolicy.anticipation_years`)."""
        slot = self.slots[plane, position]
        if slot.generation != generation or slot.up is None or plane in self.retired:
            return
        if time < slot.craft.empty - self.policy.anticipation_years - _TOLERANCE:
            return  # (refueled meanwhile)
        place: tuple[int, int] | None = (plane, position)
        while place is not None:  # (and of those from which its satellites moved)
            if any(
                arrival <= slot.craft.empty + _TOLERANCE
                for arrival in self.replaced.get(place, {}).values()
            ):
                return
            place = self.origins.get(place)
        if (
            self._is_serviced(time, plane, position)
            and not slot.relieved
            and self.services.foresee((plane, position), slot.craft, time)
        ):
            return
        self._wear(time, plane, position, 0.0)

    def _is_serviced(self, time: float, plane: int, position: int) -> bool:
        """Whether servicers may reach the satellite of a position, if the policy has
        any: once it is there, in a plane that is not retired."""
        if self.services is None or plane in self.retired:
            return False
        index = self.drifting.get((plane, position))
        return index is None or self.history.transfers[index].arrival <= time

    def _wear(self, time: float, plane: int, position: int, after: float) -> None:
        """A satellite that operates needs a replacement, which is requested after a
        time, unless one is on its way already. It may be serviced until then, or if
        none is to come."""
        slot = self.slots[plane, position]
        if slot.worn is not None:
            return
        slot.worn = time
        if self.is_coming((plane, position)):
            self.relieve(plane, position)
        elif self.policy.restore and not slot.pending:
            self.request(time + after, plane, position)

    def relieve(self, plane: int, position: int) -> None:
        """A replacement is ordered or on its way to a position: its satellite is not
        serviced any longer, if it was found to need one while it operated."""
        slot = self.slots[plane, position]
        if slot.worn is not None and self.services is not None:
            slot.relieved = True
            self.services.cancel(slot.craft)

    def request(self, time: float, plane: int, position: int) -> None:
        """A restoration of a position is requested at a time, in place of any before
        that was not yet."""
        slot = self.slots[plane, position]
        slot.pending, slot.requested = True, time
        self.schedule(time, self._on_request, plane, position)

    def is_coming(self, place: tuple[int, int]) -> bool:
        """Whether a restoration is on its way to a position, or to one whose
        satellites are moved to it, or is booked for one of these."""
        via: tuple[int, int] | None = place
        while via is not None:
            if self.slots[via].coming > 0:
                return True
            if via[0] in self.retired and self.bookings.carries(*via):
                return True
            via = self.origins.get(via)
        return False

    def fail(self, time: float, plane: int, position: int, cause: str) -> None:
        """A position no longer has a satellite that operates."""
        slot = self.slots[plane, position]
        slot.down = time
        self.history.failures.append(Failure(time, plane, position, cause))
        if self.policy.restore and not slot.pending:
            self.request(time + self.policy.detection_years, plane, position)
        self.spacing.watch(time + self.policy.detection_years, plane)
        self.stages.alert(time)

    def _on_request(self, time: float, plane: int, position: int) -> None:
        """A restoration is requested, unless the position no longer needs it."""
        slot = self.slots[plane, position]
        if slot.requested != time:
            return  # (restored or serviced meanwhile, and maybe requested again)
        if not slot.is_open or plane in self.retired:
            # restored by a planned replacement, or of a retired plane
            slot.pending = False
            return
        relieved, slot.relieved = slot.relieved, False
        if self._replace(time, plane, position):
            self.relieve(plane, position)
            return
        if slot.up is not None and self.stocks is None:
            slot.pending = False  # (it may be restored once it fails)
        if relieved:
            # (its replacement was lost, and there is no other)
            self._foresee(time, plane, position)

    def _replace(self, time: float, plane: int, position: int) -> bool:
        """Restores a position by a spare or a launch, returning whether either is to
        arrive: not if its satellite is to be serviced instead, or if the launch would
        be after the mission ends."""
        slot = self.slots[plane, position]
        if self.stocks is not None:
            return self.stocks.request(time, plane, position)
        # (one that needs a replacement while it operates is not serviced instead)
        serviced = (
            self.services is not None
            and slot.worn is None
            and self.services.awaits(slot.craft)
        )
        if self.spares.levels.counts[plane] > 0:
            self.spares.use(time, plane, position)
            # (one that is serviced becomes a spare)
            if self.policy.replenish and not serviced:
                self.bookings.replenish(time, plane)
            return True
        if serviced:
            slot.pending = False  # (it returns to its place)
            arrives = False
        else:
            arrives = self.bookings.order_restoration(time, plane, position)
        # (those that failed are known as the plane needs them, and are replaced
        # after its satellite is, which may share their production and launches)
        self.spares.discover(time, self.planes[plane])
        return arrives

    def is_missing(self, time: float, plane: int, position: int) -> bool:
        """Whether the satellite of a position is known to have failed."""
        slot = self.slots[plane, position]
        return (
            slot.up is None
            and slot.down is not None
            and slot.down + self.policy.detection_years <= time
        )

    def _next_generation(self, slot: Slot) -> int:
        """Numbers the next satellite launched (or moved) to a position."""
        slot.latest += 1
        return slot.latest

    def up(
        self,
        time: float,
        plane: int,
        position: int,
        delta_v: float = 0.0,
        after: float = -math.inf,
        serviced: Craft | StoredSpare | None = None,
    ) -> None:
        """A satellite operates in a position from its launch, or a spare once it
        has moved there by a delta-v, in place of one that would have run out of
        propellant later, if any. Or one that was serviced operates again."""
        generation = self._next_generation(self.slots[plane, position])
        spare = serviced if isinstance(serviced, StoredSpare) else None
        if spare is not None and spare.craft is not None:
            # (it did not age since it stopped, but for its time as a spare)
            serviced = spare.craft
            if serviced.unfilled:
                serviced.filled += time - spare.stored
            serviced.paused += spare.age(time)
            spare = None
        if spare is not None or serviced is None or serviced.renewed:
            craft = self.lives.launch(time, plane, position, generation, spare)
            craft.services = 0 if serviced is None else serviced.services
        else:
            craft = self.lives.resume(time, serviced)
        if delta_v > 0:
            self.lives.spend(time, craft, delta_v)
        craft.after = after
        self._operate(time, plane, position, generation, craft)

    def _operate(
        self, time: float, plane: int, position: int, generation: int, craft: Craft
    ) -> None:
        """A satellite operates in a position until it fails."""
        slot = self.slots[plane, position]
        slot.generation = generation
        slot.up, slot.pending, slot.craft = time, False, craft
        slot.worn = slot.impaired = None
        slot.relieved, slot.requested = False, None
        for failed, name in craft.instruments:
            if failed <= time:  # (on its way, or before it moved)
                self._impair(time, plane, position, name)
            elif failed < self.end:  # (also once it would end, if it is refueled)
                self.schedule(
                    failed, self._on_impair, plane, position, generation, name
                )
        self.expect(time, plane, position)
        self.spacing.watch(time, plane)

    def expect(self, time: float, plane: int, position: int) -> None:
        """A satellite that operates fails later, and is foreseen to run out of
        propellant before that, if its policy anticipates it."""
        slot = self.slots[plane, position]
        ends = slot.craft.ends
        if slot.craft.cause == "propellant":
            # (not if its replacement, or the end of the mission, is at the same time
            # but for rounding, as of one that is sized for its design life)
            ends += _TOLERANCE
        if ends < self.end:
            # (or now, if its instruments all failed while it was a spare)
            self.schedule(
                max(ends, time), self._on_fail, plane, position, slot.generation
            )
        self._foresee(time, plane, position)

    def _foresee(self, time: float, plane: int, position: int) -> None:
        """
        A satellite, if one operates, is foreseen to run out of propellant, if its
        policy anticipates it. If it replaced another before that ran out, it is not
        before that would have: otherwise satellites that last no longer than they are
        anticipated would each be replaced as soon as they operate.
        """
        slot = self.slots[plane, position]
        if not self.anticipates or slot.up is None:
            return
        craft = slot.craft
        if craft.empty + _TOLERANCE < self.end or (
            self.deployment.schedule.sustained and craft.empty < math.inf
        ):
            years = self.policy.anticipation_years
            foreseen = max(craft.empty - years, craft.after, time)
            self.schedule(foreseen, self._on_foresee, plane, position, slot.generation)

    def send(
        self,
        time: float,
        arrival: float,
        plane: int,
        position: int,
        source: str | None,
        planned: tuple[tuple[int, int], int] | None = None,
    ) -> None:
        """
        Launches a satellite to a position, where it operates once it arrives,
        if it does not fail on the way (its life is from its launch): of a
        deployment (without a source), a planned replacement (`"replacement"`, with
        its key, see `expect_planned`), or a restoration (by its source, see
        `Restoration`).
        """
        slot = self.slots[plane, position]
        if arrival <= time and not slot.is_open and source != "replacement":
            self.spares.store(time, plane)  # not needed: a spare in orbit
            return
        generation = self._next_generation(slot)
        craft = self.lives.launch(time, plane, position, generation)
        craft.planned = planned
        if arrival <= time:
            self._settle(time, plane, position, generation, craft, source)
            return
        if source not in (None, "replacement"):
            slot.coming += 1
        end = min(arrival, craft.ends, self.end)
        self.history.transits.append((time, end, 1))
        lost = craft.ends < arrival
        self.schedule(
            end, self.on_settle, plane, position, generation, craft, source, lost
        )

    def return_serviced(
        self, time: float, plane: int, position: int, craft: Craft, repaired: bool
    ) -> None:
        """A satellite is refueled, or repaired and as good as new: it goes on in its
        place, or is a spare of its plane if another took it."""
        slot = self.slots[plane, position]
        craft.renewed = repaired
        if slot.craft is not craft:
            self.spares.store(time, plane, [craft])
            return
        if slot.up is not None and not repaired:
            # (not foreseen to run out again before it would have, see `_foresee`)
            craft.after = craft.empty
            craft.filled, craft.spent, craft.moves = time, 0.0, 0
            self.lives.spend(time, craft, 0.0)
            if slot.impaired is None:
                # (nor needs a replacement, if it did for its propellant)
                slot.worn, slot.pending = None, False
            self.expect(time, plane, position)
            return
        needed = slot.needed(time)
        shift = self._vacate(time, plane, position)
        self.history.restorations.append(
            Restoration(plane, position, needed, time, "service")
        )
        self.up(time, plane, position, serviced=craft)
        self.spacing.place(time, plane, position, shift)

    def failed_at(self, plane: int, position: int) -> float | None:
        """When the satellite of a position failed, or came to need a replacement, or
        `None` if one operates that does not."""
        slot = self.slots[plane, position]
        if slot.worn is not None:
            return slot.worn
        return slot.down if slot.up is None else None

    def get_ages(self, time: float, plane: int) -> tuple[float, ...]:
        """The time since the launch of each satellite that operates in a plane, or is
        not yet known to have failed (not that of one known to, whose replacement was
        lost since, without it being known yet)."""
        ages = []
        for position in range(self.deployment.planes[plane].satellites):
            slot = self.slots[plane, position]
            unknown = slot.requested is not None and slot.requested > time
            if slot.up is None and (
                not unknown or self.is_missing(time, plane, position)
            ):
                continue
            if slot.craft is not None:
                ages.append(max(time - slot.craft.launched, 0.0))
            elif self.deployment.transfers is None and (
                (plane, position) not in self.origins
            ):
                # (lost in its launch, or else on the way to its place)
                ages.append(max(time - slot.down, 0.0))
        return tuple(ages)

    def next_due(self, time: float) -> float | None:
        """When the last event before reviews at a time is due, if any is left but for
        the rounding of its time (see `Stocks.review`)."""
        # (those of rank 1, such as the reviews of other planes, do not count; those
        # after an event of a heap, at twice its index and one or two, are no sooner)
        last, indices = None, [0]
        while indices:
            index = indices.pop()
            if index >= len(self.events):
                continue
            (at, rank, _), *_ = self.events[index]
            if at > time + _TOLERANCE:
                continue
            if rank < 1 and (last is None or at > last):
                last = at
            indices += (2 * index + 1, 2 * index + 2)
        return last

    def on_settle(
        self,
        time: float,
        plane: int,
        position: int,
        generation: int | None,
        craft: Craft,
        source: str | None,
        lost: bool,
    ) -> None:
        """
        A satellite launched (or moved, without a generation yet) to a position
        arrives there, or fails on the way. If the plane was reconfigured
        meanwhile, it goes on to the next position of the satellites moved from
        there, if any (see `Stages`).
        """
        slot = self.slots[plane, position]
        if source not in (None, "replacement"):
            slot.coming -= 1
        if lost:
            self.lose(time, plane, position, source, craft.cause)
            if craft.planned is not None:
                self.expect_planned(time, craft.planned, None)
        elif plane in self.retired:
            self.stages.go_on(time, (plane, position), craft, source)
        elif generation is not None:
            self._settle(time, plane, position, generation, craft, source)
        elif slot.up is None or source is not None:
            # (or else its planned replacement is there already)
            generation = self._next_generation(slot)
            self._settle(time, plane, position, generation, craft, source)

    def _settle(
        self,
        time: float,
        plane: int,
        position: int,
        generation: int,
        craft: Craft,
        source: str | None,
    ) -> None:
        """A satellite takes its position (see `send`)."""
        slot = self.slots[plane, position]
        if craft.planned is not None:
            place, planned = craft.planned
            self.replaced.get(place, {}).pop(planned, None)
            craft.planned = None
        if source == "replacement":
            # (it also takes the place of one still on its way through planes
            # reconfigured meanwhile)
            origin = self.origins.get((plane, position))
            while origin is not None:
                if self.slots[origin].up is not None:
                    self.close(*origin, time)
                origin = self.origins.get(origin)
            if self.services is not None:
                self.services.cancel(slot.craft)
        restores = source not in (None, "replacement")
        # (a position that has not failed awaits a satellite moved from another)
        if (not slot.is_open and source != "replacement") or (
            restores and slot.down is None and slot.worn is None
        ):
            # not needed: a spare in orbit
            self.spares.keep(time, plane, craft)
            return
        needed = slot.needed(time)
        if restores:
            craft.after = slot.spared
        shift = self._vacate(time, plane, position)
        if restores:
            self.history.restorations.append(
                Restoration(plane, position, needed, time, source)
            )
        self._operate(time, plane, position, generation, craft)
        self.spacing.place(time, plane, position, shift)

    def _vacate(self, time: float, plane: int, position: int) -> float:
        """A satellite leaves its position to its replacement, if it still operates,
        which takes its place wherever along the plane it is (or is going): returns
        the shift from that of the position."""
        if self.slots[plane, position].up is None:
            self.spacing.drop(plane, position)
            return 0.0
        shift = self.spacing.get_shift(plane, position)
        self.close(plane, position, time)
        return shift

    def close(self, plane: int, position: int, time: float) -> None:
        """The satellite of a position no longer operates there."""
        slot = self.slots[plane, position]
        if time > slot.up:
            self.history.operating.setdefault((plane, position), []).append(
                (slot.up, time)
            )
        slot.up = None
        for index in slot.lost:
            self.history.impairments[index] = self.history.impairments[index]._replace(
                end=time
            )
        slot.lost.clear()
        self.spacing.leave(time, slot)
        index = self.drifting.pop((plane, position), None)
        if index is not None:
            item = self.history.transfers[index]
            self.history.transfers[index] = item._replace(end=min(item.arrival, time))

    def restore(
        self,
        time: float,
        plane: int,
        position: int,
        source: str,
        serviced: Craft | StoredSpare | None = None,
    ) -> None:
        """A spare in orbit (which was serviced or ages, if it is given) takes a
        position, with the delta-v of its move if that computes its time."""
        slot = self.slots[plane, position]
        needed, after = slot.needed(time), slot.spared
        shift = self._vacate(time, plane, position)
        self.history.restorations.append(
            Restoration(plane, position, needed, time, source)
        )
        computed = self.policy.drift_years is None
        delta_v = self.deployment.transfers.delta_v if computed else 0
        self.up(time, plane, position, delta_v, after, serviced)
        self.spacing.place(time, plane, position, shift)

    def lose(
        self, time: float, plane: int, position: int, source: str | None, cause: str
    ) -> None:
        """
        A satellite of a source (see `send`) on its way to a position (or through
        it, if its plane is retired, see `target`) fails. One that would restore
        another is restored again, from the first failure, and a planned
        replacement leaves the satellite it would replace, as one whose launch
        fails.
        """
        target = self.target(plane, position)
        if target is None:
            return
        self.stages.alert(time)
        if source == "replacement":
            return
        slot = self.slots[target]
        if not slot.is_open:
            return
        if source is None:
            if slot.up is None:
                self.fail(time, *target, cause)
        elif slot.down is not None or slot.worn is not None:
            # (or else not needed, see `_settle`)
            down, slot.pending = slot.down, False
            self.fail(time, *target, cause)
            slot.down = down
