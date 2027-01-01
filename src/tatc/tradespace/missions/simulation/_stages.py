"""
The stages of a mission as it is simulated: when they are decided and deployed, and the
satellites that they move from the planes that they reconfigure.

@author: Paul T. Grogan <paul.grogan@asu.edu>
"""

from __future__ import annotations

from collections.abc import Sequence
from functools import partial
from typing import TYPE_CHECKING, Any

from ..mission import Decision, Move
from ._state import Craft, Part

if TYPE_CHECKING:
    from ._simulation import Simulation


class Stages(Part):
    """
    The stages of a deployment (see `Stage`) in a mission.

    Args:
        simulation (Simulation): The simulation.
        scenario (int | None): The scenario of the processes that their rules read.
        fixed (Sequence | None): The times at which the stages are deployed (`None` for
            those that are not), if they were decided before (see
            `Deployment.planned_scenarios`).
    """

    def __init__(
        self,
        simulation: Simulation,
        scenario: int | None,
        fixed: Sequence[float | None] | None,
    ):
        super().__init__(simulation)
        self.scenario, self.fixed = scenario, fixed
        # when each stage was decided, the planes of those deployed together, by decision
        # and start, and the last time at which a failure is known, by stage decided then
        self.decided: dict[int, float] = {}
        self.together: dict[tuple[float, float], list[int]] = {}
        self.alerted: dict[int, float] = {}
        # the planes that the stages decided reconfigure, the positions that they fill by
        # moving satellites, and the time of the move from each (`None` if computed)
        self.claimed: set[int] = set()
        self.filled: set[tuple[int, int]] = set()
        self.moving_years: dict[tuple[int, int], float | None] = {}

    def start(self) -> None:
        """Plans the decisions."""
        for index, stage in enumerate(self.deployment.stages):
            if self.fixed is not None:
                if self.fixed[index] is not None:
                    self.simulation.schedule(self.fixed[index], self._on_decide, index)
                continue
            for time in stage.times:
                self.simulation.schedule(self.begin + time, self._on_decide, index)

    def finish(self) -> None:
        """Ends the mission."""
        self.history.decided = [
            self.decided.get(index) for index in range(len(self.deployment.stages))
        ]

    def _on_decide(self, time: float, index: int) -> None:
        """Decides whether to deploy a stage, unless it is already."""
        if index in self.decided:
            return  # deployed at an earlier decision
        stage = self.deployment.stages[index]
        if stage.rule is not None and self.fixed is None:
            operating = [
                position for position, slot in self.slots.items() if slot.up is not None
            ]
            capability = self.deployment.capability
            decision = Decision(
                time,
                index,
                len(operating),
                self.history,
                tuple(sorted(self.decided)),
                (
                    None
                    if capability is None
                    # pylint: disable-next=protected-access
                    else partial(
                        capability._at,
                        self.deployment.planes,
                        operating,
                        time - self.deployment.begin,
                        self.history.in_transfer(time),
                        self.history.shifted(time),
                        self.history.impaired(time),
                    )
                ),
                self.scenario,
            )
            if not stage.rule(decision):
                return
        self.decided[index] = time
        if self.deployment.schedule.planes_per_launch != 1 and not stage.reconfigure:
            # deployed with the other stages decided then (after their
            # decisions), whose planes may share launches
            key = (time, time + stage.lead_years)
            if key not in self.together:
                self.simulation.schedule(time, self._on_deploy, key)
            self.together.setdefault(key, []).extend(stage.planes)
            return
        self._deploy(time, stage)

    def _on_deploy(self, time: float, key: tuple[float, float]) -> None:
        """Deploys the planes of the stages decided at a time together."""
        del time
        planes = [p for p in self.together.pop(key) if p not in self.simulation.retired]
        self.simulation.launches.plan(
            self.simulation.launches.manifest.deploy(planes, key[1], self.end), key[1]
        )

    def alert(self, time: float) -> None:
        """Decides the stages that wait for failures once one is known (the same
        failure once, whatever the satellites that it loses)."""
        known = time + self.policy.detection_years
        for index, stage in enumerate(self.deployment.stages):
            if (
                stage.on_failure
                and self.fixed is None
                and index not in self.decided
                and self.alerted.get(index) != known
            ):
                self.alerted[index] = known
                self.simulation.schedule(known, self._on_decide, index)

    def _on_placed(self, time: float, plane: int, position: int) -> None:
        """
        A satellite that operates on its way arrives in a plane reconfigured
        meanwhile (if it did not fail before), and goes on as those that do not
        operate (see `Simulation.on_settle`).
        """
        slot = self.slots[plane, position]
        if slot.up is not None:
            self.simulation.close(plane, position, time)
            self.go_on(time, (plane, position), slot.craft, None)

    def go_on(
        self,
        time: float,
        origin: tuple[int, int],
        craft: Craft,
        source: str | None,
    ) -> None:
        """
        A satellite in a plane reconfigured moves to the next position of those
        moved from there, unless it leads nowhere (its last plane retired without
        it) or its planned replacement is there already.
        """
        target = self.simulation.target(*origin)
        if target is not None and (source is not None or self.slots[target].up is None):
            self._move(time, origin, craft, source)

    def _move(
        self,
        time: float,
        origin: tuple[int, int],
        craft: Craft,
        source: str | None,
    ) -> None:
        """Moves a satellite of a source (see `Simulation.send`) to the position of those
        moved from its own, where it arrives after the transfer, whose time is
        given or computed, with its delta-v (if it does not fail before, as one
        without the propellant for it does)."""
        target = self.history.moved_to[origin]
        transfer = self.moving_years[origin]
        if transfer is None:
            transfer = self.deployment.planner.move(
                origin, target, time - self.deployment.begin
            )
            self.simulation.lives.spend(time, craft, self.deployment.transfers.delta_v)
        arrival = time + transfer
        self.history.moves.append(Move(time, *origin, *target, arrival))
        if craft.planned is not None:
            self.simulation.expect_planned(time, craft.planned, arrival)
        if source not in (None, "replacement"):
            self.slots[target].coming += 1
        lost = craft.ends < arrival  # (fails in transfer)
        end = craft.ends if lost else arrival
        self.simulation.schedule(
            end, self.simulation.on_settle, *target, None, craft, source, lost
        )

    def _deploy(self, time: float, stage: Any) -> None:
        """
        Deploys the planes of a stage, as a plan deploys the others (see
        `DeploymentSchedule.plan`): produced after its lead time (on their
        type's line), launched at the next launch slots, and replaced at the
        end of their design life.
        """
        start = time + stage.lead_years
        filled: dict[int, int] = {}
        # (not the planes that a stage decided before reconfigures, and none
        # if the stage deploys after the mission ends)
        retiring = ()
        if start < self.end:
            retiring = tuple(p for p in stage.reconfigure if p not in self.claimed)
        if retiring:
            self.claimed.update(retiring)
            # the satellites launched to the planes reconfigured (or late, but to
            # be launched), or moved into them by a stage decided before, in order,
            # move to the stage's positions, in order
            sources = [
                (plane, position)
                for plane in retiring
                for position in range(self.deployment.planes[plane].satellites)
                if self.slots[plane, position].latest >= 0
                or (plane, position) in self.filled
                or (plane, position) in self.simulation.launches.awaited
            ]
            targets = [
                (plane, position)
                for plane in stage.planes
                for position in range(self.deployment.planes[plane].satellites)
            ]
            pairs = tuple(zip(sources, targets))
            self.filled.update(target for _, target in pairs)
            for _, (plane, _) in pairs:
                filled[plane] = filled.get(plane, 0) + 1
            self.simulation.schedule(
                start, self._on_reconfigure, retiring, pairs, stage.transfer_years
            )
        planes = [
            plane for plane in stage.planes if plane not in self.simulation.retired
        ]
        launches = self.simulation.launches.manifest.deploy(
            planes, start, self.end, filled
        )
        for plane in filled if self.simulation.stocks is not None else ():
            self.simulation.stocks.watch(start, plane, start)
        self.simulation.launches.plan(launches, start)

    def _on_reconfigure(
        self,
        time: float,
        retiring: tuple[int, ...],
        pairs: tuple[tuple[tuple[int, int], tuple[int, int]], ...],
        transfer: float | None,
    ) -> None:
        """
        Moves the satellites operating in the planes reconfigured to their
        positions in a stage's planes, where they arrive after the transfer
        (keeping their lives, each after its own time if it is computed), and
        retires the planes: their other satellites and spares in orbit stop
        operating, and their planned launches replace the satellites moved from
        them (see `Launches`). A satellite on its way to a plane first arrives
        there, operating until then if it does on the way, and then moves (see
        `Simulation.on_settle` and `_on_placed`). The position of a satellite that failed
        then awaits restoration (by the policy), or its planned replacement.
        """
        self.simulation.retired.update(retiring)
        if self.simulation.services is not None:
            self.simulation.services.retire(retiring)
        for origin, place in pairs:
            self.moving_years[origin] = transfer
            self.history.moved_to[origin] = place
            self.simulation.origins[place] = origin
            slot = self.slots[origin]
            slot.pending = False
            if slot.up is None:
                if slot.down is not None:  # (not on its way for the first time)
                    self._await(time, origin)
                continue
            arrival = time
            if origin in self.simulation.drifting:
                arrival = self.history.transfers[
                    self.simulation.drifting[origin]
                ].arrival
            if arrival > time:
                self.simulation.schedule(arrival, self._on_placed, *origin)
            else:
                self.simulation.close(*origin, time)
                self.go_on(time, origin, slot.craft, None)
        moved = {source for source, _ in pairs}
        for plane in retiring:
            for position in range(self.deployment.planes[plane].satellites):
                if (plane, position) not in moved:
                    self.history.retired[plane, position] = time
                slot = self.slots[plane, position]
                slot.pending, slot.worn = False, None
                if slot.up is not None and (plane, position) not in moved:
                    self.simulation.close(plane, position, time)
                    self.history.moves.append(
                        Move(time, plane, position, None, None, time)
                    )
            self.simulation.spares.retire(time, plane)

    def _await(self, time: float, origin: tuple[int, int]) -> None:
        """The position to which the satellites of another are moved awaits the
        restoration of one that failed: that on its way, if any, or another."""
        place = self.simulation.target(*origin)
        if place is None:
            return
        target = self.slots[place]
        target.down = time
        coming = self.simulation.is_coming(origin)
        if self.policy.restore and not coming and not target.pending:
            self.simulation.request(time, *place)
        self.simulation.spacing.watch(time + self.policy.detection_years, place[0])
